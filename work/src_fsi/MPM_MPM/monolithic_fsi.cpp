#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <mpi.h>

#include "module/cal_mat.h"
#include "module/dataset.h"
#include "module/mesh.h"
#include "module/mpi_data.h"

#include "work/src_fsi/MPM_MPM/monolithic_fsi.h"

using namespace mpm_mpm_monolithic_fsi;

MPMMPMMonolithicFSI::MPMMPMMonolithicFSI(const Grid &grid, const RunParams &params)
    : MaterialPoint(grid, params), fluid_(grid, params), solid_(grid, params), fsi_sys(grid, params) {
    this->fluid_.blocks = {0, 1, 2, 3, 5, 6, 7, 8, 10, 11, 12, 13, 15, 16, 17, 18};
    this->solid_.blocks = {19, 20, 21, 23, 24, 25, 27, 28, 29};
    this->fluid_.rhs_start = 0;
    this->solid_.rhs_start = 4;
    this->fsi_sys.ndof = 10;
    this->fsi_sys.block_row = {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3,
                               4, 4, 4, 4, 5, 5, 5, 5, 6, 6, 6, 6, 7, 7, 8, 8, 9, 9};
    this->fsi_sys.block_col = {0, 1, 2, 3, 7, 0, 1, 2, 3, 8, 0, 1, 2, 3, 9, 0, 1, 2, 3,
                               4, 5, 6, 7, 4, 5, 6, 8, 4, 5, 6, 9, 0, 4, 1, 5, 2, 6};
    this->fsi_sys.FEM_flag = false;
    this->fsi_sys.use_petsc = true;
    this->fsi_sys.rebuild_freq = 1; // refresh each step start
    this->fsi_sys.owner_ = this;
}

MPMMPMMonolithicFSI::~MPMMPMMonolithicFSI() { this->fsi_sys.ResetPetscSolver(); }

void MPMMPMMonolithicFSI::SolveFSISystem(const TimeState &ts) {

    SolveNewton(*this, ts, this->max_NR_it);

    return;
}

void MPMMPMMonolithicFSI::BeginNewtonStep() {
    const ControlMesh &cmesh = this->grid_.cmesh;

    this->fluid_.nvof_solid = this->solid_.nvof; // step-start solid volume for the fluid PST

    this->LumpedLagrangeMultiplier();

    this->BuildActiveDOFs();

    this->fluid_.MakeNSStabCoeff(this->fluid_.nvel);

    this->stress_k_ = this->solid_.InitializeNRStress();

    this->nvel_f_.assign(cmesh.nodec * 3, 0.0e0);
    this->nvel_s_.assign(cmesh.nodec * 3, 0.0e0);
    this->naccel_f_.assign(cmesh.nodec * 3, 0.0e0);
    this->naccel_s_.assign(cmesh.nodec * 3, 0.0e0);
    this->initial_norm_ = {};

    VectorAssign(cmesh.nodec * 3, this->fluid_.ndispl);
    VectorAssign(cmesh.nodec * 3, this->solid_.ndispl);
    VectorAssign(cmesh.nodec * 3, this->nlambda);
    VectorAssign(cmesh.nodec, this->fluid_.npres_k);

    return;
}

void MPMMPMMonolithicFSI::AssembleNewtonSystem(const TimeState &ts) {
    const ControlMesh &cmesh = this->grid_.cmesh;

    VectorAssign(this->fsi_sys.nmata, this->fsi_sys.amat);
    VectorAssign(cmesh.nodec * this->fsi_sys.ndof, this->fsi_sys.b_rhs);

    this->fluid_.BCNRSet(ts);
    this->fluid_.implicit_.ComputeNodeVelAccelFromDispl(this->fluid_, this->nvel_f_, this->naccel_f_);

    this->solid_.BCNRSet(ts);
    this->solid_.implicit_.ComputeNodeVelAccelFromDispl(this->solid_, this->nvel_s_, this->naccel_s_);

    this->AssembleFluidSystem(this->nvel_f_, this->naccel_f_, ts);
    this->AssembleSolidSystem(this->naccel_s_, this->stress_k_, ts);
    this->AssembleInterfaceSystem(this->nvel_f_, this->nvel_s_);

    return;
}

bool MPMMPMMonolithicFSI::CheckNewtonConvergence(int NR_it, int ksp_its) {

    return this->CheckNRConvergence(this->initial_norm_, NR_it, ksp_its);
}

int MPMMPMMonolithicFSI::SolveNewtonCorrection(int NR_it, const TimeState &ts) { return this->SolveSystem(NR_it, ts.istep); }

void MPMMPMMonolithicFSI::UpdateNRIncrement() {
    const ControlMesh &cmesh = this->grid_.cmesh;

    for (int n = 0; n < cmesh.nodec * 3; n++) {
        this->fluid_.ndispl[n] += this->fsi_sys.x_lhs[n];
        this->solid_.ndispl[n] += this->fsi_sys.x_lhs[n + cmesh.nodec * 4];
        this->nlambda[n] += this->fsi_sys.x_lhs[n + cmesh.nodec * 7];
    }

    for (int n = 0; n < cmesh.nodec; n++) { this->fluid_.npres_k[n] += this->fsi_sys.x_lhs[n + cmesh.npc]; }

    return;
}

std::array<double, 4> MPMMPMMonolithicFSI::ComputeNRResidualNorms() {
    const ControlMesh &cmesh = this->grid_.cmesh;

    this->BCResidualSet(this->fsi_sys.b_rhs);

    // stats[0]: fluid momentum residual
    // stats[1]: fluid continuity residual
    // stats[2]: solid momentum residual
    // stats[3]: endpoint velocity difference
    // stats[4..7]: corresponding active-component counts.
    std::array<double, 8> stats{};

    for (int n : this->fsi_sys.owned_natural_ids) {
        for (int d = 0; d < this->fsi_sys.ndof; d++) {
            const int index = n + d * cmesh.nodec;
            if (this->fixed_dof[index]) continue;

            int field;
            if (d < 3) { // Fluid momentum
                field = 0;
            } else if (d == 3) { // Fluid continuity
                field = 1;
            } else if (d < 7) { // Solid momentum
                field = 2;
            } else { // Interface velocity
                field = 3;
            }

            double residual = this->fsi_sys.b_rhs[index];
            if (field == 3) { residual /= this->nlm_lump[n]; }
            stats[field] += residual * residual;
            stats[field + 4] += 1.0;
        }
    }

    MPI_Allreduce(MPI_IN_PLACE, stats.data(), 8, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    std::array<double, 4> norms;
    for (int field = 0; field < 4; field++) { norms[field] = std::sqrt(stats[field] / std::max(1.0, stats[field + 4])); }

    return norms;
}

bool MPMMPMMonolithicFSI::CheckNRConvergence(std::array<double, 4> &initial_norm, int NR_it, int solver_it) {

    const std::array<double, 4> absolute_tol = {1.0e-10, 1.0e-10, 1.0e-8, 1.0e-8};
    const std::array<double, 4> stats = this->ComputeNRResidualNorms();

    // Each field: max(absolute_tol, 1e-5 * initial nonlinear residual RMS).
    // Field 3 is the endpoint velocity RMS, without interface weights.
    bool converged = true;
    for (int field = 0; field < 4; field++) {
        if (NR_it == 0) { initial_norm[field] = stats[field]; }
        const double tolerance = std::max(absolute_tol[field], 1.0e-5 * initial_norm[field]);
        converged = converged && stats[field] <= tolerance;
    }

    if (myrank == 0) {
        const char *prefix = converged ? "Monolithic_converge: " : "Monolithic_NR: ";
        std::cout << prefix << std::setw(15) << NR_it << std::setw(15) << solver_it << std::scientific << std::setw(15)
                  << stats[0] << std::setw(15) << stats[1] << std::setw(15) << stats[2] << std::setw(15) << stats[3] << "\n";
    }

    if (converged) { return true; }

    if (NR_it == this->max_NR_it) {
        if (myrank == 0) { std::cout << "Monolithic Newton did not converge" << "\n"; }
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    return false;
}
