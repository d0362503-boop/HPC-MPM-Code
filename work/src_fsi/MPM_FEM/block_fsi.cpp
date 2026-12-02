#include "work/src_fsi/MPM_FEM/block_fsi.h"

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

#include "module/cal_mat.h"
#include "module/dataset.h"
#include "module/fluid/FEM/stabilized_fem.h"
#include "module/mesh.h"
#include "module/mpi_data.h"
#include "module/relaxation.h"
#include "module/shape_function.h"
#include "module/solid/implicit/implicit_mpm_solid.h"
#include "module/solid/solid_material_point.h"
#include "module/solver/crsmat.h"

using namespace mpmfemblockfsi;

FSIFluid::FSIFluid(MPMFEMBlockFSI &fsi) : StabilizedFEM(fsi.grid_, fsi.params_), fsi_(fsi) {}

FSISolid::FSISolid(MPMFEMBlockFSI &fsi) : ImplicitSolidMPM(fsi.grid_, fsi.params_), fsi_(fsi) {
    this->implicit_.integrator_.ode_order = 1;
}

void MPMFEMBlockFSI::DetectFSIInterface() {
    const ControlMesh &cmesh = this->grid_.cmesh;

    VectorAssign(cmesh.nodec, this->fsi_intf.nbc);
    this->fsi_intf.ibc = 0;
    for (int n = 0; n < cmesh.nodec; n++) {
        if (this->solid_.nphi[n] > this->phi_cut) { this->fsi_intf.nbc[this->fsi_intf.ibc++] = n; }
    }

    return;
}

void MPMFEMBlockFSI::UpdateFSIInterfaceBC() {
    const ControlMesh &cmesh = this->grid_.cmesh;

    int num = this->fsi_intf.ibc;
    if (num == 0) return;
    VectorAssign(num * 3, this->fsi_intf.fbc);
    for (int i = 0; i < num; i++) {
        int nid = this->fsi_intf.nbc[i];
        this->fsi_intf.fbc[i + 0 * num] = this->solid_.nvel[nid + cmesh.nuc];
        this->fsi_intf.fbc[i + 1 * num] = this->solid_.nvel[nid + cmesh.nvc];
        this->fsi_intf.fbc[i + 2 * num] = this->solid_.nvel[nid + cmesh.nwc];
    }

    return;
}

void MPMFEMBlockFSI::SolveFSISystem(const TimeState &ts) {
    const ControlMesh &cmesh = this->grid_.cmesh;

    this->DetectFSIInterface();

    int num = this->fsi_intf.ibc;
    double r0r_fsi_ref = 0.0e0;
    std::vector<double> nvel_k(cmesh.nodec * 3), naccel_k(cmesh.nodec * 3), //
        r_k_old(num * 3, 0.0e0), r_k_older(num * 3, 0.0e0),                 //
        u_s_older(num * 3, 0.0e0);

    this->UpdateFSIInterfaceBC();
    std::vector<double> u_s_old = this->fsi_intf.fbc;

    this->fluid_.NS_.force_rebuild_next_ = true;
    this->solid_.SM_.force_rebuild_next_ = true;
    for (int block_it = 0; block_it <= this->max_block_iter; block_it++) {

        this->fluid_.SolveNS(ts);

        this->CalFSIForce();

        this->solid_.SolveSolid(ts);

        this->solid_.implicit_.ComputeNodeVelAccelFromDispl(this->solid_, nvel_k, naccel_k);

        if (this->CheckBlockConvergence(block_it, nvel_k, r0r_fsi_ref)) { break; }

        Anderson_relaxation_M1(this->grid_, block_it, u_s_old, nvel_k, r_k_old, this->fsi_intf);
        // Aitken_relaxation(this->grid_, block_it, this->relax_omega, nvel_k, r_k_old, this->fsi_intf);
        // Anderson_relaxation_M2(this->grid_, block_it, nvel_k, u_s_old, u_s_older, r_k_old, r_k_older, this->fsi_intf);
    }

    this->fluid_.CommitNodalSolution();

    // this->CalDragLiftCoeffForTurekCFD();

    return;
}

bool MPMFEMBlockFSI::CheckBlockConvergence(int block_it, const std::vector<double> &nvel_k, double &r0r_ref) {

    double rkr_ref, rtr_abs;
    if (block_it == 0) {
        this->CalFSIResidual(r0r_ref, rtr_abs, nvel_k);
        rkr_ref = r0r_ref;
    } else {
        this->CalFSIResidual(rkr_ref, rtr_abs, nvel_k);
    }
    const double rtr_ref = (r0r_ref > 1.0e-12) ? (rkr_ref / r0r_ref) : 0.0e0;

    // --- Convergence check ---
    if (rtr_abs < this->tol_abs || (block_it > 0 && rkr_ref < this->tol_ref * r0r_ref)) {
        if (myrank == 0) {
            std::cout << "Block_converge:" << std::setw(10) << block_it //
                      << std::setw(15) << std::scientific << rtr_ref    //
                      << std::setw(15) << std::scientific << r0r_ref    //
                      << std::setw(15) << std::scientific << rtr_abs << "\n";
        }
        return true;
    }

    if (block_it == this->max_block_iter) {
        if (myrank == 0) {
            std::cout << "Block_it:" << std::setw(10) << block_it << "\n";
            std::cout << "Block iteration can not converge" << "\n";
        }
        MPI_Abort(MPI_COMM_WORLD, -1);
    }

    return false;
}

void MPMFEMBlockFSI::CalFSIResidual(double &rtr_ref, double &rtr_dof, const std::vector<double> &nvel_k) {
    const ControlMesh &cmesh = this->grid_.cmesh;
    const Partition &part = this->grid_.part;

    double norm = 0.0e0, intf_num = 0.0e0;
    for (int n = 0; n < this->fsi_intf.ibc; n++) {
        int nid = this->fsi_intf.nbc[n];

        double us1 = nvel_k[nid + cmesh.nuc];
        double us2 = nvel_k[nid + cmesh.nvc];
        double us3 = nvel_k[nid + cmesh.nwc];

        double uf1 = this->fluid_.nvel_k[nid + cmesh.nuc];
        double uf2 = this->fluid_.nvel_k[nid + cmesh.nvc];
        double uf3 = this->fluid_.nvel_k[nid + cmesh.nwc];

        double dr1 = us1 - uf1;
        double dr2 = us2 - uf2;
        double dr3 = us3 - uf3;

        norm += dr1 * dr1 * part.dbc[nid + cmesh.nuc]   //
                + dr2 * dr2 * part.dbc[nid + cmesh.nvc] //
                + dr3 * dr3 * part.dbc[nid + cmesh.nwc];

        intf_num += part.dbc[nid];
    }

    MPI_Allreduce(MPI_IN_PLACE, &norm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &intf_num, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    rtr_ref = std::sqrt(norm);
    rtr_dof = intf_num > 0.0e0 ? std::sqrt(norm / intf_num) : 0.0e0;

    return;
}

void MPMFEMBlockFSI::CalDragLiftCoeffForTurekCFD() {
    const Mesh &mesh = this->grid_.mesh;
    const ControlMesh &cmesh = this->grid_.cmesh;

    const double cylinder_center_x = 0.2e0;
    const double cylinder_center_z = 0.2e0;
    const double cylinder_radius = 0.05e0;
    const int surface_quad_points = 720;

    const double radius_eval = cylinder_radius;
    const double dtheta = 2.0e0 * M_PI / static_cast<double>(surface_quad_points);
    const double y_mid = 0.5e0 * (mesh.xyminw[1] + mesh.xymaxw[1]);

    double fx = 0.0e0;
    double fz = 0.0e0;

    int nenode;
    std::vector<int> ncm;
    std::vector<double> sf;
    std::vector<std::array<double, 3>> dsf;

    for (int iq = 0; iq < surface_quad_points; iq++) {
        double theta = (static_cast<double>(iq) + 0.5e0) * dtheta;

        std::array<double, 3> xq{
            cylinder_center_x + radius_eval * std::cos(theta),
            y_mid,
            cylinder_center_z + radius_eval * std::sin(theta),
        };

        int m_local;
        if (!LocateLocalElement(mesh, xq, m_local)) { continue; }

        MakeSF(this->grid_, m_local, xq, ncm, nenode, sf, dsf);

        double phi_q = 0.0e0;
        double pres_q = 0.0e0;
        std::array<std::array<double, 3>, 3> grad_vel_q{};

        for (int ni = 0; ni < nenode; ni++) {
            int nid = ncm[ni];
            double sfi = sf[ni];
            double dsfi1 = dsf[ni][0];
            double dsfi2 = dsf[ni][1];
            double dsfi3 = dsf[ni][2];

            phi_q += sfi * this->fluid_.nphi[nid];
            pres_q += sfi * this->fluid_.npres[nid];

            grad_vel_q[0][0] += dsfi1 * this->fluid_.nvel[nid + cmesh.nuc];
            grad_vel_q[0][1] += dsfi2 * this->fluid_.nvel[nid + cmesh.nuc];
            grad_vel_q[0][2] += dsfi3 * this->fluid_.nvel[nid + cmesh.nuc];

            grad_vel_q[1][0] += dsfi1 * this->fluid_.nvel[nid + cmesh.nvc];
            grad_vel_q[1][1] += dsfi2 * this->fluid_.nvel[nid + cmesh.nvc];
            grad_vel_q[1][2] += dsfi3 * this->fluid_.nvel[nid + cmesh.nvc];

            grad_vel_q[2][0] += dsfi1 * this->fluid_.nvel[nid + cmesh.nwc];
            grad_vel_q[2][1] += dsfi2 * this->fluid_.nvel[nid + cmesh.nwc];
            grad_vel_q[2][2] += dsfi3 * this->fluid_.nvel[nid + cmesh.nwc];
        }

        double rmuf = phi_q * this->fluid_.rmul + (1.0e0 - phi_q) * this->fluid_.rmug;

        std::array<std::array<double, 3>, 3> sigma_q{};
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) { sigma_q[i][j] = rmuf * (grad_vel_q[i][j] + grad_vel_q[j][i]); }
            sigma_q[i][i] -= pres_q;
        }

        double nx = std::cos(theta);
        double nz = std::sin(theta);

        double tx = sigma_q[0][0] * nx + sigma_q[0][2] * nz;
        double tz = sigma_q[2][0] * nx + sigma_q[2][2] * nz;

        double dgamma = radius_eval * dtheta * mesh.dxy[1];
        fx += tx * dgamma;
        fz += tz * dgamma;
    }

    MPI_Allreduce(MPI_IN_PLACE, &fx, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &fz, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    double cd = 2.0e0 * fx / (this->fluid_.rhol * 0.1e0 * mesh.dxy[1]);
    double cl = 2.0e0 * fz / (this->fluid_.rhol * 0.1e0 * mesh.dxy[1]);

    if (myrank == 0) {
        std::cout << "Surface traction Cd Cl:" //
                  << std::setw(15) << cd       //
                  << std::setw(15) << cl << "\n";
    }

    return;
}

void MPMFEMBlockFSI::CalFSIForce() {
    const Mesh &mesh = this->grid_.mesh;
    const ControlMesh &cmesh = this->grid_.cmesh;
    const RunParams &params = this->params_;

    int nenode;
    std::vector<int> ncm;
    std::vector<double> sf;
    std::vector<std::array<double, 3>> dsf;

    // --- Velocity at the generalized-alpha evaluation time ---
    const double af = this->fluid_.integrator_.alpha_f;
    const double af0 = 1.0e0 - af;

    std::vector<double> nvel_af(cmesh.nodec * 3);
    for (int n = 0; n < cmesh.nodec * 3; n++) { //
        nvel_af[n] = af0 * this->fluid_.nvel[n] + af * this->fluid_.nvel_k[n];
    }
    // -----------------------------------------------------

    double G_Weight = (mesh.dxy[0] * mesh.dxy[1] * mesh.dxy[2]) / (params.npxye[0] * params.npxye[1] * params.npxye[2]);

    VectorAssign(cmesh.nodec * 3, this->nfsi_force);
    for (int m = 0; m < mesh.nelem; m++) {
        int pid = this->fluid_.idepf[m];
        while (pid != -1) {
            std::array<double, 3> xyp = this->fluid_.coord[pid];
            MakeSF(this->grid_, m, xyp, ncm, nenode, sf, dsf);

            std::array<double, 3> grad_phi{};
            double phi_k = 0.0e0, pres_k = 0.0e0;
            std::array<std::array<double, 3>, 3> grad_vel_k{};
            for (int ni = 0; ni < nenode; ni++) {
                int nid = ncm[ni];
                double sfi = sf[ni];
                double dsfi1 = dsf[ni][0];
                double dsfi2 = dsf[ni][1];
                double dsfi3 = dsf[ni][2];
                // --- Interface funtion ---
                phi_k += sfi * this->fluid_.nphi[nid];
                for (int d = 0; d < 3; ++d) { grad_phi[d] += dsf[ni][d] * this->solid_.nphi[nid]; }
                // --- Pressure ---
                pres_k += sfi * this->fluid_.npres_k[nid];
                // --- Gradient of velocity ---
                grad_vel_k[0][0] += dsfi1 * nvel_af[nid + cmesh.nuc];
                grad_vel_k[0][1] += dsfi2 * nvel_af[nid + cmesh.nuc];
                grad_vel_k[0][2] += dsfi3 * nvel_af[nid + cmesh.nuc];
                grad_vel_k[1][0] += dsfi1 * nvel_af[nid + cmesh.nvc];
                grad_vel_k[1][1] += dsfi2 * nvel_af[nid + cmesh.nvc];
                grad_vel_k[1][2] += dsfi3 * nvel_af[nid + cmesh.nvc];
                grad_vel_k[2][0] += dsfi1 * nvel_af[nid + cmesh.nwc];
                grad_vel_k[2][1] += dsfi2 * nvel_af[nid + cmesh.nwc];
                grad_vel_k[2][2] += dsfi3 * nvel_af[nid + cmesh.nwc];
            }

            double rmuf = phi_k * this->fluid_.rmul + (1.0e0 - phi_k) * this->fluid_.rmug;

            // --- Stress ---
            std::array<std::array<double, 3>, 3> sts_k{};
            for (int i = 0; i < 3; i++) {
                for (int j = 0; j < 3; j++) { sts_k[i][j] = rmuf * (grad_vel_k[i][j] + grad_vel_k[j][i]); }
                sts_k[i][i] -= pres_k;
            }

            const std::array<double, 3> stress_gradient = {DotVec3(sts_k[0], grad_phi), DotVec3(sts_k[1], grad_phi),
                                                           DotVec3(sts_k[2], grad_phi)};
            for (int ni = 0; ni < nenode; ++ni) {
                for (int d = 0; d < 3; ++d) {
                    this->nfsi_force[ncm[ni] + d * cmesh.nodec] += G_Weight * sf[ni] * stress_gradient[d];
                }
            }
            pid = this->fluid_.idp2p[pid];
        }
    }

    NodeVarComm(this->grid_.part, this->nfsi_force, {cmesh.nuc, cmesh.nvc, cmesh.nwc});

    for (int n = 0; n < cmesh.nodec; n++) {
        if (this->solid_.nphi[n] <= this->phi_cut) {
            this->nfsi_force[n + cmesh.nuc] = 0.0e0;
            this->nfsi_force[n + cmesh.nvc] = 0.0e0;
            this->nfsi_force[n + cmesh.nwc] = 0.0e0;
        }
    }

    return;
}

void FSISolid::AddInertialForceToRHS(CrsMat &mat, const std::vector<double> &naccel, const std::vector<int> &offsets) {
    const ControlMesh &cmesh = this->grid_.cmesh;

    ImplicitSolidMPM::AddInertialForceToRHS(mat, naccel, offsets);

    for (int n = 0; n < cmesh.nodec; n++) {
        // --- FSI force ---
        mat.b_rhs[n + offsets[0]] -= this->fsi_.nfsi_force[n + cmesh.nuc];
        mat.b_rhs[n + offsets[1]] -= this->fsi_.nfsi_force[n + cmesh.nvc];
        mat.b_rhs[n + offsets[2]] -= this->fsi_.nfsi_force[n + cmesh.nwc];
    }

    return;
}

void FSIFluid::AssembleSystem(CrsMat &mat, const std::vector<double> &adv_vel, const TimeState &ts) {
    const double bulk_modulus = this->fsi_.solid_.bulk_modulus_;
    if (bulk_modulus == 0.0e0) {
        StabilizedFEM::AssembleSystem(mat, adv_vel, ts);
        return;
    }

    const Mesh &mesh = this->grid_.mesh;
    const RunParams &params = this->params_;
    const std::vector<int> offsets = this->RHSOffsets();
    double weight = mesh.dxy[0] * mesh.dxy[1] * mesh.dxy[2] / (params.npxye[0] * params.npxye[1] * params.npxye[2]);

    int nenode;
    std::vector<int> ncm;
    std::vector<double> sf;
    std::vector<std::array<double, 3>> dsf;

    for (int m = 0; m < mesh.nelem; m++) {
        for (int pid = this->idepf[m]; pid != -1; pid = this->idp2p[pid]) {
            MakeSF(this->grid_, m, this->coord[pid], ncm, nenode, sf, dsf);

            double phi_s = 0.0e0, phi_f = 0.0e0, dp = 0.0e0;
            for (int ni = 0; ni < nenode; ni++) {
                int nid = ncm[ni];
                double sfi = sf[ni];
                phi_s += sfi * this->fsi_.solid_.nphi[nid];
                phi_f += sfi * this->nphi[nid];
                dp += sfi * (this->npres_k[nid] - this->npres[nid]);
            }

            double rhof = phi_f * this->rhol + (1.0e0 - phi_f) * this->rhog;
            double cp = weight * phi_s / (bulk_modulus * params.dt);
            double cv = cp * rhof * this->tau_lsic[m];
            for (int ni = 0; ni < nenode; ni++) {
                int nid = ncm[ni];
                double sfi = sf[ni];
                double dsfi1 = dsf[ni][0];
                double dsfi2 = dsf[ni][1];
                double dsfi3 = dsf[ni][2];

                int ncol = 0;
                for (int nj = 0; nj < nenode; nj++) {
                    int njd = ncm[nj];
                    double sfj = sf[nj];
                    int ida = mat.FindIndex(nid, njd, ncol);
                    mat.amat[ida + mat.block_id[this->blocks[3]]] += cv * dsfi1 * sfj;
                    mat.amat[ida + mat.block_id[this->blocks[7]]] += cv * dsfi2 * sfj;
                    mat.amat[ida + mat.block_id[this->blocks[11]]] += cv * dsfi3 * sfj;
                    mat.amat[ida + mat.block_id[this->blocks[15]]] += cp * sfi * sfj;
                }
                mat.b_rhs[nid + offsets[0]] -= cv * dsfi1 * dp;
                mat.b_rhs[nid + offsets[1]] -= cv * dsfi2 * dp;
                mat.b_rhs[nid + offsets[2]] -= cv * dsfi3 * dp;
                mat.b_rhs[nid + offsets[3]] -= cp * sfi * dp;
            }
        }
    }

    // Standard fluid assembly also sums the combined RHS across ranks.
    StabilizedFEM::AssembleSystem(mat, adv_vel, ts);
}
