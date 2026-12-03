#pragma once

#include <array>
#include <vector>

#include "module/bc.h"
#include "module/fluid/FEM/stabilized_fem.h"
#include "module/solid/implicit/implicit_mpm_solid.h"

namespace mpmfemblockfsi {

class MPMFEMBlockFSI;

class FSIFluid : public stabilizedfem::StabilizedFEM {
  public:
    MPMFEMBlockFSI &fsi_; // Reference back to the FSI coordinator

    /**
     * @brief Bind to the FSI coordinator and share its grid and run parameters.
     * @param fsi Coordinator owning this sub-solver.
     */
    explicit FSIFluid(MPMFEMBlockFSI &fsi);

    // ---- Boundary Condition Overrides ----
    // --- For PETSc ---
    void BuildPetscBCList(CrsMat &mat) override;

    // --- For self-defined ---
    void BCResidualSet(std::vector<double> &rr) override;

  protected:
    /**
     * @brief Assemble momentum and continuity with solid-region compressibility.
     * @param mat Coupled velocity-pressure system.
     * @param adv_vel Convecting nodal velocity at the fluid evaluation time.
     * @param ts Applied load and physical time of this step.
     */
    void AssembleSystem(CrsMat &mat, const std::vector<double> &adv_vel, const TimeState &ts) override;

    /**
     * @brief Apply fluid BCs and the solid interface velocity to the n+1 Newton iterate.
     * @param ts Current time state; its load factor `facl` scales the prescribed values.
     */
    void BCNRSet(const TimeState &ts) override;
};

class FSISolid : public implicitmpm::ImplicitSolidMPM {
  public:
    MPMFEMBlockFSI &fsi_;         // Reference back to the FSI coordinator
    double bulk_modulus_ = 0.0e0; // solid bulk modulus (Pa)

    /**
     * @brief Bind to the FSI coordinator and share its grid and run parameters.
     * @param fsi Coordinator owning this sub-solver.
     */
    explicit FSISolid(MPMFEMBlockFSI &fsi);

    /// Set the coupling bulk modulus from the first deformable solid material.
    void SetBulkModulus();

    /**
     * @brief Add solid inertia and diffuse interface traction to the RHS.
     * @param mat System receiving the solid momentum residual.
     * @param naccel Nodal acceleration at the inertia evaluation time level.
     * @param offsets RHS offsets for the x, y and z momentum components.
     */
    void AddInertialForceToRHS(CrsMat &mat, const std::vector<double> &naccel, const std::vector<int> &offsets) override;
};

class MPMFEMBlockFSI {
  public:
    const Grid &grid_;        // rank grid shared by both sub-solvers
    const RunParams &params_; // run parameters

    BoundaryCondition fsi_intf;

    // --- Sub-solvers (constructed with reference to this coordinator) ---
    FSIFluid fluid_;
    FSISolid solid_;

    // Block-iteration control
    static constexpr int max_block_iter = 50;
    static constexpr double phi_cut = 0.25e0;
    double relax_omega = 0.1e0;
    static constexpr double tol_ref = 1.0e-3;
    static constexpr double tol_abs = 1.0e-6;

    // -----------------------------------------------------------------
    // Constructor: pass *this to sub-solvers
    // -----------------------------------------------------------------
    /**
     * @brief Build the coupled solver; both sub-solvers share `grid` and `params`.
     * @param grid   Grid of this rank, shared by fluid and solid.
     * @param params Run parameters of this run.
     */
    MPMFEMBlockFSI(const Grid &grid, const RunParams &params) : grid_(grid), params_(params), fluid_(*this), solid_(*this) {}

    std::vector<double> nfsi_force;

    /**
     * @brief Read and initialize the coupled FSI case input data.
     *
     * Loads shared global parameters, then dispatches fluid and solid
     * boundary-condition/particle input to the corresponding sub-solvers.
     * @param grid   Grid of this rank; mesh, control-point and partition data are read into it.
     * @param params Run parameters; filled from file.dat and the parameter file.
     */
    void DataInput(Grid &grid, RunParams &params);

    void DetectFSIInterface();

    void UpdateFSIInterfaceBC();

    /**
     * @brief Advance one time step with partitioned (block-iterative) fluid-solid coupling.
     * @param ts Current time state of this step (load factor and physical time).
     */
    void SolveFSISystem(const TimeState &ts);

    void CalFSIResidual(double &rtr_ref, double &rtr_dof, const std::vector<double> &nvel_k);

    void CalFSIForce();

    /**
     * @brief Specifically for Turek CFD problem (Cylinder flow)
     */
    void CalDragLiftCoeffForTurekCFD();

  private:
    /**
     * @brief Check fluid-solid interface velocity agreement for the current block iteration.
     *
     * Aborts the run when the iteration reaches `max_block_iter` without converging.
     * @param block_it Current block iteration index; iteration 0 sets the reference residual.
     * @param nvel_k Solid nodal velocity at n+1 from this block iteration.
     * @param r0r_ref Interface velocity mismatch norm of the first iteration; written when `block_it == 0`.
     * @return Whether the interface velocity mismatch is within the relative or absolute tolerance.
     */
    bool CheckBlockConvergence(int block_it, const std::vector<double> &nvel_k, double &r0r_ref);
};

} // namespace mpmfemblockfsi
