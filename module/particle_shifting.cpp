#include "module/DLB/mpm_dlb.h"
#include "module/cal_mat.h"
#include "module/dataset.h"
#include "module/material_point.h"
#include "module/mpi_data.h"
#include "module/shape_function.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <mpi.h>
#include <vector>

std::vector<std::array<double, 3>> MaterialPoint::DeltaCorrectionPST() const {
    const Mesh &mesh = this->grid_.mesh;
    const ControlMesh &cmesh = this->grid_.cmesh;
    const Partition &part = this->grid_.part;

    std::vector<double> nei(cmesh.nodec, 0.0e0);
    double eu_norm = 0.0e0;
    for (int i = 0; i < cmesh.nodec; i++) {
        nei[i] = std::max(0.0e0, -cmesh.nvol[i] + this->nvof[i]);
        eu_norm += (nei[i] * nei[i]) * part.dbc[i];
    }

    MPI_Allreduce(MPI_IN_PLACE, &eu_norm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    int nenode;
    std::vector<int> ncm;
    std::vector<double> sf;
    std::vector<std::array<double, 3>> dsf;
    std::vector<std::array<double, 3>> geup(this->num);
    for (int m = 0; m < mesh.nelem; m++) {
        int pid = this->idepf[m];
        while (pid != -1) {
            std::array<double, 3> xyp = this->coord[pid];
            MakeSF(this->grid_, m, xyp, ncm, nenode, sf, dsf);
            for (int ni = 0; ni < nenode; ni++) {
                int nid = ncm[ni];
                double dsfi1 = dsf[ni][0];
                double dsfi2 = dsf[ni][1];
                double dsfi3 = dsf[ni][2];
                geup[pid][0] += dsfi1 * nei[nid];
                geup[pid][1] += dsfi2 * nei[nid];
                geup[pid][2] += dsfi3 * nei[nid];
            }
            pid = this->idp2p[pid];
        }
    }

    double geup_dot = 0.0e0;
    for (int n = 0; n < this->num; n++) {
        geup[n][0] *= 2.0e0 * this->vol[n];
        geup[n][1] *= 2.0e0 * this->vol[n];
        geup[n][2] *= 2.0e0 * this->vol[n];
        for (int i = 0; i < 3; i++) { geup_dot += geup[n][i] * geup[n][i]; }
    }
    MPI_Allreduce(MPI_IN_PLACE, &geup_dot, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    double b_0 = (geup_dot > 0.0e0) ? (eu_norm / geup_dot) : 0.0e0;

    std::vector<std::array<double, 3>> disp_corr;
    VectorAssign(this->num, disp_corr);
    for (int n = 0; n < this->num; n++) {
        disp_corr[n][0] = -b_0 * geup[n][0];
        disp_corr[n][1] = -b_0 * geup[n][1];
        disp_corr[n][2] = -b_0 * geup[n][2];
        this->ConstrainPSTBoundaryDisplacement(this->coord[n], disp_corr[n]);
    }

    return disp_corr;
}

void MaterialPoint::ConstrainPSTBoundaryDisplacement(const std::array<double, 3> &particle_coord,
                                                     std::array<double, 3> &disp_corr) const {
    const Mesh &mesh = this->grid_.mesh;

    for (int i = 0; i < 3; i++) {
        const bool near_lower_wall = particle_coord[i] - mesh.xyminw[i] < mesh.dxy[i];
        const bool near_upper_wall = mesh.xymaxw[i] - particle_coord[i] < mesh.dxy[i];
        // Block only motion into the wall; shifting away from it stays allowed.
        if ((near_lower_wall && disp_corr[i] < 0.0e0) || (near_upper_wall && disp_corr[i] > 0.0e0)) { disp_corr[i] = 0.0e0; }
    }

    return;
}

std::vector<std::array<double, 3>> MaterialPoint::PairwiseRepulsivePST(const std::vector<std::array<double, 3>> &displ,
                                                                       const std::vector<double> &nvof_solid) {
    const Mesh &mesh = this->grid_.mesh;
    const Partition &part = this->grid_.part;
    const RunParams &params = this->params_;

    std::vector<std::array<double, 3>> disp_corr;
    VectorAssign(this->num, disp_corr);

    // -------------------------------------------------------------------------
    // 1. Surface particle normals
    // -------------------------------------------------------------------------
    // this->CalNodalUnitNormal();

    // std::vector<std::array<double, 3>> particle_normal;
    // std::vector<double> surface_weight;
    // this->CalPointUnitNormal(particle_normal, surface_weight);

    // -------------------------------------------------------------------------
    // 2. Ghost particle communication
    // -------------------------------------------------------------------------
    const std::vector<mpm_dlb::Region> &regions = part.regions;
    std::vector<std::array<double, 3>> peer_min(part.isb);
    std::vector<std::array<double, 3>> peer_max(part.isb);
    for (int i = 0; i < part.isb; ++i) {
        const mpm_dlb::Region &peer = regions[part.naid[i]];
        for (int d = 0; d < 3; ++d) {
            peer_min[i][d] = mesh.xyminw[d] + mesh.dxy[d] * double(peer.elem_min[d]);
            peer_max[i][d] = mesh.xyminw[d] + mesh.dxy[d] * double(peer.elem_max[d] + 1);
        }
    }

    std::vector<std::vector<int>> send_ids(part.isb);
    for (int ip = 0; ip < this->num; ip++) {
        const double support = 0.5e0 * mesh.dxy[0];

        for (int i = 0; i < part.isb; ++i) {
            bool intersects_peer = true;
            for (int d = 0; d < 3; ++d) {
                if (this->coord[ip][d] + support <= peer_min[i][d] || //
                    this->coord[ip][d] - support >= peer_max[i][d]) {
                    intersects_peer = false;
                    break;
                }
            }
            if (intersects_peer) { send_ids[i].push_back(ip); }
        }
    }

    this->par_comm_.comm_ranks = part.naid;
    this->par_comm_.nsp.assign(part.isb, 0);
    this->par_comm_.nrp.assign(part.isb, 0);
    this->par_comm_.nmps = 0;
    for (int i = 0; i < part.isb; i++) {
        this->par_comm_.nsp[i] = static_cast<int>(send_ids[i].size());
        this->par_comm_.nmps += this->par_comm_.nsp[i];
    }

    VectorAssign(this->par_comm_.nmps, this->par_comm_.idmp);

    int idmp_pos = 0;
    for (int i = 0; i < part.isb; i++) {
        for (int ip : send_ids[i]) { this->par_comm_.idmp[idmp_pos++] = ip; }
    }

    std::vector<MPI_Request> irqs(part.isb);
    std::vector<MPI_Request> irqr(part.isb);
    MPI_Status status;
    for (int i = 0; i < part.isb; i++) {
        int ncomid = part.naid[i];
        MPI_Isend(&this->par_comm_.nsp[i], 1, MPI_INT, ncomid, 1, MPI_COMM_WORLD, &irqs[i]);
        MPI_Irecv(&this->par_comm_.nrp[i], 1, MPI_INT, ncomid, 1, MPI_COMM_WORLD, &irqr[i]);
    }
    for (int i = 0; i < part.isb; i++) {
        MPI_Wait(&irqs[i], &status);
        MPI_Wait(&irqr[i], &status);
    }

    this->par_comm_.nrps = 0;
    for (int i = 0; i < part.isb; i++) { this->par_comm_.nrps += this->par_comm_.nrp[i]; }

    std::vector<std::array<double, 3>> bufs(this->par_comm_.nmps);
    int sip = 0;
    for (int i = 0; i < part.isb; i++) {
        for (int ip = 0; ip < this->par_comm_.nsp[i]; ip++) {
            int ipsip = ip + sip;
            bufs[ipsip] = this->coord[this->par_comm_.idmp[ipsip]];
        }
        sip += this->par_comm_.nsp[i];
    }

    std::vector<std::array<double, 3>> bufr(this->par_comm_.nrps);
    this->par_comm_.PointVarSendrecv(bufs, bufr, 1);

    const int nghost = this->par_comm_.nrps;
    const int np_total = this->num + nghost;

    // -------------------------------------------------------------------------
    // 3. Spatial hash grid
    // -------------------------------------------------------------------------
    std::array<double, 3> box_min{};
    std::array<double, 3> box_max{};
    std::array<int, 3> ncells{};
    for (int d = 0; d < 3; d++) {
        bool has_lower_ghost = (mesh.xymin[d] > mesh.xyminw[d]);
        bool has_upper_ghost = (mesh.xymax[d] < mesh.xymaxw[d]);

        box_min[d] = mesh.xymin[d] - (has_lower_ghost ? mesh.dxy[d] : 0.0e0);
        box_max[d] = mesh.xymax[d] + (has_upper_ghost ? mesh.dxy[d] : 0.0e0);

        ncells[d] = mesh.xyelem[d];
        if (has_lower_ghost) { ncells[d]++; }
        if (has_upper_ghost) { ncells[d]++; }
        if (ncells[d] < 1) { ncells[d] = 1; }
    }
    const int ncell_total = ncells[0] * ncells[1] * ncells[2];

    std::vector<int> cell_head(ncell_total, -1);
    std::vector<int> next_particle(np_total, -1);

    auto Particle2Cell = [&](const std::array<double, 3> &x) {
        int cx = static_cast<int>((x[0] - box_min[0]) / mesh.dxy[0]);
        int cy = static_cast<int>((x[1] - box_min[1]) / mesh.dxy[1]);
        int cz = static_cast<int>((x[2] - box_min[2]) / mesh.dxy[2]);

        cx = std::max(0, std::min(cx, ncells[0] - 1));
        cy = std::max(0, std::min(cy, ncells[1] - 1));
        cz = std::max(0, std::min(cz, ncells[2] - 1));

        return cx + cy * ncells[0] + cz * ncells[0] * ncells[1];
    };

    auto InsertParticle = [&](int pid, const std::array<double, 3> &x) {
        int cell_id = Particle2Cell(x);
        next_particle[pid] = cell_head[cell_id];
        cell_head[cell_id] = pid;
    };

    for (int ip = 0; ip < this->num; ip++) { InsertParticle(ip, this->coord[ip]); }
    for (int jp = 0; jp < nghost; jp++) { InsertParticle(this->num + jp, bufr[jp]); }

    // -------------------------------------------------------------------------
    // 4. Pairwise displacement
    // -------------------------------------------------------------------------
    const double gamma_s = 50.0e0;

    for (int ip = 0; ip < this->num; ip++) {
        const double support = 0.5e0 * mesh.dxy[0];
        const double support_sq = support * support;
        const std::array<double, 3> &pi = this->coord[ip];

        int base_cell = Particle2Cell(pi);
        int cx = base_cell % ncells[0];
        int tmp = base_cell / ncells[0];
        int cy = tmp % ncells[1];
        int cz = tmp / ncells[1];

        std::array<double, 3> sum{0.0e0, 0.0e0, 0.0e0};

        for (int dx = -1; dx <= 1; dx++) {
            int nx = cx + dx;
            if (nx < 0 || nx >= ncells[0]) { continue; }
            for (int dy = -1; dy <= 1; dy++) {
                int ny = cy + dy;
                if (ny < 0 || ny >= ncells[1]) { continue; }
                for (int dz = -1; dz <= 1; dz++) {
                    int nz = cz + dz;
                    if (nz < 0 || nz >= ncells[2]) { continue; }

                    int cell_id = nx + ny * ncells[0] + nz * ncells[0] * ncells[1];
                    int jp = cell_head[cell_id];

                    while (jp != -1) {
                        if (jp == ip) {
                            jp = next_particle[jp];
                            continue;
                        }

                        const std::array<double, 3> &pj = (jp < this->num) ? this->coord[jp] : bufr[jp - this->num];

                        const double ddx = pj[0] - pi[0];
                        const double ddy = pj[1] - pi[1];
                        const double ddz = pj[2] - pi[2];
                        const double norm_sq = ddx * ddx + ddy * ddy + ddz * ddz;

                        if (norm_sq > params.mtol * params.mtol && norm_sq < support_sq) {
                            const double norm = std::sqrt(norm_sq);
                            const double smooth_weight = 1.0e0 - norm_sq / support_sq;
                            const double inv_norm = 1.0e0 / norm;
                            sum[0] += ddx * inv_norm * smooth_weight;
                            sum[1] += ddy * inv_norm * smooth_weight;
                            sum[2] += ddz * inv_norm * smooth_weight;
                        }

                        jp = next_particle[jp];
                    }
                }
            }
        }

        const double scale = -params.dt * gamma_s * support;
        disp_corr[ip][0] = scale * sum[0];
        disp_corr[ip][1] = scale * sum[1];
        disp_corr[ip][2] = scale * sum[2];
    }

    // -------------------------------------------------------------------------
    // 5. Grid volume-fraction shift (Fickian shift, Lind et al. 2012)
    // -------------------------------------------------------------------------
    const ControlMesh &cmesh = this->grid_.cmesh;
    constexpr double alpha_grid = 0.5e0;
    constexpr double c_air = 0.25e0;
    constexpr int surface_buffer = 1;
    const double grid_coef = -alpha_grid * mesh.dxy[0] * mesh.dxy[0];

    std::vector<double> conc(cmesh.nodec, 0.0e0);
    for (int i = 0; i < cmesh.nodec; i++) {
        const double vof = this->nvof[i] + (nvof_solid.empty() ? 0.0e0 : nvof_solid[i]);
        if (cmesh.nvol[i] > 0.0e0) { conc[i] = vof / cmesh.nvol[i]; }
    }

    std::vector<double> near_surface(cmesh.nodec, 0.0e0);
    for (int m = 0; m < mesh.nelem; m++) {
        int nair = 0;
        for (const int n : cmesh.ncc[m]) { nair += conc[n] < c_air ? 1 : 0; }
        if (3 * nair < static_cast<int>(cmesh.ncc[m].size())) { continue; }
        for (const int n : cmesh.ncc[m]) { near_surface[n] = 1.0e0; }
    }
    NodeVarComm(part, near_surface, 0);
    for (int layer = 0; layer < surface_buffer; layer++) {
        std::vector<double> grown(cmesh.nodec, 0.0e0);
        for (int m = 0; m < mesh.nelem; m++) {
            bool touches = false;
            for (const int n : cmesh.ncc[m]) { touches = touches || near_surface[n] > 0.0e0; }
            if (!touches) { continue; }
            for (const int n : cmesh.ncc[m]) { grown[n] = 1.0e0; }
        }
        NodeVarComm(part, grown, 0);
        near_surface.swap(grown);
    }

    int nenode;
    std::vector<int> ncm;
    std::vector<double> sf;
    std::vector<std::array<double, 3>> dsf;
    for (int m = 0; m < mesh.nelem; m++) {
        int pid = this->idepf[m];
        while (pid != -1) {
            MakeSF(this->grid_, m, this->coord[pid], ncm, nenode, sf, dsf);
            bool near_air = false;
            double conc_p = 0.0e0;
            std::array<double, 3> grad_signed{}, grad_excess{};
            for (int ni = 0; ni < nenode; ni++) {
                near_air = near_air || near_surface[ncm[ni]] > 0.0e0;
                conc_p += sf[ni] * conc[ncm[ni]];
                const double e_signed = conc[ncm[ni]] - 1.0e0;
                const double e_excess = std::max(e_signed, 0.0e0);
                for (int i = 0; i < 3; i++) {
                    grad_signed[i] += dsf[ni][i] * e_signed;
                    grad_excess[i] += dsf[ni][i] * e_excess;
                }
            }
            const bool donor = !near_air && conc_p >= 1.0e0;
            const std::array<double, 3> &grad_e = donor ? grad_signed : grad_excess;
            for (int i = 0; i < 3; i++) { disp_corr[pid][i] += grid_coef * grad_e[i]; }
            pid = this->idp2p[pid];
        }
    }

    // -------------------------------------------------------------------------
    // 6. Wall constraint (no motion into the wall) and advection-based limiter
    // -------------------------------------------------------------------------
    for (int n = 0; n < this->num; n++) {
        this->ConstrainPSTBoundaryDisplacement(this->coord[n], disp_corr[n]);
        const double shift_norm = NormVec3(disp_corr[n]);
        if (shift_norm > 0.0e0) {
            const double motion_norm = NormVec3(displ[n]);
            const double max_shift = motion_norm / 10.0e0;
            const double scale = std::min(max_shift, shift_norm) / shift_norm;
            for (int i = 0; i < 3; i++) { disp_corr[n][i] *= scale; }
        }
    }

    return disp_corr;
}
