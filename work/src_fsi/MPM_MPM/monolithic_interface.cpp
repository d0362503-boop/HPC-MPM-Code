#include <algorithm>
#include <cmath>
#include <mpi.h>
#include <utility>
#include <vector>

#include "module/cal_mat.h"
#include "module/dataset.h"
#include "module/interface_sdf.h"
#include "module/mesh.h"
#include "module/mpi_data.h"
#include "module/shape_function.h"

#include "work/src_fsi/MPM_MPM/monolithic_fsi.h"

using namespace mpm_mpm_monolithic_fsi;

void MPMMPMMonolithicFSI::LumpedLagrangeMultiplier() {
    const Mesh &mesh = this->grid_.mesh;
    const ControlMesh &cmesh = this->grid_.cmesh;
    const RunParams &params = this->params_;

    std::array<std::array<double, 3>, 6> dec2p;
    SubcellOffsets(params.npxye, mesh.dxy, dec2p);

    double volp = mesh.dxy[0] * mesh.dxy[1] * mesh.dxy[2] / (params.npxye[0] * params.npxye[1] * params.npxye[2]);

    int nenode;
    std::vector<int> ncm;
    std::vector<double> sf;
    std::vector<std::array<double, 3>> dsf;

    VectorAssign(cmesh.nodec, this->nlm_lump_local);
    for (int m = 0; m < mesh.nelem; m++) {
        const std::array<double, 3> xye = ElementCenter(mesh, m);
        std::array<double, 3> xyp;
        for (int iz = 0; iz < params.npxye[2]; iz++) {
            xyp[2] = xye[2] + dec2p[iz][2];
            for (int iy = 0; iy < params.npxye[1]; iy++) {
                xyp[1] = xye[1] + dec2p[iy][1];
                for (int ix = 0; ix < params.npxye[0]; ix++) {
                    xyp[0] = xye[0] + dec2p[ix][0];
                    MakeSF(this->grid_, m, xyp, ncm, nenode, sf, dsf);

                    double phi_f = 0.0e0, phi_s = 0.0e0;
                    std::array<double, 3> grad_phi_f{}, grad_phi_s{};
                    for (int ni = 0; ni < nenode; ni++) {
                        int nid = ncm[ni];
                        double sfi = sf[ni];
                        double dsfi1 = dsf[ni][0];
                        double dsfi2 = dsf[ni][1];
                        double dsfi3 = dsf[ni][2];
                        phi_f += sfi * this->fluid_.nphi[nid];
                        phi_s += sfi * this->solid_.nphi[nid];
                        grad_phi_f[0] += dsfi1 * this->fluid_.nphi[nid];
                        grad_phi_f[1] += dsfi2 * this->fluid_.nphi[nid];
                        grad_phi_f[2] += dsfi3 * this->fluid_.nphi[nid];
                        grad_phi_s[0] += dsfi1 * this->solid_.nphi[nid];
                        grad_phi_s[1] += dsfi2 * this->solid_.nphi[nid];
                        grad_phi_s[2] += dsfi3 * this->solid_.nphi[nid];
                    }
                    std::array<double, 3> grad_phi;
                    for (int i = 0; i < 3; i++) { grad_phi[i] = phi_s * grad_phi_f[i] - phi_f * grad_phi_s[i]; }
                    double norm_grad_phi = NormVec3(grad_phi);

                    for (int ni = 0; ni < nenode; ni++) {
                        int nid = ncm[ni];
                        double sfi = sf[ni];
                        this->nlm_lump_local[nid] += sfi * volp * norm_grad_phi;
                    }
                }
            }
        }
    }

    VectorAssign(cmesh.nodec, this->nlm_lump);
    this->nlm_lump = this->nlm_lump_local;

    NodeVarComm(this->grid_.part, this->nlm_lump, 0);

    return;
}

void MPMMPMMonolithicFSI::CorrectFluidPenetration() {
    const Mesh &mesh = this->grid_.mesh;
    const ControlMesh &cmesh = this->grid_.cmesh;
    const Partition &part = this->grid_.part;

    int nenode;
    std::vector<int> ncm;
    std::vector<double> sf;
    std::vector<std::array<double, 3>> dsf;

    std::vector<double> final_phi(cmesh.nodec, 0.0e0);
    for (int pid = 0; pid < this->solid_.num; pid++) {
        int cell;
        std::array<double, 3> xyp = this->solid_.coord[pid];
        if (!LocateLocalElement(mesh, xyp, cell)) continue;
        MakeSF(this->grid_, cell, xyp, ncm, nenode, sf, dsf);
        for (int ni = 0; ni < nenode; ni++) {
            const int nid = ncm[ni];
            const double sfi = sf[ni];
            this->solid_.StandardVarP2G(pid, nid, sfi, this->solid_.vol, final_phi);
        }
    }

    NodeVarComm(this->grid_.part, final_phi, 0);

    for (int n = 0; n < cmesh.nodec; ++n) { final_phi[n] = std::clamp(final_phi[n] / cmesh.nvol[n], 0.0, 1.0); }
    const interface_geometry::InterfaceSDF interface(this->grid_, std::move(final_phi));

    // Half the fluid particle spacing; one-element directions hold a single particle layer.
    int nactive = 0;
    double layer = 1.0e0;
    for (int d = 0; d < 3; ++d) {
        if (mesh.xyelemw[d] > 1) {
            ++nactive;
        } else {
            layer *= mesh.dxy[d];
        }
    }
    auto clearance = [&](double vol) { return 0.5e0 * std::pow(vol / layer, 1.0e0 / double(nactive)); };

    const auto &regions = part.regions;
    std::vector<std::vector<int>> send_ids(nprocs);
    for (int pid = 0; pid < this->fluid_.num; ++pid) {
        auto &point = this->fluid_.coord[pid];
        int cell;
        if (LocateLocalElement(mesh, point, cell)) {
            std::array<double, 3> pushed_point;
            if (interface.PushOutPoint(point, clearance(this->fluid_.vol[pid]), pushed_point)) { point = pushed_point; }
            continue;
        }
        std::array<int, 3> global_cell;
        if (!LocateGlobalElement(mesh, point, global_cell)) continue;
        for (int rank = 0; rank < nprocs; ++rank) {
            const auto &region = regions[rank];
            if (global_cell[0] >= region.elem_min[0] && global_cell[0] <= region.elem_max[0] &&
                global_cell[1] >= region.elem_min[1] && global_cell[1] <= region.elem_max[1] &&
                global_cell[2] >= region.elem_min[2] && global_cell[2] <= region.elem_max[2]) {
                send_ids[rank].push_back(pid);
                break;
            }
        }
    }

    ParticleCommunication query_comm;
    query_comm.nsp.resize(nprocs);
    query_comm.nrp.resize(nprocs);
    for (int rank = 0; rank < nprocs; ++rank) {
        query_comm.comm_ranks.push_back(rank);
        query_comm.nsp[rank] = send_ids[rank].size();
    }
    MPI_Alltoall(query_comm.nsp.data(), 1, MPI_INT, query_comm.nrp.data(), 1, MPI_INT, MPI_COMM_WORLD);

    std::vector<int> query_particles;
    std::vector<std::array<double, 3>> send, receive;
    std::vector<double> send_clear, receive_clear;
    int receive_count = 0;
    for (int rank = 0; rank < nprocs; ++rank) {
        for (int pid : send_ids[rank]) {
            query_particles.push_back(pid);
            send.push_back(this->fluid_.coord[pid]);
            send_clear.push_back(clearance(this->fluid_.vol[pid]));
        }
        receive_count += query_comm.nrp[rank];
    }
    receive.resize(receive_count);
    receive_clear.resize(receive_count);
    query_comm.PointVarSendrecv(send, receive, 1);
    query_comm.PointVarSendrecv(send_clear, receive_clear, 1);
    for (int i = 0; i < receive_count; ++i) {
        std::array<double, 3> pushed_point;
        if (interface.PushOutPoint(receive[i], receive_clear[i], pushed_point)) { receive[i] = pushed_point; }
    }

    // Reply in the same peer order, with the communication counts reversed.
    std::swap(query_comm.nsp, query_comm.nrp);
    query_comm.PointVarSendrecv(receive, send, 1);
    for (std::size_t i = 0; i < query_particles.size(); ++i) {
        this->fluid_.coord[query_particles[i]] = send[i];
    }

    return;
}
