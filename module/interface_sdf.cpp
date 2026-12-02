#include "interface_sdf.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "module/cal_mat.h"
#include "module/mesh.h"
#include "module/shape_function.h"

namespace interface_geometry {

InterfaceSDF::InterfaceSDF(const Grid &grid, std::vector<double> solid_phi)
    : grid_(grid), solid_phi_(std::move(solid_phi)) {}

double InterfaceSDF::Evaluate(const std::array<double, 3> &point, std::array<double, 3> &gradient) const {
    gradient = {};
    for (double coordinate : point) {
        if (!std::isfinite(coordinate)) { return std::numeric_limits<double>::quiet_NaN(); }
    }

    int cell;
    if (!LocateLocalElement(this->grid_.mesh, point, cell)) return 0.0;

    int count;
    std::vector<int> nodes;
    std::vector<double> sf;
    std::vector<std::array<double, 3>> dsf;
    MakeSF(this->grid_, cell, point, nodes, count, sf, dsf);

    // Subtract the target before interpolation to preserve constant levels.
    double level = 0.0;
    for (int i = 0; i < count; ++i) {
        const double value = this->solid_phi_[nodes[i]] - 0.5;
        level += sf[i] * value;
        for (int d = 0; d < 3; ++d) { gradient[d] += dsf[i][d] * value; }
    }
    return 0.5 + level;
}

bool InterfaceSDF::PushOutPoint(const std::array<double, 3> &point, double clearance,
                                std::array<double, 3> &pushed_point) const {
    std::array<double, 3> gradient;
    const double level = this->Evaluate(point, gradient) - 0.5;

    const double gradient_norm = std::sqrt(DotVec3(gradient, gradient));
    const Mesh &mesh = this->grid_.mesh;
    const double min_spacing = *std::min_element(mesh.dxy.begin(), mesh.dxy.end());
    if (!std::isfinite(gradient_norm) || gradient_norm <= 1.0e-12 / min_spacing) return false;

    // Depth inside the clearance surface: linearized distance past phi=0.5 plus the clearance.
    const double depth = level / gradient_norm + clearance;
    if (!(depth > 0.0)) return false;

    const double scale = depth / gradient_norm;
    for (int d = 0; d < 3; ++d) {
        pushed_point[d] = std::clamp(point[d] - scale * gradient[d], mesh.xyminw[d], mesh.xymaxw[d]);
    }
    return true;
}

} // namespace interface_geometry
