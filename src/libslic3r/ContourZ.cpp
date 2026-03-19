#include "Exception.hpp"
#include "ExtrusionEntity.hpp"
#include "ExtrusionEntityCollection.hpp"
#include "Layer.hpp"
#include "Print.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

namespace Slic3r {

static bool is_target_role(const ExtrusionRole role)
{
    return role == erTopSolidInfill || role == erIroning || role == erExternalPerimeter || role == erPerimeter || role == erMixed;
}

static double follow_slope_down(const double angle_rad, const double dist)
{
    return -dist * std::sin(angle_rad);
}

static double slope_from_normal(const Eigen::Vector3d &normal)
{
    Eigen::Vector3d n = normal.normalized();
    return std::acos(std::abs(n.z()));
}

static double calculate_delta_mm(const LayerRegion &region, const sla::IndexedMesh &mesh, const ExtrusionPath &path, const Point &pt)
{
    const Layer *layer = region.layer();
    const coordf_t mesh_z = layer->print_z + mesh.ground_level();
    const coordf_t min_z = layer->object()->config().zaa_min_z;

    const double x = unscale_(pt.x());
    const double y = unscale_(pt.y());

    const sla::IndexedMesh::hit_result hit_up = mesh.query_ray_hit({x, y, mesh_z}, {0.0, 0.0, 1.0});
    const sla::IndexedMesh::hit_result hit_down = mesh.query_ray_hit({x, y, mesh_z}, {0.0, 0.0, -1.0});

    if (!hit_up.is_hit() && !hit_down.is_hit())
        return 0.0;

    const bool use_up = !hit_down.is_hit() || (hit_up.is_hit() && hit_up.distance() < hit_down.distance());
    double d = use_up ? hit_up.distance() : -hit_down.distance();
    const Vec3d &normal = use_up ? hit_up.normal() : hit_down.normal();

    const double height = layer->height;
    double max_up = min_z;
    double min_down = -(height - min_z);
    const bool ironing = path.role() == erIroning;
    if (ironing) {
        max_up = height;
        min_down = -(height + 0.1);
    }

    const double minimize_angle = region.region().config().zaa_minimize_perimeter_height;
    const double half_width = path.width / 2.0;
    const double slope_rad = slope_from_normal(normal);
    const double slope_degrees = slope_rad * 180.0 / M_PI;

    if (d > min_down && minimize_angle > 0 && minimize_angle < slope_degrees && path.role() == erExternalPerimeter) {
        double adjustment = follow_slope_down(slope_rad, half_width);
        if (adjustment > 0)
            adjustment = 0;
        d += adjustment;
        if (d < min_down)
            d = min_down;
    }

    double out = d;
    if (out > max_up + 0.03 || out < min_down) {
        out = 0;
    } else if (out > max_up) {
        out = max_up;
    }

    if (path.role() == erExternalPerimeter && out > 0) {
        out = 0;
    }

    return out;
}

static ExtrusionPathSloped::Slope to_slope(const ExtrusionPath &path, const double d)
{
    const double h = std::max<double>(path.height, 1e-6);
    double z_ratio = (h + d) / h;
    z_ratio = std::clamp(z_ratio, 0.05, 2.0);
    double e_ratio = std::clamp(z_ratio, 0.05, 2.0);
    return { z_ratio, e_ratio };
}

static bool contour_path(const LayerRegion &region, const sla::IndexedMesh &mesh, const ExtrusionPath &path, ExtrusionEntityCollection &out)
{
    if (region.region().config().zaa_region_disable)
        return false;
    if (!is_target_role(path.role()))
        return false;
    if (path.polyline.points.size() < 2)
        return false;

    const Points &pts = path.polyline.points;
    // ZAA reference uses dense sampling for visible surface conformity.
    constexpr double sample_step_mm = 0.1;
    Points sampled_pts;
    sampled_pts.reserve(pts.size() * 2);
    sampled_pts.push_back(pts.front());
    for (size_t i = 0; i + 1 < pts.size(); ++i) {
        const Point &a = pts[i];
        const Point &b = pts[i + 1];
        if (a == b)
            continue;
        const Line seg(a, b);
        const double len_mm = unscale<double>(seg.length());
        const int steps = std::max(1, int(std::ceil(len_mm / sample_step_mm)));
        const Vec2d av = a.cast<double>();
        const Vec2d bv = b.cast<double>();
        for (int s = 1; s <= steps; ++s) {
            const double t = double(s) / double(steps);
            const Vec2d pv = av + (bv - av) * t;
            const Point p(coord_t(std::llround(pv.x())), coord_t(std::llround(pv.y())));
            if (p != sampled_pts.back())
                sampled_pts.push_back(p);
        }
    }
    if (sampled_pts.size() < 2)
        return false;

    std::vector<double> deltas;
    deltas.reserve(sampled_pts.size());
    bool has_contour = false;
    for (const Point &pt : sampled_pts) {
        const double d = calculate_delta_mm(region, mesh, path, pt);
        if (std::abs(d) > EPSILON)
            has_contour = true;
        deltas.push_back(d);
    }

    if (!has_contour)
        return false;

    // Build sloped sub-segments only where geometry is valid and non-degenerate.
    for (size_t i = 0; i + 1 < sampled_pts.size(); ++i) {
        if (sampled_pts[i] == sampled_pts[i + 1])
            continue;
        Polyline seg;
        seg.points.push_back(sampled_pts[i]);
        seg.points.push_back(sampled_pts[i + 1]);
        if (!seg.is_valid())
            continue;

        ExtrusionPath base(path.role(), path.mm3_per_mm, path.width, path.height, path.is_force_no_extrusion());
        base.polyline = std::move(seg);
        base.inset_idx = path.inset_idx;
        if (!path.can_reverse())
            base.set_reverse();

        out.entities.emplace_back(new ExtrusionPathSloped(
            std::move(base),
            to_slope(path, deltas[i]),
            to_slope(path, deltas[i + 1])));
    }
    if (out.entities.empty())
        return false;
    return true;
}

static void contour_collection(LayerRegion &region, const sla::IndexedMesh &mesh, ExtrusionEntityCollection &collection)
{
    for (size_t i = 0; i < collection.entities.size(); ++i) {
        ExtrusionEntity *entity = collection.entities[i];

        if (auto *child = dynamic_cast<ExtrusionEntityCollection *>(entity)) {
            contour_collection(region, mesh, *child);
            continue;
        }

        if (dynamic_cast<ExtrusionPathSloped *>(entity) != nullptr || dynamic_cast<ExtrusionLoopSloped *>(entity) != nullptr)
            continue;

        if (auto *path = dynamic_cast<ExtrusionPath *>(entity)) {
            ExtrusionEntityCollection replacement;
            if (contour_path(region, mesh, *path, replacement))
                collection.replace(i, replacement);
            continue;
        }

        if (auto *multi = dynamic_cast<ExtrusionMultiPath *>(entity)) {
            ExtrusionEntityCollection replacement;
            for (const ExtrusionPath &p : multi->paths) {
                ExtrusionEntityCollection tmp;
                if (contour_path(region, mesh, p, tmp)) {
                    replacement.append(std::move(tmp.entities));
                } else {
                    replacement.entities.emplace_back(new ExtrusionPath(p));
                }
            }
            collection.replace(i, replacement);
            continue;
        }

        if (auto *loop = dynamic_cast<ExtrusionLoop *>(entity)) {
            ExtrusionEntityCollection replacement;
            for (const ExtrusionPath &p : loop->paths) {
                ExtrusionEntityCollection tmp;
                if (contour_path(region, mesh, p, tmp)) {
                    replacement.append(std::move(tmp.entities));
                } else {
                    replacement.entities.emplace_back(new ExtrusionPath(p));
                }
            }
            collection.replace(i, replacement);
            continue;
        }
    }
}

void Layer::make_contour_z(const sla::IndexedMesh &mesh)
{
    for (LayerRegion *region : this->regions()) {
        contour_collection(*region, mesh, region->fills);
        contour_collection(*region, mesh, region->perimeters);
    }
}

} // namespace Slic3r
