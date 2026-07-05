#include <catch2/catch_all.hpp>

#include <cmath>
#include <set>

#include "libslic3r/libslic3r.h"
#include "libslic3r/BridgeDetector.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Polygon.hpp"

using namespace Slic3r;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

static const coord_t test_spacing = coord_t(scale_(0.4));

static Polygon circle_polygon(double radius, int num_points = 180)
{
    Polygon out;
    out.points.reserve(num_points);
    for (int i = 0; i < num_points; ++ i) {
        double a = 2. * M_PI * double(i) / double(num_points);
        out.points.push_back(Point::new_scale(radius * cos(a), radius * sin(a)));
    }
    return out;
}

static ExPolygon rectangle_expolygon(double x0, double y0, double x1, double y1)
{
    Polygon contour{{ Point::new_scale(x0, y0), Point::new_scale(x1, y0), Point::new_scale(x1, y1), Point::new_scale(x0, y1) }};
    return ExPolygon(contour);
}

// A 2 mm wide anchor frame around the whole bridge outline.
static Polygons frame_anchors(const ExPolygon &bridge, double width = 2.)
{
    Polygons bridge_polys = to_polygons(bridge);
    return diff(expand(bridge_polys, float(scale_(width))), bridge_polys);
}

static double pieces_area(const std::vector<std::pair<ExPolygon, double>> &pieces)
{
    double out = 0.;
    for (const auto &piece : pieces)
        out += piece.first.area();
    return out;
}

static double worst_piece_span(const std::vector<std::pair<ExPolygon, double>> &pieces, const Polygons &anchors)
{
    double out = 0.;
    for (const auto &piece : pieces)
        out = std::max(out, bridge_unsupported_span(piece.first, anchors, piece.second, test_spacing));
    return out;
}

// Angle folded to [0, PI) - bridging lines have no orientation.
static double folded_angle(double angle)
{
    double out = std::fmod(angle, M_PI);
    if (out < 0.)
        out += M_PI;
    return out;
}

// The angle and worst span the region gets without any splitting (single direction, as today).
static std::pair<double, double> unsplit_angle_and_span(const ExPolygon &bridge, const Polygons &anchors)
{
    AdaptiveBridgeSplitParams params;
    params.spacing   = test_spacing;
    params.max_depth = 0;
    auto single = split_bridge_for_directions(bridge, anchors, params);
    REQUIRE(single.size() == 1);
    return { single.front().second, bridge_unsupported_span(bridge, anchors, single.front().second, test_spacing) };
}

TEST_CASE("Adaptive bridge split: ring gets a radial fan", "[BridgeSplit]")
{
    // Annulus R15..R20 anchored on the inner disk and on an outer rim: the ideal bridging
    // is a radial fan of short lines, a single direction has to bridge long tangent chords.
    ExPolygon ring(circle_polygon(20.));
    Polygon   hole = circle_polygon(15.);
    hole.reverse();
    ring.holes.push_back(hole);
    Polygons anchors{ circle_polygon(15.) };
    append(anchors, diff(Polygons{ circle_polygon(25.) }, Polygons{ circle_polygon(20.) }));

    auto [unsplit_angle, unsplit_span] = unsplit_angle_and_span(ring, anchors);
    // Sanity: one global direction must bridge chords much longer than the 5 mm ring width.
    REQUIRE(unsplit_span > scale_(20.));

    AdaptiveBridgeSplitParams params;
    params.spacing = test_spacing;
    auto pieces = split_bridge_for_directions(ring, anchors, params);

    REQUIRE(pieces.size() >= 8);
    REQUIRE_THAT(pieces_area(pieces), WithinRel(ring.area(), 1e-3));
    // Radial sectors bridge the 5 mm ring width instead of long tangent chords.
    REQUIRE(worst_piece_span(pieces, anchors) <= 0.6 * unsplit_span);
    // The piece directions must fan around instead of sharing one global direction.
    std::set<int> direction_bins;
    for (const auto &piece : pieces)
        direction_bins.insert(int(folded_angle(piece.second) / (M_PI / 8.)) % 8);
    REQUIRE(direction_bins.size() >= 4);
}

TEST_CASE("Adaptive bridge split: plain rectangle stays whole", "[BridgeSplit]")
{
    ExPolygon rect    = rectangle_expolygon(0., 0., 50., 20.);
    Polygons  anchors = frame_anchors(rect);

    AdaptiveBridgeSplitParams params;
    params.spacing = test_spacing;
    auto pieces = split_bridge_for_directions(rect, anchors, params);

    // A rectangle bridged across its narrow side cannot be improved by splitting.
    REQUIRE(pieces.size() == 1);
    REQUIRE_THAT(pieces.front().first.area(), WithinRel(rect.area(), 1e-6));
    // Bridging lines run across the narrow (20 mm) side, i.e. along the Y axis.
    REQUIRE_THAT(folded_angle(pieces.front().second), WithinAbs(M_PI / 2., 0.27));
}

TEST_CASE("Adaptive bridge split: L shape never regresses", "[BridgeSplit]")
{
    ExPolygons l_shape = union_ex(union_(to_polygons(rectangle_expolygon(0., 0., 40., 10.)),
                                         to_polygons(rectangle_expolygon(0., 0., 10., 40.))));
    REQUIRE(l_shape.size() == 1);
    Polygons anchors = frame_anchors(l_shape.front());

    auto [unsplit_angle, unsplit_span] = unsplit_angle_and_span(l_shape.front(), anchors);

    AdaptiveBridgeSplitParams params;
    params.spacing = test_spacing;
    auto pieces = split_bridge_for_directions(l_shape.front(), anchors, params);

    REQUIRE(! pieces.empty());
    REQUIRE_THAT(pieces_area(pieces), WithinRel(l_shape.front().area(), 1e-3));
    double worst = worst_piece_span(pieces, anchors);
    // Guaranteed: splitting never leaves the bridge worse than the single global direction.
    REQUIRE(worst <= unsplit_span + scale_(0.01));
    if (pieces.size() > 1)
        // And when it does split, it must be because the split is a real improvement.
        REQUIRE(worst <= params.improvement_ratio * unsplit_span + scale_(0.01));
}

TEST_CASE("Adaptive bridge split: U strip splits into locally bridged pieces", "[BridgeSplit]")
{
    ExPolygons u_shape = union_ex(diff(to_polygons(rectangle_expolygon(0., 0., 40., 40.)),
                                       to_polygons(rectangle_expolygon(10., 10., 30., 40.))));
    REQUIRE(u_shape.size() == 1);
    Polygons anchors = frame_anchors(u_shape.front());

    auto [unsplit_angle, unsplit_span] = unsplit_angle_and_span(u_shape.front(), anchors);
    // Sanity: any single direction has to bridge one 40 mm long leg or the 40 mm bottom.
    REQUIRE(unsplit_span > scale_(30.));

    AdaptiveBridgeSplitParams params;
    params.spacing = test_spacing;
    auto pieces = split_bridge_for_directions(u_shape.front(), anchors, params);

    REQUIRE(pieces.size() >= 2);
    REQUIRE_THAT(pieces_area(pieces), WithinRel(u_shape.front().area(), 1e-3));
    REQUIRE(worst_piece_span(pieces, anchors) <= params.improvement_ratio * unsplit_span);
}

TEST_CASE("Adaptive bridge split: degenerate inputs are safe", "[BridgeSplit]")
{
    AdaptiveBridgeSplitParams params;
    params.spacing = test_spacing;

    SECTION("no anchors at all") {
        ExPolygon ring(circle_polygon(20.));
        Polygon   hole = circle_polygon(15.);
        hole.reverse();
        ring.holes.push_back(hole);

        std::vector<std::pair<ExPolygon, double>> pieces;
        REQUIRE_NOTHROW(pieces = split_bridge_for_directions(ring, Polygons{}, params));
        REQUIRE(! pieces.empty());
        REQUIRE_THAT(pieces_area(pieces), WithinRel(ring.area(), 1e-3));
        for (const auto &piece : pieces)
            REQUIRE(piece.second >= 0.);
    }

    SECTION("tiny bridge") {
        ExPolygon tiny    = rectangle_expolygon(0., 0., 1., 1.);
        Polygons  anchors = frame_anchors(tiny);
        auto pieces = split_bridge_for_directions(tiny, anchors, params);
        REQUIRE(pieces.size() == 1);
        REQUIRE(pieces.front().second >= 0.);
    }

    SECTION("deterministic output") {
        ExPolygon ring(circle_polygon(20.));
        Polygon   hole = circle_polygon(15.);
        hole.reverse();
        ring.holes.push_back(hole);
        Polygons anchors{ circle_polygon(15.) };
        append(anchors, diff(Polygons{ circle_polygon(25.) }, Polygons{ circle_polygon(20.) }));

        auto first  = split_bridge_for_directions(ring, anchors, params);
        auto second = split_bridge_for_directions(ring, anchors, params);
        REQUIRE(first.size() == second.size());
        for (size_t i = 0; i < first.size(); ++ i) {
            REQUIRE(first[i].second == second[i].second);
            REQUIRE(first[i].first.contour.size() == second[i].first.contour.size());
        }
    }
}
