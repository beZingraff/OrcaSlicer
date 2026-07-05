#include "BridgeDetector.hpp"
#include "ClipperUtils.hpp"
#include "Geometry.hpp"
#include <algorithm>

namespace Slic3r {

BridgeDetector::BridgeDetector(
    ExPolygon         _expolygon,
    const ExPolygons &_lower_slices, 
    coord_t           _spacing) :
    // The original infill polygon, not inflated.
    expolygons(expolygons_owned),
    // All surfaces of the object supporting this region.
    lower_slices(_lower_slices),
    spacing(_spacing)
{
    this->expolygons_owned.push_back(std::move(_expolygon));
    initialize();
}

BridgeDetector::BridgeDetector(
    const ExPolygons  &_expolygons,
    const ExPolygons  &_lower_slices,
    coord_t            _spacing) : 
    // The original infill polygon, not inflated.
    expolygons(_expolygons),
    // All surfaces of the object supporting this region.
    lower_slices(_lower_slices),
    spacing(_spacing)
{
    initialize();
}

void BridgeDetector::initialize()
{
    // 5 degrees stepping
    this->resolution = PI/36.0; 
    // output angle not known
    this->angle = -1.;

    // Outset our bridge by an arbitrary amout; we'll use this outer margin for detecting anchors.
    Polygons grown = offset(this->expolygons, float(this->spacing));
    
    // Detect possible anchoring edges of this bridging region.
    // Detect what edges lie on lower slices by turning bridge contour and holes
    // into polylines and then clipping them with each lower slice's contour.
    // Currently _edges are only used to set a candidate direction of the bridge (see bridge_direction_candidates()).
	Polygons contours;
	contours.reserve(this->lower_slices.size());
	for (const ExPolygon &expoly : this->lower_slices)
		contours.push_back(expoly.contour);
    this->_edges = intersection_pl(to_polylines(grown), contours);
    
    #ifdef SLIC3R_DEBUG
    printf("  bridge has %zu support(s)\n", this->_edges.size());
    #endif
    
    // detect anchors as intersection between our bridge expolygon and the lower slices
    // safety offset required to avoid Clipper from detecting empty intersection while Boost actually found some edges
    this->_anchor_regions = intersection_ex(grown, union_safety_offset(this->lower_slices));
    
    /*
    if (0) {
        require "Slic3r/SVG.pm";
        Slic3r::SVG::output("bridge.svg",
            expolygons      => [ $self->expolygon ],
            red_expolygons  => $self->lower_slices,
            polylines       => $self->_edges,
        );
    }
    */
}

bool BridgeDetector::detect_angle(double bridge_direction_override)
{
    if (this->_edges.empty() || this->_anchor_regions.empty()) 
        // The bridging region is completely in the air, there are no anchors available at the layer below.
        return false;

    std::vector<BridgeDirection> candidates;
    if (bridge_direction_override == 0.) {
        std::vector<double> angles = bridge_direction_candidates();
        candidates.reserve(angles.size());
        for (size_t i = 0; i < angles.size(); ++ i)
            candidates.emplace_back(BridgeDirection(angles[i]));
    } else
        candidates.emplace_back(BridgeDirection(bridge_direction_override));
    
    /*  Outset the bridge expolygon by half the amount we used for detecting anchors;
        we'll use this one to clip our test lines and be sure that their endpoints
        are inside the anchors and not on their contours leading to false negatives. */
    Polygons clip_area = offset(this->expolygons, 0.5f * float(this->spacing));
    
    /*  we'll now try several directions using a rudimentary visibility check:
        bridge in several directions and then sum the length of lines having both
        endpoints within anchors */
        
    bool have_coverage = false;
    for (size_t i_angle = 0; i_angle < candidates.size(); ++ i_angle)
    {
        const double angle = candidates[i_angle].angle;

        Lines lines;
        {
            // Get an oriented bounding box around _anchor_regions.
            BoundingBox bbox = get_extents_rotated(this->_anchor_regions, - angle);
            // Cover the region with line segments.
            lines.reserve((bbox.max(1) - bbox.min(1) + this->spacing) / this->spacing);
            double s = sin(angle);
            double c = cos(angle);
            //FIXME Vojtech: The lines shall be spaced half the line width from the edge, but then 
            // some of the test cases fail. Need to adjust the test cases then?
//            for (coord_t y = bbox.min(1) + this->spacing / 2; y <= bbox.max(1); y += this->spacing)
            for (coord_t y = bbox.min(1); y <= bbox.max(1); y += this->spacing)
                lines.push_back(Line(
                    Point((coord_t)round(c * bbox.min(0) - s * y), (coord_t)round(c * y + s * bbox.min(0))),
                    Point((coord_t)round(c * bbox.max(0) - s * y), (coord_t)round(c * y + s * bbox.max(0)))));
        }

        double total_length = 0;
        double max_length = 0;
        {
            Lines clipped_lines = intersection_ln(lines, clip_area);
            size_t archored_line_num = 0;
            for (size_t i = 0; i < clipped_lines.size(); ++i) {
                const Line &line = clipped_lines[i];
                if (expolygons_contain(this->_anchor_regions, line.a) && expolygons_contain(this->_anchor_regions, line.b)) {
                    // This line could be anchored.
                    double len = line.length();
                    total_length += len;
                    max_length = std::max(max_length, len);
                    archored_line_num++;
                }
            }
            if (clipped_lines.size() > 0 && archored_line_num > 0) {
                candidates[i_angle].archored_percent = (double)archored_line_num / (double)clipped_lines.size();
            }
        }
        if (total_length == 0.)
            continue;

        have_coverage = true;
        // Sum length of bridged lines.
        candidates[i_angle].coverage = total_length;
        /*  The following produces more correct results in some cases and more broken in others.
            TODO: investigate, as it looks more reliable than line clipping. */
        // $directions_coverage{$angle} = sum(map $_->area, @{$self->coverage($angle)}) // 0;
        // max length of bridged lines
        candidates[i_angle].max_length = max_length;
    }

    // if no direction produced coverage, then there's no bridge direction
    if (! have_coverage)
        return false;
    
    // sort directions by coverage - most coverage first
    std::sort(candidates.begin(), candidates.end());
    
    // if any other direction is within extrusion width of coverage, prefer it if shorter
    // TODO: There are two options here - within width of the angle with most coverage, or within width of the currently perferred?
    size_t i_best = 0;
//    for (size_t i = 1; i < candidates.size() && abs(candidates[i_best].archored_percent - candidates[i].archored_percent) < EPSILON; ++ i)
    for (size_t i = 1; i < candidates.size() && candidates[i_best].coverage - candidates[i].coverage < this->spacing; ++ i)
        if (candidates[i].max_length < candidates[i_best].max_length)
            i_best = i;

    this->angle = candidates[i_best].angle;
    if (this->angle >= PI)
        this->angle -= PI;
    
    #ifdef SLIC3R_DEBUG
    printf("  Optimal infill angle is %d degrees\n", (int)Slic3r::Geometry::rad2deg(this->angle));
    #endif
    
    return true;
}

std::vector<double> BridgeDetector::bridge_direction_candidates() const
{
    // we test angles according to configured resolution
    std::vector<double> angles;
    for (int i = 0; i <= PI/this->resolution; ++i)
        angles.push_back(i * this->resolution);
    
    // we also test angles of each bridge contour
    {
        Lines lines = to_lines(this->expolygons);
        for (Lines::const_iterator line = lines.begin(); line != lines.end(); ++line)
            angles.push_back(line->direction());
    }
    
    /*  we also test angles of each open supporting edge
        (this finds the optimal angle for C-shaped supports) */
    for (const Polyline &edge : this->_edges)
        if (edge.first_point() != edge.last_point())
            angles.push_back(Line(edge.first_point(), edge.last_point()).direction());
    
    // remove duplicates
    double min_resolution = PI/180.0;  // 1 degree
    std::sort(angles.begin(), angles.end());
    for (size_t i = 1; i < angles.size(); ++i) {
        if (Slic3r::Geometry::directions_parallel(angles[i], angles[i-1], min_resolution)) {
            angles.erase(angles.begin() + i);
            --i;
        }
    }
    /*  compare first value with last one and remove the greatest one (PI) 
        in case they are parallel (PI, 0) */
    if (Slic3r::Geometry::directions_parallel(angles.front(), angles.back(), min_resolution))
        angles.pop_back();

    return angles;
}

/*
static void get_trapezoids(const ExPolygon &expoly, Polygons* polygons) const
{
    ExPolygons expp;
    expp.push_back(expoly);
    boost::polygon::get_trapezoids(*polygons, expp);
}

void ExPolygon::get_trapezoids(ExPolygon clone, Polygons* polygons, double angle) const
{
    clone.rotate(PI/2 - angle, Point(0,0));
    clone.get_trapezoids(polygons);
    for (Polygons::iterator polygon = polygons->begin(); polygon != polygons->end(); ++polygon)
        polygon->rotate(-(PI/2 - angle), Point(0,0));
}
*/

// This algorithm may return more trapezoids than necessary
// (i.e. it may break a single trapezoid in several because
// other parts of the object have x coordinates in the middle)
static void get_trapezoids2(const ExPolygon& expoly, Polygons* polygons)
{
    Polygons     src_polygons = to_polygons(expoly);
    // get all points of this ExPolygon
    const Points pp = to_points(src_polygons);

    // build our bounding box
    BoundingBox bb(pp);

    // get all x coordinates
    std::vector<coord_t> xx;
    xx.reserve(pp.size());
    for (Points::const_iterator p = pp.begin(); p != pp.end(); ++p)
        xx.push_back(p->x());
    std::sort(xx.begin(), xx.end());

    // find trapezoids by looping from first to next-to-last coordinate
    Polygons rectangle;
    rectangle.emplace_back(Polygon());
    for (std::vector<coord_t>::const_iterator x = xx.begin(); x != xx.end()-1; ++x) {
        coord_t next_x = *(x + 1);
        if (*x != next_x) {
            // intersect with rectangle
            // append results to return value
            rectangle.front() = { { *x, bb.min.y() }, { next_x, bb.min.y() }, { next_x, bb.max.y() }, { *x, bb.max.y() } };
            polygons_append(*polygons, intersection(rectangle, src_polygons));
        }
    }
}

static void get_trapezoids2(const ExPolygon &expoly, Polygons* polygons, double angle)
{
    ExPolygon clone = expoly;
    clone.rotate(PI/2 - angle, Point(0,0));
    get_trapezoids2(clone, polygons);
    for (Polygon &polygon : *polygons)
        polygon.rotate(-(PI/2 - angle), Point(0,0));
}



void get_trapezoids3_half(const ExPolygon& expoly, Polygons* polygons, float spacing)
{

    // get all points of this ExPolygon
    Points pp = to_points(expoly);

    if (pp.empty()) return;

    // build our bounding box
    BoundingBox bb(pp);

    // get all x coordinates
    coord_t min_x = pp[0].x(), max_x = pp[0].x();
    std::vector<coord_t> xx;
    for (Points::const_iterator p = pp.begin(); p != pp.end(); ++p) {
        if (min_x > p->x()) min_x = p->x();
        if (max_x < p->x()) max_x = p->x();
    }
    for (coord_t x = min_x; x < max_x - (coord_t)(spacing / 2); x += (coord_t)spacing) {
        xx.push_back(x);
    }
    xx.push_back(max_x);
    //std::sort(xx.begin(), xx.end());

    // find trapezoids by looping from first to next-to-last coordinate
    for (std::vector<coord_t>::const_iterator x = xx.begin(); x != xx.end() - 1; ++x) {
        coord_t next_x = *(x + 1);
        if (*x == next_x) continue;

        // build rectangle
        Polygon poly;
        poly.points.resize(4);
        poly[0].x() = *x + (coord_t)spacing / 4;
        poly[0].y() = bb.min(1);
        poly[1].x() = next_x - (coord_t)spacing / 4;
        poly[1].y() = bb.min(1);
        poly[2].x() = next_x - (coord_t)spacing / 4;
        poly[2].y() = bb.max(1);
        poly[3].x() = *x + (coord_t)spacing / 4;
        poly[3].y() = bb.max(1);

        // intersect with this expolygon
        // append results to return value
        polygons_append(*polygons, intersection(Polygons{ poly }, to_polygons(expoly)));
    }
}

Polygons BridgeDetector::coverage(double angle, bool precise) const
{
    if (angle == -1)
        angle = this->angle;

    Polygons covered;

    if (angle != -1) {
        // Get anchors, convert them to Polygons and rotate them.
        Polygons anchors = to_polygons(this->_anchor_regions);
        polygons_rotate(anchors, PI / 2.0 - angle);
        //same for region which do not need bridging
        //Polygons supported_area = diff(this->lower_slices.expolygons, this->_anchor_regions, true);
        //polygons_rotate(anchors, PI / 2.0 - angle);

        for (ExPolygon expolygon : this->expolygons) {
            // Clone our expolygon and rotate it so that we work with vertical lines.
            expolygon.rotate(PI / 2.0 - angle);
            // Outset the bridge expolygon by half the amount we used for detecting anchors;
            // we'll use this one to generate our trapezoids and be sure that their vertices
            // are inside the anchors and not on their contours leading to false negatives.
            for (ExPolygon &expoly : offset_ex(expolygon, 0.5f * float(this->spacing))) {
                // Compute trapezoids according to a vertical orientation
                Polygons trapezoids;
                if (!precise) get_trapezoids2(expoly, &trapezoids, PI / 2);
                else get_trapezoids3_half(expoly, &trapezoids, float(this->spacing));
                for (Polygon &trapezoid : trapezoids) {
                    size_t n_supported = 0;
                    if (!precise) {
                        // not nice, we need a more robust non-numeric check
                        // imporvment 1: take into account when we go in the supported area.
                        for (const Line &supported_line : intersection_ln(trapezoid.lines(), anchors))
                            if (supported_line.length() >= this->spacing)
                                ++n_supported;
                    } else {
                        Polygons intersects = intersection(Polygons{trapezoid}, anchors);
                        n_supported = intersects.size();

                        if (n_supported >= 2) {
                            // trim it to not allow to go outside of the intersections
                            BoundingBox center_bound = intersects[0].bounding_box();
                            coord_t min_y = center_bound.center()(1), max_y = center_bound.center()(1);
                            for (Polygon &poly_bound : intersects) {
                                center_bound = poly_bound.bounding_box();
                                if (min_y > center_bound.center()(1)) min_y = center_bound.center()(1);
                                if (max_y < center_bound.center()(1)) max_y = center_bound.center()(1);
                            }
                            coord_t min_x = trapezoid[0](0), max_x = trapezoid[0](0);
                            for (Point &p : trapezoid.points) {
                                if (min_x > p(0)) min_x = p(0);
                                if (max_x < p(0)) max_x = p(0);
                            }
                            //add what get_trapezoids3 has removed (+EPSILON)
                            min_x -= (this->spacing / 4 + 1);
                            max_x += (this->spacing / 4 + 1);
                            coord_t mid_x = (min_x + max_x) / 2;
                            for (Point &p : trapezoid.points) {
                                if (p(1) < min_y) p(1) = min_y;
                                if (p(1) > max_y) p(1) = max_y;
                                if (p(0) > min_x && p(0) < mid_x) p(0) = min_x;
                                if (p(0) < max_x && p(0) > mid_x) p(0) = max_x;
                            }
                        }
                    }

                    if (n_supported >= 2) {
                        //add it
                        covered.push_back(std::move(trapezoid));
                    }
                }
            }
        }

        // Unite the trapezoids before rotation, as the rotation creates tiny gaps and intersections between the trapezoids
        // instead of exact overlaps.
        covered = union_(covered);
        // Intersect trapezoids with actual bridge area to remove extra margins and append it to result.
        polygons_rotate(covered, -(PI/2.0 - angle));
        //covered = intersection(this->expolygons, covered);
#if 0
        {
            my @lines = map @{$_->lines}, @$trapezoids;
            $_->rotate(-(PI/2 - $angle), [0,0]) for @lines;
            
            require "Slic3r/SVG.pm";
            Slic3r::SVG::output(
                "coverage_" . rad2deg($angle) . ".svg",
                expolygons          => [$self->expolygon],
                green_expolygons    => $self->_anchor_regions,
                red_expolygons      => $coverage,
                lines               => \@lines,
            );
        }
#endif
    }
    return covered;
}

/*  This method returns the bridge edges (as polylines) that are not supported
    but would allow the entire bridge area to be bridged with detected angle
    if supported too */
void
BridgeDetector::unsupported_edges(double angle, Polylines* unsupported) const
{
    if (angle == -1) angle = this->angle;
    if (angle == -1) return;

    Polygons grown_lower = offset(this->lower_slices, float(this->spacing));

    for (ExPolygons::const_iterator it_expoly = this->expolygons.begin(); it_expoly != this->expolygons.end(); ++ it_expoly) {    
        // get unsupported bridge edges (both contour and holes)
        Lines unsupported_lines = to_lines(diff_pl(to_polylines(*it_expoly), grown_lower));
        /*  Split into individual segments and filter out edges parallel to the bridging angle
            TODO: angle tolerance should probably be based on segment length and flow width,
            so that we build supports whenever there's a chance that at least one or two bridge
            extrusions would be anchored within such length (i.e. a slightly non-parallel bridging
            direction might still benefit from anchors if long enough)
            double angle_tolerance = PI / 180.0 * 5.0; */
        for (const Line &line : unsupported_lines)
            if (! Slic3r::Geometry::directions_parallel(line.direction(), angle)) {
                unsupported->emplace_back(Polyline());
                unsupported->back().points.emplace_back(line.a);
                unsupported->back().points.emplace_back(line.b);
            }
    }
    
    /*
    if (0) {
        require "Slic3r/SVG.pm";
        Slic3r::SVG::output(
            "unsupported_" . rad2deg($angle) . ".svg",
            expolygons          => [$self->expolygon],
            green_expolygons    => $self->_anchor_regions,
            red_expolygons      => union_ex($grown_lower),
            no_arrows           => 1,
            polylines           => \@bridge_edges,
            red_polylines       => $unsupported,
        );
    }
    */
}

Polylines
BridgeDetector::unsupported_edges(double angle) const
{
    Polylines pp;
    this->unsupported_edges(angle, &pp);
    return pp;
}

// Adaptive bridge direction.
// Recursively split a bridge region into pieces so that each piece gets its own, locally optimal
// bridging direction (radial fan over a ring, lines perpendicular to the local spine of a curved strip).
namespace {

// Anchors in the two representations the splitting needs. Slightly expanded, so that points and
// polylines exactly on the anchor boundary count as supported despite the integer rounding of Clipper.
struct BridgeSplitAnchors
{
    // Expanded by SCALED_EPSILON, for clipping (floating edge and over-air span extraction).
    Polygons   clip;
    // Expanded by a fraction of the line spacing, for classifying line ends as supported/floating.
    ExPolygons contain;
};

struct BridgeSplitPiece
{
    ExPolygon expolygon;
    double    angle;
    // Worst unsupported span of the piece at the piece's angle, dead end penalty included.
    double    worst_span;
};

// Measured quality of one bridging direction over a region.
struct BridgeSpanMeasure
{
    // Worst span over air, with the dead end penalty applied. std::numeric_limits<double>::max()
    // when the direction is unprintable (too much of the bridged length does not land on anchors).
    double worst_span { 0. };
    // Midpoint of the worst span, a good spot to cut the region at.
    Vec2d  worst_mid  { Vec2d::Zero() };
};

// Worst span of the bridging lines laid over the region at the given angle, measured over air only.
// A span not landing on an anchor counts once more per floating end: a bridging line dead-ending
// mid-air is worse than a longer one anchored on both sides. If dead ended lines make up more than
// dead_end_max_fraction of the total bridged length, the direction is deemed unprintable and a huge
// value is returned, so that such a piece can never win over properly anchored ones.
BridgeSpanMeasure region_worst_span(const ExPolygon &region, BridgeSplitAnchors &anchors, double angle, coord_t spacing, double dead_end_max_fraction)
{
    BridgeSpanMeasure out;
    if (region.contour.size() < 3)
        return out;
    Polygons region_polys = to_polygons(region);
    Lines    lines;
    {
        // Cover the rotated bounding box of the region with lines running along `angle`,
        // using the same rotation math as BridgeDetector::detect_angle().
        BoundingBox bbox = get_extents_rotated(region_polys, - angle);
        lines.reserve(size_t((bbox.max.y() - bbox.min.y() + spacing) / spacing) + 1);
        double s = sin(angle);
        double c = cos(angle);
        for (coord_t y = bbox.min.y(); y <= bbox.max.y(); y += spacing)
            lines.push_back(Line(
                Point((coord_t)round(c * bbox.min.x() - s * y), (coord_t)round(c * y + s * bbox.min.x())),
                Point((coord_t)round(c * bbox.max.x() - s * y), (coord_t)round(c * y + s * bbox.max.x()))));
    }
    double air_length = 0.;
    double dead_length = 0.;
    for (const Line &line : diff_ln(intersection_ln(lines, region_polys), anchors.clip)) {
        double span = line.length();
        int floating_ends = int(! expolygons_contain(anchors.contain, line.a)) + int(! expolygons_contain(anchors.contain, line.b));
        air_length += span;
        if (floating_ends > 0)
            dead_length += span;
        if (double effective = span * (1. + double(floating_ends)); effective > out.worst_span) {
            out.worst_span = effective;
            out.worst_mid  = 0.5 * (line.a.cast<double>() + line.b.cast<double>());
        }
    }
    if (dead_length > dead_end_max_fraction * air_length)
        out.worst_span = std::numeric_limits<double>::max();
    return out;
}

// Detected bridging direction of a region together with its measured quality.
struct BridgeDirectionMeasure
{
    double            angle { -1. };
    BridgeSpanMeasure measure;
};

// Detect the bridging direction of the region and measure its worst unsupported span.
// Considers the floating edge steered direction (parallel to unanchored boundary, so bridging lines
// of a split piece tend not to dead-end on the cut) and the PCA minor axis (shortest spans when
// anchored all around), keeping whichever measures better.
BridgeDirectionMeasure region_angle_and_span(const ExPolygon &region, BridgeSplitAnchors &anchors, const AdaptiveBridgeSplitParams &params)
{
    Polygons region_polys = to_polygons(region);
    Lines    floating_edges = to_lines(diff_pl(to_polylines(region), anchors.clip));
    auto [steered_dir, cost] = detect_bridging_direction(floating_edges, region_polys);
    BridgeDirectionMeasure best;
    best.angle   = M_PI + std::atan2(steered_dir.y(), steered_dir.x());
    best.measure = region_worst_span(region, anchors, best.angle, params.spacing, params.dead_end_max_fraction);
    if (! floating_edges.empty()) {
        // detect_bridging_direction() returned the floating edge steered direction; also try the PCA minor axis.
        auto [pc1, pc2] = compute_principal_components(region_polys);
        if (pc2 != Vec2f::Zero()) {
            Vec2d  pca_dir   = pc2.normalized().cast<double>();
            double pca_angle = M_PI + std::atan2(pca_dir.y(), pca_dir.x());
            BridgeSpanMeasure pca_measure = region_worst_span(region, anchors, pca_angle, params.spacing, params.dead_end_max_fraction);
            if (pca_measure.worst_span < best.measure.worst_span) {
                best.angle   = pca_angle;
                best.measure = pca_measure;
            }
        }
    }
    return best;
}

// Area weighted centroid of an expolygon (signed areas make the holes subtract automatically).
// A straight line through the area centroid always intersects the region, even if the centroid
// itself lies in a hole (ring) or outside the contour (L shape).
Vec2d expolygon_centroid(const ExPolygon &expolygon)
{
    double area_sum = 0.;
    Vec2d  moment   = Vec2d::Zero();
    auto accumulate = [&area_sum, &moment](const Polygon &poly) {
        if (poly.points.size() >= 3)
            if (double a = poly.area(); std::abs(a) > 0.) {
                moment   += poly.centroid().cast<double>() * a;
                area_sum += a;
            }
    };
    accumulate(expolygon.contour);
    for (const Polygon &hole : expolygon.holes)
        accumulate(hole);
    if (std::abs(area_sum) <= 0.)
        return get_extents(expolygon).center().cast<double>();
    return moment / area_sum;
}

// Split the region with a straight cut through `center` running along `cut_dir`,
// implemented as intersections with two huge half-plane quads sharing the cut edge.
std::pair<ExPolygons, ExPolygons> split_by_line(const Polygons &region_polys, const Vec2d &center, const Vec2d &cut_dir, double half_size)
{
    const Vec2d normal(- cut_dir.y(), cut_dir.x());
    const Vec2d a = center - cut_dir * half_size;
    const Vec2d b = center + cut_dir * half_size;
    auto half_plane = [&](double side) {
        const Vec2d off = normal * (half_size * side);
        Polygon quad{{ Point(coord_t(std::round(a.x())), coord_t(std::round(a.y()))),
                       Point(coord_t(std::round(b.x())), coord_t(std::round(b.y()))),
                       Point(coord_t(std::round(b.x() + off.x())), coord_t(std::round(b.y() + off.y()))),
                       Point(coord_t(std::round(a.x() + off.x())), coord_t(std::round(a.y() + off.y()))) }};
        quad.make_counter_clockwise();
        return quad;
    };
    return { intersection_ex(region_polys, Polygons{ half_plane(1.) }),
             intersection_ex(region_polys, Polygons{ half_plane(-1.) }) };
}

// Recursive binary partition with look ahead acceptance: a split (recursed all the way down) is kept
// only if the worst span among its leaves sufficiently improves on the unsplit region, so the result
// is never worse than the single direction the region would get today.
// Look ahead is required: e.g. the first halving of a ring does not shorten the worst chord yet,
// only the following splits into sectors do.
void best_bridge_partition(ExPolygon                       &&region,
                           BridgeSplitAnchors               &anchors,
                           const AdaptiveBridgeSplitParams  &params,
                           int                               depth,
                           std::vector<BridgeSplitPiece>    &out)
{
    BridgeDirectionMeasure detected = region_angle_and_span(region, anchors, params);
    const double angle      = detected.angle;
    const double worst_span = detected.measure.worst_span;
    if (worst_span > params.accept_span && depth < params.max_depth && region.area() >= 4. * params.min_piece_area()) {
        // Candidate cuts, tried in order until one yields an accepted partition:
        // 1. through the area centroid, perpendicular to the bridging lines - across the local
        //    spine; on a ring this runs through the center, so repeated splits produce radial
        //    sectors (short spans between the inner and outer anchor);
        // 2. through the midpoint of the worst span, perpendicular to it - cuts right where the
        //    current direction fails;
        // 3. + 4. through the centroid across the principal axes, separating lobes (the legs of
        //    an U) the direction based cuts cannot. Perpendicular to the bridging direction if
        //    the PCA is degenerate (isotropic or tiny region).
        const Vec2d perp(- std::sin(angle), std::cos(angle));
        Vec2d    centroid = expolygon_centroid(region);
        std::vector<std::pair<Vec2d, Vec2d>> cuts; // {point on the cut, cut direction}
        cuts.emplace_back(centroid, perp);
        if (worst_span != std::numeric_limits<double>::max())
            cuts.emplace_back(detected.measure.worst_mid, perp);
        auto [pc1, pc2] = compute_principal_components(to_polygons(region));
        if (pc2 == Vec2f::Zero())
            cuts.emplace_back(centroid, Vec2d(std::cos(angle), std::sin(angle)));
        else {
            cuts.emplace_back(centroid, pc2.cast<double>().normalized());
            cuts.emplace_back(centroid, pc1.cast<double>().normalized());
        }
        Polygons region_polys = to_polygons(region);
        double   half_size    = get_extents(region).size().cast<double>().norm() + 2. * double(params.spacing);
        for (const auto &[cut_point, cut_dir] : cuts) {
            auto [side_a, side_b] = split_by_line(region_polys, cut_point, cut_dir, half_size);
            if (area(side_a) < params.min_piece_area() || area(side_b) < params.min_piece_area())
                continue;
            std::vector<BridgeSplitPiece> children;
            for (ExPolygons *side : { &side_a, &side_b })
                for (ExPolygon &piece : *side)
                    if (piece.area() < params.min_piece_area()) {
                        // Too small to split further, but keep it: the union of the pieces must
                        // cover the whole bridge, otherwise the fill would get pinholes.
                        BridgeDirectionMeasure piece_detected = region_angle_and_span(piece, anchors, params);
                        children.push_back({ std::move(piece), piece_detected.angle, piece_detected.measure.worst_span });
                    } else
                        best_bridge_partition(std::move(piece), anchors, params, depth + 1, children);
            double worst_child = 0.;
            for (const BridgeSplitPiece &child : children)
                worst_child = std::max(worst_child, child.worst_span);
            if (children.size() >= 2 && worst_child <= params.improvement_ratio * worst_span) {
                append(out, std::move(children));
                return;
            }
        }
    }
    out.push_back({ std::move(region), angle, worst_span });
}

BridgeSplitAnchors make_split_anchors(const ExPolygon &bridge, const Polygons &anchors_area, coord_t spacing)
{
    // The anchors may cover most of the layer; keep only the neighborhood of the bridge.
    BoundingBox bbox = get_extents(bridge);
    bbox.offset(2 * spacing);
    Polygon bbox_polygon{{ Point(bbox.min.x(), bbox.min.y()), Point(bbox.max.x(), bbox.min.y()),
                           Point(bbox.max.x(), bbox.max.y()), Point(bbox.min.x(), bbox.max.y()) }};
    Polygons local = intersection(anchors_area, Polygons{ bbox_polygon });
    return { expand(local, float(SCALED_EPSILON)),
             union_ex(expand(local, 0.3f * float(spacing))) };
}

} // namespace

double bridge_unsupported_span(const ExPolygon &region, const Polygons &anchors_area, double angle, coord_t spacing)
{
    BridgeSplitAnchors anchors = make_split_anchors(region, anchors_area, spacing);
    // A dead end fraction of 1 disables the unprintability cutoff: return the raw penalized span.
    return region_worst_span(region, anchors, angle, spacing, 1.).worst_span;
}

std::vector<std::pair<ExPolygon, double>> split_bridge_for_directions(const ExPolygon                &bridge,
                                                                      const Polygons                 &anchors_area,
                                                                      const AdaptiveBridgeSplitParams &params)
{
    BridgeSplitAnchors            anchors = make_split_anchors(bridge, anchors_area, params.spacing);
    std::vector<BridgeSplitPiece> pieces;
    best_bridge_partition(ExPolygon{ bridge }, anchors, params, 0, pieces);
    std::vector<std::pair<ExPolygon, double>> out;
    out.reserve(pieces.size());
    for (BridgeSplitPiece &piece : pieces)
        out.emplace_back(std::move(piece.expolygon), piece.angle);
    return out;
}

}
