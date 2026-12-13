#include "student_spatial_search.h"
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "predicates.h"
#include "student_triangulation.h"

/* Function documentation is in student_spatial_search.h
 *
 * Some inline functions of interest are defined there
 */


// ================================= BBox ==================================
// Inverted bounding box so that it is extended by everything
bbox_st bbox_empty(void) {
    return (bbox_st){
        .min = {DBL_MAX, DBL_MAX},
        .max = {-DBL_MAX, -DBL_MAX},
    };
}

int bbox_contains_node(bbox_st const* bb, double const * node) {
    double x = node[0];
    double y = node[1];
    double bb_min_x = bb->min[0];
    double bb_min_y = bb->min[1];
    double bb_max_x = bb->max[0];
    double bb_max_y = bb->max[1];
    return bb_min_x <= x && bb_max_x >= x && bb_min_y <= y && bb_max_y >= y;
}

int bbox_intersect_edge(bbox_st const * bb, double const * node, uint32_t s, uint32_t t) {
    // First if a node is inside the bbox then it has to intersect
    if (bbox_contains_node(bb, &node[2*s]) || bbox_contains_node(bb, &node[2*t])){
        return 1;
    }
    // Two steps :
    // First step : Is the edge entirely to the right / left / top / bottom of the bb ?
    double sx = node[2*s];
    double sy = node[2*s+1];
    double tx = node[2*t];
    double ty = node[2*t+1];

    double bb_min_x = bb->min[0];
    double bb_min_y = bb->min[1];
    double bb_max_x = bb->max[0];
    double bb_max_y = bb->max[1];

    if (bb_min_x > bb_max_x || bb_min_y > bb_max_y){
        return 0; // Empty box
    }

    // Below the box
    double sdy_bottom = sy - bb_min_y;
    double tdy_bottom = ty - bb_min_y;
    if (sdy_bottom < 0 && tdy_bottom < 0){
        return 0;
    }

    // On top
    double sdy_top = sy - bb_max_y;
    double tdy_top = ty - bb_max_y;
    if (sdy_top > 0 && tdy_top > 0){
        return 0;
    }

    // To the left
    double sdx_left = sx - bb_min_x;
    double tdx_left = tx - bb_min_x;
    if (sdx_left < 0 && tdx_left < 0){
        return 0;
    }

    // To the right
    double sdx_right = sx - bb_max_x;
    double tdx_right = tx - bb_max_x;
    if (sdx_right > 0 && tdx_right > 0){
        return 0;
    }

    // Second step : What if the edge is not completely to one side
    // Example :
    //       .
    //      /
    //     /---------
    //    / |       |
    //   .  ---------
    // Its not entirely to the left, but not entirely on the top either

    double dx = tx - sx;
    double dy = ty - sy;

    // Coins où le produit vectoriel avec la direction du segment
    // atteint son minimum et son maximum. I dont understand this, cross product shenanigans
    double x_min_cross = dy >= 0 ? bb_max_x : bb_min_x;
    double y_min_cross = dx >= 0 ? bb_min_y : bb_max_y;
    double x_max_cross = dy >= 0 ? bb_min_x : bb_max_x;
    double y_max_cross = dx >= 0 ? bb_max_y : bb_min_y;

    double cross_min = dx * (y_min_cross - sy) - dy * (x_min_cross - sx);
    double cross_max = dx * (y_max_cross - sy) - dy * (x_max_cross - sx);

    return cross_min <= 0.0 && cross_max >= 0.0;
}

bbox_st edge_get_bbox(double const* nodes, uint32_t s, uint32_t t) {
    double sx = nodes[2*s];
    double sy = nodes[2*s+1];
    double tx = nodes[2*t];
    double ty = nodes[2*t+1];
    double x_min = fmin(sx,tx);
    double x_max = fmax(sx,tx);
    double y_min = fmin(sy,ty);
    double y_max = fmax(sy,ty);
    return (bbox_st){
        .min = {x_min, y_min},
        .max = {x_max, y_max},
    };
}

bbox_st bbox_merge(bbox_st const a, bbox_st const b) {
    double x_min = fmin(a.min[0], b.min[0]);
    double x_max = fmax(a.max[0], b.max[0]);
    double y_min = fmin(a.min[1], b.min[1]);
    double y_max = fmax(a.max[1], b.max[1]);
    return (bbox_st){
        .min = {x_min, y_min},
        .max = {x_max, y_max},
    };
}


void bbox_add_edge(bbox_st * bb, double const * node, uint32_t s, uint32_t t) {
    bbox_st new_bb = edge_get_bbox(node, s, t);
    *bb = bbox_merge(*bb, new_bb);
    return;
}

// ================================ Quadtree ================================

quadtree_st* quadtree_new(uint32_t bucket_size, uint32_t max_depth) {
    quadtree_st* const qt = calloc(1, sizeof(*qt));
    qt->bucket_size = bucket_size;
    qt->max_depth = max_depth;
    return qt;
}

void quadtree_destroy(quadtree_st* qtree) {
    // DO NOT free nodes/edges. These should remain usable after quadtree deletion 
    // (as they were before its construction)
    qnode_st * qnodes = qtree->qnodes;
    for (uint32_t i = 0; i < qtree->nqnodes; ++i){
        if (qnodes[i].objects) {
            free(qnodes[i].objects);
            qnodes[i].objects = NULL;
        }
    }
    free(qtree->qnodes);
    qtree->qnodes = NULL;
}

// nodes -> coordonnées des sommets
// edges -> indices des sommets à relier pour forme les segments du mur
/*
double nodes[] = {
    0.0, 0.0,   // sommet 0 = (0, 0)
    3.0, 0.0,   // sommet 1 = (3, 0)
    3.0, 2.0    // sommet 2 = (3, 2)
};

uint32_t edges[] = {
    0, 1,       // arête 0 : du sommet 0 au sommet 1
    1, 2        // arête 1 : du sommet 1 au sommet 2
};
*/
void quadtree_set_edges(quadtree_st * qt, double const * nodes, uint32_t const * edges, uint32_t nnodes, uint32_t nedges) {
    // compute bounding box, initialize root, pre-allocate qnodes...
    qt->nodes = nodes;
    qt->edges = edges;
    qt->nnodes = nnodes;
    qt->nedges = nedges;

    qt->qnodes = calloc(1, sizeof(*qt->qnodes));
    if (qt->qnodes == NULL) {
        return;
    }
    qt->nqnodes = 1;
    qt->qnodes_capacity = 1;
    // Compute the bounding box of all edges and store it in the root node of the quadtree
    // The bounding box of the root node is basically the box containing everything
    // We need it to know where to split
    bbox_st *root_bb = &qt->qnodes[0].bbox;
    *root_bb = bbox_empty();
    for (uint32_t i = 0; i < nedges; i++){
        bbox_add_edge(root_bb, nodes, edges[2*i], edges[2*i+1]);
    }
    return;
}

void split_cell(bbox_st cellule, bbox_st quadrants[4]) {
    double xmin = cellule.min[0], ymin = cellule.min[1];
    double xmax = cellule.max[0], ymax = cellule.max[1];

    double middle_x = xmin + (xmax - xmin) / 2.0;
    double middle_y = ymin + (ymax - ymin) / 2.0;

    quadrants[0] = (bbox_st){ .min = {xmin,     ymin},       .max = {middle_x,  middle_y}   }; // lower_left
    quadrants[1] = (bbox_st){ .min = {middle_x, ymin},       .max = {xmax,      middle_y}   }; // lower_right
    quadrants[2] = (bbox_st){ .min = {xmin,     middle_y},   .max = {middle_x,  ymax} }; // upper_left
    quadrants[3] = (bbox_st){ .min = {middle_x, middle_y},   .max = {xmax,      ymax} }; // upper_right
}

static uint32_t add_child(quadtree_st *qt, uint32_t parent_index, uint32_t k) {
    if (qt->nqnodes == qt->qnodes_capacity) {
        uint32_t capacity = qt->qnodes_capacity;

        if (capacity > UINT32_MAX / 2)
            return UINT32_MAX;

        uint32_t new_capacity = 2 * capacity;
        if (new_capacity > SIZE_MAX / sizeof(*qt->qnodes))
            return UINT32_MAX;

        qnode_st *grown = realloc(qt->qnodes,
                                  (size_t)new_capacity * sizeof(*grown));
        if (grown == NULL)
            return UINT32_MAX;

        qt->qnodes = grown;
        qt->qnodes_capacity = new_capacity;
    }

    uint32_t child_index = qt->nqnodes;
    qt->qnodes[child_index] = (qnode_st){0};
    qt->qnodes[parent_index].children[k] = child_index;
    qt->nqnodes++;
    return child_index;
}

void recursive_insert(quadtree_st* qt, uint32_t current_index, uint32_t *edges_to_insert, uint32_t length_to_insert, uint32_t depth, bbox_st cell){
    // Initialise empty childrens as UINT32_MAX;
    for (uint32_t k = 0; k < 4; ++k) {
        qt->qnodes[current_index].children[k] = UINT32_MAX;
    }

    // If the node accepts the number of objects or if we are too deep just put the objects in the node
    if (length_to_insert <= qt->bucket_size || depth >= qt->max_depth){
        qt->qnodes[current_index].objects = edges_to_insert;
        qt->qnodes[current_index].nobjects = length_to_insert;
        return;
    }

    // We can't put the objects here, we have to cut
    // Morton order 0 -> 1 -> 2 -> 3
    //  2 | 3
    //  --|--
    //  0 | 1
    //
    bbox_st quadrants[4];
    split_cell(cell, quadrants);

    uint32_t *to_add_quadrants[4];
    uint32_t counts[4] = {0};
    for (int i = 0; i < 4; i++){
        to_add_quadrants[i] = calloc(length_to_insert, sizeof(uint32_t));
        if (to_add_quadrants[i] == NULL){
            printf("ERREUR D'ALLOC");
            return;
        }
    }

    // Affect every edges to their respective quadrants
    // ! An edge can go into multiple quadrants
    for (uint32_t i = 0; i < length_to_insert; i++){
        uint32_t e = edges_to_insert[i];
        uint32_t s = qt->edges[2*e];
        uint32_t t = qt->edges[2*e+1];

        for (int j = 0; j < 4; j++){
            if (bbox_intersect_edge(&quadrants[j], qt->nodes, s, t)){
                to_add_quadrants[j][counts[j]] = e;
                counts[j]++;
            }
        }
    }

    qt->qnodes[current_index].objects = NULL;
    qt->qnodes[current_index].nobjects = 0;
    free(edges_to_insert);

    for (int i = 0; i < 4; i++){
        if (counts[i] == 0){
            free(to_add_quadrants[i]);
            continue;
        }
        uint32_t child_index = add_child(qt, current_index, i);

        if (child_index == UINT32_MAX){
            return;
        }

        qt->qnodes[child_index].bbox = bbox_empty();

        for (uint32_t j = 0; j < counts[i] ; j++){
            uint32_t e = to_add_quadrants[i][j];
            bbox_add_edge(&qt->qnodes[child_index].bbox, qt->nodes, qt->edges[2*e], qt->edges[2*e+1]);
        }

        recursive_insert(qt, child_index, to_add_quadrants[i], counts[i], depth + 1, quadrants[i]);
        
    }

}


void quadtree_build(quadtree_st *qt) {
    if (!qt->qnodes || !qt->nedges || qt->nqnodes != 1 || qt->qnodes[0].objects)
        return;

    uint32_t *ids = malloc(qt->nedges * sizeof(*ids));
    if (!ids) {
        perror("quadtree_build");
        return;
    }
    for (uint32_t i = 0; i < qt->nedges; ++i)
        ids[i] = i;
    recursive_insert(qt, 0, ids, qt->nedges, 0, qt->qnodes[0].bbox);
}

void quadtree_print(quadtree_st const *qt) {
    printf("Quadtree: %u nodes, %u boundary edges\n", qt->nqnodes, qt->nedges);
    if (!qt->nedges)
        return;
    for (uint32_t i = 0; i < qt->nqnodes; ++i) {
        qnode_st const *node = &qt->qnodes[i];
        printf("  #%u bbox=[%g,%g] x [%g,%g]", i, node->bbox.min[0],
               node->bbox.max[0], node->bbox.min[1], node->bbox.max[1]);
        if (node->objects) {
            printf(" leaf (%u edges):", node->nobjects);
            for (uint32_t j = 0; j < node->nobjects; ++j)
                printf(" %u", node->objects[j]);
        } else {
            printf(" children:");
            for (uint32_t k = 0; k < 4; ++k)
                if (node->children[k] != UINT32_MAX)
                    printf(" Q%u=#%u", k, node->children[k]);
        }
        putchar('\n');
    }
    fflush(stdout);
}

double compute_distance_from_edge(quadtree_st const *qt, uint32_t edge, double px, double py, double closest[2]){
    uint32_t a = qt->edges[2*edge];
    uint32_t b = qt->edges[2*edge + 1];

    double ax = qt->nodes[2*a];
    double ay = qt->nodes[2*a + 1];
    double bx = qt->nodes[2*b];
    double by = qt->nodes[2*b + 1];

    double dx = bx - ax;
    double dy = by - ay;
    double length2 = dx*dx + dy*dy;

    double t = 0.0;
    if (length2 > 0.0) {
        t = ((px - ax)*dx + (py - ay)*dy) / length2;
        t = fmax(0.0, fmin(1.0, t));
    }

    double qx = ax + t*dx;
    double qy = ay + t*dy;
    double dist2 = (px - qx)*(px - qx) + (py - qy)*(py - qy);

    closest[0] = qx;
    closest[1] = qy;
    return dist2;
}

// neirest avec un i 🥀
neirest_edge_st quadtree_find_closest_edge_exhaustive(quadtree_st const* qt, double const px, double const py) {
    double best_dist2 = INFINITY;
    neirest_edge_st nearest_edge = { .neirest_edge_id = UINT32_MAX };

    for (uint32_t i = 0; i < qt->nedges; ++i) {
        double closest[2];
        double dist2 = compute_distance_from_edge(qt, i, px, py, closest);

        if (dist2 < best_dist2) {
            best_dist2 = dist2;
            nearest_edge.neirest_edge_id = i;
            nearest_edge.p[0] = closest[0];
            nearest_edge.p[1] = closest[1];
        }
    }

    nearest_edge.distance = sqrt(best_dist2);
    return nearest_edge;
}

double compute_distance2_from_bb(bbox_st bb, double px, double py) {
    double qx = fmax(bb.min[0], fmin(px, bb.max[0]));
    double qy = fmax(bb.min[1], fmin(py, bb.max[1]));

    double dx = px - qx;
    double dy = py - qy;
    return dx*dx + dy*dy;
}

typedef struct {
    double dist2;
    uint32_t child_id;
} child_distance_st;

static int compare_child_distance(const void *a, const void *b) {
    const child_distance_st *ca = a;
    const child_distance_st *cb = b;
    return (ca->dist2 > cb->dist2) - (ca->dist2 < cb->dist2);
}

neirest_edge_st nearest(quadtree_st const* qt, qnode_st *node, double px, double py, neirest_edge_st best){
    if (sqrt(compute_distance2_from_bb(node->bbox, px, py)) >= best.distance){
        return best;
    }
    if (qnode_is_leaf(node)){
        for (uint32_t i = 0; i < node->nobjects; ++i) {
            uint32_t edge_id = node->objects[i];
            double closest[2];
            double dist2 = compute_distance_from_edge(qt, edge_id, px, py, closest);

            if (dist2 < best.distance * best.distance) {
                best.distance = sqrt(dist2);
                best.neirest_edge_id = edge_id;
                best.p[0] = closest[0];
                best.p[1] = closest[1];
            }
        }
    } else {
        child_distance_st children[4];
        size_t count = 0;

        for (uint32_t k = 0; k < 4; ++k) {
            uint32_t child_id = node->children[k];
            if (child_id == UINT32_MAX)
                continue;

            children[count].child_id = child_id;
            children[count].dist2 =
                compute_distance2_from_bb(qt->qnodes[child_id].bbox, px, py);
            ++count;
        }

        qsort(children, count, sizeof(children[0]), compare_child_distance);

        for (size_t i = 0; i < count; ++i) {
            if (children[i].dist2 >= best.distance * best.distance)
                break;

            uint32_t child_id = children[i].child_id;
            best = nearest(qt, &qt->qnodes[child_id], px, py, best);
        }
    }
    return best;
}

neirest_edge_st quadtree_find_closest_edge(quadtree_st const* qt, double const px, double const py) {
    neirest_edge_st best = {
        .neirest_edge_id = UINT32_MAX,
        .distance = INFINITY
    };

    if (!qt->qnodes || qt->nedges == 0)
        return best;

    return nearest(qt, &qt->qnodes[0], px, py, best);
}

int intersect(double *a, double *b, double *s, double *t, double *hit_u) {
    double abs_orient = orient2d(a, b, s);
    double bat_orient = orient2d(b, a, t);
    double denom = abs_orient + bat_orient;

    if (denom == 0.0)
        return 0;  // Parallel or colinear, no intersection

    double u = abs_orient / denom;          // position on S -> T
    double v = orient2d(t, s, a) / denom;   // position on A -> B

    if (u < 0.0 || u > 1.0 || v < 0.0 || v > 1.0)
        return 0;

    *hit_u = u;
    return 1;
}

// Assuming the closest edge is the one closest to s
intersection_st quadtree_find_intersecting_edge_naive(quadtree_st const* qt, double const * nodes, uint32_t s, uint32_t t) {
    intersection_st best = { .intersection_edge_id = UINT32_MAX };
    double const *start = &nodes[2*s];
    double const *end   = &nodes[2*t];

    for (uint32_t i = 0; i < qt->nedges; ++i) {
        uint32_t a = qt->edges[2*i];
        uint32_t b = qt->edges[2*i + 1];
        double u;

        if (intersect(&qt->nodes[2*a], &qt->nodes[2*b], start, end, &u)
            && (!best.intersects || u < best.t)) {
            best.intersects = 1;
            best.intersection_edge_id = i;
            best.t = u;
        }
    }
    return best;
}

intersection_st first_hit(quadtree_st const* qt, qnode_st *node, double const *nodes, uint32_t s, uint32_t t, intersection_st best){

    // If we don't even intersect the bounding box of the node, we can skip it
    // By skipping it we prune the entire subtree of the node
    if (!bbox_intersect_edge(&node->bbox, nodes, s, t)){
        return best;
    }

    if (qnode_is_leaf(node)){
        for (int i = 0; i < node->nobjects; i++){
            uint32_t edge_id = node->objects[i];
            uint32_t a = qt->edges[2*edge_id];
            uint32_t b = qt->edges[2*edge_id + 1];
            double const *start = &nodes[2*s];
            double const *end   = &nodes[2*t];
            double u;

            if (intersect(&qt->nodes[2*a], &qt->nodes[2*b], start, end, &u) && (!best.intersects || u < best.t)){
                best.intersects = 1;
                best.intersection_edge_id = edge_id;
                best.t = u;
            }
        }
    }
    else {
        for (uint32_t k = 0; k < 4; ++k) {
            uint32_t child_id = node->children[k];
            if (child_id != UINT32_MAX) {
                best = first_hit(qt, &qt->qnodes[child_id], nodes, s, t, best);
            }
        }
    }
    return best;
}

intersection_st quadtree_find_intersecting_edge(quadtree_st const* qt, double const * nodes, uint32_t s, uint32_t t) {
    intersection_st best = { .intersection_edge_id = UINT32_MAX };

    if (qt->qnodes && qt->nedges > 0) {
        best = first_hit(qt, &qt->qnodes[0], nodes, s, t, best);
    }

    return best;
}

int bbox_overlap(bbox_st a, bbox_st  b) {
    return a.min[0] <= b.max[0] &&
           a.max[0] >= b.min[0] &&
           a.min[1] <= b.max[1] &&
           a.max[1] >= b.min[1];
}


void quadtree_get_edges_in_bbox(const quadtree_st *qt, const qnode_st *q_node, bbox_st query_bbox,
                                uint32_t *results, uint32_t *nresults, uint32_t *visited, uint32_t query_id){

    if (!bbox_overlap(q_node->bbox, query_bbox)){
        return;
    }

    if (qnode_is_leaf(q_node)){
        for (int i = 0; i < q_node->nobjects; i++){
            uint32_t edge_id = q_node->objects[i];

            // Skip edge already tested
            if (visited[edge_id] == query_id){
                continue;
            }

            visited[edge_id] = query_id;

            uint32_t a = qt->edges[2*edge_id];
            uint32_t b = qt->edges[2*edge_id+1];

            if (bbox_intersect_edge(&query_bbox, qt->nodes, a, b)){
                results[*nresults] = edge_id;
                (*nresults)++;
            }

        }

        return;
    }

    for (int i = 0; i < 4; i++){
        uint32_t child_id = q_node->children[i];
        if (child_id != UINT32_MAX){
            quadtree_get_edges_in_bbox(qt, &qt->qnodes[child_id], query_bbox, results, nresults, visited, query_id);
        }
    }
}

int segment_enters_triangle_interior(const double *start, const double *end,
                                     double *first, double *second, double *third){
    double start_xy[2] = {start[0], start[1]};
    double end_xy[2] = {end[0], end[1]};
    double wall_length = hypot(end[0] - start[0], end[1] - start[1]);
    double tolerance = 1e-14 * wall_length;
    double first_side = orient2d(start_xy, end_xy, first);
    double second_side = orient2d(start_xy, end_xy, second);
    double third_side = orient2d(start_xy, end_xy, third);
    if (fmin(first_side, fmin(second_side, third_side)) >= -tolerance ||
        fmax(first_side, fmax(second_side, third_side)) <= tolerance)
        return 0;

    double *vertices[3] = {first, second, third};
    for (int edge = 0; edge < 3; ++edge) {
        double *origin = vertices[edge];
        double *target = vertices[(edge + 1) % 3];
        if (orient2d(origin, target, start_xy) <= 0 &&
            orient2d(origin, target, end_xy) <= 0)
            return 0;
    }
    return 1;
}

int point_inside_domain(double Px, double Py, boundary_st boundary){
    int intersections = 0;
    for (int i = 0; i < boundary.nedges; i++){
        uint32_t a = boundary.edges[2*i];
        uint32_t b = boundary.edges[2*i+1];

        double ax = boundary.nodes[2*a]; double ay = boundary.nodes[2*a+1];
        double bx = boundary.nodes[2*b]; double by = boundary.nodes[2*b+1];
        int a_over_P = ay > Py;
        int b_over_P = by > Py;
        // Is P between A and B horizontally ?
        if (a_over_P != b_over_P){
            double t = (Py - ay) / (by - ay);
            double x_intersection = ax + t * (bx - ax);
            if (x_intersection > Px){
                intersections++;
            }
        }

    }
    return intersections % 2 == 1;
}
