#include "student_spatial_search.h"
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <math.h>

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
    // todo
    return 0;
}

int bbox_intersect_edge(bbox_st const * bb, double const * node, uint32_t s, uint32_t t) {
    // Two steps :
    // First step : Is the edge entirely to the right / left / top / bottom of the bb ?
    double sx = node[2*s];
    double sy = node[2*s+1];
    double tx = node[2*t];
    double ty = node[2*t+1];
    return 0;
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

void quadtree_build(quadtree_st* qt) {
    // compute the hierarchy/bounding boxes ...
    if (qt->qnodes == NULL || qt->nedges == 0){
        return;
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

void recursive_insert(quadtree_st* qt, uint32_t current_index, uint32_t *edges_to_insert, uint32_t depth, bbox_st cell){
    // Initialise empty childrens as UINT32_MAX;
    for (uint32_t k = 0; k < 4; ++k) {
        qt->qnodes[current_index].children[k] = UINT32_MAX;
    }

    // If the node accepts the number of objects or if we are too deep just put the objects in the node
    int length_to_insert = sizeof(edges_to_insert) / sizeof(uint32_t);
    if (length_to_insert < qt->bucket_size || depth >= qt->max_depth){
        qt->qnodes[current_index].objects = edges_to_insert;
        qt->qnodes[current_index].nobjects = length_to_insert;
    }

    // We can't put the objects here, we have to cut
    // Morton order 0 -> 1 -> 2 -> 3
    //  2 | 3
    //  --|--
    //  0 | 1
    //
    bbox_st quadrants[4];
    split_cell(cell, quadrants);

    uint32_t **to_add_quadrants[4];
    for (int i = 0; i < 4; i++){
        *to_add_quadrants[i] = calloc(length_to_insert, sizeof(uint32_t));
    }

    for (int i = 0; i < length_to_insert; i++){
        uint32_t e = edges_to_insert[i];
        uint32_t s = qt->edges[2*e];
        uint32_t t = qt->edges[2*e+1];
    }

}


// neirest avec un i 🥀
neirest_edge_st quadtree_find_closest_edge(quadtree_st const* qt, double const px, double const py) {
    return (neirest_edge_st) {0};
}

intersection_st quadtree_find_intersecting_edge(quadtree_st const* qt, double const * nodes, uint32_t s, uint32_t t) {
    return (intersection_st){0};
}
