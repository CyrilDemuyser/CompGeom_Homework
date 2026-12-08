// Everything that we need in 4_complete_project but that wasnt in coded yet
// Maybe we can put those functions somewhere else idk
// 🤑
#include "student_pfem.h"
#include <stdlib.h>
#include <limits.h>
#include <stdio.h>
#include "student_delaunay.h"
#include "student_hilbert.h"
#include "student_mesh.h"
#include "student_refinement.h"
#include "predicates.h"
#include "project_solver.h"
#include "student_spatial_search.h"
#include "He_st.h"
#include <string.h>

double compute_dt(mesh_st *mesh, double* uvp, double beta, double dt_max){
    double U_max2 = 0.0;

    for (uint32_t i = 0; i < mesh->nnodes; ++i) {
        double u = uvp[3*i];
        double v = uvp[3*i + 1];
        U_max2 = fmax(U_max2, u*u + v*v);
    }
    double U_max = sqrt(U_max2);

    double smallest_alt = INFINITY;
    for (uint32_t i = 0; i < mesh->nelems; i++){
        uint32_t a_idx = mesh->elems[3*i];
        uint32_t b_idx = mesh->elems[3*i+1];
        uint32_t c_idx = mesh->elems[3*i+2];
        double ax = mesh->nodes[2*a_idx]; double ay = mesh->nodes[2*a_idx+1];
        double bx = mesh->nodes[2*b_idx]; double by = mesh->nodes[2*b_idx+1];
        double cx = mesh->nodes[2*c_idx]; double cy = mesh->nodes[2*c_idx+1];
        double ab = hypot(bx - ax, by - ay);
        double bc = hypot(cx - bx, cy - by);
        double ca = hypot(ax - cx, ay - cy);

        double twice_area = fabs((bx - ax) * (cy - ay)
                            - (by - ay) * (cx - ax));
        double longest = fmax(ab, fmax(bc, ca));
        double altitude = longest > 0.0 ? twice_area / longest : 0.0;
        if (altitude < smallest_alt){
            smallest_alt = altitude;
        }
    }

    if (mesh->nelems == 0 || !isfinite(smallest_alt) || smallest_alt <= 0.0){
        return 0.0;  // Empty mesh or degen trianlge
    
    }
    if (U_max == 0.0){
        return dt_max;
    }

    return fmin(dt_max, beta * smallest_alt / U_max);
}

int pfem_prepare_solver_mesh(mesh_st *mesh, double *uvp, boundary_st *boundary) {
    if (!mesh->nelems || !mesh->nnodes) return 0;
    uint32_t *index = malloc((size_t)mesh->nnodes * sizeof(*index));
    if (!index) return 0;
    for (uint32_t i = 0; i < mesh->nnodes; ++i) index[i] = UINT32_MAX;

    uint32_t boundary_count = 0;
    for (uint32_t he = 0; he < 3 * mesh->nelems; ++he) {
        uint32_t vertex = mesh->elems[he];
        if (vertex >= mesh->nnodes) {
            free(index);
            return 0;
        }
        index[vertex] = 0;
        if (mesh->twin[he] == -1) ++boundary_count;
    }
    uint32_t *edges = malloc((size_t)2 * boundary_count * sizeof(*edges));
    if (!edges && boundary_count) {
        free(index);
        return 0;
    }

    uint32_t count = 0;
    for (uint32_t old = 0; old < mesh->nnodes; ++old) {
        if (index[old] == UINT32_MAX) continue;
        index[old] = count;
        if (old != count) {
            memcpy(mesh->nodes + 2*count, mesh->nodes + 2*old, 2*sizeof(double));
            memcpy(uvp + 3*count, uvp + 3*old, 3*sizeof(double));
            if (mesh->size_field) mesh->size_field[count] = mesh->size_field[old];
        }
        ++count;
    }
    mesh->nnodes = count;
    for (uint32_t he = 0; he < 3 * mesh->nelems; ++he) {
        mesh->elems[he] = index[mesh->elems[he]];
        mesh->startHE[mesh->elems[he]] = he;
    }
    free(index);

    uint32_t j = 0;
    for (uint32_t he = 0; he < 3 * mesh->nelems; ++he) {
        if (mesh->twin[he] != -1) continue;
        uint32_t vertex = mesh->elems[he];
        mesh->startHE[vertex] = he;
        edges[j++] = vertex;
        edges[j++] = mesh->elems[get_he_next(he)];
    }
    *boundary = (boundary_st){.nodes = mesh->nodes, .nnodes = count,
                              .edges = edges, .nedges = boundary_count};
    return 1;
}


int advect_nodes(mesh_st *mesh, boundary_st *fluid_boundary, node_type_et *node_type, quadtree_st *solid_qt, double* uvp, physical_props_st props){
    double dt = props.dt;
    double fraction;
    double safeguard = 1e-16;
    for (int i = 0; i < mesh->nnodes; i++){
        double x_node = mesh->nodes[2*i];
        double y_node = mesh->nodes[2*i+1];
        double x_new = x_node + uvp[3*i] * dt;
        double y_new = y_node + uvp[3*i+1] * dt;
        double trajectory[4] = {
            x_node, y_node,   // Start : 0
            x_new,  y_new     // End : 1
        };
        intersection_st intersected_edge = quadtree_find_intersecting_edge(solid_qt, trajectory, 0, 1);
        if (intersected_edge.intersects){
            fraction = intersected_edge.t - safeguard;
        } else{
            fraction = 1.0;
        }
        mesh->nodes[2*i]     = x_node + fraction * (x_new - x_node);
        mesh->nodes[2*i + 1] = y_node + fraction * (y_new - y_node);
    }
    return 1;
}

int classify_nodes(node_type_et * node_type, boundary_st *fluid_boundary, quadtree_st *solid_qt){
    // Youre at wall if the dist < 1e-5
    double min_dist = 1e-14;
    // For each node belonging to bnd_edges
    for (uint32_t i = 0; i < fluid_boundary->nedges; i++){
        for (uint32_t j = 0; j < 2; j++){
            // Retrieve its index
            uint32_t node_index = fluid_boundary->edges[2*i + j];

            // If its already been processed just skip
            if (node_type[node_index] != BULK){
                continue;
            }

            // Classify as WALL if within contact tolerance
            double x = fluid_boundary->nodes[2*node_index];
            double y = fluid_boundary->nodes[2*node_index+1];
            double distance = quadtree_find_closest_edge(solid_qt, x, y).distance;
            if (distance < min_dist){
                node_type[node_index] = WALL;
            }
            else{
                // Otherwise its a free-surface (at the boundary but not at wall)
                node_type[node_index] = FREE_SURFACE;
            }
        }
    }
    return 1;
}
