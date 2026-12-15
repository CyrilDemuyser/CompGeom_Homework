// Mesh storage and connectivity kind of like triangulation and refinement but maybe more about the data structure than the algorithm.
#include "student_mesh.h"
#include <stdlib.h>
#include <stdio.h>
#include "predicates.h"
#include "student_delaunay.h"
#include "student_refinement.h"
#include "He_st.h"

int mesh_allocate_triangles(mesh_st* mesh, uint32_t min_nelems){
    if (mesh->elems == NULL){
        mesh->elems = malloc((size_t)3 * min_nelems * sizeof(*mesh->elems));
        if (mesh->elems == NULL){
            return -1; // Allocation failed
        }
    }
    return 1; // Allocation successful
}

int mesh_allocate_twins(mesh_st* mesh, uint32_t min_nelems){
    if (mesh->twin == NULL){
        mesh->twin  = malloc((size_t)3 * min_nelems * sizeof(*mesh->twin));
        if (mesh->twin == NULL){
            return -1; // Allocation failed
        }
    }
    return 1; // Allocation successful
}

int mesh_allocate_size_field(mesh_st* mesh, uint32_t min_nnodes){
    if (mesh->size_field == NULL){
        mesh->size_field = malloc((size_t)min_nnodes * sizeof(*mesh->size_field));
        if (mesh->size_field == NULL){
            return -1; // Allocation failed
        }
    }
    return 1; // Allocation successful
}

int mesh_allocate_startHE(mesh_st* mesh, uint32_t min_nelems){
    if (mesh->startHE == NULL){
        mesh->startHE = (uint32_t*)malloc(sizeof(uint32_t) * min_nelems);
        if (mesh->startHE == NULL){
            return -1; // Allocation failed
        }
    }
    return 1; // Allocation successful
}

int increase_elems_capacity(mesh_st* mesh) {
    uint32_t new_capacity = mesh->elems_capacity * 2;
    if (new_capacity <= mesh->elems_capacity) {
        return 0; // No need to increase capacity
    }


    uint32_t* new_elems = realloc(mesh->elems, sizeof(uint32_t) * 3 * new_capacity);
    if (new_elems == NULL) {
        return -1; // Allocation failed
    }
    mesh->elems = new_elems;

    int* new_twin = realloc(mesh->twin, sizeof(int) * 3 * new_capacity);
    if (new_twin == NULL) {
        return -1; // Allocation failed
    }
    mesh->twin = new_twin;

    uint32_t* new_startHE = realloc(mesh->startHE, sizeof(uint32_t) * new_capacity);
    if (new_startHE == NULL) {
        return -1; // Allocation failed
    }
    mesh->startHE = new_startHE;

    mesh->elems_capacity = new_capacity;
    return 1; // Capacity increased successfully
}

int increase_nodes_capacity(mesh_st* mesh) {
    uint32_t new_capacity = mesh->nodes_capacity * 2;
    if (new_capacity <= mesh->nodes_capacity) {
        return 0; // No need to increase capacity
    }

    double* new_nodes = realloc(mesh->nodes, sizeof(double) * 2 * new_capacity);
    if (new_nodes == NULL) {
        return -1; // Allocation failed
    }
    mesh->nodes = new_nodes;

    double* new_size_field = realloc(mesh->size_field, sizeof(double) * new_capacity);
    if (new_size_field == NULL) {
        return -1; // Allocation failed
    }
    mesh->size_field = new_size_field;

    mesh->nodes_capacity = new_capacity;
    return 1; // Capacity increased successfully
}

int allocate_cavity(cavity_st* cavity, uint32_t min_nelems) {
    if (cavity->elems == NULL) {
        cavity->elems = (uint32_t*)malloc(sizeof(uint32_t) * min_nelems);
        if (cavity->elems == NULL) {
            return -1; // Allocation failed
        }
    }
    if (cavity->is_in_cavity == NULL) {
        cavity->is_in_cavity = calloc(min_nelems, sizeof(*cavity->is_in_cavity));
        if (cavity->is_in_cavity == NULL) {
            return -1; // Allocation failed
        }
    }
    if (cavity->rim_starting_vertex == NULL) {
        cavity->rim_starting_vertex = malloc(sizeof(*cavity->rim_starting_vertex) * 3 * min_nelems);
        if (cavity->rim_starting_vertex == NULL) {
            return -1; // Allocation failed
        }
    }
    if (cavity->rim_twin_he == NULL) {
        cavity->rim_twin_he = malloc(sizeof(*cavity->rim_twin_he) * 3 * min_nelems);
        if (cavity->rim_twin_he == NULL) {
            return -1; // Allocation failed
        }
    }
    cavity->elems_capacity = min_nelems;
    cavity->nelems = 0;
    return 1; // Allocation successful
}

int is_ghost_triangle(mesh_st* mesh, uint32_t elem_index) {
    if (elem_index >= mesh->nelems) {
        return 0; // Invalid index
    }
    if (mesh->elems[3 * elem_index + 2] == VERTEX_INFINITY) {
        return 1; // It's a ghost triangle
    }
    return 0; // Not a ghost triangle
}


int remove_triangle(mesh_st* mesh, uint32_t T){
    // Set twin of connected to -1
    if (T >= mesh->nelems){
        printf("Error in student_mesh/%s: T outside of capacity\n", __func__);
        return -1;
    }
    int he = 3 * T;
    for (int i = 0; i < 3; i++){
        int current_twin = mesh->twin[he + i];
        if (current_twin != -1){
            mesh->twin[current_twin] = -1;
        }
    }

    // Remove triangle from list
    uint32_t last = mesh->nelems - 1;
    if (T == last){
        mesh->nelems -= 1;
        return 0;
    }

    for (int i = 0; i < 3; ++i) {
        uint32_t old_he = 3 * last + i;
        uint32_t new_he = 3 * T + i;

        mesh->elems[new_he] = mesh->elems[old_he];

        int current_twin = mesh->twin[old_he];
        mesh->twin[new_he] = current_twin;

        if (current_twin != -1) {
            mesh->twin[current_twin] = (int)new_he;
        }
    }
    
    mesh->nelems -= 1;
    return 0;
}

static uint32_t insert_point_in_triangle(mesh_st* mesh, uint32_t p, cavity_st* cavity, uint32_t T0, int split_he, walking_stats_t* stats){
    if (p >= mesh->nnodes) return VERTEX_INFINITY;
    if (T0 >= mesh->nelems || mesh->nelems > cavity->elems_capacity)
        return VERTEX_INFINITY;
    uint32_t T_current = split_he >= 0 ? T0 : stochastic_visibility_walk(mesh, &mesh->nodes[2 * p], T0, stats);
    if (T_current == VERTEX_INFINITY) {
            return T_current; // Return immediately if the walk failed or if the point is outside the mesh
        }
    uint32_t cavity_count = grow_cavity_BFS(mesh, &mesh->nodes[2 * p], T_current, cavity);
    if (!cavity_count) return VERTEX_INFINITY;
    uint32_t required = mesh->nelems - cavity_count + cavity->rim_nedges;
    if (required > mesh->elems_capacity) {
        if (increase_elems_capacity(mesh) < 0) return VERTEX_INFINITY;
    }
    if (retriangulating(mesh, p, cavity, split_he) < 0) return VERTEX_INFINITY;
    return T_current;
}



uint32_t insert_point(mesh_st* mesh, uint32_t p, cavity_st* cavity, uint32_t T0, walking_stats_t* stats){
    return insert_point_in_triangle(mesh, p, cavity, T0, -1, stats);
}

uint32_t split_segment(mesh_st* mesh, uint32_t v0, uint32_t v1, cavity_st* cavity, uint32_t he) {
    // Compute the midpoint of the segment
    double midpoint[2];
    midpoint[0] = 0.5 * (mesh->nodes[2 * v0] + mesh->nodes[2 * v1]);
    midpoint[1] = 0.5 * (mesh->nodes[2 * v0 + 1] + mesh->nodes[2 * v1 + 1]);
    uint32_t T0 = he / 3; // Get the triangle index from the half-edge index
    // Add the new point to the mesh
    uint32_t new_point_index = mesh->nnodes;
    mesh->nnodes += 1;
    
    
    if (mesh->nnodes >= mesh->nodes_capacity) {
        if (increase_nodes_capacity(mesh) < 0){
            mesh->nnodes -= 1; // Rollback insertion
            return VERTEX_INFINITY;
        } 
    }
    mesh->nodes[2 * new_point_index] = midpoint[0];
    mesh->nodes[2 * new_point_index + 1] = midpoint[1];

    // Insert the new point into the triangulation
    uint32_t T_current = insert_point_in_triangle(mesh, new_point_index, cavity, T0, he, NULL);
    if (T_current == VERTEX_INFINITY) {
        mesh->nnodes -= 1; // Rollback insertion
        printf("Error in student_mesh.c/%s: Insertion of new point failed.\n", __FUNCTION__);
        return VERTEX_INFINITY;
    }

    return new_point_index;
}


void print_triangles(mesh_st* mesh) {
    for (uint32_t i = 0; i < mesh->nelems; ++i) {
        printf("Triangle %u: (%u, %u, %u)\n", i, 
               mesh->elems[3 * i], 
               mesh->elems[3 * i + 1], 
               mesh->elems[3 * i + 2]);
    }
}


uint32_t find_closest_nodes(mesh_st* mesh){
    double min_dist2 = INFINITY;
    uint32_t closest_a = UINT32_MAX;

    for (uint32_t he = 0; he < 3 * mesh->nelems; ++he) {
        int twin = mesh->twin[he];
        if (twin >= 0 && (uint32_t)twin < he) continue;  // Arête déjà visitée

        uint32_t a = mesh->elems[he];
        uint32_t b = mesh->elems[get_he_next(he)];
        double dx = mesh->nodes[2*a]     - mesh->nodes[2*b];
        double dy = mesh->nodes[2*a + 1] - mesh->nodes[2*b + 1];
        double dist2 = dx*dx + dy*dy;

        if (dist2 < min_dist2) {
            min_dist2 = dist2;
            closest_a = a;
        }
    }

    return closest_a;
}

int remove_node(mesh_st* mesh, uint32_t node_index){
    if (node_index >= mesh->nnodes) return -1;
    // remove_triangle moves the last triangle into the vacated slot.
    // Walk backwards so the replacement has already been checked.
    for (uint32_t t = mesh->nelems; t > 0; --t) {
        const uint32_t *v = &mesh->elems[3 * (t - 1)];
        if (v[0] == node_index || v[1] == node_index || v[2] == node_index) {
            if (remove_triangle(mesh, t - 1) < 0) return -1;
        }
    }
    // pfem_prepare_solver_mesh compacts the unused nodes and their fields.
    return 1;
}


void triangle_centroid(mesh_st const *mesh, uint32_t t, double *center){
    uint32_t a = mesh->elems[3*t];
    uint32_t b = mesh->elems[3*t+1];
    uint32_t c = mesh->elems[3*t+2];

    center[0] = (mesh->nodes[2*a] +
                 mesh->nodes[2*b] +
                 mesh->nodes[2*c]) / 3.0;

    center[1] = (mesh->nodes[2*a+1] +
                 mesh->nodes[2*b+1] +
                 mesh->nodes[2*c+1]) / 3.0;
}

// Renvoie 1 si tous les triangles passent le test du cercle vide, 0 sinon.
// FONCTION FULL CHATGPT !!
int check_empty_circles(mesh_st *mesh) {
    for (uint32_t t = 0; t < mesh->nelems; ++t) {
        uint32_t *v = &mesh->elems[3*t];
        double *A = &mesh->nodes[2*v[0]], *B = &mesh->nodes[2*v[1]], *C = &mesh->nodes[2*v[2]];
        if (orient2d(A, B, C) <= 0) return 0;
        for (int i = 0; i < 3; i++) {
            int tw = mesh->twin[3*t + i];
            if (tw == -1) continue;
            uint32_t opp = mesh->elems[3*(tw/3) + (tw%3 + 2) % 3]; // sommet opposé
            if (incircle(A, B, C, &mesh->nodes[2*opp]) > 0) return 0;
        }
    }
    return 1;
}
