
#ifndef STUDENT_DELAUNAY_H
#define STUDENT_DELAUNAY_H
#define WALK_FAILED UINT32_MAX

#include "student_triangulation.h"


void create_initial_triangle(mesh_st* mesh, uint32_t* initial_vertices);

uint32_t stochastic_visibility_walk(mesh_st* mesh, double* point, uint32_t previous_elem, walking_stats_t* stats);

typedef struct {
    unsigned long long total_steps;
    unsigned long long max_steps;
    unsigned int n_walks;
    unsigned int failed_walks;
} walking_stats_t; // to evaluate walking cost

uint32_t grow_cavity_BFS(mesh_st* mesh, double* point, uint32_t T0, cavity_st* cavity);

int retriangulate_fan(mesh_st *mesh, uint32_t p, cavity_st *cavity, uint32_t split);

int retriangulating(mesh_st* mesh, uint32_t p, cavity_st* cavity, int split_he);

uint32_t find_he_on_cavity_rim(mesh_st* mesh, cavity_st* cavity);

int discard_ghost(mesh_st *mesh);

#endif /* STUDENT_DELAUNAY_H */
