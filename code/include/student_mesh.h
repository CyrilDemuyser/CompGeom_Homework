
#ifndef STUDENT_MESH_H
#define STUDENT_MESH_H

#include "student_triangulation.h"

int mesh_allocate_triangles(mesh_st* mesh, uint32_t min_nelems);

int mesh_allocate_startHE(mesh_st* mesh, uint32_t min_nelems);

int mesh_allocate_size_field(mesh_st* mesh, uint32_t min_nnodes);

int is_ghost_triangle(mesh_st* mesh, uint32_t elem_index);

int mesh_allocate_twins(mesh_st* mesh, uint32_t min_nelems);
int increase_elems_capacity(mesh_st* mesh);
int increase_nodes_capacity(mesh_st* mesh);

void print_triangles(mesh_st* mesh);

int remove_triangle(mesh_st* mesh, uint32_t T);

int check_empty_circles(mesh_st *mesh);

int allocate_cavity(cavity_st* cavity, uint32_t min_nelems);

uint32_t insert_point(mesh_st* mesh, uint32_t p, cavity_st* cavity, uint32_t T0, walking_stats_t* stats);


uint32_t split_segment(mesh_st* mesh, uint32_t v0, uint32_t v1, cavity_st* cavity, uint32_t T0);

uint32_t find_closest_nodes(mesh_st* mesh);

int remove_node(mesh_st* mesh, uint32_t node_index);

void triangle_centroid(mesh_st const *mesh, uint32_t t, double *center);

#endif /* STUDENT_MESH_H */
