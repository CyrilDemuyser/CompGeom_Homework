
#ifndef STUDENT_REFINEMENT_H
#define STUDENT_REFINEMENT_H

#include "student_triangulation.h"
#include "student_alpha.h"
#include "student_spatial_search.h"
#include "project_solver.h"

int initialize_uniform_size_field(mesh_st *mesh);

int update_size_field(mesh_st *mesh,
                      boundary_st *boundary,
                      quadtree_st *qt);

static int triangle_is_bad(mesh_st *mesh, uint32_t T, double rho, double target_size);

static int triangle_circumcenter(mesh_st const *mesh, uint32_t t, double *center);

static int point_encroaches_segment(mesh_st const *mesh, double const *point, uint32_t v0, uint32_t v1);

uint32_t mesh_adapt(mesh_st* mesh, boundary_st* boundary, double** fields, uint32_t const nfields);

uint32_t mesh_refine_step(mesh_st *mesh, boundary_st *boundary, double **fields, uint32_t nfields, cavity_st *cavity);

void interpolate_fields_splitting(double **fields, uint32_t nfields, uint32_t v0, uint32_t v1, uint32_t midpoint);

void interpolate_fields_insertion(mesh_st *mesh, double **fields, uint32_t nfields, uint32_t a, uint32_t b, uint32_t c, uint32_t new_point_index, 
    double wa, double wb, double wc);

uint32_t node_to_coarsen(mesh_st *mesh, node_type_et *node_type);

static int triangle_too_fine(mesh_st *mesh, uint32_t T, double target_size);

#endif /* STUDENT_REFINEMENT_H */
