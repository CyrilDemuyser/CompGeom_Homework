#ifndef STUDENT_PFEM_H
#define STUDENT_PFEM_H

#include "project_solver.h"
#include "student_spatial_search.h"
#include "student_triangulation.h"

#ifdef __cplusplus
extern "C" {
#endif

double compute_dt(mesh_st *mesh, double* uvp, double beta, double dt_max);

int pfem_prepare_solver_mesh(mesh_st *mesh, double *uvp, boundary_st *boundary);

int classify_nodes(node_type_et *node_type, boundary_st *fluid_boundary,
                   quadtree_st *solid_qt);

int advect_nodes(mesh_st *mesh, boundary_st *fluid_boundary, node_type_et *node_type,
                 quadtree_st *solid_qt, double *uvp, physical_props_st props);

#ifdef __cplusplus
}
#endif

#endif
