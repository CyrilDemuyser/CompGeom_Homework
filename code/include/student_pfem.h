#ifndef STUDENT_PFEM_H
#define STUDENT_PFEM_H

#include "project_solver.h"
#include "student_spatial_search.h"
#include "student_triangulation.h"

#ifdef __cplusplus
extern "C" {
#endif

// Preparing and managing simulation data
double compute_dt(mesh_st *mesh, double* uvp, double beta, double dt_max);
    // u = velocity x ; v = velocity y ; p = pressure
    // velocity magnitude is sqrt(u^2 + v^2)
    // uvp is a 3*nnodes array, with u,v,p for each node
int pfem_prepare_solver_mesh(mesh_st *mesh, double *uvp, boundary_st *boundary);


// Updating the geometry
int classify_nodes(node_type_et *node_type, boundary_st *fluid_boundary,
                   quadtree_st *solid_qt);

int advect_nodes(mesh_st *mesh, boundary_st *fluid_boundary, node_type_et *node_type,
                 quadtree_st *solid_qt, double *uvp, physical_props_st props);

int filter_wall_crossing_triangles(mesh_st *mesh, boundary_st solid_boundary, quadtree_st *solid_qt);


// Saving the results of the simulation in a VTK file
int pfem_save_step(const char *filename, const mesh_st *mesh, const double *uvp,
                   const node_type_et *node_type, double time, double dt);

boundary_st extract_free_surface_edges(boundary_st *boundary, node_type_et *node_type);

#ifdef __cplusplus
}
#endif

#endif
