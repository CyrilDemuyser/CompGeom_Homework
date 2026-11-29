//  Chew refinement and mesh adaptation (Part 2).
#include "student_refinement.h"
#include "student_alpha.h"

// student_refinement.c

#include "student_refinement.h"
#include "student_alpha.h"
#include "student_mesh.h"
#include "student_delaunay.h"
#include "predicates.h"
#include <stdlib.h>
#include <stdio.h>
#include <math.h>


// Is this triangle too large or too badly shaped?
static int triangle_is_bad(...);


// Compute circumcenter of a triangle
static void triangle_circumcenter(...);


// Check whether a candidate point encroaches a boundary segment
static int point_encroaches_segment(...);


// Insert a new Steiner point into the mesh
static int insert_steiner_point(...);


// Main Chew refinement function.
uint32_t mesh_adapt(mesh_st* mesh, double** fields, uint32_t const nfields){

    // Helper to access the real data.
    double * nodes = mesh->nodes;
    double * size_field = mesh->size_field;
    uint32_t* elems = mesh->elems;
    double * pfields = (fields != NULL && nfields > 0) ? *fields : NULL;
    uint32_t nnodes = mesh->nnodes;
    uint32_t nelems = mesh->nelems;

    // Do the thing...

    // Do not forget to write the pointer to the double pointer afterward
    // so that the caller can see you've reallocated data
    mesh->nodes = nodes;
    mesh->size_field = size_field;
    mesh->elems = elems;
    mesh->nnodes = nnodes;
    mesh->nelems = nelems;

    if (fields != NULL && nfields > 0) {
        *fields = pfields;
    }
    return 0;
}
