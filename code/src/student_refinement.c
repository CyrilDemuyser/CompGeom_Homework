//  Chew refinement and mesh adaptation (Part 2).
#include "student_refinement.h"
#include "student_alpha.h"
#include "He_st.h"



// Is this triangle too large or too badly shaped?
static int triangle_is_bad(...);


// Compute circumcenter of a triangle according to the formula from Wikipedia (https://en.wikipedia.org/wiki/Circumcircle#Circumcircle_equations)
static int triangle_circumcenter(mesh_st const *mesh, uint32_t t, double *center){
    // Get the indices of the three vertices of triangle t
    uint32_t vertices[3];
    get_vertices_triangle(mesh, t, vertices); // in He_st.c

    // Get the coordinates of the three vertices
    double const *A = &mesh->nodes[2 * vertices[0]];
    double const *B = &mesh->nodes[2 * vertices[1]];
    double const *C = &mesh->nodes[2 * vertices[2]];

    double Ax = A[0];
    double Ay = A[1];

    double Bx = B[0];
    double By = B[1];

    double Cx = C[0];
    double Cy = C[1];

    double D = 2.0 * ( // Denominator of the circumcenter formula
          Ax * (By - Cy)
        + Bx * (Cy - Ay)
        + Cx * (Ay - By)
    );

    if (D == 0.0) { // A zero denominator means that A, B and C are collinear 
        return -1; // (degenerate triangle)
    }

    double A_squared = Ax * Ax + Ay * Ay;
    double B_squared = Bx * Bx + By * By;
    double C_squared = Cx * Cx + Cy * Cy;

    center[0] = (
          A_squared * (By - Cy)
        + B_squared * (Cy - Ay)
        + C_squared * (Ay - By)
    ) / D;

    center[1] = (
          A_squared * (Cx - Bx)
        + B_squared * (Ax - Cx)
        + C_squared * (Bx - Ax)
    ) / D;

    return 0;
}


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
