//  Chew refinement and mesh adaptation (Part 2).
#include "student_refinement.h"
#include "student_alpha.h"
#include "He_st.h"



// Is this triangle too large or too badly shaped?
static int triangle_is_bad(mesh_st *mesh, uint32_t T, uint32_t rho, uint32_t target_size){
    uint32_t circumradius = triangle_circumradius(mesh, T);
    if (circumradius > target_size) {
        return 1; // triangle is too large
    }
    uint32_t distances[3];
    uint32_t vertices[3];
    get_vertices_triangle(mesh, T, vertices);
    double *a = &mesh->nodes[2 * vertices[0]];
    double *b = &mesh->nodes[2 * vertices[1]];
    double *c = &mesh->nodes[2 * vertices[2]];
    double ax = a[0];
    double ay = a[1];
    double bx = b[0];
    double by = b[1];
    double cx = c[0];
    double cy = c[1];

    distances[0] = sqrt((bx - ax) * (bx - ax) + (by - ay) * (by - ay));
    distances[1] = sqrt((cx - bx) * (cx - bx) + (cy - by) * (cy - by));
    distances[2] = sqrt((ax - cx) * (ax - cx) + (ay - cy) * (ay - cy));

    uint32_t longest_edge = distances[0];
    if (distances[1] > longest_edge) {
        longest_edge = distances[1];
    }
    if (distances[2] > longest_edge) {
        longest_edge = distances[2];
    }

    if (rho > circumradius / longest_edge) {
        return 1; // triangle is too badly shaped
    }

    return 0; // triangle is acceptable
};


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
static int point_encroaches_segment(mesh_st const *mesh, double const *point, uint32_t v0, uint32_t v1){
    /*
    Based on https://en.wikipedia.org/wiki/Delaunay_refinement#Algorithm :
    The algorithm begins with a Delaunay triangulation of the input vertices and then consists of two main operations.
    -   The midpoint of a segment with non-empty diametral circles is inserted into the triangulation.
    -   The circumcenter of a poor-quality triangle is inserted into the triangulation, 
        unless this circumcenter lies in the diametral circle of some segment. 
        In this case, the encroached segment is split instead.
    These operations are repeated until no poor-quality triangles exist and all segments are not encroached.
    */
    double const *A = &mesh->nodes[2 * v0];
    double const *B = &mesh->nodes[2 * v1];

    double Mx = 0.5 * (A[0] + B[0]);
    double My = 0.5 * (A[1] + B[1]);

    double dx = point[0] - Mx;
    double dy = point[1] - My;
    double distance_squared = dx*dx + dy*dy;

    double ABx = B[0] - A[0];
    double ABy = B[1] - A[1];
    double radius_squared = 1/4 * (ABx * ABx + ABy * ABy);

    return distance_squared < radius_squared; // STRICTLY inside the circle (< and not <=)
    
    /* We could technically calculate the distance from the point to the segment 
    using distance() from student_alpha.c and compare it to half the length of the segment...
    → but this is equivalent and computationally lighter (no square roots).*/
}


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
