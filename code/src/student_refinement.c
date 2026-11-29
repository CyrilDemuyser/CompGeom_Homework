//  Chew refinement and mesh adaptation (Part 2).
#include "student_refinement.h"
#include "student_alpha.h"
#include "He_st.h"

// ======== NAIVE BASELINE =========

// Initialize the target size field using the current experimental formula
// First naive Chew refinement implementation
static int initialize_naive_size_field(mesh_st *mesh){
    mesh->size_field = malloc(
        (size_t)mesh->nnodes * sizeof(*mesh->size_field)
    );

    if (mesh->size_field == NULL) {
        fprintf(stderr, "Allocation de size_field impossible.\n");
        return -1;
    }

    /*
    Info about current mesh : it's a "water droplet" that is going to be modified by a force field
    → the target size depends on the distance from the assumed center of the water droplet
    */

    const double R = 0.15;
    const double pi = acos(-1.0);
    const double c = 3.0;

    for (uint32_t v = 0; v < mesh->nnodes; ++v) {
        double x = mesh->nodes[2 * v];
        double y = mesh->nodes[2 * v + 1];

        double r = hypot(x - 0.5, y - 0.75); // the object is a disk centered around (0.5, 0.75)
        double h = sqrt(2.0 * pi * R * r / mesh->nnodes);

        mesh->size_field[v] = c * h;
    }

    return 0;
}
// ↑ This is the simplified optimization of the alpha shape
// → we need to implement a way to optimize the size field WITHOUT prior knowledge of the point set shape
    
/*
"We first implemented a naive adaptation strategy based on 
a prescribed size field specific to the vortex test case.
We then generalized the refinement using a Chew-inspired procedure that:
- detects poorly shaped or oversized triangles,
- checks whether their circumcenters encroach protected boundary segments,
- and inserts either Steiner points or boundary split points accordingly.
*/

// ======== GENERALIZED REFINEMENT PIPELINE =========

// Is this triangle too large or too badly shaped?
static int triangle_is_bad(mesh_st *mesh, uint32_t T, double rho, double target_size){
    double circumradius = triangle_circumradius(mesh, T);
    if (circumradius > target_size) {
        return 1; // triangle is too large
    }
    double distances[3];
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

    double shortest_edge = distances[0];
    if (distances[1] < shortest_edge) {
        shortest_edge = distances[1];
    }
    if (distances[2] < shortest_edge) {
        shortest_edge = distances[2];
    }

    if (circumradius / shortest_edge > rho) {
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
    double radius_squared = 0.25 * (ABx * ABx + ABy * ABy);

    return distance_squared < radius_squared; // STRICTLY inside the circle (< and not <=)
    
    /* We could technically calculate the distance from the point to the segment 
    using distance() from student_alpha.c and compare it to half the length of the segment...
    → but this is equivalent and computationally lighter (no square roots).*/
}


// Insert a new Steiner point into the mesh
static int insert_steiner_point(...);


// Main Chew refinement function.
uint32_t mesh_adapt(mesh_st* mesh, double** fields, uint32_t const nfields){
    // Initialize the target size field.
    if (initialize_size_field(mesh) != 0) {
        return 0;
    }

    // Do the refinement here later...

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
