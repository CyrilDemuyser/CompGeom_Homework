//  Chew refinement and mesh adaptation (Part 2).
#include "student_refinement.h"
#include "student_alpha.h"
#include "He_st.h"
#include "student_mesh.h"
#include "student_delaunay.h"
#include "student_spatial_search.h"
#include "project_solver.h"

// ======== NAIVE BASELINE =========

// Initialize the target size field using the current experimental formula
// First naive Chew refinement implementation
// We will use this one before entering the time loop
// Once we enter the time loop we have information on the field
int initialize_uniform_size_field(mesh_st *mesh){
    mesh_allocate_size_field(mesh, mesh->nnodes);
    double *sizes = mesh->size_field;

    if (sizes == NULL) {
        fprintf(stderr, "Allocation de size_field impossible.\n");
        return -1;
    }

    mesh->size_field = sizes;

    for (uint32_t v = 0; v < mesh->nnodes; ++v) {
        mesh->size_field[v] = 0.01; // Hardcoded -> to change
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

// ======== ADAPTIVE SIZE FIELD =========
int update_size_field(mesh_st *mesh, boundary_st *boundary, quadtree_st *qt){
    // We want smaller triangles at the boundary and larger triangles in the interior of the domain.
    // We will use a simple heuristic based on the distance to the boundary. (which is here the free surface, but we could use any boundary)
    // For each node, we will compute the distance to the nearest boundary edge and set the target size field accordingly.
    // Parameters for the function
    const double h_min = 0.001; // Min size
    const double h_max = 0.0105; // Max size
    const double L = 0.0065; // length of the transition from h_min to h_max

    if (boundary->nedges == 0) {
        for (uint32_t i = 0; i < mesh->nnodes; i++){
            mesh->size_field[i] = h_max;
        }
        return 0;
    }
    
    for (int i = 0; i < mesh->nnodes ; i++){
        double ix = mesh->nodes[2*i];
        double iy = mesh->nodes[2*i+1];
        neirest_edge_st nearest_edge = quadtree_find_closest_edge(qt, ix, iy);
        if (!isfinite(nearest_edge.distance)) {
            return -1;
        }
        double ratio = fmin(nearest_edge.distance / L, 1.0);
        mesh->size_field[i] = h_min + (h_max - h_min) * ratio;
    }
    return 0;
}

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
}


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


static int respects_min_spacing(const mesh_st *mesh, const double point[2], double min_spacing){
    for (uint32_t v = 0; v < mesh->nnodes; ++v) {
        double dx = point[0] - mesh->nodes[2 * v];
        double dy = point[1] - mesh->nodes[2 * v + 1];
        if (dx * dx + dy * dy < min_spacing * min_spacing) return 0;
    }
    return 1;
}
uint32_t mesh_refine_step(mesh_st *mesh, boundary_st *boundary, double **fields, uint32_t nfields, cavity_st *cavity){
    double rho = 2.0; // Aspect ratio threshold for bad triangles
    (void)boundary; // The current twins identify the boundary after every insertion.
    int inserted = 0;
    for (uint32_t T = 0 ; T < mesh->nelems; T++){
        // Is the triangle bad ?
        uint32_t vertices[3];
        get_vertices_triangle(mesh, T, vertices);

        double target_size = (
            mesh->size_field[vertices[0]] +
            mesh->size_field[vertices[1]] +
            mesh->size_field[vertices[2]]
        ) / 3.0;

        double min_spacing = 0.7 * target_size;
        if (!triangle_is_bad(mesh, T, rho, target_size)) {
            continue; // Triangle is good, move to the next one
        }
        // The triangle is bad, we need to refine it
        // What is its circumcenter
        double circumcenter[2];
        if(triangle_circumcenter(mesh, T, circumcenter) < 0) {
            printf("Triangle %u is degenerate, skipping.\n", T);
            // Degenerate triangle, skip it
            continue;
        }


        // Does it encroach any boundary segment ?
        int hit = -1;
        for (uint32_t he = 0; he < 3 * mesh->nelems; ++he) {
            if (mesh->twin[he] != -1) continue;
            uint32_t v0 = get_he_origin(mesh, he);
            uint32_t v1 = get_he_origin(mesh, get_he_next(he));
            if (point_encroaches_segment(mesh, circumcenter, v0, v1)){

                hit = he;
                break; // We found an encroached segment, no need to check further
            }
        }
        if (hit >= 0){
            // Split segment, update boundary

            uint32_t he = (uint32_t)hit;
            uint32_t v0 = get_he_origin(mesh, he);
            uint32_t v1 = get_he_origin(mesh, get_he_next(he));
            double candidate[2] = {
                0.5 * (mesh->nodes[2*v0] + mesh->nodes[2*v1]),
                0.5 * (mesh->nodes[2*v0+1] + mesh->nodes[2*v1+1])
            };
            if (!respects_min_spacing(mesh, candidate, min_spacing)) continue;
            uint32_t midpoint = split_segment(mesh, v0, v1, cavity, he);
            if (midpoint == VERTEX_INFINITY) continue;
            //printf("Split boundary segment (%u, %u) at node %u.\n", v0, v1, midpoint);
            interpolate_fields_splitting(&mesh->size_field, 1, v0, v1, midpoint); 
            interpolate_fields_splitting(fields, nfields, v0, v1, midpoint);
        }
        else {
            if (!respects_min_spacing(mesh, circumcenter, min_spacing)) continue;
            uint32_t seed = stochastic_visibility_walk(mesh, circumcenter, T, NULL);
            if (seed == VERTEX_INFINITY) continue;
            // The circumcenter does not encroach any boundary segment, we can insert it
            uint32_t new_point_index = mesh->nnodes;
            mesh->nnodes += 1;
            if (mesh->nnodes >= mesh->nodes_capacity) {
                if (increase_nodes_capacity(mesh) < 0){
                    printf("Error in student_mesh.c/%s: Increase nodes capacity failed.\n", __FUNCTION__);
                    mesh->nnodes -= 1;
                    continue; // Insertion failed
                } 
            }
            double px = circumcenter[0];
            double py = circumcenter[1];
            mesh->nodes[2 * new_point_index] = px;
            mesh->nodes[2 * new_point_index + 1] = py;
            uint32_t A = mesh->elems[3*seed]; uint32_t B = mesh->elems[3*seed+1]; uint32_t C = mesh->elems[3*seed+2];
            double ax = mesh->nodes[2*A]; double ay = mesh->nodes[2*A+1];
            double bx = mesh->nodes[2*B]; double by = mesh->nodes[2*B+1];
            double cx = mesh->nodes[2*C]; double cy = mesh->nodes[2*C+1];
            double det = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
            // Le triangle doit être non dégénéré (det différent de zéro).

            double wb = ((px - ax) * (cy - ay) - (py - ay) * (cx - ax)) / det;
            double wc = ((bx - ax) * (py - ay) - (by - ay) * (px - ax)) / det;
            double wa = 1.0 - wb - wc;
            uint32_t inserted_in = insert_point( mesh, new_point_index, cavity, seed, NULL);
            if (inserted_in == VERTEX_INFINITY) {
                printf("Error in student_mesh.c/%s: Insertion of circumcenter failed.\n", __FUNCTION__);
                mesh->nnodes -= 1; // Rollback insertion
                continue;
            }
            interpolate_fields_insertion(mesh, &mesh->size_field, 1, A, B, C, new_point_index, wa, wb, wc);
            interpolate_fields_insertion(mesh, fields, nfields, A, B, C, new_point_index, wa, wb, wc);
        }
        return 1; // We inserted a point, we can return now to avoid modifying the mesh while iterating over it
    }
    return inserted;
}

void interpolate_fields_splitting(double **fields, uint32_t nfields, uint32_t v0, uint32_t v1, uint32_t midpoint)
{
    if (fields == NULL || *fields == NULL || nfields == 0) {
        return;
    }

    double *values = *fields;
    for (uint32_t i = 0; i < nfields; ++i) {
        double f0 = values[v0 * nfields + i];
        double f1 = values[v1 * nfields + i];
        values[midpoint * nfields + i] = 0.5 * (f0 + f1);
    }
}

void interpolate_fields_insertion(mesh_st *mesh, double **fields, uint32_t nfields, uint32_t a, uint32_t b, uint32_t c, uint32_t new_point_index, 
    double wa, double wb, double wc){
    if (fields != NULL && *fields != NULL) {
        double *values = *fields;
        for (uint32_t i = 0; i < nfields; ++i) {
            values[(size_t)new_point_index * nfields + i] =
                wa * values[(size_t)a * nfields + i] +
                wb * values[(size_t)b * nfields + i] +
                wc * values[(size_t)c * nfields + i];
        }
    }
}

// Main Chew refinement function
uint32_t mesh_adapt(mesh_st* mesh, boundary_st* boundary, double** fields, uint32_t const nfields){
    // Initialize the target size field.
    // The size field is read before the refinement for alpha shape computation, so we need to initialize it before the refinement.
    // It's being done in student_triangulation.c
    //if (initialize_naive_size_field(mesh) != 0) {
    //    return 0;
    //}

    // As I understood it pfields is the data (speed, pressure) at each node
    // Because we are adding nodes we need to interpolate this data at the new nodes

    const uint32_t max_added_nodes = 32; // arbitrary, to avoid infinite loops
    double *pfields = NULL;

    if (fields != NULL && *fields != NULL && nfields > 0) {
        size_t max_nodes = (size_t)mesh->nnodes + max_added_nodes;
        if (max_nodes > SIZE_MAX / sizeof *pfields / nfields) {
            return 0;
        }

        pfields = realloc(*fields, max_nodes * nfields * sizeof *pfields);
        if (pfields == NULL) {
            return 0;  // *fields pointe toujours vers l'ancien tableau.
        }
        *fields = pfields;
    }


    cavity_st cavity = {0};
    if (allocate_cavity(&cavity, mesh->nelems * 10) != 1) {
        return 0; // Allocation failed
    }
    uint32_t added_nodes = 0;

    while (added_nodes < max_added_nodes) {
        uint32_t inserted = mesh_refine_step(mesh, boundary, &pfields, nfields, &cavity);
        if (!inserted) {
            break; // No more points to insert, we are done
        }
        added_nodes++;
    }
    if (added_nodes != 0){
        //printf("Added %u nodes during refinement.\n", added_nodes);
    }
    
    if (fields != NULL && nfields > 0) {
        *fields = pfields;
    }

    free(cavity.elems);
    free(cavity.is_in_cavity);
    free(cavity.rim_starting_vertex);
    free(cavity.rim_twin_he);
    return added_nodes;
}

uint32_t node_to_coarsen(mesh_st *mesh, node_type_et *node_type){

    // Only consider triangles with a circumradius below some percentage of the local target.
    const double coarsening_ratio = 0.15;
    double best_ratio = coarsening_ratio;
    uint32_t candidate = UINT32_MAX;

    for (uint32_t T = 0; T < mesh->nelems; T++){

        uint32_t vertices[3];
        get_vertices_triangle(mesh, T, vertices);

        double target_size = (
            mesh->size_field[vertices[0]] +
            mesh->size_field[vertices[1]] +
            mesh->size_field[vertices[2]]
        ) / 3.0;

        if (target_size <= 0.0)
            continue;

        double radius = triangle_circumradius(mesh, T);
        double ratio = radius / target_size;

        if (ratio >= best_ratio)
            continue;

        for (uint32_t i = 0; i < 3; i++){

            uint32_t v = vertices[i];

            if (node_type[v] == BULK){
                best_ratio = ratio;
                candidate = v;
                break;
            }
        }
    }

    return candidate;
}
