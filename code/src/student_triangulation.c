#include "student_triangulation.h"
#include <stdlib.h>
#include <limits.h>
#include <stdio.h>
#include "student_delaunay.h"
#include "student_hilbert.h"
#include "student_mesh.h"
#include "student_refinement.h"
#include "predicates.h"

// Documentation can be found in student_triangulation.h

// Revision of concepts : "Voronoi diagram, Delaunay and Alpha complexes: A Visual Intro [Ondřej Draganov]"
// link → https://www.youtube.com/watch?v=-XCVn73p3xs

/*
REASONMENT BEHIND THESE FUNCTIONS:
Incremental Delaunay triangulation approach:
→ each new point is inserted into an existing triangulation
→ the affected region is retriangulated

SEQUENCE OF OPERATIONS:
1. Initialise the predicates            :   exactinit()  
→ Prepare robust geometric tests such as orient2d and incircle.
2. Allocate mesh memory                 :   mesh_allocate_triangles(), mesh_allocate_twins()
→ Reserve space for triangles, half-edges and vertex connectivity.
3. Create the initial triangulation     :   create_initial_triangle()
→ Build one real triangle and its surrounding ghost triangles.
4. Determine the insertion order        :   compute_hilbert_keys() → sort_points_by_hilbert()
→ Order the points spatially to improve the efficiency of subsequent searches.
5. Insert points one by one             :   stochastic_visibility_walk() → grow_cavity_BFS() → retriangulating()
→ Locate each point, identify the triangles to remove, and create new triangles around it.
6. Remove ghost triangles               :   discard_ghost()
→ Keep the final triangulation of the actual input points.
7. Optional: Check Delaunay condition   :   check_empty_circles()
→ Ensure that the triangulation remains valid and efficient as points are added.
*/

void mesh_triangulate(mesh_st * mesh) {
    // init the predicate
    exactinit();
    // Reuse existing memory if it exists, otherwise allocate and compute
    //printf("Starting triangulation for %u nodes.\n", mesh->nnodes);
    mesh->nodes_capacity = mesh->nnodes;
    
    mesh->nelems = 0;
    if (mesh->nnodes < 3 || mesh->nnodes > INT_MAX / 6) return;
    uint32_t triangle_capacity = 2 * mesh->nnodes - 2; // max number of triangles in a 2D triangulation with n vertices is 2n - 2
    if (mesh->elems_capacity == NULL) {
        mesh->elems_capacity = triangle_capacity;
        mesh_allocate_triangles(mesh, triangle_capacity);
        mesh_allocate_twins(mesh, triangle_capacity);
        mesh_allocate_startHE(mesh, triangle_capacity);
    }
    if (mesh->elems_capacity < triangle_capacity) {
        increase_elems_capacity(mesh);
    }

    // Create initial triangles
    uint32_t initial_vertices[3];
    create_initial_triangle(mesh, initial_vertices);
    //printf("After create initial triangle : nelems = %u\n", mesh->nelems);
    if (mesh->nelems == 0){
        return;
    }
    //printf("Initial triangle created with %u elements.\n", mesh->nelems);
    //print_triangles(mesh);

    


    // Hilbert
    /* FROM COURSE LESSONS NOTES:
    •	2 points that are close in space, are not necessarily close in the the curve (might be far away along the “rope”, if we were to straighten it)
    •	2 points that are close in the the curve, are close!
    → USEFUL because the next point to insert is likely to be relatively close to the previously inserted point. 
    → This can make the visibility walk faster, since it can start from the previous triangle 
    rather than searching the entire mesh from scratch.
    */
    uint32_t* points_order = (uint32_t*)malloc(sizeof(uint32_t) * mesh->nnodes);
    uint64_t* hilbert_keys = (uint64_t*)malloc(sizeof(uint64_t) * mesh->nnodes);
    cavity_st cavity = {0};
    if (!points_order || !hilbert_keys || allocate_cavity(&cavity, triangle_capacity) < 0) {
        mesh->nelems = 0;
        free(cavity.elems);
        free(cavity.is_in_cavity);
        free(cavity.rim_starting_vertex);
        free(cavity.rim_twin_he);
        free(points_order);
        free(hilbert_keys);
        return;
    }
    compute_hilbert_keys(mesh->nodes, mesh->nnodes, hilbert_keys, 32);
    //printf("Computed Hilbert keys for %u nodes.\n", mesh->nnodes);
    sort_points_by_hilbert(points_order, mesh->nnodes, hilbert_keys);
    //printf("Sorted points by Hilbert order.\n");
    uint32_t T0 = 0; // Start with the first triangle (the initial triangle)
    

    for (uint32_t i = 0; i < mesh->nnodes; i++) {
        //printf("Processing point %u (Hilbert order %u).\n", points_order[i], i);
        //print_triangles(mesh);
        uint32_t p = points_order[i];
        if (p == initial_vertices[0] || p == initial_vertices[1] || p == initial_vertices[2]) {
            continue; // Skip the initial triangle vertices
        }
        T0 = insert_point(mesh, p, &cavity, T0, NULL); // Pass NULL for stats since we are not tracking them here
        if (T0 == VERTEX_INFINITY) {
            mesh->nelems = 0;
            free(cavity.elems);
            free(cavity.is_in_cavity);
            free(cavity.rim_starting_vertex);
            free(cavity.rim_twin_he);
            free(points_order);
            free(hilbert_keys);
            return;
        }
    }

    

    //printf("MESH BEFORE DISCARDING\n");
    //print_triangles(mesh);

    
    discard_ghost(mesh);

    //printf("MESH AFTER DISCARDING\n");
    //print_triangles(mesh);

    /*
    int check_flag = check_empty_circles(mesh);
    if (check_flag){
        //printf("C'est bon :)\n");
    }
    else{
        printf("CE N'EST PAS UNE DELAUNAY 0.0\n");
    }
    */

    // Free
    free(cavity.elems);
    free(cavity.is_in_cavity);
    free(cavity.rim_starting_vertex);
    free(cavity.rim_twin_he);
    free(points_order);
    free(hilbert_keys);
}

void mesh_triangulate_benchmark(
    mesh_st* mesh,
    insertion_order_t order, // to specify the insertion order (unsorted or Hilbert)
    walking_stats_t* stats // to evaluate the walking cost of the stochastic visibility walk
){
// MOSTLY COPIED FROM mesh_triangulate() WITH THE ADDITION OF WALKING STATS

    if (stats != NULL) {
        *stats = (walking_stats_t){0};
    } // before the insertion loop, reset the statistics


    // init the predicate
    exactinit();
    // Reuse existing memory if it exists, otherwise allocate and compute
    //printf("Starting triangulation for %u nodes.\n", mesh->nnodes);
    mesh->nodes_capacity = mesh->nnodes;
    
    mesh->nelems = 0;
    if (mesh->nnodes < 3 || mesh->nnodes > INT_MAX / 6) return;
    uint32_t triangle_capacity = 2 * mesh->nnodes - 2; // max number of triangles in a 2D triangulation with n vertices is 2n - 2
    if (mesh->elems_capacity == NULL) {
        mesh->elems_capacity = triangle_capacity;
        mesh_allocate_triangles(mesh, triangle_capacity);
        mesh_allocate_twins(mesh, triangle_capacity);
        mesh_allocate_startHE(mesh, triangle_capacity);
    }
    if (mesh->elems_capacity < triangle_capacity) {
        increase_elems_capacity(mesh);
    }

    // Create initial triangles
    uint32_t initial_vertices[3];
    create_initial_triangle(mesh, initial_vertices);
    //printf("After create initial triangle : nelems = %u\n", mesh->nelems);
    if (mesh->nelems == 0){
        return;
    }
    //printf("Initial triangle created with %u elements.\n", mesh->nelems);
    //print_triangles(mesh);

    


    // Hilbert (SUBSTANTIAL CHANGE HERE: we only compute Hilbert keys if the order is INSERTION_HILBERT)
    /*
    - If order == INSERTION_HILBERT, we compute the Hilbert keys and sort the points accordingly.
    - If order == INSERTION_UNSORTED, we simply use the original order of points in mesh->nodes.
    */
    uint32_t* points_order = malloc(sizeof(uint32_t) * mesh->nnodes);
    uint64_t* hilbert_keys = malloc(sizeof(uint64_t) * mesh->nnodes);

    cavity_st cavity = {0};

    if (!points_order || !hilbert_keys || allocate_cavity(&cavity, triangle_capacity) < 0) {

        free(cavity.elems);
        free(cavity.is_in_cavity);
        free(cavity.rim_starting_vertex);
        free(cavity.rim_twin_he);
        free(points_order);
        free(hilbert_keys);

        mesh->nelems = 0;
        return;
    }
    
    // Original insertion order: 0, 1, 2, ...
    for (uint32_t i = 0; i < mesh->nnodes; i++) {
        points_order[i] = i;
    }

    // Apply Hilbert sorting ONLY when requested
    if (order == INSERTION_HILBERT) {
        compute_hilbert_keys(mesh->nodes, mesh->nnodes, hilbert_keys, 32);

        sort_points_by_hilbert(points_order, mesh->nnodes, hilbert_keys);
    }

    
    int success = 1;

    uint32_t T0 = 0; // Start with the first triangle (the initial triangle)

    for (uint32_t i = 0; i < mesh->nnodes; i++) {
        //printf("Processing point %u (Hilbert order %u).\n", points_order[i], i);
        //print_triangles(mesh);
        uint32_t p = points_order[i];
        if (p == initial_vertices[0] || p == initial_vertices[1] || p == initial_vertices[2]) {
            continue; // Skip the initial triangle vertices
        }
        T0 = insert_point(mesh, p, &cavity, T0, stats); // Pass stats to insert_point for walking statistics
        if (T0 == VERTEX_INFINITY) {
            success = 0;
            mesh->nelems = 0;
            free(cavity.elems);
            free(cavity.is_in_cavity);
            free(cavity.rim_starting_vertex);
            free(cavity.rim_twin_he);
            free(points_order);
            free(hilbert_keys);
            return;
        }
        if (success) {
            printf("Triangulation completed successfully.\n");
        }
    }

    

    //printf("MESH BEFORE DISCARDING\n");
    //print_triangles(mesh);

    
    discard_ghost(mesh);

    //printf("MESH AFTER DISCARDING\n");
    //print_triangles(mesh);

    /*
    int check_flag = check_empty_circles(mesh);
    if (check_flag){
        //printf("C'est bon :)\n");
    }
    else{
        printf("CE N'EST PAS UNE DELAUNAY 0.0\n");
    }
    */

    if (stats != NULL && stats->n_walks > 0) {
        double average_steps =
            (double)stats->total_steps / stats->n_walks;

        printf("Walking statistics:\n");
        printf("  Number of walks: %u\n", stats->n_walks);
        printf("  Failed walks: %u\n", stats->failed_walks);
        printf("  Average triangles visited: %.2f\n", average_steps);
        printf("  Maximum triangles visited: %llu\n", stats->max_steps);
    }

    // Free
    free(cavity.elems);
    free(cavity.is_in_cavity);
    free(cavity.rim_starting_vertex);
    free(cavity.rim_twin_he);
    free(points_order);
    free(hilbert_keys);
}

uint32_t mesh_delete_elements(mesh_st* mesh, uint8_t const * to_delete){
    for (int64_t T = (int64_t)mesh->nelems - 1; T >= 0; --T) { // iterate backwards because remove_triangle() replaces a deleted triangle with the LAST triangle
        if (to_delete[T]) { // if the triangle is marked for deletion
            if (remove_triangle(mesh, (uint32_t)T) == -1) {
                return mesh->nelems; // if an error occurs, return the current number of elements
            }
        }
    }

    return mesh->nelems;
}

// This structure will become useful for the refinement part of the project, but is not used in the triangulation part
boundary_st mesh_get_boundary(mesh_st const *mesh){
    boundary_st boundary;

    boundary.nodes = mesh->nodes;
    boundary.nnodes = mesh->nnodes;

    // How many boundary half-edges are there? Count them first
    uint32_t nedges = 0;
    for (uint32_t he = 0; he < 3 * mesh->nelems; ++he) {
        if (mesh->twin[he] == -1) {
            nedges++;
        }
    }
    boundary.nedges = nedges;
    
    // Allocate enough space to store the boundary half-edge indices
    boundary.edges = malloc(nedges * sizeof(uint32_t)); 
    if (boundary.edges == NULL && nedges > 0) {
        boundary.nedges = 0;
        return boundary;
    }

    // Store the boundary half-edge indices
    uint32_t j = 0; 
    for (uint32_t he = 0; he < 3 * mesh->nelems; ++he) {
        if (mesh->twin[he] == -1) {
            boundary.edges[j] = he;
            j++;
        }
    }

    boundary.origin = NULL;
    boundary.outside = NULL;

    return boundary;
}