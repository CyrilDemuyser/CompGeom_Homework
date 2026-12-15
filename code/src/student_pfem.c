// Set of helper functions for 4_1_complete_project.c
#include "student_pfem.h"
#include <stdlib.h>
#include <limits.h>
#include <stdio.h>
#include "student_delaunay.h"
#include "student_hilbert.h"
#include "student_mesh.h"
#include "student_refinement.h"
#include "predicates.h"
#include "project_solver.h"
#include "student_spatial_search.h"
#include "He_st.h"
#include <string.h>

/*
==================== CLARIFICATIONS ON THE SIZE FIELD ====================
- The size field is a scalar value associated with each node in the mesh.
- The size field doesn't tell us how large our triangles currently are:
  → it tells us how large they SHOULD IDEALLY be.

That is why an ADAPTIVE MESH REFINEMENT algorithm is possible.
1. Physical simulation          → Calculate particle positions, velocities, free-surface geometry, etc.;
2. Construct the size field     → Determine the desired mesh resolution at different locations;
3. Evaluate the existing mesh   → Compare actual element sizes against desired sizes;
4. Adapt the mesh               → Refine, coarsen or preserve elements as appropriate;
5. Continue the simulation      → Use the updated mesh for the next computational step;

==================== RELATION WITH ALPHA SHAPE ============================
The size field and the alpha shape control two different aspects of the mesh, but they can influence one another.
- The size field controls the desired spatial resolution 
  → how large should the mesh elements be?
- The alpha shape controls the geometrical representation of the point cloud: 
  → which regions should be considered part of the reconstructed domain, including its boundary and holes?

By introducing a locally assigned alpha, we are essentially making the geometrical reconstruction criterion spatially dependent.
(see student_alpha.h and student_alpha.c for more details)

______________________________________________________________________________________________
                |    ALPHA SHAPE	                 |   SIZE FIELD
----------------------------------------------------------------------------------------------
Main purpose	|    Geometrical reconstruction	     |   Mesh resolution
Controls	    |    Triangle acceptance	         |   Desired element dimensions
Small value	    |    Tighter reconstruction	         |   Finer mesh
Large value	    |    More permissive reconstruction	 |   Coarser mesh
Main concern	|    Correct geometry and topology	 |   Computational efficiency and accuracy
______________________________________________________________________________________________
===========================================================================
*/

int pfem_save_step(const char *filename, const mesh_st *mesh, const double *uvp,
                   const node_type_et *node_type, double time, double dt) {
    if (!filename || !mesh || !mesh->nodes || !mesh->elems || !uvp || !node_type)
        return 0;

    FILE *file = fopen(filename, "wx");
    if (!file) {
        perror(filename);
        return 0;
    }

    fprintf(file, "# vtk DataFile Version 3.0\nPFEM\nASCII\nDATASET UNSTRUCTURED_GRID\n");
    fprintf(file, "FIELD FieldData 2\nTIME 1 1 double\n%.17g\nDT 1 1 double\n%.17g\n", time, dt);
    fprintf(file, "POINTS %u double\n", mesh->nnodes);
    for (size_t node = 0; node < mesh->nnodes; ++node)
        fprintf(file, "%.17g %.17g 0\n", mesh->nodes[2*node], mesh->nodes[2*node+1]);

    fprintf(file, "CELLS %u %zu\n", mesh->nelems, (size_t)4 * mesh->nelems);
    for (size_t tri = 0; tri < mesh->nelems; ++tri) {
        const uint32_t *vertices = mesh->elems + 3*tri;
        fprintf(file, "3 %u %u %u\n", vertices[0], vertices[1], vertices[2]);
    }
    fprintf(file, "CELL_TYPES %u\n", mesh->nelems);
    for (size_t tri = 0; tri < mesh->nelems; ++tri)
        fputs("5\n", file);

    fprintf(file, "POINT_DATA %u\nVECTORS velocity double\n", mesh->nnodes);
    for (size_t node = 0; node < mesh->nnodes; ++node)
        fprintf(file, "%.17g %.17g 0\n", uvp[3*node], uvp[3*node+1]);
    fputs("SCALARS pressure double 1\nLOOKUP_TABLE default\n", file);
    for (size_t node = 0; node < mesh->nnodes; ++node)
        fprintf(file, "%.17g\n", uvp[3*node+2]);
    fputs("SCALARS node_type int 1\nLOOKUP_TABLE default\n", file);
    for (size_t node = 0; node < mesh->nnodes; ++node)
        fprintf(file, "%d\n", (int)node_type[node]);
    if (mesh->size_field) {
        fputs("SCALARS size_field double 1\nLOOKUP_TABLE default\n", file);
        for (size_t node = 0; node < mesh->nnodes; ++node)
            fprintf(file, "%.17g\n", mesh->size_field[node]);
    }

    int failed = ferror(file);
    if (fclose(file) != 0 || failed) {
        fprintf(stderr, "Cannot finish writing %s\n", filename);
        remove(filename);
        return 0;
    }
    return 1;
}

double compute_dt(
    mesh_st *mesh,  // current triangular mesh structure
    double* uvp,    // velocity and pressure values at each node
    double beta,    // safety factor controlling the time step
    double dt_max)  // maximum allowed time step
    {
    double U_max2 = 0.0;

    // Find max velocity magnitude among all nodes in the mesh
    for (uint32_t i = 0; i < mesh->nnodes; ++i) {
        double u = uvp[3*i];
        double v = uvp[3*i + 1];
        U_max2 = fmax(U_max2, u*u + v*v);
    }
    double U_max = sqrt(U_max2); 

    // Find smallest altitude among all triangles in the mesh
    double smallest_alt = INFINITY;
    for (uint32_t i = 0; i < mesh->nelems; i++){
        uint32_t a_idx = mesh->elems[3*i];
        uint32_t b_idx = mesh->elems[3*i+1];
        uint32_t c_idx = mesh->elems[3*i+2];
        double ax = mesh->nodes[2*a_idx]; double ay = mesh->nodes[2*a_idx+1];
        double bx = mesh->nodes[2*b_idx]; double by = mesh->nodes[2*b_idx+1];
        double cx = mesh->nodes[2*c_idx]; double cy = mesh->nodes[2*c_idx+1];
        double ab = hypot(bx - ax, by - ay);
        double bc = hypot(cx - bx, cy - by);
        double ca = hypot(ax - cx, ay - cy);
        // we don't use double_distance from predicates.h because we want to avoid overflow and underflow issues

        double twice_area = fabs((bx - ax) * (cy - ay)
                            - (by - ay) * (cx - ax));
        double longest = fmax(ab, fmax(bc, ca));
        double altitude = longest > 0.0 ? twice_area / longest : 0.0;
        if (altitude < smallest_alt){
            smallest_alt = altitude;
        }
        /*
        area = 0.5 * |(bx - ax)(cy - ay) - (by - ay)(cx - ax)|
        altitude = 2 * area / longest_side
        This formula is derived from the area of a triangle and the definition of altitude.
        The altitude is the perpendicular distance from a vertex to the opposite side (the base).
        */
    }

    if (mesh->nelems == 0 || !isfinite(smallest_alt) || smallest_alt <= 0.0){
        return 0.0;  // Empty mesh or degenerate triangle    
    }
    if (U_max == 0.0){
        return dt_max;
    }

    double new_dt = fmin(dt_max, beta * smallest_alt / U_max);
    //double current_CFL = U_max * new_dt / smallest_alt;
    //printf("Current CFL : %f\n", current_CFL);

    return new_dt;
    /*
    - Smaller mesh elements → smaller time step.
    - Higher fluid velocities → smaller time step.
    - beta controls how conservative the time step is.
    - dt_max prevents the time step from becoming too large.
    */
}

int pfem_prepare_solver_mesh(mesh_st *mesh, double *uvp, boundary_st *boundary) {
    if (!mesh->nelems || !mesh->nnodes) return 0;
    uint32_t *index = malloc((size_t)mesh->nnodes * sizeof(*index));
    if (!index) return 0;
    // Identify nodes that belong to triangles
    for (uint32_t i = 0; i < mesh->nnodes; ++i) index[i] = UINT32_MAX;

    // Count boundary edges and mark nodes that are part of triangles
    uint32_t boundary_count = 0;
    for (uint32_t he = 0; he < 3 * mesh->nelems; ++he) { // (a triangular mesh has three half-edges per triangle, so there are 3 * mesh->nelems entries)
        uint32_t vertex = mesh->elems[he]; // Every vertex appearing in mesh->elems is marked as used.
        if (vertex >= mesh->nnodes) {
            free(index); // 
            return 0;
        }
        index[vertex] = 0;
        if (mesh->twin[he] == -1) ++boundary_count; // (a half-edge without a twin is a boundary half-edge)
    }
    uint32_t *edges = malloc((size_t)2 * boundary_count * sizeof(*edges));
    if (!edges && boundary_count) {
        free(index);
        return 0;
    }

    // Compact the mesh nodes and uvp arrays, and update the indices in mesh->elems
    uint32_t count = 0;
    for (uint32_t old = 0; old < mesh->nnodes; ++old) {
        if (index[old] == UINT32_MAX) continue;
        index[old] = count;
        if (old != count) {
            memcpy(mesh->nodes + 2*count, mesh->nodes + 2*old, 2*sizeof(double));
            memcpy(uvp + 3*count, uvp + 3*old, 3*sizeof(double));
            if (mesh->size_field) mesh->size_field[count] = mesh->size_field[old];
        }
        ++count;
    }
    mesh->nnodes = count;

    // Update triangle connectivity to reflect the new node indices
    for (uint32_t he = 0; he < 3 * mesh->nelems; ++he) {
        mesh->elems[he] = index[mesh->elems[he]];
        mesh->startHE[mesh->elems[he]] = he;
    }
    free(index);

    // Extract boundary edges and their corresponding nodes
    uint32_t j = 0;
    for (uint32_t he = 0; he < 3 * mesh->nelems; ++he) {
        if (mesh->twin[he] != -1) continue;
        uint32_t vertex = mesh->elems[he];
        mesh->startHE[vertex] = he;
        edges[j++] = vertex;
        edges[j++] = mesh->elems[get_he_next(he)];
    }
    *boundary = (boundary_st){ // not a copy of the coordinates, but a POINTER to mesh->nodes
        .nodes = mesh->nodes, 
        .nnodes = count,
        .edges = edges, // separately allocated (that's why we need to free it later)
        .nedges = boundary_count
    };
    return 1;
}


int advect_nodes(mesh_st *mesh, boundary_st *fluid_boundary, node_type_et *node_type, quadtree_st *solid_qt, double* uvp, physical_props_st props){
    /*
    For a node at position (x_node, y_node) with velocity (u, v), the new position after time dt is:
    x_new = x_node + u * dt
    y_new = y_node + v * dt
    */
    double dt = props.dt;
    double fraction;
    double safeguard = 1e-16;
    for (int i = 0; i < mesh->nnodes; i++){
        double x_node = mesh->nodes[2*i];
        double y_node = mesh->nodes[2*i+1];
        double x_new = x_node + uvp[3*i] * dt;
        double y_new = y_node + uvp[3*i+1] * dt;
        // ATTENTION: moving a node directly to its new position might cause it to cross a solid wall.
        // → need to implement a safeguard
        double trajectory[4] = {
            x_node, y_node,   // Start : 0
            x_new,  y_new     // End   : 1
        };
        
        // Does the segment from the original node position 
        // to its proposed new position intersect any solid boundary edge?
        // → If it does, the function retrieves the intersection parameter t
        intersection_st intersected_edge = quadtree_find_intersecting_edge(solid_qt, trajectory, 0, 1);
        // x(t) = x_node + t*(x_new - x_node)
        // t=0 → original position, t=1 → new position
        if (intersected_edge.intersects){
            fraction = intersected_edge.t - safeguard; // stop right before the intersection point
            // otherwise it completes the entire movement (cross the wall)
        } else{
            fraction = 1.0;
        }
        mesh->nodes[2*i]     = x_node + fraction * (x_new - x_node);
        mesh->nodes[2*i + 1] = y_node + fraction * (y_new - y_node);
    }
    return 1;
}
// ATTENTION: no modifications to the velocity or the fluid solution,
// just limit the geometrical displacement to prevent nodes from crossing solid boundaries

int classify_nodes(node_type_et * node_type, boundary_st *fluid_boundary, quadtree_st *solid_qt){
    // a node is "hitting" the wall if the distance from it is < 1e-5
    double min_dist = 1e-14;
    // For each node belonging to bnd_edges
    for (uint32_t i = 0; i < fluid_boundary->nedges; i++){
        for (uint32_t j = 0; j < 2; j++){
            // Retrieve its index
            uint32_t node_index = fluid_boundary->edges[2*i + j];

            // If its already been processed just skip
            if (node_type[node_index] != BULK){
                continue;
            }

            // Classify as WALL if within contact tolerance
            double x = fluid_boundary->nodes[2*node_index];
            double y = fluid_boundary->nodes[2*node_index+1];
            double distance = quadtree_find_closest_edge(solid_qt, x, y).distance;
            if (distance < min_dist){
                node_type[node_index] = WALL;
            }
            else{
                // Otherwise its a free-surface (at the boundary but not at wall)
                node_type[node_index] = FREE_SURFACE;
            }
        }
    }
    return 1;
}


// For geometries where the fluid is on both sides of the solid boundary
// We don't want to triangulate across the solid !
// So we'll remove at each step any triangle that crosses the boundary
// Easy case : the two nodes are NOT on the wall, you just check if there is an intersection
// But what if they're both on the wall ? You can't check for an intersection because there are none
//
//  |       |
//  .-------.
//  |       |
//  |       |

int filter_wall_crossing_triangles(mesh_st *mesh, boundary_st solid_boundary, quadtree_st *solid_qt){
    if (!solid_qt->nedges) return 0;
    /*
    The Delaunay triangulation and alpha-shape filtering operate on the fluid nodes. 
    They do not automatically know that certain regions of the domain are occupied by solid walls.
    Consequently, a triangle might be generated that crosses a wall, 
    even though its vertices are individually located in acceptable positions.

    → this function prevents those triangles from being included in the mesh by removing them.
    */
    const double eps = 1e-10; // small tolerance to avoid numerical issues when checking for intersections
    int removed = 0;

    uint32_t *candidates = malloc(solid_qt->nedges * sizeof(*candidates));
    uint32_t *visited = calloc(solid_qt->nedges, sizeof(*visited));

    if (!candidates || !visited) {
        free(candidates);
        free(visited);
        return -1;
    }

    // Need to iterate backwards because remove_triangles replaces with LAST triangle
    for (int64_t i = (int64_t)mesh->nelems - 1; i >= 0; i--) {

        uint32_t *vertices = &mesh->elems[3*i];
        uint32_t A = vertices[0];
        uint32_t B = vertices[1];
        uint32_t C = vertices[2];

        bbox_st current_bbox = bbox_empty();

        for (int j = 0; j < 3; j++) {
            bbox_add_edge(&current_bbox, mesh->nodes, vertices[j], vertices[(j+1)%3]);
        }

        uint32_t ncandidates = 0;

        quadtree_get_edges_in_bbox(solid_qt, &solid_qt->qnodes[0], current_bbox,
                                   candidates, &ncandidates, visited, (uint32_t)i + 1);

        int invalid = 0;

        for (uint32_t j = 0; j < ncandidates; j++){
            uint32_t edge_id = candidates[j];
            uint32_t P = solid_qt->edges[2*edge_id];
            uint32_t Q = solid_qt->edges[2*edge_id+1];

            if (segment_enters_triangle_interior(&solid_qt->nodes[2*P], &solid_qt->nodes[2*Q],
                                                 &mesh->nodes[2*A], &mesh->nodes[2*B], &mesh->nodes[2*C])){
                invalid = 1;
                break;
            }

        }

        double center[2];
        triangle_centroid(mesh, i, center);

        if (!point_inside_domain(center[0], center[1], solid_boundary)){
            remove_triangle(mesh, i);
            continue;
        }

        if (invalid){
            if (remove_triangle(mesh, (uint32_t)i) < 0) {
                removed = -1;
                break;
            }
            removed++;
        }
    }
    free(visited);
    free(candidates);

    return removed;
}



boundary_st extract_free_surface_edges(boundary_st *boundary, node_type_et *node_type){
    boundary_st surface = {0};

    surface.nodes = boundary->nodes;
    surface.nnodes = boundary->nnodes;

    surface.edges = malloc(
        (size_t)2 * boundary->nedges * sizeof(uint32_t)
    );

    if (!surface.edges)
        return surface;

    for (uint32_t i = 0; i < boundary->nedges; i++){
        uint32_t a = boundary->edges[2*i];
        uint32_t b = boundary->edges[2*i+1];

        if (node_type[a] == WALL && node_type[b] == WALL)
            continue;

        surface.edges[2*surface.nedges] = a;
        surface.edges[2*surface.nedges+1] = b;

        surface.nedges++;
    }

    return surface;
}