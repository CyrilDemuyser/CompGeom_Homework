// sections 1.2 and 1.4-1.6
#include "student_delaunay.h"
#include <stdlib.h>
#include <stdio.h>
#include "predicates.h"
#include "student_mesh.h"
#include "He_st.h"
#include "student_geometry.h"

/* Reminder about TRIANGLES:

mesh->elems[3 * T + i]  →  triangle T with vertex i

triangle 0 → elems[0], elems[1], elems[2]
triangle 1 → elems[3], elems[4], elems[5]
triangle 2 → elems[6], elems[7], elems[8]

twin[he]  →  tells which half edge belongs to the triangle on the other side of this (he) half edge
Each triangle has 3 half edges  →  T = twin_index / 3;
*/

/* Reminder about PREDICATES:

orient2d > 0     C is to the left
orient2d < 0     C is to the right
orient2d = 0     A, B, C are collinear

incircle > 0     D is inside the circumcircle of A, B, C
incircle < 0     D is outside the circumcircle of A, B, C
incircle = 0     D is on the circumcircle of A, B, C
*/


void create_initial_triangle(mesh_st* mesh, uint32_t* initial_vertices) {
    // Check if at least 3 points in nodes
    if (mesh->nnodes < 3) {
        // Not enough points to form a triangle
        printf("Error in student_delaunay.c/%s: Not enough points to form a triangle.\n", __FUNCTION__);
        return;
    }

    // Pick three non-collinear points
    int a = 0, b = 1, c = 2;
    double* first_point  = &mesh->nodes[2 * a]; // gives x coordinate (y would be 2*n + 1, the odd positions)
    double* second_point = &mesh->nodes[2 * b];
    double* third_point  = &mesh->nodes[2 * c];

    // Check if the points are collinear
    double orientation = orient2d(first_point, second_point, third_point);
    int valid_triangle_flag = 0;
    if (orientation == 0) {
        // Points are collinear, need to find a non-collinear point
        for (int i = 3; i < mesh->nnodes; ++i) { // checks all the other nodes until it finds a non collinear
            third_point = &mesh->nodes[2 * i]; // x coordinate of the third point
            orientation = orient2d(first_point, second_point, third_point);
            if (orientation != 0) {
                c = i;
                valid_triangle_flag = 1;
                break;
            }
        }
        if (valid_triangle_flag != 1){
            mesh->nelems = 0;
            return;
        }
    }
    if (orientation < 0) {
        // Ensure counter-clockwise orientation
        int temp = b;
        b = c;
        c = temp;
        second_point = &mesh->nodes[2 * b];
        third_point = &mesh->nodes[2 * c];
    }

    // Create the initial triangle
    mesh->elems[0] = a;
    mesh->elems[1] = b;
    mesh->elems[2] = c;
    mesh->nelems = 1;

    // Create ghost triangle
    // 1
    mesh->elems[3*1 + 0] = b;
    mesh->elems[3*1 + 1] = a;
    mesh->elems[3*1 + 2] = VERTEX_INFINITY; // Ghost vertex
    mesh->nelems += 1;
    // 2
    mesh->elems[3*2 + 0] = c;
    mesh->elems[3*2 + 1] = b;
    mesh->elems[3*2 + 2] = VERTEX_INFINITY;
    mesh->nelems += 1;
    // 3
    mesh->elems[3*3 + 0] = a;
    mesh->elems[3*3 + 1] = c;
    mesh->elems[3*3 + 2] = VERTEX_INFINITY;
    mesh->nelems += 1;

    // Set up half-edges for the initial triangle and ghost triangles
    mesh->twin[0] = 3;
    mesh->twin[1] = 6;
    mesh->twin[2] = 9;
    mesh->twin[3] = 0;
    mesh->twin[4] = 11; //Boundary edge 11
    mesh->twin[5] = 7; //Boundary edge 7
    mesh->twin[6] = 1;
    mesh->twin[7] = 5; //Boundary edge 5
    mesh->twin[8] = 10; //Boundary edge 10
    mesh->twin[9] = 2;
    mesh->twin[10] = 8; //Boundary edge 8
    mesh->twin[11] = 4; //Boundary edge 4

    initial_vertices[0] = a;
    initial_vertices[1] = b;
    initial_vertices[2] = c;
}

// Little helper function to randomize the order of edges for stochastic visibility walk
static const int *random_edge_order(void){
    static const int orders[6][3] = {
        {0, 1, 2}, {0, 2, 1},
        {1, 0, 2}, {1, 2, 0},
        {2, 0, 1}, {2, 1, 0}
    };

    return orders[rand() % 6];
}

// Task 1.4
// In which triangle is the point
uint32_t stochastic_visibility_walk(mesh_st* mesh, double* point, uint32_t T_start) {
    // Start from certain triangle T0 because we need a starting point, and we can use the previous triangle as a starting point for the next point insertion
    uint32_t T = T_start;
    int failsafe_counter = 0; // To prevent infinite loops
    // Each loop : do we return T or do we move to a neighboring triangle ?
    // If we move to a neighboring triangle, we need to check if the point is inside that triangle or not, and if not, we need to move to another neighboring triangle.
    //We keep doing this until we find a triangle that contains the point or until we reach a ghost triangle -> 
    while (1) {
        if (is_ghost_triangle(mesh, T)) {
            // If T is a ghost triangle, we need to check if the point is inside the triangle
            uint32_t v1 = mesh->elems[3 * T + 0];
            uint32_t v2 = mesh->elems[3 * T + 1];
            double* p1 = &mesh->nodes[2 * v1];
            double* p2 = &mesh->nodes[2 * v2];
            if (orient2d(p1, p2, point) > 0) {
                // We are inside T
                return T;
            }
            int he_ab = 3 * T; // half-edge from a to b, we use this one because we want to go inside a real triangle (the other half-edges have VERTEX_INFINITY as start/end)
            int he_twin = mesh->twin[he_ab];
            T = he_twin / 3;
            continue;
        }

        // If T is a real triangle, we will check the orientation of the point with respect to each edge of the triangle
        // If the point is to the right of any edge, we will move to the neighboring triangle across that edge.
        // Otherwise it is inside the triangle and we return T.
        const int *vertices_order = random_edge_order();
        int flag = 0;
        for (int i = 0; i < 3; i++) {
            int he = 3 * T + vertices_order[i];
            uint32_t v1 = mesh->elems[he]; 
            uint32_t v2 = mesh->elems[get_he_next(he)];
            double* p1 = &mesh->nodes[2 * v1];
            double* p2 = &mesh->nodes[2 * v2];
            if (orient2d(p1, p2, point) < 0) {
                // The point is to the right of the edge, so we move to the neighboring triangle
                int he_twin = mesh->twin[T * 3 + vertices_order[i]];
                T = he_twin/3;
                flag = 1;
                break;
            }
        }
        if (!flag) {
            // No edge tested negative: p is inside T
            return T;
        }
        failsafe_counter++;
        if (failsafe_counter > 10000000) {
            printf("Error in student_delaunay/%s: Exceeded maximum iterations.\n", __func__);
            return -1;
        }
    }
}

// Task 1.5
/* FROM PROJECT STATEMENT:
a triangle belongs to the cavity if and only if p lies strictly inside its circumcircle (the incircle predicate)

→ Delaunay cavity = all triangles whose circumcircle contains P.
*/
uint32_t grow_cavity_BFS(mesh_st* mesh, double* point, uint32_t T0, cavity_st* cavity) {
    // BFS = Breadth-First Search
    //printf("Starting BFS cavity growth from triangle %u.\n", T0);


    uint32_t head = 0;  // Prochain triangle à traiter


    // The point is inside T0 -> T0 is part of the cavity
    cavity->elems[0] = T0;
    cavity->nelems = 1;
    cavity->is_in_cavity[T0] = 1;

    // We have triangles in the queue that we want to check if their neighbors are in the cavity or not, and if not, we check if the point is inside their circumcircle or not.
    // If it is, we add them to the cavity and to the queue to check their neighbors etc.
    while (head < cavity->nelems) { // processes all triangles currently in the queue
        uint32_t T = cavity->elems[head]; // pop front
        head++;

        for (int i = 0; i < 3; i++){ // for each triangle, we inspect its three neighbors
            uint32_t he = T * 3 + i;
            int he_twin = mesh->twin[he];
            if (he_twin == -1) {
                continue; // No twin, skip
            }

            int N = he_twin / 3;
            // If the twin is already in the cavity, don't add it to the cavity or the queue again, we either checked it already or we will check it later in the queue
            if (cavity->is_in_cavity[N])
                continue;

            int belongs = is_point_inside_circumcircle(mesh, N, point);
            if (belongs) { // the point is on the side represented by that ghost triangle...
                cavity->is_in_cavity[N] = 1; //...so the ghost triangle is included in the cavity
                cavity->elems[cavity->nelems] = N;
                cavity->nelems++;
            }
        }
    }

    //printf("Cavity grown with %u triangles.\n", cavity_count);

    // Extract the boundary edges
    // boundary ← all half-edges in cavity whose twin is outside cavity

    uint32_t he_on_rim = find_he_on_cavity_rim(mesh, cavity);
    if (he_on_rim == UINT32_MAX) {
        for (uint32_t j = 0; j < cavity->nelems; ++j)
            cavity->is_in_cavity[cavity->elems[j]] = 0;
        return 0;
    }
    uint32_t current = he_on_rim;
    uint32_t rim_count = 0;

    do {
        cavity->rim_starting_vertex[rim_count] = mesh->elems[current];
        cavity->rim_twin_he[rim_count] = mesh->twin[current];
        rim_count++;
        /*
        We store outside because, when we later create a new triangle, 
        we need to reconnect its boundary edge to the triangle 
        that was previously outside the cavity
        */
        int next = get_he_next((int)current);
        /*
        WARNING: get_he_next() moves to the next half-edge around the same triangle,
        but that next half-edge might be internal to the cavity!
        */ 
        while (mesh->twin[next] != -1 && cavity->is_in_cavity[mesh->twin[next] / 3]) {
            next = get_he_next(mesh->twin[next]);
        } // walking around the cavity while skipping all its internal edges

        current = (uint32_t)next;
    } while (current != he_on_rim);

    cavity->rim_nedges = rim_count;


    // Reset the is_in_cavity array for future use
    for (uint32_t j = 0; j < cavity->nelems; ++j) {
        cavity->is_in_cavity[cavity->elems[j]] = 0;
    }

    return cavity->nelems;
}

uint32_t find_he_on_cavity_rim(mesh_st* mesh, cavity_st* cavity) {
    for (uint32_t i = 0; i < cavity->nelems; ++i) {
        uint32_t T = cavity->elems[i];
        for (int j = 0; j < 3; ++j) {
            uint32_t he = T * 3 + j;
            uint32_t he_twin = mesh->twin[he];
            if (he_twin == -1 || !cavity->is_in_cavity[he_twin / 3]) {
                return he; // Return the first half-edge found on the cavity boundary
            }
        }
    }
    return -1; // No half-edge found on the cavity boundary
}


int retriangulating(mesh_st* mesh, uint32_t p, cavity_st* cavity) {
    // Remove the triangles belonging to the cavity and replace them with triangles connecting the new point P to the cavity boundary
    uint32_t old_nelems = mesh->nelems;
    uint32_t new_nelems = old_nelems + cavity->rim_nedges - cavity->nelems;
    int first_pa = -1;
    int prev_bp = -1;

    for (uint32_t i = 0; i < cavity->rim_nedges; i++){
        uint32_t T;
        if (i < cavity->nelems){
            T = cavity->elems[i];
        } else {
            T = old_nelems + (i - cavity->nelems); // OPTIMIZATION: reusing the old triangle memory
        }
        uint32_t a = cavity->rim_starting_vertex[i]; 
        uint32_t b = cavity->rim_starting_vertex[(i + 1) % cavity->rim_nedges]; 
        // we can retrieve 2 consecutive boundary vertices because the boundary is now ORDERED

        int base = (int)(3 * T);
        int he_ab = base;
        if (a == VERTEX_INFINITY)      he_ab = base + 2;  // (b, p, a)
        else if (b == VERTEX_INFINITY) he_ab = base + 1;  // (p, a, b)
        int he_bp = get_he_next(he_ab);
        int he_pa = get_he_next(he_bp);

        mesh->elems[he_ab] = a;
        mesh->elems[he_bp] = b;
        mesh->elems[he_pa] = p;
        
        int out = cavity->rim_twin_he[i]; // contains the twin of the original cavity boundary edge
        mesh->twin[he_ab] = out;
        if (out != -1) mesh->twin[out] = he_ab;

        if (i == 0) first_pa = he_pa;
        else { mesh->twin[prev_bp] = he_pa; mesh->twin[he_pa] = prev_bp; }
        prev_bp = he_bp;

        if (a != VERTEX_INFINITY) mesh->startHE[a] = (uint32_t)he_ab;
        mesh->startHE[p] = (uint32_t)he_pa;
    }

    mesh->twin[prev_bp]  = first_pa;
    mesh->twin[first_pa] = prev_bp;
    mesh->nelems = new_nelems;
    return 0;
}


int discard_ghost(mesh_st *mesh){
    // the final triangulation should contain only real triangles (ghost triangles are a tool)
    for (int64_t t = (int64_t)mesh->nelems - 1; t >= 0; --t) { // iterate backwards to avoid issues with changing indices when removing triangles
        //printf("Checking triangle %lld for ghost status.\n", t);
        if (is_ghost_triangle(mesh, (uint32_t)t)) {
            if (remove_triangle(mesh, (uint32_t)t) == -1) {
                printf("Error in student_delaunay.c/%s.\n", __func__);
                return -1;
            }
        }
    }
    return 0;
}