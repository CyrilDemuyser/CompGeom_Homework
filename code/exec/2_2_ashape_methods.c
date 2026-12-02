// Task 5 : Compare max, min, avg nodal thresholds to determine local alpha value for a triangle
// → Largely copied from 2_1_ashape_adaptation_OLD.c, but reorganized into 3 files to make things easier to follow


/*
=========================================================================================

MAXIMUM:
A large threshold at one vertex can make it easier for the triangle to survive.
→ most PERMISSIVE aggregation

Likely consequences:
- tends to retain more triangles (→ fewer holes)
- probably smaller holes
- thin features may be preserved more easily (but may retain triangles that should have been removed)

=========================================================================================

MINIMUM:
A triangle is retained only if its vertices' thresholds are all sufficiently permissive.
→ most RESTRICTIVE aggregation

Likely consequences:
- fewer triangles retained (→ more holes)
- probably larger holes
- thin features are more likely to disappear

=========================================================================================

AVERAGE:
Balances the three nodal thresholds.

Likely consequences:
- intermediate behavior

=========================================================================================

*/

#include <GLFW/glfw3.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#include "student_triangulation.h"
#include "project_display.h"
#include "student_alpha.h"


#ifdef _WIN32
    #include <windows.h>
#else
    #include <errno.h>
#endif

void sleep_ms(int64_t milliseconds) {
#ifdef _WIN32
    Sleep((DWORD)milliseconds);
#else
    struct timespec ts;
    ts.tv_sec = milliseconds / 1000;
    ts.tv_nsec = (milliseconds % 1000) * 1000000L;

    // nanosleep can be interrupted by a signal; retry if so
    while (nanosleep(&ts, &ts) == -1 && errno == EINTR) {
        continue;
    }
#endif
}

/* Advect the nodes using Range-Kutta 4
 *
 * @param nodes [in/out]: the nodes to advect. Size = 2*nnodes
 * @param nnodes [in]: the number of nodes
 * @param dt [in]: the time step
 *
 */
static void advect_node_rk4(double * const nodes, uint32_t nnodes, double dt, double t, double T) {

    for (uint32_t i = 0; i < nnodes; ++i) {
        double const x0 = nodes[2*i];
        double const y0 = nodes[2*i+1];
        double xk1 =  sinf(2.*M_PI*y0)*sinf(M_PI*x0)*sinf(M_PI*x0)*sinf(2.*M_PI*t/T);
        double yk1 = -sinf(2.*M_PI*x0)*sinf(M_PI*y0)*sinf(M_PI*y0)*sinf(2.*M_PI*t/T);

        double xk2 =  sinf(2.*M_PI*(y0 + 0.5*dt*yk1))*sinf(M_PI*(x0 + 0.5*dt*xk1))*sinf(M_PI*(x0 + 0.5*dt*xk1))*sinf(2.*M_PI*(t+0.5*dt)/T);
        double yk2 = -sinf(2.*M_PI*(x0 + 0.5*dt*xk1))*sinf(M_PI*(y0 + 0.5*dt*yk1))*sinf(M_PI*(y0 + 0.5*dt*yk1))*sinf(2.*M_PI*(t+0.5*dt)/T);

        double xk3 =  sinf(2.*M_PI*(y0 + 0.5*dt*yk2))*sinf(M_PI*(x0 + 0.5*dt*xk2))*sinf(M_PI*(x0 + 0.5*dt*xk2))*sinf(2.*M_PI*(t+0.5*dt)/T);
        double yk3 = -sinf(2.f*M_PI*(x0 + 0.5*dt*xk2))*sinf(M_PI*(y0 + 0.5*dt*yk2))*sinf(M_PI*(y0 + 0.5*dt*yk2))*sinf(2.*M_PI*(t+0.5*dt)/T);

        double xk4 =  sinf(2.*M_PI*(y0 + dt*yk3))*sinf(M_PI*(x0 + dt*xk3))*sinf(M_PI*(x0 + dt*xk3))*sinf(2.*M_PI*(t+dt)/T);
        double yk4 = -sinf(2.f*M_PI*(x0 + dt*xk3))*sinf(M_PI*(y0 + dt*yk3))*sinf(M_PI*(y0 + dt*yk3))*sinf(2.f*M_PI*(t+dt)/T);

        double const vx = (1.0/6.0)*(xk1 + 2.0*xk2 + 2.0*xk3 + xk4);
        double const vy = (1.0/6.0)*(yk1 + 2.0*yk2 + 2.0*yk3 + yk4);
        nodes[2*i] += dt*vx;
        nodes[2*i+1] += dt*vy;
    }
}

/*
A new mesh is created and triangulated for every alpha
aggregation method so that the three experiments start
from exactly the same point cloud and Delaunay mesh.
→ Returns 1 if the display should continue, 0 otherwise.
*/
static int run_alpha_test(double *initial_nodes, uint32_t n, double T, double dt, double fps, int alpha_mode, const char *method_name) {
    // Helper function to run a single alpha-shape test with the specified aggregation method
    printf("\n========================================\n");
    printf(" Alpha-shape method: %s\n", method_name);
    printf("========================================\n");

    double *nodes = malloc((size_t)(2 * n) * sizeof(*nodes));

    if (nodes == NULL) {
        fprintf(stderr, "Allocation of nodes impossible.\n");
        return 0;
    }

    memcpy(nodes, initial_nodes, (size_t)(2 * n) * sizeof(*nodes));

    int display_continue = 1;

    for (double t = 0.0; t < T && display_continue; t += dt) {

        struct timespec t0, t1;
        timespec_get(&t0, TIME_UTC);
    
        // Create a new mesh with the advected nodes
        mesh_st mesh = {
            .nodes = nodes,
            .elems = NULL,
            .size_field = NULL,
            .nnodes = n,
            .nelems = 0
        };

        // Step 1: Delaunay triangulation of the input points
        mesh_triangulate(&mesh);

        printf("Delaunay triangulation: %u triangles\n", mesh.nelems);

        // Step 2: Compute the alpha shape using the specified aggregation method
        printf("Computing alpha shape using %s aggregation...\n", method_name);
        alpha_filter_local(&mesh, alpha_mode);

        printf("After alpha filtering: %u triangles\n", mesh.nelems);

        // Step 3: Display the resulting alpha shape
        scene_add_mesh(
            mesh.nodes,
            mesh.nnodes,
            mesh.elems,
            mesh.nelems,
            NULL,
            0,
            0
        );

        int display_continue = display();

        free(mesh.elems);
        free(mesh.twin);
        free(mesh.startHE);
        free(mesh.size_field);

        if (!display_continue) {
            break;
        }

        advect_node_rk4(nodes, n, dt, t, T);

        timespec_get(&t1, TIME_UTC);

        double const frame_time =
            (t1.tv_sec - t0.tv_sec)
            + (t1.tv_nsec - t0.tv_nsec) * 1e-9;

        if (frame_time < 1.0 / fps) {
            sleep_ms((int64_t)(1000.0 * (1.0 / fps - frame_time)));
        }
    }

    free(nodes);

    return display_continue;
}


void print_usage(void) {
    printf(
        "USAGE: ./exec/2_alpha_comparison "
        "[-n <number of nodes>]\n"
        "\n"
        "\t-n INT    The number of nodes to generate\n"
    );
}


int main(int argc, char** argv) {

    uint32_t n = 1000;  // The number of nodes
    double T = 5.0;  // The time for a cycle
    double dt = 0.05;  // A single time step →→→ not needed here, as we use a fixed dt in run_alpha_test()
    // But dt is still used by the rest of code, so I guess we keep it for now
    double fps = 60.0; // Frame per second

    int show_initial_mesh = 0;
    int show_deleted_elems = 0;
    
    if (argc <= 1) {
        print_usage();
        return EXIT_FAILURE;
    }

    int cur_arg = 1;
    while (cur_arg < argc) {

        // There is a value to read 
        if (cur_arg + 1 < argc) {
            if (strcmp("-n", argv[cur_arg]) == 0) {
                n = atoi(argv[cur_arg+1]);
                cur_arg += 2;
                continue;
            }
            if (strcmp("-T", argv[cur_arg]) == 0) {
                T = strtod(argv[cur_arg+1], NULL);
                cur_arg += 2;
                continue;
            }
            if (strcmp("-dt", argv[cur_arg]) == 0) {
                dt = strtod(argv[cur_arg+1], NULL);
                cur_arg += 2;
                continue;
            }
            if (strcmp("-f", argv[cur_arg]) == 0) {
                fps = strtod(argv[cur_arg+1], NULL);
                cur_arg += 2;
                continue;
            }
        }

        if (strcmp("-i", argv[cur_arg]) == 0) {
            cur_arg += 1;
            show_initial_mesh = 1;
            continue;
        }

        if (strcmp("-d", argv[cur_arg]) == 0) {
            cur_arg += 1;
            show_deleted_elems = 1;
            continue;
        }

        // There is no value to read
        print_usage();
        return EXIT_FAILURE;
    }

    printf(
        "Commands (AZERTY Layout):\n"
        "\tMouse Drag:   move\n"
        "\tMouse Scroll: zoom\n"
        "\tr:            reset position\n"
        "\tz:            Show/Hide mesh\n"
        "\tf:            Show/Hide field\n"
        "\th:            Show/hide half-edge and half-edge indices\n"
        "\tn:            Show/hide node indices\n"
        "\ts:            Advance a single step\n"
        "\tspace:        Play/pause\n"
    );

    srand(42); // seed the random number generator to always get the same nodes

    // Generation of the nodes: 
    //      Fibonacci disk of radius r centered at (0.5, 0.75)
    double * initial_nodes = malloc(2*n*sizeof(*initial_nodes));
    double const phi = (1.0 + sqrt(5.0))/2.0;
    for (uint32_t i = 0; i < n; ++i) {
        double const theta = i * 2.0 * M_PI * (1.0 - 1.0/phi);
        double const r = 0.15 * sqrt((i + 0.5)/n);

        initial_nodes[2*i] = 0.5 + r * cos(theta);
        initial_nodes[2*i+1] = 0.75 + r * sin(theta);
    }




    // Compare the three alpha-shape aggregation methods
    run_alpha_test(initial_nodes, n, T, dt, fps, ALPHA_MAXIMUM, "MAXIMUM");
    run_alpha_test(initial_nodes, n, T, dt, fps, ALPHA_MINIMUM, "MINIMUM");
    run_alpha_test(initial_nodes, n, T, dt, fps, ALPHA_AVERAGE, "AVERAGE");

    printf("\n========================================\n");
    printf(" Alpha-shape comparison completed.\n");
    printf("========================================\n");


    free(initial_nodes);
    return EXIT_SUCCESS;
}

// :D
