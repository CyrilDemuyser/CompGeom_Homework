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

static int compare_alpha_methods(mesh_st *mesh, double T, double dt, double fps) {
    enum { panels = 3 };
    const alpha_method_t methods[panels] = {ALPHA_MINIMUM, ALPHA_AVERAGE, ALPHA_MAXIMUM};
    size_t n = mesh->nnodes;
    // A planar triangulation of n points has fewer than 2*n triangles.
    double *positions = malloc(panels * 2 * n * sizeof *positions);
    uint32_t *elements = malloc(panels * 6 * n * sizeof *elements);
    int status = EXIT_SUCCESS;
    if (!positions || !elements) {
        free(positions);
        free(elements);
        return EXIT_FAILURE;
    }

    for (double t = 0.0; t < T; t += dt) {
        struct timespec start, finish;
        timespec_get(&start, TIME_UTC);
        mesh_triangulate(mesh);
        if (!mesh->nelems) {
            status = EXIT_FAILURE;
            break;
        }

        uint32_t counts[panels] = {0};
        for (uint32_t tri = 0; tri < mesh->nelems; ++tri) {
            double radius = triangle_circumradius(mesh, tri);
            for (int p = 0; p < panels; ++p) {
                if (radius <= triangle_local_alpha(mesh, tri, methods[p])) {
                    uint32_t *dst = elements + p * 6 * n + 3 * counts[p]++;
                    memcpy(dst, mesh->elems + 3 * tri, 3 * sizeof *dst);
                }
            }
        }

        // Fit all three copies with the same scale and centre at this step.
        double xmin = mesh->nodes[0], xmax = xmin;
        double ymin = mesh->nodes[1], ymax = ymin;
        for (size_t i = 0; i < n; ++i) {
            xmin = fmin(xmin, mesh->nodes[2*i]);
            xmax = fmax(xmax, mesh->nodes[2*i]);
            ymin = fmin(ymin, mesh->nodes[2*i+1]);
            ymax = fmax(ymax, mesh->nodes[2*i+1]);
        }
        double extent = fmax(xmax - xmin, ymax - ymin);
        for (int p = 0; p < panels; ++p) {
            double *xy = positions + p * 2 * n;
            for (size_t i = 0; i < n; ++i) {
                xy[2*i] = (mesh->nodes[2*i] - (xmin+xmax)/2) / extent + 1.1*p;
                xy[2*i+1] = (mesh->nodes[2*i+1] - (ymin+ymax)/2) / extent;
            }
            scene_add_mesh(xy, mesh->nnodes, elements + p * 6 * n, counts[p], NULL, 0, 0);
        }

        char title[160];
        snprintf(title, sizeof title, "t = %.4g   |   MIN: %u   |   AVG: %u   |   MAX: %u triangles",
                 t, counts[0], counts[1], counts[2]);
        if (!display_with_title(title)) break;
        advect_node_rk4(mesh->nodes, mesh->nnodes, dt, t, T);

        timespec_get(&finish, TIME_UTC);
        double elapsed = finish.tv_sec - start.tv_sec + (finish.tv_nsec - start.tv_nsec)*1e-9;
        if (elapsed < 1.0 / fps) sleep_ms((int64_t)(1000.0 * (1.0 / fps - elapsed)));
    }

    display_wait();
    free(elements);
    free(positions);
    return status;
}
void print_usage(void) {
    printf(
        "USAGE: ./exec/2_2_ashape_methods "
        "[-n <number of nodes>] [-T <duration>] [-dt <time step>] [-f <fps>]\n"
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
    int show_deleted_elems = 1;
    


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
    if (n < 3 || n > INT32_MAX / 6 || !isfinite(T) || T <= 0 ||
        !isfinite(dt) || dt <= 0 || !isfinite(fps) || fps <= 0) {
        print_usage();
        return EXIT_FAILURE;
    }
    double *initial_nodes = malloc(2 * (size_t)n * sizeof *initial_nodes);
    if (!initial_nodes) return EXIT_FAILURE;
    double const phi = (1.0 + sqrt(5.0))/2.0;
    for (uint32_t i = 0; i < n; ++i) {
        double const theta = i * 2.0 * M_PI * (1.0 - 1.0/phi);
        double const r = 0.15 * sqrt((i + 0.5)/n);

        initial_nodes[2*i] = 0.5 + r * cos(theta);
        initial_nodes[2*i+1] = 0.75 + r * sin(theta);
    }




    mesh_st mesh = {.nodes = initial_nodes, .nnodes = n};
    mesh.size_field = malloc((size_t)n * sizeof *mesh.size_field);
    if (!mesh.size_field) {
        free(initial_nodes);
        return EXIT_FAILURE;
    }
    const double radius = 0.50;
    const double spacing = radius * sqrt(M_PI / n);
    for (uint32_t i = 0; i < n; ++i) {
        double r = hypot(mesh.nodes[2*i] - 0.5, mesh.nodes[2*i+1] - 0.75);
        mesh.size_field[i] = spacing * (2.0 - 1.3 * r / radius);
    }

    int status = compare_alpha_methods(&mesh, T, dt, fps);
    free(mesh.nodes);
    free(mesh.size_field);
    free(mesh.elems);
    free(mesh.twin);
    free(mesh.startHE);
    return status;
}