// Visual regression test: the central sampling gap is part of the domain.
#include "student_alpha.h"
#include "project_display.h"
#include <string.h>

enum { GRID = 17, LIMIT = 150 };

// Same radius and shape limits as mesh_adapt. Draw an inset outline to
// distinguish a failing triangle from an ordinary black mesh edge.
static unsigned inspect(const mesh_st *m, double *xy, uint32_t *lines, double *max_radius)
{
    unsigned bad = 0;
    *max_radius = 0;
    for (uint32_t t = 0; t < m->nelems; ++t) {
        const uint32_t *v = m->elems + 3*t;
        const double *a[3];
        for (int j = 0; j < 3; ++j) a[j] = m->nodes + 2*v[j];
        double shortest = INFINITY;
        for (int j = 0; j < 3; ++j) {
            const double *b = a[(j+1)%3];
            shortest = fmin(shortest, hypot(a[j][0]-b[0], a[j][1]-b[1]));
        }
        double r = triangle_circumradius(m,t);
        *max_radius = fmax(*max_radius,r);
        if (r <= 0.1 && r <= 2.0*shortest) continue;
        for (int j = 0; j < 3; ++j) {
            unsigned k = 3*bad+j;
            for (int d = 0; d < 2; ++d)
                xy[2*k+d] = 0.8*a[j][d] + (0.2/3)*(a[0][d]+a[1][d]+a[2][d]);
            lines[2*k] = k;
            lines[2*k+1] = 3*bad+(j+1)%3;
        }
        ++bad;
    }
    return bad;
}

int main(int argc, char **argv)
{
    int visual = !(argc == 2 && strcmp(argv[1],"--no-display") == 0);
    mesh_st m = {0};
    m.nodes = malloc(2*GRID*GRID*sizeof(*m.nodes));
    if (!m.nodes) return EXIT_FAILURE;
    for (int j = 0; j < GRID; ++j) {
        for (int i = 0; i < GRID; ++i) {
            double x = i / (GRID-1.0), y = j / (GRID-1.0);
            if (hypot(x-0.5,y-0.5) < 0.32) continue;
            m.nodes[2*m.nnodes] = x;
            m.nodes[2*m.nnodes+1] = y;
            ++m.nnodes;
        }
    }
    srand(42);
    mesh_triangulate(&m);
    alpha_filter(&m,0.5); // Keep the large triangles spanning the sampling gap.
    const uint32_t initial = m.nnodes;
    // At most two additional triangles per inserted point in a planar mesh.
    size_t max_triangles = m.nelems + 2*LIMIT;
    double *xy = malloc(6*max_triangles*sizeof(*xy));
    uint32_t *lines = malloc(6*max_triangles*sizeof(*lines));
    double marker[8];
    const uint32_t cross[] = {0,1,2,3};
    int status = EXIT_FAILURE;
    if (!xy || !lines || !m.nelems) goto cleanup;
    puts("Inset triangle = fails quality/size. X = latest insertion. S: step; Space: play/pause.");
    for (unsigned step = 0; step <= LIMIT; ++step) {
        if (m.nelems > max_triangles) break;
        double radius;
        unsigned bad = inspect(&m,xy,lines,&radius);
        printf("Step %u | nodes %u | triangles %u | bad %u | max R %.5f\n",
               step,m.nnodes,m.nelems,bad,radius);
        if (visual) {
            scene_add_mesh(m.nodes,m.nnodes,m.elems,m.nelems,NULL,0,0);
            if (step) {
                double x=m.nodes[2*(m.nnodes-1)], y=m.nodes[2*(m.nnodes-1)+1];
                for (int j=0;j<4;++j) {
                    marker[2*j]=x+(j%2 ? 0.013 : -0.013);
                    marker[2*j+1]=y+(j==1 || j==2 ? 0.013 : -0.013);
                }
                scene_add_edges(marker,4,cross,2);
            }
            if (!display()) { puts("Viewer closed."); goto cleanup; }
        }
        if (!bad) {
            if (m.nnodes > initial) { puts("PASS: refinement required and completed."); status=EXIT_SUCCESS; }
            else puts("FAIL: cloud did not require refinement.");
            break;
        }
        if (step == LIMIT) { puts("FAIL: insertion limit reached."); break; }
        boundary_st boundary = mesh_get_boundary(&m);
        uint32_t before = m.nnodes;
        uint32_t added = mesh_adapt(&m,&boundary,NULL,0);
        free(boundary.edges);
        if (added != 1 || m.nnodes != before+1) {
            puts("FAIL: unresolved triangles, no valid insertion."); break;
        }
    }
    if (visual) display_wait();
cleanup:
    free(lines); free(xy);
    free(m.nodes); free(m.elems); free(m.twin); free(m.startHE); free(m.size_field);
    return status;
}
