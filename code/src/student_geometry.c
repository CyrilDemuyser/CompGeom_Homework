// Everything geometry and orientation like orient2d or incircle, the infinity triangle etc
#include "student_geometry.h"
#include "predicates.h"
#include "student_triangulation.h"
#include "student_mesh.h"
#include <math.h>


int is_point_inside_circumcircle(mesh_st const *mesh, uint32_t T, double const *point) {
    uint32_t *v = &mesh->elems[3 * T];
    double *a = &mesh->nodes[2 * (size_t)v[0]];
    double *b = &mesh->nodes[2 * (size_t)v[1]];
    // but we can't define c yet because if its a ghost triangle, then v[2] = VERTEX_INFINITY and it messes up the incircle test
    int belongs = 0;
    if (v[2] == VERTEX_INFINITY) {
        double side = orient2d(a, b, point); // checks whether the new point lies on the exterior side of the original real triangle's boundary
        // side > 0.0 means the point is on the exterior side of the triangle, side < 0.0 means the point is on the interior side of the triangle
        // side = 0.0 means the point is on the line defined by a and b
        belongs = side > 0.0; 
        // if side = 0.0, we need to check if the point is between a and b or if its farther away : a----P----b---Q : P belongs, Q does not belong
        if (side == 0.0) {
            belongs = ((a[0] <= point[0] && point[0] <= b[0]) ||
                    (b[0] <= point[0] && point[0] <= a[0])) &&
                    ((a[1] <= point[1] && point[1] <= b[1]) ||
                    (b[1] <= point[1] && point[1] <= a[1]));
        }
    } else {
        double *c = &mesh->nodes[2 * (size_t)v[2]];
        belongs = incircle(a, b, c, point) > 0.0;
    }
    return belongs;
}