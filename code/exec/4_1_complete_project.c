#include <GLFW/glfw3.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <errno.h>  // to detect errors in file and argument conversions
#include <float.h>  // provides numerical limits, including DBL_EPSILON
#include <time.h>   // generate timestamps for simulation output directories
#ifdef _WIN32
#include <direct.h> // create directories on Windows
#else
#include <sys/stat.h>   // create directories on Linux
#endif
#include "project_solver.h"
#include "student_triangulation.h"
#include "project_display.h"
// additional includes from the project
#include "student_alpha.h"
#include "student_spatial_search.h"
#include "student_pfem.h"
#include "student_refinement.h"

/* This is a very simple skeleton for your final project. 
 *
 * To make it easier for you to test things you can add different command line options. 
 */

void print_usage(void) {
    printf( // some additions have been made!!
            "USAGE: ./exec/complete_project [--help] -T <final time> -dt <time step> -f <max fps> --initial-mesh <file> --initial-boundary <file>\n"
            "\t -T  FLOAT  The total time (higher = more winding)\n"
            "\t -dt FLOAT  The time steps\n"
            "\t -f  FLOAT  The maximum frames per second\n"
            "\t --export PREFIX  File prefix under postpro/<run>/ (default: simulation)\n"
            "\t --save-every N   Save the first step and every N steps thereafter (default: 100)\n"
            "\t --save-dt SEC    Alternatively, save when simulated time crosses multiples of SEC\n"
            "\t --initial-mesh      STRING  A file containing a mesh\n"
            "\t --headless      Run without opening the viewer\n"
            "\t --no-save       Skip VTK output and output directory creation\n"
            "\t --initial-boundary  STRING  A file containing the solid boundaries\n"
    );
}


static int read_index(FILE *file, uint32_t *value) {
    char token[32], *end;
    if (fscanf(file, "%31s", token) != 1 || token[0] == '-') return 0;
    errno = 0;
    unsigned long long parsed = strtoull(token, &end, 10);
    if (errno || *end || parsed > UINT32_MAX) return 0;
    *value = (uint32_t)parsed;
    return 1;
}

/*
In the optimization phase we realized that the code was not very robust to invalid input files.
We added checks to ensure that the input files are valid and that the program can handle errors gracefully.
The coding of the following helper functions was AI assisted. 
*/

// Helper function for read_boudary_from_file and read_mesh_from_file
// → any invalid geometry can cause problems later, inside triangulation, refinement or the solver
static int read_geometry(
    const char *fname,  // the name of the file to read (pointer)
    uint32_t arity,     // 2 for edges (boundary), 3 for triangles (mesh)     
    uint32_t *count,
    uint32_t *elements,
    double **nodes,
    uint32_t **indices
){
    FILE *file = fopen(fname, "r");
    if (!file) {
        perror(fname); // check if the file exists and is readable
        return 0;
    }
    if (!read_index(file, count) || !read_index(file, elements) ||
        *count < arity || *count > INT32_MAX / 6 || *elements > INT32_MAX / arity ||
        (arity == 2 && !*elements)) goto invalid; // check if the number of nodes and elements is valid

    *nodes = malloc(2 * (size_t)*count * sizeof **nodes);
    *indices = *elements ? malloc((size_t)arity * *elements * sizeof **indices) : NULL;
    if (!*nodes || (*elements && !*indices)) goto invalid; // check if memory allocation was successful
    for (size_t coord = 0; coord < 2 * (size_t)*count; ++coord) {
        if (fscanf(file, "%lf", &(*nodes)[coord]) != 1 || !isfinite((*nodes)[coord]))
            goto invalid; 
    } // check if the coordinates are finite numbers
    for (uint32_t element = 0; element < *elements; ++element) {
        uint32_t *vertices = *indices + arity * element;
        for (uint32_t local = 0; local < arity; ++local) {
            if (!read_index(file, &vertices[local]) || vertices[local] >= *count)
                goto invalid; 
        } // check if vertex indices are non-negative and within the node array
        const double *first = *nodes + 2 * vertices[0];
        const double *second = *nodes + 2 * vertices[1];
        if (first[0] == second[0] && first[1] == second[1]) goto invalid; // check if the first two vertices are not the same
        if (arity == 3) {
            const double *third = *nodes + 2 * vertices[2];
            if ((second[0]-first[0]) * (third[1]-first[1]) ==
                (second[1]-first[1]) * (third[0]-first[0])) goto invalid;
        } // check if the three vertices are not collinear (for triangles)
        // check that the triangle is not degenerate (zero area) by computing the cross product of the vectors formed by the three vertices
    }
    char extra;
    if (fscanf(file, " %c", &extra) == 1 || ferror(file)) goto invalid; // check that there is no unexpected extra content after the geometry
    fclose(file);
    return 1;

invalid:
    fprintf(stderr, "Cannot load geometry from %s (expected XY coordinates and zero-based indices).\n", fname);
    fclose(file);
    free(*nodes);
    free(*indices);
    return 0;
}

mesh_st read_mesh_from_file(char const* fname) {
    mesh_st mesh = {0};
    if (!read_geometry(fname, 3, &mesh.nnodes, &mesh.nelems, &mesh.nodes, &mesh.elems))
        return (mesh_st){0};
    mesh.nodes_capacity = mesh.nnodes; 
    // ↑ the mesh structure now records how much space has initially been allocated for nodes
    return mesh;
}

boundary_st read_boundary_from_file(char const* fname) {
    boundary_st boundary = {0};
    if (!read_geometry(fname, 2, &boundary.nnodes, &boundary.nedges,
                       &boundary.nodes, &boundary.edges))
        return (boundary_st){0};
    return boundary;
}

// Automatically create a directory for each simulation run
// (instead of dumping every result into the same folder)
static int create_directory(const char *path) {
#ifdef _WIN32
    return _mkdir(path);
#else
    return mkdir(path, 0777);
#endif
}

static int prepare_export(const char *prefix, char *output, size_t capacity) {
    const char *name = prefix;
    for (const char *cursor = prefix; *cursor; ++cursor) {
        if (*cursor == '/' || *cursor == '\\') name = cursor + 1;
    }
    if (!*name) return 0;

    char root[1024];
    int length = snprintf(root, sizeof root, "%.*spostpro", (int)(name - prefix), prefix);
    if (length < 0 || (size_t)length >= sizeof root) return 0;
    if (create_directory(root) != 0 && errno != EEXIST) {
        perror(root);
        return 0;
    }

    time_t now = time(NULL);
    struct tm *local = localtime(&now);
    char timestamp[32];
    if (!local || !strftime(timestamp, sizeof timestamp, "%Y-%m-%d_%H-%M-%S", local))
        return 0;

    char directory[1024];
    for (unsigned run = 1; run <= 9999; ++run) {
        length = snprintf(directory, sizeof directory, "%s/%s_%02u", root, timestamp, run);
        if (length < 0 || (size_t)length >= sizeof directory) return 0;
        length = snprintf(output, capacity, "%s/%s", directory, name);
        if (length < 0 || (size_t)length >= capacity) return 0;
        if (create_directory(directory) == 0) {
            printf("VTK output: %s\n", directory);
            return 1;
        }
        if (errno != EEXIST) { // check if the directory already exists, if not, report the error
            fprintf(stderr, "Cannot create directory %s\n", directory);
            perror(directory);
            return 0;
        }
    }
    // timestamp and run number prevent different simulations from overwriting one another
    return 0;
}

/*
The simulation evolves over time. Saving its state at different moments allows us to:
- Reconstruct the evolution of the fluid;
- Inspect the mesh at different time steps;
- Compare different simulation parameters;
- Visualize results using ParaView.
*/


int main(int argc, char ** argv) {

    double T = 5;  // The final time
    double dt = 0.0015;  // A single time step
    double fps = 60.0; // Frame per second
    double beta = 1.0;
    int headless = 0;
    int save_enabled = 1;
                       
    char const* bnd_file = NULL;
    char const* mesh_file = NULL;
    // added by Cyril
    const char *export_prefix = "simulation";
    unsigned long long step = 0;
    unsigned long long save_every = 100;
    double save_dt = 0.0;
    int cadence_set = 0; // safeguard to ensure that only one of the two save options is used

    int cur_arg = 1;
    while (cur_arg < argc) {
        if (strcmp(argv[cur_arg], "--no-save") == 0) {
            save_enabled = 0;
            ++cur_arg;
            continue;
        }
        if (strcmp(argv[cur_arg], "--headless") == 0) {
            headless = 1;
            ++cur_arg;
            continue;
        }

        // There is a value to read 
        if (cur_arg + 1 < argc) {
            if (strcmp("--save-every", argv[cur_arg]) == 0 || strcmp("--save-dt", argv[cur_arg]) == 0) {
                /*
                Make the distinction between:
                - Save every N simulation steps (--save.every)
                - Save at intervals of simulated time (--save-dt)
                */
                if (cadence_set) {
                    fprintf(stderr, "Choose either --save-every or --save-dt once.\n");
                    return EXIT_FAILURE; // ensure that only one of the two save options is used
                } // → avoids ambiguous output scheduling
                const char *value = argv[cur_arg+1];
                char *end;
                errno = 0;
                if (strcmp("--save-every", argv[cur_arg]) == 0) {
                    save_every = strtoull(value, &end, 10);
                    if (errno || *end || *value < '0' || *value > '9' || !save_every) {
                        fprintf(stderr, "--save-every requires a positive integer.\n");
                        return EXIT_FAILURE;
                    }
                } else {
                    save_dt = strtod(value, &end);
                    if (errno || *end || !isfinite(save_dt) || save_dt <= 0.0) {
                        fprintf(stderr, "--save-dt requires a positive duration.\n");
                        return EXIT_FAILURE;
                    }
                }
                cadence_set = 1;
                cur_arg += 2;
                continue;
            }
            if (strcmp("--export", argv[cur_arg]) == 0) { // added option to specify the export prefix for output files
                export_prefix = argv[cur_arg+1];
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
            if (strcmp("--initial-mesh", argv[cur_arg]) == 0) {
                mesh_file = argv[cur_arg+1];
                cur_arg += 2;
                continue;
            }
            if (strcmp("--initial-boundary", argv[cur_arg]) == 0) {
                bnd_file = argv[cur_arg+1];
                cur_arg += 2;
                continue;
            }
        }

        // Put here the flags (i.e. options without arguments)

        print_usage();
        return EXIT_FAILURE;
    }

    char output_prefix[1024];
    if (save_enabled && !prepare_export(export_prefix, output_prefix, sizeof output_prefix)) {
        fprintf(stderr, "Cannot prepare VTK output for %s\n", export_prefix);
        return EXIT_FAILURE;
    }

    boundary_st solid_boundaries = {0};
    mesh_st mesh = {0};

    physical_props_st props = { // water properties at 20°C
        .density = 1000.0,
        .viscosity = 1e-3,
        .gravity = {0.0, -9.81},
        .sigma = 0.072,
        .dt = dt
    };

    if (bnd_file) {
        solid_boundaries = read_boundary_from_file(bnd_file);
        if (!solid_boundaries.nodes) return EXIT_FAILURE;
    } else {
        // Default boundary is a rectangle without the top edge
        //      (-1, 1)                  (1, 1)
        //         |                       |
        //         |                       |
        //      (-1, 0)------------------(1, 0)
        solid_boundaries.nnodes = 4;
        solid_boundaries.nedges = 3;
        solid_boundaries.nodes = malloc(sizeof(double) * 2 * 4);
        solid_boundaries.edges = malloc(sizeof(uint32_t) * 2 * 3);

        solid_boundaries.nodes[2*0 + 0] = -1.0; solid_boundaries.nodes[2*0 + 1] = 1.0; 
        solid_boundaries.nodes[2*1 + 0] = -1.0; solid_boundaries.nodes[2*1 + 1] = 0.0; 
        solid_boundaries.nodes[2*2 + 0] = +1.0; solid_boundaries.nodes[2*2 + 1] = 0.0; 
        solid_boundaries.nodes[2*3 + 0] = +1.0; solid_boundaries.nodes[2*3 + 1] = 1.0; 

        solid_boundaries.edges[2*0 + 0] = 0; solid_boundaries.edges[2*0 + 1] = 1;
        solid_boundaries.edges[2*1 + 0] = 1; solid_boundaries.edges[2*1 + 1] = 2;
        solid_boundaries.edges[2*2 + 0] = 2; solid_boundaries.edges[2*2 + 1] = 3;
    }

    if (mesh_file) {
        mesh = read_mesh_from_file(mesh_file);
        // Error handling when loading geometry (added by Cyril)
        if (!mesh.nodes) {
            free(solid_boundaries.nodes);
            free(solid_boundaries.edges);
            return EXIT_FAILURE;
        }
        printf("Loaded %u fluid nodes, %u triangles and %u solid edges.\n",
               mesh.nnodes, mesh.nelems, solid_boundaries.nedges);
        free(mesh.elems);
        mesh.elems = NULL;
        mesh.nelems = 0;
        /*
        The program deliberately discards the initial triangles,
        
        The triangles are RECONSTRUCTED by Delaunay triangulation during the simulation.
        - In PFEM: the connectivity must be reconstructed as the fluid particles move.
        → The original mesh can therefore provide an initial particle distribution,
        without requiring its original triangulation to remain valid.
        */
    } 
    
    else{
        // Default mesh is a disk centered at (0, 0.5)
        uint32_t const default_n = 1000;
        mesh.nodes = malloc(2*sizeof(double)*default_n);
        mesh.nnodes = default_n;

        double const phi = (1.0 + sqrt(5.0))/2.0;
        for (uint32_t i = 0; i < default_n; ++i) {
            double const theta = i * 2.0 * M_PI * (1.0 - 1.0/phi);
            double const r = sqrt((i + 0.5)/(default_n));

            mesh.nodes[2*i] = 0.2 * r * cos(theta);
            mesh.nodes[2*i+1] = 0.5 + 0.2 * r * sin(theta);
        }
    }

    solver_st* solver = solver_create();
    double* uvp = calloc(3*mesh.nnodes, sizeof(double));


    int result = EXIT_SUCCESS;

    // Build the quadtree of the solid_boundary
    quadtree_st *solid_qt = quadtree_new(8, 32);
    quadtree_set_edges(solid_qt, solid_boundaries.nodes, solid_boundaries.edges, solid_boundaries.nnodes, solid_boundaries.nedges);
    quadtree_build(solid_qt);

    if (initialize_uniform_size_field(&mesh) < 0) {
        return EXIT_FAILURE;
    }

    unsigned long long counter = 0;
    double next_save = save_dt;
    int deleted_this_step = 0; // safeguard to avoid infinite loops when removing nodes
    for (double t = 0.0; t < T;) { // loop instructions changed! the step is now calculated dynamically
        // → see code after : props.dt = compute_dt(&mesh, uvp, beta, dt);

        // Compute the mesh
        mesh_triangulate(&mesh);
        
        // Compute the alpha-shape 
        // The compact layers are graded for the same mean size as mesh_refine_step.
        alpha_filter_local(&mesh, ALPHA_AVERAGE);

        // Filter triangles crossing boundaries
        filter_wall_crossing_triangles(&mesh, solid_boundaries, solid_qt);

        boundary_st fluid_boundaries = {0};
        if (!pfem_prepare_solver_mesh(&mesh, uvp, &fluid_boundaries)) {
            fprintf(stderr, "Cannot prepare the fluid mesh at t=%g (%u triangles).\n", t, mesh.nelems);
            result = EXIT_FAILURE;
            break;
        }

        // → Build the quadtree of the fluid (inspired from Nathan's course)
        /*
        REVISION OF CONCEPTS:
        - A size field is a scalar field that defines the desired size of elements (triangles) in a mesh at different locations in the domain.
          It is used to control the level of refinement or coarsening of the mesh based on specific criteria, such as geometry, solution features, or user-defined parameters.
          The size field is typically represented as a function that assigns a target size value to each point in the domain. 
          The size field can vary spatially, allowing for adaptive mesh refinement in regions of interest while keeping a coarser mesh in less critical areas.
        - A quadtree is a tree data structure that recursively subdivides a 2D space into four quadrants or regions.
          Each node in the quadtree represents a rectangular region of space, and it can
          either be a leaf node (containing data) or an internal node (subdividing the space further).
        
        → The quadtree is used to efficiently store and query the size field information, allowing for adaptive mesh refinement.
        */

        node_type_et *node_type = calloc((size_t)mesh.nnodes, sizeof *node_type); // node classification: BULK, FREE_SURFACE, WALL
        if (node_type == NULL) {
            result = EXIT_FAILURE;
            free(fluid_boundaries.edges);
            break;
        }

        // Check which nodes are close to the solid boundaries (coloring)
        
        for (uint32_t i = 0; i < mesh.nnodes; ++i) {
            node_type[i] = BULK;
        }
        classify_nodes(node_type, &fluid_boundaries, solid_qt);
        
        boundary_st surface = extract_free_surface_edges(&fluid_boundaries, node_type);
        quadtree_st *surface_qt = quadtree_new(8, 32);

        quadtree_set_edges(surface_qt,surface.nodes,surface.edges,surface.nnodes,surface.nedges);

        quadtree_build(surface_qt);

        
        update_size_field(&mesh, &surface, surface_qt);

        quadtree_destroy(surface_qt);
        free(surface_qt);
        free(surface.edges);
        free(fluid_boundaries.edges);
        free(node_type);




        mesh_adapt(&mesh, NULL, &uvp, 3);

        // Filter triangles crossing boundaries
        filter_wall_crossing_triangles(&mesh, solid_boundaries, solid_qt);

        fluid_boundaries = (boundary_st){0};

        if (!pfem_prepare_solver_mesh(&mesh, uvp, &fluid_boundaries)) {
            result = EXIT_FAILURE;
            break;
        }
        /*
        Reconstruct the fluid boundary again because mesh adaptation can change:
        - number of nodes;
        - number of triangles;
        - connectivity of the mesh;
        - boundary edges.
        The boundary reconstructed before adaptation is no longer guaranteed to represent the adapted mesh.
        */

        node_type = malloc((size_t)mesh.nnodes * sizeof *node_type); // node classification: BULK, FREE_SURFACE, WALL
        if (node_type == NULL) {
            result = EXIT_FAILURE;
            free(fluid_boundaries.edges);
            break;
        }

        // Check which nodes are close to the solid boundaries (coloring)
        
        for (uint32_t i = 0; i < mesh.nnodes; ++i) {
            node_type[i] = BULK;
        }
        classify_nodes(node_type, &fluid_boundaries, solid_qt);

        // Choose dt using the mesh size and velocity
        props.dt = compute_dt(&mesh, uvp, beta, dt);

        const double dt_threshold = 1e-5;

        if (props.dt < dt_threshold && !deleted_this_step) {
            deleted_this_step = 1;
            uint32_t closest_node = find_closest_nodes(&mesh);
            free(node_type);
            free(fluid_boundaries.edges);
            uint32_t previous_nodes = mesh.nnodes;
            if (remove_node(&mesh, closest_node) < 0) {
                fprintf(stderr, "Cannot remove node %u at t=%g (dt=%g).\n", closest_node, t, props.dt);
                result = EXIT_FAILURE;
                break;
            }
            fluid_boundaries = (boundary_st){0};

            if (!pfem_prepare_solver_mesh(&mesh, uvp, &fluid_boundaries)) {
                fprintf(stderr, "Cannot rebuild mesh after removing node %u at t=%g (%u triangles).\n",
                        closest_node, t, mesh.nelems);
                result = EXIT_FAILURE;
                break;
            }
            free(fluid_boundaries.edges);
            if (mesh.nnodes >= previous_nodes) {
                fprintf(stderr, "Node removal failed at t=%g (dt=%g, node=%u, nodes=%u -> %u).\n",
                        t, props.dt, closest_node, previous_nodes, mesh.nnodes);
                result = EXIT_FAILURE;
                break;
            }
            //fprintf(stderr, "Small dt=%g at t=%g. Removed node %u (%u -> %u nodes), retrying.\n",
            //       props.dt, t, closest_node, previous_nodes, mesh.nnodes);
            continue;
            // Instead of continuing with an impractically small time step, 
            // it attempts to remove a problematic node and reconstruct the fluid mesh.
        }
        // After one removal, use the recomputed CFL step even if it is small.
        props.dt = fmin(props.dt, T - t);
        if (!isfinite(props.dt) || t + props.dt <= t) {
            fprintf(stderr, "Cannot advance at step %llu (t=%g, dt=%g).\n", counter, t, props.dt);
            free(node_type);
            free(fluid_boundaries.edges);
            result = EXIT_FAILURE;
            break;
        }
        
        solver_status_st status = solve_navier_stokes(solver, mesh.nodes, mesh.nnodes, mesh.elems, mesh.nelems, node_type, fluid_boundaries.edges, fluid_boundaries.nedges, &props, uvp);
        // Handle solver failure
        if (!status.success){
            free(node_type);
            free(fluid_boundaries.edges);
            result = EXIT_FAILURE;
            break;
        }

        
        // Advect the nodes
        advect_nodes(&mesh, &fluid_boundaries, node_type, solid_qt, uvp, props);
        t += props.dt;
        
        


        // Tiny tolerance so rounding error (e.g. 0.29999999999999993 vs 0.3) doesn't cause a save to be skipped.
        double t_tolerant = t + 8.0 * DBL_EPSILON * t;
        int save_now;
        if (save_dt > 0.0) {
            save_now = (t_tolerant >= next_save);      // time-based: every save_dt of sim time 
        } else {
            save_now = (counter % save_every == 0);    // step-based: every save_every iterations
        }
        if (save_enabled && save_now) {
            printf("Saving step %llu at t=%g (dt=%g)\n", step, t, props.dt);
            /* Build filename like "<prefix>_000012.vtk" */
            char filename[sizeof output_prefix + 32];
            ++step;
            snprintf(filename, sizeof filename, "%s_%06llu.vtk", output_prefix, step);

            /* Write the snapshot; report failure but keep running */
            if (!pfem_save_step(filename, &mesh, uvp, node_type, t, props.dt)) {
                fprintf(stderr, "Export failed at t=%g\n", t);
                result = EXIT_FAILURE;
            }

            /* Schedule the next time-based save at the next multiple of save_dt */
            if (save_dt > 0.0) {
                double multiples_passed = floor(t_tolerant / save_dt);
                next_save = (multiples_passed + 1.0) * save_dt;
            }
        }
        counter++;

        free(fluid_boundaries.edges);
        if (result != EXIT_SUCCESS) {
            free(node_type);
            break;
        }

        if (!headless) {
            scene_add_nodes(mesh.nodes, mesh.nnodes);
            scene_add_mesh(mesh.nodes, mesh.nnodes, mesh.elems, mesh.nelems, uvp, 3, 2);
            scene_add_edges(solid_boundaries.nodes, solid_boundaries.nnodes, solid_boundaries.edges, solid_boundaries.nedges);
            display();
        }

        // Keep the last displayed mesh intact when there is no next step.
        
        uint32_t node_to_remove = t < T ? node_to_coarsen(&mesh, node_type) : UINT32_MAX;
        free(node_type);
        if (node_to_remove != UINT32_MAX && !deleted_this_step) {
            uint32_t previous_nodes = mesh.nnodes;
            if (remove_node(&mesh, node_to_remove) < 0) {
                fprintf(stderr, "Cannot remove node %u at t=%g (dt=%g).\n", node_to_remove, t, props.dt);
                result = EXIT_FAILURE;
                break;
            }
            boundary_st rebuilt = {0};

            if (!pfem_prepare_solver_mesh(&mesh, uvp, &rebuilt)) {
                fprintf(stderr, "Cannot rebuild mesh after removing node %u at t=%g (%u triangles).\n",
                        node_to_remove, t, mesh.nelems);
                result = EXIT_FAILURE;
                break;
            }
            free(rebuilt.edges);
            if (mesh.nnodes >= previous_nodes) {
                fprintf(stderr, "Node removal failed at t=%g (dt=%g, node=%u, nodes=%u -> %u).\n",
                        t, props.dt, node_to_remove, previous_nodes, mesh.nnodes);
                result = EXIT_FAILURE;
                break;
            }
            //printf("Coarsened mesh at t=%g (dt=%g, node=%u, nodes=%u -> %u).\n",t, props.dt, node_to_remove, previous_nodes, mesh.nnodes);
        }
        
        deleted_this_step = 0;
                    
    }
        
    if (!headless) display_wait();
    
    free(mesh.nodes);
    free(mesh.elems);
    free(solid_boundaries.nodes);
    free(solid_boundaries.edges);
    free(uvp);
    
    solver_destroy(solver);
    return result;
}
