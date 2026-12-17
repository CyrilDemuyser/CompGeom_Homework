# LMECA2170 | 2D PFEM

## Build and run from `code/`

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
./build/exec/4_1_complete_project --initial-mesh cases/fallingDrop/nonuniform.mesh --initial-boundary cases/fallingDrop/tank.boundary -T 0.5 --no-save
```

For VTK output without the viewer, replace `--no-save` with `--headless --save-dt 0.005`. Times are in seconds.

## Cases

**The source is configured for `fallingDrop`.** To switch cases, change both input paths, update the constants below and rerun `cmake --build build -j 4`.

| Case | `--initial-mesh` | `--initial-boundary` |
| --- | --- | --- |
| Drop into a pool | `cases/fallingDrop/nonuniform.mesh` | `cases/fallingDrop/tank.boundary` |
| Dam break without obstacle | `cases/damBreak/water_1000.mesh` | `cases/damBreak/tank_no_obstacle.boundary` |
| Drop into a bowl | `cases/curvedDrop/drop_1000.mesh` | `cases/curvedDrop/tank_256.boundary` |

The bowl also supports `tank_32.boundary` and `tank_2048.boundary`.

## Hardcoded parameters

Edit [student_refinement.c](src/student_refinement.c) for the mesh sizes and coarsening ratio, and [student_alpha.c](src/student_alpha.c) for `alpha`. Lengths are in metres.

| Function | Parameter | Pool | Dam break | Bowl |
| --- | --- | ---: | ---: | ---: |
| `update_size_field` | `h_min` | 0.001 | 0.005 | 0.0007 |
| | `h_max` | 0.0105 | 0.025 | 0.0090 |
| | `L` | 0.0065 | 0.05 | 0.005 |
| `node_to_coarsen` | `coarsening_ratio` | 0.15 | 0.25 | 0.15 |
| `initialize_uniform_size_field` | `mesh->size_field[v]` | 0.01 | 0.1 | 0.004 |
| `alpha_filter_local` | `alpha` | 1.15 | 1.5 | 1.5 |

For all three cases, `mesh_refine_step` uses the arithmetic mean of the three vertex sizes as `target_size` and sets `min_spacing = 0.7 * target_size`.
