# Block-Structured Cartesian Mesh

A Fortran framework for generating Cartesian meshes from rectangular blocks with fixed-region local refinement and unified connectivity.

## Core design

The computational domain is represented as a collection of axis-aligned Cartesian blocks. Each block retains structured local indexing, while active cells receive unique global IDs. Interfaces are stored separately as lists of cell-face connections and overlap lengths. Consequently, a coarse face can connect to multiple fine faces without abandoning structured indexing inside each block.

The initial implementation is 2D and is intended as the foundation for a later 3D extension.

## Current implementation

- Rectangular Cartesian block geometry and cell centers.
- Active-cell flags and global cell numbering.
- Block-to-block face connectivity for same-level and coarse-to-fine interfaces.
- Face-overlap lengths for conservative interface operations.
- Geometric validation for block bounds, interior overlap, and domain coverage.
- VTK legacy unstructured-grid output for visualization.
- Tecplot ASCII `.plt` output as one unified unstructured finite-element zone. Coincident vertices on block interfaces are merged into unique global nodes. Two files are written: `mesh.plt` includes cell-centred block, refinement-level, and global-cell identifiers. `mesh_geometry.plt` contains only nodal coordinates and element connectivity.
- A compact five-block documentation mesh (108 cells) that preserves the same block topology and 2:1 coarse-to-fine spacing ratio, with readable global-cell-ID labels.
- A detailed block-interface report containing block metadata, interface summaries, and every inter-block face connection.
- A complete face-sharing cell-neighbour map, including same-block and inter-block neighbours, refinement-level relationships, face geometry, overlap fractions, and cell-centre distances.

The original five-block example is retained as a regression case. A separate automatic-decomposition example now generates a mesh with nested level-1 and level-2 refinement regions.

## Automatic block decomposition

The `mesh_decomposition` module generates a non-overlapping block tiling from a domain definition and a list of rectangular refinement regions. Overlapping region definitions are resolved into a single cell-level map before blocks are formed. The block representation remains independent of the refinement-region input; no explicit parent–child pointers are stored in `BlockType`.

The decomposition algorithm:

1. Inserts the domain boundaries and all refinement-region boundaries into coordinate cut lists.
2. Partitions the domain into rectangular atomic tiles, including base-cell boundaries. When regions are nested, the innermost (smallest) region determines the tile level, even when that level is lower than the enclosing region's level.
3. Applies an optional level-aware 2:1 balance closure. If face-adjacent portions differ by more than one level, the coarse cell is identified using the spacing of its own refinement level. Only portions of that level-specific cell carrying the coarse source level are promoted to one level below the finer neighbour. Local coordinate cuts are inserted at that cell's boundaries, and the process repeats until every face transition satisfies the 2:1 condition. Adjacent equal-level cells are subsequently merged into rectangular blocks.
4. Merges adjacent tiles with the same level into rectangular blocks.
5. Computes each block's cell counts from the base-grid spacing and the integer refinement ratio.
6. Generates the block cell-centre arrays using the existing `GenerateBlock` routine.

### Input types

`MeshConfig` defines the physical domain, base-grid dimensions, and refinement ratio. `RefinementRegionType` defines one rectangular patch and its target refinement level.

```fortran
TYPE(MeshConfig) :: cfg
TYPE(RefinementRegionType) :: regions(2)
TYPE(BlockType), ALLOCATABLE :: blocks(:)
LOGICAL :: ok
CHARACTER(LEN=256) :: message

cfg%xmin = -5.0_dp
cfg%xmax = 10.0_dp
cfg%ymin = -3.0_dp
cfg%ymax =  3.0_dp
cfg%base_nx = 60
cfg%base_ny = 24
cfg%refinement_ratio = 2

regions(1)%level = 1
regions(1)%xmin = -1.0_dp
regions(1)%xmax =  2.0_dp
regions(1)%ymin = -1.0_dp
regions(1)%ymax =  1.0_dp

CALL GenerateBlocksFromRegions(cfg, regions, blocks, ok, message)
IF (.NOT. ok) THEN
  WRITE(*,'(A)') TRIM(message)
  ERROR STOP "Block decomposition failed."
END IF
```

Regions may overlap at the same or different refinement levels. Same-level overlaps are treated as a union, with each active cell generated once. For partially overlapping regions that are not geometrically nested, the highest requested refinement level takes precedence in the intersection. For a fully nested set of regions, the innermost region retains precedence; this preserves embedded coarser patches, such as a level-1 island inside a level-2 region. Each level-L region (L > 1) must have a positive-area intersection with at least one level-(L-1) region. Region bounds must align with the cell grid of the immediately coarser level. The refinement hierarchy is inferred geometrically; parent–child pointers are not required.

Automatic balancing is enabled by default through `MeshConfig%auto_balance = .TRUE.`. Set it to `.FALSE.` to disable the balance closure and retain the unbalanced region layout for diagnostics. When balancing is enabled, the generator reports the promoted coarse-cell-equivalent count. The balancing operation is localized to individual cells at the coarse-side refinement level rather than promoting entire large rectangular tiles. The tile partition is split locally at the selected cell boundaries, avoiding a globally finest-level partition.

The generator returns only the active, non-overlapping leaf-cell tiling. Covered coarse cells are therefore not generated as active blocks. Global cell IDs can be assigned with the existing `AssignGlobalIDs` routine, followed by the existing connectivity and neighbour builders.

### Current decomposition scope

- Two-dimensional, axis-aligned rectangular regions.
- Integer refinement ratio of at least 2.
- Multiple disjoint regions at the same level.
- Nested regions at consecutive refinement levels, including a lower-level patch embedded inside a higher-level patch.
- Deterministic overlap precedence: innermost region for fully nested patches and highest level for partial overlaps.
- Region boundaries aligned with the immediate coarser-level grid.
- Full-domain coverage by non-overlapping generated blocks.

## Multiple and differently oriented refinement regions

Two additional standalone examples exercise multiple level-1 patches, independent nested level-2 patches, and horizontal/vertical rectangular layouts. Both use the existing axis-aligned `RefinementRegionType` representation and the automatic face-based 2:1 balance closure. They do not change the decomposition algorithm.

### Multiple separated regions

This case uses a `[0,20] x [0,12]` domain with a `40 x 24` base grid and refinement ratio 2. Two disjoint level-1 patches are prescribed, each with its own nested level-2 patch:

- Level 1: `[2,7] x [2,8]` and `[12,17] x [2,8]`.
- Level 2: `[3,5] x [3,5]` and `[13,15] x [5,7]`.

Build and run:

```bash
make multiple-regions
```

Generate the refinement plot and diagnostic report:

```bash
make plot-multiple-regions
```

The example validates domain coverage, global cell numbering, block connectivity, 2:1 refinement transitions, and the cell-neighbour map. Outputs use the `multiple_regions` prefix in `results/`.

### Horizontal and vertical regions

This case uses the same domain, base-grid resolution, and refinement ratio. It contains one horizontally elongated and one vertically elongated level-1 patch, each with a nested level-2 region:

- Horizontal level 1: `[2,10] x [4,7]`.
- Horizontal level 2: `[4,8] x [4.5,6.5]`.
- Vertical level 1: `[13,16] x [1,11]`.
- Vertical level 2: `[13.5,15.5] x [3,9]`.

Build and run:

```bash
make oriented-regions
```

Generate the refinement plot and diagnostic report:

```bash
make plot-oriented-regions
```

The rectangles are horizontal and vertical but remain axis-aligned. Arbitrarily rotated refinement regions are not supported by the current Cartesian rectangular-region generator. Outputs use the `oriented_regions` prefix in `results/`.

### Staggered adjacent refinement regions

This additional configuration demonstrates two axis-aligned level-1 patches that are adjacent along part of a vertical face but have different vertical extents. Each patch contains an independent level-2 region. The arrangement is intended to exercise offset patch boundaries and partial face adjacency, as in a staggered refinement layout.

For a `[0,20] x [0,12]` domain with a `40 x 24` base grid and refinement ratio 2:

- Left level 1: `[3,13] x [3,10]`.
- Left level 2: `[4,8] x [4,8]`.
- Right level 1: `[13,18] x [1,8]`.
- Right level 2: `[14,17] x [3,7]`.

The two level-1 regions meet at `x=13` over `y=[3,8]`; they do not overlap in area.

Build and run:

```bash
make staggered-regions
```

Generate the refinement plot and diagnostic report:

```bash
make plot-staggered-regions
```

Outputs use the `staggered_regions` prefix in `results/`. The example validates domain coverage, global cell numbering, block connectivity, 2:1 refinement transitions, and the cell-neighbour map.

### Overlapping same-level and mixed-level refinement regions

This visualization case demonstrates the overlap precedence rules with two partially overlapping level-1 regions and a level-2 region that partially overlaps their intersection. The generated active mesh remains a non-overlapping tiling: the region definitions may overlap, but cells are emitted only once.

For a `[0,8] x [0,8]` domain with an `8 x 8` base grid and refinement ratio 2:

- Level-1 region A: `[1,5] x [1,5]`.
- Level-1 region B: `[3,7] x [3,7]`.
- Level-2 region C: `[4,6] x [4,6]`.

The A/B intersection outside C remains level 1. Where C partially overlaps A and B, level 2 takes precedence. The example validates geometric coverage, global cell numbering, block connectivity, 2:1 transitions, and the cell-neighbour map.

Build and run:

```bash
make overlapping-regions
```

Generate the mesh plot and diagnostic report:

```bash
make plot-overlapping-regions
```

The figure is written to `results/overlapping_regions_refinement.png`; VTK, Tecplot, connectivity, and neighbour-map outputs use the `overlapping_regions` prefix.

### Embedded coarser patch test case

A standalone test case demonstrates a level-1 patch embedded inside a level-2 region. The inner patch overrides the enclosing region, so the active mesh contains a coarser island surrounded by finer cells.

The test uses:

- Domain: `[0,12] x [0,8]` (rectangular).
- Base grid: `12 x 8`, with unit base-cell spacing and refinement ratio 2.
- Enclosing level-2 region: `[2,6] x [2,6]`.
- Embedded level-1 region: `[3,5] x [3,5]`.
- Automatic face-based 2:1 balancing enabled, with a one-base-cell-thick buffer around the level-2 patch.

Build and run the standalone example:

```bash
make embedded
```

Generate the refinement-level visualization and diagnostics:

```bash
make plot-embedded
```

The example validates domain coverage, block connectivity, 2:1 refinement transitions, and the cell-neighbour map. It also checks every generated cell against the expected refinement layout: the level-1 region must consist only of the embedded patch and the four face-adjacent one-base-cell buffer strips around the level-2 patch. The four diagonal corner cells are excluded because the current balance criterion is face-based. `make plot-embedded` overlays the expected buffer strips in orange, the prescribed level-2 region with a black dashed outline, and the embedded level-1 patch with a black dotted outline. It writes:

- `results/embedded_coarse_patch.plt`: unified Tecplot mesh with cell metadata.
- `results/embedded_coarse_patch.vtk`: VTK mesh.
- `results/embedded_coarse_patch_refinement.png`: refinement-level visualization and block outlines.
- `results/embedded_coarse_patch_diagnostics.txt`: cell counts, areas, block bounds, and global-ID checks.
- `results/embedded_coarse_patch_connectivity.txt`: block-interface connectivity.
- `results/embedded_coarse_patch_cell_neighbors.txt`: directed cell-neighbour records.

## Refinement-transition validation

After generating blocks, build the block-face connectivity and call:

```fortran
CALL BuildBlockConnectivity(blocks, interfaces, n_interfaces)
CALL ValidateRefinementTransitions(blocks, interfaces, ok, message)
IF (.NOT. ok) THEN
  WRITE(*,'(A)') TRIM(message)
  ERROR STOP "Refinement-transition validation failed."
END IF
```

The validator applies the standard 2:1 balance condition to every pair of blocks that share a face:

```
ABS(level(block_a) - level(block_b)) <= 1
```

It checks the actual interface topology rather than relying only on the input refinement-region nesting. It also verifies that each interface references two distinct, valid blocks, connects opposite Cartesian faces, and contains at least one cell-face connection. A level-0 block directly adjacent to a level-2 block is therefore rejected even if the overall block geometry is otherwise valid.

The generator now performs an automatic face-based 2:1 balance closure by promoting coarse atomic tiles and regenerating the block tiling. The separate validator remains available to check the resulting block interfaces and to diagnose unbalanced meshes when `auto_balance` is disabled. The closure performs one-cell promotion using the coarse-side cell at its own refinement level as the balancing unit. Regression tests cover level-0/level-2, level-1/level-3, and level-2/level-4 transitions. It enforces face-neighbour balance; diagonal/corner-neighbour balance is not imposed.

The automated tests verify the original one-patch case, conventional level-1/level-2 nesting, a level-1 coarser patch embedded inside a level-2 finer patch, valid 2:1 transitions and cell-neighbour maps, rejection of a deliberately unbalanced level-0/level-2 interface, automatic buffer refinement, level-aware localized promotion for level-1/level-3 and level-2/level-4 transitions, and invalid disjoint region nesting.

Run the decomposition tests with:

```bash
make test
```

Run the nested automatic-decomposition example and generate its mesh files:

```bash
make auto
```

Generate a refinement-level visualization and a diagnostic report:

```bash
make plot-auto
```

The plot colours cells by refinement level and outlines each generated block. Block IDs are annotated at block centres. The diagnostic report includes the domain bounds, node/cell/block counts, cell counts and areas by refinement level, block bounds and spacing, global-ID ranges, and geometric consistency checks. In particular, it checks whether the sum of cell areas matches the domain area and whether global cell IDs are unique.

Generated files:

- `results/automatic_mesh_refinement.png`: refinement-level plot with block outlines and block IDs.
- `results/automatic_mesh_diagnostics.txt`: numerical summary and geometric checks.
- `results/automatic_mesh.plt`: metadata-enabled Tecplot mesh.
- `results/automatic_mesh.vtk`: VTK unstructured mesh.
- `results/automatic_mesh_connectivity.txt`: block-interface connectivity.
- `results/automatic_mesh_cell_neighbors.txt`: directed cell-neighbour data.

## Build and run

Requirements: `gfortran` with Fortran 2008 support and `make`. The ID-labelled plot additionally requires Python 3, NumPy, and Matplotlib.

### Python plotting environment

The recommended approach is to install the plotting dependencies in a project-local virtual environment. From the repository root, run:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install numpy matplotlib
```

If creating the virtual environment fails because the `venv` module is not installed, install it first (Ubuntu/Debian):

```bash
sudo apt update
sudo apt install -y python3-venv
```

After activating the environment, you can verify the installations with:

```bash
python3 -c "import numpy, matplotlib; print('NumPy:', numpy.__version__); print('Matplotlib:', matplotlib.__version__)"
```

Keep the virtual environment active in the terminal when running the plotting target. In a new terminal session, activate it again with `source .venv/bin/activate`.

Alternatively, if you do not want to use a virtual environment, install the packages for your user with:

```bash
python3 -m pip install --user numpy matplotlib
```

### Build, run, and plot

Generate the mesh files:

```bash
make
make run
```

Generate the compact documentation mesh, its connectivity report, and the global-cell-ID plot:

```bash
make plot
```

The run generates a separate compact visualization mesh while leaving the main 1,728-cell computational mesh unchanged. The compact mesh contains 108 cells across the same five blocks and retains a 2:1 spacing ratio between coarse and fine blocks. Its global IDs are assigned by the Fortran mesh generator; the plotting script reads those IDs directly from the Tecplot file.

Generated documentation outputs:

- `results/visualization_mesh.plt`: compact unified Tecplot mesh with block ID, refinement level, and global cell ID.
- `results/visualization_mesh_connectivity.txt`: complete block and interface connectivity report, including all 44 cell-face connections and their overlap lengths.
- `results/compact_mesh_global_cell_ids.png`: compact mesh visualization with readable global cell IDs.
- `results/visualization_mesh_cell_neighbors.txt`: complete directed face-neighbour map for all 108 cells, including intra-block and inter-block neighbours.

### Compact mesh and global cell IDs

![Compact block-structured Cartesian mesh with global cell IDs](results/compact_mesh_global_cell_ids.png)

### Compact mesh block information

The domain is `[-5, 10] x [-3, 3]`. The refined patch is `[-1, 2] x [-1, 1]`.

| Block ID | Level | Cell dimensions (nx x ny) | Bounds (x-min, x-max, y-min, y-max) | Spacing (dx, dy) | Global cell IDs |
|---:|---:|---:|---|---|---:|
| 1 | 0 | 15 x 2 | (-5, 10, -3, -1) | (1.0, 1.0) | 1–30 |
| 2 | 0 | 15 x 2 | (-5, 10, 1, 3) | (1.0, 1.0) | 31–60 |
| 3 | 0 | 4 x 2 | (-5, -1, -1, 1) | (1.0, 1.0) | 61–68 |
| 4 | 0 | 8 x 2 | (2, 10, -1, 1) | (1.0, 1.0) | 69–84 |
| 5 | 1 | 6 x 4 | (-1, 2, -1, 1) | (0.5, 0.5) | 85–108 |

The compact mesh therefore has 108 active cells, 8 block interfaces, and 44 cell-face connections. The coarse-to-fine spacing ratio is 2:1 in both coordinate directions.

### Block-interface connectivity summary

Each interface lists the adjacent faces and the number of cell-face connections. The detailed report provides the individual cell mappings.

| Interface | Block A | Face A | Block B | Face B | Connections |
|---:|---:|---|---:|---|---:|
| 1 | 1 | NORTH | 3 | SOUTH | 4 |
| 2 | 1 | NORTH | 4 | SOUTH | 8 |
| 3 | 1 | NORTH | 5 | SOUTH | 6 |
| 4 | 2 | SOUTH | 3 | NORTH | 4 |
| 5 | 2 | SOUTH | 4 | NORTH | 8 |
| 6 | 2 | SOUTH | 5 | NORTH | 6 |
| 7 | 3 | EAST | 5 | WEST | 4 |
| 8 | 4 | WEST | 5 | EAST | 4 |

**Complete cell-level connectivity:** [View `visualization_mesh_connectivity.txt`](results/visualization_mesh_connectivity.txt). The report includes each interface's local cell indices, global cell IDs on both sides, and shared face-overlap length. Local cell indices use `i + (j-1)*nx`; global cell IDs are 1-based.

<details>
<summary>Show all 44 cell-face connections (global cell IDs and overlap lengths)</summary>

| Interface | Connection | Block A | Global cell A | Block B | Global cell B | Overlap length |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 16 | 3 | 61 | 1.0 |
| 1 | 2 | 1 | 17 | 3 | 62 | 1.0 |
| 1 | 3 | 1 | 18 | 3 | 63 | 1.0 |
| 1 | 4 | 1 | 19 | 3 | 64 | 1.0 |
| 2 | 1 | 1 | 23 | 4 | 69 | 1.0 |
| 2 | 2 | 1 | 24 | 4 | 70 | 1.0 |
| 2 | 3 | 1 | 25 | 4 | 71 | 1.0 |
| 2 | 4 | 1 | 26 | 4 | 72 | 1.0 |
| 2 | 5 | 1 | 27 | 4 | 73 | 1.0 |
| 2 | 6 | 1 | 28 | 4 | 74 | 1.0 |
| 2 | 7 | 1 | 29 | 4 | 75 | 1.0 |
| 2 | 8 | 1 | 30 | 4 | 76 | 1.0 |
| 3 | 1 | 1 | 20 | 5 | 85 | 0.5 |
| 3 | 2 | 1 | 20 | 5 | 86 | 0.5 |
| 3 | 3 | 1 | 21 | 5 | 87 | 0.5 |
| 3 | 4 | 1 | 21 | 5 | 88 | 0.5 |
| 3 | 5 | 1 | 22 | 5 | 89 | 0.5 |
| 3 | 6 | 1 | 22 | 5 | 90 | 0.5 |
| 4 | 1 | 2 | 31 | 3 | 65 | 1.0 |
| 4 | 2 | 2 | 32 | 3 | 66 | 1.0 |
| 4 | 3 | 2 | 33 | 3 | 67 | 1.0 |
| 4 | 4 | 2 | 34 | 3 | 68 | 1.0 |
| 5 | 1 | 2 | 38 | 4 | 77 | 1.0 |
| 5 | 2 | 2 | 39 | 4 | 78 | 1.0 |
| 5 | 3 | 2 | 40 | 4 | 79 | 1.0 |
| 5 | 4 | 2 | 41 | 4 | 80 | 1.0 |
| 5 | 5 | 2 | 42 | 4 | 81 | 1.0 |
| 5 | 6 | 2 | 43 | 4 | 82 | 1.0 |
| 5 | 7 | 2 | 44 | 4 | 83 | 1.0 |
| 5 | 8 | 2 | 45 | 4 | 84 | 1.0 |
| 6 | 1 | 2 | 35 | 5 | 103 | 0.5 |
| 6 | 2 | 2 | 35 | 5 | 104 | 0.5 |
| 6 | 3 | 2 | 36 | 5 | 105 | 0.5 |
| 6 | 4 | 2 | 36 | 5 | 106 | 0.5 |
| 6 | 5 | 2 | 37 | 5 | 107 | 0.5 |
| 6 | 6 | 2 | 37 | 5 | 108 | 0.5 |
| 7 | 1 | 3 | 64 | 5 | 85 | 0.5 |
| 7 | 2 | 3 | 64 | 5 | 91 | 0.5 |
| 7 | 3 | 3 | 68 | 5 | 97 | 0.5 |
| 7 | 4 | 3 | 68 | 5 | 103 | 0.5 |
| 8 | 1 | 4 | 69 | 5 | 90 | 0.5 |
| 8 | 2 | 4 | 69 | 5 | 96 | 0.5 |
| 8 | 3 | 4 | 77 | 5 | 102 | 0.5 |
| 8 | 4 | 4 | 77 | 5 | 108 | 0.5 |

</details>

### Cell-to-cell face-neighbour map

The neighbour map is built from structured cell adjacency within each block and the existing block-interface connectivity. It therefore covers both internal block neighbours and neighbours across block boundaries. Only face-sharing neighbours are included; diagonal neighbours are deliberately excluded.

For every cell, four directional lists are available: WEST, EAST, SOUTH, and NORTH. A direction can contain:
- Zero neighbours at a boundary face.
- One neighbour for a same-level connection.
- Multiple neighbours when a coarse face touches several fine faces.

The compact mesh has **400 directed neighbour records**, representing 200 unique undirected cell-face connections. The report includes reciprocal records so that each cell can independently access its neighbours.

**Refinement relationship**

The map stores

\[
\Delta L = L_{\mathrm{neighbour}} - L_{\mathrm{current}}.
\]

| Value | Interpretation |
|---:|---|
| \(\Delta L=0\) | Same-level neighbour |
| \(\Delta L>0\) | Neighbour is finer |
| \(\Delta L<0\) | Neighbour is coarser |

There are 20 directed fine-to-coarse neighbour records in this compact example. For a coarse cell face adjacent to two fine cells, the coarse cell has two entries in that directional list; each fine cell has one reciprocal entry pointing back to the coarse cell.

**Neighbour report: variable definitions and column order**

The file `visualization_mesh_cell_neighbors.txt` is a whitespace-separated text report. Each data row with a neighbour contains 26 columns in the exact order below. The names in the first column match the header written to the file.

| # | Variable | Description |
|---:|---|---|
| 1 | `global_id` | Global ID of the current cell. |
| 2 | `block_id` | Block ID containing the current cell. |
| 3 | `level` | Refinement level of the current cell; level 0 is the coarsest level in this example. |
| 4 | `i` | Current cell's local x-index inside its block, starting at 1. |
| 5 | `j` | Current cell's local y-index inside its block, starting at 1. |
| 6 | `x_center` | x-coordinate of the current cell centre. |
| 7 | `y_center` | y-coordinate of the current cell centre. |
| 8 | `face` | Current cell face through which the neighbour is connected: `WEST`, `EAST`, `SOUTH`, or `NORTH`. |
| 9 | `neighbor_global_id` | Global ID of the neighbouring cell. |
| 10 | `neighbor_block_id` | Block ID containing the neighbouring cell. |
| 11 | `neighbor_level` | Refinement level of the neighbouring cell. |
| 12 | `level_difference` | Neighbour level minus current-cell level. Zero means same level; positive means the neighbour is finer; negative means it is coarser. |
| 13 | `neighbor_i` | Neighbour's local x-index inside its block. |
| 14 | `neighbor_j` | Neighbour's local y-index inside its block. |
| 15 | `neighbor_x` | x-coordinate of the neighbour cell centre. |
| 16 | `neighbor_y` | y-coordinate of the neighbour cell centre. |
| 17 | `center_dx` | `neighbor_x - x_center`: x displacement from current to neighbour centre. |
| 18 | `center_dy` | `neighbor_y - y_center`: y displacement from current to neighbour centre. |
| 19 | `face_center_x` | x-coordinate of the centre of the shared face segment. |
| 20 | `face_center_y` | y-coordinate of the centre of the shared face segment. |
| 21 | `normal_x` | x-component of the unit normal pointing outward from the current cell. |
| 22 | `normal_y` | y-component of the unit normal pointing outward from the current cell. |
| 23 | `tangential_offset` | Centre displacement projected along the current face: `center_dy` for WEST/EAST, `center_dx` for SOUTH/NORTH. |
| 24 | `overlap` | Physical length of the shared face segment. |
| 25 | `face_fraction` | `overlap` divided by the full length of the current cell face. A complete face connection has a total fraction of 1 when all its neighbour segments are summed. |
| 26 | `normal_distance` | Absolute distance between cell centres in the face-normal direction. |

All coordinates, lengths, and distances are in the mesh's physical coordinate units. The normal is directed outward from the **current** cell, so the reciprocal neighbour row has the opposite normal.

**Visual explanation of a coarse–fine interface**

The following diagram uses the actual cell IDs and geometry from the compact mesh. Coarse cell 20 shares its NORTH face with fine cells 85 and 86. Each fine cell covers half of the coarse face, and the two overlap lengths add up to the full coarse-face length.

![Coarse-fine cell-face connectivity showing two fine neighbours, overlap lengths, cell-centre displacement vectors, and outward face normals](docs/coarse_fine_interface.svg)

**Worked example: one coarse cell connected to two fine cells**

In the compact mesh, current cell 20 belongs to block 1 at level 0. Its NORTH face touches two level-1 cells, global IDs 85 and 86, in block 5. The following is the row for the connection from cell 20 to fine cell 85 (values are illustrative of the exact compact-mesh geometry):

```text
20 1 0 5 2 -0.5 -1.5 NORTH 85 5 1 1 1 1 -0.75 -0.75 -0.25 0.75 -0.75 -1.0 0 1 -0.25 0.5 0.5 0.75
```

Read the row as follows:

- Current cell: global ID 20, block 1, level 0, local index `(i,j)=(5,2)`, centre `(-0.5,-1.5)`.
- Face: `NORTH`; the outward unit normal is `(0,1)`.
- Neighbour: global ID 85, block 5, level 1, local index `(1,1)`, centre `(-0.75,-0.75)`.
- Refinement: `level_difference = 1 - 0 = +1`, so the neighbour is finer.
- Centre displacement: `(center_dx,center_dy)=(-0.25,0.75)`.
- Shared face-segment centre: `(-0.75,-1.0)`.
- Overlap: `0.5`; current coarse face length is `1.0`, so `face_fraction=0.5`.
- Normal distance: `0.75`; tangential offset: `-0.25`.

The second fine neighbour (cell 86) occupies the other half of the coarse face. Its overlap is also 0.5, so the two face fractions sum to 1.0. The reciprocal rows for fine cells point back to coarse cell 20 and have the opposite outward normal.

**Boundary rows**

If a cell face has no face-sharing neighbour, the report writes the current-cell fields followed by the face name and `NO_NEIGHBOR`. These boundary-marker rows do not contain neighbour geometry columns 9–26 because no neighbour exists. Boundary-condition types are not assigned yet.

**Boundary interpretation:** `NO_NEIGHBOR` means that no face-sharing cell was found in that direction. In the present complete domain tiling, these are the outer physical-domain faces. Explicit boundary-condition types (inlet, outlet, wall, symmetry, etc.) are a separate feature planned for a later stage.

**IBM relevance and current scope**

This map provides the topological and geometric information needed to start constructing block-aware stencils and to identify cells across coarse-fine interfaces. It is not yet a ghost-cell map or an interpolation/restriction operator. Those should be implemented separately so that the mesh topology remains independent of the numerical method.

For an IBM implementation, the next layer can use this map to:
1. Locate cells and their face-connected neighbours without searching all blocks.
2. Obtain cell-centre displacements, face centres, normals, and overlap lengths.
3. Identify whether a stencil crosses a refinement-level transition.
4. Construct level-aware interpolation or restriction weights.
5. Build ghost-cell and halo-exchange addressing on top of the same global IDs.

**Complete neighbour data:** [View `visualization_mesh_cell_neighbors.txt`](results/visualization_mesh_cell_neighbors.txt).


The executable reports block and interface counts and writes `results/mesh.vtk`, `results/mesh.plt`, and `results/mesh_geometry.plt`. Both Tecplot files contain exactly one `FEQUADRILATERAL` zone for the complete domain, with shared block-interface nodes merged. The metadata file contains cell-centred block ID, refinement level, and global cell ID. The geometry-only file contains just the nodal X/Y coordinates and element connectivity.

To remove generated files:

```bash
make clean
```

## Repository layout

```text
src/
  mesh_types.f90
  cell_neighbors.f90
examples/
  2d_local_refinement/
    main.f90
    plot_global_ids.py
docs/
  architecture.md
Makefile
```

## Numerical considerations and planned work

This repository currently builds the geometric mesh and topological connectivity; it is not yet a complete AMR time-stepping framework. The next development stages are:

1. Automated block decomposition from a list of fixed refinement rectangles.
2. More than one refinement level and nested refinement regions.
3. Explicit boundary-face classification and connectivity validation.
4. Conservative flux aggregation/restriction at coarse-fine interfaces.
5. Ghost-cell and stencil-neighbor maps for finite-difference and IBM operations.
6. 3D block generation and face connectivity.
7. MPI-aware block ownership and halo exchange.

The mesh generator is kept independent of any particular CFD solver so it can later support finite-difference, finite-volume, and immersed-boundary applications.
