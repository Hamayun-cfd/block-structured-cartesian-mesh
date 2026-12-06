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
- Tecplot ASCII `.plt` output as one unified unstructured finite-element zone. Coincident vertices on block interfaces are merged into unique global nodes. Two files are written: `mesh.plt` includes cell-centred block, refinement-level, and global-cell identifiers; `mesh_geometry.plt` contains only nodal coordinates and element connectivity.
- A compact five-block documentation mesh (108 cells) that preserves the same block topology and 2:1 coarse-to-fine spacing ratio, with readable global-cell-ID labels.
- A detailed block-interface report containing block metadata, interface summaries, and every inter-block face connection.
- A complete face-sharing cell-neighbour map, including same-block and inter-block neighbours, refinement-level relationships, face geometry, overlap fractions, and cell-centre distances.

The current example is a non-overlapping five-block tiling: four coarse blocks surround one level-1 refined rectangular patch. It deliberately starts with one refinement patch so that geometry and connectivity can be tested before adding arbitrary nested-region decomposition.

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

**Geometric information available for each neighbour**

| Field | Meaning | Potential IBM use |
|---|---|---|
| Global cell ID | Unique ID of the neighbour | Fast cell lookup |
| Block ID and refinement level | Neighbour's block metadata | Block and AMR-level identification |
| Local cell ID and \((i,j)\) | Structured index inside the neighbour block | Local array access |
| Neighbour cell centre \((x,y)\) | Physical centre coordinates | Interpolation stencil geometry |
| Centre displacement \((\Delta x,\Delta y)\) | Neighbour centre minus current centre | Directional stencil construction |
| Face centre \((x_f,y_f)\) | Centre of the shared face segment | Face-based interpolation and flux operations |
| Outward normal \((n_x,n_y)\) | Unit normal pointing out of the current cell | Flux orientation and face operations |
| Tangential offset | Centre displacement along the face | Nonconforming-interface interpolation |
| Overlap length | Length of the shared face segment | Conservative flux aggregation |
| Face fraction | Overlap divided by current cell face length | Coarse/fine face coverage |
| Normal distance | Cell-centre separation normal to the face | Gradient and interpolation calculations |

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
