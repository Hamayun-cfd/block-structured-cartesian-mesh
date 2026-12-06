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
- A Python/Matplotlib visualization that annotates every cell with its global ID.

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

Generate the mesh plot with global cell IDs:

```bash
make plot
```

This creates `results/global_cell_ids.png`. The plot is generated from `results/mesh.plt`, so the displayed labels use the exact global IDs assigned by the Fortran mesh generator; the Python script does not recalculate the numbering.

### Global cell ID visualization

![Global cell IDs on the block-structured Cartesian mesh](results/global_cell_ids.png)

The executable reports block and interface counts and writes `results/mesh.vtk`, `results/mesh.plt`, and `results/mesh_geometry.plt`. Both Tecplot files contain exactly one `FEQUADRILATERAL` zone for the complete domain, with shared block-interface nodes merged. The metadata file contains cell-centred block ID, refinement level, and global cell ID. The geometry-only file contains just the nodal X/Y coordinates and element connectivity.

To remove generated files:

```bash
make clean
```

## Repository layout

```text
src/
  mesh_types.f90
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
