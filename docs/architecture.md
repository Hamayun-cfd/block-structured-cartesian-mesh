# Mesh architecture

## Geometry and topology

The framework represents the active computational mesh as non-overlapping, axis-aligned Cartesian blocks. Each block retains structured local indexing and cell-centre arrays. Active cells receive unique global IDs after decomposition.

Block interfaces are represented independently as lists of cell-face connections and overlap lengths. Cell-neighbour data are derived from same-block structured adjacency and inter-block face connections.

## Refinement input and decomposition

The `mesh_decomposition` module accepts:

- A `MeshConfig` containing domain bounds, base-grid dimensions, and an integer refinement ratio.
- A list of `RefinementRegionType` rectangles, each carrying a target refinement level.

The decomposition algorithm constructs sorted coordinate cuts from the domain and refinement-region boundaries. It classifies each resulting tile using the highest refinement level covering its centre, then merges adjacent tiles with equal refinement levels into rectangular blocks.

The output is a leaf-only active mesh: a region covered by a finer patch is represented at the finer level rather than by overlapping active coarse and fine blocks. No explicit parent–child pointers are required in `BlockType`; refinement relationships are inferred from region levels and geometric containment.

## Refinement constraints in the initial implementation

- Regions are axis-aligned rectangles.
- Same-level regions may be disjoint or touch at their boundaries, but may not overlap in area.
- A level-`L` region for `L > 1` must be contained in exactly one level-`L-1` region.
- Region boundaries must align with the immediate coarser-level Cartesian grid.
- The refinement ratio is an integer greater than or equal to two.
- The generated active blocks must tile the full domain without overlapping interiors.

These constraints ensure that the generated block cell counts are integer-valued and that coarse–fine face connectivity can be constructed by the existing interface builder.

## Numerical-method independence

The mesh generator does not construct ghost cells, interpolation weights, restriction operators, flux corrections, or MPI halo maps. Those operations will be separate layers built on the block geometry, global IDs, and face-neighbour information. This keeps the mesh representation reusable by finite-difference, finite-volume, and immersed-boundary solvers.
