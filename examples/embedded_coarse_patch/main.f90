PROGRAM embedded_coarse_patch_demo
  USE mesh_types
  USE mesh_decomposition
  USE cell_neighbors
  IMPLICIT NONE

  TYPE(MeshConfig) :: cfg
  TYPE(RefinementRegionType) :: regions(2)
  TYPE(BlockType), ALLOCATABLE :: blocks(:)
  TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
  TYPE(CellNeighborType), ALLOCATABLE :: neighbors(:)
  INTEGER :: n_global,n_interfaces,n_connections,q,b
  INTEGER :: cells_by_level(0:2)
  LOGICAL :: ok
  CHARACTER(LEN=256) :: message,balance_message

  ! Rectangular domain: 12 x 8, with a 12 x 8 base Cartesian mesh.
  cfg%xmin=0.0_dp; cfg%xmax=12.0_dp
  cfg%ymin=0.0_dp; cfg%ymax=8.0_dp
  cfg%base_nx=12; cfg%base_ny=8
  cfg%refinement_ratio=2
  cfg%auto_balance=.TRUE.

  ! Outer fine patch: level 2, cell spacing 0.25.
  regions(1)%level=2
  regions(1)%xmin=2.0_dp; regions(1)%xmax=6.0_dp
  regions(1)%ymin=2.0_dp; regions(1)%ymax=6.0_dp

  ! Embedded coarse patch: level 1, cell spacing 0.5.
  ! This inner region overrides the enclosing level-2 patch.
  regions(2)%level=1
  regions(2)%xmin=3.0_dp; regions(2)%xmax=5.0_dp
  regions(2)%ymin=3.0_dp; regions(2)%ymax=5.0_dp

  CALL GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
  IF (.NOT.ok) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Embedded-coarse-patch decomposition failed."
  END IF
  balance_message=message

  CALL ValidateMesh(blocks,cfg%xmin,cfg%xmax,cfg%ymin,cfg%ymax,ok,message)
  IF (.NOT.ok) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Generated mesh failed geometric validation."
  END IF

  CALL AssignGlobalIDs(blocks,n_global)
  CALL BuildBlockConnectivity(blocks,interfaces,n_interfaces)
  CALL ValidateRefinementTransitions(blocks,interfaces,ok,message)
  IF (.NOT.ok) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Generated mesh violates the 2:1 refinement-transition constraint."
  END IF

  CALL BuildCellNeighbors(blocks,interfaces,n_global,neighbors)
  CALL ValidateCellNeighbors(blocks,neighbors,ok,message)
  IF (.NOT.ok) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Generated cell-neighbour map is invalid."
  END IF

  cells_by_level=0
  DO b=1,SIZE(blocks)
    cells_by_level(blocks(b)%level)=cells_by_level(blocks(b)%level)+ &
      blocks(b)%nx*blocks(b)%ny
  END DO

  n_connections=0
  DO q=1,n_interfaces
    n_connections=n_connections+interfaces(q)%n_connections
  END DO

  CALL WriteLegacyVTK(blocks,"results/embedded_coarse_patch.vtk")
  CALL WriteTecplot(blocks,"results/embedded_coarse_patch.plt")
  CALL WriteConnectivity(blocks,interfaces,"results/embedded_coarse_patch_connectivity.txt")
  CALL WriteCellNeighbors(blocks,neighbors,"results/embedded_coarse_patch_cell_neighbors.txt")

  WRITE(*,'(A)') "Embedded coarser-patch test case generated successfully."
  WRITE(*,'(A)') "Domain: [0,12] x [0,8]; base grid: 12 x 8; refinement ratio: 2."
  WRITE(*,'(A)') "Level 2 outer region: [2,6] x [2,6]."
  WRITE(*,'(A)') "Level 1 embedded region: [3,5] x [3,5]."
  WRITE(*,'(A,I0)') "Number of blocks: ",SIZE(blocks)
  WRITE(*,'(A,I0)') "Number of active leaf cells: ",n_global
  WRITE(*,'(A,I0)') "Number of block interfaces: ",n_interfaces
  WRITE(*,'(A,I0)') "Number of cell-face connections: ",n_connections
  WRITE(*,'(A,I0)') "Active level-0 cells: ",cells_by_level(0)
  WRITE(*,'(A,I0)') "Active level-1 cells: ",cells_by_level(1)
  WRITE(*,'(A,I0)') "Active level-2 cells: ",cells_by_level(2)
  WRITE(*,'(A)') TRIM(balance_message)
  WRITE(*,'(A)') "Geometric coverage validation: PASS."
  WRITE(*,'(A)') "2:1 refinement-transition validation: PASS."
  WRITE(*,'(A)') "Cell-neighbour validation: PASS."

END PROGRAM embedded_coarse_patch_demo
