PROGRAM overlapping_refinement_regions_demo
  USE mesh_types
  USE mesh_decomposition
  USE cell_neighbors
  IMPLICIT NONE

  TYPE(MeshConfig) :: cfg
  TYPE(RefinementRegionType) :: regions(3)
  TYPE(BlockType), ALLOCATABLE :: blocks(:)
  TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
  TYPE(CellNeighborType), ALLOCATABLE :: neighbors(:)
  INTEGER :: n_global,n_interfaces,n_connections,q,b
  INTEGER :: cells_by_level(0:2)
  LOGICAL :: ok
  CHARACTER(LEN=256) :: message,balance_message

  ! Two partially overlapping level-1 patches and one level-2 patch
  ! partially overlapping their intersection.
  cfg%xmin=0.0_dp; cfg%xmax=8.0_dp
  cfg%ymin=0.0_dp; cfg%ymax=8.0_dp
  cfg%base_nx=8; cfg%base_ny=8
  cfg%refinement_ratio=2
  cfg%auto_balance=.TRUE.

  regions(1)%level=1
  regions(1)%xmin=1.0_dp; regions(1)%xmax=5.0_dp
  regions(1)%ymin=1.0_dp; regions(1)%ymax=5.0_dp

  regions(2)%level=1
  regions(2)%xmin=3.0_dp; regions(2)%xmax=7.0_dp
  regions(2)%ymin=3.0_dp; regions(2)%ymax=7.0_dp

  regions(3)%level=2
  regions(3)%xmin=4.0_dp; regions(3)%xmax=6.0_dp
  regions(3)%ymin=4.0_dp; regions(3)%ymax=6.0_dp

  CALL GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
  IF (.NOT.ok) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Overlapping-region decomposition failed."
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

  n_connections=0
  DO q=1,n_interfaces
    n_connections=n_connections+interfaces(q)%n_connections
  END DO

  CALL BuildCellNeighbors(blocks,interfaces,n_global,neighbors)
  CALL ValidateCellNeighbors(blocks,neighbors,ok,message)
  IF (.NOT.ok) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Generated cell-neighbour map is invalid."
  END IF

  cells_by_level=0
  DO b=1,SIZE(blocks)
    cells_by_level(blocks(b)%level)=cells_by_level(blocks(b)%level)+ &
      COUNT(blocks(b)%active)
  END DO

  CALL WriteLegacyVTK(blocks,"results/overlapping_regions.vtk")
  CALL WriteTecplot(blocks,"results/overlapping_regions.plt")
  CALL WriteConnectivity(blocks,interfaces,"results/overlapping_regions_connectivity.txt")
  CALL WriteCellNeighbors(blocks,neighbors,"results/overlapping_regions_cell_neighbors.txt")

  WRITE(*,'(A)') "Overlapping same-level and mixed-level refinement example."
  WRITE(*,'(A)') "Domain: [0,8] x [0,8]; base grid: 8 x 8; refinement ratio: 2."
  WRITE(*,'(A)') "Level-1 region A: [1,5] x [1,5]."
  WRITE(*,'(A)') "Level-1 region B: [3,7] x [3,7]."
  WRITE(*,'(A)') "Level-2 region C: [4,6] x [4,6]."
  WRITE(*,'(A)') "A/B overlap outside C remains level 1; the partial C intersection uses level 2."
  WRITE(*,'(A,I0)') "Number of blocks: ",SIZE(blocks)
  WRITE(*,'(A,I0)') "Number of active leaf cells: ",n_global
  WRITE(*,'(A,I0)') "Number of block interfaces: ",n_interfaces
  WRITE(*,'(A,I0)') "Number of cell-face connections: ",n_connections
  WRITE(*,'(A,I0)') "Active level-0 cells: ",cells_by_level(0)
  WRITE(*,'(A,I0)') "Active level-1 cells: ",cells_by_level(1)
  WRITE(*,'(A,I0)') "Active level-2 cells: ",cells_by_level(2)
  WRITE(*,'(A)') TRIM(balance_message)
  WRITE(*,'(A)') "Geometric, 2:1 transition, and cell-neighbour validations: PASS."

END PROGRAM overlapping_refinement_regions_demo
