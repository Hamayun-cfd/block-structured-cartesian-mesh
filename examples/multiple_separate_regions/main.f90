PROGRAM multiple_separate_regions_demo
  USE mesh_types
  USE mesh_decomposition
  USE cell_neighbors
  IMPLICIT NONE

  TYPE(MeshConfig) :: cfg
  TYPE(RefinementRegionType) :: regions(4)
  TYPE(BlockType), ALLOCATABLE :: blocks(:)
  TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
  TYPE(CellNeighborType), ALLOCATABLE :: neighbors(:)
  INTEGER :: n_global,n_interfaces,n_connections,q,b
  INTEGER :: cells_by_level(0:2)
  LOGICAL :: ok
  CHARACTER(LEN=256) :: message,balance_message

  ! A rectangular domain containing two spatially separated refinement patches.
  cfg%xmin=0.0_dp; cfg%xmax=20.0_dp
  cfg%ymin=0.0_dp; cfg%ymax=12.0_dp
  cfg%base_nx=40; cfg%base_ny=24
  cfg%refinement_ratio=2
  cfg%auto_balance=.TRUE.

  ! First level-1 region and its nested level-2 patch.
  regions(1)%level=1
  regions(1)%xmin=2.0_dp; regions(1)%xmax=7.0_dp
  regions(1)%ymin=2.0_dp; regions(1)%ymax=8.0_dp

  regions(2)%level=2
  regions(2)%xmin=3.0_dp; regions(2)%xmax=5.0_dp
  regions(2)%ymin=3.0_dp; regions(2)%ymax=5.0_dp

  ! Second, disjoint level-1 region and its own nested level-2 patch.
  regions(3)%level=1
  regions(3)%xmin=12.0_dp; regions(3)%xmax=17.0_dp
  regions(3)%ymin=2.0_dp; regions(3)%ymax=8.0_dp

  regions(4)%level=2
  regions(4)%xmin=13.0_dp; regions(4)%xmax=15.0_dp
  regions(4)%ymin=5.0_dp; regions(4)%ymax=7.0_dp

  CALL GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
  IF (.NOT.ok) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Multiple-region decomposition failed."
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

  CALL WriteLegacyVTK(blocks,"results/multiple_regions.vtk")
  CALL WriteTecplot(blocks,"results/multiple_regions.plt")
  CALL WriteConnectivity(blocks,interfaces,"results/multiple_regions_connectivity.txt")
  CALL WriteCellNeighbors(blocks,neighbors,"results/multiple_regions_cell_neighbors.txt")

  WRITE(*,'(A)') "Multiple separate refinement regions generated successfully."
  WRITE(*,'(A)') "Domain: [0,20] x [0,12]; base grid: 40 x 24; ratio: 2."
  WRITE(*,'(A)') "Level-1 patches: [2,7] x [2,8] and [12,17] x [2,8]."
  WRITE(*,'(A)') "Level-2 patches: [3,5] x [3,5] and [13,15] x [5,7]."
  WRITE(*,'(A,I0)') "Number of blocks: ",SIZE(blocks)
  WRITE(*,'(A,I0)') "Number of active leaf cells: ",n_global
  WRITE(*,'(A,I0)') "Number of block interfaces: ",n_interfaces
  WRITE(*,'(A,I0)') "Number of cell-face connections: ",n_connections
  WRITE(*,'(A,I0)') "Active level-0 cells: ",cells_by_level(0)
  WRITE(*,'(A,I0)') "Active level-1 cells: ",cells_by_level(1)
  WRITE(*,'(A,I0)') "Active level-2 cells: ",cells_by_level(2)
  WRITE(*,'(A)') TRIM(balance_message)
  WRITE(*,'(A)') "Geometric, 2:1 transition, and cell-neighbour validations: PASS."

END PROGRAM multiple_separate_regions_demo
