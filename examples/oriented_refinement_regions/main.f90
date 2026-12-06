PROGRAM oriented_refinement_regions_demo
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

  ! The first patch is horizontally elongated; the second is vertical.
  cfg%xmin=0.0_dp; cfg%xmax=20.0_dp
  cfg%ymin=0.0_dp; cfg%ymax=12.0_dp
  cfg%base_nx=40; cfg%base_ny=24
  cfg%refinement_ratio=2
  cfg%auto_balance=.TRUE.

  ! Horizontal level-1 region and nested level-2 patch.
  regions(1)%level=1
  regions(1)%xmin=2.0_dp; regions(1)%xmax=10.0_dp
  regions(1)%ymin=4.0_dp; regions(1)%ymax=7.0_dp

  regions(2)%level=2
  regions(2)%xmin=4.0_dp; regions(2)%xmax=8.0_dp
  regions(2)%ymin=4.5_dp; regions(2)%ymax=6.5_dp

  ! Vertical level-1 region and nested level-2 patch.
  regions(3)%level=1
  regions(3)%xmin=13.0_dp; regions(3)%xmax=16.0_dp
  regions(3)%ymin=1.0_dp; regions(3)%ymax=11.0_dp

  regions(4)%level=2
  regions(4)%xmin=13.5_dp; regions(4)%xmax=15.5_dp
  regions(4)%ymin=3.0_dp; regions(4)%ymax=9.0_dp

  CALL GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
  IF (.NOT.ok) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Oriented-region decomposition failed."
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

  CALL WriteLegacyVTK(blocks,"results/oriented_regions.vtk")
  CALL WriteTecplot(blocks,"results/oriented_regions.plt")
  CALL WriteConnectivity(blocks,interfaces,"results/oriented_regions_connectivity.txt")
  CALL WriteCellNeighbors(blocks,neighbors,"results/oriented_regions_cell_neighbors.txt")

  WRITE(*,'(A)') "Horizontal/vertical refinement-region example generated successfully."
  WRITE(*,'(A)') "Domain: [0,20] x [0,12]; base grid: 40 x 24; ratio: 2."
  WRITE(*,'(A)') "Horizontal level-1 patch: [2,10] x [4,7]."
  WRITE(*,'(A)') "Horizontal level-2 patch: [4,8] x [4.5,6.5]."
  WRITE(*,'(A)') "Vertical level-1 patch: [13,16] x [1,11]."
  WRITE(*,'(A)') "Vertical level-2 patch: [13.5,15.5] x [3,9]."
  WRITE(*,'(A,I0)') "Number of blocks: ",SIZE(blocks)
  WRITE(*,'(A,I0)') "Number of active leaf cells: ",n_global
  WRITE(*,'(A,I0)') "Number of block interfaces: ",n_interfaces
  WRITE(*,'(A,I0)') "Number of cell-face connections: ",n_connections
  WRITE(*,'(A,I0)') "Active level-0 cells: ",cells_by_level(0)
  WRITE(*,'(A,I0)') "Active level-1 cells: ",cells_by_level(1)
  WRITE(*,'(A,I0)') "Active level-2 cells: ",cells_by_level(2)
  WRITE(*,'(A)') TRIM(balance_message)
  WRITE(*,'(A)') "Geometric, 2:1 transition, and cell-neighbour validations: PASS."

END PROGRAM oriented_refinement_regions_demo
