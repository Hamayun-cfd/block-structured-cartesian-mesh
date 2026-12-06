PROGRAM staggered_refinement_regions_demo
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

  ! Two offset level-1 patches meet along part of a vertical face.
  ! Each patch contains a separate level-2 region.
  cfg%xmin=0.0_dp; cfg%xmax=20.0_dp
  cfg%ymin=0.0_dp; cfg%ymax=12.0_dp
  cfg%base_nx=40; cfg%base_ny=24
  cfg%refinement_ratio=2
  cfg%auto_balance=.TRUE.

  ! Lower-left level-1 region.
  regions(1)%level=1
  regions(1)%xmin=3.0_dp; regions(1)%xmax=13.0_dp
  regions(1)%ymin=3.0_dp; regions(1)%ymax=10.0_dp

  ! Its nested level-2 region.
  regions(2)%level=2
  regions(2)%xmin=4.0_dp; regions(2)%xmax=8.0_dp
  regions(2)%ymin=4.0_dp; regions(2)%ymax=8.0_dp

  ! Offset upper-right level-1 region. It shares the x=13 face
  ! with the first patch over y=[3,8], but has a different y extent.
  regions(3)%level=1
  regions(3)%xmin=13.0_dp; regions(3)%xmax=18.0_dp
  regions(3)%ymin=1.0_dp; regions(3)%ymax=8.0_dp

  ! Its nested level-2 region.
  regions(4)%level=2
  regions(4)%xmin=14.0_dp; regions(4)%xmax=17.0_dp
  regions(4)%ymin=3.0_dp; regions(4)%ymax=7.0_dp

  CALL GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
  IF (.NOT.ok) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Staggered-region decomposition failed."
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

  CALL WriteLegacyVTK(blocks,"results/staggered_regions.vtk")
  CALL WriteTecplot(blocks,"results/staggered_regions.plt")
  CALL WriteConnectivity(blocks,interfaces,"results/staggered_regions_connectivity.txt")
  CALL WriteCellNeighbors(blocks,neighbors,"results/staggered_regions_cell_neighbors.txt")

  WRITE(*,'(A)') "Staggered adjacent refinement regions generated successfully."
  WRITE(*,'(A)') "Domain: [0,20] x [0,12]; base grid: 40 x 24; ratio: 2."
  WRITE(*,'(A)') "Left level-1 patch: [3,13] x [3,10]."
  WRITE(*,'(A)') "Left level-2 patch: [4,8] x [4,8]."
  WRITE(*,'(A)') "Right level-1 patch: [13,18] x [1,8]."
  WRITE(*,'(A)') "Right level-2 patch: [14,17] x [3,7]."
  WRITE(*,'(A,I0)') "Number of blocks: ",SIZE(blocks)
  WRITE(*,'(A,I0)') "Number of active leaf cells: ",n_global
  WRITE(*,'(A,I0)') "Number of block interfaces: ",n_interfaces
  WRITE(*,'(A,I0)') "Number of cell-face connections: ",n_connections
  WRITE(*,'(A,I0)') "Active level-0 cells: ",cells_by_level(0)
  WRITE(*,'(A,I0)') "Active level-1 cells: ",cells_by_level(1)
  WRITE(*,'(A,I0)') "Active level-2 cells: ",cells_by_level(2)
  WRITE(*,'(A)') TRIM(balance_message)
  WRITE(*,'(A)') "Geometric, 2:1 transition, and cell-neighbour validations: PASS."

END PROGRAM staggered_refinement_regions_demo
