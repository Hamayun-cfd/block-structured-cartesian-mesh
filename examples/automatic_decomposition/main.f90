PROGRAM automatic_decomposition_demo
  USE mesh_types
  USE mesh_decomposition
  USE cell_neighbors
  IMPLICIT NONE

  TYPE(MeshConfig) :: cfg
  TYPE(RefinementRegionType) :: regions(2)
  TYPE(BlockType), ALLOCATABLE :: blocks(:)
  TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
  TYPE(CellNeighborType), ALLOCATABLE :: neighbors(:)
  INTEGER :: n_global,n_interfaces,n_connections,q
  LOGICAL :: ok
  CHARACTER(LEN=256) :: message,balance_message

  ! Domain and base Cartesian mesh.
  cfg%xmin=-5.0_dp; cfg%xmax=10.0_dp
  cfg%ymin=-3.0_dp; cfg%ymax=3.0_dp
  cfg%base_nx=60; cfg%base_ny=24
  cfg%refinement_ratio=2

  ! Level-1 patch.
  regions(1)%level=1
  regions(1)%xmin=-1.0_dp; regions(1)%xmax=2.0_dp
  regions(1)%ymin=-1.0_dp; regions(1)%ymax=1.0_dp

  ! Nested level-2 patch. Its bounds align with the level-1 grid.
  regions(2)%level=2
  regions(2)%xmin=-0.5_dp; regions(2)%xmax=1.5_dp
  regions(2)%ymin=-0.5_dp; regions(2)%ymax=0.5_dp

  CALL GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
  IF (.NOT.ok) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Automatic block decomposition failed."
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

  CALL WriteLegacyVTK(blocks,"results/automatic_mesh.vtk")
  CALL WriteTecplot(blocks,"results/automatic_mesh.plt")
  CALL WriteConnectivity(blocks,interfaces,"results/automatic_mesh_connectivity.txt")
  CALL WriteCellNeighbors(blocks,neighbors,"results/automatic_mesh_cell_neighbors.txt")

  WRITE(*,'(A)') "Automatic nested-refinement mesh generated successfully."
  WRITE(*,'(A,I0)') "Number of blocks: ",SIZE(blocks)
  WRITE(*,'(A,I0)') "Number of active leaf cells: ",n_global
  WRITE(*,'(A,I0)') "Number of block interfaces: ",n_interfaces
  WRITE(*,'(A,I0)') "Number of cell-face connections: ",n_connections
  WRITE(*,'(A)') "Refinement levels present: 0, 1, and 2."
  WRITE(*,'(A)') TRIM(balance_message)
  WRITE(*,'(A)') "2:1 refinement-transition validation: PASS."

END PROGRAM automatic_decomposition_demo
