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

  CALL ValidateExpectedLayout(blocks,ok,message)
  IF (.NOT.ok) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Localized refinement-buffer validation failed."
  END IF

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
  WRITE(*,'(A)') "Localized one-base-cell buffer validation: PASS."
  WRITE(*,'(A)') "Geometric coverage validation: PASS."
  WRITE(*,'(A)') "2:1 refinement-transition validation: PASS."
  WRITE(*,'(A)') "Cell-neighbour validation: PASS."

CONTAINS

  SUBROUTINE ValidateExpectedLayout(mesh,valid,detail)
    TYPE(BlockType), INTENT(IN) :: mesh(:)
    LOGICAL, INTENT(OUT) :: valid
    CHARACTER(LEN=*), INTENT(OUT) :: detail
    INTEGER :: b,i,j,expected_level
    REAL(dp) :: x,y,tol

    tol=1.0E-10_dp
    valid=.FALSE.
    detail="Unexpected refinement level found in the embedded-patch test."

    DO b=1,SIZE(mesh)
      DO j=1,mesh(b)%ny
        DO i=1,mesh(b)%nx
          x=mesh(b)%xc(i,j)
          y=mesh(b)%yc(i,j)
          expected_level=ExpectedLevelAt(x,y,tol)
          IF (mesh(b)%level/=expected_level) THEN
            WRITE(detail,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,2(ES12.4,1X))') &
              "Unexpected level in block ",b,", cell (",i,",",j, &
              "): actual/expected levels ",mesh(b)%level,expected_level, &
              "; centre = ",x,y
            RETURN
          END IF
        END DO
      END DO
    END DO

    valid=.TRUE.
    detail="The level-1 buffer is confined to the four face-adjacent one-cell strips."
  END SUBROUTINE ValidateExpectedLayout


  PURE INTEGER FUNCTION ExpectedLevelAt(x,y,tol) RESULT(level)
    REAL(dp), INTENT(IN) :: x,y,tol

    ! The explicitly prescribed embedded level-1 patch.
    IF (x>=3.0_dp-tol .AND. x<=5.0_dp+tol .AND. &
        y>=3.0_dp-tol .AND. y<=5.0_dp+tol) THEN
      level=1

    ! One-base-cell buffer on the four faces of [2,6] x [2,6].
    ! Diagonal corner cells are deliberately excluded because the current
    ! balance closure enforces face-neighbour, not corner-neighbour, balance.
    ELSE IF ((x>=1.0_dp-tol .AND. x<2.0_dp-tol .AND. &
              y>=2.0_dp-tol .AND. y<6.0_dp-tol) .OR. &
             (x>=6.0_dp-tol .AND. x<7.0_dp-tol .AND. &
              y>=2.0_dp-tol .AND. y<6.0_dp-tol) .OR. &
             (y>=1.0_dp-tol .AND. y<2.0_dp-tol .AND. &
              x>=2.0_dp-tol .AND. x<6.0_dp-tol) .OR. &
             (y>=6.0_dp-tol .AND. y<7.0_dp-tol .AND. &
              x>=2.0_dp-tol .AND. x<6.0_dp-tol)) THEN
      level=1

    ! The remainder of the prescribed outer patch is level 2.
    ELSE IF (x>=2.0_dp-tol .AND. x<6.0_dp-tol .AND. &
             y>=2.0_dp-tol .AND. y<6.0_dp-tol) THEN
      level=2
    ELSE
      level=0
    END IF
  END FUNCTION ExpectedLevelAt

END PROGRAM embedded_coarse_patch_demo
