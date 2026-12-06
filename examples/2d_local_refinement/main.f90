PROGRAM demo_2d_local_refinement
  USE mesh_types
  IMPLICIT NONE

  TYPE(BlockType), ALLOCATABLE :: blocks(:)
  TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
  INTEGER :: n_global,n_interfaces,b,q,total_connections
  LOGICAL :: valid
  CHARACTER(LEN=200) :: message

  ! Domain: [-5,10] x [-3,3].
  ! A level-1 refined patch occupies [-1,2] x [-1,1].
  ! The five blocks form a non-overlapping rectangular tiling.
  ALLOCATE(blocks(5))

  CALL SetBlock(blocks(1),1,0,-5.0_dp,10.0_dp,-3.0_dp,-1.0_dp,60,8)
  CALL SetBlock(blocks(2),2,0,-5.0_dp,10.0_dp, 1.0_dp, 3.0_dp,60,8)
  CALL SetBlock(blocks(3),3,0,-5.0_dp,-1.0_dp,-1.0_dp,1.0_dp,16,8)
  CALL SetBlock(blocks(4),4,0, 2.0_dp,10.0_dp,-1.0_dp,1.0_dp,32,8)
  CALL SetBlock(blocks(5),5,1,-1.0_dp, 2.0_dp,-1.0_dp,1.0_dp,24,16)

  DO b=1,SIZE(blocks)
    CALL GenerateBlock(blocks(b))
  END DO

  CALL ValidateMesh(blocks,-5.0_dp,10.0_dp,-3.0_dp,3.0_dp,valid,message)
  IF (.NOT.valid) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Invalid block decomposition."
  END IF

  CALL AssignGlobalIDs(blocks,n_global)
  CALL BuildBlockConnectivity(blocks,interfaces,n_interfaces)

  total_connections=0
  DO q=1,n_interfaces
    total_connections=total_connections+interfaces(q)%n_connections
  END DO
  IF (n_global/=1728 .OR. n_interfaces/=8 .OR. total_connections/=176) THEN
    ERROR STOP "Unexpected cell or interface count in the refinement example."
  END IF

  WRITE(*,'(A)') "2D block-structured Cartesian mesh"
  WRITE(*,'(A)') TRIM(message)
  WRITE(*,'(A,I0)') "Number of blocks: ",SIZE(blocks)
  WRITE(*,'(A,I0)') "Number of active cells: ",n_global
  WRITE(*,'(A,I0)') "Number of block interfaces: ",n_interfaces
  WRITE(*,'(A,I0)') "Number of face connections: ",total_connections
  DO q=1,n_interfaces
    WRITE(*,'(A,I0,A,I0,A,I0)') "Interface ",q,": blocks ", &
      interfaces(q)%block_a," and ",interfaces(q)%block_b
    WRITE(*,'(A,I0)') "  Face connections: ",interfaces(q)%n_connections
  END DO

  CALL WriteLegacyVTK(blocks,"results/mesh.vtk")
  CALL WriteTecplot(blocks,"results/mesh.plt")
  CALL WriteTecplot(blocks,"results/mesh_geometry.plt",.FALSE.)
  WRITE(*,'(A)') "VTK output: results/mesh.vtk"
  WRITE(*,'(A)') "Tecplot output with metadata: results/mesh.plt"
  WRITE(*,'(A)') "Tecplot geometry-only output: results/mesh_geometry.plt"

CONTAINS

  SUBROUTINE SetBlock(block,id,level,xmin,xmax,ymin,ymax,nx,ny)
    TYPE(BlockType), INTENT(OUT) :: block
    INTEGER, INTENT(IN) :: id,level,nx,ny
    REAL(dp), INTENT(IN) :: xmin,xmax,ymin,ymax

    block%id=id
    block%level=level
    block%xmin=xmin
    block%xmax=xmax
    block%ymin=ymin
    block%ymax=ymax
    block%nx=nx
    block%ny=ny
  END SUBROUTINE SetBlock

END PROGRAM demo_2d_local_refinement
