PROGRAM demo_2d_local_refinement
  USE mesh_types
  USE cell_neighbors
  IMPLICIT NONE

  TYPE(BlockType), ALLOCATABLE :: blocks(:),visual_blocks(:)
  TYPE(InterfaceType), ALLOCATABLE :: interfaces(:),visual_interfaces(:)
  TYPE(CellNeighborType), ALLOCATABLE :: visual_neighbors(:)
  INTEGER :: n_global,n_interfaces,b,q,total_connections
  INTEGER :: visual_n_global,visual_n_interfaces,visual_connections
  INTEGER :: directed_neighbors,fine_to_coarse,k,gid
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

  ! A compact mesh with the same five-block topology and a 2:1
  ! coarse-to-fine spacing ratio, intended for documentation and inspection.
  ALLOCATE(visual_blocks(5))
  CALL SetBlock(visual_blocks(1),1,0,-5.0_dp,10.0_dp,-3.0_dp,-1.0_dp,15,2)
  CALL SetBlock(visual_blocks(2),2,0,-5.0_dp,10.0_dp, 1.0_dp, 3.0_dp,15,2)
  CALL SetBlock(visual_blocks(3),3,0,-5.0_dp,-1.0_dp,-1.0_dp,1.0_dp,4,2)
  CALL SetBlock(visual_blocks(4),4,0, 2.0_dp,10.0_dp,-1.0_dp,1.0_dp,8,2)
  CALL SetBlock(visual_blocks(5),5,1,-1.0_dp, 2.0_dp,-1.0_dp,1.0_dp,6,4)

  DO b=1,SIZE(visual_blocks)
    CALL GenerateBlock(visual_blocks(b))
  END DO
  CALL ValidateMesh(visual_blocks,-5.0_dp,10.0_dp,-3.0_dp,3.0_dp,valid,message)
  IF (.NOT.valid) ERROR STOP "Invalid compact visualization mesh."
  CALL AssignGlobalIDs(visual_blocks,visual_n_global)
  CALL BuildBlockConnectivity(visual_blocks,visual_interfaces,visual_n_interfaces)

  visual_connections=0
  DO q=1,visual_n_interfaces
    visual_connections=visual_connections+visual_interfaces(q)%n_connections
  END DO
  IF (visual_n_global/=108 .OR. visual_n_interfaces/=8 .OR. visual_connections/=44) &
    ERROR STOP "Unexpected compact mesh cell or connectivity count."

  CALL WriteTecplot(visual_blocks,"results/visualization_mesh.plt")
  CALL WriteConnectivity(visual_blocks,visual_interfaces, &
                         "results/visualization_mesh_connectivity.txt")

  CALL BuildCellNeighbors(visual_blocks,visual_interfaces,visual_n_global,visual_neighbors)
  CALL ValidateCellNeighbors(visual_blocks,visual_neighbors,valid,message)
  IF (.NOT.valid) THEN
    WRITE(*,'(A)') TRIM(message)
    ERROR STOP "Invalid cell-neighbour map."
  END IF

  directed_neighbors=0
  fine_to_coarse=0
  DO gid=1,visual_n_global
    directed_neighbors=directed_neighbors+SIZE(visual_neighbors(gid)%west) &
      +SIZE(visual_neighbors(gid)%east)+SIZE(visual_neighbors(gid)%south) &
      +SIZE(visual_neighbors(gid)%north)
    DO k=1,SIZE(visual_neighbors(gid)%west)
      IF (visual_neighbors(gid)%west(k)%level_difference<0) fine_to_coarse=fine_to_coarse+1
    END DO
    DO k=1,SIZE(visual_neighbors(gid)%east)
      IF (visual_neighbors(gid)%east(k)%level_difference<0) fine_to_coarse=fine_to_coarse+1
    END DO
    DO k=1,SIZE(visual_neighbors(gid)%south)
      IF (visual_neighbors(gid)%south(k)%level_difference<0) fine_to_coarse=fine_to_coarse+1
    END DO
    DO k=1,SIZE(visual_neighbors(gid)%north)
      IF (visual_neighbors(gid)%north(k)%level_difference<0) fine_to_coarse=fine_to_coarse+1
    END DO
  END DO
  IF (directed_neighbors/=400) ERROR STOP "Unexpected total face-neighbour count."
  IF (fine_to_coarse/=20) ERROR STOP "Unexpected fine-to-coarse neighbour count."

  CALL WriteCellNeighbors(visual_blocks,visual_neighbors, &
                          "results/visualization_mesh_cell_neighbors.txt")
  WRITE(*,'(A,I0)') "Directed cell-neighbour records: ",directed_neighbors
  WRITE(*,'(A,I0)') "Fine-to-coarse neighbour records: ",fine_to_coarse
  WRITE(*,'(A)') TRIM(message)
  WRITE(*,'(A,I0)') "Compact visualization mesh cells: ",visual_n_global
  WRITE(*,'(A,I0)') "Compact mesh interfaces: ",visual_n_interfaces
  WRITE(*,'(A,I0)') "Compact mesh cell-face connections: ",visual_connections
  WRITE(*,'(A)') "Compact Tecplot mesh: results/visualization_mesh.plt"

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
