PROGRAM test_mesh_decomposition
  USE mesh_types
  USE mesh_decomposition
  USE cell_neighbors
  IMPLICIT NONE

  CALL TestExistingFiveBlockCase()
  CALL TestNestedRefinement()
  CALL TestMultipleLevelOneRegions()
  CALL TestInvalidNesting()
  WRITE(*,'(A)') "All automatic mesh-decomposition tests passed."

CONTAINS

  SUBROUTINE TestExistingFiveBlockCase()
    TYPE(MeshConfig) :: cfg
    TYPE(RefinementRegionType) :: regions(1)
    TYPE(BlockType), ALLOCATABLE :: blocks(:)
    TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
    INTEGER :: n_global,n_interfaces,n_connections,q
    LOGICAL :: ok
    CHARACTER(LEN=256) :: message

    cfg%xmin=-5.0_dp; cfg%xmax=10.0_dp
    cfg%ymin=-3.0_dp; cfg%ymax=3.0_dp
    cfg%base_nx=60; cfg%base_ny=24
    cfg%refinement_ratio=2
    regions(1)%level=1
    regions(1)%xmin=-1.0_dp; regions(1)%xmax=2.0_dp
    regions(1)%ymin=-1.0_dp; regions(1)%ymax=1.0_dp

    CALL GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
    CALL Require(ok,"Single-region automatic decomposition: "//TRIM(message))
    CALL Require(SIZE(blocks)==5,"The original refinement patch should produce five blocks.")

    CALL ValidateMesh(blocks,cfg%xmin,cfg%xmax,cfg%ymin,cfg%ymax,ok,message)
    CALL Require(ok,"Generated five-block mesh validation: "//TRIM(message))
    CALL AssignGlobalIDs(blocks,n_global)
    CALL BuildBlockConnectivity(blocks,interfaces,n_interfaces)
    n_connections=0
    DO q=1,n_interfaces
      n_connections=n_connections+interfaces(q)%n_connections
    END DO
    CALL Require(n_global==1728,"Expected 1,728 active cells for the full-resolution case.")
    CALL Require(n_interfaces==8,"Expected eight block interfaces for the original patch.")
    CALL Require(n_connections==176,"Expected 176 inter-block face connections.")
    WRITE(*,'(A)') "PASS: automatic decomposition reproduces the original five-block mesh."
  END SUBROUTINE TestExistingFiveBlockCase


  SUBROUTINE TestNestedRefinement()
    TYPE(MeshConfig) :: cfg
    TYPE(RefinementRegionType) :: regions(2)
    TYPE(BlockType), ALLOCATABLE :: blocks(:)
    TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
    TYPE(CellNeighborType), ALLOCATABLE :: neighbors(:)
    INTEGER :: n_global,n_interfaces,q,n_connections
    LOGICAL :: ok
    CHARACTER(LEN=256) :: message

    cfg%xmin=0.0_dp; cfg%xmax=8.0_dp
    cfg%ymin=0.0_dp; cfg%ymax=8.0_dp
    cfg%base_nx=8; cfg%base_ny=8
    cfg%refinement_ratio=2
    regions(1)%level=1
    regions(1)%xmin=2.0_dp; regions(1)%xmax=6.0_dp
    regions(1)%ymin=2.0_dp; regions(1)%ymax=6.0_dp
    regions(2)%level=2
    regions(2)%xmin=3.0_dp; regions(2)%xmax=5.0_dp
    regions(2)%ymin=3.0_dp; regions(2)%ymax=5.0_dp

    CALL GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
    CALL Require(ok,"Nested level-1/level-2 decomposition: "//TRIM(message))
    CALL ValidateMesh(blocks,cfg%xmin,cfg%xmax,cfg%ymin,cfg%ymax,ok,message)
    CALL Require(ok,"Nested mesh geometric validation: "//TRIM(message))
    CALL AssignGlobalIDs(blocks,n_global)
    CALL BuildBlockConnectivity(blocks,interfaces,n_interfaces)

    n_connections=0
    DO q=1,n_interfaces
      n_connections=n_connections+interfaces(q)%n_connections
    END DO
    CALL Require(n_global==160,"Nested example should contain 160 active leaf cells.")
    CALL Require(n_interfaces>0 .AND. n_connections>0, &
                  "Nested example should produce block-face connectivity.")

    CALL BuildCellNeighbors(blocks,interfaces,n_global,neighbors)
    CALL ValidateCellNeighbors(blocks,neighbors,ok,message)
    CALL Require(ok,"Nested cell-neighbour validation: "//TRIM(message))
    WRITE(*,'(A,I0,A,I0,A,I0)') "PASS: nested refinement: blocks=",SIZE(blocks), &
      ", active cells=",n_global,", interfaces=",n_interfaces
  END SUBROUTINE TestNestedRefinement



  SUBROUTINE TestMultipleLevelOneRegions()
    TYPE(MeshConfig) :: cfg
    TYPE(RefinementRegionType) :: regions(2)
    TYPE(BlockType), ALLOCATABLE :: blocks(:)
    INTEGER :: n_global
    LOGICAL :: ok
    CHARACTER(LEN=256) :: message

    cfg%xmin=0.0_dp; cfg%xmax=10.0_dp
    cfg%ymin=0.0_dp; cfg%ymax=6.0_dp
    cfg%base_nx=10; cfg%base_ny=6
    cfg%refinement_ratio=2
    regions(1)%level=1
    regions(1)%xmin=2.0_dp; regions(1)%xmax=4.0_dp
    regions(1)%ymin=2.0_dp; regions(1)%ymax=4.0_dp
    regions(2)%level=1
    regions(2)%xmin=6.0_dp; regions(2)%xmax=8.0_dp
    regions(2)%ymin=2.0_dp; regions(2)%ymax=4.0_dp

    CALL GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
    CALL Require(ok,"Two disjoint level-1 regions: "//TRIM(message))
    CALL ValidateMesh(blocks,cfg%xmin,cfg%xmax,cfg%ymin,cfg%ymax,ok,message)
    CALL Require(ok,"Two-region mesh geometric validation: "//TRIM(message))
    CALL AssignGlobalIDs(blocks,n_global)
    CALL Require(n_global==84,"Two disjoint level-1 patches should contain 84 active cells.")
    WRITE(*,'(A,I0,A,I0)') "PASS: multiple disjoint level-1 regions: blocks=", &
      SIZE(blocks),", active cells=",n_global
  END SUBROUTINE TestMultipleLevelOneRegions

  SUBROUTINE TestInvalidNesting()
    TYPE(MeshConfig) :: cfg
    TYPE(RefinementRegionType) :: regions(2)
    TYPE(BlockType), ALLOCATABLE :: blocks(:)
    LOGICAL :: ok
    CHARACTER(LEN=256) :: message

    cfg%xmin=0.0_dp; cfg%xmax=8.0_dp
    cfg%ymin=0.0_dp; cfg%ymax=8.0_dp
    cfg%base_nx=8; cfg%base_ny=8
    cfg%refinement_ratio=2
    regions(1)%level=1
    regions(1)%xmin=2.0_dp; regions(1)%xmax=4.0_dp
    regions(1)%ymin=2.0_dp; regions(1)%ymax=4.0_dp
    regions(2)%level=2
    regions(2)%xmin=5.0_dp; regions(2)%xmax=7.0_dp
    regions(2)%ymin=5.0_dp; regions(2)%ymax=7.0_dp

    CALL GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
    CALL Require(.NOT.ok,"A level-2 region outside every level-1 region must be rejected.")
    WRITE(*,'(A)') "PASS: invalid nested refinement is rejected."
  END SUBROUTINE TestInvalidNesting


  SUBROUTINE Require(condition,message)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(LEN=*), INTENT(IN) :: message
    IF (.NOT.condition) THEN
      WRITE(*,'(A)') "TEST FAILURE: "//TRIM(message)
      ERROR STOP 1
    END IF
  END SUBROUTINE Require

END PROGRAM test_mesh_decomposition
