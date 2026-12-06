PROGRAM test_mesh_decomposition
  USE mesh_types
  USE mesh_decomposition
  USE cell_neighbors
  IMPLICIT NONE

  CALL TestExistingFiveBlockCase()
  CALL TestNestedRefinement()
  CALL TestMultipleLevelOneRegions()
  CALL TestEmbeddedCoarsePatch()
  CALL TestInvalidNesting()
  CALL TestRefinementBalanceViolation()
  CALL TestAutomaticBalancing()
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
    CALL ValidateRefinementTransitions(blocks,interfaces,ok,message)
    CALL Require(ok,"Single-level 2:1 transition validation: "//TRIM(message))
    WRITE(*,'(A)') "PASS: automatic decomposition reproduces the original five-block mesh and satisfies 2:1 balance."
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
    CALL ValidateRefinementTransitions(blocks,interfaces,ok,message)
    CALL Require(ok,"Nested 2:1 transition validation: "//TRIM(message))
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

  SUBROUTINE TestEmbeddedCoarsePatch()
    TYPE(MeshConfig) :: cfg
    TYPE(RefinementRegionType) :: regions(2)
    TYPE(BlockType), ALLOCATABLE :: blocks(:)
    TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
    TYPE(CellNeighborType), ALLOCATABLE :: neighbors(:)
    INTEGER :: n_global,n_interfaces,b,n_level0,n_level1,n_level2
    REAL(dp) :: ix,iy,tol
    LOGICAL :: ok
    CHARACTER(LEN=256) :: message

    cfg%xmin=0.0_dp; cfg%xmax=12.0_dp
    cfg%ymin=0.0_dp; cfg%ymax=8.0_dp
    cfg%base_nx=12; cfg%base_ny=8
    cfg%refinement_ratio=2

    ! A level-1 (coarser) patch is embedded inside a level-2 (finer) patch.
    regions(1)%level=2
    regions(1)%xmin=2.0_dp; regions(1)%xmax=6.0_dp
    regions(1)%ymin=2.0_dp; regions(1)%ymax=6.0_dp
    regions(2)%level=1
    regions(2)%xmin=3.0_dp; regions(2)%xmax=5.0_dp
    regions(2)%ymin=3.0_dp; regions(2)%ymax=5.0_dp

    CALL GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
    CALL Require(ok,"Embedded coarser patch decomposition: "//TRIM(message))
    CALL ValidateMesh(blocks,cfg%xmin,cfg%xmax,cfg%ymin,cfg%ymax,ok,message)
    CALL Require(ok,"Embedded coarser patch geometric validation: "//TRIM(message))

    ! No level-2 block may occupy any part of the explicitly defined
    ! level-1 embedded patch. The innermost region must override the outer.
    tol=1.0E-10_dp
    n_level0=0
    n_level1=0
    n_level2=0
    DO b=1,SIZE(blocks)
      ix=MIN(blocks(b)%xmax,regions(2)%xmax)-MAX(blocks(b)%xmin,regions(2)%xmin)
      iy=MIN(blocks(b)%ymax,regions(2)%ymax)-MAX(blocks(b)%ymin,regions(2)%ymin)
      IF (ix>tol .AND. iy>tol) THEN
        CALL Require(blocks(b)%level==1, &
          "The embedded coarse region must override the enclosing level-2 region.")
      END IF
      SELECT CASE(blocks(b)%level)
      CASE(0)
        n_level0=n_level0+blocks(b)%nx*blocks(b)%ny
      CASE(1)
        n_level1=n_level1+blocks(b)%nx*blocks(b)%ny
      CASE(2)
        n_level2=n_level2+blocks(b)%nx*blocks(b)%ny
      END SELECT
    END DO
    CALL AssignGlobalIDs(blocks,n_global)
    WRITE(*,'(A,3(I0,1X),A,I0)') "Embedded patch cells by level (0,1,2): ", &
      n_level0,n_level1,n_level2,", total: ",n_global
    CALL Require(n_level0==64,"Only the cells outside the one-cell buffer and level-2 patch should remain level 0.")
    CALL Require(n_level1==80,"Level 1 should contain 16 embedded-patch cells and 64 one-cell-buffer cells.")
    CALL Require(n_level2==192,"The level-2 region excluding the embedded patch should contain 192 cells.")
    CALL Require(n_global==336,"The rectangular embedded-patch case should contain 336 active leaf cells.")

    CALL BuildBlockConnectivity(blocks,interfaces,n_interfaces)
    CALL ValidateRefinementTransitions(blocks,interfaces,ok,message)
    CALL Require(ok,"Embedded coarse-patch 2:1 transitions: "//TRIM(message))
    CALL BuildCellNeighbors(blocks,interfaces,n_global,neighbors)
    CALL ValidateCellNeighbors(blocks,neighbors,ok,message)
    CALL Require(ok,"Embedded coarse-patch cell-neighbour validation: "//TRIM(message))

    WRITE(*,'(A,I0,A,I0,A,I0)') "PASS: one-cell 2:1 buffer around embedded coarser patch: blocks=", &
      SIZE(blocks),", active cells=",n_global,", interfaces=",n_interfaces
  END SUBROUTINE TestEmbeddedCoarsePatch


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



  SUBROUTINE TestRefinementBalanceViolation()
    TYPE(BlockType) :: blocks(2)
    TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
    INTEGER :: n_interfaces
    LOGICAL :: ok
    CHARACTER(LEN=256) :: message

    ! Two blocks share a face, but their refinement levels differ by two.
    blocks(1)%id=1
    blocks(1)%level=0
    blocks(1)%xmin=0.0_dp; blocks(1)%xmax=1.0_dp
    blocks(1)%ymin=0.0_dp; blocks(1)%ymax=1.0_dp
    blocks(1)%nx=1; blocks(1)%ny=1
    CALL GenerateBlock(blocks(1))

    blocks(2)%id=2
    blocks(2)%level=2
    blocks(2)%xmin=1.0_dp; blocks(2)%xmax=2.0_dp
    blocks(2)%ymin=0.0_dp; blocks(2)%ymax=1.0_dp
    blocks(2)%nx=4; blocks(2)%ny=4
    CALL GenerateBlock(blocks(2))

    CALL BuildBlockConnectivity(blocks,interfaces,n_interfaces)
    CALL Require(n_interfaces==1,"The deliberately unbalanced blocks must share one interface.")
    CALL ValidateRefinementTransitions(blocks,interfaces,ok,message)
    CALL Require(.NOT.ok,"A face-adjacent level-0/level-2 block pair must violate 2:1 balance.")
    CALL Require(INDEX(message,"2:1 balance violation")>0, &
                 "The balance validator should identify the offending interface.")
    WRITE(*,'(A)') "PASS: a face-adjacent refinement-level jump greater than one is rejected."
  END SUBROUTINE TestRefinementBalanceViolation



  SUBROUTINE TestAutomaticBalancing()
    TYPE(MeshConfig) :: cfg
    TYPE(RefinementRegionType) :: regions(2)
    TYPE(BlockType), ALLOCATABLE :: balanced_blocks(:),unbalanced_blocks(:)
    TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
    INTEGER :: n_balanced,n_unbalanced,n_interfaces
    LOGICAL :: ok
    CHARACTER(LEN=256) :: message

    cfg%xmin=0.0_dp; cfg%xmax=8.0_dp
    cfg%ymin=0.0_dp; cfg%ymax=8.0_dp
    cfg%base_nx=8; cfg%base_ny=8
    cfg%refinement_ratio=2

    ! The level-2 patch touches the boundary of its level-1 parent.
    ! Without buffer refinement it is directly adjacent to level 0.
    regions(1)%level=1
    regions(1)%xmin=2.0_dp; regions(1)%xmax=4.0_dp
    regions(1)%ymin=2.0_dp; regions(1)%ymax=4.0_dp
    regions(2)%level=2
    regions(2)%xmin=2.0_dp; regions(2)%xmax=3.0_dp
    regions(2)%ymin=2.0_dp; regions(2)%ymax=3.0_dp

    cfg%auto_balance=.FALSE.
    CALL GenerateBlocksFromRegions(cfg,regions,unbalanced_blocks,ok,message)
    CALL Require(ok,"Unbalanced reference decomposition should still be generated when balancing is disabled.")
    CALL BuildBlockConnectivity(unbalanced_blocks,interfaces,n_interfaces)
    CALL ValidateRefinementTransitions(unbalanced_blocks,interfaces,ok,message)
    CALL Require(.NOT.ok,"The unbalanced reference mesh should fail 2:1 validation.")
    CALL AssignGlobalIDs(unbalanced_blocks,n_unbalanced)

    cfg%auto_balance=.TRUE.
    CALL GenerateBlocksFromRegions(cfg,regions,balanced_blocks,ok,message)
    CALL Require(ok,"Automatic 2:1 balancing should generate a valid mesh: "//TRIM(message))
    CALL Require(INDEX(message,"promoted")>0,"Balancing should report that buffer tiles were promoted.")
    CALL ValidateMesh(balanced_blocks,cfg%xmin,cfg%xmax,cfg%ymin,cfg%ymax,ok,message)
    CALL Require(ok,"Automatically balanced mesh geometry: "//TRIM(message))
    CALL BuildBlockConnectivity(balanced_blocks,interfaces,n_interfaces)
    CALL ValidateRefinementTransitions(balanced_blocks,interfaces,ok,message)
    CALL Require(ok,"Automatically balanced mesh must satisfy 2:1 transitions: "//TRIM(message))
    CALL AssignGlobalIDs(balanced_blocks,n_balanced)
    CALL Require(n_balanced>n_unbalanced, &
                 "Buffer refinement should increase the number of active leaf cells.")
    WRITE(*,'(A,I0,A,I0)') "PASS: automatic 2:1 balancing: cells before=", &
      n_unbalanced,", after=",n_balanced
  END SUBROUTINE TestAutomaticBalancing


  SUBROUTINE Require(condition,message)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(LEN=*), INTENT(IN) :: message
    IF (.NOT.condition) THEN
      WRITE(*,'(A)') "TEST FAILURE: "//TRIM(message)
      ERROR STOP 1
    END IF
  END SUBROUTINE Require

END PROGRAM test_mesh_decomposition
