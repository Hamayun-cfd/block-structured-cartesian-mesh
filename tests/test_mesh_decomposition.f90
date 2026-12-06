PROGRAM test_mesh_decomposition
  USE mesh_types
  USE mesh_decomposition
  USE cell_neighbors
  IMPLICIT NONE

  CALL TestExistingFiveBlockCase()
  CALL TestNestedRefinement()
  CALL TestMultipleLevelOneRegions()
  CALL TestOverlappingRegions()
  CALL TestEmbeddedCoarsePatch()
  CALL TestInvalidNesting()
  CALL TestRefinementBalanceViolation()
  CALL TestAutomaticBalancing()
  CALL TestLevelAwareBalancing()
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

  SUBROUTINE TestOverlappingRegions()
    TYPE(MeshConfig) :: cfg
    TYPE(RefinementRegionType) :: regions(3)
    TYPE(BlockType), ALLOCATABLE :: blocks(:)
    TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
    INTEGER :: n_global,n_interfaces,b,i,j
    LOGICAL :: ok,found_same_level_overlap,found_mixed_level_overlap
    REAL(dp) :: x,y,tol
    CHARACTER(LEN=256) :: message

    cfg%xmin=0.0_dp; cfg%xmax=8.0_dp
    cfg%ymin=0.0_dp; cfg%ymax=8.0_dp
    cfg%base_nx=8; cfg%base_ny=8
    cfg%refinement_ratio=2
    cfg%auto_balance=.TRUE.

    ! Two partially overlapping level-1 regions. A level-2 patch
    ! partially overlaps both, so the local maximum level must prevail
    ! in the mixed-level intersection.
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
    CALL Require(ok,"Overlapping same-/different-level regions: "//TRIM(message))
    CALL ValidateMesh(blocks,cfg%xmin,cfg%xmax,cfg%ymin,cfg%ymax,ok,message)
    CALL Require(ok,"Overlapping-region mesh geometric validation: "//TRIM(message))
    CALL AssignGlobalIDs(blocks,n_global)
    CALL BuildBlockConnectivity(blocks,interfaces,n_interfaces)
    CALL ValidateRefinementTransitions(blocks,interfaces,ok,message)
    CALL Require(ok,"Overlapping-region 2:1 balance validation: "//TRIM(message))

    found_same_level_overlap=.FALSE.
    found_mixed_level_overlap=.FALSE.
    tol=1.0E-10_dp
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          x=blocks(b)%xc(i,j)
          y=blocks(b)%yc(i,j)
          IF (x>3.0_dp+tol .AND. x<4.0_dp-tol .AND. &
              y>3.0_dp+tol .AND. y<4.0_dp-tol) THEN
            CALL Require(blocks(b)%level==1, &
              "The overlap of the two level-1 regions must remain level 1 outside the level-2 patch.")
            found_same_level_overlap=.TRUE.
          END IF
          IF (x>4.0_dp+tol .AND. x<5.0_dp-tol .AND. &
              y>4.0_dp+tol .AND. y<5.0_dp-tol) THEN
            CALL Require(blocks(b)%level==2, &
              "The partial level-1/level-2 intersection must use level 2.")
            found_mixed_level_overlap=.TRUE.
          END IF
        END DO
      END DO
    END DO
    CALL Require(found_same_level_overlap,"No cells were found in the same-level overlap.")
    CALL Require(found_mixed_level_overlap,"No cells were found in the mixed-level overlap.")

    WRITE(*,'(A,I0,A,I0)') "PASS: overlapping regions at equal and different levels: blocks=", &
      SIZE(blocks),", active cells=",n_global
  END SUBROUTINE TestOverlappingRegions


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


  SUBROUTINE TestLevelAwareBalancing()
    TYPE(MeshConfig) :: cfg
    TYPE(RefinementRegionType) :: regions13(4),regions24(6)
    TYPE(BlockType), ALLOCATABLE :: blocks(:)
    TYPE(InterfaceType), ALLOCATABLE :: interfaces(:)
    INTEGER :: b,i,j,expected_level,n_global
    LOGICAL :: ok
    CHARACTER(LEN=256) :: message
    REAL(dp) :: x,y,tol

    tol=1.0E-10_dp
    cfg%xmin=0.0_dp; cfg%xmax=16.0_dp
    cfg%ymin=0.0_dp; cfg%ymax=16.0_dp
    cfg%base_nx=16; cfg%base_ny=16
    cfg%refinement_ratio=2
    cfg%auto_balance=.TRUE.

    ! Level-1 embedded patch inside a level-3 background. The level-2 and
    ! level-1 nested patches in the lower-left satisfy the region hierarchy;
    ! the separate level-1 island exercises level-1-cell-based promotion.
    regions13(1)%level=3
    regions13(1)%xmin=0.0_dp; regions13(1)%xmax=16.0_dp
    regions13(1)%ymin=0.0_dp; regions13(1)%ymax=16.0_dp
    regions13(2)%level=2
    regions13(2)%xmin=2.0_dp; regions13(2)%xmax=6.0_dp
    regions13(2)%ymin=2.0_dp; regions13(2)%ymax=6.0_dp
    regions13(3)%level=1
    regions13(3)%xmin=3.0_dp; regions13(3)%xmax=5.0_dp
    regions13(3)%ymin=3.0_dp; regions13(3)%ymax=5.0_dp
    regions13(4)%level=1
    regions13(4)%xmin=10.0_dp; regions13(4)%xmax=12.0_dp
    regions13(4)%ymin=10.0_dp; regions13(4)%ymax=12.0_dp

    CALL GenerateBlocksFromRegions(cfg,regions13,blocks,ok,message)
    CALL Require(ok,"Level-1/level-3 embedded-patch balancing: "//TRIM(message))
    CALL AssignGlobalIDs(blocks,n_global)
    CALL BuildBlockConnectivity(blocks,interfaces,b)
    CALL ValidateRefinementTransitions(blocks,interfaces,ok,message)
    CALL Require(ok,"Level-1/level-3 balance validation: "//TRIM(message))

    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          x=blocks(b)%xc(i,j)
          y=blocks(b)%yc(i,j)
          expected_level=ExpectedLevel13(x,y,tol)
          IF (blocks(b)%level/=expected_level) THEN
            WRITE(message,'(A,I0,A,2(ES12.4,1X),A,I0,A,I0)') &
              "Level-1/level-3 mismatch in block ",b,", centre ",x,y, &
              "; actual level ",blocks(b)%level,"; expected ",expected_level
            CALL Require(.FALSE.,TRIM(message))
          END IF
        END DO
      END DO
    END DO
    WRITE(*,'(A)') "PASS: level-aware promotion for a level-1/level-3 transition."

    ! Level-2 embedded patch inside a level-4 background. The nested
    ! level-3/2/1 patch in the lower-left satisfies the hierarchy; the
    ! separate level-2 patch exercises level-2-cell-based promotion.
    regions24(1)%level=4
    regions24(1)%xmin=0.0_dp; regions24(1)%xmax=16.0_dp
    regions24(1)%ymin=0.0_dp; regions24(1)%ymax=16.0_dp
    regions24(2)%level=3
    regions24(2)%xmin=1.0_dp; regions24(2)%xmax=7.0_dp
    regions24(2)%ymin=1.0_dp; regions24(2)%ymax=7.0_dp
    regions24(3)%level=2
    regions24(3)%xmin=2.0_dp; regions24(3)%xmax=6.0_dp
    regions24(3)%ymin=2.0_dp; regions24(3)%ymax=6.0_dp
    regions24(4)%level=1
    regions24(4)%xmin=3.0_dp; regions24(4)%xmax=5.0_dp
    regions24(4)%ymin=3.0_dp; regions24(4)%ymax=5.0_dp
    regions24(5)%level=2
    regions24(5)%xmin=9.0_dp; regions24(5)%xmax=13.0_dp
    regions24(5)%ymin=9.0_dp; regions24(5)%ymax=13.0_dp
    regions24(6)%level=1
    regions24(6)%xmin=10.0_dp; regions24(6)%xmax=12.0_dp
    regions24(6)%ymin=10.0_dp; regions24(6)%ymax=12.0_dp

    CALL GenerateBlocksFromRegions(cfg,regions24,blocks,ok,message)
    IF (.NOT.ok) THEN
      WRITE(*,'(A)') "LEVEL-2/LEVEL-4 GENERATOR FAILURE: "//TRIM(message)
      ERROR STOP 1
    END IF
    IF (.NOT.ALLOCATED(blocks)) THEN
      WRITE(*,'(A)') "LEVEL-2/LEVEL-4 GENERATOR RETURNED OK BUT BLOCK ARRAY IS NOT ALLOCATED."
      ERROR STOP 1
    END IF
    CALL Require(SIZE(blocks)>0,"Level-2/level-4 generator returned an empty block array.")
    DO b=1,SIZE(blocks)
      CALL Require(ALLOCATED(blocks(b)%active), &
        "Generated level-2/level-4 block has no active-cell array.")
      CALL Require(ALLOCATED(blocks(b)%global_id), &
        "Generated level-2/level-4 block has no global-ID array.")
      CALL Require(SIZE(blocks(b)%active,1)==blocks(b)%nx .AND. &
                   SIZE(blocks(b)%active,2)==blocks(b)%ny, &
        "Generated level-2/level-4 block dimensions do not match its active-cell array.")
    END DO
    CALL AssignGlobalIDs(blocks,n_global)
    CALL BuildBlockConnectivity(blocks,interfaces,b)
    CALL ValidateRefinementTransitions(blocks,interfaces,ok,message)
    CALL Require(ok,"Level-2/level-4 balance validation: "//TRIM(message))

    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          x=blocks(b)%xc(i,j)
          y=blocks(b)%yc(i,j)
          expected_level=ExpectedLevel24(x,y,tol)
          IF (blocks(b)%level/=expected_level) THEN
            WRITE(message,'(A,I0,A,2(ES12.4,1X),A,I0,A,I0)') &
              "Level-2/level-4 mismatch in block ",b,", centre ",x,y, &
              "; actual level ",blocks(b)%level,"; expected ",expected_level
            CALL Require(.FALSE.,TRIM(message))
          END IF
        END DO
      END DO
    END DO
    WRITE(*,'(A)') "PASS: level-aware promotion for a level-2/level-4 transition."
  END SUBROUTINE TestLevelAwareBalancing


  PURE INTEGER FUNCTION ExpectedLevel13(x,y,tol) RESULT(level)
    REAL(dp), INTENT(IN) :: x,y,tol
    ! The coarse side of a level-1/level-3 jump is promoted. Therefore the
    ! one-cell level-2 buffer lies inside the embedded level-1 patch.
    IF (x>=10.5_dp-tol .AND. x<11.5_dp-tol .AND. &
        y>=10.5_dp-tol .AND. y<11.5_dp-tol) THEN
      level=1
    ELSE IF (x>=10.0_dp-tol .AND. x<12.0_dp-tol .AND. &
             y>=10.0_dp-tol .AND. y<12.0_dp-tol) THEN
      level=2
    ELSE IF (x>=3.0_dp-tol .AND. x<5.0_dp-tol .AND. &
             y>=3.0_dp-tol .AND. y<5.0_dp-tol) THEN
      level=1
    ELSE IF (x>=2.0_dp-tol .AND. x<6.0_dp-tol .AND. &
             y>=2.0_dp-tol .AND. y<6.0_dp-tol) THEN
      level=2
    ELSE
      level=3
    END IF
  END FUNCTION ExpectedLevel13


  PURE INTEGER FUNCTION ExpectedLevel24(x,y,tol) RESULT(level)
    REAL(dp), INTENT(IN) :: x,y,tol
    IF (x>=10.0_dp-tol .AND. x<12.0_dp-tol .AND. &
        y>=10.0_dp-tol .AND. y<12.0_dp-tol) THEN
      level=1
    ELSE IF (((x>=9.0_dp-tol .AND. x<9.25_dp-tol) .OR. &
              (x>=12.75_dp-tol .AND. x<13.0_dp-tol)) .AND. &
             y>=9.0_dp-tol .AND. y<13.0_dp-tol) THEN
      level=3
    ELSE IF (((y>=9.0_dp-tol .AND. y<9.25_dp-tol) .OR. &
              (y>=12.75_dp-tol .AND. y<13.0_dp-tol)) .AND. &
             x>=9.0_dp-tol .AND. x<13.0_dp-tol) THEN
      level=3
    ELSE IF (x>=9.0_dp-tol .AND. x<13.0_dp-tol .AND. &
             y>=9.0_dp-tol .AND. y<13.0_dp-tol) THEN
      level=2
    ELSE IF (x>=3.0_dp-tol .AND. x<5.0_dp-tol .AND. &
             y>=3.0_dp-tol .AND. y<5.0_dp-tol) THEN
      level=1
    ELSE IF (x>=2.0_dp-tol .AND. x<6.0_dp-tol .AND. &
             y>=2.0_dp-tol .AND. y<6.0_dp-tol) THEN
      level=2
    ELSE IF (x>=1.0_dp-tol .AND. x<7.0_dp-tol .AND. &
             y>=1.0_dp-tol .AND. y<7.0_dp-tol) THEN
      level=3
    ELSE
      level=4
    END IF
  END FUNCTION ExpectedLevel24


  SUBROUTINE Require(condition,message)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(LEN=*), INTENT(IN) :: message
    IF (.NOT.condition) THEN
      WRITE(*,'(A)') "TEST FAILURE: "//TRIM(message)
      ERROR STOP 1
    END IF
  END SUBROUTINE Require

END PROGRAM test_mesh_decomposition
