MODULE mesh_decomposition
  USE mesh_types, ONLY: dp, BlockType, InterfaceType, GenerateBlock, WEST, EAST, SOUTH, NORTH
  IMPLICIT NONE
  PRIVATE

  TYPE, PUBLIC :: MeshConfig
    REAL(dp) :: xmin=0.0_dp, xmax=1.0_dp
    REAL(dp) :: ymin=0.0_dp, ymax=1.0_dp
    INTEGER :: base_nx=1, base_ny=1
    INTEGER :: refinement_ratio=2
    LOGICAL :: auto_balance=.TRUE.
  END TYPE MeshConfig

  TYPE, PUBLIC :: RefinementRegionType
    INTEGER :: level=1
    REAL(dp) :: xmin=0.0_dp, xmax=0.0_dp
    REAL(dp) :: ymin=0.0_dp, ymax=0.0_dp
  END TYPE RefinementRegionType

  TYPE :: RectangleType
    REAL(dp) :: xmin=0.0_dp, xmax=0.0_dp
    REAL(dp) :: ymin=0.0_dp, ymax=0.0_dp
    INTEGER :: level=0
    LOGICAL :: active=.FALSE.
  END TYPE RectangleType

  PUBLIC :: GenerateBlocksFromRegions, ValidateRefinementTransitions

CONTAINS

  SUBROUTINE GenerateBlocksFromRegions(cfg,regions,blocks,ok,message)
    TYPE(MeshConfig), INTENT(IN) :: cfg
    TYPE(RefinementRegionType), INTENT(IN) :: regions(:)
    TYPE(BlockType), ALLOCATABLE, INTENT(OUT) :: blocks(:)
    LOGICAL, INTENT(OUT) :: ok
    CHARACTER(LEN=*), INTENT(OUT) :: message

    REAL(dp), ALLOCATABLE :: xcuts(:),ycuts(:)
    INTEGER :: nxcut,nycut,nxtile,nytile,max_rect
    INTEGER :: i,j,r,level,run_start,run_end,nrect,b,n_promoted
    REAL(dp) :: xmid,ymid,tol,dx0,dy0,dx,dy
    INTEGER, ALLOCATABLE :: tile_levels(:,:)
    TYPE(RectangleType), ALLOCATABLE :: rects(:)
    LOGICAL :: merge_found

    ok=.FALSE.
    message="Mesh decomposition failed."
    IF (cfg%base_nx<1 .OR. cfg%base_ny<1) THEN
      message="Base-grid dimensions must be positive."
      RETURN
    END IF
    IF (cfg%refinement_ratio<2) THEN
      message="The refinement ratio must be an integer greater than or equal to two."
      RETURN
    END IF
    IF (cfg%xmax<=cfg%xmin .OR. cfg%ymax<=cfg%ymin) THEN
      message="The computational domain bounds are invalid."
      RETURN
    END IF
    IF (SIZE(regions)>0) THEN
      IF (MAXVAL(regions%level)>20) THEN
        message="Refinement levels above 20 are not supported."
        RETURN
      END IF
    END IF

    dx0=(cfg%xmax-cfg%xmin)/REAL(cfg%base_nx,dp)
    dy0=(cfg%ymax-cfg%ymin)/REAL(cfg%base_ny,dp)
    tol=1.0E-10_dp*MAX(1.0_dp,ABS(cfg%xmin),ABS(cfg%xmax),ABS(cfg%ymin),ABS(cfg%ymax))

    CALL ValidateRegions(cfg,regions,dx0,dy0,tol,ok,message)
    IF (.NOT.ok) RETURN

    ! Region edges partition the domain into rectangular tiles. If regions
    ! overlap by containment, the geometrically innermost region takes
    ! precedence, regardless of whether its level is higher or lower.
    ALLOCATE(xcuts(2+2*SIZE(regions)+cfg%base_nx+1), &
             ycuts(2+2*SIZE(regions)+cfg%base_ny+1))
    xcuts(1)=cfg%xmin
    xcuts(2)=cfg%xmax
    ycuts(1)=cfg%ymin
    ycuts(2)=cfg%ymax
    nxcut=2
    nycut=2
    DO r=1,SIZE(regions)
      nxcut=nxcut+1
      xcuts(nxcut)=regions(r)%xmin
      nxcut=nxcut+1
      xcuts(nxcut)=regions(r)%xmax
      nycut=nycut+1
      ycuts(nycut)=regions(r)%ymin
      nycut=nycut+1
      ycuts(nycut)=regions(r)%ymax
    END DO

    ! Include base-cell boundaries. This ensures that a level-0 tile is
    ! partitioned into individual coarse cells before 2:1 balancing.
    DO i=0,cfg%base_nx
      nxcut=nxcut+1
      xcuts(nxcut)=cfg%xmin+REAL(i,dp)*dx0
    END DO
    DO j=0,cfg%base_ny
      nycut=nycut+1
      ycuts(nycut)=cfg%ymin+REAL(j,dp)*dy0
    END DO
    CALL SortUnique(xcuts,nxcut,tol)
    CALL SortUnique(ycuts,nycut,tol)
    CALL TrimCoordinateCuts(xcuts,nxcut)
    CALL TrimCoordinateCuts(ycuts,nycut)
    nxtile=nxcut-1
    nytile=nycut-1

    ALLOCATE(tile_levels(nxtile,nytile))
    DO j=1,nytile
      DO i=1,nxtile
        xmid=0.5_dp*(xcuts(i)+xcuts(i+1))
        ymid=0.5_dp*(ycuts(j)+ycuts(j+1))
        tile_levels(i,j)=TileLevel(xmid,ymid,regions)
      END DO
    END DO

    n_promoted=0
    IF (cfg%auto_balance) CALL BalanceTileLevels(tile_levels,xcuts,ycuts, &
      cfg%xmin,cfg%ymin,dx0,dy0,cfg%refinement_ratio,n_promoted)

    ! Balancing may insert level-specific cell boundaries into xcuts/ycuts
    ! and resize tile_levels. The original tile counts are therefore stale.
    ! Refresh them before constructing rectangles and sizing the work array;
    ! otherwise rects can be undersized and memory corruption can damage the
    ! allocatable blocks descriptor.
    nxtile=SIZE(tile_levels,1)
    nytile=SIZE(tile_levels,2)
    max_rect=nxtile*nytile
    ALLOCATE(rects(max_rect))
    nrect=0

    ! Form horizontal runs of equal refinement level, then merge matching
    ! runs vertically. This produces rectangular blocks rather than one
    ! block per atomic tile.
    DO j=1,nytile
      i=1
      DO WHILE (i<=nxtile)
        level=tile_levels(i,j)
        run_start=i
        run_end=i
        DO WHILE (run_end<nxtile)
          IF (tile_levels(run_end+1,j)/=level) EXIT
          run_end=run_end+1
        END DO

        merge_found=.FALSE.
        DO r=1,nrect
          IF (.NOT.rects(r)%active) CYCLE
          IF (rects(r)%level/=level) CYCLE
          IF (ABS(rects(r)%xmin-xcuts(run_start))>tol) CYCLE
          IF (ABS(rects(r)%xmax-xcuts(run_end+1))>tol) CYCLE
          IF (ABS(rects(r)%ymax-ycuts(j))>tol) CYCLE
          rects(r)%ymax=ycuts(j+1)
          merge_found=.TRUE.
          EXIT
        END DO
        IF (.NOT.merge_found) THEN
          nrect=nrect+1
          rects(nrect)%xmin=xcuts(run_start)
          rects(nrect)%xmax=xcuts(run_end+1)
          rects(nrect)%ymin=ycuts(j)
          rects(nrect)%ymax=ycuts(j+1)
          rects(nrect)%level=level
          rects(nrect)%active=.TRUE.
        END IF
        i=run_end+1
      END DO
    END DO

    ALLOCATE(blocks(nrect))
    DO b=1,nrect
      dx=dx0/REAL(cfg%refinement_ratio,dp)**rects(b)%level
      dy=dy0/(REAL(cfg%refinement_ratio,dp)**rects(b)%level)
      blocks(b)%id=b
      blocks(b)%level=rects(b)%level
      blocks(b)%xmin=rects(b)%xmin
      blocks(b)%xmax=rects(b)%xmax
      blocks(b)%ymin=rects(b)%ymin
      blocks(b)%ymax=rects(b)%ymax
      blocks(b)%nx=NINT((rects(b)%xmax-rects(b)%xmin)/dx)
      blocks(b)%ny=NINT((rects(b)%ymax-rects(b)%ymin)/dy)
      IF (blocks(b)%nx<1 .OR. blocks(b)%ny<1) THEN
        DEALLOCATE(blocks)
        message="A generated block has an invalid cell count."
        RETURN
      END IF
      IF (ABS(REAL(blocks(b)%nx,dp)*dx-(rects(b)%xmax-rects(b)%xmin))>tol .OR. &
          ABS(REAL(blocks(b)%ny,dp)*dy-(rects(b)%ymax-rects(b)%ymin))>tol) THEN
        DEALLOCATE(blocks)
        message="A refinement boundary is not aligned with its level grid."
        RETURN
      END IF
      CALL GenerateBlock(blocks(b))
    END DO

    ok=.TRUE.
    IF (n_promoted>0) THEN
      WRITE(message,'(A,I0,A)') "Automatic decomposition completed; 2:1 balancing promoted ", &
                                n_promoted," coarse-cell portions."
    ELSE IF (cfg%auto_balance) THEN
      message="Automatic decomposition completed; 2:1 balance already satisfied."
    ELSE
      message="Automatic block decomposition completed; automatic balancing is disabled."
    END IF
  END SUBROUTINE GenerateBlocksFromRegions




  SUBROUTINE BalanceTileLevels(levels,xcuts,ycuts,xmin,ymin,dx0,dy0,ratio,n_promoted)
    INTEGER, ALLOCATABLE, INTENT(INOUT) :: levels(:,:)
    REAL(dp), ALLOCATABLE, INTENT(INOUT) :: xcuts(:),ycuts(:)
    REAL(dp), INTENT(IN) :: xmin,ymin,dx0,dy0
    INTEGER, INTENT(IN) :: ratio
    INTEGER, INTENT(OUT) :: n_promoted
    INTEGER :: i,j,nx,ny,coarse_i,coarse_j,coarse_level,fine_level,old_i,old_j
    INTEGER, ALLOCATABLE :: initial_levels(:,:)
    REAL(dp), ALLOCATABLE :: initial_xcuts(:),initial_ycuts(:)
    LOGICAL :: changed,promoted
    REAL(dp) :: cell_area,promoted_area,xmid,ymid,sample_x,sample_y,epsilon

    nx=SIZE(levels,1)
    ny=SIZE(levels,2)
    ALLOCATE(initial_levels(nx,ny))
    initial_levels=levels
    ALLOCATE(initial_xcuts, SOURCE=xcuts)
    ALLOCATE(initial_ycuts, SOURCE=ycuts)
    n_promoted=0
    changed=.TRUE.

    ! Localized level-aware 2:1 closure. When a level jump is found, the
    ! coarse-side cell is identified using that cell's own refinement-level
    ! spacing. Its boundaries are inserted into the tile cuts before all
    ! portions of that coarse cell at the source level are promoted.
    DO WHILE (changed)
      changed=.FALSE.
      nx=SIZE(levels,1)
      ny=SIZE(levels,2)

      DO j=1,ny
        DO i=1,nx-1
          IF (ABS(levels(i,j)-levels(i+1,j))<=1) CYCLE
          IF (levels(i,j)<levels(i+1,j)) THEN
            coarse_i=i
            coarse_j=j
            coarse_level=levels(i,j)
            fine_level=levels(i+1,j)
          ELSE
            coarse_i=i+1
            coarse_j=j
            coarse_level=levels(i+1,j)
            fine_level=levels(i,j)
          END IF
          epsilon=1.0E-8_dp*dx0/REAL(ratio,dp)**coarse_level
          sample_x=0.5_dp*(xcuts(coarse_i)+xcuts(coarse_i+1))
          sample_y=0.5_dp*(ycuts(coarse_j)+ycuts(coarse_j+1))
          IF (coarse_i==i) THEN
            sample_x=xcuts(i+1)-epsilon
          ELSE
            sample_x=xcuts(i+1)+epsilon
          END IF
          CALL PromoteLevelCell(levels,xcuts,ycuts,sample_x,sample_y, &
            xmin,ymin,dx0,dy0,ratio,fine_level-1,coarse_level,promoted)
          changed=promoted
          EXIT
        END DO
        IF (changed) EXIT
      END DO
      IF (changed) CYCLE

      nx=SIZE(levels,1)
      ny=SIZE(levels,2)
      DO j=1,ny-1
        DO i=1,nx
          IF (ABS(levels(i,j)-levels(i,j+1))<=1) CYCLE
          IF (levels(i,j)<levels(i,j+1)) THEN
            coarse_i=i
            coarse_j=j
            coarse_level=levels(i,j)
            fine_level=levels(i,j+1)
          ELSE
            coarse_i=i
            coarse_j=j+1
            coarse_level=levels(i,j+1)
            fine_level=levels(i,j)
          END IF
          epsilon=1.0E-8_dp*dy0/REAL(ratio,dp)**coarse_level
          sample_x=0.5_dp*(xcuts(i)+xcuts(i+1))
          sample_y=0.5_dp*(ycuts(coarse_j)+ycuts(coarse_j+1))
          IF (coarse_j==j) THEN
            sample_y=ycuts(j+1)-epsilon
          ELSE
            sample_y=ycuts(j+1)+epsilon
          END IF
          CALL PromoteLevelCell(levels,xcuts,ycuts,sample_x,sample_y, &
            xmin,ymin,dx0,dy0,ratio,fine_level-1,coarse_level,promoted)
          changed=promoted
          EXIT
        END DO
        IF (changed) EXIT
      END DO
    END DO

    ! Report the amount of promoted area in level-0 cell equivalents.
    promoted_area=0.0_dp
    DO j=1,SIZE(levels,2)
      DO i=1,SIZE(levels,1)
        xmid=0.5_dp*(xcuts(i)+xcuts(i+1))
        ymid=0.5_dp*(ycuts(j)+ycuts(j+1))
        old_i=FindContainingInterval(initial_xcuts,xmid)
        old_j=FindContainingInterval(initial_ycuts,ymid)
        IF (levels(i,j)<=initial_levels(old_i,old_j)) CYCLE
        cell_area=(xcuts(i+1)-xcuts(i))*(ycuts(j+1)-ycuts(j))
        promoted_area=promoted_area+cell_area/(dx0*dy0)
      END DO
    END DO
    n_promoted=NINT(promoted_area)
  END SUBROUTINE BalanceTileLevels


  SUBROUTINE PromoteLevelCell(levels,xcuts,ycuts,sample_x,sample_y,xmin,ymin,dx0,dy0, &
                              ratio,target_level,source_level,changed)
    INTEGER, ALLOCATABLE, INTENT(INOUT) :: levels(:,:)
    REAL(dp), ALLOCATABLE, INTENT(INOUT) :: xcuts(:),ycuts(:)
    INTEGER, INTENT(IN) :: ratio,target_level,source_level
    REAL(dp), INTENT(IN) :: sample_x,sample_y,xmin,ymin,dx0,dy0
    LOGICAL, INTENT(OUT) :: changed
    INTEGER, ALLOCATABLE :: old_levels(:,:),new_levels(:,:)
    REAL(dp), ALLOCATABLE :: old_xcuts(:),old_ycuts(:)
    INTEGER :: i,j,old_i,old_j,nx,ny,cell_i,cell_j
    REAL(dp) :: xmid,ymid,dx_level,dy_level,xlo,xhi,ylo,yhi,tol
    LOGICAL :: cuts_changed

    changed=.FALSE.
    tol=1.0E-10_dp*MAX(1.0_dp,ABS(xmin),ABS(ymin), &
      ABS(xcuts(SIZE(xcuts))),ABS(ycuts(SIZE(ycuts))))
    dx_level=dx0/REAL(ratio,dp)**source_level
    dy_level=dy0/REAL(ratio,dp)**source_level

    cell_i=INT(FLOOR((sample_x-xmin)/dx_level))
    cell_j=INT(FLOOR((sample_y-ymin)/dy_level))
    xlo=xmin+REAL(cell_i,dp)*dx_level
    xhi=MIN(xlo+dx_level,xcuts(SIZE(xcuts)))
    ylo=ymin+REAL(cell_j,dp)*dy_level
    yhi=MIN(ylo+dy_level,ycuts(SIZE(ycuts)))

    ! Preserve the current tile labels while introducing the four boundaries
    ! of this level-specific coarse cell. Only local cuts are added.
    ALLOCATE(old_levels, SOURCE=levels)
    ALLOCATE(old_xcuts, SOURCE=xcuts)
    ALLOCATE(old_ycuts, SOURCE=ycuts)
    cuts_changed=.FALSE.
    CALL AddCoordinateCut(xcuts,xlo,tol,cuts_changed)
    CALL AddCoordinateCut(xcuts,xhi,tol,cuts_changed)
    CALL AddCoordinateCut(ycuts,ylo,tol,cuts_changed)
    CALL AddCoordinateCut(ycuts,yhi,tol,cuts_changed)

    IF (cuts_changed) THEN
      nx=SIZE(xcuts)-1
      ny=SIZE(ycuts)-1
      ALLOCATE(new_levels(nx,ny))
      DO j=1,ny
        ymid=0.5_dp*(ycuts(j)+ycuts(j+1))
        old_j=FindContainingInterval(old_ycuts,ymid)
        DO i=1,nx
          xmid=0.5_dp*(xcuts(i)+xcuts(i+1))
          old_i=FindContainingInterval(old_xcuts,xmid)
          new_levels(i,j)=old_levels(old_i,old_j)
        END DO
      END DO
      CALL MOVE_ALLOC(new_levels,levels)
    END IF

    ! Promote only the portions of this level-specific cell that currently
    ! carry the coarse source level. Finer embedded regions remain untouched.
    DO j=1,SIZE(levels,2)
      ymid=0.5_dp*(ycuts(j)+ycuts(j+1))
      IF (ymid<ylo-tol .OR. ymid>yhi+tol) CYCLE
      DO i=1,SIZE(levels,1)
        IF (levels(i,j)/=source_level) CYCLE
        xmid=0.5_dp*(xcuts(i)+xcuts(i+1))
        IF (xmid<xlo-tol .OR. xmid>xhi+tol) CYCLE
        levels(i,j)=target_level
        changed=.TRUE.
      END DO
    END DO
  END SUBROUTINE PromoteLevelCell


  SUBROUTINE AddCoordinateCut(values,value,tol,changed)
    REAL(dp), ALLOCATABLE, INTENT(INOUT) :: values(:)
    REAL(dp), INTENT(IN) :: value,tol
    LOGICAL, INTENT(INOUT) :: changed
    REAL(dp), ALLOCATABLE :: work(:),compact(:)
    INTEGER :: n,nunique

    IF (ANY(ABS(values-value)<=tol)) RETURN
    n=SIZE(values)
    ALLOCATE(work(n+1))
    work(1:n)=values
    work(n+1)=value
    nunique=n+1
    CALL SortUnique(work,nunique,tol)
    ALLOCATE(compact(nunique))
    compact=work(1:nunique)
    CALL MOVE_ALLOC(compact,values)
    changed=.TRUE.
  END SUBROUTINE AddCoordinateCut


  PURE INTEGER FUNCTION FindContainingInterval(cuts,value) RESULT(index)
    REAL(dp), INTENT(IN) :: cuts(:),value
    INTEGER :: k
    index=SIZE(cuts)-1
    DO k=1,SIZE(cuts)-1
      IF (value>=cuts(k) .AND. value<=cuts(k+1)) THEN
        index=k
        RETURN
      END IF
    END DO
  END FUNCTION FindContainingInterval


  SUBROUTINE ValidateRefinementTransitions(blocks,interfaces,ok,message)
    TYPE(BlockType), INTENT(IN) :: blocks(:)
    TYPE(InterfaceType), INTENT(IN) :: interfaces(:)
    LOGICAL, INTENT(OUT) :: ok
    CHARACTER(LEN=*), INTENT(OUT) :: message
    INTEGER :: q,ba,bb,la,lb,jump,fa,fb

    ok=.FALSE.
    message="Refinement-transition validation failed."

    DO q=1,SIZE(interfaces)
      ba=interfaces(q)%block_a
      bb=interfaces(q)%block_b
      fa=interfaces(q)%face_a
      fb=interfaces(q)%face_b

      IF (ba<1 .OR. ba>SIZE(blocks) .OR. bb<1 .OR. bb>SIZE(blocks)) THEN
        message="An interface references a block index outside the block array."
        RETURN
      END IF
      IF (ba==bb) THEN
        message="A block interface cannot connect a block to itself."
        RETURN
      END IF
      IF (interfaces(q)%n_connections<1) THEN
        message="A block interface has no cell-face connections."
        RETURN
      END IF
      IF (.NOT.AreOppositeFaces(fa,fb)) THEN
        message="A block interface does not connect opposite Cartesian faces."
        RETURN
      END IF

      la=blocks(ba)%level
      lb=blocks(bb)%level
      jump=ABS(la-lb)
      IF (jump>1) THEN
        WRITE(message,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') &
          "2:1 balance violation at interface ",q,": block ",ba, &
          " (level ",la,") is adjacent to block ",bb," (level ",lb,")."
        RETURN
      END IF
    END DO

    ok=.TRUE.
    message="Refinement transitions are valid: every face-adjacent block pair differs by at most one level."
  END SUBROUTINE ValidateRefinementTransitions


  PURE LOGICAL FUNCTION AreOppositeFaces(face_a,face_b)
    INTEGER, INTENT(IN) :: face_a,face_b
    AreOppositeFaces=(face_a==WEST .AND. face_b==EAST) .OR. &
                     (face_a==EAST .AND. face_b==WEST) .OR. &
                     (face_a==SOUTH .AND. face_b==NORTH) .OR. &
                     (face_a==NORTH .AND. face_b==SOUTH)
  END FUNCTION AreOppositeFaces

  SUBROUTINE ValidateRegions(cfg,regions,dx0,dy0,tol,ok,message)
    TYPE(MeshConfig), INTENT(IN) :: cfg
    TYPE(RefinementRegionType), INTENT(IN) :: regions(:)
    REAL(dp), INTENT(IN) :: dx0,dy0,tol
    LOGICAL, INTENT(OUT) :: ok
    CHARACTER(LEN=*), INTENT(OUT) :: message
    INTEGER :: a,b,related_count
    REAL(dp) :: spacing_x,spacing_y,ix,iy

    ok=.FALSE.
    message="Invalid refinement-region definition."
    DO a=1,SIZE(regions)
      IF (regions(a)%level<1) THEN
        message="Refinement-region levels must be greater than or equal to one."
        RETURN
      END IF
      IF (regions(a)%xmax<=regions(a)%xmin .OR. regions(a)%ymax<=regions(a)%ymin) THEN
        message="A refinement region has invalid bounds."
        RETURN
      END IF
      IF (regions(a)%xmin<cfg%xmin-tol .OR. regions(a)%xmax>cfg%xmax+tol .OR. &
          regions(a)%ymin<cfg%ymin-tol .OR. regions(a)%ymax>cfg%ymax+tol) THEN
        message="A refinement region lies outside the computational domain."
        RETURN
      END IF

      ! A level-L patch must align with level-(L-1) cell boundaries.
      spacing_x=dx0/REAL(cfg%refinement_ratio,dp)**(regions(a)%level-1)
      spacing_y=dy0/(REAL(cfg%refinement_ratio,dp)**(regions(a)%level-1))
      IF (.NOT.IsGridAligned(regions(a)%xmin,cfg%xmin,spacing_x,tol) .OR. &
          .NOT.IsGridAligned(regions(a)%xmax,cfg%xmin,spacing_x,tol) .OR. &
          .NOT.IsGridAligned(regions(a)%ymin,cfg%ymin,spacing_y,tol) .OR. &
          .NOT.IsGridAligned(regions(a)%ymax,cfg%ymin,spacing_y,tol)) THEN
        message="A refinement region must align with its immediate coarser-level grid."
        RETURN
      END IF

      related_count=0
      IF (regions(a)%level>1) THEN
        DO b=1,SIZE(regions)
          IF (regions(b)%level/=regions(a)%level-1) CYCLE
          ! A level-L region must intersect at least one level-(L-1)
          ! region with positive area. Full containment is not required:
          ! partial overlap is resolved by the local refinement precedence.
          ix=MIN(regions(a)%xmax,regions(b)%xmax)-MAX(regions(a)%xmin,regions(b)%xmin)
          iy=MIN(regions(a)%ymax,regions(b)%ymax)-MAX(regions(a)%ymin,regions(b)%ymin)
          IF (ix>tol .AND. iy>tol) related_count=related_count+1
        END DO
        IF (related_count<1) THEN
          message="Every level-L region must overlap at least one level-(L-1) region."
          RETURN
        END IF
      END IF

      ! Positive-area overlaps are permitted at equal or different levels.
      ! TileLevel resolves the local level without duplicating active cells.
    END DO
    ok=.TRUE.
    message="Refinement regions are valid and properly nested."
  END SUBROUTINE ValidateRegions


  PURE LOGICAL FUNCTION ContainsRegion(outer,inner,tol)
    TYPE(RefinementRegionType), INTENT(IN) :: outer,inner
    REAL(dp), INTENT(IN) :: tol
    ContainsRegion=inner%xmin>=outer%xmin-tol .AND. inner%xmax<=outer%xmax+tol .AND. &
                   inner%ymin>=outer%ymin-tol .AND. inner%ymax<=outer%ymax+tol
  END FUNCTION ContainsRegion


  PURE LOGICAL FUNCTION IsGridAligned(value,origin,spacing,tol)
    REAL(dp), INTENT(IN) :: value,origin,spacing,tol
    REAL(dp) :: nearest
    nearest=ANINT((value-origin)/spacing)
    IsGridAligned=ABS(value-(origin+nearest*spacing))<=tol
  END FUNCTION IsGridAligned


  PURE INTEGER FUNCTION TileLevel(x,y,regions) RESULT(level)
    REAL(dp), INTENT(IN) :: x,y
    TYPE(RefinementRegionType), INTENT(IN) :: regions(:)
    INTEGER :: r,s,best_region,max_level
    REAL(dp) :: area,best_area
    LOGICAL :: nested_candidates

    level=0
    best_area=HUGE(1.0_dp)
    best_region=0
    max_level=0
    nested_candidates=.TRUE.

    ! Determine whether all regions covering this point form a containment
    ! chain. For a nested chain, preserve the established innermost-region
    ! override (including an embedded coarser patch). If the covering regions
    ! partially overlap without containment, use the highest requested level
    ! in their intersection.
    DO r=1,SIZE(regions)
      IF (x<regions(r)%xmin .OR. x>regions(r)%xmax .OR. &
          y<regions(r)%ymin .OR. y>regions(r)%ymax) CYCLE
      max_level=MAX(max_level,regions(r)%level)
      DO s=r+1,SIZE(regions)
        IF (x<regions(s)%xmin .OR. x>regions(s)%xmax .OR. &
            y<regions(s)%ymin .OR. y>regions(s)%ymax) CYCLE
        IF (.NOT.ContainsRegion(regions(r),regions(s),0.0_dp) .AND. &
            .NOT.ContainsRegion(regions(s),regions(r),0.0_dp)) nested_candidates=.FALSE.
      END DO
      area=(regions(r)%xmax-regions(r)%xmin)*(regions(r)%ymax-regions(r)%ymin)
      IF (best_region==0) THEN
        best_area=area
        best_region=r
      ELSE IF (area<best_area) THEN
        best_area=area
        best_region=r
      ELSE IF (ABS(area-best_area)<=TINY(1.0_dp)) THEN
        IF (regions(r)%level>regions(best_region)%level) best_region=r
      END IF
    END DO

    IF (best_region==0) RETURN
    IF (nested_candidates) THEN
      level=regions(best_region)%level
    ELSE
      level=max_level
    END IF
  END FUNCTION TileLevel


  SUBROUTINE TrimCoordinateCuts(values,n)
    REAL(dp), ALLOCATABLE, INTENT(INOUT) :: values(:)
    INTEGER, INTENT(IN) :: n
    REAL(dp), ALLOCATABLE :: compact(:)
    ALLOCATE(compact(n))
    compact=values(1:n)
    CALL MOVE_ALLOC(compact,values)
  END SUBROUTINE TrimCoordinateCuts


  SUBROUTINE SortUnique(values,n,tol)
    REAL(dp), INTENT(INOUT) :: values(:)
    INTEGER, INTENT(INOUT) :: n
    REAL(dp), INTENT(IN) :: tol
    INTEGER :: i,j,k
    REAL(dp) :: value
    DO i=2,n
      value=values(i)
      j=i-1
      DO WHILE (j>=1)
        IF (values(j)<=value) EXIT
        values(j+1)=values(j)
        j=j-1
      END DO
      values(j+1)=value
    END DO
    k=1
    DO i=2,n
      IF (ABS(values(i)-values(k))>tol) THEN
        k=k+1
        values(k)=values(i)
      END IF
    END DO
    n=k
  END SUBROUTINE SortUnique

END MODULE mesh_decomposition
