MODULE cell_neighbors
  USE mesh_types, ONLY: dp, BlockType, InterfaceType, WEST, EAST, SOUTH, NORTH
  IMPLICIT NONE
  PRIVATE

  TYPE, PUBLIC :: NeighborType
    INTEGER :: global_cell_id=0
    INTEGER :: block_id=0
    INTEGER :: refinement_level=0
    INTEGER :: level_difference=0
    INTEGER :: local_cell_id=0
    INTEGER :: i=0, j=0
    REAL(dp) :: x_center=0.0_dp, y_center=0.0_dp
    REAL(dp) :: center_dx=0.0_dp, center_dy=0.0_dp
    REAL(dp) :: face_center_x=0.0_dp, face_center_y=0.0_dp
    REAL(dp) :: normal_x=0.0_dp, normal_y=0.0_dp
    REAL(dp) :: tangential_offset=0.0_dp
    REAL(dp) :: overlap_length=0.0_dp
    REAL(dp) :: face_fraction=0.0_dp
    REAL(dp) :: normal_distance=0.0_dp
  END TYPE NeighborType

  TYPE, PUBLIC :: CellNeighborType
    TYPE(NeighborType), ALLOCATABLE :: west(:)
    TYPE(NeighborType), ALLOCATABLE :: east(:)
    TYPE(NeighborType), ALLOCATABLE :: south(:)
    TYPE(NeighborType), ALLOCATABLE :: north(:)
  END TYPE CellNeighborType

  PUBLIC :: BuildCellNeighbors, ValidateCellNeighbors, WriteCellNeighbors

CONTAINS

  SUBROUTINE BuildCellNeighbors(blocks,interfaces,n_global,neighbors)
    TYPE(BlockType), INTENT(IN) :: blocks(:)
    TYPE(InterfaceType), INTENT(IN) :: interfaces(:)
    INTEGER, INTENT(IN) :: n_global
    TYPE(CellNeighborType), ALLOCATABLE, INTENT(OUT) :: neighbors(:)
    INTEGER, ALLOCATABLE :: counts(:,:),cursor(:,:)
    INTEGER :: q,k,ba,bb,la,lb,ga,gb,fa,fb,g,b,i,j,local_id

    ! Direction slots are WEST=1, EAST=2, SOUTH=3, NORTH=4.
    ALLOCATE(neighbors(n_global),counts(n_global,4),cursor(n_global,4))
    counts=0
    cursor=0

    ! First pass: count all face-sharing neighbours inside each block.
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          g=blocks(b)%global_id(i,j)
          IF (i>1) counts(g,WEST)=counts(g,WEST)+1
          IF (i<blocks(b)%nx) counts(g,EAST)=counts(g,EAST)+1
          IF (j>1) counts(g,SOUTH)=counts(g,SOUTH)+1
          IF (j<blocks(b)%ny) counts(g,NORTH)=counts(g,NORTH)+1
        END DO
      END DO
    END DO

    ! Add neighbours across block interfaces, including coarse-fine faces.
    DO q=1,SIZE(interfaces)
      ba=interfaces(q)%block_a
      bb=interfaces(q)%block_b
      fa=interfaces(q)%face_a
      fb=interfaces(q)%face_b
      DO k=1,interfaces(q)%n_connections
        la=interfaces(q)%cell_a(k)
        lb=interfaces(q)%cell_b(k)
        ga=LocalToGlobal(blocks(ba),la)
        gb=LocalToGlobal(blocks(bb),lb)
        counts(ga,fa)=counts(ga,fa)+1
        counts(gb,fb)=counts(gb,fb)+1
      END DO
    END DO

    DO g=1,n_global
      ALLOCATE(neighbors(g)%west(counts(g,WEST)))
      ALLOCATE(neighbors(g)%east(counts(g,EAST)))
      ALLOCATE(neighbors(g)%south(counts(g,SOUTH)))
      ALLOCATE(neighbors(g)%north(counts(g,NORTH)))
    END DO

    ! Second pass: populate same-block structured neighbours.
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          local_id=i+(j-1)*blocks(b)%nx
          IF (i>1) CALL StoreNeighbor(blocks,b,local_id,b,local_id-1,WEST, &
                                      blocks(b)%dy,neighbors,cursor)
          IF (i<blocks(b)%nx) CALL StoreNeighbor(blocks,b,local_id,b,local_id+1,EAST, &
                                      blocks(b)%dy,neighbors,cursor)
          IF (j>1) CALL StoreNeighbor(blocks,b,local_id,b,local_id-blocks(b)%nx,SOUTH, &
                                      blocks(b)%dx,neighbors,cursor)
          IF (j<blocks(b)%ny) CALL StoreNeighbor(blocks,b,local_id,b,local_id+blocks(b)%nx,NORTH, &
                                      blocks(b)%dx,neighbors,cursor)
        END DO
      END DO
    END DO

    ! Populate both directions of every inter-block connection.
    DO q=1,SIZE(interfaces)
      ba=interfaces(q)%block_a
      bb=interfaces(q)%block_b
      fa=interfaces(q)%face_a
      fb=interfaces(q)%face_b
      DO k=1,interfaces(q)%n_connections
        la=interfaces(q)%cell_a(k)
        lb=interfaces(q)%cell_b(k)
        CALL StoreNeighbor(blocks,ba,la,bb,lb,fa,interfaces(q)%overlap_length(k), &
                           neighbors,cursor)
        CALL StoreNeighbor(blocks,bb,lb,ba,la,fb,interfaces(q)%overlap_length(k), &
                           neighbors,cursor)
      END DO
    END DO
  END SUBROUTINE BuildCellNeighbors

  SUBROUTINE StoreNeighbor(blocks,current_block,current_local,neighbor_block,neighbor_local, &
                            face,overlap,neighbors,cursor)
    TYPE(BlockType), INTENT(IN) :: blocks(:)
    INTEGER, INTENT(IN) :: current_block,current_local,neighbor_block,neighbor_local,face
    REAL(dp), INTENT(IN) :: overlap
    TYPE(CellNeighborType), INTENT(INOUT) :: neighbors(:)
    INTEGER, INTENT(INOUT) :: cursor(:,:)
    TYPE(NeighborType) :: item
    INTEGER :: gid,ngid,i,j,ni,nj
    REAL(dp) :: xlo,xhi,ylo,yhi

    CALL CellInformation(blocks(current_block),current_local,gid,i,j)
    CALL CellInformation(blocks(neighbor_block),neighbor_local,ngid,ni,nj)
    item%global_cell_id=ngid
    item%block_id=neighbor_block
    item%refinement_level=blocks(neighbor_block)%level
    item%level_difference=blocks(neighbor_block)%level-blocks(current_block)%level
    item%local_cell_id=neighbor_local
    item%i=ni
    item%j=nj
    item%x_center=blocks(neighbor_block)%xc(ni,nj)
    item%y_center=blocks(neighbor_block)%yc(ni,nj)
    item%center_dx=item%x_center-blocks(current_block)%xc(i,j)
    item%center_dy=item%y_center-blocks(current_block)%yc(i,j)
    item%overlap_length=overlap
    item%normal_x=0.0_dp
    item%normal_y=0.0_dp

    xlo=MAX(blocks(current_block)%xmin+REAL(i-1,dp)*blocks(current_block)%dx, &
            blocks(neighbor_block)%xmin+REAL(ni-1,dp)*blocks(neighbor_block)%dx)
    xhi=MIN(blocks(current_block)%xmin+REAL(i,dp)*blocks(current_block)%dx, &
            blocks(neighbor_block)%xmin+REAL(ni,dp)*blocks(neighbor_block)%dx)
    ylo=MAX(blocks(current_block)%ymin+REAL(j-1,dp)*blocks(current_block)%dy, &
            blocks(neighbor_block)%ymin+REAL(nj-1,dp)*blocks(neighbor_block)%dy)
    yhi=MIN(blocks(current_block)%ymin+REAL(j,dp)*blocks(current_block)%dy, &
            blocks(neighbor_block)%ymin+REAL(nj,dp)*blocks(neighbor_block)%dy)

    SELECT CASE(face)
    CASE(WEST)
      item%face_fraction=overlap/blocks(current_block)%dy
      item%normal_distance=ABS(item%center_dx)
      item%face_center_x=blocks(current_block)%xmin+REAL(i-1,dp)*blocks(current_block)%dx
      item%face_center_y=0.5_dp*(ylo+yhi)
      item%normal_x=-1.0_dp
      item%tangential_offset=item%center_dy
    CASE(EAST)
      item%face_fraction=overlap/blocks(current_block)%dy
      item%normal_distance=ABS(item%center_dx)
      item%face_center_x=blocks(current_block)%xmin+REAL(i,dp)*blocks(current_block)%dx
      item%face_center_y=0.5_dp*(ylo+yhi)
      item%normal_x=1.0_dp
      item%tangential_offset=item%center_dy
    CASE(SOUTH)
      item%face_fraction=overlap/blocks(current_block)%dx
      item%normal_distance=ABS(item%center_dy)
      item%face_center_x=0.5_dp*(xlo+xhi)
      item%face_center_y=blocks(current_block)%ymin+REAL(j-1,dp)*blocks(current_block)%dy
      item%normal_y=-1.0_dp
      item%tangential_offset=item%center_dx
    CASE(NORTH)
      item%face_fraction=overlap/blocks(current_block)%dx
      item%normal_distance=ABS(item%center_dy)
      item%face_center_x=0.5_dp*(xlo+xhi)
      item%face_center_y=blocks(current_block)%ymin+REAL(j,dp)*blocks(current_block)%dy
      item%normal_y=1.0_dp
      item%tangential_offset=item%center_dx
    END SELECT

    cursor(gid,face)=cursor(gid,face)+1
    SELECT CASE(face)
    CASE(WEST)
      neighbors(gid)%west(cursor(gid,face))=item
    CASE(EAST)
      neighbors(gid)%east(cursor(gid,face))=item
    CASE(SOUTH)
      neighbors(gid)%south(cursor(gid,face))=item
    CASE(NORTH)
      neighbors(gid)%north(cursor(gid,face))=item
    END SELECT
  END SUBROUTINE StoreNeighbor

  SUBROUTINE ValidateCellNeighbors(blocks,neighbors,ok,message)
    TYPE(BlockType), INTENT(IN) :: blocks(:)
    TYPE(CellNeighborType), INTENT(IN) :: neighbors(:)
    LOGICAL, INTENT(OUT) :: ok
    CHARACTER(LEN=*), INTENT(OUT) :: message
    INTEGER :: b,g,dir,k,ngid,reverse_count,nactive
    REAL(dp) :: fraction_sum,tol

    ok=.FALSE.
    message="Cell-neighbour validation failed."
    tol=1.0E-10_dp
    nactive=0
    DO b=1,SIZE(blocks)
      nactive=nactive+COUNT(blocks(b)%active)
    END DO
    IF (nactive/=SIZE(neighbors)) THEN
      message="Neighbour array size does not match the number of active mesh cells."
      RETURN
    END IF

    ! Every directed edge must have exactly one reciprocal edge.
    DO g=1,SIZE(neighbors)
      DO dir=WEST,NORTH
        DO k=1,DirectionCount(neighbors(g),dir)
          ngid=NeighborID(neighbors(g),dir,k)
          IF (ngid<1 .OR. ngid>SIZE(neighbors)) THEN
            message="Neighbour global cell ID is outside the valid range."
            RETURN
          END IF
          reverse_count=CountReverse(neighbors(ngid),g)
          IF (reverse_count/=1) THEN
            message="A cell-neighbour connection is missing or duplicated in reverse."
            RETURN
          END IF
          IF (ABS(NeighborOverlap(neighbors(g),dir,k)-ReverseOverlap(neighbors(ngid),g))>tol) THEN
            message="Reciprocal neighbour overlap lengths do not match."
            RETURN
          END IF
        END DO
      END DO
    END DO

    ! Connected pieces must not cover more than a complete cell face.
    DO g=1,SIZE(neighbors)
      DO dir=WEST,NORTH
        fraction_sum=0.0_dp
        DO k=1,DirectionCount(neighbors(g),dir)
          fraction_sum=fraction_sum+NeighborFraction(neighbors(g),dir,k)
        END DO
        IF (fraction_sum>1.0_dp+tol) THEN
          message="Neighbour face-overlap fractions exceed one."
          RETURN
        END IF
        IF (DirectionCount(neighbors(g),dir)>0 .AND. ABS(fraction_sum-1.0_dp)>tol) THEN
          message="A connected cell face is not completely covered by its neighbours."
          RETURN
        END IF
      END DO
    END DO

    ok=.TRUE.
    message="Cell-neighbour map is reciprocal and face-overlap fractions are valid."
  END SUBROUTINE ValidateCellNeighbors

  SUBROUTINE WriteCellNeighbors(blocks,neighbors,filename)
    TYPE(BlockType), INTENT(IN) :: blocks(:)
    TYPE(CellNeighborType), INTENT(IN) :: neighbors(:)
    CHARACTER(LEN=*), INTENT(IN) :: filename
    INTEGER :: unit,b,i,j,g,dir,k,nrows
    CHARACTER(LEN=5) :: face_name

    OPEN(NEWUNIT=unit,FILE=filename,STATUS="REPLACE",ACTION="WRITE")
    WRITE(unit,'(A)') "# FACE-SHARING CELL NEIGHBOUR MAP"
    WRITE(unit,'(A)') "# One row per directed cell-face neighbour; reciprocal rows are included."
    WRITE(unit,'(A)') "# level_difference = neighbour_level - current_cell_level."
    WRITE(unit,'(A)') "# face_fraction = overlap_length / current_cell_face_length."
    WRITE(unit,'(A)') "# Includes centre displacement, face centre, outward normal, tangential offset, and normal distance."
    WRITE(unit,'(A)') "# global_id block_id level i j x_center y_center face "// &
                      "neighbor_global_id neighbor_block_id neighbor_level level_difference "// &
                      "neighbor_i neighbor_j neighbor_x neighbor_y center_dx center_dy "// &
                      "face_center_x face_center_y normal_x normal_y tangential_offset "// &
                      "overlap face_fraction normal_distance"
    nrows=0
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          g=blocks(b)%global_id(i,j)
          DO dir=WEST,NORTH
            face_name=FaceName(dir)
            IF (DirectionCount(neighbors(g),dir)==0) THEN
              WRITE(unit,'(I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,2(ES16.8,1X),A,1X,A)') &
                g,b,blocks(b)%level,i,j,blocks(b)%xc(i,j),blocks(b)%yc(i,j), &
                TRIM(face_name),"NO_NEIGHBOR"
            ELSE
              DO k=1,DirectionCount(neighbors(g),dir)
                WRITE(unit,'(5(I0,1X),2(ES16.8,1X),A,1X,6(I0,1X),12(ES16.8,1X))') &
                  g,b,blocks(b)%level,i,j,blocks(b)%xc(i,j),blocks(b)%yc(i,j),face_name, &
                  NeighborID(neighbors(g),dir,k),NeighborBlock(neighbors(g),dir,k), &
                  NeighborLevel(neighbors(g),dir,k),NeighborLevelDifference(neighbors(g),dir,k), &
                  NeighborI(neighbors(g),dir,k),NeighborJ(neighbors(g),dir,k), &
                  NeighborX(neighbors(g),dir,k),NeighborY(neighbors(g),dir,k), &
                  NeighborCenterDX(neighbors(g),dir,k),NeighborCenterDY(neighbors(g),dir,k), &
                  NeighborFaceX(neighbors(g),dir,k),NeighborFaceY(neighbors(g),dir,k), &
                  NeighborNormalX(neighbors(g),dir,k),NeighborNormalY(neighbors(g),dir,k), &
                  NeighborTangent(neighbors(g),dir,k),NeighborOverlap(neighbors(g),dir,k), &
                  NeighborFraction(neighbors(g),dir,k),NeighborDistance(neighbors(g),dir,k)
                nrows=nrows+1
              END DO
            END IF
          END DO
        END DO
      END DO
    END DO
    WRITE(unit,'(A,I0)') "# Directed neighbour records: ",nrows
    CLOSE(unit)
    WRITE(*,'(A,I0)') "Cell-neighbour report records: ",nrows
  END SUBROUTINE WriteCellNeighbors

  PURE INTEGER FUNCTION LocalToGlobal(block,local_id) RESULT(gid)
    TYPE(BlockType), INTENT(IN) :: block
    INTEGER, INTENT(IN) :: local_id
    INTEGER :: i,j
    i=MOD(local_id-1,block%nx)+1
    j=(local_id-1)/block%nx+1
    gid=block%global_id(i,j)
  END FUNCTION LocalToGlobal

  PURE SUBROUTINE CellInformation(block,local_id,gid,i,j)
    TYPE(BlockType), INTENT(IN) :: block
    INTEGER, INTENT(IN) :: local_id
    INTEGER, INTENT(OUT) :: gid,i,j
    i=MOD(local_id-1,block%nx)+1
    j=(local_id-1)/block%nx+1
    gid=block%global_id(i,j)
  END SUBROUTINE CellInformation

  PURE INTEGER FUNCTION DirectionCount(cell,face) RESULT(n)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face
    SELECT CASE(face)
    CASE(WEST)
      n=SIZE(cell%west)
    CASE(EAST)
      n=SIZE(cell%east)
    CASE(SOUTH)
      n=SIZE(cell%south)
    CASE(NORTH)
      n=SIZE(cell%north)
    CASE DEFAULT
      n=0
    END SELECT
  END FUNCTION DirectionCount

  PURE INTEGER FUNCTION NeighborID(cell,face,k) RESULT(id)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    id=n%global_cell_id
  END FUNCTION NeighborID

  PURE INTEGER FUNCTION NeighborBlock(cell,face,k) RESULT(id)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    id=n%block_id
  END FUNCTION NeighborBlock

  PURE INTEGER FUNCTION NeighborLevel(cell,face,k) RESULT(id)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    id=n%refinement_level
  END FUNCTION NeighborLevel

  PURE INTEGER FUNCTION NeighborLevelDifference(cell,face,k) RESULT(id)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    id=n%level_difference
  END FUNCTION NeighborLevelDifference

  PURE INTEGER FUNCTION NeighborI(cell,face,k) RESULT(id)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    id=n%i
  END FUNCTION NeighborI

  PURE INTEGER FUNCTION NeighborJ(cell,face,k) RESULT(id)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    id=n%j
  END FUNCTION NeighborJ

  PURE REAL(dp) FUNCTION NeighborX(cell,face,k) RESULT(x)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    x=n%x_center
  END FUNCTION NeighborX

  PURE REAL(dp) FUNCTION NeighborY(cell,face,k) RESULT(y)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    y=n%y_center
  END FUNCTION NeighborY

  PURE REAL(dp) FUNCTION NeighborCenterDX(cell,face,k) RESULT(v)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    v=n%center_dx
  END FUNCTION NeighborCenterDX

  PURE REAL(dp) FUNCTION NeighborCenterDY(cell,face,k) RESULT(v)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    v=n%center_dy
  END FUNCTION NeighborCenterDY

  PURE REAL(dp) FUNCTION NeighborFaceX(cell,face,k) RESULT(v)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    v=n%face_center_x
  END FUNCTION NeighborFaceX

  PURE REAL(dp) FUNCTION NeighborFaceY(cell,face,k) RESULT(v)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    v=n%face_center_y
  END FUNCTION NeighborFaceY

  PURE REAL(dp) FUNCTION NeighborNormalX(cell,face,k) RESULT(v)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    v=n%normal_x
  END FUNCTION NeighborNormalX

  PURE REAL(dp) FUNCTION NeighborNormalY(cell,face,k) RESULT(v)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    v=n%normal_y
  END FUNCTION NeighborNormalY

  PURE REAL(dp) FUNCTION NeighborTangent(cell,face,k) RESULT(v)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    v=n%tangential_offset
  END FUNCTION NeighborTangent

  PURE REAL(dp) FUNCTION NeighborOverlap(cell,face,k) RESULT(v)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    v=n%overlap_length
  END FUNCTION NeighborOverlap

  PURE REAL(dp) FUNCTION NeighborFraction(cell,face,k) RESULT(v)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    v=n%face_fraction
  END FUNCTION NeighborFraction

  PURE REAL(dp) FUNCTION NeighborDistance(cell,face,k) RESULT(v)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    n=GetNeighbor(cell,face,k)
    v=n%normal_distance
  END FUNCTION NeighborDistance

  PURE FUNCTION GetNeighbor(cell,face,k) RESULT(n)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: face,k
    TYPE(NeighborType) :: n
    SELECT CASE(face)
    CASE(WEST)
      n=cell%west(k)
    CASE(EAST)
      n=cell%east(k)
    CASE(SOUTH)
      n=cell%south(k)
    CASE(NORTH)
      n=cell%north(k)
    END SELECT
  END FUNCTION GetNeighbor

  PURE INTEGER FUNCTION CountReverse(cell,target_id) RESULT(n)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: target_id
    INTEGER :: d,k
    n=0
    DO d=WEST,NORTH
      DO k=1,DirectionCount(cell,d)
        IF (NeighborID(cell,d,k)==target_id) n=n+1
      END DO
    END DO
  END FUNCTION CountReverse

  PURE REAL(dp) FUNCTION ReverseOverlap(cell,target_id) RESULT(v)
    TYPE(CellNeighborType), INTENT(IN) :: cell
    INTEGER, INTENT(IN) :: target_id
    INTEGER :: d,k
    v=-1.0_dp
    DO d=WEST,NORTH
      DO k=1,DirectionCount(cell,d)
        IF (NeighborID(cell,d,k)==target_id) THEN
          v=NeighborOverlap(cell,d,k)
          RETURN
        END IF
      END DO
    END DO
  END FUNCTION ReverseOverlap

  PURE FUNCTION FaceName(face) RESULT(name)
    INTEGER, INTENT(IN) :: face
    CHARACTER(LEN=5) :: name
    SELECT CASE(face)
    CASE(WEST)
      name="WEST"
    CASE(EAST)
      name="EAST"
    CASE(SOUTH)
      name="SOUTH"
    CASE(NORTH)
      name="NORTH"
    CASE DEFAULT
      name="UNKWN"
    END SELECT
  END FUNCTION FaceName

END MODULE cell_neighbors
