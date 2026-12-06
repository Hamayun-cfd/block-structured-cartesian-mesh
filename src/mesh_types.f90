MODULE mesh_types
  USE, INTRINSIC :: iso_fortran_env, ONLY: real64
  IMPLICIT NONE
  PRIVATE

  INTEGER, PARAMETER, PUBLIC :: dp = real64
  INTEGER, PARAMETER, PUBLIC :: WEST=1, EAST=2, SOUTH=3, NORTH=4

  TYPE, PUBLIC :: BlockType
    INTEGER :: id=0, level=0, nx=0, ny=0
    INTEGER :: global_start=0, global_end=0
    REAL(dp) :: xmin=0.0_dp, xmax=0.0_dp
    REAL(dp) :: ymin=0.0_dp, ymax=0.0_dp
    REAL(dp) :: dx=0.0_dp, dy=0.0_dp
    REAL(dp), ALLOCATABLE :: xc(:,:), yc(:,:)
    INTEGER, ALLOCATABLE :: global_id(:,:)
    LOGICAL, ALLOCATABLE :: active(:,:), balance_added(:,:)
  END TYPE BlockType

  TYPE, PUBLIC :: InterfaceType
    INTEGER :: block_a=0, block_b=0
    INTEGER :: face_a=0, face_b=0
    INTEGER :: n_connections=0
    INTEGER, ALLOCATABLE :: cell_a(:), cell_b(:)
    REAL(dp), ALLOCATABLE :: overlap_length(:)
  END TYPE InterfaceType

  PUBLIC :: GenerateBlock, AssignGlobalIDs, BuildBlockConnectivity
  PUBLIC :: ValidateMesh, WriteLegacyVTK, WriteTecplot, WriteConnectivity

CONTAINS

  SUBROUTINE GenerateBlock(block)
    TYPE(BlockType), INTENT(INOUT) :: block
    INTEGER :: i,j

    IF (block%nx < 1 .OR. block%ny < 1) ERROR STOP "Block dimensions must be positive."
    IF (block%xmax <= block%xmin .OR. block%ymax <= block%ymin) &
      ERROR STOP "Invalid block bounds."

    block%dx=(block%xmax-block%xmin)/REAL(block%nx,dp)
    block%dy=(block%ymax-block%ymin)/REAL(block%ny,dp)

    IF (ALLOCATED(block%xc)) DEALLOCATE(block%xc,block%yc)
    IF (ALLOCATED(block%global_id)) DEALLOCATE(block%global_id,block%active)
    IF (ALLOCATED(block%balance_added)) DEALLOCATE(block%balance_added)

    ALLOCATE(block%xc(block%nx,block%ny),block%yc(block%nx,block%ny))
    ALLOCATE(block%global_id(block%nx,block%ny),block%active(block%nx,block%ny))
    ALLOCATE(block%balance_added(block%nx,block%ny))

    DO j=1,block%ny
      DO i=1,block%nx
        block%xc(i,j)=block%xmin+(REAL(i,dp)-0.5_dp)*block%dx
        block%yc(i,j)=block%ymin+(REAL(j,dp)-0.5_dp)*block%dy
      END DO
    END DO
    block%global_id=0
    block%active=.TRUE.
    block%balance_added=.FALSE.
  END SUBROUTINE GenerateBlock

  SUBROUTINE AssignGlobalIDs(blocks,n_global)
    TYPE(BlockType), INTENT(INOUT) :: blocks(:)
    INTEGER, INTENT(OUT) :: n_global
    INTEGER :: b,i,j

    n_global=0
    DO b=1,SIZE(blocks)
      blocks(b)%global_start=n_global+1
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          IF (blocks(b)%active(i,j)) THEN
            n_global=n_global+1
            blocks(b)%global_id(i,j)=n_global
          ELSE
            blocks(b)%global_id(i,j)=0
          END IF
        END DO
      END DO
      blocks(b)%global_end=n_global
    END DO
  END SUBROUTINE AssignGlobalIDs

  SUBROUTINE BuildBlockConnectivity(blocks,interfaces,n_interfaces)
    TYPE(BlockType), INTENT(IN) :: blocks(:)
    TYPE(InterfaceType), ALLOCATABLE, INTENT(OUT) :: interfaces(:)
    INTEGER, INTENT(OUT) :: n_interfaces
    TYPE(InterfaceType), ALLOCATABLE :: work(:)
    INTEGER :: b1,b2,nmax,nc,ia,ib,na,nb
    INTEGER :: fa,fb,idx
    REAL(dp) :: tol,overlap,lo,hi,xa,xb,ya,yb

    tol=1.0E-10_dp
    nmax=SIZE(blocks)*(SIZE(blocks)-1)/2
    ALLOCATE(work(nmax))
    n_interfaces=0

    DO b1=1,SIZE(blocks)-1
      DO b2=b1+1,SIZE(blocks)
        fa=0
        fb=0
        IF (ABS(blocks(b1)%xmax-blocks(b2)%xmin)<tol) THEN
          fa=EAST; fb=WEST
        ELSE IF (ABS(blocks(b1)%xmin-blocks(b2)%xmax)<tol) THEN
          fa=WEST; fb=EAST
        ELSE IF (ABS(blocks(b1)%ymax-blocks(b2)%ymin)<tol) THEN
          fa=NORTH; fb=SOUTH
        ELSE IF (ABS(blocks(b1)%ymin-blocks(b2)%ymax)<tol) THEN
          fa=SOUTH; fb=NORTH
        END IF
        IF (fa==0) CYCLE

        ! A coincident boundary coordinate is not sufficient: the face
        ! intervals must also overlap by a positive length.
        IF (fa==EAST .OR. fa==WEST) THEN
          lo=MAX(blocks(b1)%ymin,blocks(b2)%ymin)
          hi=MIN(blocks(b1)%ymax,blocks(b2)%ymax)
        ELSE
          lo=MAX(blocks(b1)%xmin,blocks(b2)%xmin)
          hi=MIN(blocks(b1)%xmax,blocks(b2)%xmax)
        END IF
        IF (hi-lo<=tol) CYCLE

        n_interfaces=n_interfaces+1
        work(n_interfaces)%block_a=b1
        work(n_interfaces)%block_b=b2
        work(n_interfaces)%face_a=fa
        work(n_interfaces)%face_b=fb

        IF (fa==EAST .OR. fa==WEST) THEN
          na=blocks(b1)%ny
          nb=blocks(b2)%ny
        ELSE
          na=blocks(b1)%nx
          nb=blocks(b2)%nx
        END IF
        ALLOCATE(work(n_interfaces)%cell_a(na*nb))
        ALLOCATE(work(n_interfaces)%cell_b(na*nb))
        ALLOCATE(work(n_interfaces)%overlap_length(na*nb))
        nc=0

        DO ia=1,na
          DO ib=1,nb
            IF (fa==EAST .OR. fa==WEST) THEN
              ya=blocks(b1)%ymin+REAL(ia-1,dp)*blocks(b1)%dy
              yb=ya+blocks(b1)%dy
              xa=blocks(b2)%ymin+REAL(ib-1,dp)*blocks(b2)%dy
              xb=xa+blocks(b2)%dy
            ELSE
              ya=blocks(b1)%xmin+REAL(ia-1,dp)*blocks(b1)%dx
              yb=ya+blocks(b1)%dx
              xa=blocks(b2)%xmin+REAL(ib-1,dp)*blocks(b2)%dx
              xb=xa+blocks(b2)%dx
            END IF
            lo=MAX(ya,xa)
            hi=MIN(yb,xb)
            overlap=hi-lo
            IF (overlap<=tol) CYCLE

            IF (fa==EAST) THEN
              idx=blocks(b1)%nx+(ia-1)*blocks(b1)%nx
              work(n_interfaces)%cell_a(nc+1)=idx
              work(n_interfaces)%cell_b(nc+1)=1+(ib-1)*blocks(b2)%nx
            ELSE IF (fa==WEST) THEN
              idx=1+(ia-1)*blocks(b1)%nx
              work(n_interfaces)%cell_a(nc+1)=idx
              work(n_interfaces)%cell_b(nc+1)=blocks(b2)%nx+(ib-1)*blocks(b2)%nx
            ELSE IF (fa==NORTH) THEN
              work(n_interfaces)%cell_a(nc+1)=ia+(blocks(b1)%ny-1)*blocks(b1)%nx
              work(n_interfaces)%cell_b(nc+1)=ib
            ELSE
              work(n_interfaces)%cell_a(nc+1)=ia
              work(n_interfaces)%cell_b(nc+1)=ib+(blocks(b2)%ny-1)*blocks(b2)%nx
            END IF
            nc=nc+1
            work(n_interfaces)%overlap_length(nc)=overlap
          END DO
        END DO
        work(n_interfaces)%n_connections=nc
      END DO
    END DO

    ALLOCATE(interfaces(n_interfaces))
    DO idx=1,n_interfaces
      interfaces(idx)%block_a=work(idx)%block_a
      interfaces(idx)%block_b=work(idx)%block_b
      interfaces(idx)%face_a=work(idx)%face_a
      interfaces(idx)%face_b=work(idx)%face_b
      interfaces(idx)%n_connections=work(idx)%n_connections
      ALLOCATE(interfaces(idx)%cell_a(work(idx)%n_connections))
      ALLOCATE(interfaces(idx)%cell_b(work(idx)%n_connections))
      ALLOCATE(interfaces(idx)%overlap_length(work(idx)%n_connections))
      IF (work(idx)%n_connections>0) THEN
        interfaces(idx)%cell_a=work(idx)%cell_a(1:work(idx)%n_connections)
        interfaces(idx)%cell_b=work(idx)%cell_b(1:work(idx)%n_connections)
        interfaces(idx)%overlap_length=work(idx)%overlap_length(1:work(idx)%n_connections)
      END IF
    END DO
  END SUBROUTINE BuildBlockConnectivity

  SUBROUTINE WriteConnectivity(blocks,interfaces,filename)
    TYPE(BlockType), INTENT(IN) :: blocks(:)
    TYPE(InterfaceType), INTENT(IN) :: interfaces(:)
    CHARACTER(LEN=*), INTENT(IN) :: filename
    INTEGER :: unit,b,q,k,cell_a,cell_b,gid_a,gid_b,total_connections

    OPEN(NEWUNIT=unit,FILE=filename,STATUS="REPLACE",ACTION="WRITE")
    WRITE(unit,'(A)') "# BLOCK-STRUCTURED CARTESIAN MESH CONNECTIVITY"
    WRITE(unit,'(A)') "# Cell-local linear index: i + (j-1)*nx; global IDs are 1-based."
    WRITE(unit,'(A)') "# Face convention: WEST/EAST are vertical faces; SOUTH/NORTH are horizontal faces."
    WRITE(unit,'(A)') ""
    WRITE(unit,'(A)') "[BLOCKS]"
    WRITE(unit,'(A)') "# id level nx ny xmin xmax ymin ymax dx dy global_id_start global_id_end"
    DO b=1,SIZE(blocks)
      WRITE(unit,'(I0,1X,I0,1X,I0,1X,I0,1X,8(ES16.8,1X))') &
        blocks(b)%id,blocks(b)%level,blocks(b)%nx,blocks(b)%ny, &
        blocks(b)%xmin,blocks(b)%xmax,blocks(b)%ymin,blocks(b)%ymax, &
        blocks(b)%dx,blocks(b)%dy, &
        REAL(blocks(b)%global_start,dp),REAL(blocks(b)%global_end,dp)
    END DO

    total_connections=0
    DO q=1,SIZE(interfaces)
      total_connections=total_connections+interfaces(q)%n_connections
    END DO
    WRITE(unit,'(A)') ""
    WRITE(unit,'(A,I0)') "[INTERFACES] count = ",SIZE(interfaces)
    WRITE(unit,'(A,I0)') "# Total cell-face connections = ",total_connections
    WRITE(unit,'(A)') "# interface block_a face_a block_b face_b connection_count"
    DO q=1,SIZE(interfaces)
      WRITE(unit,'(I0,1X,I0,1X,A,1X,I0,1X,A,1X,I0)') q, &
        interfaces(q)%block_a,TRIM(FaceName(interfaces(q)%face_a)), &
        interfaces(q)%block_b,TRIM(FaceName(interfaces(q)%face_b)), &
        interfaces(q)%n_connections
    END DO

    WRITE(unit,'(A)') ""
    WRITE(unit,'(A)') "[CELL_FACE_CONNECTIONS]"
    WRITE(unit,'(A)') "# interface connection block_a local_cell_a global_cell_a "// &
                      "block_b local_cell_b global_cell_b overlap_length"
    DO q=1,SIZE(interfaces)
      DO k=1,interfaces(q)%n_connections
        cell_a=interfaces(q)%cell_a(k)
        cell_b=interfaces(q)%cell_b(k)
        gid_a=CellGlobalID(blocks(interfaces(q)%block_a),cell_a)
        gid_b=CellGlobalID(blocks(interfaces(q)%block_b),cell_b)
        WRITE(unit,'(I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,ES16.8)') &
          q,k,interfaces(q)%block_a,cell_a,gid_a, &
          interfaces(q)%block_b,cell_b,gid_b,interfaces(q)%overlap_length(k)
      END DO
    END DO
    CLOSE(unit)
    WRITE(*,'(A)') "Connectivity details: "//TRIM(filename)
  END SUBROUTINE WriteConnectivity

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

  PURE INTEGER FUNCTION CellGlobalID(block,local_id) RESULT(global_id)
    TYPE(BlockType), INTENT(IN) :: block
    INTEGER, INTENT(IN) :: local_id
    INTEGER :: i,j
    i=MOD(local_id-1,block%nx)+1
    j=(local_id-1)/block%nx+1
    global_id=block%global_id(i,j)
  END FUNCTION CellGlobalID

  SUBROUTINE ValidateMesh(blocks,xmin,xmax,ymin,ymax,ok,message)
    TYPE(BlockType), INTENT(IN) :: blocks(:)
    REAL(dp), INTENT(IN) :: xmin,xmax,ymin,ymax
    LOGICAL, INTENT(OUT) :: ok
    CHARACTER(LEN=*), INTENT(OUT) :: message
    INTEGER :: b1,b2
    REAL(dp) :: area,total_area,ix,iy,tol

    ok=.FALSE.
    message="Mesh validation failed."
    tol=1.0E-10_dp
    total_area=0.0_dp

    DO b1=1,SIZE(blocks)
      IF (blocks(b1)%nx<1 .OR. blocks(b1)%ny<1) THEN
        message="A block has non-positive cell counts."
        RETURN
      END IF
      IF (blocks(b1)%xmin<xmin-tol .OR. blocks(b1)%xmax>xmax+tol .OR. &
          blocks(b1)%ymin<ymin-tol .OR. blocks(b1)%ymax>ymax+tol) THEN
        message="A block lies outside the computational domain."
        RETURN
      END IF
      area=(blocks(b1)%xmax-blocks(b1)%xmin)*(blocks(b1)%ymax-blocks(b1)%ymin)
      total_area=total_area+area

      DO b2=b1+1,SIZE(blocks)
        ix=MIN(blocks(b1)%xmax,blocks(b2)%xmax)-MAX(blocks(b1)%xmin,blocks(b2)%xmin)
        iy=MIN(blocks(b1)%ymax,blocks(b2)%ymax)-MAX(blocks(b1)%ymin,blocks(b2)%ymin)
        IF (ix>tol .AND. iy>tol) THEN
          message="Active block interiors overlap."
          RETURN
        END IF
      END DO
    END DO

    area=(xmax-xmin)*(ymax-ymin)
    IF (ABS(total_area-area)>tol*MAX(1.0_dp,area)) THEN
      message="Block areas do not exactly cover the computational domain."
      RETURN
    END IF

    ok=.TRUE.
    message="Mesh geometry is valid: blocks are non-overlapping and cover the domain."
  END SUBROUTINE ValidateMesh

  SUBROUTINE WriteLegacyVTK(blocks,filename)
    TYPE(BlockType), INTENT(IN) :: blocks(:)
    CHARACTER(LEN=*), INTENT(IN) :: filename
    INTEGER :: b,i,j,unit,ncells,offset,p1,p2,p3,p4
    INTEGER :: total_points,total_cells,gid

    total_points=0
    total_cells=0
    DO b=1,SIZE(blocks)
      total_points=total_points+(blocks(b)%nx+1)*(blocks(b)%ny+1)
      total_cells=total_cells+blocks(b)%nx*blocks(b)%ny
    END DO

    OPEN(NEWUNIT=unit,FILE=filename,STATUS="REPLACE",ACTION="WRITE")
    WRITE(unit,'(A)') "# vtk DataFile Version 3.0"
    WRITE(unit,'(A)') "Block-structured Cartesian mesh"
    WRITE(unit,'(A)') "ASCII"
    WRITE(unit,'(A)') "DATASET UNSTRUCTURED_GRID"
    WRITE(unit,'(A,I0,A)') "POINTS ",total_points," double"

    offset=0
    DO b=1,SIZE(blocks)
      DO j=0,blocks(b)%ny
        DO i=0,blocks(b)%nx
          WRITE(unit,'(3(ES24.16,1X))') blocks(b)%xmin+REAL(i,dp)*blocks(b)%dx, &
            blocks(b)%ymin+REAL(j,dp)*blocks(b)%dy,0.0_dp
        END DO
      END DO
      offset=offset+(blocks(b)%nx+1)*(blocks(b)%ny+1)
    END DO

    WRITE(unit,'(A,I0,1X,I0)') "CELLS ",total_cells,5*total_cells
    offset=0
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          p1=offset+(j-1)*(blocks(b)%nx+1)+i-1
          p2=p1+1
          p4=offset+j*(blocks(b)%nx+1)+i-1
          p3=p4+1
          WRITE(unit,'(5(I0,1X))') 4,p1,p2,p3,p4
        END DO
      END DO
      offset=offset+(blocks(b)%nx+1)*(blocks(b)%ny+1)
    END DO

    WRITE(unit,'(A,I0)') "CELL_TYPES ",total_cells
    DO gid=1,total_cells
      WRITE(unit,'(I0)') 9
    END DO

    WRITE(unit,'(A,I0)') "CELL_DATA ",total_cells
    WRITE(unit,'(A)') "SCALARS block_id int 1"
    WRITE(unit,'(A)') "LOOKUP_TABLE default"
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          WRITE(unit,'(I0)') blocks(b)%id
        END DO
      END DO
    END DO
    WRITE(unit,'(A)') "SCALARS refinement_level int 1"
    WRITE(unit,'(A)') "LOOKUP_TABLE default"
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          WRITE(unit,'(I0)') blocks(b)%level
        END DO
      END DO
    END DO
    WRITE(unit,'(A)') "SCALARS global_cell_id int 1"
    WRITE(unit,'(A)') "LOOKUP_TABLE default"
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          WRITE(unit,'(I0)') blocks(b)%global_id(i,j)
        END DO
      END DO
    END DO
    CLOSE(unit)
  END SUBROUTINE WriteLegacyVTK


  SUBROUTINE WriteTecplot(blocks,filename,include_metadata)
    TYPE(BlockType), INTENT(IN) :: blocks(:)
    CHARACTER(LEN=*), INTENT(IN) :: filename
    LOGICAL, INTENT(IN), OPTIONAL :: include_metadata
    LOGICAL :: write_metadata
    INTEGER, ALLOCATABLE :: node_offset(:),raw_id(:),global_node_id(:)
    REAL(dp), ALLOCATABLE :: xraw(:),yraw(:),xnode(:),ynode(:)
    INTEGER :: b,i,j,k,unit,ios,nraw,nnode,nelement,offset
    INTEGER :: n1,n2,n3,n4,cell_count
    REAL(dp) :: scale,tol

    write_metadata=.TRUE.
    IF (PRESENT(include_metadata)) write_metadata=include_metadata

    ! Count all block-grid vertices and active cells.
    nraw=0
    nelement=0
    DO b=1,SIZE(blocks)
      nraw=nraw+(blocks(b)%nx+1)*(blocks(b)%ny+1)
      nelement=nelement+COUNT(blocks(b)%active)
    END DO

    ALLOCATE(node_offset(SIZE(blocks)))
    ALLOCATE(xraw(nraw),yraw(nraw),raw_id(nraw))
    ALLOCATE(global_node_id(nraw),xnode(nraw),ynode(nraw))

    ! Store every block vertex in one temporary list. raw_id retains the
    ! correspondence with its original block-local node position.
    offset=0
    scale=1.0_dp
    DO b=1,SIZE(blocks)
      node_offset(b)=offset
      scale=MAX(scale,ABS(blocks(b)%xmin),ABS(blocks(b)%xmax), &
                      ABS(blocks(b)%ymin),ABS(blocks(b)%ymax))
      DO j=0,blocks(b)%ny
        DO i=0,blocks(b)%nx
          k=offset+j*(blocks(b)%nx+1)+i+1
          xraw(k)=blocks(b)%xmin+REAL(i,dp)*blocks(b)%dx
          yraw(k)=blocks(b)%ymin+REAL(j,dp)*blocks(b)%dy
          raw_id(k)=k
        END DO
      END DO
      offset=offset+(blocks(b)%nx+1)*(blocks(b)%ny+1)
    END DO

    ! Sort vertices geometrically, then merge coincident block-boundary nodes.
    CALL SortNodeRecords(xraw,yraw,raw_id,1,nraw)
    tol=1.0E-10_dp*scale
    nnode=0
    DO k=1,nraw
      IF (nnode==0) THEN
        nnode=1
        xnode(nnode)=xraw(k)
        ynode(nnode)=yraw(k)
      ELSE IF (ABS(xraw(k)-xnode(nnode))>tol .OR. &
               ABS(yraw(k)-ynode(nnode))>tol) THEN
        nnode=nnode+1
        xnode(nnode)=xraw(k)
        ynode(nnode)=yraw(k)
      END IF
      global_node_id(raw_id(k))=nnode
    END DO

    OPEN(NEWUNIT=unit,FILE=filename,STATUS="REPLACE",ACTION="WRITE",IOSTAT=ios)
    IF (ios/=0) ERROR STOP "Unable to open Tecplot output file."

    IF (write_metadata) THEN
      WRITE(unit,'(A)') 'TITLE = "Unified unstructured Cartesian mesh with metadata"'
      WRITE(unit,'(A)') 'VARIABLES = "X" "Y" "Block_ID" "Refinement_Level" "Global_Cell_ID" "Balance_Added"'
      WRITE(unit,'(A,I0,A,I0,A)') 'ZONE T="Unified_Mesh", N=',nnode, &
        ', E=',nelement, &
        ', DATAPACKING=BLOCK, ZONETYPE=FEQUADRILATERAL, '// &
        'VARLOCATION=([3-6]=CELLCENTERED)'
    ELSE
      WRITE(unit,'(A)') 'TITLE = "Unified unstructured Cartesian mesh geometry"'
      WRITE(unit,'(A)') 'VARIABLES = "X" "Y"'
      WRITE(unit,'(A,I0,A,I0,A)') 'ZONE T="Unified_Mesh", N=',nnode, &
        ', E=',nelement, &
        ', DATAPACKING=BLOCK, ZONETYPE=FEQUADRILATERAL'
    END IF

    ! Nodal X and Y coordinates.
    DO k=1,nnode
      WRITE(unit,'(ES24.16)') xnode(k)
    END DO
    DO k=1,nnode
      WRITE(unit,'(ES24.16)') ynode(k)
    END DO

    IF (write_metadata) THEN
    ! Cell-centred block identifiers.
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          IF (blocks(b)%active(i,j)) WRITE(unit,'(I0)') blocks(b)%id
        END DO
      END DO
    END DO

    ! Cell-centred refinement levels.
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          IF (blocks(b)%active(i,j)) WRITE(unit,'(I0)') blocks(b)%level
        END DO
      END DO
    END DO

    ! Cell-centred global cell identifiers.
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          IF (blocks(b)%active(i,j)) WRITE(unit,'(I0)') blocks(b)%global_id(i,j)
        END DO
      END DO
    END DO

    ! Cell-centred flag for cells introduced by automatic 2:1 balancing.
    DO b=1,SIZE(blocks)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          IF (blocks(b)%active(i,j)) WRITE(unit,'(I0)') MERGE(1,0,blocks(b)%balance_added(i,j))
        END DO
      END DO
    END DO

    END IF

    ! One global connectivity table; Tecplot node numbering is 1-based.
    cell_count=0
    DO b=1,SIZE(blocks)
      offset=node_offset(b)
      DO j=1,blocks(b)%ny
        DO i=1,blocks(b)%nx
          IF (.NOT.blocks(b)%active(i,j)) CYCLE
          n1=offset+(j-1)*(blocks(b)%nx+1)+i
          n2=n1+1
          n4=offset+j*(blocks(b)%nx+1)+i
          n3=n4+1
          WRITE(unit,'(4(I0,1X))') global_node_id(n1),global_node_id(n2), &
                                   global_node_id(n3),global_node_id(n4)
          cell_count=cell_count+1
        END DO
      END DO
    END DO

    CLOSE(unit)
    IF (write_metadata) THEN
      WRITE(*,'(A,I0,A,I0)') "Unified Tecplot mesh with metadata: ",nnode, &
        " nodes and ",cell_count
    ELSE
      WRITE(*,'(A,I0,A,I0)') "Unified Tecplot geometry mesh: ",nnode, &
        " nodes and ",cell_count
    END IF
  END SUBROUTINE WriteTecplot

  RECURSIVE SUBROUTINE SortNodeRecords(x,y,raw_id,left,right)
    REAL(dp), INTENT(INOUT) :: x(:),y(:)
    INTEGER, INTENT(INOUT) :: raw_id(:)
    INTEGER, INTENT(IN) :: left,right
    INTEGER :: i,j,tmp_id
    REAL(dp) :: pivot_x,pivot_y,tmp

    IF (left>=right) RETURN
    i=left
    j=right
    pivot_x=x((left+right)/2)
    pivot_y=y((left+right)/2)

    DO
      DO WHILE (NodeLess(x(i),y(i),pivot_x,pivot_y))
        i=i+1
      END DO
      DO WHILE (NodeLess(pivot_x,pivot_y,x(j),y(j)))
        j=j-1
      END DO
      IF (i>j) EXIT

      tmp=x(i); x(i)=x(j); x(j)=tmp
      tmp=y(i); y(i)=y(j); y(j)=tmp
      tmp_id=raw_id(i); raw_id(i)=raw_id(j); raw_id(j)=tmp_id
      i=i+1
      j=j-1
      IF (i>j) EXIT
    END DO

    IF (left<j) CALL SortNodeRecords(x,y,raw_id,left,j)
    IF (i<right) CALL SortNodeRecords(x,y,raw_id,i,right)
  END SUBROUTINE SortNodeRecords

  PURE LOGICAL FUNCTION NodeLess(ax,ay,bx,by)
    REAL(dp), INTENT(IN) :: ax,ay,bx,by

    IF (ax<bx) THEN
      NodeLess=.TRUE.
    ELSE IF (ax>bx) THEN
      NodeLess=.FALSE.
    ELSE
      NodeLess=ay<by
    END IF
  END FUNCTION NodeLess

END MODULE mesh_types
