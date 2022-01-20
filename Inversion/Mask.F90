MODULE MASK_MODULE
    USE PRECISION_CONTROL_MODULE
    USE ARRAYS_UTILITIES
    IMPLICIT NONE
    PRIVATE

    CHARACTER(len=*), PUBLIC,  PARAMETER :: MASK_NAME="Mask"

    TYPE PLANE_SITE
        REAL(DP) :: X=-HUGE(R_ONE), Y=-HUGE(R_ONE)
    ENDTYPE

    TYPE PLAIN_SITE_LIST_ELEM
        TYPE(PLANE_SITE) :: val
        TYPE (PLAIN_SITE_LIST_ELEM), POINTER :: next=>NULL()
    ENDTYPE

    TYPE PLANE_SITE_SET
        INTEGER :: N=0
        TYPE (PLAIN_SITE_LIST_ELEM), POINTER :: list=>NULL()
    ENDTYPE

    INTERFACE FINALIZE_MASK_FIX
        MODULE PROCEDURE FINALIZE_MASK_2D
        MODULE PROCEDURE FINALIZE_MASK_3D
    ENDINTERFACE     


    PUBLIC :: GENERATE_TRIIVAL_MASK
    PUBLIC :: GENERATE_VORONOI_MASK
    PUBLIC :: FINALIZE_MASK_FIX
CONTAINS

    SUBROUTINE GENERATE_TRIIVAL_MASK(mask)
        INTEGER, INTENT(OUT) :: mask(:,:,:)
        INTEGER :: I
        mask=RESHAPE([(I, I=1,SIZE(mask))], SHAPE(mask))
    ENDSUBROUTINE

    SUBROUTINE GENERATE_VORONOI_MASK(X, Y, dx, dy, mask, Nit)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: dx, dy
        INTEGER, INTENT(OUT) :: mask(:,:,:)
        INTEGER, INTENT(IN), OPTIONAL :: Nit
        INTEGER, ALLOCATABLE :: M(:,:)
        INTEGER :: N, I, Nx, Ny, L
        REAL(DP), ALLOCATABLE :: X1(:), Y1(:)

        N=1
        IF (PRESENT(Nit)) N=Nit
        Nx=SIZE(mask,2)
        Ny=SIZE(mask,3)
        L=SIZE(X)

#define  _N_bnd 4

        ALLOCATE(X1(L+4+_N_bnd), Y1(L+4+_N_bnd))
        X1(1:L)=X
        Y1(1:L)=Y

        X1(L+1)=R_ZERO
        X1(L+2)=R_ZERO
        X1(L+3)=Nx*dx
        X1(L+4)=Nx*dx

        Y1(L+1)=R_ZERO
        Y1(L+2)=Ny*dy
        Y1(L+3)=R_ZERO
        Y1(L+4)=Ny*dy

#if _N_bnd==4
        CALL ADD_LOC_BNDS(X, Y, 4*dx, 4*dy, X1(L+5:), Y1(L+5:))
#endif


        DO I=2, N
            CALL ADD_VIRTUAL_NODES(Nx, Ny, dx, dy, X1, Y1)
        ENDDO

        ALLOCATE(M(Nx, Ny))
        CALL GEN_VORONOI_MASK_2D(X1, Y1, dx, dy, M)

        CALL FINALIZE_MASK_FIX(M)
        CALL GENERATE_3D_MASK_BY_2D(M, mask)
    ENDSUBROUTINE


    SUBROUTINE ADD_LOC_BNDS(X, Y, ddx, ddy, X1, Y1)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: ddx, ddy
        REAL(DP), INTENT(OUT) :: X1(4), Y1(4)
        REAL(DP) :: Xmin, Xmax, Ymin, Ymax
        Xmin=MINVAL(X)-ddx
        Xmax=MAXVAL(X)+ddx

        Ymin=MINVAL(Y)-ddy
        Ymax=MAXVAL(Y)+ddy

        X1(1)=Xmin
        Y1(1)=Ymin

        X1(2)=Xmin
        Y1(2)=Ymax

        X1(3)=Xmax
        Y1(3)=Ymin

        X1(4)=Xmax
        Y1(4)=Ymax
    ENDSUBROUTINE


    SUBROUTINE GENERATE_3D_MASK_BY_2D(M, mask)
        INTEGER, INTENT(IN) :: M(:,:)
        INTEGER, INTENT(OUT) :: mask(:,:,:)
        INTEGER :: L, Iz
        L=MAXVAL(M)
        DO Iz=1, SIZE(mask,1)
            mask(Iz,:,:)=M+L*(Iz-1)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GEN_VORONOI_MASK_2D(X, Y, dx, dy, M)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: dx, dy
        INTEGER, INTENT(OUT) :: M(:,:)
        INTEGER :: Nx, Ny
        REAL(DP) :: x0, y0
        INTEGER :: Ix, Iy
        REAL(DP), ALLOCATABLE :: D(:)
        Nx=SIZE(M, 1)
        Ny=SIZE(M, 2)
        ALLOCATE(D(SIZE(X)))
        M=-1
        DO Iy=1,Ny
            y0=dy/2.0_DP+(Iy-1)*dy
            DO Ix=1,Nx
                x0=dx/2.0_DP+(Ix-1)*dx
                D=EUQLID_DIST(x0,y0,X,Y)
                M(Ix, Iy)=MINLOC(D,1)
            ENDDO
        ENDDO
    ENDSUBROUTINE 

    ELEMENTAL FUNCTION EUQLID_DIST(x1,y1,x2,y2) RESULT(RES)
        REAL(DP), INTENT(IN) :: x1,y1, x2, y2
        REAL(DP) :: RES
        RES=SQRT( (x1-x2)**2+(y1-y2)**2)
    ENDFUNCTION 

    ELEMENTAL FUNCTION MANH_DIST(x1,y1,x2,y2) RESULT(RES)
        REAL(DP), INTENT(IN) :: x1,y1, x2, y2
        REAL(DP) :: RES
        RES=ABS (x1-x2)+ABS(y1-y2)
    ENDFUNCTION 

    SUBROUTINE ADD_VIRTUAL_NODES(Nx, Ny, dx, dy, X, Y)
        INTEGER, INTENT(IN) :: Nx, Ny
        REAL(DP), INTENT(IN) :: dx, dy
        REAL(DP),ALLOCATABLE, INTENT(INOUT) :: X(:), Y(:)
        INTEGER, ALLOCATABLE :: M(:,:)
        INTEGER :: I, Ix, Iy
        TYPE( PLANE_SITE_SET) :: ps_set
        REAL(DP) ::  Lx, Ly
        ALLOCATE(M(Nx, Ny))
        Lx=Nx*dx
        Ly=Ny*dy
        DO Iy=1, Ny
            DO Ix=1,Nx
                CALL GET_CELL_COLOR(Ix, Iy, X, Y, dx, dy,   M(Ix, Iy), ps_set)
            ENDDO
            CALL ADD_VN_OUTSIDE(1, Iy, X, Y, dx, dy, Lx, Ly,  ps_set )
            CALL ADD_VN_OUTSIDE(Nx, Iy, X, Y, dx, dy, Lx, Ly,  ps_set )
        ENDDO
        DO Ix=1, Nx
            CALL ADD_VN_OUTSIDE(Ix, 1, X, Y, dx, dy, Lx, Ly,  ps_set )
            CALL ADD_VN_OUTSIDE(Ix, Ny, X, Y, dx, dy, Lx, Ly,  ps_set )
        ENDDO
        DO I=1, SIZE(X)
            CALL ADD_SITE(ps_set, X(I), Y(I), dx, dy)
        ENDDO
        CALL SET_TO_ARRAYS(ps_set, X, Y)
        CALL DELETE_SET(ps_set)
    ENDSUBROUTINE

    SUBROUTINE GET_CELL_COLOR(Ix, Iy, X, Y, dx, dy, col, ps_set )
        INTEGER, INTENT(IN) :: Ix, Iy
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: dx, dy
        INTEGER, INTENT(OUT) :: col
        TYPE( PLANE_SITE_SET), INTENT(INOUT) :: ps_set
        INTEGER :: Ip(3)
        REAL(DP) :: x0, y0, r02
        REAL(DP)  :: D(SIZE(X)), DN(3)

        x0=(Ix-R_HALF)*dx
        y0=(Iy-R_HALF)*dy
        r02=SQRT(dx**2+dy**2)
        D=EUQLID_DIST(x0,y0,X,Y)

        Ip(1)=MINLOC(D,1)
        DN(1)=D(Ip(1))
        D(Ip(1))=HUGE(R_ONE)

        Ip(2)=MINLOC(D,1)
        DN(2)=D(Ip(2))
        D(Ip(2))=HUGE(R_ONE)

        Ip(3)=MINLOC(D,1)
        DN(3)=D(Ip(3))


        IF ( (DN(2)-DN(1)<r02 .AND. DN(3)-DN(1) <r02) ) THEN
            CALL GET_CENTRE(X(Ip), Y(Ip), x0, y0)
            CALL ADD_SITE(ps_set, x0, y0, dx, dy)
        ENDIF
        col=Ip(1)
    ENDSUBROUTINE 

    SUBROUTINE ADD_VN_OUTSIDE(Ix, Iy, X, Y, dx, dy, Lx, Ly,  ps_set )
        INTEGER, INTENT(IN) :: Ix, Iy
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: dx, dy, Lx, Ly
        TYPE( PLANE_SITE_SET), INTENT(INOUT) :: ps_set
        INTEGER :: Ip(3)
        REAL(DP) :: x0, y0, r02
        REAL(DP)  :: D(SIZE(X)), DN(3)

        x0=(Ix-R_HALF)*dx
        y0=(Iy-R_HALF)*dy
        D=EUQLID_DIST(x0,y0,X,Y)
        Ip(1)=MINLOC(D,1)
        DN(1)=D(Ip(1))
        D(Ip(1))=HUGE(R_ONE)

        Ip(2)=MINLOC(D,1)
        DN(2)=D(Ip(2))
        D(Ip(2))=HUGE(R_ONE)

        Ip(3)=MINLOC(D,1)
        DN(3)=D(Ip(3))

        r02=SQRT(dx**2+dy**2)
        IF  ( DN(2)-DN(1)<r02  ) THEN
            CALL GET_CENTRE(X(Ip), Y(Ip), x0, y0)
            x0=MIN(x0, Lx)
            x0=MAX(R_ZERO, x0)
            y0=MIN(y0, Ly)
            y0=MAX(R_ZERO, y0)
            CALL ADD_SITE(ps_set, x0, y0, dx, dy)
        ENDIF
    ENDSUBROUTINE 

    SUBROUTINE GET_CENTRE(U, V, X, Y)
        REAL(DP), INTENT(IN) :: U(3), V(3)
        REAL(DP), INTENT(OUT) :: X, Y

        Y = ((U(2)-U(1))*V(3)**2+(U(2)-U(1))*U(3)**2+((-V(2)**2)-U(2)**2+&
            &V(1)**2+U(1)**2)*U(3)+U(1)*V(2)**2+U(1)*U(2)**2+((-V(1)**2)-U(1)*&
            &*2)*U(2))/((2*U(2)-2*U(1))*V(3)+(2*V(1)-2*V(2))*U(3)+2*U(1)*V(2)-&
            &2*V(1)*U(2))

        X = -((V(2)-V(1))*V(3)**2+((-V(2)**2)-U(2)**2+V(1)**2+U(1)**2)*V(&
            &3)+(V(2)-V(1))*U(3)**2+V(1)*V(2)**2+((-V(1)**2)-U(1)**2)*V(2)+V(1&
            &)*U(2)**2)/((2*U(2)-2*U(1))*V(3)+(2*V(1)-2*V(2))*U(3)+2*U(1)*V(2)&
            &-2*V(1)*U(2))
    ENDSUBROUTINE


    SUBROUTINE ADD_SITE(ps_set, x, y, dx, dy)
        TYPE(PLANE_SITE_SET), INTENT(INOUT) :: ps_set
        REAL(DP), INTENT(IN) :: x, y
        REAL(DP), INTENT(IN) :: dx, dy
        TYPE(PLAIN_SITE_LIST_ELEM), POINTER  :: elem
        REAL(DP) :: r2, r20
        r20=(dx**2+dy**2)/4.0_DP
        IF (ps_set%N==0) THEN
            ALLOCATE(ps_set%list)
            ps_set%list%val%x=x
            ps_set%list%val%y=y
            ps_set%list%next=>NULL()
            ps_set%N=1
            RETURN
        ELSE
            elem=>ps_set%list
            DO WHILE (ASSOCIATED(elem%next))
                r2=(elem%val%x-x)**2 + (elem%val%y-y)**2
                IF (r2<r20) RETURN
                elem=>elem%next
            ENDDO
            r2=(elem%val%x-x)**2 + (elem%val%y-y)**2
            IF (r2<r20) RETURN
            ALLOCATE(elem%next)
            elem%next%val%x=x
            elem%next%val%y=y
            elem%next%next=>NULL()
            ps_set%N=ps_set%N+1
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_TO_ARRAYS(ps_set, X, Y)
        TYPE(PLANE_SITE_SET), INTENT(IN) :: ps_set
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: X(:), Y(:)
        TYPE(PLAIN_SITE_LIST_ELEM), POINTER  ::  tmp
        INTEGER :: I
        IF (ALLOCATED(X)) DEALLOCATE(X)
        IF (ALLOCATED(Y)) DEALLOCATE(Y)
        IF (ps_set%N<=0) RETURN
        ALLOCATE(X(ps_set%N), Y(ps_set%N))
        I=1
        tmp=>ps_set%list
        DO WHILE(ASSOCIATED(tmp))
            X(I)=tmp%val%x
            Y(I)=tmp%val%y
            tmp=>tmp%next
            I=I+1
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_MASK_2D(M)
        INTEGER, INTENT(INOUT) :: M(:,:)
        INTEGER, ALLOCATABLE :: B(:)
        INTEGER, ALLOCATABLE  :: TMP(:,:)
        INTEGER ::  Ix, Iy, J, Ist    
        CALL GET_UNIQUE(SIZE(M), M, B)
        IF (SIZE(B)==SIZE(M)) RETURN
        ALLOCATE(TMP(SIZE(M,1), SIZE(M,2)))
        TMP=M 
        IF (B(1)==-1) THEN
            Ist=2
        ELSE
            Ist=1
        ENDIF
        DO J=Ist, SIZE(B)
            DO Iy=1,SIZE(M,2)
                DO Ix=1, SIZE(M,1)
                    IF (M(Ix,Iy)==B(J)) TMP(Ix, Iy)=J-Ist+1
                ENDDO
            ENDDO
        ENDDO
        M=TMP
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_MASK_3D(M)
        INTEGER, INTENT(INOUT) :: M(:,:,:)
        INTEGER, ALLOCATABLE :: B(:)
        INTEGER, ALLOCATABLE  :: TMP(:,:,:)
        INTEGER :: Ix, Iy, Iz, J, Ist    
        CALL GET_UNIQUE(SIZE(M), M, B)
        IF (SIZE(B)==SIZE(M)) RETURN
        ALLOCATE(TMP( SIZE(M,1), SIZE(M,2), SIZE(M,3)))
        TMP=M 
        IF (B(1)==-1) THEN
            Ist=2
        ELSE
            Ist=1
        ENDIF
        DO J=Ist, SIZE(B)
            DO Iy=1,SIZE(M,3)
                DO Ix=1, SIZE(M,2)
                    DO Iz=1, SIZE(M,1)
                        IF (M(Iz, Ix,Iy)==B(J)) TMP(Iz, Ix, Iy)=J-Ist+1
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
        M=TMP
    ENDSUBROUTINE


    SUBROUTINE GET_UNIQUE(N, A, B)
        INTEGER, INTENT(IN) :: N
        INTEGER, INTENT(IN) :: A(N)
        INTEGER, ALLOCATABLE :: B(:)
        INTEGER, ALLOCATABLE :: tmp(:)
        INTEGER :: I, J
        IF (ALLOCATED(B)) DEALLOCATE(B)
        ALLOCATE(tmp(N))
        tmp=A
        CALL SORT_ARRAY(tmp)
        J=1
        DO I=2, N
            IF (tmp(I)/=tmp(I-1)) J=J+1
        ENDDO
        PRINT*, tmp(1), tmp(N)
        ALLOCATE(B(J))
        J=1
        B(1)=tmp(N)
        DO I=N-1, 1,-1
            IF (tmp(I)/=tmp(I+1)) THEN
                J=J+1
                B(J)=tmp(I)
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE DELETE_SET(p_set)
        TYPE(PLANE_SITE_SET), INTENT(INOUT) :: p_set
        IF (ASSOCIATED(p_set%list)) THEN
            CALL DELETE_LIST_REC(p_set%list)
            DEALLOCATE(p_set%list)
            p_set%list=>NULL()
        ENDIF
        p_set%N=0
    ENDSUBROUTINE

    RECURSIVE SUBROUTINE DELETE_LIST_REC(elem)
        TYPE(PLAIN_SITE_LIST_ELEM), INTENT(INOUT)  :: elem
        IF (ASSOCIATED(elem%next)) THEN
            CALL DELETE_LIST_REC(elem%next)
            DEALLOCATE(elem%next)
        ENDIF
    ENDSUBROUTINE
ENDMODULE
