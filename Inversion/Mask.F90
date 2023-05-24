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
    PUBLIC :: GENERATE_1D_MASK
    PUBLIC :: GENERATE_VORONOI_MASK
    PUBLIC :: GENERATE_UN_MASK
    PUBLIC :: FINALIZE_MASK_FIX
CONTAINS

    SUBROUTINE GENERATE_TRIIVAL_MASK(mask)
        INTEGER, INTENT(OUT) :: mask(:,:,:)
        INTEGER :: I
        mask=RESHAPE([(I, I=1,SIZE(mask))], SHAPE(mask))
    ENDSUBROUTINE

    SUBROUTINE GENERATE_1D_MASK(mask)
        INTEGER, INTENT(OUT) :: mask(:,:,:)
        INTEGER :: I
        DO I=1, SIZE(mask,1)
            mask(I,:,:)=I
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GENERATE_UN_MASK(cs, mask)
        INTEGER, INTENT(IN) :: cs(3)
        INTEGER, INTENT(OUT) :: mask(:,:,:)
        INTEGER :: Ix, Iy, Iz, K
        INTEGER :: Lx, Ly, Lz, Jx, Jy, Jz
        Lx=SIZE(mask,2)/cs(1)
        Ly=SIZE(mask,3)/cs(2)
        Lz=SIZE(mask,1)/cs(3)

        DO Iy=1, SIZE(mask, 3) 
            Jy=(Iy-1)/cs(2)+1
            DO Ix=1, SIZE(mask, 2)
                Jx=(Ix-1)/cs(1)+1
                DO Iz=1, SIZE(mask,1)
                    Jz=(Iz-1)/cs(3)+1
                    K=Jz+(Jx-1)*Lz+(Jy-1)*Lz*Lx
                    mask(Iz, Ix, Iy)=K
                ENDDO
            ENDDO
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE GENERATE_VORONOI_MASK(X, Y, dx, dy, mask, Nit)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: dx, dy
        INTEGER, INTENT(OUT) :: mask(:,:,:)
        INTEGER, INTENT(IN), OPTIONAL :: Nit
        INTEGER, ALLOCATABLE :: M(:,:)
        INTEGER :: N, I, Nx, Ny, L
        REAL(DP), ALLOCATABLE :: X1(:), Y1(:), S(:)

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



        ALLOCATE(M(Nx, Ny))
    
        CALL CREATE_BALANCED_MASK(M, dx, dy, N,  X1, Y1)

        CALL FINALIZE_MASK_FIX(M)
        CALL CALC_MASK_SIZES(M, dx, dy, S, X1, Y1)
        PRINT*, ' Min S =',  MINVAL(S)/dx/dy
        PRINT*, 'Max S / Min S =',  MAXVAL(S)/MINVAL(S)

        CALL GENERATE_3D_MASK_BY_2D(M, mask)
    ENDSUBROUTINE

    SUBROUTINE CALC_MASK_SIZES(M, dx, dy, S, X0, Y0)
        INTEGER, INTENT(IN) :: M(:,:)
        REAL(DP), INTENT(IN) :: dx, dy
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: X0(:), Y0(:), S(:)
        INTEGER, ALLOCATABLE :: K(:)
        INTEGER :: N, Ix, Iy, L
        REAL(DP) :: x, y 
        N=MAXVAL(M)

        IF (ALLOCATED(S)) DEALLOCATE(S)
        IF (ALLOCATED(X0)) DEALLOCATE(X0)
        IF (ALLOCATED(Y0)) DEALLOCATE(Y0)
        ALLOCATE(S(N), X0(N), Y0(N), K(N))
        K=0
        S=R_ZERO
        X0=R_ZERO
        Y0=R_ZERO
        DO Iy=1, SIZE(M,2)
            y=dy/R_TWO+(Iy-1)*dy
            DO Ix=1, SIZE(M,1)
                x=dx/R_TWO+(Ix-1)*dx
                L=M(Ix, Iy)
                IF (L>0) THEN
                    K(L)=K(L)+1
                    S(L)=S(L)+dx*dy
                    X0(L)=X0(L)+x
                    Y0(L)=Y0(L)+y
                ENDIF
            ENDDO
        ENDDO
        DO L=1, N
            IF (K(L)>0) THEN
                X0(L)=X0(L)/K(L)
                Y0(L)=Y0(L)/K(L)
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_CENTRES_4(M, dx, dy, X0, Y0, X4, Y4 )
        INTEGER, INTENT(IN) :: M(:,:)
        REAL(DP), INTENT(IN) :: dx, dy
        REAL(DP),  INTENT(IN) :: X0(:), Y0(:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: X4(:,:), Y4(:,:)
        INTEGER, ALLOCATABLE :: K(:,:)
        INTEGER :: N, Ix, Iy, L,J
        REAL(DP) :: x, y 
        N=SIZE(X0)

        IF (ALLOCATED(X4)) DEALLOCATE(X4)
        IF (ALLOCATED(Y4)) DEALLOCATE(Y4)
        ALLOCATE(X4(4,N), Y4(4, N), K(4, N))
        K=0
        X4=R_ZERO
        Y4=R_ZERO
        DO Iy=1, SIZE(M,2)
            y=dy/R_TWO+(Iy-1)*dy
            DO Ix=1, SIZE(M,1)
                x=dx/R_TWO+(Ix-1)*dx
                L=M(Ix, Iy)
                IF (L>0) THEN
                    IF (x > X0(L)) THEN
                        IF (y > y0(L)) THEN
                            J=1
                        ELSE
                            J=2
                        ENDIF
                    ELSE
                        IF (y > y0(L)) THEN
                            J=3
                        ELSE
                            J=4
                        ENDIF
                    ENDIF

                    K(J, L)=K(J, L)+1
                    X4(J, L)=X4(J, L)+x
                    Y4(J, L)=Y4(J, L)+y
                ENDIF
            ENDDO
        ENDDO
        DO L=1, N
            DO J=1, 4
                IF (K(J, L)>0) THEN
                    X4(J, L)=X4(J, L)/K(J, L)
                    Y4(J, L)=Y4(J, L)/K(J, L)
                ENDIF
            ENDDO
        ENDDO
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

    SUBROUTINE CREATE_BALANCED_MASK(M, dx, dy, N,  X, Y)
        INTEGER, INTENT(INOUT)  :: M(:,:)
        REAL(DP), INTENT(IN) :: dx, dy
        INTEGER, INTENT(IN) :: N
        REAL(DP),ALLOCATABLE, INTENT(INOUT) :: X(:), Y(:)
        INTEGER :: I, Nadd
        REAL(DP), PARAMETER :: CELLS_MAX_RATIO=32.0_DP
        REAL(DP) :: S0

        DO I=2, N
            CALL GEN_VORONOI_MASK_2D(X, Y, dx, dy, M)
            CALL ADD_VIRTUAL_NODES_BY_SIZE(M,dx, dy, R_ONE, X, Y, Nadd)
        ENDDO
        Nadd=1
        S0=CELLS_MAX_RATIO/R_TWO
        DO WHILE (Nadd>0)
            CALL GEN_VORONOI_MASK_2D(X, Y, dx, dy, M)
            CALL ADD_VIRTUAL_NODES_BY_SIZE(M,dx, dy, S0, X, Y, Nadd)
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE ADD_VIRTUAL_NODES_BY_SIZE(M,dx, dy, S_b, X, Y, Nadd)
        INTEGER, INTENT(IN)  :: M(:,:)
        REAL(DP), INTENT(IN) :: dx, dy
        REAL(DP),ALLOCATABLE, INTENT(INOUT) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: S_b
        INTEGER, INTENT(OUT) ::  Nadd
        INTEGER :: I, J
        TYPE( PLANE_SITE_SET) :: ps_set
        REAL(DP) ::   minS, Slim, dx1, dy1
        REAL(DP), ALLOCATABLE  :: X0(:), Y0(:), S(:)
        REAL(DP), ALLOCATABLE  :: X4(:,:), Y4(:,:)

        CALL  CALC_MASK_SIZES(M, dx, dy, S, X0, Y0)
        CALL GET_CENTRES_4(M, dx, dy, X0, Y0, X4, Y4 )
        minS=dx*dy*SIZE(M)
        DO I=1, SIZE(S)
            IF (S(I)>R_ZERO) THEN
                minS=MIN(minS, S(I))
            ENDIF
        ENDDO
        
        Slim=S_b*minS
        dx1=MAX(R_TWO*dx, SQRT(Slim))
        dy1=MAX(R_TWO*dy, SQRT(Slim))
        DO I=1, SIZE(X)
            CALL ADD_SITE(ps_set, X(I), Y(I), dx, dy)
        ENDDO
        Nadd=0

        DO I=1, SIZE(S)
            IF (S(I)>=Slim) THEN
                DO J=1, SIZE(X4,1)
                    CALL ADD_SITE(ps_set, X4(J, I), Y4(J, I), dx1, dy1)
                    Nadd=Nadd+1
                ENDDO
            ENDIF
        ENDDO
        IF (Nadd>0) THEN
        ELSE
            RETURN
        ENDIF
        Nadd=ps_set%N-SIZE(X)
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

    SUBROUTINE FINALIZE_MASK_2D_OLD(M)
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

    SUBROUTINE FINALIZE_MASK_3D_OLD(M)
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

    SUBROUTINE FINALIZE_MASK_2D(M)
        INTEGER, INTENT(INOUT) :: M(:,:)
        CALL FINALIZE_MASK_N(M, SIZE(M))
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_MASK_3D(M)
        INTEGER, INTENT(INOUT) :: M(:,:,:)
        CALL FINALIZE_MASK_N(M, SIZE(M))
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_MASK_N(M, L)
        INTEGER, INTENT(INOUT) :: M(L)
        INTEGER, INTENT(IN) :: L
        INTEGER, ALLOCATABLE :: B(:)
        INTEGER, ALLOCATABLE  :: TMP(:)
        INTEGER ::  J, Mmin, Mmax, Ist   
        CALL GET_UNIQUE(SIZE(M), M, B)
        IF (SIZE(B)==SIZE(M)) RETURN
        Mmin=B(1)
        Mmax=B(SIZE(B))
        ALLOCATE(TMP(Mmin:Mmax))
        TMP=-HUGE(J)
        Ist=1
        IF (Mmin<0) THEN
            Ist=2
            TMP(-1)=-1
        ENDIF
        DO J=Ist, SIZE(B)
            TMP(B(J))=J-Ist+1
        ENDDO
        DO J=1, SIZE(M)
            M(J)=TMP(M(J))
        ENDDO
        IF (MINVAL(M)/=Mmin) THEN
            PRINT*, 'SOMETHING WRONG', MINVAL(M), Mmin
            PRINT*, __FILE__, ' at ', __LINE__
            STOP 4
        ENDIF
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
