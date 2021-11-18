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
#ifdef Manhattan_distance
                PRINT*, "Distances are computed as Manhattan distances"
#else
                PRINT*, "Distances are computed as Euqlidian distances"
#endif
        N=1
        IF (PRESENT(Nit)) N=Nit
        Nx=SIZE(mask,2)
        Ny=SIZE(mask,3)
        L=SIZE(X)
        ALLOCATE(X1(L+4), Y1(L+4))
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

        DO I=2, N
            CALL ADD_VIRTUAL_NODES(Nx, Ny, dx, dy, X1, Y1)
        ENDDO

        ALLOCATE(M(Nx, Ny))
        CALL GEN_VORONOI_MASK_2D(X1, Y1, dx, dy, M)

        CALL FINALIZE_MASK_FIX(M)
        CALL GENERATE_3D_MASK_BY_2D(M, mask)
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
#ifdef Manhattan_distance
                D=MANH_DIST(x0,y0,X,Y)
#else
                D=EUQLID_DIST(x0,y0,X,Y)
#endif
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
        INTEGER :: I, Ix, Iy, II(2), Nb
        TYPE( PLANE_SITE_SET) :: ps_set
        REAL(DP) :: x0, y0
        ALLOCATE(M(Nx, Ny))
        CALL GEN_VORONOI_MASK_2D(X, Y, dx, dy, M)
        DO I=1, SIZE(X)
            CALL ADD_SITE(ps_set, X(I), Y(I), dx, dy)
        ENDDO
        DO Iy=1, Ny
            DO Ix=1,Nx
                CALL CALC_NEIGHBOURS(Ix, Iy, M, II, Nb)
                IF (Nb>1) THEN
                    x0= (Ix-1+II(1))*dx
                    y0= (Iy-1+II(2))*dy
                    CALL ADD_SITE(ps_set, x0, y0, dx, dy)
                ENDIF
            ENDDO
        ENDDO
        CALL SET_TO_ARRAYS(ps_set, X, Y)
    ENDSUBROUTINE


    SUBROUTINE CALC_NEIGHBOURS(Ix, Iy, M, II, N) 
        ! VERY VERY  DIRTY
        INTEGER, INTENT(IN) :: Ix, Iy
        INTEGER, INTENT(IN) :: M(:,:)
        INTEGER, INTENT(OUT) :: II(2)
        INTEGER, INTENT(OUT) :: N
        INTEGER :: Nx, Ny
        INTEGER :: C(5)

        II=-1
        N=0
        Nx=SIZE(M,1)
        Ny=SIZE(M,2)
        C=M(Ix,Iy)

        IF (Ix>1) C(2)=M(Ix-1,Iy)
        IF (C(2)/=C(1)) THEN
            N=N+1
            II(1)=0
        ENDIF
        IF (Iy>1) C(3)=M(Ix,Iy-1)
        IF (ALL(C(3)/=C(1:2))) THEN
            N=N+1
            II(2)=0
        ENDIF

        IF (Ix<Nx) C(4)=M(Ix+1,Iy)
        IF (ALL(C(4)/=C(1:3))) THEN
            N=N+1 
            II(1)=1
        ENDIF
        IF (Iy<Ny) C(5)=M(Ix,Iy+1)
        IF (ALL(C(5)/=C(1:4)))THEN
            N=N+1 
            II(2)=1
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE ADD_SITE(ps_set, x, y, dx, dy)
        TYPE(PLANE_SITE_SET), INTENT(INOUT) :: ps_set
        REAL(DP), INTENT(IN) :: x, y
        REAL(DP), INTENT(IN) :: dx, dy
        TYPE(PLAIN_SITE_LIST_ELEM), POINTER  :: elem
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
                IF (ABS(elem%val%x-x)<dx .AND. ABS(elem%val%y-y)< dy) RETURN
                elem=>elem%next
            ENDDO
            IF (ABS(elem%val%x-x)<dx .AND. ABS(elem%val%y-y)< dy) RETURN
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
        INTEGER :: Ix, Iy, Iz, J, Ishift, Ist    
        CALL GET_UNIQUE(SIZE(M), M, B)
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

ENDMODULE
