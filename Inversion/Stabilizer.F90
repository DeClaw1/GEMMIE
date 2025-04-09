MODULE STABILIZERS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE ARRAYS_UTILITIES
    USE MODEL_DATA_MODULE
    USE CARTESIAN_DATA_TYPES
    USE MPI_UTILITIES_MODULE
    USE RADIAL_DATA_TYPES_MODULE, ONLY: SPH_DOMAIN_SHAPE_TYPE
    IMPLICIT NONE

    PRIVATE

    TYPE STABILIZER_DATA_TYPE
        INTEGER :: stab_kind=STAB_LSG_GRAD_NORM
        LOGICAL :: sg_smooth=.TRUE.
        LOGICAL :: hess_pd=.FALSE.
        REAL(DP)  :: stab_params(2, STAB_M_DIFF_NORM:STAB_LSG_LAP_INIT_NORM)=R_ONE
        REAL(DP)  :: alpha(3)=R_ONE
        REAL(DP), ALLOCATABLE  :: opts(:)
        REAL(DP), ALLOCATABLE :: lsg(:)
        REAL(DP), ALLOCATABLE :: lsg_ref(:)
        INTEGER, POINTER :: mask(:,:,:)=>NULL()
        REAL(DP), ALLOCATABLE :: hess_diag_corr(:)
        REAL(DP), ALLOCATABLE :: work(:)
        REAL(DP), ALLOCATABLE :: cell_weights(:, :, :)
        INTEGER :: Ny1=-1, Ny2=-1
        TYPE (MPI_STATE_TYPE), POINTER :: mpi=>NULL()
    ENDTYPE


    INTERFACE CALCULATE_STAB_M_NORM2
        MODULE PROCEDURE CALCULATE_M_NORM2
    ENDINTERFACE

    INTERFACE CALCULATE_STABILIZER
        MODULE PROCEDURE CALCULATE_STABILIZER_CART 
    ENDINTERFACE

    INTERFACE MULT_STAB_HESSIAN_TO_VECTOR
        MODULE PROCEDURE MULT_STAB_HESSIAN_TO_VECTOR_CART
    ENDINTERFACE

    PUBLIC :: STABILIZER_DATA_TYPE
    PUBLIC :: CALCULATE_STABILIZER
    PUBLIC :: MULT_STAB_HESSIAN_TO_VECTOR
    PUBLIC :: PREPARE_STAB_INPUT


    PUBLIC :: CHECK_CALCULATE_STABILIZER
CONTAINS

    SUBROUTINE CALCULATE_STABILIZER_CART(m_data, stab_data, Anomaly, stab, stab_grad)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        TYPE(STABILIZER_DATA_TYPE), INTENT(INOUT) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        REAL(DP), INTENT(OUT) :: stab
        REAL(DP), INTENT(OUT) :: stab_grad(:)

        SELECTCASE ( ABS(stab_data%stab_kind))
            CASE(STAB_M_DIFF_NORM)
                CALL CALCULATE_STAB_M_NORM2(stab_data, &
                    stab , stab_grad)
            CASE(STAB_LSG_GRAD_NORM, STAB_LSG_GRAD_INIT_NORM)
                CALL CALCULATE_GRAD_NORM2_CART_LOG(stab_data, Anomaly,&
                    stab, stab_grad)
            CASE(STAB_LSG_LAP_NORM, STAB_LSG_LAP_INIT_NORM)
                CALL CALCULATE_LAP_NORM2_CART_LOG(stab_data, Anomaly,&
                    stab, stab_grad)
#ifdef keep_stabs
            CASE(STAB_GRAD_NORM_BKG)
            CASE(STAB_MIN_GRAD_SUPPORT)
            CASE(STAB_MIN_GRAD_SUPPORT_BKG)
#endif
            CASE DEFAULT
                CALL PRINTF_ERR("UNSUPPORTED GRADIENT TYPE: ", stab_data%stab_kind)
                STOP 26 
        ENDSELECT
       
        IF (stab_data%stab_kind/=STAB_M_DIFF_NORM) THEN
            IF (ASSOCIATED(stab_data%mpi)) THEN 
                CALL GET_SUM(stab, stab_data%mpi)
                CALL GET_ARRAY_SUM(stab_grad, stab_data%mpi)
            ENDIF
        ENDIF

        stab=stab*stab_data%stab_params(2, ABS(stab_data%stab_kind))
        stab_grad=stab_grad*stab_data%stab_params(2, ABS(stab_data%stab_kind))

        IF (stab_data%stab_kind > STAB_M_DIFF_NORM) THEN
            stab_data%hess_diag_corr=stab_grad
            CALL CALC_HESS_DIAG_CORR(m_data, stab_data%sg_smooth, &
                stab_data%hess_pd, stab_data%hess_diag_corr)
            CALL GRAD_WRT_LOG_SIGMA_TO_WRT_M(m_data, stab_data%sg_smooth, stab_grad)
        ELSE
            stab_data%hess_diag_corr=R_ZERO
        ENDIF


    ENDSUBROUTINE
       
    SUBROUTINE CHECK_CALCULATE_STABILIZER(m_data, stab_data, Anomaly)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        TYPE(STABILIZER_DATA_TYPE), INTENT(INOUT) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        REAL(DP)  :: stab2
        REAL(DP), ALLOCATABLE :: v_out(:)

        ALLOCATE(v_out(SIZE(m_data%m)))
        CALL MULT_STAB_HESSIAN_TO_VECTOR_CART(stab_data, Anomaly, m_data, &
           m_data%m, v_out)

        stab2=DOT_PRODUCT(m_data%m, v_out)/R_TWO
        CALL PRINTF_LOG('Check stab:', stab2)
    ENDSUBROUTINE

    SUBROUTINE MULT_STAB_HESSIAN_TO_VECTOR_CART(stab_data, Anomaly, m_data, v_in, v_out)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE(STABILIZER_DATA_TYPE), INTENT(INOUT) :: stab_data
        REAL(DP), INTENT(IN) :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        REAL(DP) :: stab

        REAL(DP) :: check_B(3)
        IF (stab_data%stab_kind==STAB_M_DIFF_NORM) THEN
            v_out=R_TWO*v_in*stab_data%stab_params(2, stab_data%stab_kind)
            RETURN
        ENDIF
        IF  (stab_data%stab_kind > 0 ) THEN
            CALL MULT_HESS_TO_VEC_R_FACTOR(m_data, stab_data%sg_smooth, v_in, v_out)
        ELSE
            v_out=v_in
        ENDIF
        
        IF ( .NOT. ALLOCATED(stab_data%work)) THEN
            ALLOCATE(stab_data%work(SIZE(stab_data%hess_diag_corr)))
        ENDIF

        stab_data%lsg=v_out
        SELECTCASE ( ABS(stab_data%stab_kind))
            CASE(STAB_LSG_GRAD_NORM, STAB_LSG_GRAD_INIT_NORM)
                CALL CALCULATE_GRAD_NORM2_CART_LOG(stab_data, Anomaly,&
                    stab, v_out)
            CASE(STAB_LSG_LAP_NORM, STAB_LSG_LAP_INIT_NORM)
                CALL CALCULATE_LAP_NORM2_CART_LOG(stab_data, Anomaly,&
                    stab, v_out)
            CASE DEFAULT
                CALL PRINTF_ERR("HESSIAN CALCULATION IS UNSUPPORTED FOR THE GRADIENT TYPE: ", &
                    stab_data%stab_kind)
                STOP 26 
        ENDSELECT
        
        v_out=v_out*stab_data%stab_params(2, ABS(stab_data%stab_kind))

        IF (ASSOCIATED(stab_data%mpi)) THEN 
            CALL GET_ARRAY_SUM(v_out, stab_data%mpi)
        ENDIF
        check_B(1)=DOT_PRODUCT(stab_data%lsg, v_out)
        IF  (stab_data%stab_kind > 0 ) THEN
            CALL MULT_HESS_TO_VEC_L_FACTOR(m_data, stab_data%sg_smooth,v_out,  stab_data%work)
        ELSE
            stab_data%work=v_out
        ENDIF
        
        check_B(2)=DOT_PRODUCT(v_in, stab_data%work)

        v_out=v_in*stab_data%hess_diag_corr
        v_out=v_out+stab_data%work
        
        check_B(3)=DOT_PRODUCT(v_in, v_out)
        IF ( ANY(check_B < R_ZERO)) THEN
            CALL PRINTF_LOG('Hessian of stabilizer is not PD:', check_B)
            IF (stab_data%hess_pd) THEN
                STOP 33
            ENDIF
        ENDIF
    ENDSUBROUTINE
    

    SUBROUTINE CALCULATE_M_NORM2(stab_data,  stab, grad)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        REAL(DP), INTENT(OUT) :: stab
        REAL(DP), INTENT(OUT) :: grad(:)
        stab=SUM(ABS(stab_data%lsg)**2)
        grad=R_TWO*(stab_data%lsg)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_STAB_INPUT(m_data, stab_data)
        TYPE(MODEL_PARAMETRIZATION_TYPE), TARGET, INTENT(INOUT) :: m_data
        TYPE(STABILIZER_DATA_TYPE), INTENT(INOUT) :: stab_data
        INTEGER :: N2(2)

        IF (ASSOCIATED(stab_data%mpi)) THEN
            CALL BROADCAST(m_data%m, stab_data%mpi)
            N2=GET_SUB_ARRAY_INDEXES(SIZE(m_data%Mask, 3), stab_data%mpi)
            stab_data%Ny1=N2(1)
            stab_data%Ny2=N2(2)
        ELSE
            stab_data%Ny1=1
            stab_data%Ny2=SIZE(m_data%mask, 3)
        ENDIF

        IF (stab_data%stab_kind >  STAB_M_DIFF_NORM) THEN
            CALL M_TO_LOG_SIGMA_OP(m_data%m, m_data%tf_op, stab_data%sg_smooth,  stab_data%lsg)
        ELSE
            stab_data%lsg=m_data%m
        ENDIF
        
        IF ( .NOT. ALLOCATED(stab_data%hess_diag_corr)) THEN 
            ALLOCATE(stab_data%hess_diag_corr(m_data%L))
        ENDIF
        IF ( ALLOCATED(stab_data%lsg_ref)) THEN
            stab_data%lsg=stab_data%lsg-stab_data%lsg_ref
        ENDIF
        stab_data%Mask=>m_data%Mask
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_GRAD_NORM2_CART_LOG(stab_data, Anomaly,  stab, grad)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        REAL(DP), INTENT(OUT) :: stab
        REAL(DP), INTENT(OUT) :: grad(:)
        INTEGER :: Ix, Iy, Iz
        stab=R_ZERO
        grad=R_ZERO
        DO Iy=stab_data%Ny1, stab_data%Ny2
            DO Ix=1, Anomaly%Nx
                DO Iz=1, Anomaly%Nz
                    CALL ADD_DIFF_SQR_ALONG_Z2(stab_data, Anomaly,  Iz, Ix, Iy, stab, grad)
                    CALL ADD_DIFF_SQR_ALONG_X2(stab_data, Anomaly,  Iz, Ix, Iy, stab, grad)
                    CALL ADD_DIFF_SQR_ALONG_Y2(stab_data, Anomaly,  Iz, Ix, Iy, stab, grad)
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_LAP_NORM2_CART_LOG(stab_data,  Anomaly, stab, grad)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        REAL(DP), INTENT(OUT) :: stab
        REAL(DP), INTENT(OUT) :: grad(:)
        REAL(DP) :: stab0, stab2
        REAL(DP) :: grad0(-1:1, E_X:E_Z)
        INTEGER :: Ix, Iy, Iz
        INTEGER :: LL(-1:1,E_X:E_Z)
        INTEGER :: J1, J2
        stab=R_ZERO
        grad=R_ZERO
        DO Iy=stab_data%Ny1, stab_data%Ny2
            DO Ix=1, Anomaly%Nx
                DO Iz=1, Anomaly%Nz
                    stab0=R_ZERO
                    grad0=R_ZERO
                    CALL ADD_DIFF2_ALONG_X(stab_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_X), LL(:, E_X))
                    CALL ADD_DIFF2_ALONG_Y(stab_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_Y), LL(:, E_Y))
                    CALL ADD_DIFF2_ALONG_Z(stab_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_Z), LL(:, E_Z))
                    stab2=stab0**2*stab_data%cell_weights(Iz, Ix, Iy)
                    grad0=grad0*stab0*stab_data%cell_weights(Iz, Ix, Iy)*R_TWO
                    stab=stab+stab2
                    DO J2=E_X, E_Z
                        DO J1=-1, 1 
                            IF (LL(J1, J2)>0) THEN
                                grad(LL(J1, J2))=grad(LL(J1, J2))+grad0(J1, J2)
                            ENDIF
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE MULT_HESSIAN_FOR_LAP_NORM2_CART_LOG_TO_VEC(v_in, Anomaly,  stab_data)
        TYPE(STABILIZER_DATA_TYPE), INTENT(INOUT) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        REAL(DP), INTENT(IN) :: V_in(:)
        REAL(DP) :: stab0,  q
        REAL(DP) :: grad0(-1:1, 3)
        INTEGER :: LL(-1:1,3)
        INTEGER :: J1, J2
        INTEGER :: Ix, Iy, Iz
        INTEGER :: K0, K
        stab_data%work=R_ZERO
        DO Iy=stab_data%Ny1, stab_data%Ny2
            DO Ix=1, Anomaly%Nx
                DO Iz=1, Anomaly%Nz
                    grad0=R_ZERO
                    CALL ADD_DIFF2_ALONG_X(stab_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_X), LL(:, E_X))
                    CALL ADD_DIFF2_ALONG_Y(stab_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_Y), LL(:, E_Y))
                    CALL ADD_DIFF2_ALONG_Z(stab_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_Z), LL(:, E_Z))
                    q=stab_data%cell_weights(Iz, Ix, Iy)*R_TWO*SUM(grad0(0, :))
                    DO J2=E_X, E_Z
                        K0=LL(0, J2)
                        IF ( K0  > 0) THEN
                            DO J1=-1, 1
                                K=LL(J1, J2)
                                IF (K>0) THEN
                                    stab_data%work(K)=&
                                        stab_data%work(K)+V_in(K0)*q*grad0(J1, J2)
                                ENDIF
                            ENDDO
                        ENDIF 
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE ADD_DIFF_SQR_ALONG_Z2(stab_data, Anomaly,  Iz, Ix, Iy, stab, grad)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Iz, Ix, Iy
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(:)
        INTEGER  :: L1, L2, L, Iz1, Iz2
        REAL(DP) :: d(2)


        IF (Anomaly%Nz==1) RETURN

        L=stab_data%mask(Iz, Ix, Iy)
        IF (L<=0) RETURN

        Iz1=Iz-1
        Iz2=Iz+1
        d=-R_ONE
        L1=-1
        L2=-1

        IF (Iz1>=1) THEN
            d(1)=(Anomaly%dz(Iz1)+Anomaly%dz(Iz))/R_TWO
            L1=stab_data%mask(Iz1, Ix, Iy)
        ENDIF

        IF (Iz2<=Anomaly%Nz) THEN
            d(2)=(Anomaly%dz(Iz2)+Anomaly%dz(Iz))/R_TWO
            L2=stab_data%mask(Iz2, Ix, Iy)
        ENDIF

        CALL ADD_DIFF_SQR_INTEGRAL_NUN(stab_data, d, L,  L1, L2, Iz, Ix, Iy, &
            stab_data%alpha(1), stab, grad)
    ENDSUBROUTINE

    SUBROUTINE ADD_DIFF2_ALONG_Z(stab_data, Anomaly,  Iz, Ix, Iy, stab, grad, LL)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Iz, Ix, Iy
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(:)
        INTEGER,  INTENT(OUT) :: LL(-1:1)
        INTEGER  :: L1, L2, L, Iz1, Iz2
        REAL(DP) :: d(-1:1)


        LL=-1 
        IF (Anomaly%Nz==1) RETURN

        L=stab_data%mask(Iz, Ix, Iy)
        IF (L<=0) RETURN

        Iz1=Iz-1
        Iz2=Iz+1
        d=-R_ONE
        L1=-1
        L2=-1
        d(0)=Anomaly%dz(Iz)
        IF (Iz1>=1) THEN
            d(-1)=(Anomaly%dz(Iz1)+Anomaly%dz(Iz))/R_TWO
            L1=stab_data%mask(Iz1, Ix, Iy)
        ENDIF

        IF (Iz2<=Anomaly%Nz) THEN
            d(1)=(Anomaly%dz(Iz2)+Anomaly%dz(Iz))/R_TWO
            L2=stab_data%mask(Iz2, Ix, Iy)
        ENDIF

        LL(-1)=L1
        LL(0)=L
        LL(1)=L2

        CALL DIFF2_NUN(stab_data, d, L,  L1, L2, stab, grad)
    ENDSUBROUTINE

    SUBROUTINE ADD_DIFF_SQR_INTEGRAL_NUN(stab_data, d, L,  L1, L2,  Iz, Ix, Iy, alpha2, stab, grad)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        REAL(DP), INTENT(IN) :: d(2)
        INTEGER, INTENT(IN) :: L1, L2, L, Iz, Ix, Iy
        REAL(DP), INTENT(IN) :: alpha2
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(:)
        REAL(DP) ::  stab2, gr2(-1:1), w0
        w0=stab_data%cell_weights(Iz, Ix, Iy)
        CALL  DIFF_SQR_NUN(stab_data, d, w0,  L, L1, L2, stab2, gr2)
        stab2=stab2*alpha2
        gr2=gr2*alpha2

        stab=stab+stab2
        IF (L1>0) grad(L1)=grad(L1)+gr2(-1)
        IF (L2>0) grad(L2)=grad(L2)+gr2(1)
        IF (L>0) grad(L)=grad(L)+gr2(0)
    ENDSUBROUTINE

    SUBROUTINE DIFF_SQR_NUN(stab_data, d, w0, L,  L1, L2, stab, grad)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        REAL(DP), INTENT(IN) :: d(2), w0
        INTEGER, INTENT(IN) :: L,  L1, L2
        REAL(DP), INTENT(OUT) :: stab
        REAL(DP), INTENT(OUT) :: grad(-1:1)
        REAL(DP) :: m, m1, m2, w(2)
        w=w0/d/d
        stab=R_ZERO
        grad=R_ZERO
        m=stab_data%lsg(L)

        IF (L1>0) THEN
            m1=stab_data%lsg(L1)
            stab=stab+(m-m1)**2*w(1)/R_TWO
            grad(-1)=(m1-m)*w(1)
            grad(0)=grad(0)+(m-m1)*w(1)
        ENDIF

        IF (L2>0) THEN
            m2=stab_data%lsg(L2)
            stab=stab+(m-m2)**2*w(2)/R_TWO
            grad(1)=(m2-m)*w(2)
            grad(0)=grad(0)+(m-m2)*w(2)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE DIFF2_NUN(stab_data, d, L,  L1, L2, stab, grad)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        REAL(DP), INTENT(IN) :: d(-1:1)
        INTEGER, INTENT(IN) :: L,  L1, L2
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(-1:1)
        REAL(DP) :: m, m1, m2, d1, d2
        grad=R_ZERO
        m=stab_data%lsg(L)
        d1=R_ZERO
        d2=R_ZERO
        IF (L1>0) THEN
            m1=stab_data%lsg(L1)
            d1=(m-m1)/d(-1) 
            grad(-1)=R_ONE/d(-1)/d(0)
        ENDIF

        IF (L2>0) THEN
            m2=stab_data%lsg(L2)
            d2=(m2-m)/d(1)  
            grad(1)=R_ONE/d(1)/d(0)
        ENDIF

        stab=stab+(d2-d1)/d(0)
        grad(0)=-(grad(1)+grad(-1))

    ENDSUBROUTINE

    SUBROUTINE ADD_DIFF2_ALONG_X(stab_data, Anomaly,  Iz, Ix, Iy, stab, grad, LL)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Iz, Ix, Iy
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(:)
        INTEGER,  INTENT(OUT) :: LL(-1:1)
        INTEGER  :: L1, L2, L
        INTEGER  :: Ix1, Ix2 
        REAL(DP) :: d(3)
        L=stab_data%mask(Iz, Ix, Iy)
        LL=-1
        IF (L<=0) RETURN
        Ix1=Ix-1
        Ix2=Ix+1
        d=Anomaly%dx
        L1=-1
        L2=-1
        IF (Ix1>=1) THEN
            L1=stab_data%mask(Iz, Ix1, Iy)
        ENDIF

        IF (Ix2<=Anomaly%Nx) THEN
            L2=stab_data%mask(Iz, Ix2, Iy)
        ENDIF

        LL(-1)=L1
        LL(0)=L
        LL(1)=L2
        CALL DIFF2_NUN(stab_data, d, L, L1, L2, stab, grad)
    ENDSUBROUTINE

    SUBROUTINE ADD_DIFF_SQR_ALONG_X2(stab_data, Anomaly,  Iz, Ix, Iy,  stab, grad)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Iz, Ix, Iy
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(:)
        INTEGER  :: L1, L2, L
        INTEGER  :: Ix1, Ix2 
        REAL(DP) :: d(2)
        L=stab_data%mask(Iz, Ix, Iy)
        IF (L<=0) RETURN
        Ix1=Ix-1
        Ix2=Ix+1
        d=Anomaly%dx
        L1=0
        L2=0
        IF (Ix1>=1) THEN
            L1=stab_data%mask(Iz, Ix1, Iy)
        ENDIF

        IF (Ix2<=Anomaly%Nx) THEN
            L2=stab_data%mask(Iz, Ix2, Iy)
        ENDIF

        CALL ADD_DIFF_SQR_INTEGRAL_NUN(stab_data, d, L,  L1, L2, Iz, Ix, Iy,&
            stab_data%alpha(2), stab, grad)
    ENDSUBROUTINE

    SUBROUTINE ADD_DIFF_SQR_ALONG_Y2(stab_data, Anomaly,  Iz, Ix, Iy,  stab, grad)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Iz, Ix, Iy
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(:)
        INTEGER  :: L1, L2, L, Iy1, Iy2
        REAL(DP) :: d(2)
        L=stab_data%mask(Iz, Ix, Iy)
        IF (L<=0) RETURN
        L1=0
        L2=0
        Iy1=Iy-1
        Iy2=Iy+1
        d=Anomaly%dy
        IF (Iy1>=1) THEN
            L1=stab_data%mask(Iz, Ix, Iy1)
        ENDIF

        IF (Iy2<=Anomaly%Ny) THEN
            L2=stab_data%mask(Iz, Ix, Iy2)
        ENDIF

        CALL ADD_DIFF_SQR_INTEGRAL_NUN(stab_data, d, L, L1, L2, Iz, Ix, Iy, &
            stab_data%alpha(3), stab, grad)
    ENDSUBROUTINE

    SUBROUTINE ADD_DIFF2_ALONG_Y(stab_data, Anomaly,  Iz, Ix, Iy, stab, grad, LL)
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Iz, Ix, Iy
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(:)
        INTEGER,  INTENT(OUT) :: LL(-1:1)
        INTEGER  :: L1, L2, L, Iy1, Iy2
        REAL(DP) :: d(3)
        LL=-1
        L=stab_data%mask(Iz, Ix, Iy)
        IF (L<=0) RETURN
        L1=0
        L2=0
        Iy1=Iy-1
        Iy2=Iy+1
        d=Anomaly%dy

        IF (Iy1>=1) THEN
            L1=stab_data%mask(Iz, Ix, Iy1)
        ENDIF

        IF (Iy2<=Anomaly%Ny) THEN
            L2=stab_data%mask(Iz, Ix, Iy2)
        ENDIF

        LL(-1)=L1
        LL(0)=L
        LL(1)=L2

        CALL DIFF2_NUN(stab_data, d, L,  L1, L2, stab, grad)
    ENDSUBROUTINE

    SUBROUTINE MULT_HESSIAN_FOR_GRAD_NORM2_CART_LOG_TO_VEC(v_in, Anomaly,  stab_data)
        REAL(DP), INTENT(IN) :: V_in(:)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE(STABILIZER_DATA_TYPE), INTENT(INOUT) :: stab_data
        INTEGER :: Ix, Iy, Iz
        stab_data%work=R_ZERO
        DO Iy=stab_data%Ny1, stab_data%Ny2
            DO Ix=1, Anomaly%Nx
                DO Iz=1, Anomaly%Nz
                    CALL MULT_HESS_PART_Z(stab_data, Anomaly,  Iz, Ix, Iy, V_in)
                    CALL MULT_HESS_PART_X(stab_data, Anomaly,  Iz, Ix, Iy, V_in)
                    CALL MULT_HESS_PART_Y(stab_data, Anomaly,  Iz, Ix, Iy, V_in)
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE MULT_HESS_PART_Z(stab_data, Anomaly,  Iz, Ix, Iy,  V_in)
        TYPE(STABILIZER_DATA_TYPE), INTENT(INOUT) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Iz, Ix, Iy
        REAL(DP), INTENT(IN) :: V_in(:)
        INTEGER  :: L1, L2, L, Iz1, Iz2
        REAL(DP) :: d(2), w0


        IF (Anomaly%Nz==1) RETURN

        L=stab_data%mask(Iz, Ix, Iy)
        IF (L<=0) RETURN

        Iz1=Iz-1
        Iz2=Iz+1
        d=-R_ONE
        L1=-1
        L2=-1

        IF (Iz1>=1) THEN
            d(1)=(Anomaly%dz(Iz1)+Anomaly%dz(Iz))/R_TWO
            L1=stab_data%mask(Iz1, Ix, Iy)
        ENDIF

        IF (Iz2<=Anomaly%Nz) THEN
            d(2)=(Anomaly%dz(Iz2)+Anomaly%dz(Iz))/R_TWO
            L2=stab_data%mask(Iz2, Ix, Iy)
        ENDIF
        w0=stab_data%cell_weights(Iz, Ix, Iy)
        w0=w0*stab_data%alpha(1)
        CALL MULT_HESSIAN_PART(d, w0, L,  L1, L2, V_in, stab_data%work)

    ENDSUBROUTINE

    SUBROUTINE MULT_HESS_PART_X(stab_data, Anomaly,  Iz, Ix, Iy,  V_in)
        TYPE(STABILIZER_DATA_TYPE), INTENT(INOUT) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Iz, Ix, Iy
        REAL(DP), INTENT(IN) :: V_in(:)
        INTEGER  :: L1, L2, L
        INTEGER  :: Ix1, Ix2 
        REAL(DP) :: d(2), w0
        L=stab_data%mask(Iz, Ix, Iy)
        IF (L<=0) RETURN
        Ix1=Ix-1
        Ix2=Ix+1
        d=Anomaly%dx
        L1=-1
        L2=-1
        IF (Ix1>=1) THEN
            L1=stab_data%mask(Iz, Ix1, Iy)
        ENDIF

        IF (Ix2<=Anomaly%Nx) THEN
            L2=stab_data%mask(Iz, Ix2, Iy)
        ENDIF


        w0=stab_data%cell_weights(Iz, Ix, Iy)
        w0=w0*stab_data%alpha(2)
        CALL MULT_HESSIAN_PART(d, w0, L,  L1, L2, V_in, stab_data%work)
    ENDSUBROUTINE

    SUBROUTINE MULT_HESS_PART_Y(stab_data, Anomaly,  Iz, Ix, Iy,  V_in)
        TYPE(STABILIZER_DATA_TYPE), INTENT(INOUT) :: stab_data
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Iz, Ix, Iy
        REAL(DP), INTENT(IN) :: V_in(:)
        INTEGER  :: L1, L2, L, Iy1, Iy2
        REAL(DP) :: d(2), w0
        L=stab_data%mask(Iz, Ix, Iy)
        IF (L<=0) RETURN
        L1=-1
        L2=-1
        Iy1=Iy-1
        Iy2=Iy+1
        d=Anomaly%dy

        IF (Iy1>=1) THEN
            L1=stab_data%mask(Iz, Ix, Iy1)
        ENDIF

        IF (Iy2<=Anomaly%Ny) THEN
            L2=stab_data%mask(Iz, Ix, Iy2)
        ENDIF

        w0=stab_data%cell_weights(Iz, Ix, Iy)
        w0=w0*stab_data%alpha(3)
        CALL MULT_HESSIAN_PART(d, w0, L,  L1, L2, V_in, stab_data%work)
    ENDSUBROUTINE



    SUBROUTINE MULT_HESSIAN_PART(d, w0, L,  L1, L2, V_in, V_out)
        REAL(DP), INTENT(IN) :: d(2), w0
        INTEGER, INTENT(IN) :: L,  L1, L2
        REAL(DP), INTENT(IN) :: V_in(:)
        REAL(DP), INTENT(INOUT) :: V_out(:)
        REAL(DP) ::  w(2)
        w=w0/d/d

        IF (L1>0) THEN
            V_out(L1)=V_out(L1)+V_in(L1)*w(1)
            V_out(L1)=V_out(L1)-V_in(L)*w(1)

            V_out(L)=V_out(L)-V_in(L1)*w(1)
            V_out(L)=V_out(L)+V_in(L)*w(1)
        ENDIF

        IF (L2>0) THEN
            V_out(L2)=V_out(L2)+V_in(L2)*w(2)
            V_out(L2)=V_out(L2)-V_in(L)*w(2)

            V_out(L)=V_out(L)-V_in(L2)*w(2)
            V_out(L)=V_out(L)+V_in(L)*w(2)
        ENDIF

    ENDSUBROUTINE

#ifdef sph_inversion

    SUBROUTINE CALCULATE_STABILIZER_SPH(m_data, stab_data, stab, stab_grad)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        TYPE(STABILIZER_DATA_TYPE), INTENT(IN) :: stab_data
        REAL(DP), INTENT(OUT) :: stab
        REAL(DP), INTENT(OUT) :: stab_grad(:)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        SELECTCASE (stab_data%stab_kind)
    CASE(STAB_M_DIFF_NORM)
        CALL CALCULATE_STAB_M_NORM2(m_data, stab_data%lsg_ref,&
            stab , stab_grad )
    CASE(STAB_GRAD_NORM)
        IF (inv_problem%fwd_problem%run_data%solver%SPHERICAL) THEN
            CALL CALCULATE_STAB_GRAD_NORM2(m_data,mpi,&
                inv_problem%fwd_problem%run_data%SPH_Anomaly,&
                stab, stab_grad)
        ELSE
            CALL CALCULATE_STAB_GRAD_NORM2(inv_problem%m_data,mpi,&
                inv_problem%fwd_problem%run_data%CART_Anomaly,&
                inv_problem%st_work%opt_values, stab, stab_grad)
        ENDIF
    CASE(STAB_LAP_NORM)
        IF (inv_problem%fwd_problem%run_data%solver%SPHERICAL) THEN
            STOP 127
        ELSE
            CALL CALCULATE_LAP_NORM2_CART(inv_problem%m_data,mpi,&
                inv_problem%fwd_problem%run_data%CART_Anomaly,&
                stab, stab_grad)
        ENDIF
    CASE(STAB_GRAD_INIT_NORM)
        IF (inv_problem%fwd_problem%run_data%solver%SPHERICAL) THEN
            STOP 127
        ELSE
            CALL CALCULATE_GRAD_NORM2_CART(inv_problem%m_data,mpi,&
                inv_problem%fwd_problem%run_data%CART_Anomaly,&
                inv_problem%st_work%opt_values, stab, stab_grad, inv_problem%m0)
        ENDIF
    CASE(STAB_LAP_INIT_NORM)
        IF (inv_problem%fwd_problem%run_data%solver%SPHERICAL) THEN
            STOP 127
        ELSE
            CALL CALCULATE_LAP_NORM2_CART(inv_problem%m_data,mpi,&
                inv_problem%fwd_problem%run_data%CART_Anomaly,&
                stab, stab_grad, inv_problem%m0)
        ENDIF
#ifdef keep_stabs
    CASE(STAB_GRAD_NORM_BKG)
    CASE(STAB_MIN_GRAD_SUPPORT)
    CASE(STAB_MIN_GRAD_SUPPORT_BKG)
#endif
    CASE DEFAULT
        CALL PRINTF_ERR("UNSUPPORTED GRADIENT TYPE: ", SK)
        STOP 26 
    ENDSELECT 
    stab=stab*inv_problem%stab_params(2, SK)
    stab_grad=stab_grad*inv_problem%stab_params(2, SK)
    IF (TRIM(inv_problem%fwd_problem%run_data%inv_input%solver_type)=='LBFGS2') THEN
        CALL PREPARE_STAB_WORK_ARRAYS(inv_problem)
    ELSEIF (TRIM(inv_problem%fwd_problem%run_data%inv_input%solver_type)=='LBFGS3') THEN
        CALL PREPARE_STAB_WORK_ARRAYS(inv_problem)
    ENDIF
ENDIF
        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_GRAD_NORM2_SPH(m_data, mpi, Anomaly, stab, grad)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        REAL(DP), INTENT(OUT) :: stab
        REAL(DP), INTENT(OUT) :: grad(:)
        INTEGER :: Itheta, Iphi, Ir
        stab=R_ZERO
        grad=R_ZERO
        DO Iphi=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
            DO Itheta=1, Anomaly%Ntheta
                DO Ir=1, Anomaly%Nr
                    CALL ADD_DIFF_SQR_ALONG_R(m_data, Anomaly,  Ir, Itheta, Iphi, stab, grad)
                    CALL ADD_DIFF_SQR_ALONG_THETA(m_data, Anomaly,  Ir, Itheta, Iphi, stab, grad)
                    CALL ADD_DIFF_SQR_ALONG_PHI(m_data, Anomaly,  Ir, Itheta, Iphi, stab, grad)
                ENDDO
            ENDDO
        ENDDO

        CALL GET_SUM_AT_MASTER(stab, mpi)
        CALL GET_SUM_AT_MASTER(grad, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_DIFF_SQR_ALONG_R(m_data, Anomaly,  Ir, Itheta, Iphi, stab, grad)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Ir, Itheta, Iphi
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(:)
        INTEGER  :: L1, L2, L
        REAL(DP) :: d

        IF (Anomaly%Nr==1) RETURN
        L=m_data%mask(Ir, Itheta, Iphi)
        IF (L<=0) RETURN
        L1=-1
        L2=-1
        d=R_ZERO
        CALL ADD_DIFF_SQR_INTEGRAL(m_data, d,  L1, L2, Ir, Itheta, Iphi, stab, grad)
    ENDSUBROUTINE


    SUBROUTINE ADD_DIFF_SQR_ALONG_THETA(m_data, Anomaly,  Ir, Itheta, Iphi, stab, grad)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Ir, Itheta, Iphi
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(:)
        INTEGER  :: L1, L2, L
        REAL(DP) :: d
        L=m_data%mask(Ir, Itheta, Iphi)
        IF (L<=0) RETURN

        L1=-1
        L2=-1
        d=R_ZERO
        CALL ADD_DIFF_SQR_INTEGRAL(m_data, d,  L1, L2, Ir, Itheta, Iphi, stab, grad)
    ENDSUBROUTINE

    SUBROUTINE ADD_DIFF_SQR_ALONG_PHI(m_data, Anomaly,  Ir, Itheta, Iphi, stab, grad)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: Ir, Itheta, Iphi
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(:)
        INTEGER  :: L1, L2, L
        REAL(DP) :: d
        L=m_data%mask(Ir, Itheta, Iphi)
        L1=-1
        L2=-1
        d=R_ZERO
        CALL ADD_DIFF_SQR_INTEGRAL(m_data, d,  L1, L2, Ir, Itheta, Iphi, stab, grad)
    ENDSUBROUTINE

    SUBROUTINE ADD_DIFF_SQR_INTEGRAL(m_data, d,  L1, L2,  Iz, Ix, Iy, stab, grad)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: d
        INTEGER, INTENT(IN) :: L1, L2, Iz, Ix, Iy
        REAL(DP), INTENT(INOUT) :: stab
        REAL(DP), INTENT(INOUT) :: grad(:)
        REAL(DP) ::  stab2, gr2(2)
        CALL  DIFF_SQR(m_data, d,  L1, L2, stab2, gr2)
        stab2=stab2*m_data%cell_weights(Iz, Ix, Iy)
        gr2=gr2*m_data%cell_weights(Iz, Ix, Iy)
        stab=stab+stab2
        grad(L1)=grad(L1)+gr2(1)
        grad(L2)=grad(L2)+gr2(2)
    ENDSUBROUTINE

    SUBROUTINE DIFF_SQR(m_data, d,  L1, L2, stab, grad)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: d
        INTEGER, INTENT(IN) :: L1, L2
        REAL(DP), INTENT(OUT) :: stab
        REAL(DP), INTENT(OUT) :: grad(2)
        REAL(DP) :: m1, m2, w
        w=R_ONE/d/d
        m1=m_data%m(L1)
        m2=m_data%m(L2)
        stab=(m1-m2)**2*w
        grad(1)=R_TWO*(m1-m2)*w
        grad(2)=R_TWO*(m2-m1)*w
    ENDSUBROUTINE

    SUBROUTINE DIFF_SQR_3(m_data, d,  L1, L2, L, stab, grad)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: d(2)
        INTEGER, INTENT(IN) :: L1, L2, L
        REAL(DP), INTENT(OUT) :: stab
        REAL(DP), INTENT(OUT) :: grad(3)
        REAL(DP) :: m1, m2, m0, d2(2),w, q
        m1=m_data%m(L1)
        m2=m_data%m(L2)
        m0=m_data%m(L)
        d2=d**2
        w=(d(1)+d(2))*d(1)*d(2)
        w=R_ONE/(w**2)
        q=(d2(2)*m1-d2(1)*m2-(d2(2)-d2(1))*m0)
        stab=q**2*w
        grad(1)=R_TWO*q*w*d2(2)
        grad(2)=-R_TWO*q*w*d2(1)
        grad(3)=R_TWO*(d2(1)-d2(2))*q*w
    ENDSUBROUTINE
#endif

ENDMODULE
