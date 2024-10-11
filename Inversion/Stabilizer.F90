MODULE STABILIZERS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE ARRAYS_UTILITIES
    USE MODEL_DATA_MODULE
    USE MPI_UTILITIES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE RADIAL_DATA_TYPES_MODULE, ONLY: SPH_DOMAIN_SHAPE_TYPE
    USE PROBLEMS_MODULE
    IMPLICIT NONE

    PRIVATE

    INTERFACE CALCULATE_STAB_GRAD_NORM2
        MODULE PROCEDURE CALCULATE_GRAD_NORM2_CART
        MODULE PROCEDURE CALCULATE_GRAD_NORM2_SPH
    ENDINTERFACE

    INTERFACE CALCULATE_STAB_M_NORM2
        MODULE PROCEDURE CALCULATE_M_NORM2
    ENDINTERFACE



    PUBLIC :: CALCULATE_STAB_M_NORM2
    PUBLIC :: CALCULATE_STAB_GRAD_NORM2

    PUBLIC :: CALCULATE_STABILIZER

    PUBLIC :: MULT_STAB_HESSIAN_TO_VECTOR
    PUBLIC :: PREPARE_STAB_WORK_ARRAYS
CONTAINS

    SUBROUTINE CALCULATE_STABILIZER(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        ASSOCIATE(SK=>inv_problem%fwd_problem%run_data%inv_input%Stab_kind, &
                mpi=>inv_problem%fwd_problem%mpi, m_data=>inv_problem%m_data, &
                stab=>inv_problem%stab_val, stab_grad=>inv_problem%stab_grad)
            IF (mpi%pr_grp_index==1) THEN
                SELECTCASE (SK)
                    CASE(STAB_M_DIFF_NORM)
                        CALL CALCULATE_STAB_M_NORM2(m_data, mpi,inv_problem%m0,&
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

        SUBROUTINE CALCULATE_M_NORM2(m_data, mpi, m0, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
            REAL(DP), ALLOCATABLE, INTENT(IN) :: m0(:)
            REAL(DP), INTENT(OUT) :: stab
            REAL(DP), INTENT(OUT) :: grad(:)
            stab=R_ZERO
            IF (mpi%master) THEN
                IF (ALLOCATED(m0)) THEN
                    stab=SUM(ABS(m_data%m-m0)**2*m_data%m_volume)
                    grad=R_TWO*(m_data%m-m0)*m_data%m_volume
                ELSE
                    stab=SUM(ABS(m_data%m)**2*m_data%m_volume)
                    grad=R_TWO*(m_data%m)*m_data%m_volume
                ENDIF
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE CALCULATE_GRAD_NORM2_CART(m_data, mpi, Anomaly, alpha2, stab, grad, m0)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
            TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            REAL(DP), INTENT(IN) :: alpha2(3)
            REAL(DP), INTENT(OUT) :: stab
            REAL(DP), INTENT(OUT) :: grad(:)
            REAL(DP), INTENT(IN), OPTIONAL :: m0(:)
            INTEGER :: I, L
            REAL(DP), ALLOCATABLE :: m_tmp(:)
            INTEGER :: sigma2m

            sigma2m=m_data%sigma2m
            L=SIZE(m_data%m);
            ALLOCATE(m_tmp(L))
            m_tmp=m_data%m
            
            DO I=1,L
                m_data%m(I)=M_TO_LOG_SIGMA(m_data, I)
            ENDDO
           
            IF ( PRESENT(m0)) THEN
                m_data%m=m_data%m-m0
            ENDIF

            m_data%sigma2m=M_AS_LOG_SIGMA
            CALL CALCULATE_GRAD_NORM2_CART_LOG(m_data, mpi, Anomaly, alpha2, stab, grad)

            m_data%sigma2m=sigma2m
            m_data%m=m_tmp
            DO I=1,L
                grad(I)=grad(I)*DER_LOG_SIGMA_BY_M(m_data, I)
            ENDDO
        ENDSUBROUTINE


        SUBROUTINE CALCULATE_LAP_NORM2_CART(m_data, mpi, Anomaly, stab, grad, m0)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
            TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            REAL(DP), INTENT(OUT) :: stab
            REAL(DP), INTENT(OUT) :: grad(:)
            REAL(DP), INTENT(IN), OPTIONAL  :: m0(:)
            INTEGER :: I, L
            REAL(DP), ALLOCATABLE :: m_tmp(:)
            INTEGER :: sigma2m

            sigma2m=m_data%sigma2m
            L=SIZE(m_data%m);
            ALLOCATE(m_tmp(L))
            m_tmp=m_data%m
            DO I=1,L
                m_data%m(I)=M_TO_LOG_SIGMA(m_data, I)
            ENDDO

            IF ( PRESENT(m0)) THEN 
                m_data%m=m_data%m-m0
            ENDIF

            m_data%sigma2m=M_AS_LOG_SIGMA
            CALL CALCULATE_LAP_NORM2_CART_LOG(m_data, mpi, Anomaly, stab, grad)

            m_data%sigma2m=sigma2m
            m_data%m=m_tmp
            DO I=1,L
                grad(I)=grad(I)*DER_LOG_SIGMA_BY_M(m_data, I)
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE CALCULATE_GRAD_NORM2_CART_LOG(m_data, mpi, Anomaly, alpha2, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            REAL(DP), INTENT(IN) :: alpha2(3)
            REAL(DP), INTENT(OUT) :: stab
            REAL(DP), INTENT(OUT) :: grad(:)
            INTEGER :: Ix, Iy, Iz
            stab=R_ZERO
            grad=R_ZERO
            DO Iy=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
                DO Ix=1, Anomaly%Nx
                    DO Iz=1, Anomaly%Nz
                        CALL ADD_DIFF_SQR_ALONG_Z2(m_data, Anomaly,  Iz, Ix, Iy, alpha2(1), stab, grad)
                        CALL ADD_DIFF_SQR_ALONG_X2(m_data, Anomaly,  Iz, Ix, Iy, alpha2(2), stab, grad)
                        CALL ADD_DIFF_SQR_ALONG_Y2(m_data, Anomaly,  Iz, Ix, Iy, alpha2(3), stab, grad)
                    ENDDO
                ENDDO
            ENDDO
            CALL GET_SUM(stab, mpi)
            CALL GET_ARRAY_SUM(grad, mpi)
        ENDSUBROUTINE

        SUBROUTINE CALCULATE_LAP_NORM2_CART_LOG(m_data, mpi, Anomaly, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            REAL(DP), INTENT(OUT) :: stab
            REAL(DP), INTENT(OUT) :: grad(:)
            REAL(DP) :: stab0, stab2
            REAL(DP) :: grad0(-1:1, 3)
            INTEGER :: Ix, Iy, Iz
            INTEGER :: LL(-1:1,3)
            INTEGER :: J1, J2
            stab=R_ZERO
            grad=R_ZERO
            DO Iy=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
                DO Ix=1, Anomaly%Nx
                    DO Iz=1, Anomaly%Nz
                        stab0=R_ZERO
                        grad0=R_ZERO
                        CALL ADD_DIFF2_ALONG_X(m_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_X), LL(:, E_X))
                        CALL ADD_DIFF2_ALONG_Y(m_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_Y), LL(:, E_Y))
                        CALL ADD_DIFF2_ALONG_Z(m_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_Z), LL(:, E_Z))
                        stab2=stab0**2*m_data%cell_weights(Iz, Ix, Iy)
                        grad0=grad0*stab0*m_data%cell_weights(Iz, Ix, Iy)*R_TWO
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

            CALL GET_SUM(stab, mpi)
            CALL GET_ARRAY_SUM(grad, mpi)
        ENDSUBROUTINE
        
        SUBROUTINE MULT_HESSIAN_FOR_LAP_NORM2_CART_LOG_TO_VEC(m_data, mpi, Anomaly,  V_in, V_out)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            REAL(DP), INTENT(IN) :: V_in(:)
            REAL(DP), INTENT(INOUT) :: V_out(:)
            REAL(DP) :: stab0,  q
            REAL(DP) :: grad0(-1:1, 3)
            INTEGER :: LL(-1:1,3)
            INTEGER :: J1, J2
            INTEGER :: Ix, Iy, Iz
            INTEGER :: K0, K
            V_out=R_ZERO
            DO Iy=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
                DO Ix=1, Anomaly%Nx
                    DO Iz=1, Anomaly%Nz
                        grad0=R_ZERO
                        CALL ADD_DIFF2_ALONG_X(m_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_X), LL(:, E_X))
                        CALL ADD_DIFF2_ALONG_Y(m_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_Y), LL(:, E_Y))
                        CALL ADD_DIFF2_ALONG_Z(m_data, Anomaly,  Iz, Ix, Iy, stab0, grad0(:, E_Z), LL(:, E_Z))
                        q=m_data%cell_weights(Iz, Ix, Iy)*R_TWO*SUM(grad0(0, :))
                        DO J2=E_X, E_Z
                            K0=LL(0, J2)
                            IF ( K0  > 0) THEN
                                DO J1=-1, 1
                                    K=LL(J1, J2)
                                    IF (K>0) THEN
                                        V_out(K)=V_out(K)&
                                            +V_in(K0)*q*grad0(J1, J2)
                                    ENDIF
                                ENDDO
                            ENDIF 
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
            CALL GET_ARRAY_SUM(V_out, mpi)
        ENDSUBROUTINE

        SUBROUTINE ADD_DIFF_SQR_ALONG_Z2(m_data, Anomaly,  Iz, Ix, Iy, alpha2, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(IN) :: alpha2
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            INTEGER  :: L1, L2, L, Iz1, Iz2
            REAL(DP) :: d(2)

                
            IF (Anomaly%Nz==1) RETURN

            L=m_data%mask(Iz, Ix, Iy)
            IF (L<=0) RETURN

            Iz1=Iz-1
            Iz2=Iz+1
            d=-R_ONE
            L1=-1
            L2=-1

            IF (Iz1>=1) THEN
                d(1)=(Anomaly%dz(Iz1)+Anomaly%dz(Iz))/R_TWO
                L1=m_data%mask(Iz1, Ix, Iy)
            ENDIF

            IF (Iz2<=Anomaly%Nz) THEN
                d(2)=(Anomaly%dz(Iz2)+Anomaly%dz(Iz))/R_TWO
                L2=m_data%mask(Iz2, Ix, Iy)
            ENDIF

            CALL ADD_DIFF_SQR_INTEGRAL_NUN(m_data, d, L,  L1, L2, Iz, Ix, Iy, alpha2, stab, grad)
        ENDSUBROUTINE

        SUBROUTINE ADD_DIFF2_ALONG_Z(m_data, Anomaly,  Iz, Ix, Iy, stab, grad, LL)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            INTEGER,  INTENT(OUT) :: LL(-1:1)
            INTEGER  :: L1, L2, L, Iz1, Iz2
            REAL(DP) :: d(-1:1)

               
            LL=-1 
            IF (Anomaly%Nz==1) RETURN

            L=m_data%mask(Iz, Ix, Iy)
            IF (L<=0) RETURN

            Iz1=Iz-1
            Iz2=Iz+1
            d=-R_ONE
            L1=-1
            L2=-1
            d(0)=Anomaly%dz(Iz)
            IF (Iz1>=1) THEN
                d(-1)=(Anomaly%dz(Iz1)+Anomaly%dz(Iz))/R_TWO
                L1=m_data%mask(Iz1, Ix, Iy)
            ENDIF

            IF (Iz2<=Anomaly%Nz) THEN
                d(1)=(Anomaly%dz(Iz2)+Anomaly%dz(Iz))/R_TWO
                L2=m_data%mask(Iz2, Ix, Iy)
            ENDIF

            LL(-1)=L1
            LL(0)=L
            LL(1)=L2

            CALL DIFF2_NUN(m_data, d, L,  L1, L2, stab, grad)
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


        SUBROUTINE ADD_DIFF_SQR_INTEGRAL_NUN(m_data, d, L,  L1, L2,  Iz, Ix, Iy, alpha2, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            REAL(DP), INTENT(IN) :: d(2)
            INTEGER, INTENT(IN) :: L1, L2, L, Iz, Ix, Iy
            REAL(DP), INTENT(IN) :: alpha2
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            REAL(DP) ::  stab2, gr2(-1:1), w0
            w0=m_data%cell_weights(Iz, Ix, Iy)
            CALL  DIFF_SQR_NUN(m_data, d, w0,  L, L1, L2, stab2, gr2)
            stab2=stab2*alpha2
            gr2=gr2*alpha2

            stab=stab+stab2
            IF (L1>0) grad(L1)=grad(L1)+gr2(-1)
            IF (L2>0) grad(L2)=grad(L2)+gr2(1)
            IF (L>0) grad(L)=grad(L)+gr2(0)
        ENDSUBROUTINE

        SUBROUTINE DIFF_SQR_NUN(m_data, d, w0, L,  L1, L2, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            REAL(DP), INTENT(IN) :: d(2), w0
            INTEGER, INTENT(IN) :: L,  L1, L2
            REAL(DP), INTENT(OUT) :: stab
            REAL(DP), INTENT(OUT) :: grad(-1:1)
            REAL(DP) :: m, m1, m2, w(2)
            w=w0/d/d
            stab=R_ZERO
            grad=R_ZERO
            m=m_data%m(L)

            IF (L1>0) THEN
               m1=m_data%m(L1)
               stab=stab+(m-m1)**2*w(1)/R_TWO
               grad(-1)=(m1-m)*w(1)
               grad(0)=grad(0)+(m-m1)*w(1)
            ENDIF

            IF (L2>0) THEN
               m2=m_data%m(L2)
               stab=stab+(m-m2)**2*w(2)/R_TWO
               grad(1)=(m2-m)*w(2)
               grad(0)=grad(0)+(m-m2)*w(2)
            ENDIF

        ENDSUBROUTINE

        SUBROUTINE DIFF2_NUN(m_data, d, L,  L1, L2, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            REAL(DP), INTENT(IN) :: d(-1:1)
            INTEGER, INTENT(IN) :: L,  L1, L2
            REAL(DP), INTENT(OUT) :: stab
            REAL(DP), INTENT(OUT) :: grad(-1:1)
            REAL(DP) :: m, m1, m2, d1, d2
            stab=R_ZERO
            grad=R_ZERO
            m=m_data%m(L)
            d1=R_ZERO
            d2=R_ZERO
            IF (L1>0) THEN
               m1=m_data%m(L1)
               d1=(m-m1)/d(-1) 
               grad(-1)=R_ONE/d(-1)/d(0)
            ENDIF

            IF (L2>0) THEN
               m2=m_data%m(L2)
               d2=(m2-m)/d(1)  
               grad(1)=R_ONE/d(1)/d(0)
            ENDIF
            
            stab=(d2-d1)/d(0)
            grad(0)=-(grad(1)+grad(-1))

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


        SUBROUTINE ADD_DIFF2_ALONG_X(m_data, Anomaly,  Iz, Ix, Iy, stab, grad, LL)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            INTEGER,  INTENT(OUT) :: LL(-1:1)
            INTEGER  :: L1, L2, L
            INTEGER  :: Ix1, Ix2 
            REAL(DP) :: d(3)
            L=m_data%mask(Iz, Ix, Iy)
            LL=-1
            IF (L<=0) RETURN
            Ix1=Ix-1
            Ix2=Ix+1
            d=Anomaly%dx
            L1=-1
            L2=-1
            IF (Ix1>=1) THEN
                L1=m_data%mask(Iz, Ix1, Iy)
            ENDIF

            IF (Ix2<=Anomaly%Nx) THEN
                L2=m_data%mask(Iz, Ix2, Iy)
            ENDIF

            LL(-1)=L1
            LL(0)=L
            LL(1)=L2
            CALL DIFF2_NUN(m_data, d, L, L1, L2, stab, grad)
        ENDSUBROUTINE

        SUBROUTINE ADD_DIFF_SQR_ALONG_X2(m_data, Anomaly,  Iz, Ix, Iy, alpha2, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(IN) :: alpha2
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            INTEGER  :: L1, L2, L
            INTEGER  :: Ix1, Ix2 
            REAL(DP) :: d(2)
            L=m_data%mask(Iz, Ix, Iy)
            IF (L<=0) RETURN
            Ix1=Ix-1
            Ix2=Ix+1
            d=Anomaly%dx
            L1=0
            L2=0
            IF (Ix1>=1) THEN
                L1=m_data%mask(Iz, Ix1, Iy)
            ENDIF

            IF (Ix2<=Anomaly%Nx) THEN
                L2=m_data%mask(Iz, Ix2, Iy)
            ENDIF

            CALL ADD_DIFF_SQR_INTEGRAL_NUN(m_data, d, L,  L1, L2, Iz, Ix, Iy, alpha2, stab, grad)
        ENDSUBROUTINE

        SUBROUTINE ADD_DIFF_SQR_ALONG_Y2(m_data, Anomaly,  Iz, Ix, Iy, alpha2, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(IN) :: alpha2
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            INTEGER  :: L1, L2, L, Iy1, Iy2
            REAL(DP) :: d(2)
            L=m_data%mask(Iz, Ix, Iy)
            IF (L<=0) RETURN
            L1=0
            L2=0
            Iy1=Iy-1
            Iy2=Iy+1
            d=Anomaly%dy

            IF (Iy1>=1) THEN
                L1=GET_L_FOR_PREV_Iy(m_data, Iz, Ix, Iy)
            ENDIF

            IF (Iy2<=Anomaly%Ny) THEN
                L2=GET_L_FOR_NEXT_Iy(m_data, Iz, Ix, Iy)
            ENDIF
            
            CALL ADD_DIFF_SQR_INTEGRAL_NUN(m_data, d, L, L1, L2, Iz, Ix, Iy, alpha2, stab, grad)
        ENDSUBROUTINE

        SUBROUTINE ADD_DIFF2_ALONG_Y(m_data, Anomaly,  Iz, Ix, Iy, stab, grad, LL)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            INTEGER,  INTENT(OUT) :: LL(-1:1)
            INTEGER  :: L1, L2, L, Iy1, Iy2
            REAL(DP) :: d(3)
            LL=-1
            L=m_data%mask(Iz, Ix, Iy)
            IF (L<=0) RETURN
            L1=0
            L2=0
            Iy1=Iy-1
            Iy2=Iy+1
            d=Anomaly%dy

            IF (Iy1>=1) THEN
                L1=GET_L_FOR_PREV_Iy(m_data, Iz, Ix, Iy)
            ENDIF

            IF (Iy2<=Anomaly%Ny) THEN
                L2=GET_L_FOR_NEXT_Iy(m_data, Iz, Ix, Iy)
            ENDIF
            LL(-1)=L1
            LL(0)=L
            LL(1)=L2
            
            CALL DIFF2_NUN(m_data, d, L,  L1, L2, stab, grad)
        ENDSUBROUTINE

        SUBROUTINE MULT_STAB_HESSIAN_TO_VECTOR(inv_problem)
            TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
            ASSOCIATE(SK=>inv_problem%fwd_problem%run_data%inv_input%Stab_kind, &
                    mpi=>inv_problem%fwd_problem%mpi, m_data=>inv_problem%m_data, &
                    Anomaly=>inv_problem%fwd_problem%run_data%CART_Anomaly, &
                    stab=>inv_problem%stab_val, stab_grad=>inv_problem%stab_grad, &
                    stab_work=>inv_problem%st_work)
                IF (mpi%pr_grp_index==1) THEN
                    stab_work%work_in=stab_work%work_in*stab_work%d1log_sig
                    stab_work%work_out=R_ZERO

                    SELECTCASE (SK)
                        CASE(STAB_GRAD_NORM, STAB_GRAD_INIT_NORM)
                            CALL MULT_HESSIAN_FOR_GRAD_NORM2_CART_LOG_TO_VEC(m_data, mpi, &
                                Anomaly, &
                                stab_work%opt_values, stab_work%work_in, stab_work%work_out)
                        CASE(STAB_LAP_NORM, STAB_LAP_INIT_NORM)
                            CALL MULT_HESSIAN_FOR_LAP_NORM2_CART_LOG_TO_VEC(m_data, mpi, &
                                Anomaly, &
                                stab_work%work_in, stab_work%work_out)
                        CASE DEFAULT
                            CALL PRINTF_ERR("HESSIAN CALCULATION IS UNSUPPORTED FOR THE GRADIENT TYPE: ", SK)
                            STOP 26 
                    ENDSELECT 
                    
                    stab_work%work_out=stab_work%work_out*stab_work%d1log_sig
                    stab_work%work_out=stab_work%work_out+stab_work%grad_c*stab_work%work_in
                    stab_work%work_out=stab_work%work_out*inv_problem%stab_params(2, SK)
                ENDIF
            END ASSOCIATE
        ENDSUBROUTINE

        SUBROUTINE PREPARE_STAB_WORK_ARRAYS(inv_problem)
            TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
            INTEGER :: I
            REAL(DP) :: tmp
            CALL ALLOCATE_SAME_SHAPE(inv_problem%stab_grad, inv_problem%st_work%work_in)
            CALL ALLOCATE_SAME_SHAPE(inv_problem%stab_grad, inv_problem%st_work%work_out)
            CALL ALLOCATE_SAME_SHAPE(inv_problem%stab_grad, inv_problem%st_work%d1log_sig)
            CALL ALLOCATE_SAME_SHAPE(inv_problem%stab_grad, inv_problem%st_work%d2log_sig)
            CALL ALLOCATE_SAME_SHAPE(inv_problem%stab_grad, inv_problem%st_work%grad_c)

            ASSOCIATE(SK=>inv_problem%fwd_problem%run_data%inv_input%Stab_kind, &
                    mpi=>inv_problem%fwd_problem%mpi, m_data=>inv_problem%m_data, &
                    stab=>inv_problem%stab_val, stab_grad=>inv_problem%stab_grad, &
                    stab_work=>inv_problem%st_work)
                DO I=1, SIZE(stab_grad)
                    stab_work%d1log_sig(I)=DER_LOG_SIGMA_BY_M(m_data, I)
                ENDDO
                DO I=1, SIZE(stab_grad)
                    tmp=stab_work%d1log_sig(I)
                    stab_work%grad_c(I)=stab_grad(I)/tmp/tmp&
                        *SECOND_DER_LOG_SIGMA_BY_M(m_data, I)&
                        /inv_problem%stab_params(2, SK)
                ENDDO
                IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
                    stab_work%d1log_sig=stab_work%d1log_sig*m_data%m_weights
                ENDIF
                
            END ASSOCIATE
        ENDSUBROUTINE



        SUBROUTINE MULT_HESSIAN_GRAD_NORM2_CART_CORR(m_data, mpi, Anomaly, stab_work)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
            TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            TYPE(STABILIZER_WORK_ARRAYS), INTENT(INOUT) :: stab_work

            stab_work%work_in=stab_work%work_in*stab_work%d1log_sig
            stab_work%work_out=R_ZERO
            CALL MULT_HESSIAN_FOR_GRAD_NORM2_CART_LOG_TO_VEC(m_data, mpi, Anomaly, &
                stab_work%opt_values, stab_work%work_in, stab_work%work_out)

            stab_work%work_out=stab_work%work_out*stab_work%d1log_sig
            stab_work%work_out=stab_work%work_out+stab_work%grad_c*stab_work%work_in
        ENDSUBROUTINE


        SUBROUTINE MULT_HESSIAN_FOR_GRAD_NORM2_CART_LOG_TO_VEC(m_data, mpi, Anomaly, alpha2, V_in, V_out)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            REAL(DP), INTENT(IN) :: alpha2(3)
            REAL(DP), INTENT(IN) :: V_in(:)
            REAL(DP), INTENT(INOUT) :: V_out(:)
            INTEGER :: Ix, Iy, Iz
            V_out=R_ZERO
            DO Iy=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
                DO Ix=1, Anomaly%Nx
                    DO Iz=1, Anomaly%Nz
                        CALL MULT_HESS_PART_Z(m_data, Anomaly,  Iz, Ix, Iy, alpha2(1), V_in, V_out)
                        CALL MULT_HESS_PART_X(m_data, Anomaly,  Iz, Ix, Iy, alpha2(2), V_in, V_out)
                        CALL MULT_HESS_PART_Y(m_data, Anomaly,  Iz, Ix, Iy, alpha2(3), V_in, V_out)
                    ENDDO
                ENDDO
            ENDDO
            CALL GET_ARRAY_SUM(V_out, mpi)
        ENDSUBROUTINE

        SUBROUTINE MULT_HESS_PART_Z(m_data, Anomaly,  Iz, Ix, Iy, alpha2, V_in, V_out)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(IN) :: alpha2
            REAL(DP), INTENT(IN) :: V_in(:)
            REAL(DP), INTENT(INOUT) :: V_out(:)
            INTEGER  :: L1, L2, L, Iz1, Iz2
            REAL(DP) :: d(2), w0


            IF (Anomaly%Nz==1) RETURN

            L=m_data%mask(Iz, Ix, Iy)
            IF (L<=0) RETURN

            Iz1=Iz-1
            Iz2=Iz+1
            d=-R_ONE
            L1=-1
            L2=-1

            IF (Iz1>=1) THEN
                d(1)=(Anomaly%dz(Iz1)+Anomaly%dz(Iz))/R_TWO
                L1=m_data%mask(Iz1, Ix, Iy)
            ENDIF

            IF (Iz2<=Anomaly%Nz) THEN
                d(2)=(Anomaly%dz(Iz2)+Anomaly%dz(Iz))/R_TWO
                L2=m_data%mask(Iz2, Ix, Iy)
            ENDIF
            w0=m_data%cell_weights(Iz, Ix, Iy)
            w0=w0*alpha2
            CALL MULT_HESSIAN_PART(d, w0, L,  L1, L2, V_in, V_out)

        ENDSUBROUTINE

        SUBROUTINE MULT_HESS_PART_X(m_data, Anomaly,  Iz, Ix, Iy, alpha2, V_in, V_out)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(IN) :: alpha2
            REAL(DP), INTENT(IN) :: V_in(:)
            REAL(DP), INTENT(INOUT) :: V_out(:)
            INTEGER  :: L1, L2, L
            INTEGER  :: Ix1, Ix2 
            REAL(DP) :: d(2), w0
            L=m_data%mask(Iz, Ix, Iy)
            IF (L<=0) RETURN
            Ix1=Ix-1
            Ix2=Ix+1
            d=Anomaly%dx
            L1=-1
            L2=-1
            IF (Ix1>=1) THEN
                L1=m_data%mask(Iz, Ix1, Iy)
            ENDIF

            IF (Ix2<=Anomaly%Nx) THEN
                L2=m_data%mask(Iz, Ix2, Iy)
            ENDIF


            w0=m_data%cell_weights(Iz, Ix, Iy)
            w0=w0*alpha2
            CALL MULT_HESSIAN_PART(d, w0, L,  L1, L2, V_in, V_out)
        ENDSUBROUTINE

        SUBROUTINE MULT_HESS_PART_Y(m_data, Anomaly,  Iz, Ix, Iy, alpha2, V_in, V_out)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(IN) :: alpha2
            REAL(DP), INTENT(IN) :: V_in(:)
            REAL(DP), INTENT(INOUT) :: V_out(:)
            INTEGER  :: L1, L2, L, Iy1, Iy2
            REAL(DP) :: d(2), w0
            L=m_data%mask(Iz, Ix, Iy)
            IF (L<=0) RETURN
            L1=-1
            L2=-1
            Iy1=Iy-1
            Iy2=Iy+1
            d=Anomaly%dy

            IF (Iy1>=1) THEN
                L1=GET_L_FOR_PREV_Iy(m_data, Iz, Ix, Iy)
            ENDIF

            IF (Iy2<=Anomaly%Ny) THEN
                L2=GET_L_FOR_NEXT_Iy(m_data, Iz, Ix, Iy)
            ENDIF

            w0=m_data%cell_weights(Iz, Ix, Iy)
            w0=w0*alpha2
            CALL MULT_HESSIAN_PART(d, w0, L,  L1, L2, V_in, V_out)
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


ENDMODULE
