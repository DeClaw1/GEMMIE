MODULE STABILIZERS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE ARRAYS_UTILITIES
    USE MODEL_DATA_MODULE
    USE MPI_UTILITIES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE RADIAL_DATA_TYPES_MODULE, ONLY: SPH_DOMAIN_SHAPE_TYPE
    IMPLICIT NONE

    PRIVATE

    INTERFACE CALCULATE_STAB_GRAD_NORM2
        MODULE PROCEDURE CALCULATE_GRAD_NORM2_CART
        MODULE PROCEDURE CALCULATE_GRAD_NORM2_SPH
    ENDINTERFACE

    INTERFACE CALCULATE_STAB_MIN_GRAD_SUPPORT
        MODULE PROCEDURE CALCULATE_MIN_GRAD_SUPPORT_CART
    ENDINTERFACE

    INTERFACE CALCULATE_STAB_M_NORM2
        MODULE PROCEDURE CALCULATE_M_NORM2
    ENDINTERFACE


    PUBLIC :: CALCULATE_STAB_M_NORM2

    PUBLIC :: CALCULATE_STAB_GRAD_NORM2
    PUBLIC :: CALCULATE_STAB_MIN_GRAD_SUPPORT
CONTAINS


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


        SUBROUTINE CALCULATE_GRAD_NORM2_CART(m_data, mpi, Anomaly, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            REAL(DP), INTENT(OUT) :: stab
            REAL(DP), INTENT(OUT) :: grad(:)
            INTEGER :: Ix, Iy, Iz
            stab=R_ZERO
            grad=R_ZERO
            DO Iy=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
                DO Ix=1, Anomaly%Nx
                    DO Iz=1, Anomaly%Nz
                        CALL ADD_DIFF_SQR_ALONG_Z(m_data, Anomaly,  Iz, Ix, Iy, stab, grad)
                        CALL ADD_DIFF_SQR_ALONG_X(m_data, Anomaly,  Iz, Ix, Iy, stab, grad)
                        CALL ADD_DIFF_SQR_ALONG_Y(m_data, Anomaly,  Iz, Ix, Iy, stab, grad)
                    ENDDO
                ENDDO
            ENDDO

            CALL GET_SUM_AT_MASTER(stab, mpi)
            CALL GET_SUM_AT_MASTER(grad, mpi)
        ENDSUBROUTINE

        SUBROUTINE CALCULATE_MIN_GRAD_SUPPORT_CART(m_data, mpi, Anomaly, beta2, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            REAL(DP), INTENT(IN) :: beta2
            REAL(DP), INTENT(OUT) :: stab
            REAL(DP), INTENT(OUT) :: grad(:)
            REAL(DP) :: stab0(3), st
            REAL(DP) :: gr(2,2), grz(3)
            INTEGER :: LL(2,2)
            INTEGER :: LLz(3)
            INTEGER :: Ix, Iy, Iz, I, J
            stab=R_ZERO
            grad=R_ZERO
            DO Iy=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
                DO Ix=1, Anomaly%Nx
                    DO Iz=1, Anomaly%Nz
                        stab0=R_ZERO
                        gr=R_ZERO
                        grz=R_ZERO
                        CALL ADD_DIFF_SQR_ALONG_Z(m_data, Anomaly,  Iz, Ix, Iy, stab0(1), grz, LLz)
                        CALL ADD_DIFF_SQR_ALONG_X(m_data, Anomaly,  Iz, Ix, Iy, stab0(2), gr(:,1), LL(:,1))
                        CALL ADD_DIFF_SQR_ALONG_Y(m_data, Anomaly,  Iz, Ix, Iy, stab0(3), gr(:,2), LL(:,2))
                        st=SUM(stab0)
                        stab=stab+(st/(st+beta2))*m_data%cell_volume(Iz, Ix, Iy)
                        gr=gr*beta2/((st+beta2)**2)*m_data%cell_volume(Iz, Ix, Iy)
                        grz=grz*beta2/((st+beta2)**2)*m_data%cell_volume(Iz, Ix, Iy)
                        DO I=1,2
                            DO J=1,2
                                IF (LL(J,I)>0) THEN
                                    grad(LL(J,I))=grad(LL(J,I))+gr(J,I)
                                ENDIF
                            ENDDO
                        ENDDO
                        DO J=1,3
                            IF (LLz(J)>0) THEN
                                grad(LLz(J))=grad(LLz(J))+grz(J)
                            ENDIF
                        ENDDO

                    ENDDO
                ENDDO
            ENDDO

            CALL GET_SUM_AT_MASTER(stab, mpi)
            CALL GET_SUM_AT_MASTER(grad, mpi)
        ENDSUBROUTINE
        SUBROUTINE ADD_DIFF_SQR_ALONG_Z(m_data, Anomaly,  Iz, Ix, Iy, stab, grad, LL)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            INTEGER, OPTIONAL, INTENT(OUT) :: LL(3)
            INTEGER  :: L1, L2, L
            REAL(DP) :: d, d2(2)
            LOGICAL :: cent_diff

            IF ( PRESENT(LL))  LL=0
                
            IF (Anomaly%Nz==1) RETURN
            L=m_data%mask(Iz, Ix, Iy)
            cent_diff=.FALSE.
            IF (L<=0) RETURN

            IF (Iz==1) THEN
                d=(Anomaly%dz(Iz)+Anomaly%dz(Iz+1))/R_TWO
                L1=L
                L2=m_data%mask(Iz+1, Ix, Iy)
                IF (L2<=0) RETURN
            ELSEIF (Iz==Anomaly%Nz) THEN
                d=(Anomaly%dz(Iz-1)+Anomaly%dz(Iz))/R_TWO
                L1=m_data%mask(Iz-1, Ix, Iy)
                L2=L
                IF (L1<=0) RETURN
            ELSE
                L1=m_data%mask(Iz-1, Ix, Iy)
                L2=m_data%mask(Iz+1, Ix, Iy)
                IF (L1>0 .AND. L2 >0) THEN
                    d=(Anomaly%dz(Iz-1)+Anomaly%dz(Iz+1))/R_TWO&
                        +Anomaly%dz(Iz)
                    cent_diff=.TRUE.
                ELSEIF (L1<=0 .AND. L2>0) THEN
                    d=(Anomaly%dz(Iz)+Anomaly%dz(Iz+1))/R_TWO
                    L1=L
                ELSEIF (L1>0 .AND. L2<=0) THEN
                    d=(Anomaly%dz(Iz-1)+Anomaly%dz(Iz))/R_TWO
                    L2=L
                ELSE
                    RETURN
                ENDIF
            ENDIF

            IF (cent_diff) THEN
                d2(1)=(Anomaly%dz(Iz)+Anomaly%dz(Iz+1))/R_TWO
                d2(2)=(Anomaly%dz(Iz)+Anomaly%dz(Iz-1))/R_TWO
                IF (.NOT. PRESENT(LL))  THEN
                    CALL ADD_DIFF_SQR_INTEGRAL_3(m_data, d2, L1, L2, L, Iz, Ix, Iy, stab, grad)
                ELSE
                    CALL DIFF_SQR_3(m_data, d2,  L1, L2, L, stab, grad)
                    LL(1)=L1
                    LL(2)=L2
                    LL(3)=L
                ENDIF
            ELSE
                IF (.NOT. PRESENT(LL))  THEN
                    CALL ADD_DIFF_SQR_INTEGRAL(m_data, d,  L1, L2, Iz, Ix, Iy, stab, grad)
                ELSE
                    CALL DIFF_SQR(m_data, d,  L1, L2, stab, grad(1:2))
                    grad(3)=R_ZERO
                    LL(1)=L1
                    LL(2)=L2
                    LL(3)=0
                ENDIF
            ENDIF
        ENDSUBROUTINE


        SUBROUTINE ADD_DIFF_SQR_INTEGRAL(m_data, d,  L1, L2,  Iz, Ix, Iy, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            REAL(DP), INTENT(IN) :: d
            INTEGER, INTENT(IN) :: L1, L2, Iz, Ix, Iy
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            REAL(DP) ::  stab2, gr2(2)
            CALL  DIFF_SQR(m_data, d,  L1, L2, stab2, gr2)
            stab2=stab2*m_data%cell_volume(Iz, Ix, Iy)
            gr2=gr2*m_data%cell_volume(Iz, Ix, Iy)
            stab=stab+stab2
            grad(L1)=grad(L1)+gr2(1)
            grad(L2)=grad(L2)+gr2(2)
        ENDSUBROUTINE

        SUBROUTINE ADD_DIFF_SQR_INTEGRAL_3(m_data, d,  L1, L2, L,  Iz, Ix, Iy, stab, grad)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            REAL(DP), INTENT(IN) :: d(2)
            INTEGER, INTENT(IN) :: L1, L2, L, Iz, Ix, Iy
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            REAL(DP) ::  stab2, gr2(3)
            CALL  DIFF_SQR_3(m_data, d,  L1, L2, L, stab2, gr2)
            stab2=stab2*m_data%cell_volume(Iz, Ix, Iy)
            gr2=gr2*m_data%cell_volume(Iz, Ix, Iy)
            stab=stab+stab2
            grad(L1)=grad(L1)+gr2(1)
            grad(L2)=grad(L2)+gr2(2)
            grad(L)=grad(L)+gr2(3)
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

        SUBROUTINE ADD_DIFF_SQR_ALONG_X(m_data, Anomaly,  Iz, Ix, Iy, stab, grad, LL)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            INTEGER, OPTIONAL, INTENT(OUT) :: LL(2)
            INTEGER  :: L1, L2, L
            REAL(DP) :: d
            IF ( PRESENT(LL))  LL=0
            L=m_data%mask(Iz, Ix, Iy)
            IF (L<=0) RETURN

            IF (Ix==1) THEN
                L1=L
                d=Anomaly%dx
                L2=m_data%mask(Iz, Ix+1, Iy)
                IF (L2<=0) RETURN
            ELSEIF (Ix==Anomaly%Nx) THEN
                L2=L
                d=Anomaly%dx
                L1=m_data%mask(Iz, Ix-1, Iy)
                IF (L1<=0) RETURN
            ELSE
                L1=m_data%mask(Iz, Ix-1, Iy)
                L2=m_data%mask(Iz, Ix+1, Iy)
                IF (L1>0 .AND. L2 >0) THEN
                    d=R_TWO*Anomaly%dx
                ELSEIF (L1<=0 .AND. L2>0) THEN
                    d=Anomaly%dx
                    L1=L
                ELSEIF (L1>0 .AND. L2<=0) THEN
                    d=Anomaly%dx
                    L2=L
                ELSE
                    RETURN
                ENDIF
            ENDIF

            IF (.NOT. PRESENT(LL))  THEN
                CALL ADD_DIFF_SQR_INTEGRAL(m_data, d,  L1, L2, Iz, Ix, Iy, stab, grad)
            ELSE
                CALL DIFF_SQR(m_data, d,  L1, L2, stab, grad)
                LL(1)=L1
                LL(2)=L2
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE ADD_DIFF_SQR_ALONG_Y(m_data, Anomaly,  Iz, Ix, Iy, stab, grad, LL)
            TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
            TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
            INTEGER, INTENT(IN) :: Iz, Ix, Iy
            REAL(DP), INTENT(INOUT) :: stab
            REAL(DP), INTENT(INOUT) :: grad(:)
            INTEGER, OPTIONAL, INTENT(OUT) :: LL(2)
            INTEGER  :: L1, L2, L
            REAL(DP) :: d
            IF ( PRESENT(LL))  LL=0
            L=m_data%mask(Iz, Ix, Iy)
            IF (L<=0) RETURN

            IF (Iy==1) THEN
                L1=L
                d=Anomaly%dy
                L2=GET_L_FOR_NEXT_Iy(m_data, Iz, Ix, Iy)
                IF (L2<=0) RETURN
            ELSEIF (Iy==Anomaly%Ny) THEN
                L2=L
                d=Anomaly%dy
                L1=GET_L_FOR_PREV_Iy(m_data, Iz, Ix, Iy)
                IF (L1<=0) RETURN
            ELSE
                L1=GET_L_FOR_PREV_Iy(m_data, Iz, Ix, Iy)
                L2=GET_L_FOR_NEXT_Iy(m_data, Iz, Ix, Iy)
                IF (L1>0 .AND. L2 >0) THEN
                    d=R_TWO*Anomaly%dy
                ELSEIF (L1<=0 .AND. L2>0) THEN
                    d=Anomaly%dy
                    L1=L
                ELSEIF (L1>0 .AND. L2<=0) THEN
                    d=Anomaly%dy
                    L2=L
                ELSE
                    RETURN
                ENDIF
            ENDIF
            
            IF (.NOT. PRESENT(LL))  THEN

                CALL ADD_DIFF_SQR_INTEGRAL(m_data, d,  L1, L2, Iz, Ix, Iy, stab, grad)
            ELSE
                CALL DIFF_SQR(m_data, d,  L1, L2, stab, grad)
                LL(1)=L1
                LL(2)=L2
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
            REAL(DP) :: d, dr

            IF (Anomaly%Nr==1) RETURN
            L=m_data%mask(Ir, Itheta, Iphi)
            IF (L<=0) RETURN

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
            CALL ADD_DIFF_SQR_INTEGRAL(m_data, d,  L1, L2, Ir, Itheta, Iphi, stab, grad)
        ENDSUBROUTINE

ENDMODULE
