MODULE MODEL_DATA_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE

    USE MPI_UTILITIES_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE RECEIVERS_UTILS_MODULE
    USE ARRAYS_UTILITIES
    USE MASK_MODULE
    USE RESPONSES_IO
    USE MODIFIED_FUNCTIONS_MODULE
    USE CARTESIAN_DATA_TYPES

    IMPLICIT NONE
    PRIVATE

    REAL(DP), PARAMETER :: min_sigma=1e-6_DP
    REAL(DP), PARAMETER :: max_sigma=1e1_DP

    CHARACTER(len=*), PUBLIC, PARAMETER :: M_NAME="M_values"
    CHARACTER(len=*), PUBLIC, PARAMETER :: M_REF_NAME="M_reference"
    CHARACTER(len=*), PUBLIC, PARAMETER :: SW_NAME="Stab_Weight"
    CHARACTER(len=*), PUBLIC, PARAMETER :: MGRAD_NAME="Grad_MF"
    CHARACTER(len=*), PUBLIC, PARAMETER :: TFGRAD_NAME="Grad_TF"

    CHARACTER(len=*), PUBLIC, PARAMETER :: MAX_M_NAME="MAX_M"
    CHARACTER(len=*), PUBLIC, PARAMETER :: MIN_M_NAME="MIN_M"
    CHARACTER(len=*), PUBLIC, PARAMETER :: M_WEIGHTS_NAME="M_SCALE"

    CHARACTER(len=*), PUBLIC, PARAMETER :: MAX_SIGMA_NAME="MAX_SIGMA"
    CHARACTER(len=*), PUBLIC, PARAMETER :: MIN_SIGMA_NAME="MIN_SIGMA"

    CHARACTER(len=*), PUBLIC, PARAMETER :: MISFIT_NAME="Misfit"
    CHARACTER(len=*), PUBLIC, PARAMETER :: Iter_NAME="N_iter"

    CHARACTER(len=*), PUBLIC, PARAMETER :: Sig0_NAME="Sigma_0"
    CHARACTER(len=*), PUBLIC, PARAMETER :: Sig2M_NAME="M_by_Sigma"
    CHARACTER(len=*), PUBLIC,  PARAMETER :: Siga_NAME=HDF5_COND_NAME

    TYPE MODEL_DOMAIN_TYPE
        INTEGER :: L=-1 ! SIZE(m) 
        REAL(DP), ALLOCATABLE :: m(:)
        INTEGER,  ALLOCATABLE :: mask(:,:,:) !sigma(Iz,Ix, Iy)=F((m(mask(Iz, Ix, Iy)))
        REAL(DP), ALLOCATABLE :: sigb(:), siga(:,:,:)
        !------------------------- FOR DISTRIBUTED SOLVER ---------------------------!
        INTEGER,  ALLOCATABLE :: mask_nb(:,:,:) 
        REAL(DP),  ALLOCATABLE :: siga_nb(:,:,:) 
        !---------------------------------------------------------------------------!
        REAL(DP), ALLOCATABLE :: cell_volume(:,:,:)
        REAL(DP), ALLOCATABLE :: cell_weights(:,:,:) !for weighted stabilizers
        REAL(DP), ALLOCATABLE :: m_volume(:)
        REAL(DP), ALLOCATABLE :: m_weights(:) !Rescaling
        REAL(DP) :: sigma0=R_ONE
        REAL(DP) :: min_m=LOG(min_sigma), max_m=LOG(max_sigma)
        REAL(DP) :: sigma_min_max(2)=[HUGE(R_ONE), -HUGE(R_ONE)]
        REAL(DP), ALLOCATABLE :: l_bnd(:), u_bnd(:)
        INTEGER :: sigma2m=M_AS_LOG_SIGMA
    ENDTYPE

    TYPE BND_TYPE
        REAL(DP), ALLOCATABLE :: val(:)
        LOGICAL :: IS_SIGMA=.FALSE.
    ENDTYPE


    INTEGER, PUBLIC, PARAMETER :: Next_Y=2
    INTEGER, PUBLIC, PARAMETER :: Prev_Y=1

    INTEGER, PUBLIC, PARAMETER :: MASK_FIX=-1

    INTERFACE SIGMA_BY_M
        MODULE PROCEDURE Sigma_By_M_ALL
        MODULE PROCEDURE Sigma_By_M_index
    ENDINTERFACE

    INTERFACE M_TO_LOG_SIGMA
        MODULE PROCEDURE M_TO_LOG_SIGMA_1 
        MODULE PROCEDURE M_TO_LOG_SIGMA_2 
    ENDINTERFACE

    INTERFACE LOAD_MODEL_DATA
        MODULE PROCEDURE LOAD_MODEL_DATA_FNAME
        MODULE PROCEDURE LOAD_MODEL_DATA_FID
    ENDINTERFACE 

    INTERFACE UPDATE_SIGMA
        MODULE PROCEDURE UPDATE_SIGMA1
        MODULE PROCEDURE UPDATE_SIGMA2
    ENDINTERFACE 

    PUBLIC :: MODEL_DOMAIN_TYPE, LOAD_MODEL_DATA, SAVE_MODEL_DATA
    PUBLIC :: CALL_M_VALS_BY_SIGMA_AVERAGING, Calc_M_by_Sigma_LOG
    PUBLIC :: Sigma_By_M, Diff_Sigma_By_M, GET_M_BY_SIGMA, UPDATE_SIGMA
    PUBLIC :: SAVE_M_DATA, SAVE_INVERSION_DATA, SAVE_MASK
    PUBLIC :: SAVE_CONDUCTIVITY_DATA, LOAD_M_VALUES_BY_FNAME
    PUBLIC :: GET_L_FOR_NEXT_Iy, GET_L_FOR_PREV_Iy
    PUBLIC :: M_TO_LOG_SIGMA, DER_LOG_SIGMA_BY_M, M_TO_SIGMA
    PUBLIC :: CALC_LOG_SIGMA_REF
    PUBLIC :: M_2_M_DATA, SIGMA_TO_M, UPDATE_M_BY_Sigma
    PUBLIC :: Diff2_Sigma_By_M2

    PUBLIC :: SAVE_GRADIENT_DATA

    PUBLIC :: LR_TRANSFORM_INV, LR_TRANSFORM_FWD 
    PUBLIC :: LR_TRANSFORM_INV_DER_X, LR_TRANSFORM_INV_DER_V
    PUBLIC :: RESCALE_M_BY_DEPTHS
    PUBLIC :: PRINT_M_PARAMETRIZATION
    PUBLIC :: SECOND_DER_LOG_SIGMA_BY_M
    PUBLIC :: CMP_M_VALS
    PUBLIC :: CMP_CONDUCTIVITIES
CONTAINS

    SUBROUTINE CALL_M_VALS_BY_SIGMA_AVERAGING(siga, siga_max, siga_min, m_data)
        REAL(DP), INTENT(IN) :: siga(1:,1:, 1:)
        REAL(DP), ALLOCATABLE, INTENT(IN) :: siga_max(:,:, :)
        REAL(DP), ALLOCATABLE, INTENT(IN) :: siga_min(:,:, :)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), ALLOCATABLE :: m_min(:), m_max(:)

        CALL Calc_M_by_Sigma_LOG(siga,m_data%mask, m_data%sigma0, m_data%m)
        IF (m_data%sigma2m==M_AS_LOG_RT_SIGMA) THEN
            ALLOCATE(m_min(SIZE(m_data%m)))
            ALLOCATE(m_max(SIZE(m_data%m)))
            CALL Calc_M_by_Sigma_LOG(siga_max, m_data%mask, m_data%sigma0, m_max)
            CALL Calc_M_by_Sigma_LOG(siga_min, m_data%mask, m_data%sigma0, m_min)
            m_max=LOG_TRANSFORM_INV(m_max, m_data%sigma0)
            m_min=LOG_TRANSFORM_INV(m_min, m_data%sigma0)
            m_data%m=LOG_TRANSFORM_INV(m_data%m, m_data%sigma0)
            m_data%m=LR_TRANSFORM_FWD(m_data%m, m_max, m_min)
        ELSEIF (m_data%sigma2m==M_AS_LOG_RT_LOG_SIGMA) THEN
            ALLOCATE(m_min(SIZE(m_data%m)))
            ALLOCATE(m_max(SIZE(m_data%m)))
            CALL Calc_M_by_Sigma_LOG(siga_max, m_data%mask, m_data%sigma0, m_max)
            CALL Calc_M_by_Sigma_LOG(siga_min, m_data%mask, m_data%sigma0, m_min)
            m_data%m=LOG_TRANSFORM_INV(m_data%m, m_data%sigma0)
            m_data%m=LR2_TRANSFORM_FWD(m_data%m, m_data%sigma0, m_max, m_min)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE Calc_M_by_Sigma_LOG(siga, mask, sigma0, m_vals) !Integral average if necessary
        REAL(DP), INTENT(IN) :: siga(1:,1:, 1:)
        INTEGER, INTENT(IN) :: mask(1:,1:, 1:)
        REAL(DP), INTENT(IN) :: sigma0
        REAL(DP),  INTENT(INOUT) :: m_vals(:)
        INTEGER :: N_vals(SIZE(m_vals)) 
        INTEGER ::I, J, K, L
        N_vals=0
        m_vals=R_ZERO
        DO I=1, SIZE(mask, 3)
            DO J=1, SIZE(mask,2)
                DO K=1, SIZE(mask,1)
                    L=mask(K,J,I)
                    IF (L>0) THEN
                        m_vals(L)=LOG_TRANSFORM_FWD(siga(K,J,I), sigma0)+m_vals(L)
                        N_vals(L)=N_vals(L)+1
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        m_vals=m_vals/N_vals
    ENDSUBROUTINE

    SUBROUTINE Sigma_By_M_ALL(m_data, siga)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT) :: siga(1:,1:, LBOUND(m_data%mask,3):)
        CALL UPDATE_SIGMA(m_data)
        siga=m_data%siga
    ENDSUBROUTINE

    SUBROUTINE Sigma_By_M_index(m_data, I, J, K, siga)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) ::I, J, K
        REAL(DP), INTENT(INOUT) :: siga
        INTEGER :: L
        L=m_data%mask(K,J,I)
        IF (L>0) THEN
            CALL M_TO_SIGMA(m_data, L, siga)
        ELSE
            siga=m_data%siga(K,J,I)
        ENDIF 
    ENDSUBROUTINE

    SUBROUTINE UPDATE_SIGMA1(m_data)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        INTEGER ::I, J, K, L
        m_data%sigma_min_max=[HUGE(R_ONE), -HUGE(R_ONE)]
        DO I=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
            DO J=1, SIZE(m_data%mask,2)
                DO K=1, SIZE(m_data%mask,1)
                    L=m_data%mask(K,J,I)
                    IF (L>0) THEN
                        CALL M_TO_SIGMA(m_data, L, m_data%siga(K,J,I))
                        m_data%sigma_min_max(1)=MIN(&
                            m_data%sigma_min_max(1), &
                            m_data%siga(K,J,I))
                        m_data%sigma_min_max(2)=MAX(&
                            m_data%sigma_min_max(2), &
                            m_data%siga(K,J,I))
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE UPDATE_SIGMA2(m_data, m_data_out)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data_out
        INTEGER ::I, J, K, L
        m_data_out%sigma_min_max=[HUGE(R_ONE), -HUGE(R_ONE)]
        DO I=LBOUND(m_data_out%mask,3), UBOUND(m_data_out%mask,3)
            DO J=1, SIZE(m_data_out%mask,2)
                DO K=1, SIZE(m_data_out%mask,1)
                    L=m_data_out%mask(K,J,I)
                    IF (L>0) THEN
                        CALL  M_TO_SIGMA(m_data, L, m_data_out%siga(K,J,I) )
                        m_data_out%sigma_min_max(1)=MIN(&
                            m_data_out%sigma_min_max(1), &
                            m_data_out%siga(K,J,I))
                        m_data_out%sigma_min_max(2)=MAX(&
                            m_data_out%sigma_min_max(2), &
                            m_data_out%siga(K,J,I))
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALC_LOG_SIGMA_REF(m_data, m_ref, log_siga)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: m_ref(:)
        REAL(DP), INTENT(INOUT) :: log_siga(:,:,:)
        INTEGER ::Ix, Iy, Iz,  Jy, L
        DO Iy=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
            DO Ix=1, SIZE(m_data%mask,2)
                DO Iz=1, SIZE(m_data%mask,1)
                    L=m_data%mask(Iz, Ix, Iy)
                    Jy=Iy-LBOUND(m_data%mask,3)+1
                    IF (L>0) THEN
                        log_siga(Iz, Ix, Jy)=M_TO_LOG_SIGMA(m_data,  m_ref, L)
                    ELSE
                        log_siga(Iz, Ix, Jy)=LOG(m_data%siga(Iz, Ix, Iy))
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE  M_TO_SIGMA(m_data, I, RES)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: I
        REAL(DP), INTENT(OUT) :: RES
        SELECTCASE (m_data%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=LOG_TRANSFORM_INV(m_data%m(I), m_data%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LR_TRANSFORM_INV(m_data%m(I), m_data%u_bnd(I), m_data%l_bnd(I))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                RES=LR2_TRANSFORM_INV(m_data%m(I), m_data%sigma0, m_data%u_bnd(I), m_data%l_bnd(I))
            CASE DEFAULT
                CALL PRINTF_ERR("Unsupported M to Sigma transformation", m_data%sigma2m)
                STOP 10 
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE SIGMA_TO_M(siga, m_data, I,  RES) 
        REAL(DP), INTENT(IN) :: siga
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: I
        REAL(DP), INTENT(OUT) :: RES
        SELECTCASE (m_data%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=LOG_TRANSFORM_FWD(siga, m_data%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LR_TRANSFORM_FWD(siga, m_data%u_bnd(I), m_data%l_bnd(I))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                RES=LR2_TRANSFORM_FWD(siga, m_data%sigma0, m_data%u_bnd(I), m_data%l_bnd(I))
            CASE DEFAULT
                CALL PRINTF_ERR("Unsupported M to Sigma transformation", m_data%sigma2m)
                STOP 10
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CMP_M_VALS(Nm_loc, m1, m2, m_data, nrm2)
        INTEGER, INTENT(IN) :: Nm_loc(2)
        REAL(DP), INTENT(IN) :: m1(Nm_loc(1):), m2(Nm_loc(1):)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(OUT) :: nrm2(3)
        INTEGER :: I, L1
        REAL(DP) :: sg1, sg2, x1, x2
        nrm2=R_ZERO
        L1=MIN(Nm_loc(2), size(m_data%m))
        DO I=Nm_loc(1), L1
            x1=m1(I)
            x2=m2(I)
            IF (ALLOCATED(m_data%m_weights)) THEN
                x1=x1*m_data%m_weights(I)
                x2=x2*m_data%m_weights(I)
            ENDIF
            SELECTCASE (m_data%sigma2m)
                CASE(M_AS_LOG_SIGMA)
                    sg1=LOG_TRANSFORM_INV(x1, m_data%sigma0)
                    sg2=LOG_TRANSFORM_INV(x2, m_data%sigma0)
                CASE(M_AS_LOG_RT_SIGMA)
                    sg1=LR_TRANSFORM_INV(x1, m_data%u_bnd(I), m_data%l_bnd(I))
                    sg2=LR_TRANSFORM_INV(x2, m_data%u_bnd(I), m_data%l_bnd(I))
                CASE(M_AS_LOG_RT_LOG_SIGMA)
                    sg1=LR2_TRANSFORM_INV(x1, m_data%sigma0, m_data%u_bnd(I), m_data%l_bnd(I))
                    sg2=LR2_TRANSFORM_INV(x2, m_data%sigma0, m_data%u_bnd(I), m_data%l_bnd(I))
                CASE DEFAULT
                    CALL PRINTF_ERR("Unsupported M to Sigma transformation: ", m_data%sigma2m)
                    STOP 10
            ENDSELECT
            nrm2(1)=nrm2(1)+sg1**2
            nrm2(2)=nrm2(2)+sg2**2
            nrm2(3)=nrm2(3)+(sg1-sg2)**2
        ENDDO
        DO I=L1+1, size(m1)
            nrm2(1)=nrm2(1)+m1(I)**2
            nrm2(2)=nrm2(2)+m2(I)**2
            nrm2(3)=nrm2(3)+(m1(I)-m2(I))**2
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CMP_CONDUCTIVITIES(m1, m2, m_data, cmp)
        REAL(DP), INTENT(IN) :: m1(:), m2(:)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(OUT) :: cmp(4)
        INTEGER :: I 
        REAL(DP) :: sg1, sg2, x1, x2, tmp
        cmp=R_ZERO
        tmp=R_ZERO
        DO I=1, m_data%L
            x1=m1(I)
            x2=m2(I)
            SELECTCASE (m_data%sigma2m)
                CASE(M_AS_LOG_SIGMA)
                    sg1=LOG_TRANSFORM_INV(x1, m_data%sigma0)
                    sg2=LOG_TRANSFORM_INV(x2, m_data%sigma0)
                CASE(M_AS_LOG_RT_SIGMA)
                    sg1=LR_TRANSFORM_INV(x1, m_data%u_bnd(I), m_data%l_bnd(I))
                    sg2=LR_TRANSFORM_INV(x2, m_data%u_bnd(I), m_data%l_bnd(I))
                CASE(M_AS_LOG_RT_LOG_SIGMA)
                    sg1=LR2_TRANSFORM_INV(x1, m_data%sigma0, m_data%u_bnd(I), m_data%l_bnd(I))
                    sg2=LR2_TRANSFORM_INV(x2, m_data%sigma0, m_data%u_bnd(I), m_data%l_bnd(I))
                CASE DEFAULT
                    CALL PRINTF_ERR("Unsupported M to Sigma transformation: ", m_data%sigma2m)
                    STOP 10
            ENDSELECT
            cmp(1)=MAX(ABS(sg1-sg2), cmp(1))
            cmp(2)=MAX(ABS(sg1/sg2-R_ONE), cmp(2))
            tmp=tmp+sg1**2*m_data%m_volume(I)
            cmp(3)=cmp(3)+(sg1-sg2)**2*m_data%m_volume(I)
        ENDDO
        cmp(4)=cmp(3)/tmp
        cmp(3:4)=SQRT(cmp(3:4))
    ENDSUBROUTINE

    SUBROUTINE UPDATE_M_BY_Sigma(siga, m_data, m_vals) !Integral average if necessary
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: siga(1:,1:, LBOUND(m_data%mask,3):)
        REAL(DP),  INTENT(INOUT) :: m_vals(:)
        INTEGER ::Iz, Ix, Iy, L
        DO Iy=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
            DO Ix=1, SIZE(m_data%mask,2)
                DO Iz=1, SIZE(m_data%mask,1)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                       CALL SIGMA_TO_M(siga(Iz, Ix, Iy), m_data, L, m_vals(L) )
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    FUNCTION M_TO_LOG_SIGMA_1(m_data, L) RESULT(RES)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        SELECTCASE (m_data%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=m_data%m(L)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LOG(LR_TRANSFORM_INV(m_data%m(L), m_data%u_bnd(L), m_data%l_bnd(L)))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                RES=LR_TRANSFORM_INV(m_data%m(L), m_data%u_bnd(L), m_data%l_bnd(L))
        ENDSELECT
    ENDFUNCTION

    FUNCTION M_TO_LOG_SIGMA_2(m_data, m0, L) RESULT(RES)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: m0(:)
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        SELECTCASE (m_data%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=m0(L)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LOG(LR_TRANSFORM_INV(m0(L), m_data%u_bnd(L), m_data%l_bnd(L)))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                RES=LR_TRANSFORM_INV(m0(L), m_data%u_bnd(L), m_data%l_bnd(L))
        ENDSELECT
    ENDFUNCTION

    FUNCTION DER_LOG_SIGMA_BY_M(m_data, L) RESULT(RES)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        REAL(DP) :: f, df
        CALL M_TO_SIGMA(m_data, L, f)
        df=Diff_Sigma_By_M(m_data, L)
        RES=df/f
    ENDFUNCTION

    FUNCTION SECOND_DER_LOG_SIGMA_BY_M(m_data, L) RESULT(RES)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        SELECTCASE (m_data%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=R_ZERO
            CASE(M_AS_LOG_RT_SIGMA)
                RES=DER_2_LOG_LR_TRANSFORM_INV(m_data%m(L), m_data%u_bnd(L), m_data%l_bnd(L))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
        ENDSELECT
    ENDFUNCTION


    FUNCTION GET_M_BY_SIGMA(sig, m_data) RESULT(RES)
        REAL(DP), INTENT(IN) :: sig
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP) :: RES
        SELECTCASE (m_data%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=LOG_TRANSFORM_FWD(sig, m_data%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LR_TRANSFORM_FWD(sig, m_data%max_m, m_data%min_m)
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                RES=LR2_TRANSFORM_FWD(sig, m_data%sigma0, m_data%max_m, m_data%min_m)
        ENDSELECT
    ENDFUNCTION



    SUBROUTINE M_2_M_DATA(m, tp_in, m_data) 
        REAL(DP), INTENT(IN) :: m(:)
        INTEGER, INTENT(IN) :: tp_in
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), ALLOCATABLE  :: sig(:)
        REAL(DP), ALLOCATABLE  :: u_bnd(:), l_bnd(:)

        IF (tp_in==m_data%sigma2m) THEN
            m_data%m=m
            RETURN
        ELSEIF (tp_in==M_AS_LOG_RT_SIGMA .AND. m_data%sigma2m /= M_AS_LOG_RT_SIGMA) THEN
            ALLOCATE(sig(SIZE(m)))
            ALLOCATE(u_bnd(SIZE(m)))
            ALLOCATE(l_bnd(SIZE(m)))
            u_bnd=LOG_TRANSFORM_INV(m_data%u_bnd, m_data%sigma0)
            l_bnd=LOG_TRANSFORM_INV(m_data%l_bnd, m_data%sigma0)
            sig=LR_TRANSFORM_INV(m, u_bnd, l_bnd)
        ELSE
            ALLOCATE(sig(SIZE(m)))
            SELECTCASE (tp_in)
                CASE(M_AS_LOG_SIGMA)
                    sig=LOG_TRANSFORM_INV(m, m_data%sigma0)
                CASE(M_AS_LOG_RT_LOG_SIGMA)
                    sig=LR2_TRANSFORM_INV(m, m_data%sigma0, m_data%u_bnd, m_data%l_bnd)
                CASE DEFAULT
                    CALL PRINTF_ERR("Unsupported M to Sigma transformation: ", m_data%sigma2m)
                    STOP 10
            ENDSELECT
        ENDIF

        SELECTCASE (m_data%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                m_data%m=LOG_TRANSFORM_FWD(sig, m_data%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                m_data%m=LR_TRANSFORM_FWD(sig, m_data%u_bnd, m_data%l_bnd)
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                m_data%m =LR2_TRANSFORM_FWD(sig, m_data%sigma0, m_data%u_bnd, m_data%l_bnd)
        ENDSELECT
    ENDSUBROUTINE


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    ELEMENTAL FUNCTION LOG_TRANSFORM_INV(v, sig0) RESULT(x)
        REAL(DP), INTENT(IN) :: v, sig0
        REAL(DP) :: x
        x=EXP_Z(v)*sig0
    ENDFUNCTION

    ELEMENTAL FUNCTION LOG_TRANSFORM_FWD(x, sig0) RESULT(v)
        REAL(DP), INTENT(IN) :: x, sig0
        REAL(DP) :: v
        v=LOG(x/sig0)
    ENDFUNCTION

    ELEMENTAL FUNCTION LOG_TRANSFORM_INV_DER_V(v, sig0) RESULT(RES)
        REAL(DP), INTENT(IN) :: v, sig0
        REAL(DP) :: RES
        RES=LOG_TRANSFORM_INV(v, sig0)
    ENDFUNCTION


    ELEMENTAL FUNCTION LR_TRANSFORM_INV(v, u_bnd, l_bnd) RESULT(x)
        REAL(DP), INTENT(IN) :: v, u_bnd, l_bnd
        REAL(DP) :: x
        REAL(DP) :: v0
        IF (v>R_ZERO) THEN
            v0=EXP_Z(-v)
            x=(l_bnd*v0+u_bnd)
            x=x/(v0+R_ONE)
            x=MIN(x, NEAREST(u_bnd, -R_ONE))
        ELSE
            v0=EXP_Z(v)
            x=(u_bnd*v0+l_bnd)
            x=x/(v0+R_ONE)
            x=MAX(x, NEAREST(l_bnd,  R_ONE))
        ENDIF
    ENDFUNCTION

    ELEMENTAL FUNCTION DER_2_LOG_LR_TRANSFORM_INV(v, u_bnd, l_bnd) RESULT(x)
        REAL(DP), INTENT(IN) :: v, u_bnd, l_bnd
        REAL(DP) :: x
        REAL(DP) :: v0, v2
        IF (v>R_ZERO) THEN
            v0=EXP_Z(-v)
            v2=v0**2
            x=((u_bnd-l_bnd)*v0*(l_bnd*v2-u_bnd))
            x=x/((v0+R_ONE)**2*(l_bnd*v0+u_bnd)**2)
        ELSE
            v0=EXP_Z(v)
            v2=v0**2
            x=-((u_bnd-l_bnd)*v0*(u_bnd*v2-l_bnd))
            x=x/((v0+R_ONE)**2*(u_bnd*v0+l_bnd)**2)
        ENDIF
    ENDFUNCTION

    ELEMENTAL FUNCTION LR_TRANSFORM_FWD(x, u_bnd, l_bnd) RESULT(v)
        REAL(DP), INTENT(IN) :: x, u_bnd, l_bnd
        REAL(DP) :: v
        REAL(DP) :: x0
        x0=MAX(x, NEAREST(l_bnd, R_ONE))
        x0=MIN(x0, NEAREST(u_bnd, -R_ONE))
        v= (x0-l_bnd)/(u_bnd-x0)
        v=LOG(v)
    ENDFUNCTION

    ELEMENTAL FUNCTION LR_TRANSFORM_INV_DER_V(v, u_bnd, l_bnd) RESULT(RES)
        REAL(DP), INTENT(IN) :: v, u_bnd, l_bnd
        REAL(DP) :: RES
        RES=EXP_Z(-ABS(v))
        RES=RES*(u_bnd-l_bnd)/(R_ONE+RES)**2
    ENDFUNCTION

    ELEMENTAL FUNCTION LR_TRANSFORM_INV_DER2_V2(v, u_bnd, l_bnd) RESULT(RES)
        REAL(DP), INTENT(IN) :: v, u_bnd, l_bnd
        REAL(DP) :: RES
        REAL(DP) :: Q
        Q=EXP_Z(-ABS(v))
        RES=(Q+R_ONE)**3
        RES=((R_ONE-Q)*Q*(u_bnd-l_bnd))/RES
        RES=-SIGN(RES, v)
    ENDFUNCTION

    ELEMENTAL FUNCTION LR_TRANSFORM_INV_DER_X(x, u_bnd, l_bnd) RESULT(RES)
        REAL(DP), INTENT(IN) :: x, u_bnd, l_bnd
        REAL(DP) :: RES
        RES=(x-l_bnd)*(u_bnd-x)/(u_bnd-l_bnd)
        RES=MAX(RES, TINY(R_ONE))
    ENDFUNCTION

    ELEMENTAL FUNCTION LR2_TRANSFORM_INV(v, sig0, u_bnd, l_bnd) RESULT(x)
        REAL(DP), INTENT(IN) :: v, sig0, u_bnd, l_bnd
        REAL(DP) :: x
        x=LR_TRANSFORM_INV(v, u_bnd, l_bnd)
        x=LOG_TRANSFORM_INV(x, sig0)
    ENDFUNCTION

    ELEMENTAL FUNCTION LR2_TRANSFORM_FWD(x, sig0, u_bnd, l_bnd) RESULT(v)
        REAL(DP), INTENT(IN) :: x, sig0, u_bnd, l_bnd
        REAL(DP) :: v
        v=LOG_TRANSFORM_FWD(x, sig0)
        v=LR_TRANSFORM_FWD(v, u_bnd, l_bnd)
    ENDFUNCTION

    ELEMENTAL FUNCTION LR2_TRANSFORM_INV_DER_V(v, sig0, u_bnd, l_bnd) RESULT(RES)
        REAL(DP), INTENT(IN) :: v, sig0, u_bnd, l_bnd
        REAL(DP) :: RES
        REAL(DP) :: a
        RES=LR_TRANSFORM_INV_DER_V(v, u_bnd, l_bnd)
        a=LR_TRANSFORM_INV(v, u_bnd, l_bnd)
        RES=RES*LOG_TRANSFORM_INV_DER_V(a, sig0) 
    ENDFUNCTION

    FUNCTION Diff_Sigma_By_M(m_data, L) RESULT(RES)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        SELECTCASE (m_data%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=LOG_TRANSFORM_INV_DER_V(m_data%m(L), m_data%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LR_TRANSFORM_INV_DER_V(m_data%m(L), m_data%u_bnd(L), m_data%l_bnd(L))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                RES=LR2_TRANSFORM_INV_DER_V(m_data%m(L), m_data%sigma0, m_data%u_bnd(L), m_data%l_bnd(L))
        ENDSELECT
    ENDFUNCTION

    FUNCTION Diff2_Sigma_By_M2(m_data, L) RESULT(RES)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        SELECTCASE (m_data%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=LOG_TRANSFORM_INV_DER_V(m_data%m(L), m_data%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LR_TRANSFORM_INV_DER2_V2(m_data%m(L), m_data%u_bnd(L), m_data%l_bnd(L))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
        ENDSELECT
    ENDFUNCTION
    
    SUBROUTINE LOAD_MODEL_DATA_FNAME(fname, mpi, m_data, D, m0)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT), ALLOCATABLE :: D(:,:,:)
        REAL(DP), INTENT(INOUT), ALLOCATABLE, OPTIONAL :: m0(:)
        INTEGER(HID_T) :: file_id
        CALL OPEN_FILE_RD(fname, file_id, mpi)
        IF (PRESENT(m0)) THEN
            CALL LOAD_MODEL_DATA_FID(file_id, mpi, m_data, D, m0)
        ELSE
            CALL LOAD_MODEL_DATA_FID(file_id, mpi, m_data, D)
        ENDIF

        CALL FINALIZE_WORK_WITH_FILE(file_id,mpi)
    ENDSUBROUTINE

    SUBROUTINE LOAD_MODEL_DATA_FID(file_id, mpi, m_data, D, m0)
        INTEGER(HID_T), INTENT(IN) :: file_id
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT), ALLOCATABLE :: D(:,:,:)
        REAL(DP), INTENT(INOUT), ALLOCATABLE, OPTIONAL :: m0(:)
        INTEGER :: L, MV, sig2m_file, sig2m_solver
        LOGICAL:: sig2m_leg
        LOGICAL :: chk_w, chk_m0, chk_mw
        TYPE(BND_TYPE) :: u_bnd, l_bnd
        CALL READ_ARRAY(file_id, MASK_NAME, mpi, m_data%mask)
        CALL GET_MASK_FROM_NEIGHBOUR(m_data, mpi)
        
        L=MAXVAL(m_data%mask)
        IF (mpi%comm_size>1)   CALL GET_MAX(L, mpi%comm)
        m_data%L=L
        IF (ALLOCATED(m_data%m)) DEALLOCATE(m_data%m)
        IF (ALLOCATED(m_data%u_bnd)) DEALLOCATE(m_data%u_bnd)
        IF (ALLOCATED(m_data%l_bnd)) DEALLOCATE(m_data%l_bnd)
        IF (ALLOCATED(m_data%m_weights)) DEALLOCATE(m_data%m_weights)

        ALLOCATE(m_data%m(1:L))
        ALLOCATE(m_data%u_bnd(L))
        ALLOCATE(m_data%l_bnd(L))

        IF (mpi%master) THEN
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, Sig0_NAME, m_data%sigma0)
            
            sig2m_file=-1
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, Sig2M_NAME, sig2m_file)
            sig2m_leg=sig2m_file ==-1
           
            IF (sig2m_leg) sig2m_file=TRY_TO_GUESS_SIGMA_2_M(file_id)
            IF (ALLOCATED(D)) THEN
                IF (OBJECT_EXISTS(file_id, D_E_nm)) THEN
                    CALL READ_ARRAY(file_id, D_E_nm, D)
                ENDIF
            ENDIF
            sig2m_solver=m_data%sigma2m
            IF (sig2m_file >= M_AS_LOG_SIGMA  ) THEN
                CALL PRINT_M_PARAMETRIZATION(sig2m_file, 'input')
            ELSE
                CALL PRINTF_LOG('Assumed M parametrtization in input file: ', sig2m_file)
            ENDIF

            CALL GET_BND_DATA(file_id, L, 'MAX',  m_data%sigma0,  sig2m_file, m_data%max_m, u_bnd)
            CALL GET_BND_DATA(file_id, L, 'MIN',  m_data%sigma0,  sig2m_file, m_data%min_m, l_bnd)
            IF (sig2m_file==sig2m_solver) THEN
                m_data%u_bnd=u_bnd%val
                m_data%l_bnd=l_bnd%val
            ELSEIF (sig2m_file/=M_AS_LOG_RT_SIGMA .AND. sig2m_solver/=M_AS_LOG_RT_SIGMA) THEN
                m_data%u_bnd=u_bnd%val
                m_data%l_bnd=l_bnd%val
            ELSEIF (u_bnd%IS_SIGMA) THEN
                m_data%u_bnd=LOG_TRANSFORM_FWD(u_bnd%val, m_data%sigma0)
                m_data%l_bnd=LOG_TRANSFORM_FWD(l_bnd%val, m_data%sigma0)
            ELSE
                m_data%u_bnd=LOG_TRANSFORM_INV(u_bnd%val, m_data%sigma0)
                m_data%l_bnd=LOG_TRANSFORM_INV(l_bnd%val, m_data%sigma0)
            ENDIF

            CALL GET_M_VALUES(file_id, L, sig2m_file, u_bnd, l_bnd,  m_data)

            IF (OBJECT_EXISTS(file_id, M_WEIGHTS_NAME)) THEN
                ALLOCATE(m_data%m_weights(1:L))
                CALL READ_ARRAY(file_id, M_WEIGHTS_NAME, m_data%m_weights)
                m_data%m=m_data%m/m_data%m_weights
                IF (m_data%sigma2m==M_AS_LOG_SIGMA) THEN
                    m_data%u_bnd=m_data%u_bnd/m_data%m_weights
                    m_data%l_bnd=m_data%l_bnd/m_data%m_weights
                ENDIF
                chk_mw=.TRUE.
            ELSE
                chk_mw=.FALSE.
            ENDIF
            chk_w=OBJECT_EXISTS(file_id, SW_NAME)
            chk_m0=OBJECT_EXISTS(file_id, M_REF_NAME)
        ENDIF
        
        CALL BROADCAST(chk_mw, mpi)
        CALL BROADCAST(chk_w, mpi)
        CALL BROADCAST(chk_m0, mpi)
        
        IF (chk_mw) THEN
            IF (.NOT. mpi%master) THEN
                ALLOCATE(m_data%m_weights(1:L))
            ENDIF
            CALL BROADCAST(m_data%m_weights, mpi)
        ENDIF

        IF (chk_m0 .AND. PRESENT(m0)) THEN
            ALLOCATE(m0(L))
            IF (mpi%master) THEN
                CALL GET_M_VALUES(file_id, L, sig2m_file, u_bnd, l_bnd,  m_data, m0)
            ENDIF
            CALL BROADCAST(m0, mpi)
        ENDIF

        CALL BROADCAST(m_data%u_bnd, mpi)
        CALL BROADCAST(m_data%l_bnd, mpi)

        IF (SIZE(m_data%mask)>0) THEN
            MV=MINVAL(m_data%mask)
        ELSE
            MV=1
        ENDIF
        
        IF (mpi%comm_size>1)  CALL GET_MIN(MV, mpi%comm)
        IF (MV<0) THEN
            CALL READ_ARRAY(file_id, Siga_NAME, mpi, m_data%siga)
            CALL GET_SIGA_FROM_NEIGHBOUR(m_data,  mpi)
        ENDIF
        IF (chk_w) THEN
            CALL ALLOCATE_SAME_SHAPE(m_data%siga, m_data%cell_weights)
            CALL READ_ARRAY(file_id, SW_NAME, mpi, m_data%cell_weights)
        ENDIF

        CALL BROADCAST(m_data%m, mpi)
        CALL BROADCAST(m_data%sigma0, mpi)
        CALL BROADCAST(m_data%sigma2m, mpi)
    ENDSUBROUTINE

    FUNCTION TRY_TO_GUESS_SIGMA_2_M(file_id) RESULT(RES)
        INTEGER(HID_T), INTENT(IN) :: file_id
        INTEGER :: RES
        
        RES=M_AS_LOG_SIGMA
        IF (OBJECT_EXISTS(file_id, MAX_SIGMA_NAME)) RES=M_AS_LOG_RT_SIGMA
        IF (OBJECT_EXISTS(file_id, MIN_SIGMA_NAME)) RES=MIN(RES, M_AS_LOG_RT_SIGMA)
        IF (RES>0) RETURN
        IF (OBJECT_EXISTS(file_id, MAX_M_NAME)) RES=M_AS_LOG_SIGMA
        IF (OBJECT_EXISTS(file_id, MIN_M_NAME)) RES=MAX(RES, M_AS_LOG_SIGMA)
    ENDFUNCTION

    SUBROUTINE GET_BND_DATA(file_id, L, mm,  sig0, s2m_inp, def_sig_val, bnd)
        INTEGER(HID_T), INTENT(IN) :: file_id
        INTEGER, INTENT(IN) :: L
        CHARACTER(len=*), INTENT(IN) :: mm
        REAL(DP), INTENT(IN) :: sig0
        INTEGER, INTENT(IN) ::  s2m_inp
        REAL(DP), INTENT(IN) :: def_sig_val
        TYPE(BND_TYPE), INTENT(INOUT) :: bnd
        CHARACTER(len=MAX(LEN_TRIM(MAX_M_NAME), LEN_TRIM(MAX_SIGMA_NAME), LEN_TRIM(mm))) :: ds_bnd

        IF (ALLOCATED(bnd%val)) DEALLOCATE(bnd%val)
        ds_bnd=MAX_M_NAME
        ds_bnd(1:3)=mm
        CALL LOAD_BND_DATA(file_id, ds_bnd, L, bnd%val )
        IF (ALLOCATED(bnd%val)) THEN
            bnd%IS_SIGMA=.FALSE.
            IF (s2m_inp==M_AS_LOG_RT_SIGMA) THEN
                bnd%val=LOG_TRANSFORM_INV(bnd%val, sig0)
                bnd%IS_SIGMA=.TRUE.
            ENDIF
            RETURN
        ENDIF

        ds_bnd=MAX_SIGMA_NAME
        ds_bnd(1:3)=mm
        CALL LOAD_BND_DATA(file_id, ds_bnd, L, bnd%val )
        IF (ALLOCATED(bnd%val)) THEN
            bnd%IS_SIGMA=.TRUE.
            IF (s2m_inp/=M_AS_LOG_RT_SIGMA) THEN
                bnd%val=LOG_TRANSFORM_FWD(bnd%val, sig0)
                bnd%IS_SIGMA=.FALSE.
            ENDIF
            RETURN
        ENDIF

        ALLOCATE(bnd%val(1:L))
        SELECTCASE (s2m_inp)
            CASE(M_AS_LOG_SIGMA)
                bnd%val=LOG_TRANSFORM_FWD(def_sig_val, sig0)
                bnd%IS_SIGMA=.FALSE.
            CASE(M_AS_LOG_RT_SIGMA)
                bnd%val=def_sig_val
                bnd%IS_SIGMA=.TRUE.
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                bnd%val=LOG_TRANSFORM_FWD(def_sig_val, sig0)
                bnd%IS_SIGMA=.FALSE.
        ENDSELECT
    ENDSUBROUTINE
        

    SUBROUTINE GET_M_VALUES(file_id, L, s2m_file, u_bnd, l_bnd,  m_data, m0)
        INTEGER(HID_T), INTENT(IN) :: file_id
        INTEGER, INTENT(IN) :: L
        INTEGER, INTENT(IN) :: s2m_file
        TYPE(BND_TYPE), INTENT(INOUT) :: u_bnd
        TYPE(BND_TYPE), INTENT(INOUT) :: l_bnd
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT),  OPTIONAL :: m0(:)
        REAL(DP),  ALLOCATABLE :: m(:)

        ALLOCATE(m(L))
        IF (PRESENT(m0)) THEN
            CALL READ_ARRAY(file_id, M_REF_NAME,   m)
        ELSE
            CALL READ_ARRAY(file_id, M_NAME,   m)
        ENDIF

        SELECTCASE (s2m_file)
            CASE(M_AS_LOG_SIGMA)
                m=LOG_TRANSFORM_INV(m, m_data%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                m=LR_TRANSFORM_INV(m, u_bnd%val, l_bnd%val)
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                m=LR2_TRANSFORM_INV(m, m_data%sigma0, u_bnd%val, l_bnd%val)
            CASE DEFAULT
                m=LOG_TRANSFORM_INV(m, m_data%sigma0)
        ENDSELECT

        IF (PRESENT(m0)) THEN
            SELECTCASE (m_data%sigma2m)
                CASE(M_AS_LOG_SIGMA) 
                    m0=LOG_TRANSFORM_FWD(m, m_data%sigma0)
                CASE(M_AS_LOG_RT_SIGMA)
                    m0=LR_TRANSFORM_FWD(m, m_data%u_bnd, m_data%l_bnd)
                CASE(M_AS_LOG_RT_LOG_SIGMA)
                    m0=LR2_TRANSFORM_FWD(m, m_data%sigma0, m_data%u_bnd, m_data%l_bnd)
            ENDSELECT
        ELSE
            SELECTCASE (m_data%sigma2m)
                CASE(M_AS_LOG_SIGMA) 
                    m_data%m=LOG_TRANSFORM_FWD(m, m_data%sigma0)
                CASE(M_AS_LOG_RT_SIGMA)
                    m_data%m=LR_TRANSFORM_FWD(m, m_data%u_bnd, m_data%l_bnd)
                CASE(M_AS_LOG_RT_LOG_SIGMA)
                    m_data%m=LR2_TRANSFORM_FWD(m, m_data%sigma0, m_data%u_bnd, m_data%l_bnd)
            ENDSELECT
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE GET_M_REFERENCE(file_id, L, s2m,  m_data, m0)
        INTEGER(HID_T), INTENT(IN) :: file_id
        INTEGER, INTENT(IN) :: L
        INTEGER, INTENT(IN) :: s2m
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(INOUT), ALLOCATABLE :: m0(:)

        IF (ALLOCATED(m0)) DEALLOCATE(m0)
        ALLOCATE(m0(L))
        CALL READ_ARRAY(file_id, M_REF_NAME,   m0)
        SELECTCASE (s2m)
            CASE(M_AS_LOG_SIGMA)
                m0=LOG_TRANSFORM_INV(m0, m_data%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                m0=LR_TRANSFORM_INV(m0, m_data%u_bnd, m_data%l_bnd)
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                 m0=LR2_TRANSFORM_INV(m0, m_data%sigma0, m_data%u_bnd, m_data%l_bnd)
             CASE DEFAULT
                m0=LOG_TRANSFORM_INV(m0, m_data%sigma0)
        ENDSELECT

        SELECTCASE (m_data%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                m0=LOG_TRANSFORM_FWD(m0, m_data%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                m0=LR_TRANSFORM_FWD(m0, m_data%u_bnd, m_data%l_bnd)
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                m0=LR2_TRANSFORM_FWD(m0, m_data%sigma0, m_data%u_bnd, m_data%l_bnd)
        ENDSELECT

    ENDSUBROUTINE

    SUBROUTINE LOAD_M_VALUES_BY_FNAME(fname, m_val, m_type, mf)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), INTENT(OUT), ALLOCATABLE  :: m_val(:)
        INTEGER, INTENT(OUT) :: m_type
        REAL(DP), INTENT(INOUT) :: mf
        INTEGER(HID_T) :: file_id
        INTEGER, ALLOCATABLE :: Ndims(:)
        CALL OPEN_FILE_RD(fname, file_id)
        CALL GET_DIMENSIONS(file_id, M_NAME, Ndims)
        ALLOCATE(m_val(Ndims(1)))
        CALL READ_ARRAY(file_id, M_NAME, m_val)
        m_type=-1
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, Sig2M_NAME, m_type)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, MISFIT_NAME, mf)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE



    SUBROUTINE LOAD_BND_DATA(file_id, nm, L, m_bnd)
        INTEGER(HID_T), INTENT(IN) :: file_id
        CHARACTER(len=*), INTENT(IN) :: nm
        INTEGER, INTENT(IN) :: L
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: m_bnd(:)
        REAL(DP) :: mm(1)
        INTEGER, ALLOCATABLE :: LL(:)
        IF (ALLOCATED(m_bnd)) DEALLOCATE(m_bnd)
        IF (OBJECT_EXISTS(file_id, TRIM(nm))) THEN
            ALLOCATE(m_bnd(1:L))
            CALL GET_DIMENSIONS(file_id, nm, LL)
            IF (LL(1)==1 .AND. SIZE(LL)==1 ) THEN
                CALL READ_ARRAY(file_id, TRIM(nm), mm)
                m_bnd=mm(1)
            ELSE
                CALL READ_ARRAY(file_id, TRIM(nm), m_bnd)
            ENDIF
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE SAVE_CONDUCTIVITY_DATA(fname, sig, mpi)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), INTENT(IN) :: sig(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: file_id
        CALL CREATE_EMPTY_FILE(fname, mpi)
        CALL OPEN_FILE_RW(fname, file_id, mpi)
        CALL WRITE_ARRAY(sig,mpi,  HDF5_COND_NAME, file_id)
        CALL ADD_ATTRIBUTE(file_id, HDF5_COND_NAME, 'Unit', 'S/m')
        CALL FINALIZE_WORK_WITH_FILE(file_id,mpi)
    ENDSUBROUTINE

    SUBROUTINE SAVE_MODEL_DATA(fname, m_data, siga, mpi, m_ref)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), OPTIONAL, INTENT(IN) :: m_ref(:)
        INTEGER(HID_T) :: file_id
        CALL CREATE_EMPTY_FILE(TRIM(fname), mpi)
        CALL OPEN_FILE_RW(TRIM(fname), file_id, mpi)
        IF (mpi%master) THEN
            CALL ADD_ATTRIBUTE(file_id, Sig0_NAME, m_data%sigma0)
            CALL ADD_ATTRIBUTE(file_id, Sig2M_NAME, m_data%sigma2m)
            CALL WRITE_ARRAY(m_data%m, M_NAME, file_id)
            IF (ALLOCATED(m_data%cell_weights)) THEN
                CALL WRITE_ARRAY(m_data%cell_weights, SW_NAME, file_id)
            ENDIF
            SELECTCASE (m_data%sigma2m)
                CASE(M_AS_LOG_SIGMA, M_AS_LOG_RT_LOG_SIGMA)
                    IF (ALLOCATED(m_data%u_bnd)) THEN
                        CALL WRITE_ARRAY(m_data%u_bnd, MAX_M_NAME, file_id)
                    ENDIF
                    IF (ALLOCATED(m_data%l_bnd)) THEN
                        CALL WRITE_ARRAY(m_data%l_bnd, MIN_M_NAME, file_id)
                    ENDIF
                CASE(M_AS_LOG_RT_SIGMA)
                    IF (ALLOCATED(m_data%u_bnd)) THEN
                        CALL WRITE_ARRAY(m_data%u_bnd, MAX_SIGMA_NAME, file_id)
                    ENDIF
                    IF (ALLOCATED(m_data%l_bnd)) THEN
                        CALL WRITE_ARRAY(m_data%l_bnd, MIN_SIGMA_NAME, file_id)
                    ENDIF
            ENDSELECT
            IF (ALLOCATED(m_data%m_weights)) THEN
                CALL WRITE_ARRAY(m_data%m_weights, M_WEIGHTS_NAME, file_id)
            ENDIF
        ENDIF
        CALL WRITE_ARRAY(m_data%mask, mpi, MASK_NAME, file_id) 
        CALL WRITE_ARRAY(siga, mpi,  Siga_NAME, file_id)
        IF (PRESENT(m_ref)) THEN
            CALL WRITE_ARRAY(m_ref, mpi,  M_REF_NAME, file_id)
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
    ENDSUBROUTINE

    SUBROUTINE SAVE_INVERSION_DATA(fname, m_data, D, K, mf2)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MODEL_DOMAIN_TYPE),INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: D(:,:,:)
        INTEGER, INTENT(IN) :: K
        REAL(DP), INTENT(IN) :: mf2
        CHARACTER(len=LEN_TRIM(fname)+6) ::fname2
        CHARACTER(len=5) :: num
        INTEGER :: N
        INTEGER(HID_T) :: file_id
        WRITE(num, '(I0.5)') K
        N=LEN_TRIM(fname)
        IF (mf2> R_ZERO) THEN
            fname2=fname(1:N-3)//"_"//num//".h5"
        ELSE
            fname2=fname(1:N-3)//"_"//'guess'//".h5"
        ENDIF
        CALL CREATE_EMPTY_FILE(fname2)
        CALL OPEN_FILE_RW(fname2, file_id)
        CALL WRITE_ARRAY(m_data%m, M_NAME, file_id)
        CALL WRITE_ARRAY(D, D_E_nm, file_id)
        CALL ADD_ATTRIBUTE(file_id, Sig2M_NAME, m_data%sigma2m )
        IF (mf2> R_ZERO) THEN
            CALL ADD_ATTRIBUTE(file_id, MISFIT_NAME, SQRT(mf2))
        ELSE
            CALL ADD_ATTRIBUTE(file_id, Iter_NAME, K)
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE SAVE_GRADIENT_DATA(fname, grad, grad_nm, K)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), INTENT(IN) :: grad(:)
        CHARACTER(len=*), INTENT(IN) :: grad_nm
        INTEGER, INTENT(IN) :: K
        CHARACTER(len=LEN_TRIM(fname)+6) ::fname2
        CHARACTER(len=5) :: num
        INTEGER :: N
        INTEGER(HID_T) :: file_id
        WRITE(num, '(I0.5)') K
        N=LEN_TRIM(fname)
        fname2=fname(1:N-3)//"_"//num//".h5"
        CALL OPEN_FILE_RW(fname2, file_id)
        CALL WRITE_ARRAY(grad, grad_nm, file_id)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE SAVE_M_DATA(fname, m_data, K, mf2)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MODEL_DOMAIN_TYPE),INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: K
        REAL(DP), INTENT(IN) :: mf2
        CHARACTER(len=LEN_TRIM(fname)+6) ::fname2
        CHARACTER(len=5) :: num
        INTEGER :: N
        INTEGER(HID_T) :: file_id
        WRITE(num, '(I0.5)') K
        N=LEN_TRIM(fname)
        IF (mf2> R_ZERO) THEN
            fname2=fname(1:N-3)//"_"//num//".h5"
        ELSE
            fname2=fname(1:N-3)//"_"//'guess'//".h5"
        ENDIF
        CALL CREATE_EMPTY_FILE(fname2)
        CALL OPEN_FILE_RW(fname2, file_id)
        CALL WRITE_ARRAY(m_data%m, M_NAME, file_id)
        CALL ADD_ATTRIBUTE(file_id, Sig2M_NAME, m_data%sigma2m )
        IF (mf2> R_ZERO) THEN
            CALL ADD_ATTRIBUTE(file_id, MISFIT_NAME, SQRT(mf2))
        ELSE
            CALL ADD_ATTRIBUTE(file_id, Iter_NAME, K)
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE SAVE_MASK(fname, mask, mpi)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER, INTENT(IN) :: mask(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: file_id
        CALL CREATE_EMPTY_FILE(TRIM(fname), mpi)
        CALL OPEN_FILE_RW(TRIM(fname), file_id, mpi)
        CALL WRITE_ARRAY(mask, mpi, MASK_NAME, file_id) 
        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
    ENDSUBROUTINE


    SUBROUTINE GET_MASK_FROM_NEIGHBOUR(m_data, mpi)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ::  L1, L2
        INTEGER, ALLOCATABLE  :: stub1(:,:), stub2(:,:) 
        IF (ALLOCATED(m_data%mask_nb)) DEALLOCATE(m_data%mask_nb)
        IF (mpi%comm_size==1) RETURN

        IF (SIZE(m_data%mask)> 0) THEN
            ALLOCATE(m_data%mask_nb(SIZE(m_data%mask, 1), SIZE(m_data%mask, 2), 2))
            m_data%mask_nb=0
            L1=LBOUND(m_data%mask, 3)
            L2=UBOUND(m_data%mask, 3)

            CALL SEND_RECV_ARRAY(m_data%mask(:, :, L2), mpi, &
                mpi%me-1,  mpi%me+1, Prev_Y, m_data%mask_nb(:,  :, Prev_Y))

            CALL SEND_RECV_ARRAY(m_data%mask(:, :, L1), mpi, &
                mpi%me+1,  mpi%me-1, Next_Y, m_data%mask_nb(:, :, Next_Y))
        ELSE
            ALLOCATE(stub1(SIZE(m_data%mask, 1), SIZE(m_data%mask, 2)))
            ALLOCATE(stub2(SIZE(m_data%mask, 1), SIZE(m_data%mask, 2)))
            stub1=-1
            stub2=-1
            CALL SEND_RECV_ARRAY(stub1, mpi, &
                mpi%me-1,  mpi%me+1, Prev_Y, stub2)

            CALL SEND_RECV_ARRAY(stub1, mpi, &
                mpi%me+1,  mpi%me-1, Next_Y, stub2)
        ENDIF


    ENDSUBROUTINE


    SUBROUTINE GET_SIGA_FROM_NEIGHBOUR(m_data,  mpi)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ::  L1, L2
        REAL(DP), ALLOCATABLE  :: stub1(:,:), stub2(:,:) 
        IF (ALLOCATED(m_data%siga_nb)) DEALLOCATE(m_data%siga_nb)
        IF (mpi%comm_size==1) RETURN
        IF (SIZE(m_data%siga)> 0) THEN
            ALLOCATE(m_data%siga_nb(SIZE(m_data%mask,1), SIZE(m_data%mask,2),2))
            m_data%siga_nb=-R_ONE
            L1=LBOUND(m_data%mask,3)
            L2=UBOUND(m_data%mask,3)

            CALL SEND_RECV_ARRAY(m_data%siga(:,:,L2), mpi, &
                mpi%me-1,  mpi%me+1, Prev_Y, m_data%siga_nb(:,:,Prev_Y))

            CALL SEND_RECV_ARRAY(m_data%siga(:,:,L1), mpi, &
                mpi%me+1,  mpi%me-1, Next_Y, m_data%siga_nb(:,:,Next_Y))
        ELSE
            ALLOCATE(stub1(SIZE(m_data%mask, 1), SIZE(m_data%mask, 2)))
            ALLOCATE(stub2(SIZE(m_data%mask, 1), SIZE(m_data%mask, 2)))
            stub1=-1
            stub2=-1
            CALL SEND_RECV_ARRAY(stub1, mpi, &
                mpi%me-1,  mpi%me+1, Prev_Y, stub2)

            CALL SEND_RECV_ARRAY(stub1, mpi, &
                mpi%me+1,  mpi%me-1, Next_Y, stub2)
        ENDIF
    ENDSUBROUTINE

    FUNCTION GET_L_FOR_NEXT_Iy(m_data, Iz, Ix, Iy) RESULT(L)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) ::Iz, Ix, Iy
        INTEGER :: L
        IF (Iy<UBOUND(m_data%mask,3)) THEN
            L=m_data%mask(Iz, Ix, Iy+1)
        ELSE
            L=m_data%mask_nb(Iz, Ix, Next_Y)
        ENDIF
    ENDFUNCTION

    FUNCTION GET_L_FOR_PREV_Iy(m_data,Iz, Ix, Iy) RESULT(L)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) ::Iz, Ix, Iy
        INTEGER :: L
        IF (Iy>LBOUND(m_data%mask,3)) THEN
            L=m_data%mask(Iz, Ix, Iy-1)
        ELSE
            L=m_data%mask_nb(Iz, Ix, Prev_Y)
        ENDIF
    ENDFUNCTION


    SUBROUTINE RESCALE_M_BY_DEPTHS(anomaly, pow, m_data)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        REAL(DP), INTENT(IN) :: pow
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        INTEGER :: Ix, Iy, Iz, L
        REAL(DP) :: w
        IF (ALLOCATED(m_data%m_weights)) DEALLOCATE(m_data%m_weights)
        ALLOCATE(m_data%m_weights(SIZE(m_data%m)))
        m_data%m_weights=R_ZERO
        DO Iy=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
            DO Ix=1, SIZE(m_data%mask,2)
                DO Iz=1, SIZE(m_data%mask,1)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        w=( anomaly%z(Iz-1)+anomaly%z(Iz))/R_TWO
                        w=w**pow
                        m_data%m_weights(L)=m_data%m_weights(L)+w
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE PRINT_M_PARAMETRIZATION(m_type, str)
        INTEGER, INTENT(IN) :: m_type
        CHARACTER(len=*), INTENT(IN) :: str
        SELECTCASE(m_type) 
            CASE(M_AS_LOG_SIGMA)
                CALL LOGGER ('Parametrization in the '//str//': M = log (sigma)' )
            CASE(M_AS_LOG_RT_SIGMA)
                CALL LOGGER ('Parametrization in the '//str//': M = log ((sigma-sigma_min)/(sigma_max-sigma))' )
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                CALL LOGGER ('Parametrization in the '//str//': M = log ((log(sigma)-log(sigma_min))/(log(sigma_max)-log(sigma)))' )
            CASE DEFAULT
                    CALL PRINTF_ERR("Incorrect parametrization type: ", m_type)
                    CALL PRINTF_ERR("Correct parametrization types are: ", [M_AS_LOG_SIGMA, M_AS_LOG_RT_SIGMA, &
                    M_AS_LOG_RT_LOG_SIGMA])
                    STOP 9
        ENDSELECT
    ENDSUBROUTINE
ENDMODULE
