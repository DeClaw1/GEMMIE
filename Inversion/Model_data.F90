MODULE MODEL_DATA_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE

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
    CHARACTER(len=*), PUBLIC, PARAMETER :: SIG_STAB_REF_NAME="Stab_reference"
    CHARACTER(len=*), PUBLIC, PARAMETER :: SIG_PRM_REF_NAME="Prms_reference"
    CHARACTER(len=*), PUBLIC, PARAMETER :: SIGA_REF_NAME="Cond_reference"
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
    CHARACTER(len=*), PUBLIC, PARAMETER :: TF_OP_NAME="Sigma_by_op"
    CHARACTER(len=*), PUBLIC,  PARAMETER :: Siga_NAME=HDF5_COND_NAME

    INTERFACE
        SUBROUTINE  NON_LOC_M_TRANSFORM(t_data, lsg, lsg_ref)
            IMPORT DP
            CLASS(*), POINTER, INTENT(IN) :: t_data
            REAL(DP), INTENT(INOUT) :: lsg(:)
            REAL(DP), ALLOCATABLE, INTENT(IN), OPTIONAL :: lsg_ref(:)
        ENDSUBROUTINE
    ENDINTERFACE


    TYPE TRANSFORM_M_TO_LOG_SIGMA_OP
        INTEGER :: sigma2m=M_AS_LOG_SIGMA
        REAL(DP) :: sigma0=R_ONE
        REAL(DP), ALLOCATABLE :: l_bnd(:), u_bnd(:)
        REAL(DP), ALLOCATABLE :: lsg(:)
        REAL(DP), ALLOCATABLE :: sg(:)
        REAL(DP), ALLOCATABLE :: d1lsg(:)
        REAL(DP), ALLOCATABLE :: d2lsg(:)
        PROCEDURE (NON_LOC_M_TRANSFORM), NOPASS, POINTER :: APPLY_NL_TRANSFORM=>NULL()
        PROCEDURE (NON_LOC_M_TRANSFORM), NOPASS, POINTER :: APPLY_NL_TRANSFORM_T=>NULL()
        REAL(DP), ALLOCATABLE :: m_sc(:)
        CLASS(*), POINTER :: t_data=>NULL()
        REAL(DP), ALLOCATABLE :: lsig_ref(:)
        CHARACTER(len=:), ALLOCATABLE :: tf_op_descp
    ENDTYPE


    TYPE MODEL_PARAMETRIZATION_TYPE
        INTEGER :: L=0 ! SIZE(m) 
        REAL(DP), ALLOCATABLE :: m(:)
        INTEGER,  ALLOCATABLE :: mask(:,:,:) !sigma(Iz,Ix, Iy)=F((m(mask(Iz, Ix, Iy)))
        TYPE (TRANSFORM_M_TO_LOG_SIGMA_OP) :: tf_op
        REAL(DP), ALLOCATABLE :: l_bnd_sig(:), u_bnd_sig(:)
        REAL(DP), ALLOCATABLE :: sigb(:), siga(:,:,:)
        REAL(DP) :: mm(2)=-R_ONE
    ENDTYPE
    
    TYPE MODEL_PARAMETRIZATION_DIST
        INTEGER,  ALLOCATABLE :: mask(:,:,:) !sigma(Iz,Ix, Iy)=F((m(mask(Iz, Ix, Iy)))
        REAL(DP), ALLOCATABLE :: cell_volume(:,:,:)
    ENDTYPE

    INTERFACE M_TO_LOG_SIGMA_OP
        MODULE PROCEDURE M_TO_LOG_SIGMA_OP_1
        MODULE PROCEDURE M_TO_LOG_SIGMA_OP_2
        MODULE PROCEDURE M_TO_LOG_SIGMA_OP_CHK
        MODULE PROCEDURE M_TO_LOG_SIGMA_OP_CHK_INP
    ENDINTERFACE

    INTERFACE M_TO_LOG_SIGMA_ELEM_WISE
        MODULE PROCEDURE M_TO_LOG_SIGMA_ELEM_WISE_1
        MODULE PROCEDURE M_TO_LOG_SIGMA_ELEM_WISE_2
        MODULE PROCEDURE M_TO_LOG_SIGMA_ELEM_WISE_INP
    ENDINTERFACE
    
    INTERFACE SIGMA_TO_M
        MODULE PROCEDURE SIGMA_TO_M_ALL_1 
        MODULE PROCEDURE SIGMA_TO_M_ALL_2 
    ENDINTERFACE
    
    INTERFACE M_TO_SIGMA
        MODULE PROCEDURE M_TO_SIGMA_1
        MODULE PROCEDURE M_TO_SIGMA_2
        MODULE PROCEDURE M_TO_SIGMA_3
    ENDINTERFACE
    
    INTERFACE LOG_SIGMA_TO_M
        MODULE PROCEDURE LOG_SIGMA_TO_M_ELEM_WISE
        MODULE PROCEDURE LOG_SIGMA_TO_M_ELEM_WISE_ALL
        MODULE PROCEDURE LOG_SIGMA_TO_M_ELEM_WISE_INP
    ENDINTERFACE
    
    INTERFACE M_TO_M
        MODULE PROCEDURE M_2_M_DATA_1
        MODULE PROCEDURE M_2_M_1
        MODULE PROCEDURE M_2_M_2
    ENDINTERFACE

    INTERFACE LOAD_REFERENCE_MODEL
        MODULE PROCEDURE LOAD_REFERENCE_MODEL_FNAME_1
        MODULE PROCEDURE LOAD_REFERENCE_MODEL_FNAME_2
    ENDINTERFACE


    INTEGER, PUBLIC, PARAMETER :: Next_Y=2
    INTEGER, PUBLIC, PARAMETER :: Prev_Y=1

    INTEGER, PUBLIC, PARAMETER :: MASK_FIX=-1


    INTERFACE M_TO_LOG_SIGMA
        MODULE PROCEDURE M_TO_LOG_SIGMA_1 
        MODULE PROCEDURE M_TO_LOG_SIGMA_2 
    ENDINTERFACE

    INTERFACE LOAD_MODEL_DATA
        MODULE PROCEDURE LOAD_MODEL_DATA_FNAME
        MODULE PROCEDURE LOAD_MODEL_DATA_FNAME2
        MODULE PROCEDURE LOAD_MODEL_DATA_FNAME_DS
        MODULE PROCEDURE LOAD_MODEL_DATA_FID
        MODULE PROCEDURE LOAD_MODEL_DATA_FID2
    ENDINTERFACE 


    PUBLIC :: MODEL_PARAMETRIZATION_TYPE, LOAD_MODEL_DATA
    PUBLIC :: MODEL_PARAMETRIZATION_DIST
    PUBLIC :: CALC_M_VALS_BY_SIGMA_AVERAGING
    PUBLIC :: CALC_M_AS_LOG_SIGMA
    PUBLIC :: SAVE_MASK
    PUBLIC :: SAVE_CONDUCTIVITY_DATA, LOAD_M_VALUES_BY_FNAME
    PUBLIC :: M_TO_SIGMA
    PUBLIC :: M_TO_LOG_SIGMA_OP, M_TO_LOG_SIGMA_ELEM_WISE
    PUBLIC :: CALC_LOG_SIGMA_REF
    PUBLIC :: M_TO_M, SIGMA_TO_M
    PUBLIC :: LOG_SIGMA_TO_M

    PUBLIC :: SAVE_GRADIENT_DATA
    PUBLIC :: SAVE_GUESS, SAVE_M_DATA
    PUBLIC :: SAVE_INVERSION_DATA, SAVE_MODEL_DATA

    PUBLIC :: LR_TRANSFORM_INV, LR_TRANSFORM_FWD 
    PUBLIC :: LR_TRANSFORM_INV_DER_X, LR_TRANSFORM_INV_DER_V
    PUBLIC :: PRINT_M_PARAMETRIZATION
    PUBLIC :: CMP_CONDUCTIVITIES

    PUBLIC ::  GRAD_WRT_LOG_SIGMA_TO_WRT_M 
    PUBLIC ::  MULT_HESS_TO_VEC_R_FACTOR 
    PUBLIC ::  MULT_HESS_TO_VEC_L_FACTOR
    PUBLIC ::  MULT_HESS_TO_VEC_CORRECT_DIAG 

    PUBLIC :: CALC_HESS_DIAG_CORR

    PUBLIC :: LOAD_REFERENCE_MODEL
    PUBLIC :: LOAD_AND_CONVERT_M_VALUES
    PUBLIC :: CHANGE_M_SCALE, GET_M_SCALE_BY_DEPTHS
    PUBLIC :: COPY_SIGMA_REFS
CONTAINS

    SUBROUTINE CALC_M_VALS_BY_SIGMA_AVERAGING(siga, siga_max, siga_min, m_data)
        REAL(DP), INTENT(IN) :: siga(1:,1:, 1:)
        REAL(DP), ALLOCATABLE, INTENT(IN) :: siga_max(:,:, :)
        REAL(DP), ALLOCATABLE, INTENT(IN) :: siga_min(:,:, :)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        INTEGER :: L

        CALL CALC_M_AS_LOG_SIGMA(siga,m_data%mask, m_data%tf_op%sigma0, m_data%m)
        IF (ALLOCATED(m_data%l_bnd_sig)) DEALLOCATE(m_data%l_bnd_sig)
        IF (ALLOCATED(m_data%u_bnd_sig)) DEALLOCATE(m_data%u_bnd_sig)
        L=m_data%L
        ALLOCATE(m_data%u_bnd_sig(L))
        ALLOCATE(m_data%l_bnd_sig(L))

        CALL CALC_M_AS_LOG_SIGMA(siga_max, m_data%mask, m_data%tf_op%sigma0, m_data%u_bnd_sig)
        CALL CALC_M_AS_LOG_SIGMA(siga_min, m_data%mask, m_data%tf_op%sigma0, m_data%l_bnd_sig)
        m_data%u_bnd_sig=EXP(m_data%u_bnd_sig)
        m_data%l_bnd_sig=EXP(m_data%l_bnd_sig)

        IF (m_data%tf_op%sigma2m/=M_AS_LOG_SIGMA) THEN
            ALLOCATE(m_data%tf_op%u_bnd(L))
            ALLOCATE(m_data%tf_op%l_bnd(L))
        ENDIF
        IF (m_data%tf_op%sigma2m==M_AS_LOG_RT_SIGMA) THEN
            m_data%tf_op%u_bnd=m_data%u_bnd_sig
            m_data%tf_op%l_bnd=m_data%l_bnd_sig
        ELSEIF (m_data%tf_op%sigma2m==M_AS_LOG_RT_LOG_SIGMA) THEN
            m_data%tf_op%u_bnd=LOG(m_data%u_bnd_sig)
            m_data%tf_op%l_bnd=LOG(m_data%l_bnd_sig)
        ENDIF
        CALL LOG_SIGMA_TO_M(m_data%tf_op, m_data%m)
    ENDSUBROUTINE

    SUBROUTINE CALC_M_AS_LOG_SIGMA(siga, mask, sigma0, m_vals) !Integral average if necessary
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


    SUBROUTINE CALC_LOG_SIGMA_REF(m_data, m_ref, log_siga)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: m_ref(:)
        REAL(DP), INTENT(INOUT) :: log_siga(:, :, :)
        INTEGER ::Ix, Iy, Iz,  L
        DO Iy=1, SIZE(log_siga, 3)
            DO Ix=1, SIZE(log_siga, 2)
                DO Iz=1, SIZE(log_siga, 1)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        log_siga(Iz, Ix, Iy)=M_TO_LOG_SIGMA(m_data,  m_ref, L)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE  M_TO_SIGMA_1(x, m_data, sig_out)
        REAL(DP), INTENT(IN) :: x (:)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT) :: sig_out(:, :, :)
        INTEGER ::Ix, Iy, Iz, L
        CALL M_TO_LOG_SIGMA_OP(x, m_data%tf_op)
        DO Iy=1, SIZE(sig_out, 3)
            DO Ix=1, SIZE(sig_out, 2)
                DO Iz=1, SIZE(sig_out,1)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                       sig_out(Iz, Ix, Iy)=EXP(m_data%tf_op%lsg(L))
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE  M_TO_SIGMA_2(m_data, sig_out)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT) :: sig_out(:, :, :)
        INTEGER ::Ix, Iy, Iz, L
        CALL M_TO_LOG_SIGMA_OP(m_data%m, m_data%tf_op)
        DO Iy=1, SIZE(sig_out, 3)
            DO Ix=1, SIZE(sig_out, 2)
                DO Iz=1, SIZE(sig_out,1)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                       sig_out(Iz, Ix, Iy)=EXP(m_data%tf_op%lsg(L))
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE  M_TO_SIGMA_3(m_data)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        INTEGER ::Ix, Iy, Iz, L
        CALL M_TO_LOG_SIGMA_OP(m_data%m, m_data%tf_op)
        IF (ALLOCATED(m_data%siga)) THEN
            DO Iy=1, SIZE(m_data%siga, 3)
                DO Ix=1, SIZE(m_data%siga, 2)
                    DO Iz=1, SIZE(m_data%siga, 1)
                        L=m_data%mask(Iz, Ix, Iy)
                        IF (L>0) THEN
                            m_data%siga(Iz, Ix, Iy)=EXP(m_data%tf_op%lsg(L))
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE  SIGMA_TO_M_ALL_1(sig, m_data, m_out)
        REAL(DP), INTENT(IN) :: sig(:, :, :)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(INOUT) :: m_out(:)
        INTEGER ::Ix, Iy, Iz, L
        DO Iy=1, SIZE(sig, 3)
            DO Ix=1, SIZE(sig, 2)
                DO Iz=1, SIZE(sig,1)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        CALL SIGMA_TO_M_ELEM_WISE(sig(Iz, Ix, Iy),&
                            m_data%tf_op, L,  m_out(L)) 
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE  SIGMA_TO_M_ALL_2(sig, m_data)
        REAL(DP), INTENT(IN) :: sig(:, :, :)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        INTEGER ::Ix, Iy, Iz, L
        DO Iy=1, SIZE(sig, 3)
            DO Ix=1, SIZE(sig, 2)
                DO Iz=1, SIZE(sig,1)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        CALL SIGMA_TO_M_ELEM_WISE(sig(Iz, Ix, Iy),&
                            m_data%tf_op, L, m_data%m(L)) 
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SIGMA_TO_M_ELEM_WISE(sig, tf_op, I,  RES) 
        REAL(DP), INTENT(IN) :: sig
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(IN) :: tf_op
        INTEGER, INTENT(IN) :: I
        REAL(DP), INTENT(OUT) :: RES
        SELECTCASE (tf_op%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=LOG_TRANSFORM_FWD(sig, tf_op%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LR_TRANSFORM_FWD(sig, tf_op%u_bnd(I), tf_op%l_bnd(I))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                RES=LR2_TRANSFORM_FWD(sig, tf_op%sigma0, tf_op%u_bnd(I), tf_op%l_bnd(I))
            CASE DEFAULT
                CALL PRINTF_ERR("Unsupported M to Sigma transformation", tf_op%sigma2m)
                STOP 10
        ENDSELECT
        IF (ALLOCATED(tf_op%m_sc)) THEN
            RES=RES/tf_op%m_sc(I)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE  SIGMA_TO_M_AS_LOG_SIGMA(sig, m_data, m_out)
        REAL(DP), INTENT(IN) :: sig(:, :, :)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(INOUT) :: m_out(:)
        INTEGER ::Ix, Iy, Iz, L
        DO Iy=1, SIZE(sig, 3)
            DO Ix=1, SIZE(sig, 2)
                DO Iz=1, SIZE(sig,1)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        m_out(L)=LOG_TRANSFORM_FWD(sig(Iz, Ix, Iy), &
                           m_data%tf_op%sigma0)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE LOG_SIGMA_TO_M_ELEM_WISE(lsig, tf_op, I,  RES) 
        REAL(DP), INTENT(IN) :: lsig
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(IN) :: tf_op
        INTEGER, INTENT(IN) :: I
        REAL(DP), INTENT(OUT) :: RES
        REAL(DP) :: sig
        sig=EXP(lsig)
        CALL SIGMA_TO_M_ELEM_WISE(sig, tf_op, I,  RES) 
    ENDSUBROUTINE
    
    SUBROUTINE SIGMA_TO_M_ELEM_WISE_ALL(sig, tf_op,  RES) 
        REAL(DP), INTENT(IN) :: sig(:)
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(IN) :: tf_op
        REAL(DP), INTENT(OUT) :: RES(:)
        SELECTCASE (tf_op%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=LOG_TRANSFORM_FWD(sig, tf_op%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LR_TRANSFORM_FWD(sig, tf_op%u_bnd, tf_op%l_bnd)
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                RES=LR2_TRANSFORM_FWD(sig, tf_op%sigma0, tf_op%u_bnd, tf_op%l_bnd)
            CASE DEFAULT
                CALL PRINTF_ERR("Unsupported M to Sigma transformation", tf_op%sigma2m)
                STOP 10
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE LOG_SIGMA_TO_M_ELEM_WISE_ALL(sig, tf_op,  RES) 
        REAL(DP), INTENT(IN) :: sig(:)
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(IN) :: tf_op
        REAL(DP), INTENT(OUT) :: RES(:)
        RES=EXP(sig)
        SELECTCASE (tf_op%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=LOG_TRANSFORM_FWD(RES, tf_op%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LR_TRANSFORM_FWD(RES, tf_op%u_bnd, tf_op%l_bnd)
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                RES=LR2_TRANSFORM_FWD(RES, tf_op%sigma0, tf_op%u_bnd, tf_op%l_bnd)
            CASE DEFAULT
                CALL PRINTF_ERR("Unsupported M to Sigma transformation", tf_op%sigma2m)
                STOP 10
        ENDSELECT
        IF (ALLOCATED(tf_op%m_sc)) THEN
            RES=RES/tf_op%m_sc
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE LOG_SIGMA_TO_M_ELEM_WISE_INP(tf_op,  lsig) 
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(IN) :: tf_op
        REAL(DP), INTENT(INOUT) :: lsig(:)
        SELECTCASE (tf_op%sigma2m)
            CASE (M_AS_LOG_SIGMA)

            CASE (M_AS_LOG_RT_SIGMA)
                lsig=EXP(lsig)
                lsig=LR_TRANSFORM_FWD(lsig, tf_op%u_bnd, tf_op%l_bnd)
            CASE (M_AS_LOG_RT_LOG_SIGMA)
                lsig=EXP(lsig)
                lsig=LR2_TRANSFORM_FWD(lsig, tf_op%sigma0, tf_op%u_bnd, tf_op%l_bnd)
            CASE DEFAULT
                CALL PRINTF_ERR("Unsupported M to Sigma transformation", tf_op%sigma2m)
                STOP 10
        ENDSELECT
        IF (ALLOCATED(tf_op%m_sc)) THEN
            lsig=lsig/tf_op%m_sc
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CMP_CONDUCTIVITIES(m1, m2, tf_op, cmp)
        REAL(DP), INTENT(IN) :: m1(:), m2(:)
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(INOUT) :: tf_op
        REAL(DP), INTENT(OUT) :: cmp(3)
        REAL(DP), ALLOCATABLE :: sg1(:), sg2(:)
        ALLOCATE(sg1(SIZE(m1)))
        ALLOCATE(sg2(SIZE(m2)))
        CALL M_TO_LOG_SIGMA_OP(m1, tf_op, sg1)
        CALL M_TO_LOG_SIGMA_OP(m2, tf_op, sg2)
        sg1=EXP(sg1)
        sg2=EXP(sg2)
        cmp=R_ZERO
        cmp(1)=MAXVAL(ABS(sg1-sg2))
        cmp(2)=MAXVAL(ABS(sg1/sg2-R_ONE))
        cmp(3)=MAXVAL(ABS(sg1-sg2))
    ENDSUBROUTINE

    FUNCTION M_TO_LOG_SIGMA_1(m_data, L) RESULT(RES)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        REAL(DP) :: x
        x=m_data%L
        IF (ALLOCATED(m_data%tf_op%m_sc)) THEN
            x=x*m_data%tf_op%m_sc(L)
        ENDIF
        SELECTCASE (m_data%tf_op%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=x
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LOG(LR_TRANSFORM_INV(x, m_data%tf_op%u_bnd(L), &
                    m_data%tf_op%l_bnd(L)))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                RES=LOG(LR_TRANSFORM_INV(x, m_data%tf_op%u_bnd(L),&
                    m_data%tf_op%l_bnd(L)))
        ENDSELECT
    ENDFUNCTION

    FUNCTION M_TO_LOG_SIGMA_2(m_data, m0, L) RESULT(RES)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: m0(:)
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        REAL(DP) :: x
        x=m0(L)
        IF (ALLOCATED(m_data%tf_op%m_sc)) THEN
            x=x*m_data%tf_op%m_sc(L)
        ENDIF
        SELECTCASE (m_data%tf_op%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=x
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LOG(LR_TRANSFORM_INV(x, m_data%tf_op%u_bnd(L), &
                    m_data%tf_op%l_bnd(L)))                              
            CASE(M_AS_LOG_RT_LOG_SIGMA)                                    
                RES=LOG(LR_TRANSFORM_INV(x, m_data%tf_op%u_bnd(L),&
                    m_data%tf_op%l_bnd(L)))
        ENDSELECT
    ENDFUNCTION
    
    SUBROUTINE M_TO_LOG_SIGMA_ELEM_WISE_1(m_in, tf_op,  lsg) 
        REAL(DP), INTENT(IN) :: m_in(:)
        TYPE (TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(IN) :: tf_op
        REAL(DP), INTENT(OUT) :: lsg(:)
        IF (ALLOCATED(tf_op%m_sc)) THEN
            lsg=m_in
            CALL M_TO_LOG_SIGMA_ELEM_WISE(tf_op, lsg)
            RETURN
        ENDIF
        SELECTCASE (tf_op%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                lsg=m_in
            CASE(M_AS_LOG_RT_SIGMA)
                lsg=LOG(LR_TRANSFORM_INV(m_in, tf_op%u_bnd, tf_op%l_bnd))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                lsg=LR_TRANSFORM_INV(m_in, tf_op%u_bnd, tf_op%l_bnd)
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE M_TO_LOG_SIGMA_ELEM_WISE_2(m_in, tf_op) 
        REAL(DP), INTENT(IN) :: m_in(:)
        TYPE (TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(INOUT) :: tf_op
        INTEGER :: L
        L=SIZE(m_in)

        IF (.NOT. ALLOCATED(tf_op%lsg)) ALLOCATE(tf_op%lsg(L))
        IF (.NOT. ALLOCATED(tf_op%sg))  ALLOCATE(tf_op%sg(L))
        IF (.NOT. ALLOCATED(tf_op%d1lsg)) ALLOCATE(tf_op%d1lsg(L))
        IF (.NOT. ALLOCATED(tf_op%d2lsg)) ALLOCATE(tf_op%d2lsg(L))

        IF (ALLOCATED(tf_op%m_sc)) THEN
            CALL M_TO_LOG_SIGMA_ELEM_WISE_2_SC(m_in, tf_op)
            RETURN
        ENDIF
        SELECTCASE (tf_op%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                tf_op%lsg=m_in
                tf_op%d1lsg=R_ONE
                tf_op%d2lsg=R_ZERO
            CASE(M_AS_LOG_RT_SIGMA)
                tf_op%lsg=LOG(LR_TRANSFORM_INV(m_in, tf_op%u_bnd, tf_op%l_bnd))
                tf_op%d1lsg=DER_1_LOG_LR_TRANSFORM_INV(m_in, &
                    tf_op%u_bnd, tf_op%l_bnd)
                tf_op%d2lsg=DER_2_LOG_LR_TRANSFORM_INV(m_in, &
                    tf_op%u_bnd, tf_op%l_bnd)
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                tf_op%lsg=LR_TRANSFORM_INV(m_in, tf_op%u_bnd, tf_op%l_bnd)
                tf_op%d1lsg=DER_1_LOG_LR2_TRANSFORM_INV(m_in, &
                    tf_op%u_bnd, tf_op%l_bnd)
                tf_op%d2lsg=DER_2_LOG_LR2_TRANSFORM_INV(m_in, &
                    tf_op%u_bnd, tf_op%l_bnd)
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE M_TO_LOG_SIGMA_ELEM_WISE_2_SC(m_in, tf_op) 
        REAL(DP), INTENT(IN) :: m_in(:)
        TYPE (TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(INOUT) :: tf_op
        INTEGER :: I
        REAL(DP) :: x, s
        DO I=1, SIZE(m_in)
            x=m_in(I)*tf_op%m_sc(I)
            s=tf_op%m_sc(I)
            SELECTCASE (tf_op%sigma2m)
                CASE(M_AS_LOG_SIGMA) 
                    tf_op%lsg(I)=x
                    tf_op%d1lsg(I)=s
                    tf_op%d1lsg(I)=R_ZERO
                CASE(M_AS_LOG_RT_SIGMA)
                    tf_op%lsg(I)=LOG(LR_TRANSFORM_INV(x, tf_op%u_bnd(I), tf_op%l_bnd(I)))
                    tf_op%d1lsg(I)=DER_1_LOG_LR_TRANSFORM_INV(x, &
                        tf_op%u_bnd(I), tf_op%l_bnd(I))*s
                    tf_op%d2lsg(I)=DER_2_LOG_LR_TRANSFORM_INV(x, &
                        tf_op%u_bnd(I), tf_op%l_bnd(I))*s**2
                CASE(M_AS_LOG_RT_LOG_SIGMA)
                    tf_op%lsg(I)=LR_TRANSFORM_INV(x, tf_op%u_bnd(I), tf_op%l_bnd(I))
                    tf_op%d1lsg(I)=DER_1_LOG_LR2_TRANSFORM_INV(x, &
                        tf_op%u_bnd(I), tf_op%l_bnd(I))*s
                    tf_op%d2lsg(I)=DER_2_LOG_LR2_TRANSFORM_INV(x, &
                        tf_op%u_bnd(I), tf_op%l_bnd(I))*s**2
            ENDSELECT
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE M_TO_LOG_SIGMA_ELEM_WISE_INP(tf_op,  lsg) 
        TYPE (TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(IN) :: tf_op
        REAL(DP), INTENT(INOUT) :: lsg(:)
        IF (ALLOCATED(tf_op%m_sc)) THEN
            lsg=lsg*tf_op%m_sc
        ENDIF
        SELECTCASE (tf_op%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
            CASE(M_AS_LOG_RT_SIGMA)
                lsg=LOG(LR_TRANSFORM_INV(lsg, tf_op%u_bnd, tf_op%l_bnd))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                lsg=LR_TRANSFORM_INV(lsg, tf_op%u_bnd, tf_op%l_bnd)
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE M_TO_LOG_SIGMA_OP_1(m_in, tf_op,  lsg) 
        REAL(DP), INTENT(IN) :: m_in(:)
        TYPE (TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(INOUT) :: tf_op
        REAL(DP), INTENT(OUT) :: lsg(:)
        CALL M_TO_LOG_SIGMA_ELEM_WISE(m_in, tf_op, lsg)
        IF ( .NOT. ASSOCIATED(tf_op%APPLY_NL_TRANSFORM)) RETURN
        CALL tf_op%APPLY_NL_TRANSFORM(tf_op%t_data, lsg, tf_op%lsig_ref)
    ENDSUBROUTINE
    
    SUBROUTINE M_TO_LOG_SIGMA_OP_2(m_in, tf_op) 
        REAL(DP), INTENT(IN) :: m_in(:)
        TYPE (TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(INOUT) :: tf_op
        CALL M_TO_LOG_SIGMA_ELEM_WISE(m_in, tf_op)
        IF (  ASSOCIATED(tf_op%APPLY_NL_TRANSFORM)) THEN
            CALL tf_op%APPLY_NL_TRANSFORM(tf_op%t_data, tf_op%lsg, tf_op%lsig_ref)
        ENDIF
        tf_op%sg=EXP(tf_op%lsg)
    ENDSUBROUTINE
    
    SUBROUTINE M_TO_LOG_SIGMA_OP_CHK(m_in, tf_op, apply_op , lsg) 
        REAL(DP), INTENT(IN) :: m_in(:)
        TYPE (TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(INOUT) :: tf_op
        LOGICAL, INTENT(IN) :: apply_op
        REAL(DP), INTENT(OUT) :: lsg(:)
        CALL M_TO_LOG_SIGMA_ELEM_WISE(m_in, tf_op, lsg)
        IF ( .NOT. apply_op) RETURN
        IF ( .NOT. ASSOCIATED(tf_op%APPLY_NL_TRANSFORM)) RETURN
        CALL tf_op%APPLY_NL_TRANSFORM(tf_op%t_data, lsg, tf_op%lsig_ref)
    ENDSUBROUTINE
    
    SUBROUTINE M_TO_LOG_SIGMA_OP_CHK_INP(tf_op, apply_op , lsg) 
        TYPE (TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(INOUT) :: tf_op
        LOGICAL, INTENT(IN) :: apply_op
        REAL(DP), INTENT(OUT) :: lsg(:)
        CALL M_TO_LOG_SIGMA_ELEM_WISE(tf_op, lsg)
        IF ( .NOT. apply_op) RETURN
        IF ( .NOT. ASSOCIATED(tf_op%APPLY_NL_TRANSFORM)) RETURN
        CALL tf_op%APPLY_NL_TRANSFORM(tf_op%t_data, lsg, tf_op%lsig_ref)
    ENDSUBROUTINE
    
    SUBROUTINE GRAD_WRT_LOG_SIGMA_TO_WRT_M(m_data, apply_op, grad, grad2) 
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        LOGICAL, INTENT(IN) :: apply_op
        REAL(DP), INTENT(INOUT) :: grad(:)
        REAL(DP), INTENT(INOUT), OPTIONAL :: grad2(:)
        IF (  ASSOCIATED(m_data%tf_op%APPLY_NL_TRANSFORM) .AND. apply_op) THEN
            CALL m_data%tf_op%APPLY_NL_TRANSFORM_T(m_data%tf_op%t_data, grad)
        ENDIF
        IF (PRESENT(grad2)) THEN
            grad2=grad*(m_data%tf_op%d2lsg+m_data%tf_op%d1lsg**2)
        ENDIF
        grad=grad*m_data%tf_op%d1lsg
    ENDSUBROUTINE

    SUBROUTINE MULT_HESS_TO_VEC_R_FACTOR(m_data, apply_op, v_in, v_out) 
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        LOGICAL, INTENT(IN) :: apply_op
        REAL(DP), INTENT(IN) :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        v_out=v_in*m_data%tf_op%d1lsg
        IF (  ASSOCIATED(m_data%tf_op%APPLY_NL_TRANSFORM) .AND. apply_op) THEN
            CALL m_data%tf_op%APPLY_NL_TRANSFORM(m_data%tf_op%t_data, v_out)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE MULT_HESS_TO_VEC_L_FACTOR(m_data, apply_op, v_in, v_out) 
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        LOGICAL, INTENT(IN) :: apply_op
        REAL(DP), INTENT(IN) :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        v_out=v_in
        IF (  ASSOCIATED(m_data%tf_op%APPLY_NL_TRANSFORM) .AND. apply_op) THEN
            CALL m_data%tf_op%APPLY_NL_TRANSFORM_T(m_data%tf_op%t_data, v_out)
        ENDIF
        v_out=v_out*m_data%tf_op%d1lsg
    ENDSUBROUTINE
    
    SUBROUTINE CALC_HESS_DIAG_CORR(m_data,  apply_op, enforce_pd, hess_corr) 
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        LOGICAL, INTENT(IN) :: apply_op, enforce_pd
        REAL(DP), INTENT(INOUT) :: hess_corr(:)
        INTEGER :: I
        IF (  ASSOCIATED(m_data%tf_op%APPLY_NL_TRANSFORM) .AND. apply_op) THEN
            CALL m_data%tf_op%APPLY_NL_TRANSFORM_T(m_data%tf_op%t_data, hess_corr)
        ENDIF
        hess_corr=hess_corr*m_data%tf_op%d2lsg
        IF (enforce_pd) THEN
            DO I=1, SIZE(hess_corr)
                hess_corr(I)=MAX(hess_corr(I), R_ZERO)
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE MULT_HESS_TO_VEC_CORRECT_DIAG(m_data, grad, apply_op, v_in, v_out) 
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        LOGICAL, INTENT(IN) :: apply_op
        REAL(DP), INTENT(IN) :: grad(:), v_in(:)
        REAL(DP), INTENT(OUT) :: v_out(:)
        v_out=grad
        IF (  ASSOCIATED(m_data%tf_op%APPLY_NL_TRANSFORM) .AND. apply_op) THEN
            CALL m_data%tf_op%APPLY_NL_TRANSFORM_T(m_data%tf_op%t_data, v_out)
        ENDIF
        v_out=v_in*v_out*m_data%tf_op%d2lsg
    ENDSUBROUTINE

    SUBROUTINE M_2_M_DATA_1(m, tp_in, m_data) 
        REAL(DP), INTENT(IN) :: m(:)
        INTEGER, INTENT(IN) :: tp_in
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data

        IF (tp_in==m_data%TF_op%sigma2m) THEN
            m_data%m=m
            RETURN
        ENDIF

        IF (tp_in==M_AS_LOG_SIGMA) THEN
            CALL LOG_SIGMA_TO_M(m, m_data%tf_op, m_data%m)
        ENDIF
        CALL PRINTF_ERR("Not enough information to transform M between types: ", [tp_in,  m_data%tf_op%sigma2m])
        STOP 10
    ENDSUBROUTINE

    SUBROUTINE M_2_M_1(m, tf_in, tf_out, m_out) 
        REAL(DP), INTENT(IN) :: m(:)
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(IN) :: tf_in
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP), INTENT(IN) :: tf_out
        REAL(DP), INTENT(OUT) :: m_out(:)
        
        IF (tf_in%sigma2m==tf_out%sigma2m) THEN
            m_out=m
            RETURN
        ENDIF
        CALL M_TO_LOG_SIGMA_ELEM_WISE(m, tf_in, m_out)
        CALL LOG_SIGMA_TO_M(tf_out, m_out)
    ENDSUBROUTINE
    
    SUBROUTINE M_2_M_2(m_data_in,  m_data_out) 
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data_in
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data_out
        CALL M_2_M_1(m_data_in%m, m_data_in%tf_op, &
            m_data_out%tf_op, m_data_out%m)
    ENDSUBROUTINE
    
    SUBROUTINE GET_M_SCALE_BY_DEPTHS(anomaly, pow, m_data, m_sc)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        REAL(DP), INTENT(IN) :: pow
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: m_sc(:)
        INTEGER :: Ix, Iy, Iz, L
        REAL(DP) :: w
        IF (ALLOCATED(m_sc)) DEALLOCATE(m_sc)
        ALLOCATE(m_sc(m_data%L))
        m_sc=R_ZERO
        DO Iy=1, anomaly%Ny
            DO Ix=1, anomaly%Nx
                DO Iz=1, anomaly%Nz
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        w=( anomaly%z(Iz-1)+anomaly%z(Iz))/R_TWO
                        w=w**pow
                        m_sc(L)=m_sc(L)+w
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CHANGE_M_SCALE(m_data, m_sc) 
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), ALLOCATABLE, INTENT(IN) :: m_sc(:)
        IF (.NOT. ALLOCATED(m_sc)) RETURN
        CALL M_TO_LOG_SIGMA_ELEM_WISE(m_data%tf_op, m_data%m)
        IF ( .NOT. ALLOCATED(m_data%tf_op%m_sc)) ALLOCATE(m_data%tf_op%m_sc(m_data%L))
        m_data%tf_op%m_sc=m_sc
        CALL LOG_SIGMA_TO_M(m_data%tf_op, m_data%m)
    ENDSUBROUTINE

!-------------  m=log(sigma/sigma0) ----------------------------------------------------------------------!
    
    ELEMENTAL FUNCTION LOG_TRANSFORM_FWD(x, sig0) RESULT(v)
        REAL(DP), INTENT(IN) :: x, sig0
        REAL(DP) :: v
        v=LOG(x/sig0)
    ENDFUNCTION

    ELEMENTAL FUNCTION LOG_TRANSFORM_INV(v, sig0) RESULT(x)
        REAL(DP), INTENT(IN) :: v, sig0
        REAL(DP) :: x
        x=EXP_Z(v)*sig0
    ENDFUNCTION

    ELEMENTAL FUNCTION LOG_TRANSFORM_INV_DER_V(v, sig0) RESULT(RES)
        REAL(DP), INTENT(IN) :: v, sig0
        REAL(DP) :: RES
        RES=LOG_TRANSFORM_INV(v, sig0)
    ENDFUNCTION


!-------------  m=log( (sigma-sigma_min)/(sigma_max- sigma)) ----------------------------------------------------------------!
    
    ELEMENTAL FUNCTION LR_TRANSFORM_FWD(x, u_bnd, l_bnd) RESULT(v)
        REAL(DP), INTENT(IN) :: x, u_bnd, l_bnd
        REAL(DP) :: v
        REAL(DP) :: x0
        x0=MAX(x, NEAREST(l_bnd, R_ONE))
        x0=MIN(x0, NEAREST(u_bnd, -R_ONE))
        v= (x0-l_bnd)/(u_bnd-x0)
        v=LOG(v)
    ENDFUNCTION

    ELEMENTAL FUNCTION LR_TRANSFORM_INV(v, u_bnd, l_bnd) RESULT(sig)
        REAL(DP), INTENT(IN) :: v, u_bnd, l_bnd
        REAL(DP) :: sig
        REAL(DP) :: v0
        IF (v>TINY(R_ONE)) THEN
            v0=EXP_Z(-v)
            sig=(l_bnd*v0+u_bnd)
            sig=sig/(v0+R_ONE)
            sig=MIN(sig, NEAREST(u_bnd, -R_ONE))
        ELSE
            v0=EXP_Z(v)
            sig=(u_bnd*v0+l_bnd)
            sig=sig/(v0+R_ONE)
            sig=MAX(sig, NEAREST(l_bnd,  R_ONE))
        ENDIF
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
    
    ELEMENTAL FUNCTION DER_1_LOG_LR_TRANSFORM_INV(v, u_bnd, l_bnd) RESULT(x)
        REAL(DP), INTENT(IN) :: v, u_bnd, l_bnd
        REAL(DP) :: x
        REAL(DP) :: v0
        v0=EXP_Z(-ABS(v))
        x=v0*(u_bnd-l_bnd)/(v0+R_ONE)
        IF (v>R_ZERO) THEN
            x=x/(l_bnd*v0+u_bnd)
        ELSE
            x=x/(u_bnd*v0+l_bnd)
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


    ELEMENTAL FUNCTION LR_TRANSFORM_INV_DER_X(x, u_bnd, l_bnd) RESULT(RES)
        REAL(DP), INTENT(IN) :: x, u_bnd, l_bnd
        REAL(DP) :: RES
        RES=(x-l_bnd)*(u_bnd-x)/(u_bnd-l_bnd)
        RES=MAX(RES, TINY(R_ONE))
    ENDFUNCTION

!-------------  m=log( ( log(sigma) - log(sigma_min))/(log(sigma_max) - log(sigma))) ----------------------------------------!
    ELEMENTAL FUNCTION LR2_TRANSFORM_FWD(x, sig0, u_bnd, l_bnd) RESULT(v)
        REAL(DP), INTENT(IN) :: x, sig0, u_bnd, l_bnd
        REAL(DP) :: v
        v=LOG_TRANSFORM_FWD(x, sig0)
        v=LR_TRANSFORM_FWD(v, u_bnd, l_bnd)
    ENDFUNCTION

    ELEMENTAL FUNCTION LR2_TRANSFORM_INV(v, sig0, u_bnd, l_bnd) RESULT(x)
        REAL(DP), INTENT(IN) :: v, sig0, u_bnd, l_bnd
        REAL(DP) :: x
        x=LR_TRANSFORM_INV(v, u_bnd, l_bnd)
        x=LOG_TRANSFORM_INV(x, sig0)
    ENDFUNCTION


    ELEMENTAL FUNCTION LR2_TRANSFORM_INV_DER_V(v, sig0, u_bnd, l_bnd) RESULT(RES)
        REAL(DP), INTENT(IN) :: v, sig0, u_bnd, l_bnd
        REAL(DP) :: RES
        REAL(DP) :: a, b
        a=LR2_TRANSFORM_INV(v, sig0, u_bnd, l_bnd)
        b=LR_TRANSFORM_INV_DER_V(v, u_bnd, l_bnd)
        RES=a*b
    ENDFUNCTION
    
    ELEMENTAL FUNCTION LR2_TRANSFORM_INV_DER2_V2(v, sig0, u_bnd, l_bnd) RESULT(RES)
        REAL(DP), INTENT(IN) :: v, sig0, u_bnd, l_bnd
        REAL(DP) :: RES
        REAL(DP) :: a, b, c
        a=LR2_TRANSFORM_INV(v, sig0, u_bnd, l_bnd)
        b=LR_TRANSFORM_INV_DER_V(v, u_bnd, l_bnd)
        c=LR_TRANSFORM_INV_DER2_V2(v, u_bnd, l_bnd)
        RES=a*(c+b**2)
    ENDFUNCTION
    
    ELEMENTAL FUNCTION DER_1_LOG_LR2_TRANSFORM_INV(v, u_bnd, l_bnd) RESULT(x)
        REAL(DP), INTENT(IN) :: v, u_bnd, l_bnd
        REAL(DP) :: x
        x=LR_TRANSFORM_INV_DER_V(v, u_bnd, l_bnd)
    ENDFUNCTION

    ELEMENTAL FUNCTION DER_2_LOG_LR2_TRANSFORM_INV(v, u_bnd, l_bnd) RESULT(x)
        REAL(DP), INTENT(IN) :: v, u_bnd, l_bnd
        REAL(DP) :: x
        x=LR_TRANSFORM_INV_DER2_V2(v, u_bnd, l_bnd)
    ENDFUNCTION

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    FUNCTION Diff_Sigma_By_M(m_data, L) RESULT(RES)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        SELECTCASE (m_data%tf_op%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=LOG_TRANSFORM_INV_DER_V(m_data%m(L), m_data%tf_op%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LR_TRANSFORM_INV_DER_V(m_data%m(L), &
                    m_data%tf_op%u_bnd(L), m_data%tf_op%l_bnd(L))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                RES=LR2_TRANSFORM_INV_DER_V(m_data%m(L), m_data%tf_op%sigma0, &
                    m_data%tf_op%u_bnd(L), m_data%tf_op%l_bnd(L))
        ENDSELECT
    ENDFUNCTION

    FUNCTION Diff2_Sigma_By_M2(m_data, L) RESULT(RES)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        SELECTCASE (m_data%tf_op%sigma2m)
            CASE(M_AS_LOG_SIGMA) 
                RES=LOG_TRANSFORM_INV_DER_V(m_data%m(L), m_data%tf_op%sigma0)
            CASE(M_AS_LOG_RT_SIGMA)
                RES=LR_TRANSFORM_INV_DER2_V2(m_data%m(L), & 
                    m_data%tf_op%u_bnd(L), m_data%tf_op%l_bnd(L))
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                CALL LOGGER_ERROR('Unsupported option !!')
                CALL PRINTF_ERR('File: '//__FILE__//' line:', __LINE__)
                STOP 11
        ENDSELECT
    ENDFUNCTION
    
    SUBROUTINE LOAD_MODEL_DATA_FNAME(fname,  m_data, D, m0)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT), ALLOCATABLE :: D(:,:,:)
        REAL(DP), INTENT(INOUT), ALLOCATABLE, OPTIONAL :: m0(:)
        INTEGER(HID_T) :: file_id
        CALL OPEN_FILE_RD(fname, file_id)
        IF (PRESENT(m0)) THEN
            CALL LOAD_MODEL_DATA_FID(file_id, M_REF_NAME,  m_data, D)
            IF (ALLOCATED(m_data%m)) THEN
                ALLOCATE(m0(m_data%L))
                m0=m_data%m
            ENDIF
            CALL LOAD_MODEL_DATA_FID(file_id, M_NAME,  m_data, D)
            IF ( .NOT. ALLOCATED(m0)) THEN
                ALLOCATE(m0(m_data%L))
                m0=m_data%m
            ENDIF
        ELSE
            CALL LOAD_MODEL_DATA_FID(file_id, M_NAME, m_data, D)
        ENDIF

        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE
    
    SUBROUTINE LOAD_MODEL_DATA_FID2(file_id,  m_data, D, m0)
        INTEGER(HID_T), INTENT(IN) :: file_id
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT), ALLOCATABLE :: D(:,:,:)
        REAL(DP), INTENT(INOUT), ALLOCATABLE, OPTIONAL :: m0(:)
        IF (PRESENT(m0)) THEN
            CALL LOAD_MODEL_DATA_FID(file_id, M_REF_NAME,  m_data, D)
            IF (ALLOCATED(m_data%m)) THEN
                ALLOCATE(m0(m_data%L))
                m0=m_data%m
            ENDIF
            CALL LOAD_MODEL_DATA_FID(file_id, M_NAME,  m_data, D)
            IF ( .NOT. ALLOCATED(m0)) THEN
                ALLOCATE(m0(m_data%L))
                m0=m_data%m
            ENDIF
        ELSE
            CALL LOAD_MODEL_DATA_FID(file_id, M_NAME, m_data, D)
        ENDIF

    ENDSUBROUTINE
    
    SUBROUTINE LOAD_MODEL_DATA_FNAME2(fname, fname_m,  m_data, mf)
        CHARACTER(len=*), INTENT(IN) :: fname, fname_m
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT) :: mf
        REAL(DP), ALLOCATABLE :: D(:,:,:)
        CALL LOAD_MODEL_DATA(fname, M_NAME, m_data, D)
        CALL LOAD_AND_CONVERT_M_VALUES(fname_m, m_data,  mf)
    ENDSUBROUTINE
    
    SUBROUTINE LOAD_REFERENCE_MODEL_FNAME_1(fname, ref_nm, m)
        CHARACTER(len=*), INTENT(IN) :: fname, ref_nm
        REAL(DP),  ALLOCATABLE,  INTENT(INOUT) :: m(:)
        TYPE(MODEL_PARAMETRIZATION_TYPE) :: m_data
        INTEGER(HID_T) :: file_id
        INTEGER, ALLOCATABLE :: LL(:)
        REAL(DP), ALLOCATABLE :: sig_ref(:, :, :)
        CALL OPEN_FILE_RD(fname, file_id)
        IF (ALLOCATED(m)) DEALLOCATE(m)
        CALL LOAD_MODEL_DATA_FID(file_id, ref_nm,  m_data)
        IF (ALLOCATED(m_data%m)) THEN
            ALLOCATE(m(SIZE(m_data%m)))
            m=m_data%m
        ELSEIF (OBJECT_EXISTS(file_id, ref_nm)) THEN
            CALL GET_DIMENSIONS(file_id, ref_nm, LL)
            ALLOCATE(sig_ref(LL(1), LL(2), LL(3)))
            CALL READ_ARRAY(file_id, ref_nm, sig_ref)
            ALLOCATE(m(m_data%L))
            CALL SIGMA_TO_M(sig_ref, m_data, m)
        ENDIF

        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE
    
    SUBROUTINE LOAD_REFERENCE_MODEL_FNAME_2(fname, ref_nm, m_data, m, sig3d)
        CHARACTER(len=*), INTENT(IN) :: fname, ref_nm
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP),  ALLOCATABLE,  INTENT(INOUT) :: m(:)
        LOGICAL, INTENT(OUT), OPTIONAL :: sig3d
        TYPE(MODEL_PARAMETRIZATION_TYPE) :: m_data0
        INTEGER(HID_T) :: file_id
        INTEGER, ALLOCATABLE :: LL(:)
        REAL(DP), ALLOCATABLE :: sig_ref(:, :, :)
        CALL OPEN_FILE_RD(fname, file_id)
        IF (ALLOCATED(m)) DEALLOCATE(m)
        IF (OBJECT_EXISTS(file_id, ref_nm)) THEN
            CALL GET_DIMENSIONS(file_id, ref_nm, LL)
            IF (PRESENT(sig3d)) sig3d= SIZE(LL)==3 
            IF (SIZE(LL)==1) THEN
                CALL LOAD_MODEL_DATA_FID(file_id, ref_nm,  m_data0)
                ALLOCATE(m(SIZE(m_data0%m)))
                CALL M_TO_M(m_data0%m, m_data0%tf_op,  &
                    m_data%tf_op, m)
            ELSEIF (SIZE(LL)==3) THEN
                ALLOCATE(sig_ref(LL(1), LL(2), LL(3)))
                CALL READ_ARRAY(file_id, ref_nm, sig_ref)
                ALLOCATE(m(m_data%L))
                CALL SIGMA_TO_M_AS_LOG_SIGMA(sig_ref, m_data, m)
            ENDIF
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id)
        IF (ALLOCATED(m)) THEN
            CALL LOGGER('Reference model '//ref_nm//' is loaded from '//fname)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE LOAD_MODEL_DATA_FNAME_DS(fname, ds_nm,  m_data, D)
        CHARACTER(len=*), INTENT(IN) :: fname
        CHARACTER(len=*), INTENT(IN) :: ds_nm
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT), ALLOCATABLE :: D(:,:,:)
        INTEGER(HID_T) :: file_id
        CALL OPEN_FILE_RD(fname, file_id)
        CALL LOAD_MODEL_DATA_FID(file_id, ds_nm, m_data, D)

        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE LOAD_MODEL_DATA_FID(file_id, m_ds,  m_data, D)
        INTEGER(HID_T), INTENT(IN) :: file_id
        CHARACTER(len=*), INTENT(IN) :: m_ds
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT), ALLOCATABLE, OPTIONAL :: D(:,:,:)
        INTEGER, ALLOCATABLE :: N3(:)
        INTEGER :: L, sig2m_file, sig2m_solver
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP) :: tf_op_f
        REAL(DP), ALLOCATABLE :: m(:)
        LOGICAL:: sig2m_leg
        IF (ALLOCATED(m_data%mask)) DEALLOCATE(m_data%mask)
        IF (ALLOCATED(m_data%siga)) DEALLOCATE(m_data%siga)
        
        CALL GET_DIMENSIONS(file_id, MASK_NAME, N3)
        ALLOCATE(m_data%mask(N3(1), N3(2), N3(3)))
        ALLOCATE(m_data%siga(N3(1), N3(2), N3(3)))
        CALL READ_ARRAY(file_id, MASK_NAME, m_data%mask)
        
        L=MAXVAL(m_data%mask)
        m_data%L=L

        IF (ALLOCATED(m_data%m)) DEALLOCATE(m_data%m)
        IF (ALLOCATED(m_data%tf_op%u_bnd)) DEALLOCATE(m_data%tf_op%u_bnd)
        IF (ALLOCATED(m_data%tf_op%l_bnd)) DEALLOCATE(m_data%tf_op%l_bnd)
        
        IF (ALLOCATED(m_data%u_bnd_sig)) DEALLOCATE(m_data%u_bnd_sig)
        IF (ALLOCATED(m_data%l_bnd_sig)) DEALLOCATE(m_data%l_bnd_sig)

        ALLOCATE(m_data%m(1:L))
        ALLOCATE(m_data%u_bnd_sig(L))
        ALLOCATE(m_data%l_bnd_sig(L))

        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, Sig0_NAME, m_data%tf_op%sigma0)
            
        sig2m_file=-1
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, Sig2M_NAME, sig2m_file)
        sig2m_leg=sig2m_file ==-1
           
        IF (sig2m_leg) sig2m_file=TRY_TO_GUESS_SIGMA_2_M(file_id)
        tf_op_f%sigma2m=sig2m_file
        IF (PRESENT(D)) THEN
            IF (OBJECT_EXISTS(file_id, D_E_nm)) THEN
                CALL GET_DIMENSIONS(file_id, D_E_nm, N3)
                ALLOCATE(D(N3(1), N3(2), N3(3)))
                CALL READ_ARRAY(file_id, D_E_nm, D)
            ENDIF
        ENDIF
        sig2m_solver=m_data%tf_op%sigma2m
        IF (sig2m_file >= M_AS_LOG_SIGMA  ) THEN
            CALL PRINT_M_PARAMETRIZATION(sig2m_file, 'input')
        ELSE
            CALL PRINTF_LOG('Assumed M parametrtization in input file: ', sig2m_file)
        ENDIF

        CALL LOAD_BND_DATA(file_id, 'MIN', m_data%mask, m_data%tf_op%sigma0, &
            m_data%L, m_data%l_bnd_sig)
        IF (.NOT. ALLOCATED(m_data%l_bnd_sig) .AND. m_data%mm(1) >R_ZERO) THEN
            ALLOCATE(m_data%l_bnd_sig(L))
            m_data%l_bnd_sig=m_data%mm(1)
        ENDIF
        
        CALL LOAD_BND_DATA(file_id, 'MAX', m_data%mask, m_data%tf_op%sigma0, &
            m_data%L, m_data%u_bnd_sig)
        IF (.NOT. ALLOCATED(m_data%u_bnd_sig) .AND. m_data%mm(2) >R_ZERO) THEN
            ALLOCATE(m_data%u_bnd_sig(L))
            m_data%u_bnd_sig=m_data%mm(2)
        ENDIF
        
        IF (m_data%tf_op%sigma2m/=M_AS_LOG_SIGMA) THEN
            ALLOCATE(m_data%tf_op%u_bnd(L))
            ALLOCATE(m_data%tf_op%l_bnd(L))
            IF (m_data%tf_op%sigma2m==M_AS_LOG_RT_SIGMA) THEN
                m_data%tf_op%u_bnd=m_data%u_bnd_sig
                m_data%tf_op%l_bnd=m_data%l_bnd_sig
            ELSEIF (m_data%tf_op%sigma2m==M_AS_LOG_RT_LOG_SIGMA) THEN
                m_data%tf_op%u_bnd=LOG(m_data%u_bnd_sig)
                m_data%tf_op%l_bnd=LOG(m_data%l_bnd_sig)
            ENDIF
        ENDIF
        IF (tf_op_f%sigma2m/=M_AS_LOG_SIGMA) THEN
            ALLOCATE(tf_op_f%u_bnd(L))
            ALLOCATE(tf_op_f%l_bnd(L))
            IF (tf_op_f%sigma2m==M_AS_LOG_RT_SIGMA) THEN
                tf_op_f%u_bnd=m_data%u_bnd_sig
                tf_op_f%l_bnd=m_data%l_bnd_sig
            ELSEIF (tf_op_f%sigma2m==M_AS_LOG_RT_LOG_SIGMA) THEN
                tf_op_f%u_bnd=LOG(m_data%u_bnd_sig)
                tf_op_f%l_bnd=LOG(m_data%l_bnd_sig)
            ENDIF
        ENDIF

        IF (OBJECT_EXISTS(file_id, m_ds)) THEN
            CALL GET_DIMENSIONS(file_id, m_ds, N3)
            IF (SIZE(N3)==1) THEN
                ALLOCATE(m(L))
                CALL READ_ARRAY(file_id, m_ds,  m)
                CALL M_TO_M(m, tf_op_f, m_data%tf_op, m_data%m)
            ELSE
                DEALLOCATE(m_data%m)
            ENDIF
        ELSE
            DEALLOCATE(m_data%m)
        ENDIF
        
        IF (OBJECT_EXISTS(file_id, HDF5_COND_NAME)) THEN
            CALL READ_ARRAY(file_id, HDF5_COND_NAME,  m_data%siga)
        ENDIF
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
        m_type=M_AS_LOG_SIGMA
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, Sig2M_NAME, m_type)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, MISFIT_NAME, mf)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE
    
    SUBROUTINE LOAD_AND_CONVERT_M_VALUES(fname, m_data,  mf)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        REAL(DP),  ALLOCATABLE  :: m_val(:)
        REAL(DP), INTENT(INOUT) :: mf
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP) :: tf_op_f
        INTEGER :: L
        CALL LOAD_M_VALUES_BY_FNAME(fname, m_val, tf_op_f%sigma2m, mf)

        IF (tf_op_f%sigma2m/=m_data%tf_op%sigma2m) THEN
            L=SIZE(m_val)
            ALLOCATE(tf_op_f%u_bnd(L))
            ALLOCATE(tf_op_f%l_bnd(L))
            IF (tf_op_f%sigma2m==M_AS_LOG_RT_SIGMA) THEN
                tf_op_f%u_bnd=m_data%u_bnd_sig
                tf_op_f%l_bnd=m_data%l_bnd_sig
            ELSEIF (tf_op_f%sigma2m==M_AS_LOG_RT_LOG_SIGMA) THEN
                tf_op_f%u_bnd=LOG(m_data%u_bnd_sig)
                tf_op_f%l_bnd=LOG(m_data%l_bnd_sig)
            ENDIF
        ENDIF
        CALL M_TO_M(m_val, tf_op_f, m_data%tf_op, m_data%m)

    ENDSUBROUTINE


    SUBROUTINE LOAD_BND_DATA(file_id, mm, mask, sig0, L, bnd)
        INTEGER(HID_T), INTENT(IN) :: file_id
        CHARACTER(len=*), INTENT(IN) :: mm
        INTEGER, INTENT(IN) :: mask(:, :, :)
        REAL(DP), INTENT(IN) :: sig0
        INTEGER, INTENT(IN) :: L
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: bnd(:)
        INTEGER, ALLOCATABLE :: LL(:)
        REAL(DP), ALLOCATABLE :: sig(:, :, :)
        CHARACTER(len=MAX(LEN_TRIM(MAX_M_NAME), LEN_TRIM(MAX_SIGMA_NAME), LEN_TRIM(mm))) :: ds_bnd
        IF (ALLOCATED(bnd)) DEALLOCATE(bnd)

        ds_bnd=mm//MAX_SIGMA_NAME(4:)
        IF (OBJECT_EXISTS(file_id, ds_bnd)) THEN
            CALL GET_DIMENSIONS(file_id, ds_bnd, LL)
            IF (SIZE(LL)==3) THEN
                ALLOCATE(sig(LL(1), LL(2), LL(3)))
                CALL READ_ARRAY(file_id, ds_bnd, sig)
                ALLOCATE(bnd(L))
                CALL CALC_M_AS_LOG_SIGMA(sig, &
                   mask, sig0, &
                   bnd)
               bnd=EXP(bnd)
            ELSEIF (LL(1)==L .AND. SIZE(LL)==1 ) THEN
                ALLOCATE(bnd(L))
                CALL READ_ARRAY(file_id, ds_bnd, bnd)
            ELSE
                CALL PRINTF_ERR('Incorrect size of '//TRIM(ds_bnd), LL)
                STOP 10
            ENDIF
            RETURN
        ENDIF
        ds_bnd=mm//MAX_M_NAME(4:)
        IF (OBJECT_EXISTS(file_id, ds_bnd)) THEN
            CALL GET_DIMENSIONS(file_id, ds_bnd, LL)
            IF (LL(1)==L .AND. SIZE(LL)==1 ) THEN
                CALL LOGGER('GEMMIE assume that '//TRIM(ds_bnd)//&
                    ' based on log(sigma/sigma0) parametrization')
                ALLOCATE(bnd(L))
                CALL READ_ARRAY(file_id, ds_bnd, bnd)
                bnd=EXP(bnd)*sig0
            ELSE
                CALL PRINTF_ERR('Incorrect size of '//TRIM(ds_bnd), LL)
                STOP 10
            ENDIF
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE LOAD_REFERENCE_COND(fname, sig_nm, sig_ref)
        CHARACTER(len=*), INTENT(IN) :: fname
        CHARACTER(len=*), INTENT(IN) :: sig_nm
        REAL(DP), INTENT(INOUT), ALLOCATABLE :: sig_ref(:,:,:)
        INTEGER(HID_T) :: file_id
        INTEGER, ALLOCATABLE  :: LL(:)
        CALL OPEN_FILE_RD(fname, file_id)
        CALL GET_DIMENSIONS(file_id, sig_nm, LL)
        ALLOCATE(sig_ref(LL(1), LL(2), LL(3)))
        CALL READ_ARRAY(file_id, sig_nm, sig_ref)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE COPY_SIGMA_REFS(fname_in, fname_out, nm)
        CHARACTER(len=*), INTENT(IN) :: fname_in, fname_out
        CHARACTER(len=*), INTENT(IN), OPTIONAL :: nm
        INTEGER(HID_T) :: file_id_in, file_id_out
        CALL OPEN_FILE_RD(fname_in, file_id_in)
        CALL OPEN_FILE_RW(fname_out, file_id_out)
        IF (PRESENT(nm)) THEN
            IF (OBJECT_EXISTS(file_id_in, nm)) THEN
                CALL COPY_GROUP(file_id_in, file_id_out, nm)
            ENDIF
        ELSE
            IF (OBJECT_EXISTS(file_id_in, SIG_STAB_REF_NAME)) THEN
                CALL COPY_GROUP(file_id_in, file_id_out, SIG_STAB_REF_NAME)
            ENDIF
            IF (OBJECT_EXISTS(file_id_in, SIG_PRM_REF_NAME)) THEN
                CALL COPY_GROUP(file_id_in, file_id_out, SIG_PRM_REF_NAME)
            ENDIF
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id_in)
        CALL FINALIZE_WORK_WITH_FILE(file_id_out)
    ENDSUBROUTINE


    SUBROUTINE SAVE_CONDUCTIVITY_DATA(fname, sig, nm)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), INTENT(IN) :: sig(:,:,:)
        CHARACTER(len=*), INTENT(IN), OPTIONAL :: nm
        INTEGER(HID_T) :: file_id
        CALL OPEN_OR_CREATE_FILE_RW(fname, file_id)
        IF (PRESENT(nm)) THEN
            CALL WRITE_ARRAY(sig, nm, file_id)
            CALL ADD_ATTRIBUTE(file_id, nm, 'Unit', 'S/m')
        ELSE
            CALL WRITE_ARRAY(sig, HDF5_COND_NAME, file_id)
            CALL ADD_ATTRIBUTE(file_id, HDF5_COND_NAME, 'Unit', 'S/m')
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE SAVE_MODEL_DATA(fname, m_data, siga, m_ref)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        REAL(DP), OPTIONAL, INTENT(IN) :: m_ref(:)
        INTEGER(HID_T) :: file_id
        CALL INIT_WORK_WITH_FILE(fname, file_id)

        CALL SAVE_M_AS_LOG_SIGMA(file_id, m_data)
        IF (ALLOCATED(m_data%u_bnd_sig)) CALL WRITE_ARRAY(m_data%u_bnd_sig, MAX_SIGMA_NAME, file_id)
        IF (ALLOCATED(m_data%l_bnd_sig)) CALL WRITE_ARRAY(m_data%l_bnd_sig, MIN_SIGMA_NAME, file_id)
        CALL WRITE_ARRAY(m_data%mask, MASK_NAME, file_id) 
        CALL WRITE_ARRAY(siga,  Siga_NAME, file_id)
        IF (PRESENT(m_ref)) THEN
            CALL SAVE_M_REF_AS_LOG_SIGMA(file_id, m_data, m_ref, &
               M_REF_NAME)
        ENDIF
        IF (ALLOCATED(m_data%tf_op%tf_op_descp)) THEN
            CALL ADD_ATTRIBUTE(file_id, TF_OP_NAME, m_data%tf_op%tf_op_descp )
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE SAVE_INVERSION_DATA(fname, m_data, D, K, mf2)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), ALLOCATABLE, INTENT(IN) :: D(:,:,:)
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
        CALL INIT_WORK_WITH_FILE( fname2, file_id)
        CALL SAVE_M_AS_LOG_SIGMA(file_id, m_data)

        IF (ALLOCATED(D)) THEN
            CALL WRITE_ARRAY(D, D_E_nm, file_id)
        ENDIF
        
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
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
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
        CALL INIT_WORK_WITH_FILE( fname2, file_id)
        
        CALL SAVE_M_AS_LOG_SIGMA(file_id, m_data)
        IF (mf2> R_ZERO) THEN
            CALL ADD_ATTRIBUTE(file_id, MISFIT_NAME, SQRT(mf2))
        ELSE
            CALL ADD_ATTRIBUTE(file_id, Iter_NAME, K)
        ENDIF
        IF (ALLOCATED(m_data%tf_op%tf_op_descp)) THEN
            CALL ADD_ATTRIBUTE(file_id, TF_OP_NAME, m_data%tf_op%tf_op_descp )
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE
    
    SUBROUTINE SAVE_GUESS(fname, m_data, D, K)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), ALLOCATABLE, INTENT(IN)  :: D(:, :, :)
        INTEGER, INTENT(IN) :: K
        CHARACTER(len=LEN_TRIM(fname)+6) ::fname2
        INTEGER :: N
        INTEGER(HID_T) :: file_id
        
        N=LEN_TRIM(fname)
        fname2=fname(1:N-3)//"_"//'guess'//".h5"
        CALL INIT_WORK_WITH_FILE( fname2, file_id)
        CALL SAVE_M_AS_LOG_SIGMA(file_id, m_data)
        
        CALL ADD_ATTRIBUTE(file_id, Iter_NAME, K)
        CALL WRITE_ARRAY(m_data%siga, HDF5_COND_NAME, file_id)
        IF (ALLOCATED(D)) THEN
            CALL WRITE_ARRAY(D, D_E_nm, file_id)
        ENDIF
        IF (ALLOCATED(m_data%tf_op%tf_op_descp)) THEN
            CALL ADD_ATTRIBUTE(file_id, TF_OP_NAME, m_data%tf_op%tf_op_descp )
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE
    
    SUBROUTINE SAVE_M_AS_LOG_SIGMA(file_id, m_data)
        INTEGER(HID_T), INTENT(IN) :: file_id
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP) :: tf_out
        REAL(DP), ALLOCATABLE :: m_out(:)
        ALLOCATE(m_out(m_data%L))
        tf_out%sigma2m=M_AS_LOG_SIGMA
        tf_out%sigma0=R_ONE
        CALL M_TO_M(m_data%m, m_data%tf_op, tf_out, m_out)
        CALL WRITE_ARRAY(m_out, M_NAME, file_id)
        CALL ADD_ATTRIBUTE(file_id, Sig2M_NAME, M_AS_LOG_SIGMA)
        CALL ADD_ATTRIBUTE(file_id, Sig0_NAME, tf_out%sigma0)
    ENDSUBROUTINE
    
    SUBROUTINE SAVE_M_REF_AS_LOG_SIGMA(file_id, m_data, m_ref, m_nm)
        INTEGER(HID_T), INTENT(IN) :: file_id
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: m_ref(:)
        CHARACTER(len=*), INTENT(IN) :: m_nm
        TYPE(TRANSFORM_M_TO_LOG_SIGMA_OP) :: tf_out
        REAL(DP), ALLOCATABLE :: m_out(:)
        ALLOCATE(m_out(m_data%L))
        tf_out%sigma2m=M_AS_LOG_SIGMA
        tf_out%sigma0=R_ONE
        CALL M_TO_M(m_ref, m_data%tf_op, tf_out, m_out)
        CALL WRITE_ARRAY(m_out, m_nm, file_id)
    ENDSUBROUTINE

    SUBROUTINE SAVE_MASK(fname, mask)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER, INTENT(IN) :: mask(:,:,:)
        INTEGER(HID_T) :: file_id
        CALL INIT_WORK_WITH_FILE(TRIM(fname), file_id)
        CALL WRITE_ARRAY(mask,  MASK_NAME, file_id) 
        CALL FINALIZE_WORK_WITH_FILE(file_id)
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
