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
    CHARACTER(len=*), PUBLIC, PARAMETER :: SW_NAME="Stab_Weight"
    CHARACTER(len=*), PUBLIC, PARAMETER :: MGRAD_NAME="Grad_MF"
    CHARACTER(len=*), PUBLIC, PARAMETER :: TFGRAD_NAME="Grad_TF"

    CHARACTER(len=*), PUBLIC, PARAMETER :: MAX_M_NAME="MAX_M"
    CHARACTER(len=*), PUBLIC, PARAMETER :: MIN_M_NAME="MIN_M"
    CHARACTER(len=*), PUBLIC, PARAMETER :: M_WEIGHTS_NAME="M_SCALE"

    CHARACTER(len=*), PUBLIC, PARAMETER :: MAX_SIGMA_NAME="MAX_SIGMA"
    CHARACTER(len=*), PUBLIC, PARAMETER :: MIN_SIGMA_NAME="MIN_SIGMA"

    CHARACTER(len=*), PUBLIC, PARAMETER :: Sig0_NAME="Sigma_0"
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
        LOGICAL :: lr_transform=.FALSE.
    ENDTYPE

    INTEGER, PUBLIC, PARAMETER :: Next_Y=2
    INTEGER, PUBLIC, PARAMETER :: Prev_Y=1

    INTERFACE SIGMA_BY_M
        MODULE PROCEDURE Sigma_By_M_ALL
        MODULE PROCEDURE Sigma_By_M_index
    ENDINTERFACE

     

    PUBLIC :: MODEL_DOMAIN_TYPE, LOAD_MODEL_DATA, SAVE_MODEL_DATA
    PUBLIC :: CALL_M_VALS_BY_SIGMA_AVERAGING, Calc_M_by_Sigma_LOG
    PUBLIC :: Sigma_By_M, Diff_Sigma_By_M, GET_M_BY_SIGMA, UPDATE_SIGMA
    PUBLIC :: SAVE_M_DATA, SAVE_INVERSION_DATA, SAVE_MASK
    PUBLIC :: SAVE_CONDUCTIVITY_DATA, LOAD_M_VALUES_BY_FNAME
    PUBLIC :: GET_L_FOR_NEXT_Iy, GET_L_FOR_PREV_Iy, GET_L_M_FOR_NB_ALONG_Y
    PUBLIC :: LOG_SIGMA_BY_M_LR, DIFF_LOG_SIGMA_BY_M_LR

    PUBLIC :: SAVE_GRADIENT_DATA

    PUBLIC :: LR_TRANSFORM_INV, LR_TRANSFORM_FWD 
    PUBLIC :: LR_TRANSFORM_INV_DER_X, LR_TRANSFORM_INV_DER_V
    PUBLIC :: RESCALE_M_BY_DEPTHS
CONTAINS

    SUBROUTINE CALL_M_VALS_BY_SIGMA_AVERAGING(siga, siga_max, siga_min, m_data)
        REAL(DP), INTENT(IN) :: siga(1:,1:, 1:)
        REAL(DP), ALLOCATABLE, INTENT(IN) :: siga_max(:,:, :)
        REAL(DP), ALLOCATABLE, INTENT(IN) :: siga_min(:,:, :)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), ALLOCATABLE :: m_min(:), m_max(:)
        CALL Calc_M_by_Sigma_LOG(siga,m_data%mask, m_data%sigma0, m_data%m)
        IF (m_data%lr_transform) THEN
            ALLOCATE(m_min(SIZE(m_data%m)))
            ALLOCATE(m_max(SIZE(m_data%m)))
            CALL Calc_M_by_Sigma_LOG(siga_max, m_data%mask, m_data%sigma0, m_max)
            CALL Calc_M_by_Sigma_LOG(siga_min, m_data%mask, m_data%sigma0, m_min)
            m_max=EXP(m_max)*m_data%sigma0
            m_min=EXP(m_min)*m_data%sigma0
            m_data%m=EXP(m_data%m)*m_data%sigma0
            m_data%m=(m_data%m-m_min)/(m_max-m_data%m)
            m_data%m=LOG(m_data%m)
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
                        m_vals(L)=LOG( siga(K,J,I)/sigma0)+m_vals(L)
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


    SUBROUTINE UPDATE_SIGMA(m_data)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data

        m_data%sigma_min_max=[HUGE(R_ONE), -HUGE(R_ONE)]
        IF (.NOT. m_data%lr_transform) THEN
            CALL UPDATE_SIGMA_LOG(m_data)
        ELSE
            CALL UPDATE_SIGMA_LR(m_data)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE UPDATE_SIGMA_LOG(m_data)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        INTEGER ::I, J, K, L
        DO I=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
            DO J=1, SIZE(m_data%mask,2)
                DO K=1, SIZE(m_data%mask,1)
                    L=m_data%mask(K,J,I)
                    IF (L>0) THEN
                        m_data%siga(K,J,I)=m_data%sigma0*EXP(m_data%m(L))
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

    SUBROUTINE UPDATE_SIGMA_LR(m_data)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        INTEGER ::I, J, K, L
        REAL(DP) :: sig, sig0
        DO I=LBOUND(m_data%mask,3), UBOUND(m_data%mask,3)
            DO J=1, SIZE(m_data%mask,2)
                DO K=1, SIZE(m_data%mask,1)
                    L=m_data%mask(K,J,I)
                    IF (L>0) THEN
                        sig0=EXP_Z(m_data%m(L))
                        IF (sig0>R_ONE) THEN
                            sig0=R_ONE/sig0
                            sig=(m_data%l_bnd(L)*sig0+m_data%u_bnd(L))
                            sig=sig/(sig0+R_ONE)
                        ELSE
                            sig=(m_data%u_bnd(L)*sig0+m_data%l_bnd(L))
                            sig=sig/(sig0+R_ONE)
                        ENDIF
                        m_data%siga(K, J, I)=sig

                        m_data%sigma_min_max(1)=MIN(&
                            m_data%sigma_min_max(1), sig)
                        m_data%sigma_min_max(2)=MAX(&
                            m_data%sigma_min_max(2), sig)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
!        PRINT*, "MIN", MINVAL(m_data%siga), m_data%sigma_min_max(1)
!        PRINT*, "MAX", MAXVAL(m_data%siga), m_data%sigma_min_max(2)
    ENDSUBROUTINE

    SUBROUTINE Sigma_By_M_index(m_data, I, J, K, siga)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) ::I, J, K
        REAL(DP), INTENT(INOUT) :: siga
        INTEGER :: L
        L=m_data%mask(K,J,I)
        IF (L>0) THEN
            IF (.NOT. m_data%lr_transform) THEN
                siga=EXP(m_data%m(L))
                siga=m_data%sigma0*siga
            ELSE
                siga=SIGMA_BY_M_LR(m_data, L)
            ENDIF
        ELSE
            siga=m_data%siga(K,J,I)
        ENDIF 
    ENDSUBROUTINE

    FUNCTION SIGMA_BY_M_LR(m_data, L) RESULT(RES)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        RES=LR_TRANSFORM_INV(m_data%m(L), m_data%u_bnd(L), &
            m_data%l_bnd(L))
    ENDFUNCTION


    FUNCTION GET_M_BY_SIGMA(sig, m_data) RESULT(RES)
        REAL(DP), INTENT(IN) :: sig
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP) :: RES
        IF (.NOT. m_data%lr_transform) THEN
            RES=LOG(sig/m_data%sigma0)
        ELSE
            RES=LR_TRANSFORM_FWD(sig, m_data%max_m, m_data%min_m)
        ENDIF
    ENDFUNCTION

    PURE FUNCTION LR_TRANSFORM_INV(v, u_bnd, l_bnd) RESULT(x)
        REAL(DP), INTENT(IN) :: v, u_bnd, l_bnd
        REAL(DP) :: x
        REAL(DP) :: v0
        IF (v>R_ZERO) THEN
            v0=EXP_Z(-v)
            x=(l_bnd*v0+u_bnd)
            x=x/(v0+R_ONE)
        ELSE
            v0=EXP_Z(v)
            x=(u_bnd*v0+l_bnd)
            x=x/(v0+R_ONE)
        ENDIF
    ENDFUNCTION

    PURE FUNCTION LR_TRANSFORM_FWD(x, u_bnd, l_bnd) RESULT(v)
        REAL(DP), INTENT(IN) :: x, u_bnd, l_bnd
        REAL(DP) :: v
        v= (x-l_bnd)/(u_bnd-x)
        v=LOG(v)
    ENDFUNCTION

    PURE FUNCTION LR_TRANSFORM_INV_DER_V(v, u_bnd, l_bnd) RESULT(RES)
        REAL(DP), INTENT(IN) :: v, u_bnd, l_bnd
        REAL(DP) :: RES
        RES=EXP_Z(-ABS(v))
        RES=RES*(u_bnd-l_bnd)/(R_ONE+RES)**2
    ENDFUNCTION

    PURE FUNCTION LR_TRANSFORM_INV_DER_X(x, u_bnd, l_bnd) RESULT(RES)
        REAL(DP), INTENT(IN) :: x, u_bnd, l_bnd
        REAL(DP) :: RES
        RES=(x-l_bnd)*(u_bnd-x)/(u_bnd-l_bnd)
    ENDFUNCTION

    FUNCTION Diff_Sigma_By_M(m_data, L) RESULT(diff_sig)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: diff_sig
        IF (.NOT. m_data%lr_transform) THEN
            diff_sig=m_data%sigma0*EXP(m_data%m(L))
        ELSE
            diff_sig=LR_TRANSFORM_INV_DER_V(&
                m_data%m(L), m_data%u_bnd(L), m_data%l_bnd(L))
        ENDIF
    ENDFUNCTION

    FUNCTION LOG_SIGMA_BY_M_LR(m_data, L) RESULT(RES)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        RES=LOG( SIGMA_BY_M_LR(m_data,L)/m_data%sigma0)
    ENDFUNCTION


    FUNCTION DIFF_LOG_SIGMA_BY_M_LR(m_data, L) RESULT(RES)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) :: L
        REAL(DP) :: RES
        REAL(DP) :: m, e, a, b
        m=m_data%m(L)
        a=m_data%l_bnd(L)
        b=m_data%u_bnd(L)
        IF (m>R_ZERO ) THEN
           e=EXP_Z(-m)
           RES=(b-a)*e/(R_ONE+e)/(a*e+b)    
        ELSE
           e=EXP_Z(m)
           RES=(b-a)*e/(R_ONE+e)/(b*e+a)    
        ENDIF
    ENDFUNCTION


    SUBROUTINE LOAD_MODEL_DATA(fname, mpi, m_data, D)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), INTENT(INOUT), ALLOCATABLE :: D(:,:,:)
        INTEGER(HID_T) :: file_id
        INTEGER :: L, MV
        LOGICAL :: chk_w
        CALL OPEN_FILE_RD(fname, file_id, mpi)
        CALL READ_ARRAY(file_id, MASK_NAME, mpi, m_data%mask)
        CALL GET_MASK_FROM_NEIGHBOUR(m_data, mpi)
        
        L=MAXVAL(m_data%mask)
        IF (mpi%comm_size>1)   CALL GET_MAX(L, mpi%comm)
        m_data%L=L
        IF (ALLOCATED(m_data%m)) DEALLOCATE(m_data%m)
        IF (ALLOCATED(m_data%m_weights)) DEALLOCATE(m_data%m_weights)
        ALLOCATE(m_data%m(1:L))
        IF (mpi%master) THEN
            CALL READ_ARRAY(file_id, M_NAME, m_data%m)
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id,Sig0_NAME, m_data%sigma0)
            IF (ALLOCATED(D)) THEN
                IF (OBJECT_EXISTS(file_id, D_E_nm)) THEN
                    CALL READ_ARRAY(file_id, D_E_nm, D)
                ENDIF
            ENDIF

            CALL LOAD_M_BNDS(file_id, MAX_SIGMA_NAME, L, m_data%u_bnd)
            CALL LOAD_M_BNDS(file_id, MIN_SIGMA_NAME, L, m_data%l_bnd)
            m_data%lr_transform= ALLOCATED(m_data%u_bnd) .AND. ALLOCATED(m_data%l_bnd)

            IF (.NOT. m_data%lr_transform) THEN
                CALL LOAD_M_BNDS(file_id, MAX_M_NAME, L, m_data%u_bnd)
                CALL LOAD_M_BNDS(file_id, MIN_M_NAME, L, m_data%l_bnd)
            ENDIF

            IF (OBJECT_EXISTS(file_id, M_WEIGHTS_NAME)) THEN
                ALLOCATE(m_data%m_weights(1:L))
                CALL READ_ARRAY(file_id, M_WEIGHTS_NAME, m_data%m_weights)
                m_data%m=m_data%m/m_data%m_weights
            ENDIF
            chk_w=OBJECT_EXISTS(file_id, SW_NAME)
        ENDIF
        
        CALL BROADCAST(chk_w, mpi)
        CALL BROADCAST(m_data%lr_transform, mpi)

        IF (m_data%lr_transform) THEN
            IF (.NOT. mpi%master) THEN
                ALLOCATE(m_data%u_bnd(L))
                ALLOCATE(m_data%l_bnd(L))
            ENDIF
            CALL BROADCAST(m_data%u_bnd, mpi)
            CALL BROADCAST(m_data%l_bnd, mpi)
        ENDIF

        MV=MINVAL(m_data%mask)
        IF (mpi%comm_size>1)  CALL GET_MIN(MV, mpi%comm)
        IF (MV<0) THEN
            CALL READ_ARRAY(file_id, Siga_NAME, mpi, m_data%siga)
            CALL GET_SIGA_FROM_NEIGHBOUR(m_data,  mpi)
        ENDIF
        IF (chk_w) THEN
            CALL ALLOCATE_SAME_SHAPE(m_data%siga, m_data%cell_weights)
            CALL READ_ARRAY(file_id, SW_NAME, mpi, m_data%cell_weights)
        ENDIF

        CALL FINALIZE_WORK_WITH_FILE(file_id,mpi)
        CALL BROADCAST(m_data%m, mpi)
        CALL BROADCAST(m_data%sigma0, mpi)
    ENDSUBROUTINE

    SUBROUTINE LOAD_M_VALUES_BY_FNAME(fname, m_val)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), INTENT(OUT), ALLOCATABLE  :: m_val(:)
        INTEGER(HID_T) :: file_id
        INTEGER, ALLOCATABLE :: Ndims(:)
        CALL OPEN_FILE_RD(fname, file_id)
        CALL GET_DIMENSIONS(file_id, M_NAME, Ndims)
        ALLOCATE(m_val(Ndims(1)))
        CALL READ_ARRAY(file_id, M_NAME, m_val)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE



    SUBROUTINE LOAD_M_BNDS(file_id, nm, L, m_bnd)
        INTEGER(HID_T), INTENT(IN) :: file_id
        CHARACTER(len=*), INTENT(IN) :: nm
        INTEGER, INTENT(IN) :: L
        REAL(DP), ALLOCATABLE :: m_bnd(:)
        REAL(DP) :: mm(1)
        INTEGER, ALLOCATABLE :: LL(:)
        IF (ALLOCATED(m_bnd)) DEALLOCATE(m_bnd)
        IF (OBJECT_EXISTS(file_id, nm)) THEN
            ALLOCATE(m_bnd(1:L))
            CALL GET_DIMENSIONS(file_id, nm, LL)
            IF (LL(1)==1 .AND. SIZE(LL)==1 ) THEN
                CALL READ_ARRAY(file_id, nm, mm)
                m_bnd=mm(1)
            ELSE
                CALL READ_ARRAY(file_id, nm, m_bnd)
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
        CALL FINALIZE_WORK_WITH_FILE(file_id,mpi)
    ENDSUBROUTINE

    SUBROUTINE SAVE_MODEL_DATA(fname, m_data, siga, mpi)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: file_id
        CALL CREATE_EMPTY_FILE(TRIM(fname), mpi)
        CALL OPEN_FILE_RW(TRIM(fname), file_id, mpi)
        IF (mpi%master) THEN
            CALL ADD_ATTRIBUTE(file_id, Sig0_NAME, m_data%sigma0)
            CALL WRITE_ARRAY(m_data%m, M_NAME, file_id)
            IF (ALLOCATED(m_data%cell_weights)) THEN
                CALL WRITE_ARRAY(m_data%cell_weights, SW_NAME, file_id)
            ENDIF
            IF (m_data%lr_transform) THEN
                CALL WRITE_ARRAY(m_data%u_bnd, MAX_SIGMA_NAME, file_id)
                CALL WRITE_ARRAY(m_data%l_bnd, MIN_SIGMA_NAME, file_id)
            ELSE
                IF (ALLOCATED(m_data%u_bnd)) THEN
                    CALL WRITE_ARRAY(m_data%u_bnd, MAX_M_NAME, file_id)
                ENDIF
                IF (ALLOCATED(m_data%l_bnd)) THEN
                    CALL WRITE_ARRAY(m_data%l_bnd, MIN_M_NAME, file_id)
                ENDIF
            ENDIF
            IF (ALLOCATED(m_data%m_weights)) THEN
                CALL WRITE_ARRAY(m_data%m_weights, M_WEIGHTS_NAME, file_id)
            ENDIF
        ENDIF
        CALL WRITE_ARRAY(m_data%mask, mpi, MASK_NAME, file_id) 
        CALL WRITE_ARRAY(siga, mpi,  Siga_NAME, file_id)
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
        fname2=fname(1:N-3)//"_"//num//".h5"
        CALL CREATE_EMPTY_FILE(fname2)
        CALL OPEN_FILE_RW(fname2, file_id)
        CALL WRITE_ARRAY(m_data%m, M_NAME, file_id)
        CALL WRITE_ARRAY(D, D_E_nm, file_id)
        CALL ADD_ATTRIBUTE(file_id,"Misfit", SQRT(mf2))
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
        fname2=fname(1:N-3)//"_"//num//".h5"
        CALL CREATE_EMPTY_FILE(fname2)
        CALL OPEN_FILE_RW(fname2, file_id)
        CALL WRITE_ARRAY(m_data%m, M_NAME, file_id)
        CALL ADD_ATTRIBUTE(file_id,"Misfit", SQRT(mf2))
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
        INTEGER :: Nxz, L1, L2
        IF (ALLOCATED(m_data%mask_nb)) DEALLOCATE(m_data%mask_nb)
        IF (mpi%comm_size==1) RETURN
        ALLOCATE(m_data%mask_nb(SIZE(m_data%mask,1), SIZE(m_data%mask,2),2))
        Nxz=SIZE(m_data%mask,1)*SIZE(m_data%mask,2)
        m_data%mask_nb=0
        L1=LBOUND(m_data%mask,3)
        L2=UBOUND(m_data%mask,3)

        CALL SEND_RECV_ARRAY(m_data%mask(:,:,L2), mpi, &
            mpi%me-1,  mpi%me+1, Prev_Y, m_data%mask_nb(:,:,Prev_Y))

        CALL SEND_RECV_ARRAY(m_data%mask(:,:,L1), mpi, &
            mpi%me+1,  mpi%me-1, Next_Y, m_data%mask_nb(:,:,Next_Y))


    ENDSUBROUTINE


    SUBROUTINE GET_SIGA_FROM_NEIGHBOUR(m_data,  mpi)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: Nxz, L1, L2
        IF (ALLOCATED(m_data%siga_nb)) DEALLOCATE(m_data%siga_nb)
        IF (mpi%comm_size==1) RETURN
        ALLOCATE(m_data%siga_nb(SIZE(m_data%mask,1), SIZE(m_data%mask,2),2))
        Nxz=SIZE(m_data%mask,1)*SIZE(m_data%mask,2)
        m_data%siga_nb=-R_ONE
        L1=LBOUND(m_data%mask,3)
        L2=UBOUND(m_data%mask,3)

        CALL SEND_RECV_ARRAY(m_data%siga(:,:,L2), mpi, &
            mpi%me-1,  mpi%me+1, Prev_Y, m_data%siga_nb(:,:,Prev_Y))

        CALL SEND_RECV_ARRAY(m_data%siga(:,:,L1), mpi, &
            mpi%me+1,  mpi%me-1, Next_Y, m_data%siga_nb(:,:,Next_Y))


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

    SUBROUTINE GET_L_M_FOR_NB_ALONG_Y(m_data,  Iz, Ix, Iy, dir, L, m) 
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        INTEGER, INTENT(IN) ::Iz, Ix, Iy
        INTEGER, INTENT(IN) :: dir
        INTEGER, INTENT(OUT) :: L
        REAL(DP), INTENT(OUT) :: m
        LOGICAL :: inside
        INTEGER :: J
        inside= dir==Next_Y .AND. (Iy<UBOUND(m_data%mask,3))
        inside= inside .OR. ( dir==Prev_Y .AND. (Iy>LBOUND(m_data%mask,3)))
        J=2*dir-3
        IF (inside) THEN
            L=m_data%mask(Iz, Ix, Iy+J)
            IF (L>0) THEN
                m=m_data%m(L)
            ELSE
                m=GET_M_BY_SIGMA(m_data%siga(Iz, Ix, Iy+J), m_data)
            ENDIF
        ELSE
            L=m_data%mask_nb(Iz, Ix, dir)
            IF (L>0) THEN
                m=m_data%m(L)
            ELSE
                m=GET_M_BY_SIGMA(m_data%siga_nb(Iz, Ix, dir), m_data)
            ENDIF
        ENDIF
    ENDSUBROUTINE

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
        w=MAXVAL(m_data%m_weights)
        m_data%m_weights=m_data%m_weights/w
    ENDSUBROUTINE
ENDMODULE
