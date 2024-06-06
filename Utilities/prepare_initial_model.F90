PROGRAM PREPARE_INITIAL_MODEL
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE MODEL_DATA_MODULE
    USE MASK_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE RESPONSES_IO
    IMPLICIT NONE

    INTEGER, PARAMETER :: MASK_FROM_FILE=-1
    INTEGER, PARAMETER :: MASK_TRIVIAL=0
    INTEGER, PARAMETER :: MASK_VORONOI=1
    INTEGER, PARAMETER :: MASK_1D=2
    INTEGER, PARAMETER :: MASK_UN=3

    CHARACTER(len=*), PARAMETER :: flag_output="--output"
    CHARACTER(len=*), PARAMETER :: flag_model="--model"
    CHARACTER(len=*), PARAMETER :: flag_triv_mask="--trivial-mask"
    CHARACTER(len=*), PARAMETER :: flag_1D_mask="--1-D-mask"
    CHARACTER(len=*), PARAMETER :: flag_voronoi_mask="--voronoi-mask"
    CHARACTER(len=*), PARAMETER :: flag_file_mask="--mask-file"
    CHARACTER(len=*), PARAMETER :: flag_un_mask="--un-mask"
    CHARACTER(len=*), PARAMETER :: flag_fix_val="--fix-val-above"
    CHARACTER(len=*), PARAMETER :: flag_fix_up="--fix-up"
    CHARACTER(len=*), PARAMETER :: flag_siga="--conductivity"
    CHARACTER(len=*), PARAMETER :: flag_layers="--layers"
    CHARACTER(len=*), PARAMETER :: flag_max_siga="--max-siga"
    CHARACTER(len=*), PARAMETER :: flag_min_siga="--min-siga"
    CHARACTER(len=*), PARAMETER :: flag_sig0="--sig0"
    CHARACTER(len=*), PARAMETER :: flag_rs_m="--rescale-m"
    !CHARACTER(len=*), PARAMETER :: flag_wt="--weights-by-dist"
    CHARACTER(len=*), PARAMETER :: flag_wt_2D="--weights-by-dist-2D"
    CHARACTER(len=*), PARAMETER :: flag_wt_3D="--weights-by-dist-3"
    CHARACTER(len=*), PARAMETER :: flag_wt_pow="--weights-by-dist-pow"
    CHARACTER(len=*), PARAMETER :: flag_m_pow="--m-scaling-pow"

    TYPE INPUT_INIT_MODEL
        CHARACTER(len=:), ALLOCATABLE :: model_file, f_out
        CHARACTER(len=:), ALLOCATABLE :: siga, min_siga, max_siga
        CHARACTER(len=:), ALLOCATABLE :: mask_file
        INTEGER :: mask_type(4)=[MASK_TRIVIAL, 1, 1, 1]
        REAL(DP):: sig0=R_ONE
        REAL(DP) :: fix_above=-HUGE(R_ONE)
        LOGICAL :: weight_cells_2D=.FALSE.
        LOGICAL :: weight_cells_3D=.FALSE.
        REAL(DP):: weight_cells_pow=R_ZERO
        REAL(DP):: weight_cells_R2=R_ONE
        REAL(DP), ALLOCATABLE :: coords(:,:)
        INTEGER :: Nz_fix=-1
        LOGICAL :: rescale_m=.FALSE.
        REAL(DP):: m_weights_pow(2)=R_ZERO
    ENDTYPE



    TYPE(FSON_VALUE), POINTER  :: input_data
    TYPE(MPI_STATE_TYPE):: mpi
    TYPE(MODEL_DOMAIN_TYPE)  :: m_data
    REAL(DP), ALLOCATABLE ::  min_siga(:,:,:), max_siga(:,:,:)
    INTEGER:: Nx, Ny, Nz,  L



    TYPE (CART_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: anomaly
    TYPE(INPUT_INIT_MODEL) :: input
    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INITILIZE_LOGGER("Initial model generator ", .FALSE., mpi%me)
    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    CALL INIT_WORK_WITH_HDF5()
    CALL PARSE_ARGS(input )

    IF (ALLOCATED(input%model_file)) THEN
        CALL PARSE_JSON(input%model_file, mpi, input_data)
        ALLOCATE(anomaly)
        CALL NO_ANOMALY(input_data, m_data%siga, anomaly)
    ELSE
        CALL LOGGER_ERROR("The model parameters are absent in input")
        STOP
    ENDIF 


    Nz=SIZE(m_data%siga, 1)
    Nx=SIZE(m_data%siga, 2)
    Ny=SIZE(m_data%siga, 3)
    ALLOCATE(m_data%mask(Nz, Nx, Ny))
    m_data%sigma0=input%sig0

    IF (TRIM(input%siga)/=flag_layers) THEN
        CALL LOAD_SIGA(TRIM(input%siga), m_data%siga)
    ENDIF


    IF (ALLOCATED(input%max_siga)) THEN
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, max_siga)
        CALL LOAD_SIGA(TRIM(input%max_siga), max_siga)
    ENDIF
    IF (ALLOCATED(input%min_siga)) THEN
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, min_siga)
        CALL LOAD_SIGA(TRIM(input%min_siga), min_siga)
    ENDIF

    SELECTCASE(input%mask_type(1))
        CASE(MASK_FROM_FILE) 
            CALL LOAD_MASK(TRIM(input%mask_file), m_data%mask)
            CALL FINALIZE_MASK_FIX(m_data%mask)
        CASE(MASK_TRIVIAL) 
            CALL GENERATE_TRIIVAL_MASK(m_data%mask)
        CASE(MASK_UN) 
            CALL GENERATE_UN_MASK(input%mask_type(2:), m_data%mask)
        CASE (MASK_VORONOI) 
            CALL GENERATE_VORONOI_MASK(input%coords(1,:)+anomaly%X_origin,&
                input%coords(2,:)+anomaly%Y_origin, &
                anomaly%dx, anomaly%dy, m_data%mask, &
                input%mask_type(2))
        CASE (MASK_1D)
            CALL GENERATE_1D_MASK(m_data%mask)
    ENDSELECT
    
    PRINT*, MINVAL(m_data%mask), MAXVAL(m_data%mask)
    IF (input%fix_above>0) THEN
        CALL FREEZE_VALUES_ABOVE_TH(m_data%siga, m_data%mask, input%fix_above)
    ELSEIF(ALLOCATED(max_siga) .OR. ALLOCATED(min_siga) ) THEN
        CALL FREEZE_VALUES_OUT_OF_BND(m_data%siga, max_siga, min_siga, m_data%mask)
    ENDIF

    IF (input%Nz_fix>0) THEN
        m_data%mask(1:input%Nz_fix,:,:)=-1
        CALL FINALIZE_MASK_FIX(m_data%mask)
    ENDIF

    PRINT*, MINVAL(m_data%mask), MAXVAL(m_data%mask)

    CALL CALCULATE_M_VALS(m_data%siga, m_data)

    IF (ALLOCATED(max_siga) .OR. ALLOCATED(min_siga) ) THEN
        CALL APPLY_BOUNDARIES(max_siga, min_siga, m_data)
    ENDIF

    CALL UPDATE_SIGMA(m_data)
   
    IF (input%weight_cells_2D) THEN
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, m_data%cell_weights)
        ! CALL WEIGHTED_INV_DISTANCES(anomaly, input%coords, m_data%cell_weights)
        CALL WEIGHTED_INV_DISTANCES_2D_2(anomaly, input%coords, input%weight_cells_R2, &
           input%weight_cells_pow,  m_data%cell_weights)
    ELSEIF (input%weight_cells_3D) THEN
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, m_data%cell_weights)
        CALL WEIGHTED_INV_DISTANCES_3D(anomaly, input%coords, m_data%cell_weights)
    ELSEIF (input%weight_cells_pow> R_ZERO) THEN
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, m_data%cell_weights)
        CALL WEIGHTED_INV_DISTANCES_3D(anomaly, input%coords, m_data%cell_weights, &
            input%weight_cells_pow)
    ELSEIF (input%rescale_m) THEN
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, m_data%cell_weights)
        CALL INV_DISTANCES_FOR_SCALING(anomaly, input%coords, &
          input%m_weights_pow, m_data%cell_weights)
    ENDIF
   
    IF (input%rescale_m  ) THEN
        IF (ANY(input%m_weights_pow>R_ZERO)) THEN
            CALL RESCALE_M_BY_CW2(m_data)
            DEALLOCATE(m_data%cell_weights)
        ELSE
            CALL RESCALE_M_BY_CW(m_data)
        ENDIF
    ENDIF

    m_data%sigma2m=M_AS_LOG_SIGMA
    CALL SAVE_MODEL_DATA(TRIM(input%f_out), m_data, m_data%siga, mpi)

    CALL FINALIZE_WORK_WITH_HDF5()
    

    CALL LOGGER("MAALI")

CONTAINS 

    SUBROUTINE LOAD_SIGA(siga_nm, siga)
        CHARACTER(len=*), INTENT(IN) :: siga_nm
        REAL(DP), INTENT(INOUT) :: siga(:,:,:)
        INTEGER (HID_T) :: file_id
        INTEGER :: FT
        INTEGER :: U
        INTEGER :: IERROR
        CHARACTER(len=1024)::ERR_MSG

        FT=GET_FILE_TYPE(TRIM(siga_nm))
        SELECTCASE( FT)
            CASE(1)
                CALL LOGGER("According to the suffix conductivity is in the HDF5 format")
                CALL OPEN_FILE_RD(TRIM(siga_nm), file_id)
                CALL READ_ARRAY(file_id, "Conductivity", siga)
                CALL FINALIZE_WORK_WITH_FILE(file_id)
            CASE(2)
                CALL LOGGER("According to the suffix conductivity is in the GEMMIE binary format")
                CALL LOAD_ARRAY(TRIM(siga_nm), siga, IERROR, ERR_MSG)
            CASE(3)
                CALL LOGGER("According to the suffix conductivity is in the plain text format")
                U=OPEN_FOR_READ(TRIM(siga_nm))
                READ(U, *) siga
                CLOSE(U)
            CASE DEFAULT
                CALL LOGGER_ERROR("Unknown type for the file with conductivity")
                CALL LOGGER_ERROR("Have to stop")
                CALL FINALIZE_WORK_WITH_HDF5()
                CALL FINALIZE_GEMMIE()
                STOP 2
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE NO_ANOMALY(input_data, siga, anomaly)
        TYPE(FSON_VALUE), POINTER, INTENT(IN) :: input_data
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: siga(:,:,:)
        TYPE (CART_DOMAIN_SHAPE_TYPE), INTENT(OUT) :: anomaly
        TYPE (BACKGROUND_TYPE ) :: bkg

        CALL LOAD_CART_BKG_AND_ANOMALY(input_data, mpi, bkg,  anomaly)
        ALLOCATE(siga(anomaly%Nz, anomaly%Nx, anomaly%Ny))
        CALL SET_SIGA_AS_BKG(anomaly, bkg, siga)

    ENDSUBROUTINE

    SUBROUTINE LOAD_MASK(mask_nm, mask)
        CHARACTER(len=*), INTENT(IN) :: mask_nm
        INTEGER, INTENT(INOUT) :: mask(:,:,:)
        INTEGER (HID_T) :: file_id
        INTEGER :: FT
        INTEGER :: U
        INTEGER :: IERROR
        CHARACTER(len=1024)::ERR_MSG

        FT=GET_FILE_TYPE(TRIM(mask_nm))
        SELECTCASE( FT)
            CASE(1)
                CALL LOGGER("According to the suffix mask is in the HDF5 format")
                CALL OPEN_FILE_RD(TRIM(mask_nm), file_id, mpi)
                CALL READ_ARRAY(file_id, MASK_NAME, mask)
                CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
            CASE(2)
                CALL LOGGER("According to the suffix mask is in the GEMMIE binary format")
                CALL LOAD_ARRAY(TRIM(mask_nm), mask, IERROR, ERR_MSG)
            CASE(3)
                CALL LOGGER("According to suffix mask is in the plain text format")
                U=OPEN_FOR_READ(TRIM(mask_nm))
                READ(U, *) mask
                CLOSE(U)
            CASE DEFAULT
                CALL LOGGER_ERROR("Unknown type for the file with mask")
                CALL LOGGER_ERROR("Have to stop")
                CALL FINALIZE_WORK_WITH_HDF5()
                CALL FINALIZE_GEMMIE()
                STOP 2
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_M_VALS(siga, m_data)
        REAL(DP), INTENT(INOUT) :: siga(:,:,:)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        IF (ALLOCATED(m_data%m)) DEALLOCATE(m_data%m) 
        L=MAXVAL(m_data%mask)
        ALLOCATE(m_data%m(1:L))
        CALL Calc_M_by_Sigma_LOG(siga, m_data%mask, m_data%sigma0, m_data%m)
        m_data%L=L
    ENDSUBROUTINE

    SUBROUTINE APPLY_BOUNDARIES(max_siga, min_siga, m_data)
        REAL(DP), ALLOCATABLE,  INTENT(IN) :: max_siga(:,:,:)
        REAL(DP), ALLOCATABLE,  INTENT(IN) :: min_siga(:,:,:)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        INTEGER :: I
        L=MAXVAL(m_data%mask)
        IF (ALLOCATED(max_siga)) THEN
            IF (ALLOCATED(m_data%u_bnd)) DEALLOCATE(m_data%u_bnd) 
            ALLOCATE(m_data%u_bnd(1:L))
            CALL Calc_M_by_Sigma_LOG(max_siga, m_data%mask, m_data%sigma0, m_data%u_bnd)
            DO I=1, L
                m_data%m(I)=MIN(m_data%m(I), m_data%u_bnd(I)+LOG(R_ONE-1e-5_DP))
            ENDDO
        ENDIF
        IF (ALLOCATED(min_siga)) THEN
            IF (ALLOCATED(m_data%l_bnd)) DEALLOCATE(m_data%l_bnd) 
            ALLOCATE(m_data%l_bnd(1:L))
            CALL Calc_M_by_Sigma_LOG(min_siga, m_data%mask, m_data%sigma0, m_data%l_bnd)
            DO I=1, L
                m_data%m(I)=MAX(m_data%m(I), m_data%l_bnd(I)+LOG(R_ONE+1e-5_DP))
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE RESCALE_M_BY_CW(m_data)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        INTEGER :: Ix, Iy, Iz, L
        REAL(DP) :: w
        IF (.NOT. ALLOCATED (m_data%cell_weights)) RETURN
        IF (ALLOCATED(m_data%m_weights)) DEALLOCATE(m_data%m_weights)
        ALLOCATE(m_data%m_weights(SIZE(m_data%m)))
        m_data%m_weights=R_ZERO
        DO Iy=1, SIZE(m_data%mask,3)
            DO Ix=1, SIZE(m_data%mask,2)
                DO Iz=1, SIZE(m_data%mask,1)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        w=R_ONE/m_data%cell_weights(Iz, Ix, Iy)
                        m_data%m_weights(L)=m_data%m_weights(L)+w
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        w=MAXVAL(m_data%m_weights)
        m_data%m_weights=m_data%m_weights/w
    ENDSUBROUTINE

    SUBROUTINE RESCALE_M_BY_CW2(m_data)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        INTEGER :: Ix, Iy, Iz, L
        REAL(DP) :: w
        IF (.NOT. ALLOCATED (m_data%cell_weights)) RETURN
        IF (ALLOCATED(m_data%m_weights)) DEALLOCATE(m_data%m_weights)
        ALLOCATE(m_data%m_weights(SIZE(m_data%m)))
        m_data%m_weights=R_ZERO
        DO Iy=1, SIZE(m_data%mask,3)
            DO Ix=1, SIZE(m_data%mask,2)
                DO Iz=1, SIZE(m_data%mask,1)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF (L>0) THEN
                        w=m_data%cell_weights(Iz, Ix, Iy)
                        m_data%m_weights(L)=m_data%m_weights(L)+w
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE FREEZE_VALUES_ABOVE_TH(siga, mask, sig_th)
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        INTEGER, INTENT(INOUT) :: mask(:,:,:)
        REAL(DP), INTENT(IN) :: sig_th
        INTEGER :: Iz, Ix, Iy
        DO Iy=1, SIZE(siga,3)
            DO Ix= 1, SIZE(siga, 2)
                DO Iz=1, SIZE(siga,1)
                    IF (siga(Iz, Ix, Iy)>sig_th) THEN
                        mask(Iz, Ix, Iy)=-1
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        CALL FINALIZE_MASK_FIX(mask)
    ENDSUBROUTINE

    SUBROUTINE FREEZE_VALUES_OUT_OF_BND(siga, max_siga, min_siga, mask)
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        REAL(DP), ALLOCATABLE, INTENT(IN) :: max_siga(:,:,:)
        REAL(DP), ALLOCATABLE, INTENT(IN) :: min_siga(:,:,:)
        INTEGER, INTENT(INOUT) :: mask(:,:,:)
        INTEGER :: Iz, Ix, Iy
        IF (ALLOCATED(max_siga)) THEN
            DO Iy=1, SIZE(siga,3)
                DO Ix= 1, SIZE(siga, 2)
                    DO Iz=1, SIZE(siga,1)
                        IF (max_siga(Iz, Ix, Iy ) <R_ZERO)  mask(Iz, Ix, Iy)=MASK_FIX
                    ENDDO
                ENDDO
            ENDDO
        ENDIF

        IF (ALLOCATED(min_siga)) THEN
            DO Iy=1, SIZE(siga,3)
                DO Ix= 1, SIZE(siga, 2)
                    DO Iz=1, SIZE(siga,1)
                        IF (min_siga(Iz, Ix, Iy ) <R_ZERO)  mask(Iz, Ix, Iy)=MASK_FIX
                    ENDDO
                ENDDO
            ENDDO
        ENDIF

        CALL FINALIZE_MASK_FIX(mask)
    ENDSUBROUTINE


    FUNCTION GET_FILE_TYPE (fname) RESULT(RES)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER :: RES
        INTEGER :: L
        RES=-1
        L=LEN_TRIM(fname)

        IF (fname(L-2:L)==".h5") THEN
            RES=1
        ELSEIF (fname(L-3:L)==".bin") THEN
            RES=2
        ELSEIF (fname(L-3:L)==".dat") THEN
            RES=3
        ELSE
            CALL LOGGER_ERROR("Unsupported suffix of file: "//TRIM(fname))
            CALL LOGGER_ERROR("Supported suffixes are: .h5, .bin, .dat")
        ENDIF
    ENDFUNCTION

    SUBROUTINE GET_INPUT_FOR_MASK_VORONOI(Nshift, anomaly, X, Y, dx, dy, Nvr)
        INTEGER, INTENT(INOUT) :: Nshift
        TYPE(CART_DOMAIN_SHAPE_TYPE), ALLOCATABLE, INTENT(IN) :: anomaly
        REAL(DP), ALLOCATABLE,  INTENT(OUT) ::X(:), Y(:)
        REAL(DP), INTENT(OUT) :: dx, dy
        INTEGER, INTENT(OUT) :: Nvr
        REAL(DP), ALLOCATABLE :: coords(:,:)
        REAL(DP) :: x0, y0
        CHARACTER(len=1024) ::str
        INTEGER :: Narg
        IF (ALLOCATED(anomaly)) THEN
            dx=anomaly%dx
            dy=anomaly%dy
            Nshift=Nshift+1
        ELSE
            CALL GET_COMMAND_ARGUMENT(Nshift +1, str)
            READ(str, *) dx
            CALL GET_COMMAND_ARGUMENT(Nshift +2, str)
            READ(str, *) dy
            Nshift=Nshift+3
        ENDIF
        CALL GET_COMMAND_ARGUMENT(Nshift , str)
        CALL GET_COORDS_FOR_ALL_STATIONS(TRIM(str), coords)
        ALLOCATE(X(SIZE(coords,2)), Y(SIZE(coords,2)))
        X=coords(1,:)
        Y=coords(2,:)
        Narg=COMMAND_ARGUMENT_COUNT()
        Nvr=1
        IF (ALLOCATED(anomaly)) THEN
            X=X+anomaly%X_origin
            Y=Y+anomaly%Y_origin
            IF (Narg>Nshift) THEN
                CALL GET_COMMAND_ARGUMENT(Nshift +1, str)
                READ(str, *) Nvr
                Nshift=Nshift+2
            ENDIF
        ELSEIF (Narg>Nshift+1) THEN
            CALL GET_COMMAND_ARGUMENT(Nshift +1, str)
            READ(str, *) x0
            CALL GET_COMMAND_ARGUMENT(Nshift +2, str)
            READ(str, *) y0
            X=X+x0
            Y=Y+y0
            IF (Narg>Nshift+2) THEN
                CALL GET_COMMAND_ARGUMENT(Nshift +3, str)
                READ(str, *) Nvr
                Nshift=Nshift+4
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE PARSE_ARGS(input )
        TYPE(INPUT_INIT_MODEL), INTENT(OUT) :: input
        REAL(DP), ALLOCATABLE :: coords(:,:)
        INTEGER :: I, J, N, Ns
        CHARACTER(len=1024) :: arg
        N=COMMAND_ARGUMENT_COUNT()
        I=1
            DO WHILE( I<=N)
                CALL GET_COMMAND_ARGUMENT(I, arg)
                SELECTCASE (TRIM(arg))
                CASE(flag_model)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%model_file)
                    input%model_file=TRIM(arg)
                CASE(flag_output)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_out)
                    input%f_out=TRIM(arg)
                CASE(flag_siga)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%siga)
                    input%siga=TRIM(arg)
                CASE(flag_max_siga)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%max_siga)
                    input%max_siga=arg
                CASE(flag_min_siga)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%min_siga)
                    input%min_siga=arg
                CASE(flag_layers)
                    IF (ALLOCATED(input%siga)) DEALLOCATE(input%siga)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%siga)
                    input%siga=TRIM(arg)
                CASE(flag_file_mask)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%mask_file)
                    input%mask_file=TRIM(arg)
                    input%mask_type(1)=MASK_FROM_FILE
                CASE(flag_triv_mask)
                    input%mask_type(1)=MASK_TRIVIAL
                CASE(flag_1D_mask)
                    input%mask_type(1)=MASK_1D
                CASE(flag_voronoi_mask)
                    input%mask_type(1)=MASK_VORONOI
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    CALL GET_COORDS_FOR_ALL_STATIONS(TRIM(arg), input%coords)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%mask_type(2)
                CASE(flag_un_mask)
                    input%mask_type(1)=MASK_UN
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%mask_type(2)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%mask_type(3)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%mask_type(4)
                CASE (flag_fix_val)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%fix_above
                CASE (flag_fix_up)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%Nz_fix
                CASE (flag_wt_2D)
                    input%weight_cells_2D=.TRUE.
                    input%weight_cells_3D=.FALSE.
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%weight_cells_R2
                    input%weight_cells_R2=input%weight_cells_R2**2
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%weight_cells_pow
                    IF (.NOT. ALLOCATED(input%coords)) THEN
                        I=I+1
                        CALL GET_COMMAND_ARGUMENT(I, arg)
                        CALL GET_COORDS_FOR_ALL_STATIONS(TRIM(arg), input%coords)
                    ENDIF
                CASE (flag_wt_3D)
                    input%weight_cells_3D=.TRUE.
                    input%weight_cells_2D=.FALSE.
                    IF (.NOT. ALLOCATED(input%coords)) THEN
                        I=I+1
                        CALL GET_COMMAND_ARGUMENT(I, arg)
                        CALL GET_COORDS_FOR_ALL_STATIONS(TRIM(arg), input%coords)
                    ENDIF
                CASE (flag_wt_pow)
                    input%weight_cells_3D=.FALSE.
                    input%weight_cells_2D=.FALSE.
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%weight_cells_pow
                    IF (.NOT. ALLOCATED(input%coords)) THEN
                        I=I+1
                        CALL GET_COMMAND_ARGUMENT(I, arg)
                        CALL GET_COORDS_FOR_ALL_STATIONS(TRIM(arg), input%coords)
                    ENDIF
                CASE (flag_m_pow)
                    input%weight_cells_3D=.FALSE.
                    input%weight_cells_2D=.FALSE.
                    input%rescale_m=.TRUE.
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%m_weights_pow(1)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%m_weights_pow(2)
                    IF (.NOT. ALLOCATED(input%coords)) THEN
                        I=I+1
                        CALL GET_COMMAND_ARGUMENT(I, arg)
                        CALL GET_COORDS_FOR_ALL_STATIONS(TRIM(arg), input%coords)
                    ENDIF
                CASE (flag_sig0)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%sig0
                CASE (flag_rs_m)
                    input%rescale_m=.TRUE.
                CASE DEFAULT
                    PRINT*, "The unknown flag: "//TRIM(arg)//" will be ignored"
                ENDSELECT
                I=I+1
        ENDDO

        IF (.NOT. ALLOCATED(input%siga)) THEN
            ALLOCATE(CHARACTER(len=LEN_TRIM(flag_layers)):: input%siga)
            input%siga=flag_layers
        ENDIF
        IF (.NOT. ALLOCATED(input%f_out)) THEN
            CALL LOGGER_ERROR("There output file is unknown")
            STOP 2
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE WEIGHTED_INV_DISTANCES(anomaly, coords, W)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        REAL(DP), INTENT(IN) :: coords(:,:)
        REAL(DP), INTENT(OUT) :: W(:,:,:)
        INTEGER :: Iz, Ix, Iy, Ir
        REAL(DP) :: x0, y0, z2
        REAL(DP) :: r2, s


        z2=MIN(anomaly%dx**2, anomaly%dy**2)/4.0_DP
        DO Iy=1, anomaly%Ny
            y0=-anomaly%Y_origin+(Iy+R_HALF)*anomaly%dy
            DO Ix=1, anomaly%Nx
                x0=-anomaly%X_origin+(Ix+R_HALF)*anomaly%dx
                DO Iz=1, anomaly%Nz
                    s=HUGE(R_ONE)
                    
                    DO Ir=1, SIZE(coords,2)
                        r2=(x0-coords(1,Ir))**2&
                            +(y0-coords(2,Ir))**2
                        s=MIN(r2, s)
                    ENDDO
                    s=MAX(s, z2/1e4_DP)
                    W(Iz, Ix, Iy)=R_ONE/s
                ENDDO
            ENDDO
        ENDDO
        W=W/SUM(W)
    ENDSUBROUTINE

    SUBROUTINE WEIGHTED_INV_DISTANCES_2D(anomaly, coords, R2_th, pow, W)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        REAL(DP), INTENT(IN) :: R2_th, pow
        REAL(DP), INTENT(IN) :: coords(:,:)
        REAL(DP), INTENT(OUT) :: W(:,:,:)
        INTEGER ::  Ix, Iy
        REAL(DP) :: x0, y0
        REAL(DP) :: s

        DO Iy=1, anomaly%Ny
            y0=-anomaly%Y_origin+(Iy+R_HALF)*anomaly%dy
            DO Ix=1, anomaly%Nx
                x0=-anomaly%X_origin+(Ix+R_HALF)*anomaly%dx
                s=MINVAL( (x0-coords(1,:))**2+(y0-coords(2,:))**2 )
                s=SQRT(MAX(s/R2_th, R_ONE))
                s=s**(-pow)
                W(:, Ix, Iy)=s
            ENDDO
        ENDDO
        W=W/SUM(W)*anomaly%Ny*anomaly%Nx*anomaly%Nz
    ENDSUBROUTINE

    SUBROUTINE WEIGHTED_INV_DISTANCES_2D_2(anomaly, coords, R2_th, pow, W)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        REAL(DP), INTENT(IN) :: R2_th, pow
        REAL(DP), INTENT(IN) :: coords(:,:)
        REAL(DP), INTENT(OUT) :: W(:,:,:)
        INTEGER ::  Ix, Iy
        REAL(DP) :: x0, y0
        REAL(DP) :: s, s_r, s_max

        s_max=R_ZERO
        DO Iy=1, anomaly%Ny
            y0=-anomaly%Y_origin+(Iy+R_HALF)*anomaly%dy
            DO Ix=1, anomaly%Nx
                x0=-anomaly%X_origin+(Ix+R_HALF)*anomaly%dx
                s_r=MINVAL( (x0-coords(1,:))**2+(y0-coords(2,:))**2 )
                s=SUM( ((x0-coords(1,:))**2+(y0-coords(2,:))**2)**(-pow/R_TWO) )
                IF (s_r>R2_th) THEN
                    s_max=MAX(s_max, s)
                ENDIF
                W(:, Ix, Iy)=s
            ENDDO
        ENDDO
        DO Iy=1, anomaly%Ny
            DO Ix=1, anomaly%Nx
                W(:, Ix, Iy)=MIN(s_max, W(1, Ix, Iy))
            ENDDO
        ENDDO
        W=W/SUM(W)*anomaly%Ny*anomaly%Nx*anomaly%Nz
    ENDSUBROUTINE

    SUBROUTINE WEIGHTED_INV_DISTANCES_3D(anomaly, coords, W, pow)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        REAL(DP), INTENT(IN) :: coords(:,:)
        REAL(DP), INTENT(OUT) :: W(:,:,:)
        REAL(DP), INTENT(IN), OPTIONAL :: pow
        INTEGER :: Iz, Ix, Iy, Ir
        REAL(DP) :: x0, y0, z0
        REAL(DP) :: r2, s, pp
        INTEGER, PARAMETER :: D_POW=3
        
        pp=D_POW

        IF (PRESENT(pow)) pp=pow
        

        DO Iy=1, anomaly%Ny
            y0=-anomaly%Y_origin+(Iy+R_HALF)*anomaly%dy
            DO Ix=1, anomaly%Nx
                x0=-anomaly%X_origin+(Ix+R_HALF)*anomaly%dx
                DO Iz=1, anomaly%Nz
                    z0=(anomaly%z(Iz-1)+anomaly%z(Iz))*R_HALF
                    s=R_ZERO
                    DO Ir=1, SIZE(coords,2)
                        r2=  (x0-coords(1, Ir))**2&
                            +(y0-coords(2, Ir))**2
                        r2=r2 + (z0-coords(3, Ir))**2
                        r2=SQRT(r2)
                        s=s+r2**(-pp)
                    ENDDO
                    W(Iz, Ix, Iy)=s
                ENDDO
            ENDDO
        ENDDO
        W=W/SUM(W)
    ENDSUBROUTINE
    
    SUBROUTINE INV_DISTANCES_FOR_SCALING(anomaly, coords,  pow, W)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        REAL(DP), INTENT(IN) ::  pow(2)
        REAL(DP), INTENT(IN) :: coords(:,:)
        REAL(DP), INTENT(OUT) :: W(:,:,:)
        INTEGER ::  Ix, Iy, Iz, Nc
        REAL(DP) :: x0, y0, z0
        REAL(DP) :: s, s_r, s_max, R2_th, s0

        s_max=R_ZERO
        R2_th=anomaly%dx**2+anomaly%dy**2
        R2_th=R2_th/1e4_DP;
        Nc=SIZE(coords, 2)
        s0=SQRT(R2_th)*Nc
        DO Iy=1, anomaly%Ny
            y0=-anomaly%Y_origin+(Iy+R_HALF)*anomaly%dy
            DO Ix=1, anomaly%Nx
                x0=-anomaly%X_origin+(Ix+R_HALF)*anomaly%dx
                s_r=MINVAL((x0-coords(1,:))**2+(y0-coords(2,:))**2)
                IF (s_r<R2_th) THEN
                    W(:, Ix, Iy)=s0**pow(1)
                ELSE
                    s=SUM( R_ONE/SQRT((x0-coords(1,:))**2+(y0-coords(2,:))**2))
                    s=Nc/s
                    W(:, Ix, Iy)=s**pow(1)
                ENDIF
            ENDDO
        ENDDO
        DO Iz=1, anomaly%Nz
            z0=SUM(anomaly%z(Iz-1:Iz))/R_TWO
            W(Iz, :, :)=W(Iz, :, :)*z0**pow(2)
        ENDDO
        W=W/SUM(W)*anomaly%Ny*anomaly%Nx*anomaly%Nz
    ENDSUBROUTINE


    SUBROUTINE FIND_SHIFTS(dx, dy, Nx, Ny, X, Y)
        REAL(DP), INTENT(IN) :: dx, dy
        INTEGER, INTENT(IN) :: Nx, Ny
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        INTEGER, PARAMETER :: Ndd=10
        INTEGER, PARAMETER :: L_shift=3
        REAL(DP) :: ddx, ddy
        REAL(DP) :: xs(Ndd), ys(Ndd)
        INTEGER :: I, J, Ix, Iy, NN
        INTEGER :: Ix_shift(L_shift), Iy_shift(L_shift)
        REAL(DP) :: x0(L_shift, Nx), y0(L_shift, Ny)
        REAL(DP) :: xc( Nx), yc( Ny)
        REAL(DP) :: R, R0
        REAL(DP) :: xs_res(L_shift), ys_res(L_shift)
        ddx=dx/Ndd
        ddy=dy/Ndd
        DO I=1, Ndd
            xs(I)=-dx/R_TWO+ddx/R_TWO +(I-1)*ddx
            ys(I)=-dy/R_TWO+ddy/R_TWO +(I-1)*ddy
        ENDDO

        DO I=1, Nx
            xc(I)=dx/R_TWO+(I-R_ONE)*dx
        ENDDO
        DO I=1, Ny
            yc(I)=dy/R_TWO+(I-R_ONE)*dy
        ENDDO
        NN=Ndd**L_shift
        R=HUGE(1)
        DO Ix=1, NN
            CALL LIN_IND_TO_ARR(Ix, Ndd, Ix_shift)
            DO J=1,L_shift
                x0(J,:)=xc+xs(Ix_shift(J))
            ENDDO
            DO Iy=1, NN
                CALL LIN_IND_TO_ARR(Iy, Ndd, Iy_shift)
                DO J=1,L_shift
                    y0(J,:)=yc+ys(Iy_shift(J))
                ENDDO       
               R0=GET_MAX_MIN_DIST2(X, Y, x0, y0)
               IF (R0<R)  THEN
                   R=R0
                   xs_res=xs(Ix_shift)
                   ys_res=ys(Iy_shift)
               ENDIF
            ENDDO
        ENDDO
        R=SQRT(R)
        PRINT*, R
        DO I=1, L_shift
            PRINT*, '{"X shift":', xs_res(I), ', "Y shift": ', ys_res(I), ' }, '
        ENDDO

    ENDSUBROUTINE
   
    PURE SUBROUTINE LIN_IND_TO_ARR(L, L_max, L_arr)
        INTEGER, INTENT(IN) :: L, L_max
        INTEGER, INTENT(INOUT) :: L_arr(:)
        INTEGER :: I, L1
        L1=L
        DO I=1, SIZE(L_arr)
            L_arr(I)=MODULO(L1, L_max)+1
            L1=L1/L_max
        ENDDO
    ENDSUBROUTINE


    PURE FUNCTION GET_MAX_MIN_DIST(X, Y, x0, y0) RESULT(RES)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: x0(:,:), y0(:,:)
        REAL(DP) :: RES
        INTEGER :: Ix0, Iy0, Ixy
        REAL(DP) :: R2
        R2=HUGE(R_ONE)
        RES=-R_ONE
        DO Ixy=1, SIZE(X)
            R2=HUGE(R_ONE)
            DO Ix0=1, SIZE(x0,2)
                DO Iy0=1, SIZE(y0,2)
                    CALL SET_MIN_ABS(R2, MINVAL( (X(Ixy)-x0(:,Ix0))**2+ (Y(Ixy)-y0(:, Iy0))**2))
                ENDDO
            ENDDO
            CALL SET_MAX_ABS(RES,R2)
        ENDDO
        RES=SQRT(RES)
    ENDFUNCTION

    PURE FUNCTION GET_MAX_MIN_DIST2(X, Y, x0, y0) RESULT(RES)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: x0(:,:), y0(:,:)
        REAL(DP) :: RES
        INTEGER ::  Ixy
        REAL(DP) :: R2
        REAL(DP) :: Lx(SIZE(x0,1)), Ly(SIZE(y0,1))
        R2=HUGE(R_ONE)
        RES=-R_ONE
        DO Ixy=1, SIZE(X)
            Lx=MIN_DIST_1D(X(Ixy), x0)
            Ly=MIN_DIST_1D(Y(Ixy), y0)
            R2=MINVAL( Lx**2+Ly**2)
            CALL SET_MAX_ABS(RES,R2)
        ENDDO
    ENDFUNCTION

    PURE FUNCTION MIN_DIST_1D(X, x0) RESULT(RES)
        REAL(DP), INTENT(IN) :: X
        REAL(DP), INTENT(IN) :: x0(:,:)
        REAL(DP) :: RES(SIZE(x0,1))
        INTEGER :: I
        DO I=1, SIZE(x0,1)
            RES(I)=MINVAL(ABS(x0(I,:)-X))
        ENDDO
    ENDFUNCTION


    PURE SUBROUTINE SET_MIN_ABS(X_min, X)
        REAL(DP), INTENT(INOUT) :: X_min
        REAL(DP), INTENT(IN) :: X
        X_min=MIN(X_min, X)
    ENDSUBROUTINE

    PURE SUBROUTINE SET_MAX_ABS(X_max, X)
        REAL(DP), INTENT(INOUT) :: X_max
        REAL(DP), INTENT(IN) :: X
        X_max=MAX(X_max, X)
    ENDSUBROUTINE

    SUBROUTINE FIND_SHIFTS2(dx, dy, Nx, Ny, X, Y)
        REAL(DP), INTENT(IN) :: dx, dy
        INTEGER, INTENT(IN) :: Nx, Ny
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        INTEGER, PARAMETER :: Ndd=20
        INTEGER, PARAMETER :: L_shift=3
        REAL(DP)  ::XX(SIZE(X)), YY(SIZE(Y))
        REAL(DP) :: ddx, ddy
        REAL(DP) :: xs(Ndd), ys(Ndd)
        INTEGER :: I, J, Ix, Iy, NN
        INTEGER :: Ix_shift(L_shift), Iy_shift(L_shift)
        REAL(DP) :: x0(L_shift), y0(L_shift)
        REAL(DP) :: R, R0
        REAL(DP) :: dxy2
        REAL(DP) :: xs_res(L_shift), ys_res(L_shift)
        CALL LOGGER("START")
        dxy2=dy**2/dx**2
        XX=X/dx
        YY=Y/dy
        XX=XX-FLOOR(XX);
        YY=YY-FLOOR(YY);
        ddx=R_ONE/Ndd
        ddy=R_ONE/Ndd
        DO I=1, Ndd
            xs(I)=R_HALF/Ndd +(I-1)*ddx
            ys(I)=R_HALF/Ndd +(I-1)*ddy
        ENDDO

        NN=Ndd**L_shift
        R=HUGE(1)
        DO Ix=1, NN
            CALL LIN_IND_TO_ARR(Ix, Ndd, Ix_shift)
            IF ( ANY( Ix_shift(2:)-Ix_shift(1:L_shift-1)<0)) CYCLE
            x0=xs(Ix_shift)
            DO Iy=1, NN
                CALL LIN_IND_TO_ARR(Iy, Ndd, Iy_shift)
                y0=ys(Iy_shift)
                R0=GET_MAX_MIN_DIST_U(XX, YY, x0, y0, dxy2)
               IF (R0<R)  THEN
                   R=R0
                   xs_res=xs(Ix_shift)*dx-dx/R_TWO
                   ys_res=ys(Iy_shift)*dy-dy/R_TWO
               ENDIF
            ENDDO
        ENDDO
        R=SQRT(R)*dx
        PRINT*, R
        DO I=1, L_shift
            PRINT*, '{"X shift":', xs_res(I), ', "Y shift": ', ys_res(I), ' }, '
        ENDDO
        CALL LOGGER("DONE")
    ENDSUBROUTINE
    PURE FUNCTION GET_MAX_MIN_DIST_U(X, Y, xs, ys, dxy2) RESULT(RES)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: xs(:), ys(:)
        REAL(DP), INTENT(IN) ::  dxy2
        REAL(DP) :: RES
        REAL(DP) :: wx(SIZE(xs)), wy(SIZE(ys)), r2
        INTEGER :: I
        RES=R_ZERO
        DO I=1, SIZE(X)
            wx=DIST2(X(I), xs)
            wy=DIST2(Y(I), ys)
            r2=MINVAL(wx+wy*dxy2)
            RES=MAX(RES, r2)
        ENDDO
    ENDFUNCTION

    PURE FUNCTION GET_MAX_MIN_DIST_U2(X, Y, xs, ys, dx2, dy2) RESULT(RES)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: xs(:), ys(:)
        REAL(DP), INTENT(IN) :: dx2, dy2
        REAL(DP) :: RES
        REAL(DP) :: wx, wy, r2, S
        INTEGER :: I, J
        INTEGER, PARAMETER :: POW=2
        RES=R_ZERO
        DO I=1, SIZE(X)
            wx=X(I)-xs(1)
            wx=wx-NINT(wx)
            wy=Y(I)-ys(1)
            wy=wy-NINT(wy)
            r2=wx**2*dx2+wy**2*dy2
            r2=r2**POW
            S=r2
            DO J=2, SIZE(xs)
                wx=X(I)-xs(J)
                wx=wx-NINT(wx)
                wy=Y(I)-ys(J)
                wy=wy-NINT(wy)
                r2=wx**2*dx2+wy**2*dy2
                r2=r2**POW
                S=(r2*S)/(r2+S)
            ENDDO
            RES=RES+S**POW
        ENDDO
    ENDFUNCTION
    ELEMENTAL FUNCTION DIST2(x,y) RESULT(RES)
        REAL(DP), INTENT(IN) :: x, y
        REAL(DP) :: RES
        REAL(DP) ::d, x1,x2,x3
        d=x-y
        x2=d**2
        x1=(d+R_ONE)**2
        x3=(d-R_ONE)**2
        RES=MIN(x1,x2,x3)
    ENDFUNCTION
ENDPROGRAM
