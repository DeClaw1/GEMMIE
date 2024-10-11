PROGRAM REMOVE_HOT_SPOTS
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE IO_UTILITIES
    USE HDF5_IO_UTILITIES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE MODEL_DATA_MODULE
    USE INVERSE_SOLVER_IO_MODULE
    USE ARRAYS_UTILITIES
    USE RESPONSES_IO
    USE SMOOTHERS_MODULE
    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_model="--model"
    CHARACTER(len=*), PARAMETER :: flag_input="--input"
    CHARACTER(len=*), PARAMETER :: flag_ref="--ref-sigma"
    CHARACTER(len=*), PARAMETER :: flag_manual="--manual"
    CHARACTER(len=*), PARAMETER :: flag_nr="--use-new-reference"
    CHARACTER(len=*), PARAMETER :: flag_input_num="--input-num"
    CHARACTER(len=*), PARAMETER :: flag_output="--output"
    CHARACTER(len=*), PARAMETER :: flag_N="--N-hor"
    CHARACTER(len=*), PARAMETER :: flag_Nv="--N-vert"
    CHARACTER(len=*), PARAMETER :: flag_c_th="--threshold"
    CHARACTER(len=*), PARAMETER :: flag_av="--average"
    CHARACTER(len=*), PARAMETER :: flag_med="--median"

    TYPE INPUT_PARAMS_TYPE
        CHARACTER(len=:), ALLOCATABLE :: model_file, f_out
        CHARACTER(len=:), ALLOCATABLE :: f_in, f_ref
        CHARACTER(len=:), ALLOCATABLE :: f_sig_man
        INTEGER :: N=-1
        INTEGER :: N_xy=0
        INTEGER :: N_z=0
        REAL(DP) :: c_th=LOG(R_TWO)
        LOGICAL  :: new_ref=.FALSE.
        LOGICAL  :: rm_manual=.FALSE.
        LOGICAL  :: sm_as_med=.TRUE.
    ENDTYPE

    TYPE (RUN_INPUT) :: run_data

    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi

    TYPE (INPUT_PARAMS_TYPE) :: inpt_prms
    CHARACTER(len=5) :: num
    INTEGER ::N
    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INIT_WORK_WITH_HDF5()
    CALL INITILIZE_LOGGER("Conductivity smoother ", .FALSE.)

    CALL LOGGER("Compatible with GEMMIE VERSION: "//GEMMIE_VERSION)

    CALL PARSE_ARGS(inpt_prms )

    CALL LOGGER( trim(inpt_prms%model_file)//" is used as input file")

    IF (ALLOCATED(run_data%input_file)) DEALLOCATE(run_data%input_file)
    ALLOCATE(CHARACTER (len=LEN_TRIM(inpt_prms%model_file))::run_data%input_file)
    run_data%input_file=TRIM(inpt_prms%model_file)

    CALL PARSE_JSON(run_data%input_file, mpi, run_data%input_data)
    CALL LOAD_RUN_INPUT(run_data, mpi, success)
    IF ( .NOT. success ) THEN
        CALL LOGGER_ERROR("Something wrong with input data in "//run_data%input_file)
        CALL FINALIZE_GEMMIE()
        STOP 1
    ENDIF
    
    IF (.NOT. ALLOCATED(inpt_prms%f_in) .AND. inpt_prms%N>0) THEN
        IF (ALLOCATED(run_data%inv_input)) THEN
            ALLOCATE(CHARACTER(len=LEN_TRIM(run_data%inv_input%final_model_file)+6) :: inpt_prms%f_in)
            WRITE(num, '(I0.5)') inpt_prms%N
            N=LEN_TRIM(run_data%inv_input%final_model_file)
            inpt_prms%f_in= run_data%inv_input%final_model_file(1:N-3)//"_"//num//".h5"
        ENDIF
    ELSEIF (.NOT. ALLOCATED(inpt_prms%f_in) .AND. ALLOCATED(run_data%inv_input)) THEN
            ALLOCATE(CHARACTER(len=LEN_TRIM(run_data%inv_input%initial_model_file)) :: inpt_prms%f_in)
            inpt_prms%f_in=run_data%inv_input%initial_model_file 
    ENDIF

    CALL SMOOTH_AND_STORE_SIGMA(run_data, mpi, inpt_prms)
    CALL FINALIZE_WORK_WITH_HDF5()

    CALL LOGGER("MAALI")
CONTAINS


    SUBROUTINE SMOOTH_AND_STORE_SIGMA(run_data,  mpi, prms)
        TYPE (RUN_INPUT) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(INPUT_PARAMS_TYPE), INTENT(IN) :: prms
        TYPE(MODEL_DOMAIN_TYPE) :: m_data
        TYPE(SMOOTHER_DATA) :: filter
        REAL(DP), ALLOCATABLE :: siga(:,:,:)
        REAL(DP), ALLOCATABLE  :: m_ref(:)
        INTEGER :: N_fix

        CALL PREPARE_M_DATA(run_data,  mpi, prms, m_data, m_ref)
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, siga)
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, filter%log_sig_ref)
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, filter%log_sig_in)
        filter%log_sig_ref=R_ZERO
        IF (ALLOCATED(prms%f_ref)) THEN
            CALL LOGGER('Reference model is from: '//trim(prms%f_ref))
            CALL LOAD_CONDUCTIVITY(trim(prms%f_ref), filter%log_sig_ref, mpi)
            IF (prms%new_ref) THEN
                CALL ALLOCATE_SAME_SHAPE(m_data%m, m_ref)
                CALL UPDATE_M_BY_Sigma(filter%log_sig_ref, &
                    m_data, m_ref)
            ENDIF
            filter%log_sig_ref=LOG(filter%log_sig_ref)
        ELSEIF (ALLOCATED(m_ref)) THEN
            CALL LOGGER('Reference model is from the model init file')
            CALL CALC_LOG_SIGMA_REF(m_data, m_ref,&
                filter%log_sig_ref)
        ELSE
            CALL LOGGER('No reference model in use')
        ENDIF
        filter%log_sig_in=LOG(m_data%siga)
        filter%N_xy=prms%N_xy
        filter%N_z=prms%N_z
        filter%c_th=prms%c_th
        IF (prms%rm_manual) THEN
            CALL LOGGER('Fixed ? conductivity model  is from: '//trim(prms%f_sig_man))
            CALL LOAD_CONDUCTIVITY(trim(prms%f_sig_man), siga, mpi)
        ELSEIF (prms%sm_as_med) THEN
            CALL RM_HOT_SPOTS_BY_USE_SIG_REF(filter, m_data,  siga, N_fix)
            CALL PRINTF_LOG('N update: ', N_fix)
        ELSE
            CALL APPLY_GEOM_AVERAGING(filter, m_data,  siga)
            CALL LOGGER('Moving averaging was applied')
        ENDIF
        CALL UPDATE_M_BY_Sigma(siga, m_data, m_data%m)
        m_data%siga=siga
        CALL SAVE_MODEL_DATA(prms%f_out, m_data, siga, mpi, m_ref)

    ENDSUBROUTINE


    SUBROUTINE PREPARE_M_DATA(run_data,  mpi, prms, m_data, m_ref)
        TYPE (RUN_INPUT) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(INPUT_PARAMS_TYPE), INTENT(IN) :: prms
        TYPE(MODEL_DOMAIN_TYPE), INTENT(OUT) :: m_data
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: m_ref(:)
        REAL(DP) :: mod_info
        REAL(DP), ALLOCATABLE :: m_val(:)
        REAL(DP),  ALLOCATABLE :: D(:,:,:)
        INTEGER ::  m_type
        mod_info=-R_ONE
        ASSOCIATE( &
                Nz=>run_data%CART_Anomaly%Nz, &
                Nx=>run_data%CART_Anomaly%Nx, &
                Ny=>run_data%CART_Anomaly%Ny, &
                m_file=>prms%f_in, &
                Mxy=>prms%N_xy,&
                Mz=>prms%N_z,&
                f_out=>prms%f_out&
                )
            ALLOCATE(m_data%mask(Nz, Nx, Ny))
            ALLOCATE(m_data%siga(Nz, Nx, Ny))

            m_data%sigma2m=run_data%inv_input%sigma2m
            m_data%min_m=run_data%inv_input%min_sig
            m_data%max_m=run_data%inv_input%max_sig

            CALL LOAD_MODEL_DATA(run_data%inv_input%initial_model_file,&
                mpi, m_data, D, m_ref)

            CALL LOAD_M_VALUES_BY_FNAME(inpt_prms%f_in, m_val, m_type, mod_info)
            CALL PRINTF_LOG('Misfit: ', mod_info)
            CALL PRINTF_LOG('N_flt: ', [Mxy, Mz])
            IF (m_type>=M_AS_LOG_SIGMA) THEN
                CALL M_2_M_DATA(m_val, m_type, m_data)
            ELSE
                CALL LOGGER("Let's hope that $m$ from "//inpt_prms%f_in//&
                    " are consitent with initial model from "//run_data%inv_input%initial_model_file)
                m_data%m=m_val
            ENDIF
            CALL UPDATE_SIGMA(m_data)
    
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE LOAD_CONDUCTIVITY(fname, sig, mpi)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), INTENT(OUT):: sig(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: file_id
        CALL OPEN_FILE_RD(fname, file_id, mpi)
        CALL READ_ARRAY(file_id, HDF5_COND_NAME, mpi, sig)
        CALL FINALIZE_WORK_WITH_FILE(file_id,mpi)
    ENDSUBROUTINE

    SUBROUTINE PARSE_ARGS(input )
        TYPE(INPUT_PARAMS_TYPE), INTENT(OUT) :: input
        INTEGER :: I,  N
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
            CASE(flag_input)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_in)
                input%f_in=TRIM(arg)
            CASE(flag_ref)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_ref)
                input%f_ref=TRIM(arg)
            CASE(flag_nr)
                input%new_ref=.TRUE.
            CASE(flag_manual)
                input%rm_manual=.TRUE.
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_sig_man)
                input%f_sig_man=TRIM(arg)
            CASE(flag_input_num)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                READ(arg, *) input%N
            CASE(flag_N)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                READ(arg, *) input%N_xy
            CASE(flag_Nv)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                READ(arg, *) input%N_z
            CASE(flag_c_th)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                READ(arg, *) input%c_th
                input%c_th=LOG(input%c_th)
            CASE(flag_av)
                input%sm_as_med=.FALSE.
            CASE(flag_med)
                input%sm_as_med=.TRUE.
            CASE DEFAULT
                PRINT*, "The unknown flag: "//TRIM(arg)//" will be ignored"
            ENDSELECT
            I=I+1
        ENDDO

        IF (.NOT. ALLOCATED(input%f_out)) THEN
            CALL LOGGER_ERROR("There output file is unknown")
            STOP 2
        ENDIF
        IF (.NOT. ALLOCATED(input%model_file)) THEN
            CALL LOGGER_ERROR("There model file is unknown")
            STOP 2
        ENDIF
    ENDSUBROUTINE
ENDPROGRAM
