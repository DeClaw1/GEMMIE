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
    CHARACTER(len=*), PARAMETER :: flag_nr="--add-new-reference"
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
        TYPE(MODEL_PARAMETRIZATION_TYPE) :: m_data
        TYPE(SMOOTHER_DATA) :: filter
        REAL(DP), ALLOCATABLE :: siga(:,:,:)
        REAL(DP), ALLOCATABLE  :: m_ref(:)
        INTEGER :: N_fix
        LOGICAl :: ref_sig_3d, use_ref

        CALL PREPARE_M_DATA(run_data,  mpi, prms, m_data, m_ref, ref_sig_3d)
        CALL SET_NON_LOCAL_TRANSFORMS(run_data, m_data)
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, siga)
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, filter%log_sig_ref)
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, filter%log_sig_in)
        filter%log_sig_ref=LOG(NEAREST(HUGE(R_ONE), -R_ONE))
        use_ref=.TRUE.
        IF (ALLOCATED(prms%f_ref)) THEN
            CALL LOGGER('Reference model is from: '//trim(prms%f_ref))
            CALL LOAD_CONDUCTIVITY(trim(prms%f_ref), filter%log_sig_ref)
            filter%log_sig_ref=LOG(filter%log_sig_ref)
            ref_sig_3d=.TRUE.
        ELSEIF (ALLOCATED(m_ref)) THEN
            CALL LOGGER('Reference model is from the model init file')
            IF (ref_sig_3d) THEN
                CALL LOAD_CONDUCTIVITY(trim(prms%f_ref), filter%log_sig_ref, SIG_PRM_REF_NAME)
                filter%log_sig_ref=LOG(filter%log_sig_ref)
            ELSE
                CALL CALC_LOG_SIGMA_REF(m_data, m_ref,&
                    filter%log_sig_ref)
            ENDIF
        ELSE
            CALL LOGGER('No reference model in use')
            filter%log_sig_ref=R_ZERO
            use_ref=.FALSE.
        ENDIF
        filter%log_sig_in=LOG(m_data%siga)
        filter%N_xy=prms%N_xy
        filter%N_z=prms%N_z
        filter%c_th=prms%c_th
        IF (prms%rm_manual) THEN
            CALL LOGGER('Fixed ? conductivity model  is from: '//trim(prms%f_sig_man))
            CALL LOAD_CONDUCTIVITY(trim(prms%f_sig_man), siga)
        ELSEIF (prms%sm_as_med) THEN
            CALL RM_HOT_SPOTS_BY_USE_SIG_REF(filter, m_data,  siga, N_fix)
            CALL PRINTF_LOG('N update: ', N_fix)
        ELSE
            CALL APPLY_GEOM_AVERAGING(filter, m_data,  siga)
            CALL LOGGER('Moving averaging was applied')
        ENDIF
        CALL SIGMA_TO_M(siga, m_data)
        m_data%siga=siga
        CALL SAVE_MODEL_DATA(prms%f_out, m_data, siga)
        IF (use_ref) THEN
            siga=EXP(filter%log_sig_ref)
            CALL SAVE_CONDUCTIVITY_DATA(prms%f_out, siga, SIG_STAB_REF_NAME)
            CALL COPY_SIGMA_REFS(run_data%inv_input%initial_model_file, prms%f_out, &
                SIG_STAB_REF_NAME)
            CALL COPY_SIGMA_REFS(run_data%inv_input%initial_model_file, prms%f_out, &
                M_REF_NAME)
        ELSE
            CALL COPY_SIGMA_REFS(run_data%inv_input%initial_model_file, prms%f_out)
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE PREPARE_M_DATA(run_data,  mpi, prms, m_data, m_ref, ref_3d)
        TYPE (RUN_INPUT) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(INPUT_PARAMS_TYPE), INTENT(IN) :: prms
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(OUT) :: m_data
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: m_ref(:)
        LOGICAL, INTENT(OUT) :: ref_3d
        REAL(DP) :: mod_info
        REAL(DP), ALLOCATABLE :: m_val(:)
        REAL(DP),  ALLOCATABLE :: D(:,:,:)
        INTEGER ::  m_type
        mod_info=-R_ONE

        CALL LOAD_MODEL_DATA(run_data%inv_input%initial_model_file,&
            inpt_prms%f_in, m_data, mod_info)
        ref_3d=.FALSE.
        IF (run_data%inv_input%av_opts%use_ref_in_op) THEN
            CALL LOAD_REFERENCE_MODEL(&
                run_data%inv_input%initial_model_file, &
                SIG_PRM_REF_NAME, m_data, m_ref)
            IF (.NOT. ALLOCATED(m_ref)) THEN
                CALL LOAD_REFERENCE_MODEL(&
                    run_data%inv_input%initial_model_file, &
                    M_REF_NAME, m_data, m_ref)
            ELSE
                ref_3d=.TRUE.
            ENDIF
        ENDIF
        IF ( .NOT. ALLOCATED (m_ref)) THEN
            ALLOCATE(m_ref(m_data%L))
            m_ref=m_data%m
        ENDIF
        CALL PRINTF_LOG('Misfit: ', mod_info)
        CALL PRINTF_LOG('N_flt: ', [prms%N_xy, prms%N_z])
        CALL M_TO_SIGMA(m_data) 
    ENDSUBROUTINE

    SUBROUTINE LOAD_CONDUCTIVITY(fname, sig, sig_nm)
        CHARACTER(len=*), INTENT(IN) :: fname
        CHARACTER(len=*), INTENT(IN), OPTIONAL :: sig_nm
        REAL(DP), INTENT(OUT):: sig(:,:,:)
        INTEGER(HID_T) :: file_id
        CALL OPEN_FILE_RD(fname, file_id)
        IF (PRESENT(sig_nm)) THEN
            CALL READ_ARRAY(file_id, sig_nm, sig)
        ELSE
            CALL READ_ARRAY(file_id, HDF5_COND_NAME,  sig)
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id)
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
