PROGRAM UPDATE_MODEL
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
    USE RESPONSES_IO
    USE MODEL_DATA_MODULE
    USE INVERSE_SOLVER_IO_MODULE
    USE STABILIZERS_MODULE
    USE ARRAYS_UTILITIES
    USE PROBLEMS_MODULE
    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_model="--model"
    CHARACTER(len=*), PARAMETER :: flag_input="--input"
    CHARACTER(len=*), PARAMETER :: flag_input_num="--input-num"
    CHARACTER(len=*), PARAMETER :: flag_output="--output"
    CHARACTER(len=*), PARAMETER :: flag_ref="--add-m-ref"

    CHARACTER(len=*), PARAMETER :: flag_min_cond="--update-min-sigma"
    CHARACTER(len=*), PARAMETER :: flag_max_cond="--update-max-sigma"


    TYPE INPUT_PARAMS_TYPE
        CHARACTER(len=:), ALLOCATABLE :: model_file, f_out
        CHARACTER(len=:), ALLOCATABLE :: f_in
        INTEGER :: N=-1
        LOGICAL  :: m_ref=.FALSE.
        REAL(DP) :: sg_min=-R_ONE
        REAL(DP) :: sg_max=-R_ONE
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
    CALL INITILIZE_LOGGER("Update model ", .FALSE.)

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
    IF (run_data%solver%SPHERICAL) THEN
        CALL LOGGER_ERROR("SPHERICAL GEOMETRY IS NOT SUPPORTED YET")
        CALL FINALIZE_WORK_WITH_HDF5()
        CALL LOGGER("MAALI")
    ENDIF

    IF (.NOT. ALLOCATED(inpt_prms%f_in) .AND. inpt_prms%N>0) THEN
        IF (ALLOCATED(run_data%inv_input)) THEN
            ALLOCATE(CHARACTER(len=LEN_TRIM(run_data%inv_input%final_model_file)+6) :: inpt_prms%f_in)
            WRITE(num, '(I0.5)') inpt_prms%N
            N=LEN_TRIM(run_data%inv_input%final_model_file)
            inpt_prms%f_in= run_data%inv_input%final_model_file(1:N-3)//"_"//num//".h5"
        ENDIF
    ENDIF

    CALL UPDATE_INIT_MODEL(run_data, mpi, inpt_prms)
    CALL FINALIZE_WORK_WITH_HDF5()

CONTAINS


    SUBROUTINE UPDATE_INIT_MODEL(run_data, mpi,  inpt_prms)
        TYPE (RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (INPUT_PARAMS_TYPE), INTENT(IN) :: inpt_prms
        TYPE(INVERSE_PROBLEM) :: inv_problem
        REAL(DP)  :: mod_info(2)
        REAL(DP), ALLOCATABLE :: m_ref(:)
        LOGICAL :: sig3d

        mod_info=-R_ONE
        IF (  ALLOCATED(run_data%inv_input)) THEN
            CALL LOAD_INVERSION_DATA(run_data, mpi, inv_problem)

            CALL LOAD_AND_CONVERT_M_VALUES(inpt_prms%f_in, &
                inv_problem%m_data, mod_info(1))
            
            CALL FIX_RANGE(inv_problem%m_data%m)
            IF (inpt_prms%m_ref) THEN
                CALL LOAD_REFERENCE_MODEL(&
                    inv_problem%fwd_problem%run_data%inv_input%initial_model_file,&
                    M_REF_NAME, inv_problem%m_data, m_ref, sig3d)
                IF (.NOT. ALLOCATED(m_ref)) THEN
                    CALL LOAD_REFERENCE_MODEL(&
                        inv_problem%fwd_problem%run_data%inv_input%initial_model_file,&
                        SIG_PRM_REF_NAME, inv_problem%m_data, m_ref, sig3d)
                ELSE
                    ALLOCATE(m_ref(inv_problem%m_data%L))
                    m_ref=inv_problem%m_data%m
                ENDIF
                CALL FIX_RANGE(m_ref)
            ENDIF


            IF (mod_info(1)>0)  CALL PRINTF_LOG('Misfit: ', mod_info(1))

            CALL UPDATE_BOUNDARIES(inpt_prms, inv_problem%m_data, m_ref)

            IF (inpt_prms%m_ref .AND. .NOT. sig3d)  THEN 
                CALL SAVE_MODEL_DATA(inpt_prms%f_out, inv_problem%m_data, &
                    inv_problem%m_data%siga, m_ref)
            ELSE
                CALL SAVE_MODEL_DATA(inpt_prms%f_out, inv_problem%m_data,&
                    inv_problem%m_data%siga)
            ENDIF
            CALL COPY_SIGMA_REFS(inv_problem%fwd_problem%run_data%inv_input%initial_model_file,&
                inpt_prms%f_out)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE UPDATE_BOUNDARIES(inpt_prms, m_data, m_ref)
        TYPE (INPUT_PARAMS_TYPE), INTENT(IN) :: inpt_prms
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_data
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: m_ref(:)
        REAL(DP), ALLOCATABLE :: lsg(:), lsg_ref(:)
        INTEGER :: I

        IF (inpt_prms%sg_min < R_ZERO .AND. inpt_prms%sg_max <R_ZERO) RETURN

        ALLOCATE(lsg(SIZE(m_data%m)))
        CALL M_TO_LOG_SIGMA_ELEM_WISE(m_data%m, m_data%tf_op, lsg)
        IF (ALLOCATED(m_ref)) THEN
            ALLOCATE(lsg_ref(SIZE(m_data%m)))
            CALL M_TO_LOG_SIGMA_ELEM_WISE(m_ref, m_data%tf_op, lsg_ref)
        ENDIF

        IF (inpt_prms%sg_min > R_ZERO) THEN
            DO I=1, m_data%L
                m_data%l_bnd_sig(I)=MIN(m_data%l_bnd_sig(I), inpt_prms%sg_min)
            ENDDO
        ENDIF

        IF (inpt_prms%sg_max > R_ZERO) THEN
            DO I=1, m_data%L 
                m_data%u_bnd_sig(I)=MAX(m_data%u_bnd_sig(I), inpt_prms%sg_max)
            ENDDO
        ENDIF
        
        IF (m_data%tf_op%sigma2m==M_AS_LOG_RT_SIGMA) THEN
            m_data%tf_op%u_bnd=m_data%u_bnd_sig
            m_data%tf_op%l_bnd=m_data%l_bnd_sig
        ELSEIF (m_data%tf_op%sigma2m==M_AS_LOG_RT_LOG_SIGMA) THEN
            m_data%tf_op%u_bnd=LOG(m_data%u_bnd_sig)
            m_data%tf_op%l_bnd=LOG(m_data%l_bnd_sig)
        ENDIF
        CALL LOG_SIGMA_TO_M(lsg, m_data%tf_op, m_data%m)
        IF (ALLOCATED(m_ref)) THEN
            CALL LOG_SIGMA_TO_M(lsg_ref, m_data%tf_op, m_ref)
        ENDIF
    ENDSUBROUTINE

    ELEMENTAL SUBROUTINE FIX_RANGE(x)
        REAL(DP), INTENT(INOUT) :: x
        REAL (DP), PARAMETER  :: UBND=HUGE(R_ONE)/10.0_DP
        REAL (DP), PARAMETER  :: LBND=-UBND
        x=MIN(x, UBND)
        x=MAX(x, LBND)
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
                CASE(flag_input_num)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%N
                CASE(flag_min_cond)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%sg_min
                CASE(flag_max_cond)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%sg_max
                CASE(flag_ref)
                    input%m_ref=.TRUE.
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
