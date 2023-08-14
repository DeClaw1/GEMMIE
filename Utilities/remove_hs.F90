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

    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_model="--model"
    CHARACTER(len=*), PARAMETER :: flag_input="--input"
    CHARACTER(len=*), PARAMETER :: flag_ref="--ref-sigma"
    CHARACTER(len=*), PARAMETER :: flag_input_num="--input-num"
    CHARACTER(len=*), PARAMETER :: flag_output="--output"
    CHARACTER(len=*), PARAMETER :: flag_N="--N-hor"
    CHARACTER(len=*), PARAMETER :: flag_Nv="--N-vert"
    CHARACTER(len=*), PARAMETER :: flag_sg_max="--sigma-max"
    CHARACTER(len=*), PARAMETER :: flag_sg_min="--sigma-min"
    CHARACTER(len=*), PARAMETER :: flag_c_th="--threshold"

    TYPE INPUT_PARAMS_TYPE
        CHARACTER(len=:), ALLOCATABLE :: model_file, f_out
        CHARACTER(len=:), ALLOCATABLE :: f_in, f_ref
        INTEGER :: N=-1
        INTEGER :: N_xy=-1
        INTEGER :: N_z=-1
        REAL(DP) :: sg_max=HUGE(R_ONE), sg_min=-R_ONE
        REAL(DP) :: c_th=LOG(R_TWO)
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
        REAL(DP), ALLOCATABLE :: siga(:,:,:)
        REAL(DP), ALLOCATABLE :: sig_ref(:,:,:)
        CALL PREPARE_M_DATA(run_data,  mpi, prms, m_data)
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, siga)
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, sig_ref)
        sig_ref=R_ZERO
        IF (ALLOCATED(prms%f_ref)) THEN
            CALL LOAD_CONDUCTIVITY(trim(prms%f_ref), sig_ref, mpi)
            sig_ref=LOG(sig_ref)
        ENDIF
        m_data%siga=LOG(m_data%siga)
        CALL RM_HOST_SPOTS_BY_USE_SIG_REF(prms, m_data, sig_ref, siga)
        CALL SAVE_CONDUCTIVITY_DATA(prms%f_out, siga, mpi)
    ENDSUBROUTINE


    SUBROUTINE PREPARE_M_DATA(run_data,  mpi, prms, m_data)
        TYPE (RUN_INPUT) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(INPUT_PARAMS_TYPE), INTENT(IN) :: prms
        TYPE(MODEL_DOMAIN_TYPE), INTENT(OUT) :: m_data
        REAL(DP) :: mod_info
        REAL(DP), ALLOCATABLE :: m_val(:)
        REAL(DP), ALLOCATABLE :: m_ref(:)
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

    SUBROUTINE RM_HOST_SPOTS_BY_USE_SIG_REF(prms, m_data, sig_ref, sig_out)
        TYPE(INPUT_PARAMS_TYPE), INTENT(IN) :: prms
        TYPE(MODEL_DOMAIN_TYPE),INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) ::  sig_ref(:,:,:)
        REAL(DP), INTENT(INOUT) :: sig_out(:,:,:)
        INTEGER ::  K, L
        INTEGER :: Ix, Iy, Iz, N_a, N_fix
        INTEGER :: Jx, Jy, Mx1, Mx2, My1, My2, Mz1, Mz2, Jz
        REAL(DP), ALLOCATABLE :: sig_tmp(:)
        REAL(DP), ALLOCATABLE :: sig_u(:)
        REAL(DP), ALLOCATABLE :: sig_l(:)
        INTEGER :: Nx, Ny, Nz

        CALL PREPARE_WORK_ARRAYS(prms, m_data, sig_out, sig_u, sig_l, sig_tmp)

        N_a=0
        N_fix=0
        Nz=SIZE(sig_out,1)
        Nx=SIZE(sig_out,3)
        Ny=SIZE(sig_out,3)
        DO Iy=1, Ny
            CALL GET_FLT_BND(Iy, Ny, prms%N_xy,  My1, My2)
            DO Ix=1, Nx
                CALL GET_FLT_BND(Ix, Nx, prms%N_xy,  Mx1, Mx2)
                DO Iz=1, Nz
                    CALL GET_FLT_BND(Iz, Nz, prms%N_z,  Mz1, Mz2)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF ( L > 0 ) THEN
                        N_a=N_a+1
                        K=0
                        DO Jy= My1, My2
                            DO Jx=Mx1, Mx2
                                DO Jz=Mz1, Mz2
                                    K=K+1
                                    sig_tmp(K)=m_data%siga(Jz, Jx, Jy)-sig_ref(Jz, Jx, Jy)
                                ENDDO
                            ENDDO
                        ENDDO 
                        IF (K>0) THEN
                            CALL UPDATE_CELL(prms, m_data%siga(Iz, Ix, Iy),&
                                sig_ref(Iz, Ix, Iy), sig_u(L), sig_l(L), &
                                sig_out(Iz, Ix, Iy), N_fix, sig_tmp(1:K))
                        ENDIF
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        CALL PRINTF_LOG('N update: ', N_fix)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_WORK_ARRAYS(prms, m_data, sig_out, sig_u, sig_l, sig_tmp)
        TYPE(INPUT_PARAMS_TYPE), INTENT(IN) :: prms
        TYPE(MODEL_DOMAIN_TYPE),INTENT(IN) :: m_data
        REAL(DP), INTENT(INOUT) :: sig_out(:,:,:)
        INTEGER ::  Nflt
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: sig_tmp(:)
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: sig_u(:)
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: sig_l(:)

        Nflt=(2*prms%N_xy+1)**2*(2*prms%N_z+1)
        ALLOCATE(sig_tmp(Nflt))

        sig_out=EXP(m_data%siga)
        ALLOCATE(sig_u(SIZE(m_data%u_bnd)))
        ALLOCATE(sig_l(SIZE(m_data%l_bnd)))
        IF (m_data%sigma2m/=M_AS_LOG_SIGMA) THEN
            sig_u=LOG(m_data%u_bnd)
            sig_l=LOG(m_data%l_bnd)
        ELSE
            sig_u=m_data%u_bnd
            sig_l=m_data%l_bnd
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_FLT_BND(I, L, Nflt,  M1, M2)
        INTEGER, INTENT(IN) :: I, L, Nflt
        INTEGER, INTENT(OUT) :: M1, M2
        M1=MAX(1, I-Nflt)
        M2=MIN(L, I+Nflt)
    ENDSUBROUTINE

    SUBROUTINE UPDATE_CELL(prms, sig_in, sig_ref, sig_u, sig_l, sig_out, N_fix, sig_tmp)
        TYPE(INPUT_PARAMS_TYPE), INTENT(IN) :: prms
        REAL(DP), INTENT(IN) ::  sig_ref, sig_in, sig_u, sig_l
        REAL(DP), INTENT(INOUT) :: sig_out
        INTEGER, INTENT(INOUT)::  N_fix
        INTEGER ::  K
        REAL(DP), INTENT(INOUT) :: sig_tmp(:)
        REAL(DP) :: sg

        CALL SORT_ARRAY(sig_tmp)
        K=MAX(1, SIZE(sig_tmp)/2)
        sg=sig_tmp(K)+sig_ref
        sg=MIN(sg, sig_u)
        sg=MAX(sg, sig_l)
        IF (ABS(sg -sig_in) > prms%c_th ) THEN
            sg=EXP(sg)
            sg=MIN(sg, prms%sg_max )
            sg=MAX(sg, prms%sg_min )
            sig_out=sg
            N_fix=N_fix+1
        ENDIF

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
            CASE(flag_sg_max)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                READ(arg, *) input%sg_max
            CASE(flag_sg_min)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                READ(arg, *) input%sg_min
            CASE(flag_c_th)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                READ(arg, *) input%c_th
                input%c_th=LOG(input%c_th)
            CASE DEFAULT
                PRINT*, "The unknown flag: "//TRIM(arg)//" will be ignored"
            ENDSELECT
            I=I+1
        ENDDO

        IF( input%N_z <0 .AND. input%N_xy>=0) input%N_z=input%N_xy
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
