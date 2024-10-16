MODULE INVERSE_SOLVER_IO_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE CTL_TYPES_MODULE

    USE LOGGER_MODULE

    USE MPI_UTILITIES_MODULE
    USE CHECK_MEMORY
    USE LOAD_INPUT_MODULE
    USE Distributed_IO_Module
    USE HDF5_IO
    USE HDF5_IO_UTILITIES_MODULE

    USE RECEIVERS_UTILS_MODULE
    USE CONTAINERS_MODULE
    USE ARRAYS_UTILITIES
    
    USE RESPONSES_MODULE
    USE STABILIZERS_MODULE
    USE RESPONSES_IO
    USE MODEL_DATA_MODULE
    USE IO_UTILITIES
    USE OPTIMIZATION_MODULE
    USE PROBLEMS_MODULE
    USE NESTED_IE_MODULE
    USE DISTRIBUTED_LBFGS_MODULE
    USE SAVE_LOAD_DATA_ARRAYS_MODULE
    USE SPLINES_M
    IMPLICIT NONE

    PRIVATE

    CHARACTER(len=*), PARAMETER :: STATIONS_IND_FILE="Stations_in_use.lst"

    CHARACTER(len=*), PARAMETER :: fout='IE_SOL.h5'
    CHARACTER(len=*), PARAMETER :: dsrc='Source_'
    CHARACTER(len=*), PARAMETER :: dfwd='FWD_'
    CHARACTER(len=*), PARAMETER :: dadj='ADJ_'
    INTEGER, PARAMETER :: dname_len=LEN_TRIM(dsrc)&
        +MAX(LEN_TRIM(dfwd), LEN_TRIM(dadj))+4

    REAL(DP), PUBLIC, PARAMETER :: STAB_MIN_GRAD_SUPPORT_SCALE=100.0_DP
    PUBLIC :: INVERSE_PROBLEM 
    PUBLIC :: LOAD_INVERSION_DATA
    PUBLIC :: UPDATE_SIGA_BY_NODE_0
    PUBLIC :: UPDATE_DISTORTION_MATRICIES
    PUBLIC :: SAVE_LBFGS_STATE, LOAD_LBFGS_STATE
    PUBLIC :: SAVE_DLBFGS_STATE, LOAD_DLBFGS_STATE
    PUBLIC :: PRINT_STEP_INFO, PRINT_MINMAX_SIGMA
    PUBLIC :: SAVE_RESPONSES

    PUBLIC :: STORE_LBFGS_TO_DISK_INV
    PUBLIC :: STORE_LBFGS_TO_DISK_INV2

    PUBLIC :: LOAD_IE_SOLUTIONS_FROM_DISK
    PUBLIC :: STORE_IE_SOLUTIONS_TO_DISK
    PUBLIC :: STORE_FWD_IE_SOLUTIONS
    PUBLIC :: STORE_ADJ_IE_SOLUTIONS
#define disable_stabilizers .TRUE.

CONTAINS

    SUBROUTINE LOAD_INVERSION_DATA(run_data_in, mpi, inv_problem)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_in
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Nrf, Nst
        INTEGER, ALLOCATABLE :: all_st_ind(:)
        INTEGER :: L

        inv_problem%fwd_problem%run_data=run_data_in
        inv_problem%fwd_problem%run_data%STORE_TO_DISK=.FALSE.
        inv_problem%fwd_problem%mpi=mpi
        inv_problem%lambda=run_data_in%inv_input%lambda
        inv_problem%store_grad=run_data_in%inv_input%store_grad

        inv_problem%w_by_grad=run_data_in%inv_input%w_by_grad
        IF (inv_problem%store_grad) THEN
            CALL LOGGER("Gradients will be stored to disk")
        ENDIF

        CALL RESHAPE_ANOMALY_BY_MPI(inv_problem%fwd_problem%run_data, mpi)


        CALL LOAD_ALL_STATIONS(inv_problem%fwd_problem%run_data, inv_problem%fwd_problem%NIE_runs, &
            inv_problem%mpi, mpi, inv_problem%Stations,   inv_problem%Base_stations, Nrf, all_st_ind)

        CALL SET_STATION_INDECIES(inv_problem, all_st_ind, Nst )

        IF (ASSOCIATED(inv_problem%fwd_problem%NIE_runs)) THEN
            CALL SET_STATIONS_COMMUNICATORS(inv_problem )
        ENDIF

        IF (run_data_in%inv_input%Normalize_by_Nrf) THEN 
            CALL SCALE_WEIGHTS(inv_problem%stations, R_ONE/Nrf)
            inv_problem%Nrf=Nrf
            CALL PRINTF_LOG("Weights in responses' misfit are normalized by the number of responses:", Nrf)
            CALL LOGGER("In typical (ideal) case that means that acceptable final mistfit should be less than 1")
        ENDIF

        IF (run_data_in%inv_input%store_fields) THEN 
            CALL LOGGER("Modelled fields at stations will be stored for EVERY response in h5 files!")
            CALL LOGGER("Stored fields are NOT distorted but ROTATED by corresponding angle at station")
        ENDIF
        CALL SET_BASE_STATIONS_PROC(inv_problem)
        CALL  SET_OP_BY_FREQS(inv_problem%fwd_problem%run_data)       

        IF (ALLOCATED(inv_problem%stations)) THEN
            CALL PREPARE_MODELLED_RESPONSES(inv_problem%fwd_problem%run_data, &
                inv_problem%Base_stations,  inv_problem%stations)
        ENDIF
        IF (run_data_in%inv_input%use_DM) THEN 
            ALLOCATE(inv_problem%D_E(2,2, Nst))
            ALLOCATE(inv_problem%DD_E(2,2, Nst))
            inv_problem%D_E=R_ZERO
            inv_problem%DD_E=R_ZERO
            CALL COLLECT_DISTORTION_MATRICIES(inv_problem)
            CALL LOGGER("Distortion matrix approach will be used!")
            L=SIZE(inv_problem%D_E)
        ENDIF
        CALL INITIALAIZE_M(inv_problem)
        CALL FINALIZE_INV_DOMAIN_SETUP(inv_problem)
        L=inv_problem%m_data%L+L
        inv_problem%Nm_loc=GET_SUB_ARRAY_INDEXES(L, mpi)
        
        CALL PREPARE_FOR_SEARCH_DIR_CORRECTION(inv_problem)

        CALL PREPARE_MATRICES_TO_FREQ_INTERP(inv_problem)

    ENDSUBROUTINE

    SUBROUTINE SET_STATION_INDECIES(inv_problem, all_st_ind, Nst )
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER, ALLOCATABLE,  INTENT(IN) :: all_st_ind(:)
        INTEGER, INTENT(OUT) :: Nst
        INTEGER, ALLOCATABLE :: all_st(:) 
        INTEGER :: N, I, Ist
        N=1
        IF (inv_problem%mpi%master) THEN
            N=SIZE(all_st_ind)
            CALL BROADCAST(N, inv_problem%mpi)
            ALLOCATE(all_st(N))
            all_st=all_st_ind
            CALL BROADCAST(all_st, inv_problem%mpi)
        ELSE
            CALL BROADCAST(N, inv_problem%mpi)
            ALLOCATE(all_st(N))
            CALL BROADCAST(all_st, inv_problem%mpi)
        ENDIF
        Nst=N
        IF (ALLOCATED(inv_problem%stations)) THEN
            DO Ist=1, SIZE(inv_problem%stations)
                ALL_ST_LOOP: DO I=1, N
                    IF (inv_problem%stations(Ist)%N==all_st(I))  THEN
                        inv_problem%stations(Ist)%Nst=I
                        EXIT ALL_ST_LOOP
                    ENDIF
                ENDDO ALL_ST_LOOP

            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_STATIONS_COMMUNICATORS(inv_problem )
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist
        TYPE(MPI_STATE_TYPE) ::tmp_mpi
        IF (ALLOCATED(inv_problem%stations)) THEN
            DO Ist=1, SIZE(inv_problem%stations)
                CALL GET_MPI_BY_COLOR(inv_problem%fwd_problem%mpi, inv_problem%Stations(Ist)%Nst, inv_problem%Stations(Ist)%mpi)
            ENDDO
        ELSE
            CALL GET_MPI_BY_COLOR(inv_problem%fwd_problem%mpi, 0,  tmp_mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SCALE_WEIGHTS(Stations, Q)
        TYPE(STATION_TYPE), ALLOCATABLE, INTENT(INOUT) :: Stations(:)
        REAL(DP), INTENT(IN) :: Q
        INTEGER :: Ist, Irp
        IF (.NOT. ALLOCATED(Stations)) RETURN
        DO Ist=1, SIZE(Stations)
            IF (ALLOCATED(Stations(Ist)%obs_data)) THEN
                DO Irp=1, SIZE(Stations(Ist)%obs_data)
                    Stations(Ist)%obs_data(Irp)%W=Q*Stations(Ist)%obs_data(Irp)%W
                ENDDO
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SAVE_RESPONSES(Stations, K, mpi, fname)
        TYPE (STATION_TYPE), ALLOCATABLE, INTENT(IN) :: Stations(:)
        INTEGER, INTENT(IN) :: K
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        CHARACTER(len=*), INTENT(IN) :: fname
        CHARACTER(len=LEN_TRIM(fname)+6) ::fname2
        CHARACTER(len=5) :: num
        INTEGER :: N
        WRITE(num, '(I0.5)') K
        N=LEN_TRIM(fname)
        fname2=fname(1:N-3)//"_"//num//".h5"
        CALL STORE_ALL_STATIONS(Stations, mpi, fname2)
    ENDSUBROUTINE

    SUBROUTINE SAVE_LBFGS_STATE(state, fname)
        TYPE (LBFGS_STATE), INTENT(IN ) :: state
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T) :: file_id
        IF (fname=='') RETURN
        CALL CREATE_EMPTY_FILE(fname)
        CALL OPEN_FILE_RW(fname, file_id)
        CALL WRITE_ARRAY(state%x, 'x', file_id)
        CALL ADD_ATTRIBUTE(file_id, 'task',  state%task)
        CALL ADD_ATTRIBUTE(file_id, 'csave',  state%csave)
        CALL WRITE_ARRAY(state%lsave, 'lsave', file_id)
        CALL WRITE_ARRAY(state%isave, 'isave', file_id)
        CALL WRITE_ARRAY(state%dsave, 'dsave', file_id)
        CALL WRITE_ARRAY(state%iwa, 'iwa', file_id)
        CALL WRITE_ARRAY(state%wa, 'wa', file_id)
        CALL WRITE_ARRAY(state%g,'g', file_id)
        CALL ADD_ATTRIBUTE(file_id, 'f',  state%f)
        CALL ADD_ATTRIBUTE(file_id, 'L',  state%L)
        CALL ADD_ATTRIBUTE(file_id, 'L_mem',  state%L_mem)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE SAVE_DLBFGS_STATE(dlbfgs, mpi, fname)
        TYPE (LBFGS_DATA_TYPE), INTENT(IN ) :: dlbfgs
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T) :: file_id
        REAL(DP), ALLOCATABLE  ::tmp(:,:)
        INTEGER :: comp_level
        IF (fname=='') RETURN
        CALL CREATE_EMPTY_FILE(fname, mpi)
        CALL OPEN_FILE_RW(fname, file_id, mpi)
        comp_level=HDF5_NO_COMPRESSION_LEVEL

        CALL WRITE_ARRAY(dlbfgs%xk, mpi, 'x', file_id, SAVE_AS_DOUBLE,&
            comp_level)
        CALL WRITE_ARRAY(dlbfgs%gk, mpi, 'g', file_id, SAVE_AS_DOUBLE,&
            comp_level)
        CALL WRITE_ARRAY(dlbfgs%q,  mpi, 'q', file_id, SAVE_AS_DOUBLE,&
            comp_level)
        CALL WRITE_ARRAY(dlbfgs%p,  mpi, 'p', file_id, SAVE_AS_DOUBLE,&
            comp_level)

        ALLOCATE(tmp(dlbfgs%L_mem, dlbfgs%N_loc))

        tmp=TRANSPOSE(dlbfgs%y)
        CALL WRITE_ARRAY(tmp, mpi, 'y', file_id, SAVE_AS_DOUBLE,&
            comp_level)

        tmp=TRANSPOSE(dlbfgs%s)
        CALL WRITE_ARRAY(tmp, mpi, 's', file_id, SAVE_AS_DOUBLE,&
            comp_level)

        IF (mpi%master) THEN
            CALL WRITE_ARRAY(dlbfgs%alpha, 'alpha', file_id, SAVE_AS_DOUBLE,&
            comp_level)
            CALL WRITE_ARRAY(dlbfgs%rho, 'rho', file_id, SAVE_AS_DOUBLE,&
            comp_level)
            CALL ADD_ATTRIBUTE(file_id, 'L_mem',  dlbfgs%L_mem)
            CALL ADD_ATTRIBUTE(file_id, 'N_u',  dlbfgs%N_u)
            CALL ADD_ATTRIBUTE(file_id, 'K',  dlbfgs%K)
            CALL ADD_ATTRIBUTE(file_id, 'f',  dlbfgs%f)
            CALL ADD_ATTRIBUTE(file_id, 'g_norm',  dlbfgs%gk_nrm)
            CALL ADD_ATTRIBUTE(file_id, 'p_norm',  dlbfgs%p_nrm)
            CALL ADD_ATTRIBUTE(file_id, 'pg',  dlbfgs%pg)
            CALL ADD_ATTRIBUTE(file_id, 'theta',  dlbfgs%theta)
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
    ENDSUBROUTINE

    SUBROUTINE LOAD_LBFGS_STATE(fname, state)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE (LBFGS_STATE), INTENT(INOUT) :: state
        INTEGER(HID_T) :: file_id
        INTEGER(L_INT) :: N, L
        CALL OPEN_FILE_RD(fname, file_id)

        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'f',  state%f)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'L',  state%L)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'L_mem',  state%L_mem)

        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'task',  state%task)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'csave',  state%csave)
        
        CALL READ_ARRAY  (file_id, 'lsave', state%lsave)
        CALL READ_ARRAY (file_id, 'isave', state%isave)
        CALL READ_ARRAY (file_id, 'dsave', state%dsave)

        ALLOCATE(state%x(state%L))
        CALL READ_ARRAY  (file_id, 'x', state%x)
        ALLOCATE(state%g(state%L))
        CALL READ_ARRAY  (file_id, 'g', state%g)

        L=state%L
        ALLOCATE ( state%iwa(3*L) )
        CALL READ_ARRAY  (file_id, 'iwa', state%iwa)
        N=2*state%L_mem*L + 5*L + 11*state%L_mem**2 + 8*state%L_mem
        ALLOCATE ( state%wa(N) )
        CALL READ_ARRAY  (file_id, 'wa', state%wa)

        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE LOAD_DLBFGS_STATE(dlbfgs, mpi, fname)
        TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: dlbfgs
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T) :: file_id
        INTEGER :: L_mem, N_u, K, N_loc(2), L_loc
        REAL(DP), ALLOCATABLE  ::tmp(:,:)
        IF (fname=='') RETURN
        CALL OPEN_FILE_RD(fname, file_id, mpi)
        IF (mpi%master) THEN
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'L_mem',  L_mem)
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'N_u',  N_u)
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'K',  K)
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'f',  dlbfgs%f)

            CALL READ_ATTRIBUTE_IF_DEFINED (file_id, 'g_norm',  dlbfgs%gk_nrm)
            CALL READ_ATTRIBUTE_IF_DEFINED (file_id, 'p_norm',  dlbfgs%p_nrm)
            CALL READ_ATTRIBUTE_IF_DEFINED (file_id, 'pg',  dlbfgs%pg)
            CALL READ_ATTRIBUTE_IF_DEFINED (file_id, 'theta',  dlbfgs%theta)
        ENDIF
        CALL BROADCAST(L_mem, mpi)
        CALL BROADCAST(N_u, mpi)
        CALL BROADCAST(K, mpi)
        CALL BROADCAST(dlbfgs%f, mpi)
        CALL BROADCAST(dlbfgs%gk_nrm, mpi)
        CALL BROADCAST(dlbfgs%p_nrm, mpi)
        CALL BROADCAST(dlbfgs%pg, mpi)
        CALL BROADCAST(dlbfgs%theta, mpi)



        N_loc=GET_SUB_ARRAY_INDEXES(N_u, mpi)
        L_loc=N_loc(2)-N_loc(1)+1
        CALL ALLOCATE_LBFGS_ARRAYS(L_mem, N_u, L_loc, dlbfgs)
        dlbfgs%K=K

        ALLOCATE(tmp(L_mem, L_loc))

        CALL READ_ARRAY(file_id, 'x', mpi, dlbfgs%xk)
        CALL READ_ARRAY(file_id, 'g', mpi, dlbfgs%gk)
        CALL READ_ARRAY(file_id, 'q', mpi, dlbfgs%q)
        CALL READ_ARRAY(file_id, 'p', mpi, dlbfgs%p)

        CALL READ_ARRAY(file_id, 'y', mpi, tmp)
        dlbfgs%y=TRANSPOSE(tmp)

        CALL READ_ARRAY(file_id, 's', mpi, tmp)
        dlbfgs%s=TRANSPOSE(tmp)

        IF (mpi%master) THEN
            CALL READ_ARRAY(file_id, 'alpha', dlbfgs%alpha)
            CALL READ_ARRAY(file_id, 'rho',  dlbfgs%rho)
        ENDIF
        CALL BROADCAST(dlbfgs%alpha, mpi)
        CALL BROADCAST(dlbfgs%rho, mpi)

        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
    ENDSUBROUTINE

    SUBROUTINE SET_BASE_STATIONS_PROC(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist, Ib
        IF (.NOT. ALLOCATED(inv_problem%Base_stations)) RETURN
        ALLOCATE(inv_problem%Base_stations_proc(SIZE(inv_problem%Base_stations)))
        ASSOCIATE(Stations=>inv_problem%Stations, &
                Base_Stations=>inv_problem%Base_stations, &
                Base_Stations_proc=>inv_problem%Base_stations_proc,&
                mpi=>inv_problem%fwd_problem%mpi)
            inv_problem%Base_stations_proc=0
            IF (ALLOCATED(inv_problem%Stations)) THEN
                DO Ib=1, SIZE(Base_Stations)
                    DO Ist=1, SIZE(Stations)
                        IF (Stations(Ist)%N==Base_Stations(Ib)) THEN
                            Base_Stations_proc(Ib)=mpi%me
                        ENDIF
                    ENDDO
                ENDDO
            ENDIF
            CALL GET_SUM(Base_Stations_proc, mpi)
        END ASSOCIATE
    ENDSUBROUTINE


    FUNCTION GET_STATION_LOC_INDEX(Stations, I) RESULT (I_loc)
        TYPE(STATION_TYPE), INTENT(IN) :: Stations(:)
        INTEGER, INTENT(IN) :: I
        INTEGER :: I_loc
        DO I_loc=1, SIZE(Stations)
            IF (Stations(I_loc)%N==I) RETURN
        ENDDO
        I_loc=-1
    ENDFUNCTION
     
    SUBROUTINE UPDATE_SIGA_BY_NODE_0(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem

        IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
            inv_problem%m_data%m=inv_problem%m_data%m*inv_problem%m_data%m_weights
        ENDIF

        CALL BROADCAST(inv_problem%m_data%m, inv_problem%mpi)
        CALL Sigma_By_M(inv_problem%m_data, &
            inv_problem%fwd_problem%run_data%siga)
        CALL GET_MIN(inv_problem%m_data%sigma_min_max(1), &
            inv_problem%mpi%comm)
        CALL GET_MAX(inv_problem%m_data%sigma_min_max(2), &
            inv_problem%mpi%comm)
    ENDSUBROUTINE


    SUBROUTINE UPDATE_DISTORTION_MATRICIES(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist
        IF(inv_problem%fwd_problem%run_data%inv_input%use_DM) THEN
            CALL BROADCAST(inv_problem%D_E, inv_problem%mpi)
            IF (ALLOCATED(inv_problem%stations)) THEN
                DO Ist=1, SIZE(inv_problem%Stations)
                    inv_problem%Stations(Ist)%D_E= &
                        inv_problem%D_E(:,:, inv_problem%Stations(Ist)%Nst)
                ENDDO
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE COLLECT_DISTORTION_MATRICIES(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist
        IF(inv_problem%fwd_problem%run_data%inv_input%use_DM) THEN
            inv_problem%D_E=R_ZERO
            IF (ALLOCATED(inv_problem%stations)) THEN
                DO Ist=1, SIZE(inv_problem%Stations)
                    inv_problem%D_E(:,:, inv_problem%Stations(Ist)%Nst)=&
                        inv_problem%Stations(Ist)%D_E
                ENDDO
            ENDIF
            CALL GET_SUM_AT_MASTER(inv_problem%D_E, inv_problem%fwd_problem%mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE INITIALAIZE_M(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT):: inv_problem
        INTEGER :: loc_size(3), I
        REAL(DP), ALLOCATABLE :: m0(:)
        ASSOCIATE(siga=>inv_problem%fwd_problem%run_data%siga, &
                m_data=>inv_problem%m_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                run_data=>inv_problem%fwd_problem%run_data, &
                SK=>inv_problem%fwd_problem%run_data%inv_input%Stab_kind)

            loc_size=SHAPE(siga)
            ALLOCATE(m_data%mask(loc_size(1),loc_size(2), &
                LBOUND(siga,3):UBOUND(siga,3)))
            ALLOCATE(m_data%siga(loc_size(1),loc_size(2), &
                LBOUND(siga,3):UBOUND(siga,3)))
            ALLOCATE(m_data%cell_volume(loc_size(1),loc_size(2), &
                LBOUND(siga,3):UBOUND(siga,3)))
            m_data%sigma2m=run_data%inv_input%sigma2m
            m_data%min_m=inv_problem%fwd_problem%run_data%inv_input%min_sig
            m_data%max_m=inv_problem%fwd_problem%run_data%inv_input%max_sig

            CALL LOAD_MODEL_DATA(inv_problem%fwd_problem%run_data%inv_input%initial_model_file,&
                mpi, m_data,  inv_problem%D_E, m0)

            IF (NEED_M0(SK) ) THEN
                ALLOCATE(inv_problem%m0(SIZE(m_data%m)))
                IF ( .NOT. ALLOCATED(m0)) THEN
                    ALLOCATE(m0(SIZE(m_data%m)))
                    m0=m_data%m
                    IF (ALLOCATED(m_data%m_weights)) m0=m0*m_data%m_weights
                ENDIF
                IF (SK /= STAB_M_DIFF_NORM) THEN
                    DO I=1, SIZE(m_data%m)
                        inv_problem%m0(I)=M_TO_LOG_SIGMA(m_data, m0, I)
                    ENDDO
                ELSE
                    inv_problem%m0=m0
                ENDIF
                DEALLOCATE(m0)
            ENDIF
            CALL UPDATE_DISTORTION_MATRICIES(inv_problem)
             
            CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
            
            IF (m_data%sigma2m==M_AS_LOG_SIGMA) THEN
                m_data%min_m=GET_M_BY_SIGMA(m_data%min_m, m_data)
                m_data%max_m=GET_M_BY_SIGMA(m_data%max_m, m_data)
            ENDIF

        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE PREPARE_FOR_SEARCH_DIR_CORRECTION(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT):: inv_problem
        
        ASSOCIATE( run_data=>inv_problem%fwd_problem%run_data, &
                flt_opts=>inv_problem%fwd_problem%run_data%inv_input%flt_opts, &
                Nz=>inv_problem%fwd_problem%run_data%CART_Anomaly%Nz, &
                Nx=>inv_problem%fwd_problem%run_data%CART_Anomaly%Nx, &
                Ny=>inv_problem%fwd_problem%run_data%CART_Anomaly%Ny, &
                L=>inv_problem%m_data%L &
                )

            IF (flt_opts%Nxy <=0 .AND. flt_opts%Nz <=0) RETURN
            ALLOCATE(inv_problem%m_data0)
            ALLOCATE(inv_problem%filter)
            inv_problem%filter%N_xy=flt_opts%Nxy
            inv_problem%filter%N_z=flt_opts%Nz
            inv_problem%filter%c_th=flt_opts%C
            inv_problem%filter%change_dir=flt_opts%change_dir
            inv_problem%filter%med_flt=flt_opts%med_flt
            IF (inv_problem%mpi%master) THEN

                ALLOCATE(inv_problem%m_data0%mask(Nz, Nx, Ny))
                ALLOCATE(inv_problem%m_data0%siga(Nz, Nx, Ny))
                ALLOCATE(inv_problem%m_data0%cell_volume(Nz, Nx, Ny))
                ALLOCATE(inv_problem%filter%log_sig_in(Nz, Nx, Ny))
                ALLOCATE(inv_problem%filter%log_sig_ref(Nz, Nx, Ny))

                inv_problem%m_data0%sigma2m=inv_problem%m_data%sigma2m
                inv_problem%m_data0%min_m=inv_problem%m_data%min_m
                inv_problem%m_data0%max_m=inv_problem%m_data%max_m

                inv_problem%m_data0%L=inv_problem%m_data%L
                ALLOCATE(inv_problem%m_data0%l_bnd(L), &
                    inv_problem%m_data0%u_bnd(L), &
                    inv_problem%m_data0%m(L))
                inv_problem%m_data0%u_bnd=inv_problem%m_data%u_bnd
                inv_problem%m_data0%l_bnd=inv_problem%m_data%l_bnd

                inv_problem%m_data0%m=inv_problem%m_data%m
                
                inv_problem%m_data0%Mask=-100

            ELSE
                ALLOCATE(inv_problem%m_data0%mask(0, 0, 0))
                ALLOCATE(inv_problem%m_data0%siga(0, 0, 0))
                ALLOCATE(inv_problem%filter%log_sig_in(0, 0, 0))
                ALLOCATE(inv_problem%filter%log_sig_ref(0, 0, 0))
                ALLOCATE(inv_problem%m_data0%cell_volume(0, 0, 0))
            ENDIF

            CALL GATHER_QUND_ARRAY_AT_MASTER(inv_problem%m_data%siga, &
                inv_problem%mpi, inv_problem%m_data0%siga)


            CALL GATHER_QUND_ARRAY_AT_MASTER(inv_problem%m_data%Mask, &
                inv_problem%mpi, inv_problem%m_data0%Mask)
            IF ( .NOT. flt_opts%med_flt) THEN
                CALL GATHER_QUND_ARRAY_AT_MASTER(inv_problem%m_data%cell_volume, &
                    inv_problem%mpi, inv_problem%m_data0%cell_volume)
            ELSE
                DEALLOCATE(inv_problem%m_data0%cell_volume)
            ENDIF
            
            IF (inv_problem%mpi%master) THEN

                IF (ALLOCATED(inv_problem%m0) ) THEN
                    CALL CALC_LOG_SIGMA_REF(inv_problem%m_data0, inv_problem%m0,&
                        inv_problem%filter%log_sig_ref)
                ELSE
                    inv_problem%filter%log_sig_ref=R_ZERO
                ENDIF
            ENDIF

        END ASSOCIATE
    ENDSUBROUTINE

    FUNCTION NEED_M0(SK) RESULT(RES)
        INTEGER, INTENT(IN) :: SK
        LOGICAL :: RES
        RES=SK == STAB_M_DIFF_NORM &
            .OR. SK == STAB_GRAD_INIT_NORM &
            .OR. SK == STAB_LAP_INIT_NORM 
    ENDFUNCTION



    SUBROUTINE FINALIZE_INV_DOMAIN_SETUP(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT):: inv_problem
        INTEGER ::  Iz, Ix, Iy, L
        REAL(DP) :: V0, hmin, z0, V1
        ASSOCIATE(siga=>inv_problem%fwd_problem%run_data%siga, &
                m_data=>inv_problem%m_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                run_data=>inv_problem%fwd_problem%run_data, &
                SK=>inv_problem%fwd_problem%run_data%inv_input%Stab_kind)



            ALLOCATE(inv_problem%grad(m_data%L))
            ALLOCATE(inv_problem%stab_grad(m_data%L))
            IF (run_data%inv_input%hess_type==HESSIAN_FACTR) THEN
                ALLOCATE(inv_problem%mf_grad(m_data%L))
            ENDIF
    

            inv_problem%grad=R_ZERO
            inv_problem%stab_grad=R_ZERO
            IF (.NOT.  run_data%solver%SPHERICAL) THEN
                DO Iz=1,run_data%CART_Anomaly%Nz
                    m_data%cell_volume(Iz,:,:)=run_data%CART_Anomaly%dx* &
                        run_data%CART_Anomaly%dy*run_data%CART_Anomaly%dz(Iz)
                ENDDO
                hmin=GEOM_AVERAGE([run_data%CART_Anomaly%dx, run_data%CART_Anomaly%dy, &
                    run_data%CART_Anomaly%dz])
            ENDIF
            IF (.NOT. ALLOCATED(m_data%cell_weights)) THEN
                CALL ALLOCATE_SAME_SHAPE(m_data%cell_volume, m_data%cell_weights)
                IF ( ABS(run_data%inv_input%stab_w_by_depths)>TINY(R_ONE)) THEN
                    V1=R_ZERO
                    DO Iz=1,run_data%CART_Anomaly%Nz
                        z0=run_data%CART_Anomaly%dx**2+ &
                            run_data%CART_Anomaly%dy*2+ &
                            ((run_data%CART_Anomaly%z(Iz-1)+run_data%CART_Anomaly%z(Iz))/R_TWO)**2
                        z0=SQRT(z0)
                        z0=z0**(-run_data%inv_input%stab_w_by_depths)
                        m_data%cell_weights(Iz,:,:)=z0*m_data%cell_volume(Iz,:,:)
                    ENDDO
                    V0=SUM(m_data%cell_weights)
                    V1=SUM(m_data%cell_volume)
                    CALL GET_SUM(V0, mpi%comm)
                    CALL GET_SUM(V1, mpi%comm)
                    m_data%cell_weights=m_data%cell_weights/V0*V1
                ELSE
                    m_data%cell_weights=m_data%cell_volume
                ENDIF
            ELSE
                m_data%cell_weights=m_data%cell_volume*m_data%cell_weights
            ENDIF


            V0=SUM(m_data%cell_weights)
            IF (mpi%comm_size>1)CALL GET_SUM(V0, mpi%comm)
            ALLOCATE(m_data%m_volume(m_data%L))
            m_data%m_volume=R_ZERO
            DO Iy=LBOUND(siga,3), UBOUND(siga,3)
                DO Ix=1, SIZE(siga,2)
                    DO Iz=1, SIZE(siga,1)
                        L=m_data%mask(Iz, Ix, Iy)
                        IF (L>0) THEN
                            m_data%m_volume(L)=m_data%m_volume(L)&
                                +m_data%cell_weights(Iz, Ix, Iy)
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
            IF (mpi%comm_size>1) CALL GET_ARRAY_SUM(m_data%m_volume, mpi%comm)
            m_data%m_volume=m_data%m_volume/V0


            inv_problem%V_domain=V0

            inv_problem%stab_params(2,:)=R_ONE

            inv_problem%stab_params(2, STAB_GRAD_NORM)=hmin*V0**(R_ONE/R_THREE)/V0

            inv_problem%stab_params(2, STAB_LAP_NORM)=hmin**3*V0**(R_ONE/R_THREE)/V0

            inv_problem%stab_params(2, STAB_GRAD_INIT_NORM)=hmin*V0**(R_ONE/R_THREE)/V0

            inv_problem%stab_params(2, STAB_LAP_INIT_NORM)=hmin**3*V0**(R_ONE/R_THREE)/V0

            CALL ALLOCATE_SAME_SHAPE(inv_problem%fwd_problem%run_data%inv_input%stab_params, &
                inv_problem%st_work%opt_values)
            inv_problem%st_work%opt_values=inv_problem%fwd_problem%run_data%inv_input%stab_params

            
            IF (SK == STAB_GRAD_INIT_NORM .OR. SK == STAB_GRAD_NORM) THEN
                inv_problem%st_work%opt_values= &
                    inv_problem%st_work%opt_values/SUM(inv_problem%st_work%opt_values)*3.0_DP
                CALL PRINTF_LOG('Weights for gradient components:', inv_problem%st_work%opt_values)
            ENDIF
#ifndef disable_stabilizers
            inv_problem%stab_params(2, STAB_GRAD_NORM_BKG)=hmin*V0**(R_ONE/R_THREE)/V0
            IF (inv_problem%fwd_problem%run_data%inv_input%Stab_kind==STAB_MIN_GRAD_SUPPORT) THEN
                inv_problem%stab_params(1, STAB_MIN_GRAD_SUPPORT)=&
                    inv_problem%fwd_problem%run_data%inv_input%stab_params(1)**2
                inv_problem%stab_params(1, STAB_MIN_GRAD_SUPPORT)=&
                    inv_problem%stab_params(1, STAB_MIN_GRAD_SUPPORT)/hmin**2

                inv_problem%stab_params(2, STAB_MIN_GRAD_SUPPORT)=STAB_MIN_GRAD_SUPPORT_SCALE/V0
            ENDIF
#endif
            IF (inv_problem%w_by_grad>0) THEN
                CALL ALLOCATE_SAME_SHAPE(m_data%cell_weights, inv_problem%grad_per_cell)
            ENDIF
            IF (.NOT.  run_data%solver%SPHERICAL) THEN
                IF ( run_data%inv_input%w_by_depths>R_ZERO ) THEN
                    IF (m_data%sigma2m==M_AS_LOG_SIGMA .AND. ALLOCATED(m_data%m_weights)) THEN
                        m_data%u_bnd=m_data%u_bnd*m_data%m_weights
                        m_data%l_bnd=m_data%l_bnd*m_data%m_weights
                    ENDIF
                    CALL RESCALE_M_BY_DEPTHS(run_data%CART_Anomaly, R_ONE/run_data%inv_input%w_by_depths, inv_problem%m_data)
                    CALL GET_SUM_AT_MASTER(inv_problem%m_data%m_weights, mpi)
                    IF (mpi%master) m_data%m_weights=m_data%m_weights/MAXVAL(m_data%m_weights)
                    CALL BROADCAST(inv_problem%m_data%m_weights, inv_problem%mpi)
                    m_data%m=m_data%m/m_data%m_weights

                    IF (m_data%sigma2m==M_AS_LOG_SIGMA ) THEN
                        m_data%u_bnd=m_data%u_bnd/m_data%m_weights
                        m_data%l_bnd=m_data%l_bnd/m_data%m_weights
                    ENDIF

                    CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
                ENDIF
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    FUNCTION GEOM_AVERAGE(A) RESULT(RES)
        REAL(DP), INTENT(IN) :: A(:)
        REAL(DP) :: RES
        RES= SUM(LOG(A))/SIZE(A)
        RES=EXP(RES)
    ENDFUNCTION


    SUBROUTINE PRINT_STEP_INFO(K, inv_problem)
        INTEGER, INTENT(IN) :: K
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem
        REAL(DP) :: m_grad_nrm(2), s_grad_nrm(2)
        REAL(DP) :: a, b, c, gpr
        INTEGER :: I, L

        m_grad_nrm=R_ZERO
        s_grad_nrm=R_ZERO
        c=R_ZERO
        gpr=R_ZERO
        L=inv_problem%m_data%L
        DO I=1, L
            a=inv_problem%stab_grad(I)*inv_problem%lambda
            b=inv_problem%grad(I)-a
            s_grad_nrm(1)=MAX(s_grad_nrm(1), ABS(a))
            s_grad_nrm(2)=s_grad_nrm(2)+a**2
            m_grad_nrm(1)=MAX(m_grad_nrm(1), ABS(b))
            m_grad_nrm(2)=m_grad_nrm(2)+b**2
            gpr=gpr+b*inv_problem%grad(I)
            c=c+inv_problem%grad(I)**2
        ENDDO 

        s_grad_nrm(2)=SQRT(s_grad_nrm(2))
        m_grad_nrm(2)=SQRT(m_grad_nrm(2))
        c=SQRT(c)
        gpr=gpr/m_grad_nrm(2)/c
        gpr=ACOS(gpr)/PI*180.0_DP
     
        CALL PRINT_FORMATTED_INFO_LINE(K, "Responses' misfit", SQRT(inv_problem%resp_misfit2))
        CALL PRINT_FORMATTED_INFO_LINE(K, "Responses' max misfit", inv_problem%max_wdiff)
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Misfit gradient max', m_grad_nrm(1) )
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Misfit gradient L2 norm', m_grad_nrm(2) )

        CALL PRINT_FORMATTED_INFO_LINE(K, 'Stabilizer value',  inv_problem%stab_val)
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Stabilizer gradient max', s_grad_nrm(1))
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Stabilizer gradient L2 norm', s_grad_nrm(2))

        CALL PRINT_FORMATTED_INFO_LINE(K, '||Stab gradient||/Stab value', s_grad_nrm(2)/inv_problem%stab_val)
        CALL PRINT_FORMATTED_INFO_LINE(K, '||Total gradient||/||Misfit gradient||', c/m_grad_nrm(2))
        CALL PRINT_FORMATTED_INFO_LINE(K, "Angle between  total and misfit's gradient", gpr)
    ENDSUBROUTINE

    SUBROUTINE PRINT_MINMAX_SIGMA(K, inv_problem)
        INTEGER, INTENT(IN) :: K
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem

        CALL PRINT_FORMATTED_INFO_LINE(K, 'Min sigma', &
           inv_problem%m_data%sigma_min_max(1))
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Max sigma', &
           inv_problem%m_data%sigma_min_max(2))
    ENDSUBROUTINE

    SUBROUTINE PRINT_FORMATTED_INFO_LINE(K, label, val)
        INTEGER, INTENT(IN) :: K
        CHARACTER(len=*), INTENT(IN) :: label
        REAL(DP), INTENT(IN) :: val
        CHARACTER(len=256) :: msg
        CHARACTER(len=*), PARAMETER :: INFO_FMT='(A, 1X, I4, 1X, A45, 1X, ES12.5E3)'
        CHARACTER(len=45) :: str
        str=TRIM(label)//':'
        WRITE(msg, INFO_FMT) 'FWD RUN:', K, str, val
        CALL LOGGER(msg)
    ENDSUBROUTINE

    SUBROUTINE SAVE_STATIONS_LST(inv_problem, all_st)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem
        INTEGER, INTENT(IN) :: all_st(:)
        INTEGER :: U
        CHARACTER(len=:), ALLOCATABLE :: fname
        IF (inv_problem%mpi%master) THEN
            ALLOCATE(CHARACTER(len=LEN(STATIONS_IND_FILE)):: fname)
            fname=STATIONS_IND_FILE
            CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR, fname)
            U=OPEN_FOR_WRITE(fname)
            WRITE(U, '(I8)') all_st
            CLOSE(U)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE LOAD_INITIAL_MODELS_NIE(mpi, fwd_problem, m_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FORWARD_PROBLEM), INTENT(INOUT) :: fwd_problem
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_out
        TYPE(NESTED_MODEL_DATA_TYPE) :: m_tree
        IF (.NOT. ASSOCIATED( fwd_problem%NIE_runs)) RETURN 
        CALL PREPARE_INITIAL_MODELS_NIE_REC(fwd_problem%run_data, mpi, &
            fwd_problem%NIE_runs, m_tree)
        CALL PREPARE_INITIAL_MODELS_NIE(fwd_problem%run_data, &
            fwd_problem%NIE_runs, m_tree, m_out)

    ENDSUBROUTINE

   RECURSIVE SUBROUTINE PREPARE_INITIAL_MODELS_NIE_REC(run_data, mpi, NIE_runs, m_tree)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(INOUT) :: m_tree
        INTEGER :: I
        INTEGER(kind=c_int8_t), POINTER :: ptr(:)
        INTEGER(HID_T) :: file_id
        TYPE(MPI_STATE_TYPE) :: mpi_self
        REAL(DP), ALLOCATABLE :: D(:,:,:)
        REAL(DP), ALLOCATABLE :: m0(:)
        CALL OPEN_FILE_BY_IMAGE_RD_MPI(run_data%inv_input%initial_model_file, mpi, file_id, ptr)
        CALL LOAD_MODEL_DATA(file_id, mpi_self, m_tree%m_data, D, m0)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
        DEALLOCATE(ptr)
        CALL SET_NEG_VAL_TO_MASK_FIX(SIZE(m_tree%m_data%Mask), m_tree%m_data%Mask)
        IF (ASSOCIATED(NIE_runs)) THEN
            ALLOCATE(m_tree%nested(SIZE(NIE_runs)))
            DO I=1, SIZE(NIE_runs)
                CALL PREPARE_INITIAL_MODELS_NIE_REC(NIE_runs(I)%run_data, mpi, &
                    NIE_runs(I)%NIE_runs, m_tree%nested(I))
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_LBFGS_TO_DISK_INV( dlbfgs )
        TYPE(LBFGS_DATA_TYPE ), INTENT(IN):: dlbfgs
        SELECTTYPE (p=>dlbfgs%A)
        TYPE IS (INVERSE_PROBLEM)
            CALL SAVE_DLBFGS_STATE(dlbfgs, p%mpi,&
                p%fwd_problem%run_data%inv_input%lbfgs_state_out)
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE STORE_LBFGS_TO_DISK_INV2(p )
        CLASS(*), POINTER, INTENT(IN) :: p
        SELECTTYPE (p)
        TYPE IS (OPT_FUNC_DATA)
            CALL SAVE_DLBFGS_STATE(p%dlbfgs, p%inv_problem%mpi,&
                p%inv_problem%fwd_problem%run_data%inv_input%lbfgs_state_out)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE STORE_IE_SOLUTIONS_TO_DISK(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I, Ns
        CHARACTER(len=:), ALLOCATABLE :: fname
        CHARACTER(len=dname_len) :: dname
        INTEGER(HID_T) :: file_id
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                fwd_fields=>inv_problem%fwd_problem%res_fields%fields, &
                adj_fields=>inv_problem%adjoint_fields%fields)
            Ns=SIZE(fwd_fields)
            ALLOCATE(CHARACTER(len=LEN(inv_problem%fwd_problem%run_data%inv_input%ie_sol_out)) :: fname)
            fname=inv_problem%fwd_problem%run_data%inv_input%ie_sol_out
            CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                fname )
           
            CALL OPEN_OR_CREATE_FILE_RW(fname, file_id, mpi)
            DO I=1, Ns
                IF (fwd_fields(I)%SPHERICAL) THEN
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    CALL WRITE_ARRAY(fwd_fields(I)%E_sol_sph, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    CALL WRITE_ARRAY(adj_fields(I)%E_sol_sph, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ELSE
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    CALL WRITE_ARRAY(fwd_fields(I)%E_sol_cart, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    CALL WRITE_ARRAY(adj_fields(I)%E_sol_cart, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ENDIF
            ENDDO

            CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
        END ASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE STORE_FWD_IE_SOLUTIONS(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I, Ns
        CHARACTER(len=:), ALLOCATABLE :: fname
        CHARACTER(len=dname_len) :: dname
        INTEGER(HID_T) :: file_id
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                fwd_fields=>inv_problem%fwd_problem%res_fields%fields)
            Ns=SIZE(fwd_fields)
            ALLOCATE(CHARACTER(len=LEN(inv_problem%fwd_problem%run_data%inv_input%ie_sol_out)) :: fname)
            fname=inv_problem%fwd_problem%run_data%inv_input%ie_sol_out
            CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                fname )
           
            CALL OPEN_OR_CREATE_FILE_RW(fname, file_id, mpi)
            DO I=1, Ns
                IF (fwd_fields(I)%SPHERICAL) THEN
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    CALL WRITE_ARRAY(fwd_fields(I)%E_sol_sph, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ELSE
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    CALL WRITE_ARRAY(fwd_fields(I)%E_sol_cart, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ENDIF
            ENDDO

            CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
        END ASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE STORE_ADJ_IE_SOLUTIONS(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I, Ns
        CHARACTER(len=:), ALLOCATABLE :: fname
        CHARACTER(len=dname_len) :: dname
        INTEGER(HID_T) :: file_id
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                fwd_fields=>inv_problem%fwd_problem%res_fields%fields, &
                adj_fields=>inv_problem%adjoint_fields%fields)
            Ns=SIZE(fwd_fields)
            ALLOCATE(CHARACTER(len=LEN(inv_problem%fwd_problem%run_data%inv_input%ie_sol_out)) :: fname)
            fname=inv_problem%fwd_problem%run_data%inv_input%ie_sol_out
            CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                fname )
           
            CALL OPEN_OR_CREATE_FILE_RW(fname, file_id, mpi)
            DO I=1, Ns
                IF (fwd_fields(I)%SPHERICAL) THEN
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    CALL WRITE_ARRAY(adj_fields(I)%E_sol_sph, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ELSE
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    CALL WRITE_ARRAY(adj_fields(I)%E_sol_cart, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ENDIF
            ENDDO

            CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE LOAD_IE_SOLUTIONS_FROM_DISK(f_in, inv_problem)
        CHARACTER(len=*), INTENT(IN) :: f_in
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I, Ns
        CHARACTER(len=:), ALLOCATABLE :: fname
        CHARACTER(len=dname_len) :: dname
        CHARACTER(len=dname_len+3) :: chk_dname
        INTEGER(HID_T) :: file_id

        Ns=SIZE(inv_problem%fwd_problem%run_data%Sources)

        IF (.NOT. ALLOCATED(inv_problem%fwd_problem%res_fields%fields)) THEN
            ALLOCATE(inv_problem%fwd_problem%res_fields%fields(Ns))
            inv_problem%fwd_problem%res_fields%fields(:)%SPHERICAL=&
                inv_problem%fwd_problem%run_data%solver%SPHERICAL
        ENDIF

        IF (.NOT. ALLOCATED(inv_problem%adjoint_fields%fields)) THEN
            ALLOCATE(inv_problem%adjoint_fields%fields(Ns))
            inv_problem%adjoint_fields%fields(:)%SPHERICAL=&
                inv_problem%fwd_problem%run_data%solver%SPHERICAL
        ENDIF

        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                fwd_fields=>inv_problem%fwd_problem%res_fields%fields, &
                adj_fields=>inv_problem%adjoint_fields%fields)

            ALLOCATE(CHARACTER(len=LEN(f_in)) :: fname)
            fname=f_in
            CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%INPUT_DIR,&
                fname )
            CALL OPEN_FILE_RD(fname, file_id, mpi)

            DO I=1, Ns
                IF (fwd_fields(I)%SPHERICAL) THEN
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    chk_dname=Re_prefix//TRIM(ADJUSTL(dname))
                    CALL ALLOCATE_FIELD_FOR_DOMAIN(inv_problem%fwd_problem%run_data%SPH_Anomaly, &
                        fwd_fields(I)%E_sol_sph)
                    IF (OBJECT_EXISTS(file_id, chk_dname, mpi)) THEN
                        CALL READ_ARRAY(file_id, dname, mpi, fwd_fields(I)%E_sol_sph)
                    ELSE
                        fwd_fields(I)%E_sol_sph=C_ZERO
                    ENDIF
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    chk_dname=Re_prefix//TRIM(ADJUSTL(dname))
                    CALL ALLOCATE_FIELD_FOR_DOMAIN(inv_problem%fwd_problem%run_data%SPH_Anomaly, &
                        adj_fields(I)%E_sol_sph)
                    IF (OBJECT_EXISTS(file_id, chk_dname, mpi)) THEN
                        CALL READ_ARRAY(file_id, dname, mpi, adj_fields(I)%E_sol_sph)
                    ELSE
                        adj_fields(I)%E_sol_sph=C_ZERO
                    ENDIF
                ELSE
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    chk_dname=Re_prefix//TRIM(ADJUSTL(dname))
                    CALL ALLOCATE_FIELD_FOR_DOMAIN(inv_problem%fwd_problem%run_data%CART_Anomaly, &
                        fwd_fields(I)%E_sol_cart)
                    IF (OBJECT_EXISTS(file_id, chk_dname, mpi)) THEN
                        CALL READ_ARRAY(file_id, dname, mpi, fwd_fields(I)%E_sol_cart)
                    ELSE
                        fwd_fields(I)%E_sol_cart=C_ZERO
                    ENDIF
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    chk_dname=Re_prefix//TRIM(ADJUSTL(dname))
                    CALL ALLOCATE_FIELD_FOR_DOMAIN(inv_problem%fwd_problem%run_data%CART_Anomaly, &
                        adj_fields(I)%E_sol_cart)
                    IF (OBJECT_EXISTS(file_id, chk_dname, mpi)) THEN
                        CALL READ_ARRAY(file_id, dname, mpi, adj_fields(I)%E_sol_cart)
                    ELSE
                        adj_fields(I)%E_sol_cart=C_ZERO
                    ENDIF
                ENDIF
            ENDDO

            CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
        END ASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE PREPARE_MATRICES_TO_FREQ_INTERP( inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), ALLOCATABLE :: C(:, :, :), MI(:, :)
        REAL(DP), ALLOCATABLE  :: log_f(:)
        INTEGER :: Nf, I, Nf2, Ist
        INTEGER :: Np, Jf2,   I0
        REAL(DP) :: lf0, q
        IF (.NOT. ALLOCATED(inv_problem%fwd_problem%run_data%inv_input % freqs))  THEN
            IF (  ALLOCATED(inv_problem%Stations))  THEN
                DO Ist=1, SIZE(inv_problem%Stations)
                    inv_problem%Stations(Ist)%EH_tot=>NULL()
                    inv_problem%Stations(Ist)%EH_mod=>NULL()
                ENDDO
            ENDIF
            RETURN
        ENDIF

        IF (  ALLOCATED(inv_problem%Stations))  THEN
            Nf=SIZE(inv_problem%fwd_problem%run_data%inv_input % freqs)
            ALLOCATE(log_f(Nf))
            log_f=LOG(inv_problem%fwd_problem%run_data%inv_input%freqs)    
            ALLOCATE(C(Nf-1, 0:3, Nf))
            ALLOCATE(MI( Nf, Nf))
            MI=R_ZERO
            DO I=1, Nf
                MI(I, I)=R_ONE
            ENDDO
            CALL GET_SPLINE_COEFFS(log_f, MI, Nf-1, C)
            DO Ist=1, SIZE(inv_problem%Stations)
                IF ( .NOT.  ALLOCATED( inv_problem%Stations(Ist)%modelled_data)) CYCLE
                Nf2=SIZE(inv_problem%Stations(Ist)%modelled_data)
                Np=SIZE(inv_problem%Stations(Ist)%modelled_data(1)%I_src)
                ALLOCATE(inv_problem%stations(Ist)%M_interp_freq(Nf, Nf2))
                DO Jf2=1, Nf2
                    lf0=LOG(inv_problem%Stations(Ist)%modelled_data(Jf2)%freq)
                    IF (lf0<log_f(1) .OR. lf0>log_f(Nf)) THEN
                        CALL PRINTF_ERR ('Frequency is  out of the interpoaltaion range:', &
                            inv_problem%Stations(Ist)%modelled_data(Jf2)%freq)
                        CALL FINALIZE_GEMMIE()
                        STOP 4                            
                    ENDIF
                    I0 = BINARY_SEARCH(lf0, log_f, 0)
                    DO I=1, Nf
                        q=POLY_3(lf0, log_f(I0:I0+1), C(I0,:, I))
                        inv_problem%stations(Ist)%M_interp_freq(I, Jf2)= CMPLX(q, KIND=DP)
                    ENDDO
                    inv_problem%stations(Ist)%modelled_data(Jf2)%I_src(1)=2*Jf2-1
                    inv_problem%stations(Ist)%modelled_data(Jf2)%I_src(2)=2*Jf2
                ENDDO
                ALLOCATE(inv_problem%Stations(Ist)%EH_tot(E_X:H_Z, Np*Nf2))
                ALLOCATE(inv_problem%Stations(Ist)%EH_mod(E_X:H_Z, Np*Nf))
            ENDDO
        ENDIF
        CALL RESET_SOURCES(inv_problem%fwd_problem%run_data, &
            inv_problem%fwd_problem%run_data%inv_input%freqs)
        CALL  SET_OP_BY_FREQS(inv_problem%fwd_problem%run_data)      
       
    ENDSUBROUTINE

ENDMODULE
