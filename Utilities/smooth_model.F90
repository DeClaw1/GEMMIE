PROGRAM SMOOTH_MODEL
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
    CHARACTER(len=*), PARAMETER :: flag_input_num="--input-num"
    CHARACTER(len=*), PARAMETER :: flag_output="--output"
    CHARACTER(len=*), PARAMETER :: flag_N="--N-dist"
    CHARACTER(len=*), PARAMETER :: flag_Nv="--N-vert"
    CHARACTER(len=*), PARAMETER :: flag_sg_max="--sigma-max"
    CHARACTER(len=*), PARAMETER :: flag_sg_min="--sigma-min"
    CHARACTER(len=*), PARAMETER :: flag_r_max="--max-r-obs"
    CHARACTER(len=*), PARAMETER :: flag_r_max2="--max-r-obs-hor"

    TYPE INPUT_PARAMS_TYPE
        CHARACTER(len=:), ALLOCATABLE :: model_file, f_out
        CHARACTER(len=:), ALLOCATABLE :: f_in
        INTEGER :: N=-1
        INTEGER :: N_xy=-1
        INTEGER :: N_z=-1
        REAL(DP) :: sg_max=HUGE(R_ONE), sg_min=-R_ONE
        REAL(DP) ::r_2_obs=HUGE(R_ONE)/4.0_DP
        REAL(DP) ::r_2_obs_hor=HUGE(R_ONE)/4.0_DP
        LOGICAL :: sm_oc=.FALSE.
    ENDTYPE

    TYPE (RUN_INPUT) :: run_data

    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi

    REAL(DP), ALLOCATABLE :: coords(:,:)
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

    CALL GET_COORDS_FOR_ALL_STATIONS(run_data%inv_input%obs_responses, coords)
    CALL SMOOTH_AND_STORE_SIGMA(run_data, mpi, inpt_prms, coords)
    CALL FINALIZE_WORK_WITH_HDF5()

    CALL LOGGER("MAALI")
CONTAINS


    SUBROUTINE SMOOTH_AND_STORE_SIGMA(run_data,  mpi, prms, coords)
        TYPE (RUN_INPUT) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(INPUT_PARAMS_TYPE), INTENT(IN) :: prms
        REAL(DP), INTENT(IN) :: coords(:,:)
        REAL(DP) :: mod_info
        REAL(DP), ALLOCATABLE :: m_val(:)
        REAL(DP), ALLOCATABLE :: m_ref(:)
        TYPE(MODEL_DOMAIN_TYPE) :: m_data
        REAL(DP),  ALLOCATABLE :: D(:,:,:)
        INTEGER ::  m_type, K,L
        INTEGER :: Ix, Iy, Iz, N, KKK, KKK2
        INTEGER :: Jx, Jy, Mx1, Mx2, My1, My2, Mz1, Mz2, Jz
        REAL(DP), ALLOCATABLE :: siga(:,:,:)
        REAL(DP), ALLOCATABLE :: sig_tmp(:)
        REAL(DP), ALLOCATABLE :: sig_u(:)
        REAL(DP), ALLOCATABLE :: sig_l(:)
        REAL(DP) :: sg
        LOGICAL :: do_sm
        REAL(DP), PARAMETER :: LOG_U_TH=LOG(1.0_DP)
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
            CALL PRINTF_LOG('MAX R to obs: ', prms%r_2_obs)
            IF (m_type>=M_AS_LOG_SIGMA) THEN
                CALL M_2_M_DATA(m_val, m_type, m_data)
            ELSE
                CALL LOGGER("Let's hope that $m$ from "//inpt_prms%f_in//&
                    " are consitent with initial model from "//run_data%inv_input%initial_model_file)
                m_data%m=m_val
            ENDIF

            CALL UPDATE_SIGMA(m_data)



            N=(2*Mxy+1)**2*(2*Mz+1)
            ALLOCATE(sig_tmp(N))
            ALLOCATE(siga(Nz, Nx, Ny))


            m_data%siga=LOG(m_data%siga)
            ALLOCATE(sig_u(SIZE(m_data%u_bnd)))
            ALLOCATE(sig_l(SIZE(m_data%l_bnd)))
            IF (m_data%sigma2m/=M_AS_LOG_SIGMA) THEN
                sig_u=LOG(m_data%u_bnd)
                sig_l=LOG(m_data%l_bnd)
            ELSE
                sig_u=m_data%u_bnd
                sig_l=m_data%l_bnd
            ENDIF
            KKK=0
            KKK2=0
            DO Iy=1, Ny
                My1=MAX(1, Iy-Mxy)
                My2=MIN(Ny, Iy+Mxy)
                DO Ix=1, Nx
                    Mx1=MAX(1, Ix-Mxy)
                    Mx2=MIN(Nx, Ix+Mxy)
                    DO Iz=1, Nz
                        Mz1=MAX(1, Iz-Mz)
                        Mz2=MIN(Nz, Iz+Mz)
                        L=m_data%mask(Iz, Ix, Iy)
                        K=0
                        do_sm= DIST_TO_OBS(run_data%CART_Anomaly, coords,  Ix, Iy) <prms%r_2_obs_hor
                        do_sm=do_sm .OR. DIST_TO_OBS(run_data%CART_Anomaly, coords,  Ix, Iy) <prms%r_2_obs_hor
                        do_sm =do_sm .AND. L >0 
                        IF ( do_sm ) THEN
                            KKK=KKK+1
                            DO Jy= My1, My2
                                DO Jx=Mx1, Mx2
                                    DO Jz=Mz1, Mz2
                                        IF (USE_FOR_SMOOTH(Jz, Jx, Jy, m_data, prms%r_2_obs_hor, &
                                            run_data%CART_Anomaly, coords)) THEN
                                            IF (m_data%siga(Jz, Jx, Jy)<=sig_u(L) .AND. m_data%siga(Jz, Jx, Jy)>=sig_l(L)) THEN
                                                K=K+1
                                                sig_tmp(K)=m_data%siga(Jz, Jx, Jy)
                                            ENDIF
                                        ENDIF
                                    ENDDO
                                ENDDO
                            ENDDO 
                            IF (K>0) THEN
                                CALL SORT_ARRAY(sig_tmp(1:K))
                                K=MAX(1, K/2)
                                siga(Iz, Ix, Iy)=sig_tmp(K)
                                KKK2=KKK2+1
                          !      PRINT*, KKK, KKK2,  exp(m_data%siga(Iz, Ix, Iy)), exp(siga(Iz, Ix, Iy)), K, Ix, Iy
                            ELSE
                                siga(Iz, Ix, Iy)=m_data%siga(Iz, Ix, Iy)
                            ENDIF
                        ELSEIF (L< 0 .AND. prms%sm_oc) THEN
                            DO Jy= My1, My2
                                DO Jx=Mx1, Mx2
                                    Jz=Iz
                                    IF (USE_FOR_SMOOTH(Jz, Jx, Jy, m_data, prms%r_2_obs, run_data%CART_Anomaly, coords)) THEN
                                        IF (m_data%siga(Jz, Jx, Jy)<=LOG_U_TH) THEN
                                            K=K+1
                                            sig_tmp(K)=m_data%siga(Iz, Jx, Jy)
                                        ENDIF
                                    ENDIF
                                ENDDO
                            ENDDO
                            IF (K>0) THEN
                                CALL SORT_ARRAY(sig_tmp(1:K))
                                K=MAX(1, K/2)
                                siga(Iz, Ix, Iy)=sig_tmp(K)
                            ELSE
                                siga(Iz, Ix, Iy)=m_data%siga(Iz, Ix, Iy)
                            ENDIF
                        ELSE
                             siga(Iz, Ix, Iy)=m_data%siga(Iz, Ix, Iy)
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
            PRINT*, KKK, KKK2
            DO Iy=1, Ny
                DO Ix=1, Nx
                    DO Iz=1, Nz
                        sg=EXP(siga(Iz, Ix, Iy))
                        sg=MIN(sg, prms%sg_max )
                        siga(Iz, Ix, Iy)=MAX(sg, prms%sg_min )
                    ENDDO
                ENDDO
            ENDDO
            CALL SAVE_CONDUCTIVITY_DATA(prms%f_out, siga, mpi)
        ENDASSOCIATE
    ENDSUBROUTINE


    FUNCTION USE_FOR_SMOOTH(Jz, Jx, Jy, m_data, r_th, domain, coords) RESULT(RES)
        INTEGER, INTENT(IN) :: Jz, Jx, Jy
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: r_th
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: domain
        REAL(DP), INTENT(IN) :: coords(:,:)
        LOGICAL :: RES

        RES=m_data%mask(Jz, Jx, Jy)>0
        IF (r_th>R_ZERO) THEN
            RES=RES .AND.  DIST_TO_OBS(domain, coords,  Jx, Jy, Jz) <r_th
            RES= RES .AND. m_data%mask(1, Jx, Jy)>0
        ENDIF
    ENDFUNCTION


    SUBROUTINE BLEND_WITH_OLD(siga_old, siga_new, anomaly, coords)
        REAL(DP), INTENT(IN) :: siga_old(:,:,:)
        REAL(DP), INTENT(INOUT) :: siga_new(:,:,:)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        REAL(DP), INTENT(IN) :: coords(:,:)
        INTEGER ::  Ix, Iy
        REAL(DP), ALLOCATABLE :: W(:,:)

        ALLOCATE(W(anomaly%Nx, anomaly%Ny))
        DO Ix=1, anomaly%Nx
            DO Iy=1, anomaly%Ny
                CALL WEIGHTED_INV_DISTANCES_2D(anomaly, coords,  Ix, Iy, W(Ix, Iy), 5.0_DP)
            ENDDO
        ENDDO
        DO Ix=1, anomaly%Nx
            DO Iy=1, anomaly%Ny
               siga_new(:,Ix, Iy)=siga_new(:, Ix, Iy)*W(Ix, Iy)+siga_old(:,Ix, Iy)*(R_ONE-W(Ix, Iy)) 
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    FUNCTION DIST_TO_OBS(anomaly, coords,  Ix, Iy, Iz) RESULT(RES)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        REAL(DP), INTENT(IN) :: coords(:,:)
        INTEGER, INTENT(IN) ::  Ix, Iy
        INTEGER, INTENT(IN), OPTIONAL  :: Iz
        REAL(DP) :: RES
        INTEGER ::  Ir
        REAL(DP) :: x0, y0, z0
        REAL(DP) :: r2, s
        

        y0=-anomaly%Y_origin+(Iy+R_HALF)*anomaly%dy
        x0=-anomaly%X_origin+(Ix+R_HALF)*anomaly%dx
        IF (PRESENT(Iz)) THEN
            z0=SUM(anomaly%z(Iz-1:Iz))/R_TWO
        ELSE
            z0=R_ZERO
        ENDIF
        s=HUGE(r2)
        DO Ir=1, SIZE(coords,2)
            r2=  (x0-coords(1, Ir))**2&
                +(y0-coords(2, Ir))**2 +z0**2
            s=MIN(s,r2) 
        ENDDO
        RES=SQRT(s)
    ENDFUNCTION

    SUBROUTINE WEIGHTED_INV_DISTANCES_2D(anomaly, coords,  Ix, Iy, W, pow)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        REAL(DP), INTENT(IN) :: coords(:,:)
        INTEGER, INTENT(IN) ::  Ix, Iy
        REAL(DP), INTENT(IN), OPTIONAL :: pow
        REAL(DP), INTENT(OUT) :: W
        INTEGER ::  Ir
        REAL(DP) :: x0, y0
        REAL(DP) :: r2, s, pp
        INTEGER, PARAMETER :: D_POW=3
        REAL(DP), PARAMETER :: R_LIM=50e3_DP
        
        pp=D_POW

        IF (PRESENT(pow)) pp=pow

        y0=-anomaly%Y_origin+(Iy+R_HALF)*anomaly%dy
        x0=-anomaly%X_origin+(Ix+R_HALF)*anomaly%dx
        s=HUGE(r2)
        DO Ir=1, SIZE(coords,2)
            r2=  (x0-coords(1, Ir))**2&
                +(y0-coords(2, Ir))**2
            s=MIN(s,r2) 
        ENDDO
        s=DIST_TO_OBS(anomaly, coords,  Ix, Iy)

        s=MAX(s/R_LIM, R_ONE)
        s=s**pp
        W=R_ONE/s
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
            CASE(flag_r_max)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                READ(arg, *) input%r_2_obs
            CASE(flag_r_max2)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                READ(arg, *) input%r_2_obs_hor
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
