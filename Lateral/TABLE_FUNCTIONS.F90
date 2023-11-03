MODULE  TABLE_FUNCTIONS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE SERIES_ASYMPTOTICS
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE MODIFIED_FUNCTIONS_MODULE

    USE Lateral_Integration_Utilities

    USE EXPAND_GREEN_SCALARS_MODULE

    USE LEGENDRE_SPLINES_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE TIMER_MODULE
    USE CHECK_MEMORY

    USE MAPPERS_MODULE
    USE ARRAYS_UTILITIES
    IMPLICIT NONE
    PRIVATE


    INTEGER,           PARAMETER::STEP_POW=64 !IT IS SAFER  NOT TO INCREASE!!!
    REAL(DP),   PARAMETER::GEOM_STEP=R_TWO**(R_ONE/STEP_POW)

    REAL(DP),  PARAMETER::LOG_GEOM_STEP=LOG(R_TWO)/STEP_POW

    REAL(DP), PARAMETER ::SCALE_B0=R_ONE-R_TWO**(-7)
    REAL(DP), PARAMETER :: D_GAMMA_SCALE=1.25_DP
    REAL(DP), PARAMETER :: MIN_SCALARS_DIST=SIN(PI/36.0_DP)

    REAL(DP), PUBLIC, PROTECTED :: DD=0

    REAL(DP), PARAMETER :: CHANGE_FOR_IE_RR=1!SIN(PI/180/2)**2!1e-8_DP
    REAL(DP), PARAMETER :: IE_RR2_STAB_WEIGTH=0!1d10!R_ONE/ACCURACY!1e15_DP

    INTEGER, PARAMETER :: MAX_ORDER_Y0=3
    INTEGER, PARAMETER :: MAX_ORDER_F01=3

    INTEGER, PUBLIC, PARAMETER :: MAX_ORDER_F0=ABS(MAX_ORDER_F01)

    INTEGER, PARAMETER, PUBLIC :: CALC_FUNC=1
    INTEGER, PARAMETER, PUBLIC :: CALC_DERIV_1=2
    INTEGER, PARAMETER, PUBLIC :: CALC_DERIV_2=3

    INTEGER, PARAMETER :: FUNC=CALC_FUNC
    INTEGER, PARAMETER :: DERIV_1=CALC_DERIV_1
    INTEGER, PARAMETER :: DERIV_2=CALC_DERIV_2

    INTEGER, PUBLIC, PARAMETER :: N_Q_SWITCH=5

    TYPE(TIMER_COUNTER) , PUBLIC :: T_FUNC(3)

    TYPE TABLE_FUNCTION
        INTEGER:: Nrr=-1
!        INTEGER, ALLOCATABLE :: ASYMP_TYPE(:)
        COMPLEX(DP), ALLOCATABLE  :: CORR_MULT(:,:) 
        COMPLEX(DP), ALLOCATABLE  :: F_func_der(:,:,:,:) 
!        COMPLEX(DP), ALLOCATABLE  :: F_func_der_leg(:,:,:,:) 
!        COMPLEX(DP), ALLOCATABLE  :: F_antid(:,:,:,:) 
    ENDTYPE

    TYPE GREEN_SCALARS_TABLE_TYPE
        TYPE(TABLE_STRUCTURE) :: TABLE
        TYPE(TABLE_FUNCTION), ALLOCATABLE :: TF(:) !
        INTEGER  :: TENSOR_TYPE=IE_KERNEL
        REAL(DP), ALLOCATABLE :: Q_SWITCHES(:)
        INTEGER, ALLOCATABLE :: Q_NNodes(:)
    ENDTYPE

    INTERFACE GET_POSITION_LOG_DIST
        MODULE PROCEDURE GET_POSITION_LOG_DIST_SINGLE
        MODULE PROCEDURE GET_POSITION_LOG_DIST_MANY
    ENDINTERFACE
    INTERFACE GET_INTERVAL
        MODULE PROCEDURE GET_SINGLE_INTERVAL
        MODULE PROCEDURE GET_MANY_INTERVALS
    ENDINTERFACE

    INTERFACE PREPARE_GREENS_SCALARS_TABLES
        MODULE PROCEDURE PREPARE_GREENS_SCALARS_TABLES_FOR_KERNEL
        MODULE PROCEDURE PREPARE_GREENS_SCALARS_TABLES_FOR_FUNCTION
    ENDINTERFACE


    PUBLIC :: TABLE_STRUCTURE, GREEN_SCALARS_TABLE_TYPE, TABLE_FUNCTION
    PUBLIC :: PREPARE_GREENS_SCALARS_TABLES
    PUBLIC :: CREATE_SYMM_TABLE_STRUCTURE
    PUBLIC :: CREATE_TABLE_STRUCTURE_FOR_FUNCTION


    PUBLIC :: SERIES_TO_TABLE_FUNC, SERIES_TO_TABLE_FUNC_BY_PARTS
    PUBLIC :: SERIES_TO_TABLE_FUNC_SERIAL
    PUBLIC ::CALCULATE_FUNC_BY_TABLE
    PUBLIC ::CALCULATE_DERIV_1_BY_TABLE
    PUBLIC ::CALCULATE_DERIV_12_BY_TABLE

    PUBLIC :: CALCULATE_BY_TABLE_IND2

    PUBLIC :: MAP_TO_SCALARS_GRID, MAP_FROM_SCALARS_GRID
    PUBLIC :: GET_ANGLE_SIN_HALF

    PUBLIC :: DUMP_SCALAR, DUMP_SCALAR_BIN
    PUBLIC :: GET_INTERVAL
    PUBLIC :: SET_MAX_CHUNK_SIZE

    PUBLIC :: SET_QS_BY_LAT_CMPS
    PUBLIC :: TEST_SERIES
    PUBLIC :: TENSOR_COMPONENT_SERIES, ALLOCATE_SERIES, ALLOCATE_SERIES2
    PUBLIC :: DEALLOCATE_SERIES
#ifdef TRUNCATED_SERIES
#define use_pow2
!#define use_pow1
#endif

!#define use_pow1
!#define check_dist

CONTAINS

    SUBROUTINE PREPARE_GREENS_SCALARS_TABLES_FOR_KERNEL(GRID, s,  Ng_theta, Ng_phi, g_pow, mpi,  GR_TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP),INTENT(IN)::s
        INTEGER, INTENT(IN) :: Ng_phi, Ng_theta, g_pow
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(OUT) :: GR_TABLE

        CALL CREATE_TABLE_STRUCTURE_FOR_KERNEL(GRID,s,  Ng_theta, Ng_phi, &
            g_pow,  mpi, GR_TABLE%TABLE)

    ENDSUBROUTINE

    SUBROUTINE CREATE_TABLE_STRUCTURE_FOR_KERNEL(GRID,s,  Ng_theta, Ng_phi, g_pow, mpi, TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP), INTENT(IN)::s
        INTEGER,  INTENT(IN) ::  Ng_phi, Ng_theta, g_pow 
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(TABLE_STRUCTURE), INTENT(OUT)  :: TABLE
        REAL(DP) :: tmp 
        
        IF (ALLOCATED(TABLE%dist)) DEALLOCATE(TABLE%dist)


        TABLE%min_y0=GET_FIRST_NODE(s, GRID, Ng_theta, Ng_phi) 

        CALL PRINTF_LOG("Min angle dist: ", TABLE%min_y0)
        TABLE%g=R_TWO**(R_ONE/g_pow)

        TABLE%lg=LOG(TABLE%g)

        CALL PREPARE_DISTRIBUTED_MAPPER(GRID, TABLE, mpi)

        tmp=0

        TABLE%max_x=MIN(TABLE%max_x+TABLE%min_step_y1*R_TWO, R_ONE)
        TABLE%max_x=MAX(TABLE%max_x, MIN_SCALARS_DIST)
        
        CALL CREATE_INTERVALS( TABLE)


        TABLE%N_kind_1=GET_INTERVAL(SIN(TABLE%max_cell_diam/4.0_DP), TABLE)


        CALL LOGGER("******************* TABLE PARAMETERS ************");
        CALL PRINTF_LOG("GEOMETRICAL STEP AT NUMERICAL PART:          ", TABLE%g)
        CALL PRINTF_LOG("POLYNOMIAL ORDER AT NUMERICAL PART:          ", MAX_ORDER_F0 )
        CALL PRINTF_LOG("NUMBER OF INTERVALS AT NUMERICAL PART:       ", TABLE%Ny)
        

!        TABLE%N=N
        TABLE%N_int0=GET_SUB_ARRAY_INDEXES(TABLE%Ny,&
            mpi%me, mpi%comm_size)-1




    ENDSUBROUTINE

    SUBROUTINE CREATE_SYMM_TABLE_STRUCTURE(s,   g_pow, TABLE, mpi)
        REAL(DP), INTENT(IN)::s
        INTEGER,  INTENT(IN) ::   g_pow 
        TYPE(MPI_STATE_TYPE), OPTIONAL,  INTENT(IN) :: mpi
        TYPE(TABLE_STRUCTURE), INTENT(OUT)  :: TABLE
        REAL(DP), PARAMETER :: MIN_Y0=1e-8_DP 
        IF (ALLOCATED(TABLE%dist)) DEALLOCATE(TABLE%dist)
        
        TABLE%min_y0=MIN(MIN_Y0, s)
        CALL PRINTF_LOG("Min angle dist: ", TABLE%min_y0)
        TABLE%g=R_TWO**(R_ONE/g_pow)

        TABLE%lg=LOG(TABLE%g)
        TABLE%max_x=R_ONE
        
        CALL CREATE_INTERVALS_SYMM( TABLE)

        TABLE%N_kind_1=0

        CALL LOGGER("******************* TABLE PARAMETERS ************");
        CALL PRINTF_LOG("GEOMETRICAL STEP AT NUMERICAL PART:          ", TABLE%g)
        CALL PRINTF_LOG("POLYNOMIAL ORDER AT NUMERICAL PART:          ", MAX_ORDER_F0 )
        CALL PRINTF_LOG("NUMBER OF INTERVALS AT NUMERICAL PART:       ", TABLE%Ny)
       
        IF (PRESENT(mpi)) THEN 
            TABLE%N_int0=GET_SUB_ARRAY_INDEXES(TABLE%Ny,&
                mpi%me, mpi%comm_size)-1
        ELSE
            TABLE%N_int0=[0, TABLE%Ny-1]
        ENDIF

    ENDSUBROUTINE
    
    SUBROUTINE PREPARE_GREENS_SCALARS_TABLES_FOR_FUNCTION(s, g_pow,  GR_TABLE, mpi)
        REAL(DP),INTENT(IN)::s
        INTEGER, INTENT(IN) ::  g_pow
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(OUT) :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN), OPTIONAL :: mpi
        IF (PRESENT(mpi)) THEN
            CALL CREATE_TABLE_STRUCTURE_FOR_FUNCTION(s,   g_pow, GR_TABLE%TABLE, mpi)
        ELSE
            CALL CREATE_TABLE_STRUCTURE_FOR_FUNCTION(s,   g_pow, GR_TABLE%TABLE)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE CREATE_TABLE_STRUCTURE_FOR_FUNCTION(s,   g_pow, TABLE, mpi)
        REAL(DP), INTENT(IN)::s
        INTEGER,  INTENT(IN) ::   g_pow 
        TYPE(MPI_STATE_TYPE), OPTIONAL,  INTENT(IN) :: mpi
        TYPE(TABLE_STRUCTURE), INTENT(OUT)  :: TABLE
        REAL(DP), PARAMETER :: MIN_Y0=1e-8_DP 
        IF (ALLOCATED(TABLE%dist)) DEALLOCATE(TABLE%dist)
        
        TABLE%min_y0=MIN(MIN_Y0, s)
        CALL PRINTF_LOG("Min angle dist: ", TABLE%min_y0)
        TABLE%g=R_TWO**(R_ONE/g_pow)

        TABLE%lg=LOG(TABLE%g)
        TABLE%max_x=R_ONE
        
        CALL CREATE_INTERVALS( TABLE)

        TABLE%N_kind_1=0

        CALL LOGGER("******************* TABLE PARAMETERS ************");
        CALL PRINTF_LOG("GEOMETRICAL STEP AT NUMERICAL PART:          ", TABLE%g)
        CALL PRINTF_LOG("POLYNOMIAL ORDER AT NUMERICAL PART:          ", MAX_ORDER_F0 )
        CALL PRINTF_LOG("NUMBER OF INTERVALS AT NUMERICAL PART:       ", TABLE%Ny)
       
        IF (PRESENT(mpi)) THEN 
            TABLE%N_int0=GET_SUB_ARRAY_INDEXES(TABLE%Ny,&
                mpi%me, mpi%comm_size)-1
        ELSE
            TABLE%N_int0=[0, TABLE%Ny-1]
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE TEST_SERIES(SERIES)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
        INTEGER :: I, J
        COMPLEX(DP) :: S1, S2, S3, q
        COMPLEX(DP) :: F(SERIES(1)%Nterms)
        DO I=1, SIZE(SERIES)
            q=C_ONE
            S1=C_ZERO
            S2=C_ZERO
            F=C_ZERO
            DO J=1,SERIES(I)%Nterms
                S1=S1+SERIES(I)%S(J,1)*q*J*(J+R_ONE)/R_TWO
                F(J)=J*(J+R_ONE)/R_TWO
              !  q=-q
            ENDDO
            !q=-q
            DO J=SERIES(I)%Nterms, 1, -1
                S2=S2+SERIES(I)%S(J,1)*q*J*(J+R_ONE)/R_TWO
             !   q=-q
            ENDDO
            S3=SUM(F*SERIES(I)%S(:,1))
            PRINT*, I, S1, S2, S3
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE FIX_TINY_VALUES_AT_SERIES(SERIES, T)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(:) 
        REAL(DP), INTENT(IN) :: T
#ifdef trap_errorneous
        INTEGER:: Jfunc
        ASSOCIATE(N=>SERIES(1)%Nterms,&
                Ns=>SIZE(SERIES)&
                &)
            DO Jfunc=1, Ns
                CALL ZEROISE_IF_SMALL(T, SERIES(Jfunc)%S)
            ENDDO
        END ASSOCIATE
#endif
    ENDSUBROUTINE

    SUBROUTINE SERIES_TO_TABLE_FUNC_SERIAL( SERIES, GR_TABLE)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(:) 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE):: mpi
        CALL SERIES_TO_TABLE_FUNC( SERIES, GR_TABLE, mpi)
    ENDSUBROUTINE

    SUBROUTINE SERIES_TO_TABLE_FUNC( SERIES, GR_TABLE, mpi)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(:) 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
       
        INTEGER:: shift_Ir(SIZE(SERIES))
        INTEGER :: Nrr
        
        CALL FIX_TINY_VALUES_AT_SERIES(SERIES, SQRT(TINY(R_ONE)))
        CALL ALLOCATE_TABLE_FUNCS( SERIES,  GR_TABLE)
        
        shift_Ir=0

        Nrr=MAXVAL(SERIES(:)%Nrr)
        CALL SERIES_TO_LOCAL_POLS_LEG( SERIES, Nrr, GR_TABLE, shift_Ir)

        CALL GATHER_TABLE_FUNCS(GR_TABLE, mpi)
        CALL CHECK_MEM("NON CONTINIOUS SCALARS WERE COMPUTED", mpi)

        CALL SMOOTH_SCALARS(GR_TABLE)


        CALL FINALIZE_TABLE_FUNCS(GR_TABLE)
    ENDSUBROUTINE

    SUBROUTINE SERIES_TO_TABLE_FUNC_BY_PARTS( SERIES, GR_TABLE, mpi, Nr_chunk_max2)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(:) 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) ::Nr_chunk_max2
       
        !TYPE(TENSOR_COMPONENT_SERIES) :: SERIES_FULL(SIZE(SERIES))
        TYPE(TENSOR_COMPONENT_SERIES), ALLOCATABLE :: SERIES_FULL(:)
        INTEGER:: shift_Ir(SIZE(SERIES))
        INTEGER :: I, Nr_chunk_max, N_loc(2), Ns, Nr_max, Nrr
        INTEGER :: chunk_dim(2,SIZE(SERIES)), Ir, Jr
        REAL(DP) :: mem
        IF (mpi%comm_size==1 ) THEN
            CALL SERIES_TO_TABLE_FUNC( SERIES,  GR_TABLE, mpi)
            RETURN
        ENDIF
        
        CALL FIX_TINY_VALUES_AT_SERIES(SERIES, SQRT(TINY(R_ONE)))
        CALL ALLOCATE_TABLE_FUNCS( SERIES,  GR_TABLE)
        
        shift_Ir=0
        
        Nr_max=MAXVAL(SERIES(:)%Nrr)
        Nr_chunk_max=MAX(FLOOR(SQRT(Nr_max*R_ONE)),1)

        IF (PRESENT(Nr_chunk_max2)) Nr_chunk_max=Nr_chunk_max2
        N_loc=SERIES(1)%N_loc
        Ns=SIZE(SERIES)
        ALLOCATE(SERIES_FULL(Ns))
        mem=R_ZERO
        DO I=1, Ns
            CALL ALLOCATE_SERIES(SERIES(1)%Nterms, Nr_chunk_max, SERIES_FULL(I))
            chunk_dim(1,I)=1
            chunk_dim(2,I)=MIN(Nr_chunk_max, SERIES(I)%Nrr)
            mem=mem+SIZE(SERIES_FULL(I)%S)*R_TWO*R_SIZE_GB
        ENDDO
        CALL PRINTF_LOG("MEMORY FOR FULL SERIES: ", mem)
        CALL CHECK_MEM("ALLOCATE SERIES FULL", mpi)
        DO WHILE(ANY (chunk_dim(1,:)<=SERIES(:)%Nrr))  
            Nrr=0
            DO I=1, Ns
                DO Ir=chunk_dim(1,I), chunk_dim(2,I)
                    Jr=Ir-chunk_dim(1,I)+1
                    SERIES_FULL(I)%S(N_loc(1):N_loc(2),Jr)=&
                        SERIES(I)%S(N_loc(1):N_loc(2),Ir)
                    SERIES_FULL(I)%A_CORR(Jr)=SERIES(I)%A_CORR(Ir)
                    CALL GATHER_ARRAY(SERIES_FULL(I)%S(:,Jr), mpi)
                ENDDO
                SERIES_FULL(I)%Nrr=chunk_dim(2,I)-chunk_dim(1,I)+1
                Nrr=MAX(Nrr,SERIES_FULL(I)%Nrr)
                shift_Ir(I)=chunk_dim(1,I)-1
                chunk_dim(1,I)=chunk_dim(2,I)+1
                chunk_dim(2,I)=MIN(chunk_dim(2,I)+Nr_chunk_max, SERIES(I)%Nrr)
            ENDDO

            CALL SERIES_TO_LOCAL_POLS_LEG( SERIES_FULL, Nrr, GR_TABLE, shift_Ir)
        ENDDO  

        CALL CHECK_MEM("NON CONTINIOUS SCALARS WERE COMPUTED", mpi)
        CALL DEALLOCATE_SERIES(SERIES_FULL)
        DEALLOCATE(SERIES_FULL)
        CALL GATHER_TABLE_FUNCS(GR_TABLE, mpi)

        CALL SMOOTH_SCALARS(GR_TABLE)

        CALL FINALIZE_TABLE_FUNCS(GR_TABLE)
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_TABLE_FUNCS( SERIES,  GR_TABLE)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(:) 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER::Jfunc, Ir
        ASSOCIATE(&
                Ny=>GR_TABLE%TABLE%Ny,&
                Ns=>SIZE(SERIES)&
                &)

            IF (ALLOCATED(GR_TABLE%TF)) DEALLOCATE(GR_TABLE%TF)
            ALLOCATE(GR_TABLE%TF(Ns))
            DO Jfunc=1, Ns
                GR_TABLE%TF(Jfunc)%Nrr=SERIES(Jfunc)%Nrr

                ALLOCATE(GR_TABLE%TF(Jfunc)%F_func_der(0:MAX_ORDER_F0,&
                    GR_TABLE%TF(Jfunc)%Nrr, 0:Ny-1, FUNC:DERIV_2))

                ALLOCATE(GR_TABLE%TF(Jfunc)%CORR_MULT(&
                    2, GR_TABLE%TF(Jfunc)%Nrr))

                GR_TABLE%TF(Jfunc)%F_func_der=C_ZERO

                DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                    GR_TABLE%TF(Jfunc)%CORR_MULT(:,Ir)=SERIES(Jfunc)%A_CORR(Ir)%A
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE SERIES_TO_LOCAL_POLS_LEG( SERIES, Nrr, GR_TABLE, shift_Ir)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(:) 
        INTEGER, INTENT(IN) :: Nrr
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER,  INTENT(IN) :: shift_Ir(:)
       
        INTEGER, PARAMETER :: Ng_a=256

        COMPLEX(DP)::Sy(0:MAX_ORDER_Y0,0:2)
        INTEGER::I, J, Jfunc, Ir, II, Ip,  Jr

        REAL (DP), ALLOCATABLE :: C_Y0(:, :, :)
#ifndef use_pow2
        COMPLEX(DP)  :: B_CORR(0:MAX_ORDER_Y0, 0:1, Nrr , SIZE(SERIES))
#else
        COMPLEX(DP)  :: B_CORR(0:MAX_ORDER_Y0, 0:2, Nrr , SIZE(SERIES))
#endif
        REAL(DP) :: PW(Ng_a,0:MAX_ORDER_Y0) 
        
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22,&
                Ny=>GR_TABLE%TABLE%Ny,&
                N_int0=>GR_TABLE%TABLE%N_int0,&
                N=>SERIES(1)%Nterms,&
                Ns=>SIZE(SERIES)&
                &)


            PW=GET_P_WEIGHTS(Ng_a, MAX_ORDER_Y0)



            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I, J, Jfunc, Ir, Jr, Ip, II, C_Y0, Sy, B_CORR)
            ALLOCATE(C_Y0(0:SERIES(1)%Nterms, 0:MAX_ORDER_Y0,0:2))
            B_CORR=C_ZERO
            !$OMP DO SCHEDULE(GUIDED)
            DO I=N_int0(1), N_int0(2)
                C_Y0=GET_TRANSFORMATION_COEFFS(Y0(I),Y0(I+1), N, MAX_ORDER_Y0)
#ifndef TRUNCATED_SERIES

                CALL PREPARE_ALL_ASYMP_PARTS(PW, Y0(I:I+1), SERIES, GR_TABLE%TENSOR_TYPE==IE_KERNEL, B_CORR)
#endif
                DO Jfunc=1, Ns 
                    DO Ir=1, SERIES(Jfunc)%Nrr
                        Sy=C_ZERO
#ifndef use_pow2
                        POWS: DO Ip=0,1
#else
                        POWS:  DO Ip=0,2
#endif
                            ORDERS:   DO J=0, MAX_ORDER_Y0
#ifndef TRUNCATED_SERIES
                                Sy(J,Ip)=B_CORR(J,Ip,Ir, Jfunc)
                                HARMONICS: DO II=1,N
#else 
                                HARMONICS: DO II=N, 1, -1
#endif
                                    Sy(J,Ip)=Sy(J,Ip)+SERIES(Jfunc)%S(II,Ir)* C_Y0(II,J,Ip)
                                ENDDO HARMONICS
                            ENDDO ORDERS
                        ENDDO POWS

                        Jr=Ir+shift_Ir(Jfunc)

                        GR_TABLE%TF(Jfunc)%F_func_der(0 : MAX_ORDER_Y0, Jr, I, FUNC)=&
                            Sy(0 : MAX_ORDER_Y0, 0)
                        GR_TABLE%TF(Jfunc)%F_func_der(0 : MAX_ORDER_Y0, Jr, I, DERIV_1)=&
                            Sy(0 : MAX_ORDER_Y0, 1)
#ifdef use_pow2
                        GR_TABLE%TF(Jfunc)%F_func_der(0 : MAX_ORDER_Y0, Jr, I, DERIV_2)=&
                            Sy(0 : MAX_ORDER_Y0, 2)
#endif
                    ENDDO
                ENDDO
            ENDDO
            !$OMP END DO
            DEALLOCATE(C_Y0)
            !$OMP END PARALLEL
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_SCALARS(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER::Jfunc, Ir,  Nspline(3), SplineInfo
        
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22,&
                Ns=>SIZE(GR_TABLE%TF),&
                N1=>GR_TABLE%TABLE%N_kind_1&
                &)

            Nspline=[3,3,2]
            DO Jfunc=1, Ns 
#ifdef fix_by_leg_eq
                IF (GR_TABLE%TENSOR_TYPE==IE_KERNEL .AND. Jfunc==IE_RR2) CYCLE
#endif
                DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
#ifndef TRUNCATED_SERIES
                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(N1:), &
                        & GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, N1:, FUNC), &
                        & Nspline(1), Nspline(2), Nspline(3), &
                        SplineInfo)!, &
                        
                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(N1:), &
                        & GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, N1:, DERIV_1), &
                        & Nspline(1), Nspline(2), Nspline(3), &
                        SplineInfo)
#ifdef use_pow2
                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(N1:), &
                        & GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, N1:, DERIV_2), &
                        & Nspline(1), Nspline(2), Nspline(3), &
                        SplineInfo)!, &
#endif

#else
                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(0:), &
                        & GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, 0:, FUNC), &
                        & Nspline(1), Nspline(2), Nspline(3), &
                        SplineInfo)!, &
                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(0:), &
                        & GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, 0:, DERIV_1), &
                        & Nspline(1), Nspline(2), Nspline(3), &
                        SplineInfo)!, &

                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(0:), &
                        & GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, 0:, DERIV_2), &
                        & Nspline(1), Nspline(2), Nspline(3), &
                        SplineInfo)!, &
#endif
                ENDDO
            ENDDO

            CALL LOGGER("SCALARS WERE SMOOTHED")

       END ASSOCIATE
    ENDSUBROUTINE

    FUNCTION GET_Nalpha( SERIES) RESULT(Nalpha)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
        INTEGER :: Nalpha
        INTEGER :: Irr, I

        Nalpha=-1
        DO I=1, SIZE(SERIES)
            DO Irr=1, SERIES(I)%Nrr
                IF (ALLOCATED(SERIES(I)%A_CORR(Irr)%alpha)) THEN
                    Nalpha=MAX(Nalpha, SIZE(SERIES(I)%A_CORR(Irr)%alpha))
                ENDIF
            ENDDO 
        ENDDO
    ENDFUNCTION


    SUBROUTINE FINALIZE_TABLE_FUNCS(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER::I, J, Jfunc, Ir
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22,&
                Ny=>GR_TABLE%TABLE%Ny,&
                N_int0=>GR_TABLE%TABLE%N_int0,&
                Ns=>SIZE(GR_TABLE%TF),&
                TF=>GR_TABLE%TF,&
                alpha=>GR_TABLE%TABLE%alpha&
                &)

            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Jfunc, I, Ir, J)
            !$OMP DO SCHEDULE(GUIDED)
            DO Jfunc=1, Ns 
                !ALLOCATE(GR_TABLE%TF(Jfunc)%F_func_der_leg(0:MAX_ORDER_F0,&
                !   GR_TABLE%TF(Jfunc)%Nrr, 0:Ny-1, FUNC:DERIV_2))

!               GR_TABLE%TF(Jfunc)%F_func_der_leg=GR_TABLE%TF(Jfunc)%F_func_der
                DO I=0, Ny-1
                    DO Ir=1, TF(Jfunc)%Nrr
                        
                        GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, FUNC)=POL_LEG3_TO_POL_MONOM2(&
                            &GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, FUNC),Y0(I), Y0(I+1) )

#ifndef use_pow1
                        GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_1)=POL_LEG3_TO_POL_MONOM2(&
                            &GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_1),Y0(I), Y0(I+1) )
#else
        !                IF (alpha(I)<-0.00001) THEN
        !                    GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_1)=POL_LEG3_TO_POL_MONOM2(&
         !                       &GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_1),Y0(I), Y0(I+1) )
         !               ELSE
                            GR_TABLE%TF(Jfunc)%F_func_der(J-1, Ir, I, DERIV_1)=C_ZERO
                            DO J=1, MAX_ORDER_F0
                                GR_TABLE%TF(Jfunc)%F_func_der(J-1, Ir, I, DERIV_1)=&
                                    -GR_TABLE%TF(Jfunc)%F_func_der(J, Ir, I, FUNC)*J
                            ENDDO
          !              ENDIF

#endif
#ifndef use_pow2
                        GR_TABLE%TF(Jfunc)%F_func_der(:, Ir, I, DERIV_2)=C_ZERO
                        DO J=1, MAX_ORDER_F0
                            GR_TABLE%TF(Jfunc)%F_func_der(J-1, Ir, I, DERIV_2)=&
                                -GR_TABLE%TF(Jfunc)%F_func_der(J, Ir, I, DERIV_1)*J
                        ENDDO
#else
                        IF (alpha(I)>2 .OR. Jfunc<3) THEN
                            GR_TABLE%TF(Jfunc)%F_func_der(:, Ir, I, DERIV_2)=C_ZERO
                            DO J=1, MAX_ORDER_F0
                                GR_TABLE%TF(Jfunc)%F_func_der(J-1, Ir, I, DERIV_2)=&
                                    -GR_TABLE%TF(Jfunc)%F_func_der(J, Ir, I, DERIV_1)*J
                            ENDDO
                        ELSE
                            GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_2)=POL_LEG3_TO_POL_MONOM2(&
                                &GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_2),Y0(I), Y0(I+1) )
                        ENDIF
#endif
                    ENDDO
                ENDDO
            ENDDO
            !$OMP ENDDO
            !$OMP ENDPARALLEL
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_TABLE_FUNCS2(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER::I, J, Jfunc, Ir
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22,&
                Ny=>GR_TABLE%TABLE%Ny,&
                N_int0=>GR_TABLE%TABLE%N_int0,&
                Ns=>SIZE(GR_TABLE%TF),&
                TF=>GR_TABLE%TF,&
                alpha=>GR_TABLE%TABLE%alpha&
                &)

            DO Jfunc=1, Ns 
                !ALLOCATE(GR_TABLE%TF(Jfunc)%F_func_der_leg(0:MAX_ORDER_F0,&
                !    GR_TABLE%TF(Jfunc)%Nrr, 0:Ny-1, FUNC:DERIV_2))

                !GR_TABLE%TF(Jfunc)%F_func_der_leg=GR_TABLE%TF(Jfunc)%F_func_der

                DO I=0, Ny-1
                    DO Ir=1, TF(Jfunc)%Nrr
                        GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, FUNC)=POL_LEG3_TO_POL_MONOM2(&
                            &GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, FUNC),Y0(I), Y0(I+1) )
                    ENDDO
                ENDDO

                IF (GR_TABLE%TENSOR_TYPE/=IE_KERNEL .OR. Jfunc/=IE_LR) THEN
                    DO I=0, Ny-1
                        DO Ir=1, TF(Jfunc)%Nrr
                            GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_1)=POL_LEG3_TO_POL_MONOM2(&
                                &GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_1),Y0(I), Y0(I+1) )
                        ENDDO
                    ENDDO
                ELSE
                    DO I=0, Ny-1
                        DO Ir=1, TF(Jfunc)%Nrr
                            GR_TABLE%TF(Jfunc)%F_func_der(:, Ir, I, DERIV_1)=C_ZERO
                            DO J=1, MAX_ORDER_F0
                                GR_TABLE%TF(Jfunc)%F_func_der(J-1, Ir, I, DERIV_1)=&
                                    -GR_TABLE%TF(Jfunc)%F_func_der(J, Ir, I, FUNC)*J
                            ENDDO
                        ENDDO
                    ENDDO
                ENDIF
                DO I=0, Ny-1
                    DO Ir=1, TF(Jfunc)%Nrr

                        GR_TABLE%TF(Jfunc)%F_func_der(:, Ir, I, DERIV_2)=C_ZERO
                        DO J=1, MAX_ORDER_F0
                            GR_TABLE%TF(Jfunc)%F_func_der(J-1, Ir, I, DERIV_2)=&
                                -GR_TABLE%TF(Jfunc)%F_func_der(J, Ir, I, DERIV_1)*J
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE GET_UNIQUE_ALPHAS(SERIES, UN_ALPHAS, IND_ALPHAS, N_alpha_loc_max)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:)
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: UN_ALPHAS(:) 
        INTEGER, ALLOCATABLE, INTENT(OUT) :: IND_ALPHAS(:)
        INTEGER, INTENT(OUT) :: N_alpha_loc_max
        INTEGER(C_INTPTR_T), ALLOCATABLE :: TMP_ALPHAS(:) 
        INTEGER(C_INTPTR_T), ALLOCATABLE :: TMP_UN(:) 
        INTEGER ::  I, J, Na, K, L, Nu, M
        Na=0
        N_alpha_loc_max=0
        DO I=1, SIZE(SERIES)
            DO J=1, SERIES(I)%Nrr
                IF (.NOT. ALLOCATED(SERIES(I)%A_CORR(J)%alpha)) CYCLE
                Na=Na+SIZE(SERIES(I)%A_CORR(J)%alpha)
                N_alpha_loc_max=MAX(N_alpha_loc_max,SIZE(SERIES(I)%A_CORR(J)%alpha))
            ENDDO
        ENDDO
        IF (Na>0) THEN
            L=1
            ALLOCATE(TMP_ALPHAS(Na), TMP_UN(Na))
            DO I=1, SIZE(SERIES)
                DO J=1, SERIES(I)%Nrr
                    IF (.NOT. ALLOCATED(SERIES(I)%A_CORR(J)%alpha)) CYCLE
                    DO K=1, SIZE(SERIES(I)%A_CORR(J)%alpha)
                        TMP_ALPHAS(L)=TRANSFER(SERIES(I)%A_CORR(J)%alpha(K-1),INT(1, C_INTPTR_T))
                        L=L+1
                    ENDDO
                ENDDO
            ENDDO
            TMP_UN=SORT_UNIQ(TMP_ALPHAS, Nu)
            ALLOCATE(UN_ALPHAS(Nu), IND_ALPHAS(Na))
            IND_ALPHAS=-1
            
            DO M=1, Nu
                L=1
                UN_ALPHAS(M)=TRANSFER(TMP_UN(M), R_ONE)
                DO I=1, SIZE(SERIES)
                    DO J=1, SERIES(I)%Nrr
                        IF (.NOT. ALLOCATED(SERIES(I)%A_CORR(J)%alpha)) CYCLE
                        DO K=1, SIZE(SERIES(I)%A_CORR(J)%alpha)
                            IF (TMP_ALPHAS(L)==TMP_UN(M)) THEN
                                IND_ALPHAS(L)=M
                            ENDIF
                            L=L+1
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ELSE
            ALLOCATE(UN_ALPHAS(0), IND_ALPHAS(0))
        ENDIF
    ENDSUBROUTINE

   PURE SUBROUTINE PREPARE_ALL_ASYMP_PARTS_PACKED(Nr, Nalpha, P, Y,  SERIES, B_CORR)
        INTEGER, INTENT(IN) :: Nr, Nalpha 
        REAL(DP), INTENT(IN) :: P(:,:)
        REAL(DP), INTENT(IN) :: Y(2)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
#ifndef use_pow2
        COMPLEX(DP), INTENT(INOUT)::B_CORR(0:MAX_ORDER_Y0, 0:1, Nr**2, SIZE(SERIES))
#else
        COMPLEX(DP), INTENT(INOUT)::B_CORR(0:MAX_ORDER_Y0, 0:2, Nr**2, SIZE(SERIES))
#endif

        REAL(DP) :: C(Nalpha, 0 : MAX_SPLINE_ORDER, ASYMP_TYPE_MIN: ASYMP_TYPE_MAX, 0:2 )

        INTEGER :: Ir1, Ir2
        INTEGER :: l, lout
        B_CORR=C_ZERO
        C=R_ZERO
        DO Ir2=1, Nr
            DO Ir1=1, Ir2
                l=Ir1+(Ir2*(Ir2-1))/2
                lout=Ir1+Nr*(Ir2-1)
                IF (.NOT. ALLOCATED(SERIES(1)%A_CORR(l)%alpha)) CYCLE
                CALL GET_LEG_COEFFS_FOR_ASYMPTOTICS(P, Y(1), Y(2), SERIES(IE_LP)%A_CORR(l)%alpha, C)

                B_CORR(:,:, l, IE_LP)=PREPARE_ASYMPOTIC_PART_FOR_FUNC(C,&
                    SERIES(IE_LP)%A_CORR(l))

                B_CORR(:,:, l, IE_LT)=PREPARE_ASYMPOTIC_PART_FOR_FUNC(C,&
                    SERIES(IE_LT)%A_CORR(l))

                B_CORR(:,:, l, IE_RR)=PREPARE_ASYMPOTIC_PART_FOR_FUNC(C,&
                    SERIES(IE_RR)%A_CORR(l), .TRUE.)

                B_CORR(:,:, l, IE_RR2)=PREPARE_ASYMPOTIC_PART_FOR_FUNC(C,&
                    SERIES(IE_RR2)%A_CORR(l))

                B_CORR(:,:, lout, IE_LR)=PREPARE_ASYMPOTIC_PART_FOR_FUNC(C,&
                    SERIES(IE_LR)%A_CORR(lout))
            ENDDO
        ENDDO

        DO Ir2=1, Nr
            DO Ir1=Ir2+1, Nr

                lout=Ir1+Nr*(Ir2-1)
                IF (.NOT. ALLOCATED(SERIES(IE_LR)%A_CORR(lout)%alpha)) CYCLE
                
                CALL GET_LEG_COEFFS_FOR_ASYMPTOTICS(P, Y(1), Y(2), SERIES(IE_LR)%A_CORR(lout)%alpha, C)
                B_CORR(:,:, lout, IE_LR)=PREPARE_ASYMPOTIC_PART_FOR_FUNC(C,&
                    SERIES(IE_LR)%A_CORR(lout))

            ENDDO
        ENDDO
    ENDSUBROUTINE

   SUBROUTINE PREPARE_ALL_ASYMP_PARTS(P, Y,  SERIES, FIX_IE_RR, B_CORR)
        REAL(DP), INTENT(IN) :: P(:,:)
        REAL(DP), INTENT(IN) :: Y(2)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
        LOGICAL, INTENT(IN) :: FIX_IE_RR
        COMPLEX(DP), INTENT(INOUT)::B_CORR(0:, 0:, 1:, 1:)

        REAL(DP), ALLOCATABLE :: C( :, : , :, : )
        REAL(DP), ALLOCATABLE :: alphas(:)
        REAL(DP), ALLOCATABLE :: C2(:, :, :,:)
        INTEGER, ALLOCATABLE  :: ind_alpha(:)

        INTEGER ::  Nalpha, Ic
        INTEGER :: l, l_un, Na_max, Na, J
        B_CORR=C_ZERO

        CALL GET_UNIQUE_ALPHAS(SERIES, alphas, ind_alpha, Na_max)
        Nalpha=SIZE(alphas)
        ALLOCATE(C(Nalpha, 0 : MAX_SPLINE_ORDER, ASYMP_TYPE_MIN: ASYMP_TYPE_MAX, 0:2 ))
        ALLOCATE(C2(Na_max, 0 : MAX_SPLINE_ORDER, ASYMP_TYPE_MIN: ASYMP_TYPE_MAX, 0:2 ))

        CALL GET_LEG_COEFFS_FOR_ASYMPTOTICS(P, Y(1), Y(2), alphas, C)

        l_un=1

        DO Ic=1, SIZE(SERIES)
            DO l=1, SERIES(Ic)%Nrr
                IF (ALLOCATED(SERIES(Ic)%A_CORR(l)%alpha)) THEN
                    Na=SIZE(SERIES(Ic)%A_CORR(l)%alpha)
                    DO J=1, Na
                        C2(J, :,:,:)=C(ind_alpha(l_un),:,:,:)
                        l_un=l_un+1
                    ENDDO
                    B_CORR(:,:, l, Ic)=PREPARE_ASYMPOTIC_PART_FOR_FUNC(&
                        C2, SERIES(Ic)%A_CORR(l), Ic==IE_RR .AND. FIX_IE_RR)
                ENDIF
            ENDDO
        ENDDO

    ENDSUBROUTINE

   PURE SUBROUTINE PREPARE_ALL_ASYMP_PARTS_NOT_PACKED(Nr1, Nr2, Nalpha, P, Y,  SERIES, B_CORR)
        INTEGER, INTENT(IN) :: Nr1, Nr2, Nalpha 
        REAL(DP), INTENT(IN) :: P(:,:)
        REAL(DP), INTENT(IN) :: Y(2)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
#ifndef use_pow2
        COMPLEX(DP), INTENT(INOUT)::B_CORR(0:MAX_ORDER_Y0, 0:1, Nr1*Nr2, SIZE(SERIES))
#else
        COMPLEX(DP), INTENT(INOUT)::B_CORR(0:MAX_ORDER_Y0, 0:2, Nr1*Nr2, SIZE(SERIES))
#endif

        REAL(DP) :: C(Nalpha, 0 : MAX_SPLINE_ORDER, ASYMP_TYPE_MIN: ASYMP_TYPE_MAX, 0:2 )

        INTEGER :: Ir1, Ir2, Jfunc
        INTEGER :: l 
        B_CORR=C_ZERO
        C=R_ZERO
        DO Ir2=1, Nr2
            DO Ir1=1, Nr1
                l=Ir1+Nr1*(Ir2-1)
                IF (.NOT. ALLOCATED(SERIES(1)%A_CORR(l)%alpha)) CYCLE
                CALL GET_LEG_COEFFS_FOR_ASYMPTOTICS(P,Y(1), Y(2), SERIES(1)%A_CORR(l)%alpha, C)
                DO Jfunc=1,SIZE(SERIES)

                    B_CORR(:,:, l, Jfunc)=PREPARE_ASYMPOTIC_PART_FOR_FUNC(C,&
                        SERIES(Jfunc)%A_CORR(l))
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE


   PURE FUNCTION PREPARE_ASYMPOTIC_PART_FOR_FUNC(C, A_CORR, IS_IE_RR) RESULT(RES)
        REAL(DP), INTENT(IN) :: C(1:, 0:, ASYMP_TYPE_MIN:,0: )
        TYPE (ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        LOGICAL, INTENT(IN) , OPTIONAL :: IS_IE_RR
#ifndef use_pow2
        COMPLEX(DP)::RES(0: MAX_ORDER_Y0,0:1 )
#else
        COMPLEX(DP)::RES(0: MAX_ORDER_Y0,0:2 )
#endif

        INTEGER :: J, Ia, K
        RES=C_ZERO

        DO Ia=A_CORR%ASYMP_TYPE, ASYMP_TYPE_MAX
#ifndef use_pow2
            DO K=0, 1
#else
            DO K=0, 2
#endif
                DO J=0,  MAX_ORDER_Y0
                    RES(J, K)=RES(J, K)+SUM(C(1:SIZE(A_CORR%TERMS(:, Ia)), J, Ia, K)*A_CORR%TERMS(:, Ia))
                ENDDO
            ENDDO
        ENDDO

        IF (PRESENT(IS_IE_RR)) THEN
            IF (IS_IE_RR .AND. A_CORR%ASYMP_TYPE==ASYMP_TYPE_0)&
                RES(0,0)=RES(0,0)+A_CORR%A0
        ENDIF
    ENDFUNCTION




    SUBROUTINE DUMP_SCALAR(GR_TABLE,Itf,fname, Ir)
        USE IO_UTILITIES 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER, OPTIONAL, INTENT(IN) :: Ir
        INTEGER, PARAMETER::NN=10
        REAL(DP)::x(NN), xa(NN), s, x1
        INTEGER::U,I, K, II(NN), Jr
        COMPLEX(DP)::v(NN, GR_TABLE%TF(Itf)%Nrr,0:2)
        COMPLEX(DP) :: f1(NN)
        Jr=3
        IF (PRESENT(Ir)) Jr=Ir
        IF (Jr> GR_TABLE%TF(Itf)%Nrr) RETURN
        U=OPEN_FOR_WRITE(".",fname)
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF(Itf), angle=>GR_TABLE%TABLE%alpha, &
                Y0=>GR_TABLE%TABLE%Y22)
            DO K=1, GR_TABLE%TABLE%Ny-1
                s=(angle(K+1)-angle(K))/(NN+1)
                x1=angle(K)
                xa=[(x1+s*I, I=1, NN)]
                x=SIN(xa/R_TWO)
                II=GET_INTERVAL(x,TABLE)
!                PRINT*, MINVAL(II)
                v=CALCULATE_FUNC_AND_DERIVS_BY_TABLE(II, x, TF)
                f1=-SIN(xa)**2*v(:,Jr,2)+R_TWO*COS(xa)*v(:,Jr,1)+TF%CORR_MULT(2,Jr)
                DO I=1,NN
                    WRITE(UNIT=U, FMT='(9ES20.10E3)') xa(I), v(I, Jr,0), v(I, Jr,1), v(I, Jr,2), f1(I)
                ENDDO
            ENDDO
        !    PRINT*,Itf,   TF%CORR_MULT(1,Jr)

            CLOSE(U)
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE DUMP_SCALAR_BIN(GR_TABLE, Itf, fname)
        USE Distributed_IO_Module 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER, PARAMETER::NN=10
        INTEGER :: IERROR
        CHARACTER (len=1024) :: ERR_MSG
        REAL(DP)::x(NN), xa(NN), s, x1
        INTEGER::I, K, II(NN), J, JJ
        COMPLEX(DP)::v(NN, GR_TABLE%TF(Itf)%Nrr, 0:2)
        COMPLEX(DP)::U(NN*(GR_TABLE%TABLE%Ny-1), -1:2, GR_TABLE%TF(Itf)%Nrr)
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF(Itf), angle=>GR_TABLE%TABLE%alpha, &
                Y0=>GR_TABLE%TABLE%Y22)
            JJ=1
            DO K=1, GR_TABLE%TABLE%Ny-1
                s=(angle(K+1)-angle(K))/(NN+1)
                x1=angle(K)
                xa=[(x1+s*I, I=1, NN)]
                x=SIN(xa/R_TWO)
                II=GET_INTERVAL(x,TABLE)
                v=CALCULATE_FUNC_AND_DERIVS_BY_TABLE(II, x, TF)
                DO J=1, NN
                    U(JJ,0:,:)=TRANSPOSE(v(J,:,:))
                    U(JJ,-1,:)=0
                    U(JJ,-1,1)=xa(J)/PI*180.0_DP
                    JJ=JJ+1
                ENDDO
            ENDDO
            CALL DUMP_ARRAY(U, fname, IERROR, ERR_MSG)
        END ASSOCIATE
    ENDSUBROUTINE

  SUBROUTINE SET_QS_BY_LAT_CMPS(Q_THRESHOLD, GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        REAL(DP), INTENT(IN) :: Q_THRESHOLD

        INTEGER, PARAMETER :: Ng=1024
        INTEGER, PARAMETER :: Nq_max=SIZE(NODES_NUMBER)

        REAL(DP) :: R_DIST_BY_NQ(0:Nq_max+1)
        REAL(DP) :: X(Ng), W(Ng)
        COMPLEX(DP):: F0(GR_TABLE%TF(1)%Nrr)
        COMPLEX(DP):: F1(GR_TABLE%TF(1)%Nrr)
        COMPLEX(DP):: v(Ng, GR_TABLE%TF(1)%Nrr)
        INTEGER :: I, J, II(Ng), Kq, Mq, Nq
        REAL(DP) ::   s, y1, y2
        R_DIST_BY_NQ=R_ZERO
        Mq=0
        ASSOCIATE(  &
                TABLE=>GR_TABLE%TABLE, &
                TF=>GR_TABLE%TF(1),&
                Nr=>GR_TABLE%TF(1)%Nrr&
                )
            s=GR_TABLE%TABLE%max_cell_diam/SQRT(R_TWO)
            y1=s
            y2=y1+s
            DO WHILE( y2 <TABLE%alpha(TABLE%Ny) )
                CALL GET_GAUSS_WEIGHTS_NODES(y1, y2, X, W)
                X=SIN(X/R_TWO)
                II=GET_INTERVAL(X,GR_TABLE%TABLE)
                v=CALCULATE_BY_TABLE_IND(II, X, GR_TABLE%TF(1), DERIV_2)
                DO J=1, Nr
                    F0(J)=SUM(v(:, J)*W)
                ENDDO

                QUADRATURES: DO I=1, Nq_max
                    Kq=NODES_NUMBER(I)
                    CALL GET_GAUSS_WEIGHTS_NODES(y1, y2, X(1:Kq), W(1:Kq))
                    X(1:Kq)=SIN(X(1:Kq)/R_TWO)
                    II(1:Kq)=GET_INTERVAL(X(1:Kq),GR_TABLE%TABLE)
                    v(1:Kq,:)=CALCULATE_BY_TABLE_IND(II(1:Kq), X(1:Kq), GR_TABLE%TF(1), DERIV_2)
                    DO J=1, Nr
                        F1(J)=SUM(v(1:Kq, J)*W(1:Kq))
                    ENDDO
                    IF (MAXVAL(ABS(F1/F0-R_ONE))<Q_THRESHOLD) THEN
                        Mq=MAX(Mq, I)
                        R_DIST_BY_NQ(I)=MAX(SIN(y2/R_TWO), R_DIST_BY_NQ(I))
                        EXIT QUADRATURES
                    ENDIF
                ENDDO QUADRATURES
                y1=y2
                y2=y1+s
            ENDDO
            Nq=0
            DO I=1, Mq
                R_DIST_BY_NQ(I)=MAXVAL(R_DIST_BY_NQ(I:))
                    Nq=Nq+1
            ENDDO

            ALLOCATE(GR_TABLE%Q_SWITCHES(Nq+1))  
            ALLOCATE(GR_TABLE%Q_NNodes(Nq+1))

            J=0
            DO I=1, Mq
                    J=J+1
                    GR_TABLE%Q_SWITCHES(J)=R_DIST_BY_NQ(I)
                    GR_TABLE%Q_NNodes(J)=NODES_NUMBER(I)
            ENDDO

            GR_TABLE%Q_SWITCHES(Nq+1)=SIN(s/R_TWO)
            GR_TABLE%Q_SWITCHES(1)=GR_TABLE%TABLE%max_x
            GR_TABLE%Q_NNodes(Nq+1)=-1
            !GR_TABLE%Q_NNodes=GR_TABLE%Q_NNodes(Nq+1:1:-1)
            GR_TABLE%Q_NNodes=REVERSE_ARRAY(GR_TABLE%Q_NNodes)
        END ASSOCIATE
    ENDSUBROUTINE

    PURE FUNCTION CALCULATE_FUNC_BY_TABLE(II, x, FT) RESULT(RES)
         
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES( SIZE(x), FT%Nrr)
        RES=CALCULATE_BY_TABLE_IND(II, x, FT, FUNC)
    ENDFUNCTION

    PURE FUNCTION CALCULATE_DERIV_1_BY_TABLE(II, x, FT) RESULT(RES)
         
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr)
        RES=CALCULATE_BY_TABLE_IND(II, x, FT, DERIV_1)
    ENDFUNCTION

    PURE   FUNCTION CALCULATE_DERIV_12_BY_TABLE(II, x, FT) RESULT(RES)
         
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr,1:2)
        RES(:,:,1) = CALCULATE_BY_TABLE_IND(II, x, FT, DERIV_1)
        RES(:,:,2) = CALCULATE_BY_TABLE_IND(II, x, FT, DERIV_2)
    ENDFUNCTION

    PURE  FUNCTION CALCULATE_FUNC_AND_DERIVS_BY_TABLE(II, x, FT) RESULT(RES)
         
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr, FUNC:DERIV_2)
        INTEGER:: I
        DO I=FUNC, DERIV_2
            RES(:, :, I) = CALCULATE_BY_TABLE_IND(II, x, FT, I)
        ENDDO
    ENDFUNCTION


    PURE FUNCTION CALCULATE_BY_TABLE_IND(II, x, FT, F_kind) RESULT(RES)
         
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        INTEGER, VALUE, INTENT(IN) :: F_kind
        COMPLEX(DP)::RES( SIZE(x), FT%Nrr)
        COMPLEX(DP)::TMP(FT%Nrr, SIZE(x))
        INTEGER:: I
        REAL(DP) ::y
        DO I=1,SIZE(II)
            y=R_TWO*x(I)**2
            TMP(:, I)=POL_HORNER3(FT%Nrr, FT%F_func_der(:,:, II(I), F_kind), y)
        ENDDO
        RES=TRANSPOSE(TMP)
    ENDFUNCTION

    PURE FUNCTION CALCULATE_BY_TABLE_IND2(II, y, FT, F_kind) RESULT(RES)
         
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::y(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        INTEGER, VALUE, INTENT(IN) :: F_kind
        COMPLEX(DP)::RES( SIZE(y), FT%Nrr)
        COMPLEX(DP)::TMP(FT%Nrr, SIZE(y))
        INTEGER:: I
        !CALL START_TIMER(T_FUNC(F_kind))
        DO I=1,SIZE(II)
            TMP(:, I)=POL_HORNER3(FT%Nrr, FT%F_func_der(:,:, II(I), F_kind), y(I))
        ENDDO
        RES=TRANSPOSE(TMP)
        !CALL STOP_TIMER(T_FUNC(F_kind))
    ENDFUNCTION
    




    SUBROUTINE CREATE_INTERVALS(TABLE)
        TYPE( TABLE_STRUCTURE), INTENT(INOUT) :: TABLE
        REAL(DP) :: min_x
        INTEGER :: N, I
        min_x=R_ZERO
        ASSOCIATE(log_g=>TABLE%lg, g=>TABLE%g, max_x=>TABLE%max_x,&
                min_step=>TABLE%min_y0)
            log_g=LOG(g)
            N=GET_POSITION_LOG_DIST(max_x,  min_step, log_g)+1
            TABLE%Ny=N
            ALLOCATE(TABLE%Y(0:N))
            ALLOCATE(TABLE%Y22(0:N))
            ALLOCATE(TABLE%alpha(0:N))
            ASSOCIATE(X=>TABLE%Y)

                X(0)=R_ZERO
                !X(1)=min_step
                !s=min_step
                X(N)=max_x
                DO I=N-1,1,-1
                    X(I)=X(I+1)/g
                ENDDO
                TABLE%min_y0=X(1)
                !IF (X(N)>R_ONE) X(N)=max_x

                IF (MAXVAL(X)>R_ONE) THEN
                    DO I=0,N
                        IF (X(I)>R_ONE) PRINT*, I, X(I)
                    ENDDO
                ENDIF
                TABLE%alpha=R_TWO*ASIN(X)
                TABLE%Y=X
                TABLE%Y22=R_TWO*X**2
            END ASSOCIATE
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CREATE_INTERVALS_SYMM(TABLE)
        TYPE( TABLE_STRUCTURE), INTENT(INOUT) :: TABLE
        REAL(DP) :: min_x, max_x2
        INTEGER :: N, I, N2
        min_x=R_ZERO
        ASSOCIATE(log_g=>TABLE%lg, g=>TABLE%g, max_x=>TABLE%max_x,&
                min_step=>TABLE%min_y0)
            log_g=LOG(g)
            max_x2=SIN(ASIN(max_x)/R_TWO)
            N2=GET_POSITION_LOG_DIST(max_x2,  min_step, log_g)+1
            N=N2+10
            TABLE%Ny=N
            ALLOCATE(TABLE%Y(0:N))
            ALLOCATE(TABLE%Y22(0:N))
            ALLOCATE(TABLE%alpha(0:N))
            ASSOCIATE(X=>TABLE%Y)

                X(0)=R_ZERO
                !X(1)=min_step
                !s=min_step
                X(N2)=max_x2

                DO I=N2-1,1,-1
                    X(I)=X(I+1)/g
                ENDDO

                DO I=N2+1,N
                    X(I)=SQRT(R_ONE-X(2*N2-I)**2)
                ENDDO

             !   X(N)=max_x

                TABLE%min_y0=X(1)

                IF (MAXVAL(X)>R_ONE) THEN
                    DO I=0,N
                        IF (X(I)>R_ONE) PRINT*, I, X(I)
                    ENDDO
                ENDIF

                TABLE%alpha=R_TWO*ASIN(X)
                TABLE%Y=X
                TABLE%Y22=R_TWO*X**2
                !PRINT*, X
            END ASSOCIATE
        END ASSOCIATE
    ENDSUBROUTINE

    FUNCTION GET_FIRST_NODE(s, GRID, Ng_theta, Ng_phi) RESULT(RES)
        USE INTEGRATION_TRICKS
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP), INTENT(IN)::s
        INTEGER,  INTENT(IN) ::  Ng_phi, Ng_theta 
        REAL(DP) :: RES
        REAL(DP), DIMENSION(Ng_phi, Ng_theta) :: Phi, Theta, W_r
        REAL(DP), DIMENSION(Ng_theta, Ng_phi) :: Phi2, Theta2, W_r2
        INTEGER  :: I,  Ir, Jr, II(3)
        INTEGER :: I2, J2
        REAL(DP) :: theta_r, phi_r
        REAL(DP), PARAMETER :: s_scale=100.0_DP
        REAL(DP), PARAMETER :: a_scale=0.9999_DP
        RES=R_ONE

        II(1)=0
        II(2)=MINLOC(GRID%Dtheta,1)-1
        II(3)=GRID%Ntheta-1
        DO I=1,3
            CALL GET_GAUSS_WEIGHTS_NODES(&
                &R_ZERO, GRID%dphi,&
                &GRID%thetas(II(I)), GRID%thetas(II(I)+1), Phi, Theta, W_r)
            DO Ir=1, Ng_theta
                DO Jr=1, Ng_phi
                    theta_r=Theta(Jr, Ir)
                    phi_r=Phi(Jr, Ir)
                    CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(theta_r, phi_r,SIN(theta_r),&
                        GRID%thetas(II(I)), GRID%thetas(II(I)+1),&
                        R_ZERO, GRID%Dphi, Ng_phi/2, Ng_theta/2,Theta2, Phi2, W_r2)
                    DO I2=1, Ng_phi
                        DO J2=1, Ng_theta
                            RES=MIN(RES, GET_ANGLE_SIN_HALF(theta_r, Theta2(J2, I2),&
                                phi_r, Phi2(J2, I2)))
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO

        ENDDO
        RES=MIN(RES*a_scale, s/s_scale)
    ENDFUNCTION



    SUBROUTINE GATHER_TABLE_FUNCS(GR_TABLE, mpi)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: I
        DO I=1, SIZE(GR_TABLE%TF)
                CALL GATHER_ARRAY(GR_TABLE%TF(I)%F_func_der(:, :, :, FUNC),mpi)
                CALL GATHER_ARRAY(GR_TABLE%TF(I)%F_func_der(:, :, :, DERIV_1),mpi)
#ifdef use_pow2
                CALL GATHER_ARRAY(GR_TABLE%TF(I)%F_func_der(:, :, :, DERIV_2),mpi)
#endif
        ENDDO
    ENDSUBROUTINE
    

#ifndef check_dist
    PURE FUNCTION GET_SINGLE_INTERVAL(x,TABLE) RESULT(RES)
#else
    FUNCTION GET_SINGLE_INTERVAL(x,TABLE) RESULT(RES)
#endif
         
        REAL(DP),INTENT(IN)::x
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER::RES
        RES=0
        IF (x<TABLE%Y(1)) RETURN
        RES=GET_POSITION_LOG_DIST(x,TABLE%min_y0,  TABLE%lg)
    ENDFUNCTION

#ifndef check_dist
    PURE FUNCTION GET_MANY_INTERVALS(x,TABLE) RESULT(RES)
#else
    FUNCTION GET_MANY_INTERVALS(x,TABLE) RESULT(RES)
#endif
         
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER::RES(SIZE(x))
        INTEGER :: I

#ifndef TRUNCATED_SERIES
        RES=GET_POSITION_LOG_DIST(x,TABLE%min_y0, TABLE%lg)
        DO I=1, SIZE(x)
            RES(I)=MIN(RES(I),TABLE%Ny-1)
        ENDDO
#else
        DO I=1, SIZE(x)
            IF (x(I) >= TABLE%Y(1)) THEN
                RES(I)=GET_POSITION_LOG_DIST(x(I),TABLE%min_y0, TABLE%lg)
            ELSE
                RES(I)=0
            ENDIF
        ENDDO
#endif
    ENDFUNCTION

#ifndef check_dist
    PURE FUNCTION GET_POSITION_LOG_DIST_SINGLE(x, x0, log_q) RESULT(RES)
#else
     FUNCTION GET_POSITION_LOG_DIST_SINGLE(x, x0, log_q) RESULT(RES)
#endif
         
        REAL(DP), INTENT(IN):: x, x0, log_q 
        INTEGER:: RES
        REAL(DP):: a
        a = x/x0
        RES = FLOOR((LOG(a)/log_q))+1
#ifdef check_dist
        IF (RES<1) THEN
            PRINT*, x, x0, RES 
            STOP 24
        ENDIF
#endif
    ENDFUNCTION

#ifndef check_dist
    PURE FUNCTION GET_POSITION_LOG_DIST_MANY(x, x0,  log_q) RESULT(RES)
#else
    FUNCTION GET_POSITION_LOG_DIST_MANY(x, x0,  log_q) RESULT(RES)
#endif
         
        REAL(DP), INTENT(IN):: x(:), x0,   log_q 
        INTEGER:: RES(SIZE(x))
        REAL(DP):: a(SIZE(x))
        !a = x*(q-R_ONE)/x0+R_ONE
        a = x/x0
        RES = FLOOR((LOG(a)/log_q))+1
#ifdef check_dist
        IF (ANY(RES<1)) THEN
            PRINT*, x, x0, RES 
            STOP 24
        ENDIF
#endif
    ENDFUNCTION

    PURE FUNCTION MAP_TO_SCALARS_GRID(x, TABLE) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        REAL(DP) :: RES

        REAL(DP):: a
        a = x/TABLE%min_y0
        RES = LOG(a)/TABLE%lg
    ENDFUNCTION

    PURE FUNCTION MAP_FROM_SCALARS_GRID(x, TABLE) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        REAL(DP) :: RES
        RES=EXP(x*TABLE%lg)*TABLE%min_y0

    ENDFUNCTION

    ELEMENTAL   FUNCTION GET_ANGLE_SIN_HALF(theta1,theta2,phi1,phi2) RESULT(RES)
         
        REAL(DP),INTENT(IN)::theta1,theta2,phi1,phi2
        REAL(DP)::RES
        RES=SQRT(SIN((theta1-theta2)/2.0_DP)**2+SIN(theta1)*SIN(theta2)*SIN((phi1-phi2)/2.0_DP)**2)
    ENDFUNCTION
ENDMODULE
