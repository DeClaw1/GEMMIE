MODULE  TABLE_FUNCTIONS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE SERIES_ASYMPTOTICS
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE GAUSS_INTEGRATION_MODULE

    USE Lateral_Integration_Utilities

    USE EXPAND_GREEN_SCALARS_MODULE

    USE LEGENDRE_SPLINES_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE TIMER_MODULE

    USE MAPPERS_MODULE
    IMPLICIT NONE
    PRIVATE


    INTEGER,           PARAMETER::STEP_POW=64 !IT IS SAFER  NOT TO INCREASE!!!
    REAL(DP), PUBLIC,  PARAMETER::GEOM_STEP=R_TWO**(R_ONE/STEP_POW)

    REAL(DP), PUBLIC,  PARAMETER::LOG_GEOM_STEP=LOG(R_TWO)/STEP_POW

    REAL(DP), PARAMETER ::SCALE_B0=R_ONE-R_TWO**(-7)
    REAL(DP), PARAMETER :: D_GAMMA_SCALE=1.25_DP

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
        INTEGER, ALLOCATABLE :: ASYMP_TYPE(:)
        COMPLEX(DP), ALLOCATABLE  :: CORR_MULT(:,:) 
        COMPLEX(DP), ALLOCATABLE  :: F_func_der(:,:,:,:) 
        COMPLEX(DP), ALLOCATABLE  :: F_func_der_leg(:,:,:,:) 
        COMPLEX(DP), ALLOCATABLE  :: F_antid(:,:,:,:) 
    ENDTYPE

    TYPE GREEN_SCALARS_TABLE_TYPE
        TYPE(TABLE_STRUCTURE) :: TABLE
        TYPE(TABLE_FUNCTION), ALLOCATABLE :: TF(:) !
        INTEGER  :: TENSOR_TYPE=IE_KERNEL
        REAL(DP) :: grad_start=-R_ONE
        REAL(DP) :: grad_step=-R_ONE
        REAL(DP), ALLOCATABLE :: grad_log(:) 
        REAL(DP) :: QUADRATURE_SWITCHES(0:N_Q_SWITCH)=-R_ONE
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

    INTERFACE INTEGRATE_SPLINE_WRT_ANGLE
        MODULE PROCEDURE CALCULATE_ANTID_BY_TABLE3
    ENDINTERFACE

    PUBLIC :: TABLE_STRUCTURE, GREEN_SCALARS_TABLE_TYPE, TABLE_FUNCTION
    PUBLIC :: CREATE_TABLE_STRUCTURE, PREPARE_GREENS_SCALARS_TABLES


    PUBLIC :: SERIES_TO_TABLE_FUNC
    PUBLIC ::CALCULATE_FUNC_BY_TABLE
    PUBLIC ::CALCULATE_DERIV_1_BY_TABLE
    PUBLIC ::CALCULATE_DERIV_12_BY_TABLE

    PUBLIC :: CALCULATE_BY_TABLE_IND2

    PUBLIC :: INTEGRATE_SPLINE_WRT_ANGLE
    PUBLIC :: MAP_TO_SCALARS_GRID, MAP_FROM_SCALARS_GRID
    PUBLIC :: GET_ANGLE_SIN_HALF

    PUBLIC :: DUMP_SCALAR
    PUBLIC :: GET_INTERVAL
    PUBLIC :: SET_MAX_CHUNK_SIZE

    PUBLIC :: SET_QS_BY_LAT_CMPS
    PUBLIC :: SET_QS_BY_ALL_CMPS
    PUBLIC :: TEST_SERIES,  DUMP_SCALAR_LIN

#ifdef TRUNCATED_SERIES
#define use_pow2
!#define use_pow1
#endif

!#define use_pow1
!#define check_dist

CONTAINS

    FUNCTION PREPARE_GREENS_SCALARS_TABLES(GRID, s, N, Ng_theta, Ng_phi, mpi) RESULT(GR_TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP),INTENT(IN)::s
        INTEGER, INTENT(IN) :: N, Ng_phi, Ng_theta
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(GREEN_SCALARS_TABLE_TYPE) :: GR_TABLE
        INTEGER:: Ngrad
        REAL(DP) :: d_cell


        CALL CREATE_TABLE_STRUCTURE(GRID,s, N, Ng_theta, Ng_phi,  mpi, GR_TABLE%TABLE)

        d_cell=SQRT(GRID%dphi**2+MAXVAL(GRID%Dtheta)**2)
        GR_TABLE%grad_start=GR_TABLE%TABLE%min_pol_dist
        GR_TABLE%grad_step=d_cell/SQRT(R_TWO)!GR_TABLE%TABLE%min_pol_dist*POL_CRITERIA!d_cell
        Ngrad=CEILING(R_TWO*ASIN(GR_TABLE%TABLE%max_x)  /GR_TABLE%grad_step)
        ALLOCATE(GR_TABLE%grad_log(1:Ngrad))
        GR_TABLE%grad_log(1:Ngrad)=R_ZERO

    ENDFUNCTION

    SUBROUTINE CREATE_TABLE_STRUCTURE(GRID,s, N, Ng_theta, Ng_phi, mpi, TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP), INTENT(IN)::s
        INTEGER,  INTENT(IN) :: N, Ng_phi, Ng_theta 
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(TABLE_STRUCTURE), INTENT(OUT)  :: TABLE
        REAL(DP) :: tmp 
        
        !IF (ALLOCATED(TABLE%MAPPER)) DEALLOCATE(TABLE%MAPPER)
        IF (ALLOCATED(TABLE%dist)) DEALLOCATE(TABLE%dist)
        !ALLOCATE(TABLE%MAPPER(GRID%Ntheta,GRID%Ntheta,GRID%Nphi))

        TABLE%min_y0=GET_FIRST_NODE(s, GRID, Ng_theta, Ng_phi) 

        CALL PRINTF_LOG("Min angle dist: ", TABLE%min_y0)
        TABLE%g=GEOM_STEP
        !TABLE%g(2)=(GEOM_STEP)

        TABLE%lg=LOG(TABLE%g)

        CALL PREPARE_DISTRIBUTED_MAPPER(GRID, TABLE, mpi)


        tmp=0

        TABLE%max_x=MIN(TABLE%max_x+TABLE%min_step_y1*R_TWO, R_ONE)

        
        CALL CREATE_INTERVALS( TABLE)




        CALL LOGGER("******************* TABLE PARAMETERS ************");
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT NUMERICAL PART:          ", TABLE%g)
        CALL PRINT_CALC_NUMBER("POLYNOMIAL ORDER AT NUMERICAL PART:          ", MAX_ORDER_F0 )
        CALL PRINT_CALC_NUMBER("NUMBER OF INTERVALS AT NUMERICAL PART:       ", TABLE%Ny)
        

!        TABLE%N=N
        TABLE%N_int0=GET_SUB_ARRAY_INDEXES(TABLE%Ny,&
            mpi%me, mpi%comm_size)-1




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


    SUBROUTINE TEST_INT_COS(GR_TABLE, Itf)
        USE GAUSS_INTEGRATION_MODULE
        USE TIMER_MODULE
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        INTEGER, PARAMETER :: Ng=1024 
        INTEGER, PARAMETER :: Ngr=512
        !        INTEGER, PARAMETER :: NN=500/(K+1)
        REAL(DP) :: X(Ng), W(Ng)
        REAL(DP) :: Xr(Ngr), Wr(Ngr)
        REAL(DP) ::  c, x1, x2, x3, t1, t2, t3, u1, u2
        COMPLEX(DP) :: v(Ng,1)
        COMPLEX(DP) :: A, B(1)
        COMPLEX(DP) :: SA, SB

        INTEGER :: I, II(Ng), JJ(2), KK, Js
        TYPE( TIMER_COUNTER) :: TC
        REAL(DP) :: theta1, theta2, theta_r, dphi, s, xx1(3), xx2(3) ,tt1(3), tt2(3)
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22, alpha=>GR_TABLE%TABLE%alpha, Y2=>GR_TABLE%TABLE%Y)
            theta1=R_ZERO!PI/180.0_DP
            theta2=PI/180.0_DP!*R_TWO
            dphi=R_ZERO!PI/180.0_DP
            CALL GET_GAUSS_WEIGHTS_NODES(theta1, theta2, Xr, Wr)
            SA=C_ZERO
            SB=C_ZERO
            DO I=1, Ngr
                theta_r=Xr(I)
                CALL GET_SCALE_AND_SHIFT(theta_r, dphi, c, s)
                t1=SQRT((SIN((theta1-theta_r)/R_TWO)**2+SIN(theta1)*SIN(theta_r)*SIN(dphi/R_TWO)**2))
                t2=SQRT((SIN(theta_r)*SIN(theta_r)*SIN(dphi/R_TWO)**2))
                t3=SQRT((SIN((theta1-theta_r)/R_TWO)**2+SIN(theta1)*SIN(theta_r)*SIN(dphi/R_TWO)**2))
                x1=theta1-s
                x2=R_ZERO!theta_r-s
                x3=theta2-s
!                t1=FROM_ANGLE_TO_SCALAR_ARG(-x1, c)
!                t2=FROM_ANGLE_TO_SCALAR_ARG(x2, c)
!                t3=FROM_ANGLE_TO_SCALAR_ARG(x3, c)
                !PRINT*, x1, x2, x3
                !PRINT*, t1, t2, t3, SQRT(c/R_TWO) 
                CALL GET_GAUSS_WEIGHTS_NODES(theta1, theta2, X, W)
!                CALL GET_GAUSS_WEIGHTS_NODES(x1, x2, X, W)
                X=SQRT((SIN((X-theta_r)/R_TWO)**2+SIN(X)*SIN(theta_r)*SIN(dphi/R_TWO)**2))
             !  X=FROM_ANGLE_TO_SCALAR_ARG(X, c)
                !PRINT*, MINVAL(X), MAXVAL(X)
                II=GET_INTERVAL(X,GR_TABLE%TABLE)
               ! PRINT*, MINVAL(II), MAXVAL(II)
                v=CALCULATE_BY_TABLE_IND(II, X, GR_TABLE%TF(Itf), FUNC)
                A=SUM(v(:,1)*W)
!                PRINT*, A
                SA=SA+A*Wr(I)
                B=CALCULATE_ANTID_BY_TABLE3(c, t2, t1,  GR_TABLE, Itf, FUNC)
!                PRINT*, B
                SB=SB+B(1)*Wr(I)
               B=CALCULATE_ANTID_BY_TABLE3(c, t2, t3,  GR_TABLE, Itf, FUNC)
!                PRINT*, B
                SB=SB+B(1)*Wr(I)
            ENDDO
            PRINT*, SA, SB, ABS(SB/SA-R_ONE)

        ENDASSOCIATE
    ENDSUBROUTINE


    ELEMENTAL FUNCTION FROM_SCALAR_GRID_TO_ANGLE(x,c) RESULT(RES)
        REAL(DP), INTENT(IN) :: x, c
        REAL(DP) :: RES
        RES=R_TWO*ASIN(SQRT(DIM(x,c)/R_TWO/(R_ONE-c)))
    ENDFUNCTION

    ELEMENTAL FUNCTION FROM_ANGLE_TO_SCALAR_ARG(x,c) RESULT(RES)
        REAL(DP), INTENT(IN) :: x, c
        REAL(DP) :: RES
        RES=SQRT((R_ONE-c)*SIN(x/R_TWO)**2+c/R_TWO)
    ENDFUNCTION

    SUBROUTINE SERIES_TO_TABLE_FUNC( SERIES, Nr1, Nr2, GR_TABLE, mpi)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
        INTEGER, INTENT(IN) :: Nr1, Nr2
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, PARAMETER :: Ng_a=256

        COMPLEX(DP)::Sy(0:MAX_ORDER_Y0,0:2)
        INTEGER::I, J, Jfunc, Ir, II, Ip, Nalpha
        INTEGER :: K_not_smooth
        REAL (DP) :: C_Y0(0:SERIES(1)%Nterms, 0:MAX_ORDER_Y0,0:2)
#ifndef use_pow2
        COMPLEX(DP)  :: B_CORR(0:MAX_ORDER_Y0, 0:1, Nr1*Nr2 , SIZE(SERIES))
#else
        COMPLEX(DP)  :: B_CORR(0:MAX_ORDER_Y0, 0:2, Nr1*Nr2 , SIZE(SERIES))
#endif
        REAL(DP) :: PW(Ng_a,0:MAX_ORDER_Y0) 
        K_not_smooth=-1
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22,&
                Ny=>GR_TABLE%TABLE%Ny,&
                N_int0=>GR_TABLE%TABLE%N_int0,&
                N=>SERIES(1)%Nterms,&
                Ns=>SIZE(SERIES)&
                &)
            Nalpha=GET_Nalpha(SERIES)

            PW=GET_P_WEIGHTS(Ng_a, MAX_ORDER_Y0)
            IF (ALLOCATED(GR_TABLE%TF)) DEALLOCATE(GR_TABLE%TF)
            ALLOCATE(GR_TABLE%TF(Ns))
            
            DO Jfunc=1, Ns
                GR_TABLE%TF(Jfunc)%Nrr=SERIES(Jfunc)%Nrr
                
                ALLOCATE(GR_TABLE%TF(Jfunc)%F_func_der(0:MAX_ORDER_F0,&
                   GR_TABLE%TF(Jfunc)%Nrr, 0:Ny-1, FUNC:DERIV_2))

                ALLOCATE(GR_TABLE%TF(Jfunc)%CORR_MULT(&
                    2, GR_TABLE%TF(Jfunc)%Nrr))

                ALLOCATE(GR_TABLE%TF(Jfunc)%ASYMP_TYPE(&
                    GR_TABLE%TF(Jfunc)%Nrr))

                GR_TABLE%TF(Jfunc)%F_func_der=C_ZERO

                DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                    GR_TABLE%TF(Jfunc)%CORR_MULT(:,Ir)=SERIES(Jfunc)%A_CORR(Ir)%A
                    GR_TABLE%TF(Jfunc)%ASYMP_TYPE(Ir)=SERIES(Jfunc)%A_CORR(Ir)%ASYMP_TYPE
                ENDDO
            ENDDO
            B_CORR=C_ZERO
            
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I, J, Jfunc, Ir, C_Y0, Sy)
            !$OMP DO SCHEDULE(GUIDED)
            DO I=N_int0(1), N_int0(2)

                C_Y0=GET_TRANSFORMATION_COEFFS(Y0(I),Y0(I+1), N, MAX_ORDER_Y0)
#ifndef TRUNCATED_SERIES
                IF (GR_TABLE%TENSOR_TYPE==IE_KERNEL) THEN 
                    CALL PREPARE_ALL_ASYMP_PARTS_PACKED(Nr1, Nalpha,PW, Y0(I:I+1), SERIES, B_CORR)
                ELSE
                    CALL PREPARE_ALL_ASYMP_PARTS_NOT_PACKED(Nr1, Nr2, Nalpha,PW, Y0(I:I+1), SERIES, B_CORR)
                ENDIF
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
                                    Sy(J,Ip)=Sy(J,Ip)+SERIES(Jfunc)%S(II,Ir)*C_Y0(II,J,Ip)
                                ENDDO HARMONICS
                            ENDDO ORDERS
                        ENDDO POWS


                        GR_TABLE%TF(Jfunc)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, FUNC)=&
                            Sy(0 : MAX_ORDER_Y0, 0)
!#define use_lap
#ifdef use_lap                        
                        GR_TABLE%TF(Jfunc)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, DERIV_1)=&
                            -LAP_DIFF(Sy(0 : MAX_ORDER_Y0, 1),Y0(I),Y0(I+1))

!                        GR_TABLE%TF(Jfunc)%F_func_der(0, Ir, I, DERIV_1)=&
!                            GR_TABLE%TF(Jfunc)%F_func_der(0, Ir, I, DERIV_1)+&
!                            SERIES(Jfunc)%A_CORR(Ir)%A0
#else
                        GR_TABLE%TF(Jfunc)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, DERIV_1)=&
                            Sy(0 : MAX_ORDER_Y0, 1)
#endif

#ifdef use_pow2
                        GR_TABLE%TF(Jfunc)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, DERIV_2)=&
                            Sy(0 : MAX_ORDER_Y0, 2)
#endif
                    ENDDO
                ENDDO
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
#ifdef fix_by_leg_eq
            IF (GR_TABLE%TENSOR_TYPE==IE_KERNEL) THEN
                DO I=N_int0(1), N_int0(2)
                    DO Ir=1, SERIES(IE_RR)%Nrr

                        GR_TABLE%TF(IE_RR2)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, FUNC)=&
                            FIX_BY_LEG_EQ_FUNC(GR_TABLE%TF(IE_RR2)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, FUNC), &
                            GR_TABLE%TF(IE_RR)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, FUNC), &
                            IE_RR2_STAB_WEIGTH, Y0(I), Y0(I+1))

                        GR_TABLE%TF(IE_RR2)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, DERIV_1)=&
                            FIX_BY_LEG_EQ_DERIV1(GR_TABLE%TF(IE_RR2)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, DERIV_1), &
                            GR_TABLE%TF(IE_RR)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, FUNC), &
                            R_ZERO, Y0(I), Y0(I+1))

                        GR_TABLE%TF(IE_RR)%F_func_der(0 , Ir, I, FUNC)=&
                            SERIES(IE_RR)%A_CORR(Ir)%A0+GR_TABLE%TF(IE_RR)%F_func_der(0 , Ir, I, FUNC)
                    ENDDO
                ENDDO
            ENDIF 
#endif
            CALL GATHER_TABLE_FUNCS(GR_TABLE, mpi)


            CALL LOGGER("NON CONTINIOUS SCALARS WERE COMPUTED")
        END ASSOCIATE
           CALL SMOOTH_SCALARS(GR_TABLE)


           CALL FINALIZE_TABLE_FUNCS(GR_TABLE)
#ifdef use_antids
           CALL PREPARE_ANTIDS(GR_TABLE, mpi)
#endif
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_SCALARS(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER::Jfunc, Ir,  Nspline(3), SplineInfo
        
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22,&
                Ns=>SIZE(GR_TABLE%TF)&
                &)

            Nspline=[3,3,2]
            DO Jfunc=1, Ns 
#ifdef fix_by_leg_eq
                IF (GR_TABLE%TENSOR_TYPE==IE_KERNEL .AND. Jfunc==IE_RR2) CYCLE
#endif
                DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
#ifndef TRUNCATED_SERIES
                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(1:), &
                        & GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, 1:, FUNC), &
                        & Nspline(1), Nspline(2), Nspline(3), &
                        SplineInfo)!, &
                        
                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(1:), &
                        & GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, 1:, DERIV_1), &
                        & Nspline(1), Nspline(2), Nspline(3), &
                        SplineInfo)
#ifdef use_pow2
                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(1:), &
                        & GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, 1:, DERIV_2), &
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
        INTEGER :: Irr

        Nalpha=-1
        DO Irr=1, SERIES(1)%Nrr
            IF (ALLOCATED(SERIES(1)%A_CORR(Irr)%alpha)) THEN
                Nalpha=MAX(Nalpha, SIZE(SERIES(1)%A_CORR(Irr)%alpha))
            ENDIF
        ENDDO 
    ENDFUNCTION

    SUBROUTINE PREPARE_ANTIDS(GR_TABLE, mpi)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER::Ic, It, J, Jfunc, Ir, K0
        REAL(DP):: C(0:3)
        REAL(DP), PARAMETER :: S_THRESHOLD=R_TWO*SIN(PI/12.0_DP)**2
        TYPE( TIMER_COUNTER) :: TC
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22, alpha=>GR_TABLE%TABLE%alpha,&
                Ny=>GR_TABLE%TABLE%Ny,&
                N_int0=>GR_TABLE%TABLE%N_int0)
            DO Jfunc=1, SIZE(GR_TABLE%TF)
                ALLOCATE(GR_TABLE%TF(Jfunc)%F_antid(&
                    0:Ny-1, 0:Ny-1, GR_TABLE%TF(Jfunc)%Nrr, FUNC:DERIV_2))
                GR_TABLE%TF(Jfunc)%F_antid=C_ZERO
            ENDDO
            CALL START_TIMER(TC)
            K0=0
            FACTOR_LOOP: DO Ic=N_int0(1), N_int0(2)
                IF (Y0(Ic)>= R_ONE) EXIT FACTOR_LOOP
                INTERVAL_LOOP: DO It=Ic, Ny-1
                    IF (DIM(Y0(It), Y0(Ic))> S_THRESHOLD)  EXIT INTERVAL_LOOP
                    C=CALCULATE_CORRECTORS_FOR_TRIG_INT(Y0(Ic), Y0(It), Y0(It+1))
                    C=-C
                    K0=K0+1
                    DO Jfunc=1, SIZE(GR_TABLE%TF)
                        DO J=FUNC,  DERIV_2
                            DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                                GR_TABLE%TF(Jfunc)%F_antid(&
                                    It, Ic, Ir, J)= SUM(GR_TABLE%TF(Jfunc)%F_func_der_leg(:,Ir,It, J)*C)
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO INTERVAL_LOOP
            ENDDO FACTOR_LOOP
            CALL STOP_TIMER(TC)
            PRINT*, "INT:", TC%T/K0
            CALL FIX_ANTID_NEAR_ZERO(GR_TABLE)
            CALL FINALIZE_ANTIDS(GR_TABLE)
            CALL GATHER_TABLE_ANTIDS(GR_TABLE, mpi)
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_ANTIDS(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER::Ic, It, J, Jfunc, Ir
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22, alpha=>GR_TABLE%TABLE%alpha,&
                Ny=>GR_TABLE%TABLE%Ny,&
                N_int0=>GR_TABLE%TABLE%N_int0)

            DO Jfunc=1, SIZE(GR_TABLE%TF)
                DO J=FUNC, DERIV_2
                    DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                        DO Ic=N_int0(1), N_int0(2)
                            DO It=Ny-2, 0, -1
                                GR_TABLE%TF(Jfunc)%F_antid(It, Ic, Ir, J)= &
                                    GR_TABLE%TF(Jfunc)%F_antid(It, Ic, Ir, J)+ &
                                    GR_TABLE%TF(Jfunc)%F_antid(It+1, Ic, Ir, J)
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
            CALL PROPAGATE_ANTID_BELOW_ZERO(GR_TABLE)

        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FIX_ANTID_NEAR_ZERO(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER:: Jfunc, Ir
        REAL(DP)::   B
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22, alpha=>GR_TABLE%TABLE%alpha,&
                Ny=>GR_TABLE%TABLE%Ny,&
                N_int0=>GR_TABLE%TABLE%N_int0)
            IF (N_int0(1)==0) THEN
                DO Jfunc=1, SIZE(GR_TABLE%TF)
                    DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                        IF (GR_TABLE%TF(Jfunc)%ASYMP_TYPE(Ir)==ASYMP_TYPE_1) THEN
                            B=INTEGRATE_ASYMP_1_NEAR_ZERO(alpha(1))
                            GR_TABLE%TF(Jfunc)%F_antid(&
                                0, 0, Ir, FUNC)=B*GR_TABLE%TF(Jfunc)%CORR_MULT(1,Ir)              
                        ENDIF
                    ENDDO
                ENDDO
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE PROPAGATE_ANTID_BELOW_ZERO(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER::Ic,  J, Jfunc, Ir
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22, alpha=>GR_TABLE%TABLE%alpha,&
                Ny=>GR_TABLE%TABLE%Ny,&
                N_int0=>GR_TABLE%TABLE%N_int0)

            DO Jfunc=1, SIZE(GR_TABLE%TF)
                DO J=FUNC, DERIV_2
                    DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                        DO Ic=MAX(1, N_int0(1)), N_int0(2)
                            GR_TABLE%TF(Jfunc)%F_antid(Ic-1, Ic, Ir, J)= &
                                GR_TABLE%TF(Jfunc)%F_antid(Ic-1, Ic-1, Ir, J)+ &
                                GR_TABLE%TF(Jfunc)%F_antid(Ic, Ic, Ir, J)- &
                                GR_TABLE%TF(Jfunc)%F_antid(Ic, Ic-1, Ir, J)
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO


        ENDASSOCIATE
    ENDSUBROUTINE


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
                ALLOCATE(GR_TABLE%TF(Jfunc)%F_func_der_leg(0:MAX_ORDER_F0,&
                   GR_TABLE%TF(Jfunc)%Nrr, 0:Ny-1, FUNC:DERIV_2))

               GR_TABLE%TF(Jfunc)%F_func_der_leg=GR_TABLE%TF(Jfunc)%F_func_der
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
#ifdef fix_by_leg_eq
            IF (GR_TABLE%TENSOR_TYPE==IE_KERNEL) THEN
                DO I=0, Ny-1
                    DO Ir=1, TF(IE_RR2)%Nrr

                        GR_TABLE%TF(IE_RR2)%F_func_der(J-1, Ir, I, DERIV_1)=C_ZERO
                        DO J=1, MAX_ORDER_F0
                            GR_TABLE%TF(IE_RR2)%F_func_der(J-1, Ir, I, DERIV_1)=&
                                -GR_TABLE%TF(IE_RR2)%F_func_der(J, Ir, I, FUNC)*J
                        ENDDO
                        GR_TABLE%TF(IE_RR2)%F_func_der(:, Ir, I, DERIV_2)=C_ZERO
                        DO J=1, MAX_ORDER_F0
                            GR_TABLE%TF(IE_RR2)%F_func_der(J-1, Ir, I, DERIV_2)=&
                                -GR_TABLE%TF(IE_RR2)%F_func_der(J, Ir, I, DERIV_1)*J
                        ENDDO
                    ENDDO
                ENDDO
            ENDIF
#endif
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE PREPARE_ALL_ASYMP_PARTS_PACKED(Nr, Nalpha, P, Y,  SERIES, B_CORR)
        INTEGER, INTENT(IN) :: Nr, Nalpha 
        REAL(DP), INTENT(IN) :: P(:,:)
        REAL(DP), INTENT(IN) :: Y(2)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
#ifndef use_pow2
        COMPLEX(DP), INTENT(OUT)::B_CORR(0:MAX_ORDER_Y0, 0:1, Nr**2, SIZE(SERIES))
#else
        COMPLEX(DP), INTENT(OUT)::B_CORR(0:MAX_ORDER_Y0, 0:2, Nr**2, SIZE(SERIES))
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

                lout=Ir2+Nr*(Ir1-1)

                B_CORR(:,:, lout, IE_LR)=PREPARE_ASYMPOTIC_PART_FOR_FUNC(C,&
                    SERIES(IE_LR)%A_CORR(lout))
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE PREPARE_ALL_ASYMP_PARTS_NOT_PACKED(Nr1, Nr2, Nalpha, P, Y,  SERIES, B_CORR)
        INTEGER, INTENT(IN) :: Nr1, Nr2, Nalpha 
        REAL(DP), INTENT(IN) :: P(:,:)
        REAL(DP), INTENT(IN) :: Y(2)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
#ifndef use_pow2
        COMPLEX(DP), INTENT(OUT)::B_CORR(0:MAX_ORDER_Y0, 0:1, Nr1*Nr2, SIZE(SERIES))
#else
        COMPLEX(DP), INTENT(OUT)::B_CORR(0:MAX_ORDER_Y0, 0:2, Nr1*Nr2, SIZE(SERIES))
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


    FUNCTION PREPARE_ASYMPOTIC_PART_FOR_FUNC(C, A_CORR, IS_IE_RR) RESULT(RES)
        REAL(DP) :: C(1:, 0:, ASYMP_TYPE_MIN:,0: )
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



    FUNCTION FUNC_OR_DER(GR_TABLE, Itf) RESULT(RES)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        INTEGER:: RES
        RES=-1
        IF (GR_TABLE%TENSOR_TYPE==IE_KERNEL ) THEN
            RES=CALC_DERIV_2
            IF (Itf==IE_RR) RES=CALC_FUNC
            IF (Itf==IE_LR) RES=CALC_DERIV_1
        ELSEIF (GR_TABLE%TENSOR_TYPE==RC_EH_KERNEL) THEN
            RES=CALC_DERIV_2
            IF (Itf==RC_E_RR) RES=CALC_FUNC
            IF (Itf==RC_E_LR .OR. Itf==RC_E_RL)   RES=CALC_DERIV_1
            IF (Itf==RC_H_LR .OR. Itf==RC_H_RL)   RES=CALC_DERIV_1
        ENDIF 
    ENDFUNCTION

    SUBROUTINE DUMP_SCALAR(GR_TABLE,Itf,fname, Ir)
        USE IO_UTILITIES 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER, OPTIONAL, INTENT(IN) :: Ir
        INTEGER, PARAMETER::NN=10
        REAL(DP)::x(NN), xa(NN), s, x1, y(NN)
        INTEGER::U,I, K, II(NN), Jr
        COMPLEX(DP)::v(NN, GR_TABLE%TF(Itf)%Nrr,0:2), vv(1), A(0:3)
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
                v=CALCULATE_FUNC_AND_DERIVS_BY_TABLE(II, x, TF)
                f1=-SIN(xa)**2*v(:,Jr,2)+R_TWO*COS(xa)*v(:,Jr,1)+TF%CORR_MULT(2,Jr)
                DO I=1,NN
                    WRITE(UNIT=U, FMT='(9ES20.10E3)') xa(I), v(I, Jr,0), v(I, Jr,1), v(I, Jr,2), f1(I)
                ENDDO
            ENDDO
        !    PRINT*,Itf,   TF%CORR_MULT(1,Jr)

            CLOSE(U)
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE DUMP_SCALAR_LIN(GR_TABLE,Itf,fname, Ir)
        USE IO_UTILITIES 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER, OPTIONAL, INTENT(IN) :: Ir
        INTEGER, PARAMETER::NN=10
        REAL(DP)::x(NN), xa(NN), s, x1, angle(0:GR_TABLE%TABLE%Ny)
        INTEGER::U,I, K, II(NN), Jr
        COMPLEX(DP)::v(NN, GR_TABLE%TF(Itf)%Nrr,0:2)
        COMPLEX(DP)::v2(NN, GR_TABLE%TF(Itf)%Nrr,0:2)
        COMPLEX(DP)::ua(NN, GR_TABLE%TF(Itf)%Nrr)
        Jr=3
        IF (PRESENT(Ir)) Jr=Ir
        IF (Jr> GR_TABLE%TF(Itf)%Nrr) RETURN
        CALL TEST_INT_COS(GR_TABLE, Itf)
        RETURN
    ENDSUBROUTINE


    SUBROUTINE SET_QS_BY_LAT_CMPS(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER :: I, Nr
        Nr=GR_TABLE%TF(1)%Nrr
        GR_TABLE%grad_log=R_ZERO
        GR_TABLE%QUADRATURE_SWITCHES=-R_ONE
        CALL GET_QUADRATURE_ORDERS_BF2(GR_TABLE)
        RETURN
!        STOP
        SELECTCASE( GR_TABLE%TENSOR_TYPE)
        CASE(IE_KERNEL)
            DO I=IE_LP, IE_LT
                CALL GET_SCALAR_GRAD_LOG(GR_TABLE, I)
            ENDDO
        CASE(RC_EH_KERNEL)
            DO I=RC_E_LP, RC_E_LT
!                CALL GET_SCALAR_GRAD_LOG(GR_TABLE, I)
            ENDDO
!            DO I=RC_H_LP, RC_H_LT
!                CALL GET_SCALAR_GRAD_LOG(GR_TABLE, I)
!            ENDDO
!            CALL GET_SCALAR_GRAD_LOG(GR_TABLE, RC_H_RL)
        ENDSELECT
        GR_TABLE%QUADRATURE_SWITCHES(N_Q_SWITCH)=R_ONE
        DO I=1, N_Q_SWITCH
        !    GR_TABLE%QUADRATURE_SWITCHES(I)=&
        !        MAXVAL(GR_TABLE%QUADRATURE_SWITCHES(I-1:I))
        ENDDO
        !GR_TABLE%QUADRATURE_SWITCHES(1:)=GR_TABLE%TABLE%max_cell_diam
    ENDSUBROUTINE

    SUBROUTINE SET_QS_BY_ALL_CMPS(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER :: I
        GR_TABLE%grad_log=R_ZERO
        GR_TABLE%QUADRATURE_SWITCHES=-R_ONE
        DO I=1, SIZE(GR_TABLE%TF)
            CALL GET_SCALAR_GRAD_LOG(GR_TABLE, I)
        ENDDO

        DO I=1, N_Q_SWITCH
            GR_TABLE%QUADRATURE_SWITCHES(I)=&
                MAXVAL(GR_TABLE%QUADRATURE_SWITCHES(I-1:I))
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_SCALAR_GRAD_LOG(GR_TABLE, Itf)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN)::  Itf
        REAL(DP)::x,  x1, xx(1)
        INTEGER:: I, Ng, II(1) , Jr, F_type
        COMPLEX(DP):: f1(1, GR_TABLE%TF(Itf)%Nrr), derivs1(1,GR_TABLE%TF(Itf)%Nrr,2)
        COMPLEX(DP)::  v1(GR_TABLE%TF(Itf)%Nrr)
        COMPLEX(DP)::  v2(GR_TABLE%TF(Itf)%Nrr)
        ASSOCIATE( step=>GR_TABLE%grad_step, alpha=>GR_TABLE%grad_log, &
                 QS=>GR_TABLE%QUADRATURE_SWITCHES, &
                 TABLE=>GR_TABLE%TABLE, &
                 TF=>GR_TABLE%TF(Itf),&
                 Nr=>GR_TABLE%TF(Itf)%Nrr&
                 )
            Ng=-1
            I=1
            F_type=FUNC_OR_DER(GR_TABLE, Itf)
            x1=GR_TABLE%grad_start
            x=SIN(x1/R_TWO)
            QS(1)=MAX(QS(1),x)
            xx=x
            II=GET_INTERVAL(xx,TABLE)
            
            IF (F_type==CALC_FUNC) THEN
                f1=CALCULATE_FUNC_BY_TABLE(II, xx, TF)
                v1=f1(1,:)
            ELSEIF (F_type==CALC_DERIV_1) THEN
                derivs1(:,:,1)=CALCULATE_DERIV_1_BY_TABLE(II, xx, TF)
                v1=derivs1(1,:,1)
            ELSEIF (F_type==CALC_DERIV_2) THEN
                derivs1=CALCULATE_DERIV_12_BY_TABLE(II, xx, TF)
                v1=derivs1(1,:,2)
            ELSE
                STOP 42
            ENDIF

            x1=x1+step
            x=SIN(x1/R_TWO)
            DO
                xx=x 
                II=GET_INTERVAL(xx,TABLE)

                IF (F_type==CALC_FUNC) THEN
                    f1=CALCULATE_FUNC_BY_TABLE(II, xx, TF)
                    v2=f1(1,:)
                ELSEIF (F_type==CALC_DERIV_1) THEN
                    derivs1(:,:,1)=CALCULATE_DERIV_1_BY_TABLE(II, xx, TF)
                    v2=derivs1(1,:,1)
                ELSEIF (F_type==CALC_DERIV_2) THEN
                    derivs1=CALCULATE_DERIV_12_BY_TABLE(II, xx, TF)
                    v2=derivs1(1,:,2)
                ENDIF

                DO Jr=1, Nr
                    IF ( ABS(v1(Jr))>TINY(x1) .AND. ABS(v2(Jr))>TINY(x1) ) THEN 
                        alpha(I)=MAX(alpha(I), ABS(LOG(ABS(v2(Jr)/v1(Jr)))))
                        Ng=N_BY_GRAD_LOG(alpha(I))
                    ELSE 
                        Ng=-1
                    ENDIF
                ENDDO
                x1=x1+step
                IF (x1 >PI) EXIT
                x=SIN(x1/R_TWO)
                IF (Ng>0)   QS(Ng)=MAX(QS(Ng),x)
                IF (x >=GR_TABLE%TABLE%max_x) EXIT
                I=I+1
                v1=v2
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE GET_QUADRATURE_ORDERS_BF2(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE

        INTEGER, PARAMETER :: Ng=1024
        INTEGER, PARAMETER :: Nq_max=SIZE(NODES_NUMBER)
        REAL(DP), PARAMETER :: Q_THRESHOLD=1e-5_DP

        REAL(DP) :: R_DIST_BY_NQ(0:Nq_max+1)
        REAL(DP) :: X(Ng), W(Ng)
        COMPLEX(DP):: F0(GR_TABLE%TF(1)%Nrr)
        COMPLEX(DP):: F1(GR_TABLE%TF(1)%Nrr)
        COMPLEX(DP):: v(Ng, GR_TABLE%TF(1)%Nrr)
        INTEGER :: I, J, II(Ng), Kq, Mq, Nq
        REAL(DP) ::   s, y1, y2
        R_DIST_BY_NQ=R_ZERO!3.0_DP*PI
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
        !            IF (MODULO(Kq,2)==1) CYCLE QUADRATURES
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
         !       IF (MODULO(NODES_NUMBER(I),2)==0) Nq=Nq+1
                    Nq=Nq+1
            ENDDO

            ALLOCATE(GR_TABLE%Q_SWITCHES(Nq+1))  
            ALLOCATE(GR_TABLE%Q_NNodes(Nq+1))

            J=0
            DO I=1, Mq
!               IF (MODULO(NODES_NUMBER(I),2)==0) THEN
                    J=J+1
                    GR_TABLE%Q_SWITCHES(J)=R_DIST_BY_NQ(I)
                    GR_TABLE%Q_NNodes(J)=NODES_NUMBER(I)
 !              ENDIF
            ENDDO

            GR_TABLE%Q_SWITCHES(Nq+1)=SIN(s/R_TWO)
            GR_TABLE%Q_SWITCHES(1)=GR_TABLE%TABLE%max_x
            GR_TABLE%Q_NNodes(Nq+1)=-1
            GR_TABLE%Q_NNodes=GR_TABLE%Q_NNodes(Nq+1:1:-1)
        ENDASSOCIATE
    ENDSUBROUTINE

    FUNCTION N_BY_GRAD_LOG(alpha) RESULT(RES)
        REAL(DP), INTENT(IN):: alpha
        INTEGER :: RES
        RES=5
        IF (alpha >0.0625) RES=4
        IF (alpha >1) RES=3
        IF (alpha >2 ) RES=2
    ENDFUNCTION

    FUNCTION CALCULATE_FUNC_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES( SIZE(x), FT%Nrr)
        RES=CALCULATE_BY_TABLE_IND(II, x, FT, FUNC)
    ENDFUNCTION

    FUNCTION CALCULATE_DERIV_1_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr)
        RES=CALCULATE_BY_TABLE_IND(II, x, FT, DERIV_1)
    ENDFUNCTION

    FUNCTION CALCULATE_DERIV_12_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr,1:2)
        RES(:,:,1) = CALCULATE_BY_TABLE_IND(II, x, FT, DERIV_1)
        RES(:,:,2) = CALCULATE_BY_TABLE_IND(II, x, FT, DERIV_2)
    ENDFUNCTION

    FUNCTION CALCULATE_FUNC_AND_DERIVS_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr, FUNC:DERIV_2)
        INTEGER:: I
        DO I=FUNC, DERIV_2
            RES(:, :, I) = CALCULATE_BY_TABLE_IND(II, x, FT, I)
        ENDDO
    ENDFUNCTION


    FUNCTION CALCULATE_BY_TABLE_IND(II, x, FT, F_kind) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        INTEGER, INTENT(IN) :: F_kind
        COMPLEX(DP)::RES( SIZE(x), FT%Nrr)
        COMPLEX(DP)::TMP(FT%Nrr, SIZE(x))
        INTEGER:: I
        REAL(DP) ::y
        !CALL START_TIMER(T_FUNC(F_kind))
        DO I=1,SIZE(II)
            y=R_TWO*x(I)**2
            TMP(:, I)=POL_HORNER3(FT%Nrr, FT%F_func_der(:,:, II(I), F_kind), y)
        ENDDO
        RES=TRANSPOSE(TMP)
        !CALL STOP_TIMER(T_FUNC(F_kind))
    ENDFUNCTION

    PURE FUNCTION CALCULATE_BY_TABLE_IND2(II, y, FT, F_kind) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::y(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        INTEGER, INTENT(IN) :: F_kind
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
    
    FUNCTION CALCULATE_ANTID_BY_TABLE_LIN(c, t1, t2, GR_TABLE, Itf, F_kind) RESULT(RES)
        REAL(DP), INTENT(IN) :: c, t1, t2
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf, F_kind
        COMPLEX(DP)::RES(GR_TABLE%TF(Itf)%Nrr)

        INTEGER     :: Imult, Isc(2)
        COMPLEX(DP) :: U(0:1, 0:1, 0:1)
        REAL(DP) :: c0, x(2), y(2), z(2)
        REAL(DP) :: x1, y1, z1
        INTEGER:: I, J1, J2, J3
        ASSOCIATE( TABLE=>GR_TABLE%TABLE, F_antid=>GR_TABLE%TF(Itf)%F_antid, &
                Nr=>GR_TABLE%TF(Itf)%Nrr,&
                Y0=>GR_TABLE%TABLE%Y22,&
                alpha=>GR_TABLE%TABLE%alpha)   
            IF (c < Y0(1)) THEN 
                Imult=0
                c0=R_ZERO
            ELSE
                c0=SQRT(c/R_TWO)
                Imult=GET_INTERVAL(c0, TABLE)
            ENDIF

            IF (t1 < TABLE%Y(1)) THEN 
                Isc(1) = 0
            ELSE
                Isc(1)=GET_INTERVAL(t1, TABLE)
            ENDIF

            Isc(2)=GET_INTERVAL(t2, TABLE)
            PRINT*, Isc
            DO I=1, Nr
                DO J3=0,1
                    DO J2=0,1
                        DO J1=0,1
                            U(J1, J2, J3)=F_antid(Isc(2)+J2, Imult+J3, I, F_kind) - &
                                F_antid(Isc(1)+J1, Imult+J3, I, F_kind)
                            PRINT*, U(J1, J2, J3)
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
            x=Y0(Isc(1):Isc(1)+1)
            y=Y0(Isc(2):Isc(2)+1)
            z=Y0(Imult:Imult+1)
            x1=R_TWO*t1**2
            y1=R_TWO*t2**2
            z1=c!R_TWO*c**2

            x=SQRT(x/R_TWO)
            y=SQRT(y/R_TWO)
            z=SQRT(z/R_TWO)
            x1=t1
            y1=t2
            z1=c0
            
            RES=CALCULATE_TRILINEAR_FUNC(x1, y1, z1, x, y, z,  U)

            
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION CALCULATE_ANTID_BY_TABLE2(c, t1, t2, GR_TABLE, Itf, F_kind) RESULT(RES)
        REAL(DP), INTENT(IN) :: c, t1, t2
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf, F_kind
        COMPLEX(DP)::RES(GR_TABLE%TF(Itf)%Nrr)


        INTEGER, PARAMETER :: MATCH_SHIFT=2

        COMPLEX(DP) :: U(0:1)
        INTEGER     :: Imult, Isc(2)
        REAL(DP) :: c0
        REAL(DP) :: x1, x2
        REAL(DP) ::  a, b, l
        INTEGER::  J1, Ir, K1, I
        ASSOCIATE( TABLE=>GR_TABLE%TABLE, F_antid=>GR_TABLE%TF(Itf)%F_antid, &
                Nr=>GR_TABLE%TF(Itf)%Nrr,&
                Y0=>GR_TABLE%TABLE%Y22,&
                Y=>GR_TABLE%TABLE%Y,&
                alpha=>GR_TABLE%TABLE%alpha)   
            K1=1
            IF (c < Y0(1)) THEN 
                Imult=0
                c0=R_ZERO
            ELSE
                c0=SQRT(c/R_TWO)
                Imult=GET_INTERVAL(c0, TABLE)
            ENDIF

            l=Y(Imult+1)-Y(Imult)
            b=(c0-Y(Imult))/l
            a=R_ONE-b
            PRINT*, Imult, a, b
            IF (t1 < Y(1)) THEN 
                Isc(1) = 0
                K1=0
            ELSE
                Isc(1)=GET_INTERVAL(t1, TABLE)
            ENDIF

            Isc(2)=GET_INTERVAL(t2, TABLE)
            PRINT*, Isc
            x1=R_TWO*t1**2
            x2=R_TWO*t2**2
            IF (Isc(1)==Isc(2)) THEN
                RES=CALC_LOCAL_INTEGRAL_OF_COS(Isc(1), x1, x2, c, GR_TABLE, Itf, F_kind)
                RETURN
            ENDIF

            IF (Isc(1)==Imult) K1=MIN(1+MATCH_SHIFT, Isc(2)-Isc(1))

            RES=CALC_LOCAL_INTEGRAL_OF_COS(Isc(2), Y0(Isc(2)), x2   , c, GR_TABLE, Itf, F_kind)

            IF (Isc(2)-Isc(1)>K1) THEN
                DO Ir=1, GR_TABLE%TF(Itf)%Nrr
                    DO J1=0,1
                        U(J1)=F_antid(Isc(2), Imult+J1, Ir, F_kind) - &
                            F_antid(Isc(1)+K1, Imult+J1, Ir, F_kind)
                        PRINT*, Isc(1)+K1, Imult+J1
                    ENDDO
                    RES(Ir)=RES(Ir)+(a*U(0)+b*U(1))
                ENDDO
            ENDIF
            IF (K1>1)  THEN
                DO J1=K1, 2, -1
                    RES=RES+CALC_LOCAL_INTEGRAL_OF_COS(Isc(1)+J1-1, Y0(Isc(1)+J1-1), Y0(Isc(1)+J1), c, GR_TABLE, Itf, F_kind)
                ENDDO
            ENDIF
            IF (K1>0) & 
                RES=RES+CALC_LOCAL_INTEGRAL_OF_COS(Isc(1), x1, Y0(Isc(1)+1), c, GR_TABLE, Itf, F_kind)
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION CALC_LOCAL_INTEGRAL_OF_COS(I, t1, t2, a, GR_TABLE, Itf, Fkind) RESULT(RES)
        INTEGER, INTENT(IN) :: I
        REAL(DP), INTENT(IN) :: t1, t2, a
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf, Fkind
        COMPLEX(DP) :: RES(GR_TABLE%TF(Itf)%Nrr)
        REAL(DP) :: C(0:3), D(0:3)
        REAL (DP) :: M_CORR(0: MAX_ORDER_Y0, 0:MAX_ORDER_Y0, 0:2)
        REAL(DP) :: x1, x2, s, l
        INTEGER :: J, Jr

        RES=C_ZERO
        IF ((ABS(t1/t2-R_ONE)<ACCURACY*100)) RETURN
        
        C=CALCULATE_CORRECTORS_FOR_TRIG_INT(a, t1, t2)
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y22)
            s=(Y0(I)+Y0(I+1))/R_TWO
            l=Y0(I+1)-Y0(I)
            x1=R_TWO*(t1-Y0(I))/l
            x2=R_TWO*(t2-Y0(I))/l
            M_CORR=GET_TRANSFORMATION_COEFFS(x1, x2, MAX_ORDER_Y0, MAX_ORDER_Y0)
            DO J=0,3
                D(J)=SUM(M_CORR(J, :, 0)*C)
            ENDDO
        ENDASSOCIATE
        DO Jr=1, GR_TABLE%TF(Itf)%Nrr
                RES(Jr)=SUM(D*GR_TABLE%TF(Itf)%F_func_der_leg(:, Jr, I, Fkind))
        ENDDO
    ENDFUNCTION

    FUNCTION CALCULATE_TRILINEAR_FUNC(x0, y0, z0, x, y, z,  U) RESULT(RES)
        REAL(DP), INTENT(IN) :: x0, y0, z0
        REAL(DP), INTENT(IN) :: x(2), y(2), z(2)
        COMPLEX(DP), INTENT(IN) :: U(0:1, 0:1, 0:1)
        COMPLEX(DP) :: RES
        REAL(DP) :: lx, ly, lz
        REAL(DP) :: a_x, a_y, a_z
        lx=x(2)-x(1)
        ly=y(2)-y(1)
        lz=z(2)-z(1)
        a_x=(x0-x(1))/lx
        a_y=(y0-y(1))/ly
        a_z=(z0-z(1))/lz
        RES=(((U(1,1,1)-U(1,1,0)-U(1,0,1)+U(1,0,0)-U(0,1,1)+U(0,1,0)+U(0,0,1)-U(0,0,0))&
            &*a_x+U(0,1,1)-U(0,1,0)-U(0,0,1)+U(0,0,0))*a_y+(U(1,0,1)-U(1,0,0)-U(0,0,1)+U&
            &(0,0,0))*a_x+U(0,0,1)-U(0,0,0))*a_z+((U(1,1,0)-U(1,0,0)-U(0,1,0)+U(0,0,0))*&
            &a_x+U(0,1,0)-U(0,0,0))*a_y+(U(1,0,0)-U(0,0,0))*a_x+U(0,0,0) 
    ENDFUNCTION

    FUNCTION CALCULATE_ANTID_BY_TABLE3(c, s1, s2, GR_TABLE, Itf, F_kind) RESULT(RES)
        REAL(DP), INTENT(IN) :: c, s1, s2
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf, F_kind
        COMPLEX(DP)::RES(GR_TABLE%TF(Itf)%Nrr)


        INTEGER, PARAMETER :: MATCH_SHIFT=5
        COMPLEX(DP) :: U(-1:2)
        INTEGER     :: Imult, Isc(2)
        REAL(DP) :: c0
        REAL(DP) :: x1, x2, t1, t2
        INTEGER::  J1, Ir, K1
        ASSOCIATE( TABLE=>GR_TABLE%TABLE, F_antid=>GR_TABLE%TF(Itf)%F_antid, &
                Nr=>GR_TABLE%TF(Itf)%Nrr,&
                Y0=>GR_TABLE%TABLE%Y22,&
                Y=>GR_TABLE%TABLE%Y,&
                alpha=>GR_TABLE%TABLE%alpha)   
            t1=MIN(s1, s2)
            t2=MAX(s1, s2)

            x1=R_TWO*t1**2
            x2=R_TWO*t2**2

            K1=1
            IF (c < Y0(1)) THEN 
                Imult=0
                c0=R_ZERO
            ELSE
                c0=SQRT(c/R_TWO)
                Imult=GET_INTERVAL(c0, TABLE)
            ENDIF

            IF (t1 < Y(1)) THEN 
                Isc(1) = 0
                K1=0
            ELSE
                Isc(1)=GET_INTERVAL(t1, TABLE)
            ENDIF
            Isc(2)=GET_INTERVAL(t2, TABLE)
            !PRINT*, "II", Imult, Isc
            IF (Isc(1)==Isc(2)) THEN
                RES=CALC_LOCAL_INTEGRAL_OF_COS(Isc(1), x1, x2, c, GR_TABLE, Itf, F_kind)
                RETURN
            ENDIF

            RES=CALC_LOCAL_INTEGRAL_OF_COS(Isc(2), Y0(Isc(2)), x2   , c, GR_TABLE, Itf, F_kind)
            IF (Imult>0) THEN

                IF (Isc(1)-Imult<MATCH_SHIFT) K1=MIN(1+MATCH_SHIFT-Isc(1)+Imult, Isc(2)-Isc(1))
                IF (Isc(2)-Isc(1)>K1) THEN
                    DO Ir=1, GR_TABLE%TF(Itf)%Nrr
                        DO J1=-1, 2
                            U(J1)=F_antid(Isc(2), Imult+J1, Ir, F_kind) - &
                                F_antid(Isc(1)+K1, Imult+J1, Ir, F_kind)
                        ENDDO
                        RES(Ir)=RES(Ir)+CUBIC_LOCAL_INTERPOLATION(c,Y0(Imult-1:Imult+2), U)
                    ENDDO
                ENDIF
                IF (K1>1)  THEN
                    DO J1=K1, 2, -1
                        RES=RES+CALC_LOCAL_INTEGRAL_OF_COS(Isc(1)+J1-1, Y0(Isc(1)+J1-1), Y0(Isc(1)+J1), c, GR_TABLE, Itf, F_kind)
                    ENDDO
                ENDIF
            ELSE
                IF ( Isc(2) < 0 .OR. Isc(1)+K1 < 0) THEN
                    CALL LOGGER_ERROR("???")
                    PRINT*, s1, s2, c
                    PRINT*, Imult, Isc, K1
                    STOP
                ENDIF    
                DO Ir=1, GR_TABLE%TF(Itf)%Nrr
                    U(0)=F_antid(Isc(2), Imult, Ir, F_kind) - &
                        F_antid(Isc(1)+K1, Imult, Ir, F_kind)
                    RES(Ir)=RES(Ir)+U(0)
                ENDDO
            ENDIF

            IF (K1>0) & 
                RES=RES+CALC_LOCAL_INTEGRAL_OF_COS(Isc(1), x1, Y0(Isc(1)+1), c, GR_TABLE, Itf, F_kind)
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION CUBIC_LOCAL_INTERPOLATION(x0, X, U) RESULT(RES)
        REAL(DP) :: x0
        REAL(DP) :: X(0:3)
        COMPLEX(DP) :: U(0:3)
        COMPLEX(DP) :: RES
        REAL(DP) :: a, l1, l3, l
        l=X(2)-X(1)
        a=(x0-X(1))/l
        l1=(X(1)-X(0))/l
        l3=(X(3)-X(2))/l

        RES = (l3*(l3*((l1*(((U(2)-U(1))*a+U(1))*l1+(U(2)-U(1))*a**2+U(1))+a*((U(0)&
            &-U(1))*a+U(1)-U(0)))*l3+l1*(l1*(((U(2)-U(1))*a+U(1))*l1+(3*U(2)-3*U(1))*a+3&
            &*U(1))+a**2*((U(1)-U(2))*a+3*U(2)-3*U(1))+2*U(1))+a*(a*((U(1)-U(0))*a-3*U(1&
            &)+3*U(0))+2*U(1)-2*U(0)))+l1*(l1*((a*((U(1)-U(2))*a+2*U(2)-2*U(1))+U(1))*l1&
            &+a*((U(1)-U(2))*a**2+3*U(2)-3*U(1))+2*U(1))+a**2*((2*U(1)-2*U(2))*a+3*U(2)-&
            &3*U(1))+U(1))+a*(a*((U(1)-U(0))*a-2*U(1)+2*U(0))+U(1)-U(0)))+l1*(l1*(a*((U(&
            &3)-U(2))*a-U(3)+U(2))*l1+a*((U(3)-U(2))*a**2-U(3)+U(2)))+a**2*((U(3)-U(2))*&
            &a-U(3)+U(2))))/(l3*(l3*(l1*(l1+1)*l3+l1*(l1*(l1+3)+2))+l1*(l1*(l1+2)+1)))

    ENDFUNCTION
    

    SUBROUTINE GET_SCALE_AND_SHIFT(theta_r, dphi, sc, shift)
        REAL(DP), INTENT(IN) :: theta_r, dphi
        REAL(DP), INTENT(OUT):: sc, shift
        REAL(DP):: w
        w=SIN(theta_r)**2*SIN(dphi)**2
        sc=w/(R_ONE+SQRT(R_ONE-w))
        shift=atan(tan(theta_r)*COS(dphi))
    ENDSUBROUTINE

    SUBROUTINE CREATE_INTERVALS(TABLE)
        TYPE( TABLE_STRUCTURE), INTENT(INOUT) :: TABLE
        REAL(DP) :: min_x, min_step
        INTEGER :: N, I
        REAL(DP)::  s 
        min_x=R_ZERO
        ASSOCIATE(log_g=>TABLE%lg, g=>TABLE%g, max_x=>TABLE%max_x,&
                min_step=>TABLE%min_y0)
            log_g=LOG(g)
            N=GET_POSITION_LOG_DIST(max_x,  min_step, g, log_g)+1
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
            ENDASSOCIATE
        ENDASSOCIATE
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
    
    SUBROUTINE GATHER_TABLE_ANTIDS(GR_TABLE, mpi)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: I, J, K
        DO I=1, SIZE(GR_TABLE%TF)
            DO J=1, GR_TABLE%TF(I)%Nrr
                DO K=FUNC, DERIV_2
                    CALL GATHER_ARRAY(GR_TABLE%TF(I)%F_antid(:, :, J, K),mpi)
                ENDDO
            ENDDO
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
#ifdef TRUNCATED_SERIES
        RES=0
        IF (x<TABLE%Y(1)) RETURN
#endif
        RES=GET_POSITION_LOG_DIST(x,TABLE%min_y0,TABLE%g, TABLE%lg)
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
        RES=GET_POSITION_LOG_DIST(x,TABLE%min_y0,TABLE%g, TABLE%lg)
        DO I=1, SIZE(x)
            RES(I)=MIN(RES(I),TABLE%Ny-1)
        ENDDO
#else
        DO I=1, SIZE(x)
            IF (x(I) >= TABLE%Y(1)) THEN
                RES(I)=GET_POSITION_LOG_DIST(x(I),TABLE%min_y0,TABLE%g, TABLE%lg)
            ELSE
                RES(I)=0
            ENDIF
        ENDDO
#endif
    ENDFUNCTION

#ifndef check_dist
    PURE FUNCTION GET_POSITION_LOG_DIST_SINGLE(x, x0,  q, log_q) RESULT(RES)
#else
     FUNCTION GET_POSITION_LOG_DIST_SINGLE(x, x0,  q, log_q) RESULT(RES)
#endif
        REAL(DP), INTENT(IN):: x, x0,  q, log_q 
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
    PURE FUNCTION GET_POSITION_LOG_DIST_MANY(x, x0,  q, log_q) RESULT(RES)
#else
    FUNCTION GET_POSITION_LOG_DIST_MANY(x, x0,  q, log_q) RESULT(RES)
#endif
        REAL(DP), INTENT(IN):: x(:), x0,  q, log_q 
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
