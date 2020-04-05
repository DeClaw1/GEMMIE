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





    INTEGER,           PARAMETER::STEP_POW=32 !IT IS SAFER  NOT TO INCREASE!!!
    REAL(DP), PUBLIC,  PARAMETER::GEOM_STEP=R_TWO**(R_ONE/STEP_POW)

    REAL(DP), PUBLIC,  PARAMETER::LOG_GEOM_STEP=LOG(R_TWO)/STEP_POW

    REAL(DP), PARAMETER ::SCALE_B0=R_ONE-R_TWO**(-7)
    REAL(DP), PARAMETER :: D_GAMMA_SCALE=0.25_DP

    REAL(DP), PUBLIC, PROTECTED :: DD=0

!    INTEGER,PARAMETER:: GAUSS_N_S_MAX=512
!    INTEGER,PARAMETER:: GAUSS_N_R_MAX=32


    INTEGER, PARAMETER :: MAX_ORDER_Y0=3
    INTEGER, PARAMETER :: MAX_ORDER_F01=3

    INTEGER, PUBLIC, PARAMETER :: MAX_ORDER_F0=ABS(MAX_ORDER_F01)

    INTEGER, PARAMETER :: CALC_FUNC=1
    INTEGER, PARAMETER :: CALC_DERIV_1=2
    INTEGER, PARAMETER :: CALC_DERIV_2=3

    INTEGER, PUBLIC, PARAMETER :: N_Q_SWITCH=5

    TYPE( TIMER_COUNTER), PUBLIC, PROTECTED :: T_A


    TYPE COMPLEX_ARRAY3
        COMPLEX(DP), ALLOCATABLE:: C(:,:,:) 
    ENDTYPE

    TYPE TABLE_FUNCTION
        INTEGER:: Nrr=-1
        COMPLEX(DP), ALLOCATABLE :: CORR_MULT(:) !CORR_MULT(Nrr)
        COMPLEX(DP), ALLOCATABLE  :: F_cos(:,:,:) !F_cos(0:MAX_ORDER_F0, Nrr,:)
        COMPLEX(DP), ALLOCATABLE  :: F_cos_der(:,:,:)!F_cos_der(0:MAX_ORDER_F0-1, Nrr, :)
        COMPLEX(DP), ALLOCATABLE  :: F_cos_der2(:,:,:)!F_cos_der2(0:MAX_ORDER_F0-2, Nrr, :)
        COMPLEX(DP), ALLOCATABLE  :: F0(:,:,:) !F_cos(0:MAX_ORDER_F0, :, Nrr)
    ENDTYPE

    TYPE GREEN_SCALARS_TABLE_TYPE
        TYPE(TABLE_STRUCTURE) :: TABLE
        TYPE(TABLE_FUNCTION), ALLOCATABLE :: TF(:) !
        INTEGER  :: TENSOR_TYPE=IE_KERNEL
        REAL(DP) :: grad_start=-R_ONE
        REAL(DP) :: grad_step=-R_ONE
        REAL(DP), ALLOCATABLE :: grad_log(:) 
        REAL(DP) :: QUADRATURE_SWITCHES(0:N_Q_SWITCH)=-R_ONE
    ENDTYPE


    PUBLIC :: TABLE_STRUCTURE, GREEN_SCALARS_TABLE_TYPE, TABLE_FUNCTION
    PUBLIC :: CREATE_TABLE_STRUCTURE, PREPARE_GREENS_SCALARS_TABLES


    PUBLIC :: SERIES_TO_TABLE_FUNC
    PUBLIC ::CALCULATE_FUNC_BY_TABLE
    PUBLIC ::CALCULATE_DERIV_1_BY_TABLE
    PUBLIC ::CALCULATE_DERIV_12_BY_TABLE


    PUBLIC :: DUMP_SCALAR
    PUBLIC :: GET_POSITION_LOG_DIST
    PUBLIC :: SET_MAX_CHUNK_SIZE

    PUBLIC :: SET_QS_BY_LAT_CMPS
    PUBLIC :: SET_QS_BY_ALL_CMPS
CONTAINS

    FUNCTION PREPARE_GREENS_SCALARS_TABLES(GRID, s, N, mpi) RESULT(GR_TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP),INTENT(IN)::s
        INTEGER, INTENT(IN) :: N
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(GREEN_SCALARS_TABLE_TYPE) :: GR_TABLE
        INTEGER:: Ngrad


        CALL CREATE_TABLE_STRUCTURE(GRID,s, N, mpi, GR_TABLE%TABLE)

        GR_TABLE%grad_start=MAX(GRID%dphi, MAXVAL(GRID%Dtheta))*D_GAMMA_SCALE
        GR_TABLE%grad_step=GR_TABLE%grad_start*SQRT(R_TWO)
        Ngrad=CEILING(MAX(DEG2RAD(GAMMA_CHANGE_DEG), R_TWO*ASIN(GR_TABLE%TABLE%max_x))  /GR_TABLE%grad_step)
        ALLOCATE(GR_TABLE%grad_log(1:Ngrad))
        GR_TABLE%grad_log(1:Ngrad)=R_ZERO

    ENDFUNCTION

    SUBROUTINE CREATE_TABLE_STRUCTURE(GRID,s, N, mpi, TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP), INTENT(IN)::s
        INTEGER,  INTENT(IN) :: N 
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(TABLE_STRUCTURE), INTENT(OUT)  :: TABLE
        REAL(DP) :: tmp, b0 
        
        IF (ALLOCATED(TABLE%MAPPER)) DEALLOCATE(TABLE%MAPPER)
        IF (ALLOCATED(TABLE%dist)) DEALLOCATE(TABLE%dist)
        ALLOCATE(TABLE%MAPPER(GRID%Ntheta,GRID%Ntheta,GRID%Nphi))

        TABLE%X_CHANGE=X_CHANGE
        TABLE%min_y0=GET_FIRST_NODE(s, GRID%dphi, MINVAL(GRID%Dtheta)) 

        TABLE%g=GEOM_STEP
        TABLE%g(2)=(GEOM_STEP)

        TABLE%lg=LOG(TABLE%g)

        CALL PREPARE_DISTRIBUTED_MAPPER(GRID, TABLE, mpi)


        tmp=0

        TABLE%max_x=MIN(TABLE%max_x+TABLE%min_step_y1*R_TWO, R_ONE)
        b0=R_ZERO

        
        CALL CREATE_INTERVALS_COS22( b0, TABLE%max_x, TABLE%min_y0, TABLE%g(1), TABLE%Y0)

        TABLE%Ny0=SIZE(TABLE%Y0)-1




        CALL LOGGER("******************* TABLE PARAMETERS ************");
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT NUMERICAL PART:          ", TABLE%g(1))
        CALL PRINT_CALC_NUMBER("POLYNOMIAL ORDER AT NUMERICAL PART:          ", MAX_ORDER_F0 )
        CALL PRINT_CALC_NUMBER("NUMBER OF INTERVALS AT NUMERICAL PART:       ", TABLE%Ny0)
        

        TABLE%N=N
        TABLE%N_int0=GET_SUB_ARRAY_INDEXES(TABLE%Ny0,&
            mpi%me, mpi%comm_size)-1




    ENDSUBROUTINE

    ELEMENTAL FUNCTION GET_POSITION_ALL(x,TABLE) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER::RES
        RES=0
        IF (x<TABLE%min_x0) THEN
            RETURN
        ELSEIF (x<TABLE%max_x) THEN
            RES=INT(-(LOG(TABLE%min_x0/x))/TABLE%lg(1))+1
        ELSE
            RES=INT(-(LOG(TABLE%min_y1/x))/TABLE%lg(2))+1
            RES=-RES
        ENDIF
    ENDFUNCTION



    SUBROUTINE SERIES_TO_TABLE_FUNC( SERIES,  GR_TABLE, mpi)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        
        INTEGER, PARAMETER :: Ng_a=1024

        COMPLEX(DP)::Sy(0:MAX_ORDER_Y0)
        INTEGER::I, J, Jfunc, Ir
        COMPLEX (DP) :: C_Y0(1:SERIES(1)%Nterms, 0:MAX_ORDER_Y0)
        COMPLEX(DP)  :: B_CORR(0:MAX_ORDER_Y0, MAXVAL(SERIES(:)%Nrr) , SIZE(SERIES))
        COMPLEX(DP)  :: B2(0:MAX_ORDER_Y0) 
        REAL(DP), ALLOCATABLE  :: s_set(:,:)
        
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0,&
                Ny0=>GR_TABLE%TABLE%Ny0,&
                N_int0=>GR_TABLE%TABLE%N_int0,&
                N=>SERIES(1)%Nterms,&
                Ns=>SIZE(SERIES)&
                &)
            CALL GET_S_DATA(SERIES, GR_TABLE, s_set)

            IF (ALLOCATED(GR_TABLE%TF)) DEALLOCATE(GR_TABLE%TF)
            ALLOCATE(GR_TABLE%TF(Ns))
            

            DO Jfunc=1, Ns
                GR_TABLE%TF(Jfunc)%Nrr=SERIES(Jfunc)%Nrr
                ALLOCATE(GR_TABLE%TF(Jfunc)%F0(0:MAX_ORDER_F0,0:Ny0-1,&
                    GR_TABLE%TF(Jfunc)%Nrr))
                ALLOCATE(GR_TABLE%TF(Jfunc)%CORR_MULT(&
                    GR_TABLE%TF(Jfunc)%Nrr))
                GR_TABLE%TF(Jfunc)%F0=C_ZERO

                DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                    GR_TABLE%TF(Jfunc)%CORR_MULT(Ir)=SERIES(Jfunc)%A_CORR(Ir)%A
                ENDDO
            ENDDO

            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I, J, Jfunc, Ir, C_Y0, Sy)
            !$OMP DO SCHEDULE(GUIDED)
            DO I=N_int0(1), N_int0(2)
                C_Y0=PROCESS_LEG_POLS_TYPE2(Y0(I),Y0(I+1), N, MAX_ORDER_Y0, 1)

!#define old_a

#ifndef old_a
                B_CORR=PREPARE_ALL_ASYMP_PARTS(Ng_a, Y0(I:I+1), s_set, SERIES)
#endif

                DO Jfunc=1, Ns 
                    DO Ir=1, SERIES(J)%Nrr
                        DO J=0, MAX_ORDER_Y0
                            Sy(J)=SUM(SERIES(Jfunc)%S(:,Ir)*C_Y0(:,J))
                        ENDDO
#ifdef old_a
                        B2=PREPARE_ASYMPOTIC_PART2(Y0(I:I+1), MAX_ORDER_Y0,&
                                SERIES(Jfunc)%A_CORR(Ir) )

                        Sy(0 : MAX_ORDER_Y0)= Sy(0 : MAX_ORDER_Y0)+B2
#else
                        Sy(0 : MAX_ORDER_Y0)= Sy(0 : MAX_ORDER_Y0)+&
                            B_CORR(:,Ir, Jfunc)
#endif

                        GR_TABLE%TF(Jfunc)%F0(0 : MAX_ORDER_Y0, I, Ir)=&
                            Sy(0 : MAX_ORDER_Y0)

                    ENDDO
                ENDDO
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
            
            CALL GATHER_TABLES(GR_TABLE, mpi)


            CALL LOGGER("NON CONTINIOUS SCALARS WERE COMPUTED")
            CALL SMOOTH_SCALARS(GR_TABLE)
       END ASSOCIATE

       CALL FINALIZE_TABLE_FUNCS(GR_TABLE)
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_SCALARS(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER::Jfunc, Ir,  Nspline(3), SplineInfo
        
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0,&
                Ns=>SIZE(GR_TABLE%TF)&
                &)

#define smooth_tail

#ifdef smooth_tail
            DO Jfunc=1, Ns 
                Nspline=GET_SPLINE_PARAMS(GR_TABLE, Jfunc)
                DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(1:), &
                        & GR_TABLE%TF(Jfunc)%F0(:,1:, Ir), &
                        & Nspline(1), Nspline(2), Nspline(3), &
                        SplineInfo)!, &
                ENDDO
            ENDDO

            CALL LOGGER("SCALARS WERE SMOOTHED")
#else

            DO Jfunc=1, Ns 
                Nspline=GET_SPLINE_PARAMS(GR_TABLE, Jfunc)
                DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                        GR_TABLE%TF(Jfunc)%F0(Nspline(3)+1:,1:, Ir)=C_ZERO
                ENDDO
            ENDDO
#endif

       END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE GET_S_DATA( SERIES,  GR_TABLE,  s_set)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        REAL(DP), ALLOCATABLE, INTENT(OUT)  :: s_set(:,:)
        INTEGER :: Nrr, I1, I2,l, Jfunc, Nr1, Nr2
        ASSOCIATE(&
                Ns=>SIZE(SERIES)&
                &)
            Nrr=MAXVAL(SERIES(:)%Nrr)
            IF (GR_TABLE%TENSOR_TYPE==IE_KERNEL) THEN
                Nr1=SQRT_INT(Nrr)
                IF (Nr1 < 0) THEN
                    PRINT*, "SOMETHING GOES WRONG ...", "IN", __FILE__, "AT", __LINE__
                    PRINT*, Nrr, Nr1 
                    STOP 43
                ENDIF
                Nr2=Nr1
            ELSEIF(GR_TABLE%TENSOR_TYPE==RC_EH_KERNEL) THEN
                Nr1=Nrr
                Nr2=1
            ELSE
            ENDIF

            ALLOCATE(s_set(Nr1, Nr2))

            DO Jfunc=1, Ns
                IF (SERIES(Jfunc)%Nrr==Nrr) THEN
                    DO I2=1, Nr2
                        DO I1=1, Nr1
                            l=I1+Nr1*(I2-1)
                            s_set(I1, I2)=SERIES(Jfunc)%A_corr(l)%s
                        ENDDO
                    ENDDO
                    EXIT
                ENDIF
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_TABLE_FUNCS(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER::I, J, Jfunc, Ir
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0,&
                Ny0=>GR_TABLE%TABLE%Ny0,&
                N_int0=>GR_TABLE%TABLE%N_int0,&
                Ns=>SIZE(GR_TABLE%TF),&
                TF=>GR_TABLE%TF&
                &)

            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Jfunc, I, Ir, J)
            !$OMP DO SCHEDULE(GUIDED)
            DO Jfunc=1, Ns 
                ALLOCATE(GR_TABLE%TF(Jfunc)%F_cos(0:MAX_ORDER_F0,&
                    TF(Jfunc)%Nrr, 0:Ny0-1))
                ALLOCATE(GR_TABLE%TF(Jfunc)%F_cos_der(0:MAX_ORDER_F0-1,&
                    TF(Jfunc)%Nrr, 0:Ny0-1))
                ALLOCATE(GR_TABLE%TF(Jfunc)%F_cos_der2(0:MAX_ORDER_F0-2,&
                    TF(Jfunc)%Nrr, 0:Ny0-1))

                DO I=0, Ny0-1
                    DO Ir=1, TF(Jfunc)%Nrr
                        IF (MAX_ORDER_F0==3) THEN 
                            GR_TABLE%TF(Jfunc)%F_cos(:,Ir, I)=POL_LEG3_TO_POL_MONOM2(&
                                &GR_TABLE%TF(Jfunc)%F0(:,I, Ir),Y0(I), Y0(I+1) )
                        ELSE
                            GR_TABLE%TF(Jfunc)%F_cos(:,Ir, I)=POL_LEG5_TO_POL_MONOM2(&
                                &GR_TABLE%TF(Jfunc)%F0(:,I, Ir),Y0(I), Y0(I+1) )
                        ENDIF

                        DO J=1, MAX_ORDER_F0
                            GR_TABLE%TF(Jfunc)%F_cos_der(J-1, Ir, I)=-GR_TABLE%TF(Jfunc)%F_cos(J, Ir, I)*J
                        ENDDO

                        DO J=1, MAX_ORDER_F0-1
                            GR_TABLE%TF(Jfunc)%F_cos_der2(J-1, Ir, I)=-GR_TABLE%TF(Jfunc)%F_cos_der(J, Ir, I)*J
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
            !$OMP ENDDO
            !$OMP ENDPARALLEL
        END ASSOCIATE
    ENDSUBROUTINE

    FUNCTION PREPARE_ASYMPOTIC_PART2(Y, M_order, A_CORR) RESULT(RES)
        REAL(DP), INTENT(IN) :: Y(2)
        INTEGER, INTENT(IN) :: M_order 
        TYPE (ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        COMPLEX(DP) :: C(0:3,1:3)
        COMPLEX(DP)::RES(0:M_order )
        COMPLEX(DP) :: CS(0:M_order)
        REAL(DP) :: TMP(0:3,0:3)
        INTEGER :: J
        RES=C_ZERO
      
        C=A_CORR%CORR!+A_CORR%CORR_SMALL
        SELECT CASE (A_CORR%ASYMP_TYPE) 
        CASE(ASYMP_TYPE_0)
            RETURN
        CASE(ASYMP_TYPE_1_0)
            TMP(0:M_order,0:0)=EXPAND_ASYMP_1_MANY(Y(1), Y(2), R_ZERO, 0, M_order)
            RES =A_CORR%A* TMP(0:M_order,0)
        CASE(ASYMP_TYPE_1)
            TMP=EXPAND_ASYMP_1_MANY(Y(1), Y(2), A_CORR%s, 3, 3)
            DO J=0,  M_order
                CS(J)=SUM(TMP(J,0:2)*C(0:2, ASYMP_POW_1))
            ENDDO
            RES=CS
        CASE(ASYMP_TYPE_2)
            TMP=EXPAND_ASYMP_2_MANY(Y(1), Y(2), A_CORR%s, 3, 3)
            DO J=0,  M_order
                CS(J)=SUM(TMP(J,0:3)*C(0:3,ASYMP_POW_0))
            ENDDO
            RES=CS

        CASE(ASYMP_TYPE_3)
            TMP=EXPAND_ASYMP_3_MANY(Y(1), Y(2), A_CORR%s, 3, 3)
            DO J=0,  M_order
                CS(J)=SUM(TMP(J,0:3)*C(0:3, ASYMP_POW_p1))
            ENDDO
            RES=CS
        CASE(ASYMP_TYPE_1_2)
            TMP=EXPAND_ASYMP_1_MANY(Y(1), Y(2), A_CORR%s, 3, 3)
            DO J=0,  M_order
                CS(J)=SUM(TMP(J,0:3)*C(0:3, ASYMP_POW_1))
            ENDDO
            RES=CS
            TMP=EXPAND_ASYMP_2_MANY(Y(1), Y(2), A_CORR%s, 3, 3)
            DO J=0,  M_order
                CS(J)=SUM(TMP(J,0:3)*C(0:3,ASYMP_POW_0))
            ENDDO
            RES=RES+CS
        CASE(ASYMP_TYPE_1_2_3)
            TMP=EXPAND_ASYMP_1_MANY(Y(1), Y(2), A_CORR%s, 3, 3)
            DO J=0,  M_order
                CS(J)=SUM(TMP(J,0:2)*C(0:2, ASYMP_POW_1))
            ENDDO
            RES=CS
            TMP=EXPAND_ASYMP_2_MANY(Y(1), Y(2), A_CORR%s, 3, 3)
            DO J=0,  M_order
                CS(J)=SUM(TMP(J,0:3)*C(0:3,ASYMP_POW_0))
            ENDDO
            RES=RES+CS
            TMP=EXPAND_ASYMP_3_MANY(Y(1), Y(2), A_CORR%s, 3, 3)
            DO J=0,  M_order
                CS(J)=SUM(TMP(J,0:3)*C(0:3,ASYMP_POW_p1))
            ENDDO

            RES=RES+CS
        CASE DEFAULT 
            RES=C_ZERO
        ENDSELECT
        IF (A_CORR%ASYMP_TYPE==IE_RR_ASYMP) RES(0)=RES(0)+A_CORR%A0
    ENDFUNCTION


    FUNCTION PREPARE_ALL_ASYMP_PARTS(N, Y, s,  SERIES) RESULT(RES)
        INTEGER, INTENT(IN) :: N
        REAL(DP), INTENT(IN) :: Y(2)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
        REAL(DP), INTENT(IN)  ::s(:,:)

        INTEGER, PARAMETER :: P_max=3
        INTEGER, PARAMETER :: PS_max=3
        INTEGER, PARAMETER :: NF=3
        REAL(DP) :: C(0:P_max, 0:PS_max, 1:NF )
        INTEGER :: Ir1, Ir2, Jfunc
        INTEGER :: l
        COMPLEX(DP)::RES(0:MAX_ORDER_Y0,SIZE(s), SIZE(SERIES))
        RES=C_ZERO
        ASSOCIATE(Nr1=>SIZE(s,1), Nr2=>SIZE(s,2))
            DO Ir2=1, Nr2
                DO Ir1=1, Nr1
                    !PRINT*, Y, s(Ir1, Ir2)
                    CALL GET_LEG_COEFFS_FOR_ASYMPTOTICS(N,Y(1), Y(2), s(Ir1,Ir2), C)
                    DO Jfunc=1, SIZE(SERIES)
                        IF (SERIES(Jfunc)%Nrr==(Nr1*Nr2)) THEN
                            l=Ir1+Nr1*(Ir2-1)
                            RES(:, l, Jfunc)=PREPARE_ASYMPOTIC_PART_FOR_FUNC(C,&
                                SERIES(Jfunc)%A_CORR(l))
                        ELSEIF (SERIES(Jfunc)%Nrr==(Nr2*(Nr2+1))/2 .AND. Ir1 <= Ir2) THEN
                            l=Ir1+(Ir2*(Ir2-1))/2
                            RES(:, l, Jfunc)=PREPARE_ASYMPOTIC_PART_FOR_FUNC(C,&
                                SERIES(Jfunc)%A_CORR(l))
                        ELSE
                            PRINT*, "SOMETHING GOES WRONG ...", "IN", __FILE__, "AT", __LINE__
                            PRINT*, SERIES(Jfunc)%Nrr, Nr1, Nr2
                            STOP 43
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION PREPARE_ASYMPOTIC_PART_FOR_FUNC(C, A_CORR) RESULT(RES)
        REAL(DP) :: C(0:, 0:, ASYMP_POW_1: )
        TYPE (ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        COMPLEX(DP)::RES(0: MAX_ORDER_Y0 )

        INTEGER :: J
        RES=C_ZERO

        SELECT CASE (A_CORR%ASYMP_TYPE) 
        CASE(ASYMP_TYPE_0)
            RETURN
        CASE(ASYMP_TYPE_1_0)
            RES =A_CORR%A* C(0, 0:MAX_ORDER_Y0, ASYMP_POW_1)
        CASE(ASYMP_TYPE_1)
            DO J=0,  MAX_ORDER_Y0
                RES(J)=SUM(C(:, J, ASYMP_POW_1)*A_CORR%CORR(:,ASYMP_POW_1))
            ENDDO
        CASE(ASYMP_TYPE_2)
            DO J=0,  MAX_ORDER_Y0
                RES(J)=SUM(C(:, J, ASYMP_POW_0)*A_CORR%CORR(:,ASYMP_POW_0))
            ENDDO

        CASE(ASYMP_TYPE_3)
            RES(J)=SUM(C(:, J, ASYMP_POW_p1)*A_CORR%CORR(:,ASYMP_POW_p1))
        CASE(ASYMP_TYPE_1_2)
            DO J=0,  MAX_ORDER_Y0
                RES(J)=SUM(C(:, J, ASYMP_POW_1)*A_CORR%CORR(:,ASYMP_POW_1))
                RES(J)=RES(J)+SUM(C(:, J, ASYMP_POW_0)*A_CORR%CORR(:,ASYMP_POW_0))
            ENDDO
        CASE(ASYMP_TYPE_1_2_3)
            DO J=0,  MAX_ORDER_Y0
                RES(J)=SUM(C(:,J, ASYMP_POW_1)*A_CORR%CORR(:,ASYMP_POW_1))
                RES(J)=RES(J)+SUM(C(:, J, ASYMP_POW_0)*A_CORR%CORR(:,ASYMP_POW_0))
                RES(J)=RES(J)+SUM(C(:, J, ASYMP_POW_p1)*A_CORR%CORR(:,ASYMP_POW_p1))
            ENDDO
        CASE DEFAULT 
            RES=C_ZERO
        ENDSELECT

        IF (A_CORR%ASYMP_TYPE==IE_RR_ASYMP) RES(0)=RES(0)+A_CORR%A0

!        IF (A_CORR%ASYMP_TYPE==IE_RR_ASYMP) PRINT*,  RES(0)
    ENDFUNCTION

    FUNCTION GET_SPLINE_ORDER_NUM_PART(GR_TABLE, Itf) RESULT(RES)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        INTEGER:: RES
        RES=MAX_ORDER_F01
        SELECTCASE (GR_TABLE%TENSOR_TYPE)
            CASE(IE_KERNEL)
                IF (Itf==IE_LT .OR. Itf==IE_LP ) RES=0
                IF (Itf==IE_LR ) RES=MIN(3, RES)
                IF (Itf==IE_RR)  RES=-1
            CASE(RC_EH_KERNEL)
                IF (Itf==RC_E_LR ) RES=MIN(3, RES)
                IF (Itf==RC_E_RL ) RES=MIN(3, RES)
                IF (Itf==RC_E_RL ) RES=-1
                IF (Itf==RC_E_LT ) RES=MIN(3, RES)
                IF (Itf==RC_H_LT ) RES=MIN(3, RES)
                IF (Itf==RC_H_LP ) RES=MIN(3, RES)
            CASE DEFAULT
        ENDSELECT
    ENDFUNCTION

    FUNCTION GET_SPLINE_PARAMS(GR_TABLE, Itf) RESULT(RES)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        INTEGER:: RES(3)
        SELECTCASE (GR_TABLE%TENSOR_TYPE)
            CASE(IE_KERNEL)
                RES=[MAX_ORDER_Y0, MAX_ORDER_F01, MIN(MAX_ORDER_F01-1,2) ]
                IF (Itf==IE_LR )  RES(3)=1
                IF (Itf==IE_RR)   RES(3)=0
            CASE(RC_EH_KERNEL)

                RES=[1, MAX_ORDER_F01, MIN(MAX_ORDER_F01-1,2) ]
                IF (Itf==RC_E_LR ) RES=[1, 2, 1] 
                IF (Itf==RC_E_RL ) RES=[1, 2, 1]
                IF (Itf==RC_E_RR ) RES=[1, 1, 0]
                
                IF (Itf==RC_H_RL ) RES=[1, 2, 1]
                IF (Itf==RC_H_LT ) RES=[MAX_ORDER_Y0, MAX_ORDER_F01, MIN(MAX_ORDER_F01-1,2) ]
                IF (Itf==RC_H_LP ) RES=[MAX_ORDER_Y0, MAX_ORDER_F01, MIN(MAX_ORDER_F01-1,2) ]
                IF (Itf==RC_H_RL ) RES=[1, 2, 1]
            CASE DEFAULT
        ENDSELECT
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

    SUBROUTINE DUMP_SCALAR(GR_TABLE,Itf,fname)
        USE IO_UTILITIES 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER, PARAMETER::NN=10
        REAL(DP)::x(NN), xa(NN), s, x1, angle(0:GR_TABLE%TABLE%Ny0)
        INTEGER::U,I, K, II(NN), Jr
        COMPLEX(DP)::v(NN, GR_TABLE%TF(Itf)%Nrr,0:2)
        U=OPEN_FOR_WRITE(".",fname)
        Jr=1
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF(Itf))
            angle=ASIN(SQRT( TABLE%Y0/R_TWO))*R_TWO
            DO K=1, GR_TABLE%TABLE%Ny0-1
                s=(angle(K+1)-angle(K))/(NN+1)
                x1=angle(K)
                xa=[(x1+s*I, I=1, NN)]
                x=SIN(xa/R_TWO)

                II=GET_POSITION_LOG_DIST(x,TABLE%min_y0,TABLE%g(1), TABLE%lg(1))
                v=CALCULATE_FUNC_AND_DERIVS_BY_TABLE(II, x, TF)
                DO I=1,NN
                    WRITE(UNIT=U, FMT='(7ES20.10E3)') xa(I), v(I, Jr,0), v(I, Jr,1), v(I, Jr,2)
                ENDDO
            ENDDO
            CLOSE(U)
        ENDASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE SET_QS_BY_LAT_CMPS(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER :: I, Nr
        Nr=GR_TABLE%TF(1)%Nrr
        GR_TABLE%grad_log=R_ZERO
        GR_TABLE%QUADRATURE_SWITCHES=-R_ONE
        SELECTCASE( GR_TABLE%TENSOR_TYPE)
        CASE(IE_KERNEL)
            DO I=IE_LP, IE_LT
                CALL GET_SCALAR_GRAD_LOG(GR_TABLE, I)
            ENDDO
        CASE(RC_EH_KERNEL)
            DO I=RC_E_LP, RC_E_LT
                CALL GET_SCALAR_GRAD_LOG(GR_TABLE, I)
            ENDDO
            DO I=RC_H_LP, RC_H_LT
                CALL GET_SCALAR_GRAD_LOG(GR_TABLE, I)
            ENDDO
            CALL GET_SCALAR_GRAD_LOG(GR_TABLE, RC_H_RL)
        ENDSELECT
        DO I=1, N_Q_SWITCH
           ! GR_TABLE%QUADRATURE_SWITCHES(I)=&
           !     MAXVAL(GR_TABLE%QUADRATURE_SWITCHES(I-1:I))
        ENDDO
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
            I=1
            F_type=FUNC_OR_DER(GR_TABLE, Itf)
            x1=GR_TABLE%grad_start
            x=SIN(x1/R_TWO)
            QS(1)=MAX(QS(1),x)
            xx=x
            II=GET_POSITION_LOG_DIST(xx,TABLE%min_y0,TABLE%g(1), TABLE%lg(1))
            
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
                II=GET_POSITION_LOG_DIST(xx,TABLE%min_y0,TABLE%g(1), TABLE%lg(1))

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

    FUNCTION N_BY_GRAD_LOG(alpha) RESULT(RES)
        REAL(DP), INTENT(IN):: alpha
        INTEGER :: RES
        RES=5
        IF (alpha >0.0625) RES=4
        IF (alpha >1) RES=3
        IF (alpha >4 ) RES=2
    ENDFUNCTION

    FUNCTION CALCULATE_FUNC_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES( SIZE(x), FT%Nrr)
        COMPLEX(DP)::TMP(FT%Nrr, SIZE(x))
        INTEGER:: I
        REAL(DP) ::y
        IF (MAX_ORDER_F0==3) THEN
            DO I=1,SIZE(II)
                y=R_TWO*x(I)**2
                TMP(:, I)=POL_HORNER3(FT%Nrr, FT%F_cos(:, :, II(I)), y)
            ENDDO
        ELSE
            DO I=1,SIZE(II)
                y=R_TWO*x(I)**2
                TMP(:, I)=POL_HORNER5(FT%Nrr, FT%F_cos(:, :, II(I)), y)
            ENDDO
        ENDIF
        RES=TRANSPOSE(TMP)
    ENDFUNCTION

    FUNCTION CALCULATE_DERIV_1_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr)
        COMPLEX(DP)::TMP(FT%Nrr, SIZE(x))
        INTEGER:: I
        REAL(DP) ::y
        IF (MAX_ORDER_F0==3) THEN
            DO I=1,SIZE(II)
                y=R_TWO*x(I)**2
                TMP(:, I)=POL_HORNER2(FT%Nrr, FT%F_cos_der(:, :, II(I)),y)
            ENDDO
        ELSE
            DO I=1,SIZE(II)
                y=R_TWO*x(I)**2
                TMP(:, I)=POL_HORNER4(FT%Nrr, FT%F_cos_der(:, :, II(I)),y)
            ENDDO
        ENDIF
        RES=TRANSPOSE(TMP)
    ENDFUNCTION

    FUNCTION CALCULATE_DERIV_12_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr,1:2)
        COMPLEX(DP)::TMP(FT%Nrr, SIZE(x),1:2)
        INTEGER:: I
        REAL(DP) ::y
        IF (MAX_ORDER_F0==3) THEN
            DO I=1,SIZE(II)
                y=R_TWO*x(I)**2
                TMP(:, I,1)=POL_HORNER2(FT%Nrr, FT%F_cos_der (:, :, II(I)),y)
                TMP(:, I,2)=POL_HORNER1(FT%Nrr, FT%F_cos_der2(:, :, II(I)),y)
            ENDDO
        ELSE
            DO I=1,SIZE(II)
                y=R_TWO*x(I)**2
                TMP(:, I,1)=POL_HORNER4(FT%Nrr, FT%F_cos_der (:, :, II(I)),y)
                TMP(:, I,2)=POL_HORNER3(FT%Nrr, FT%F_cos_der2(:, :, II(I)),y)
            ENDDO
        ENDIF
        RES(:,:,1)=TRANSPOSE(TMP(:,:,1))
        RES(:,:,2)=TRANSPOSE(TMP(:,:,2))
    ENDFUNCTION

    FUNCTION CALCULATE_FUNC_AND_DERIVS_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr, 0:2)
        COMPLEX(DP)::TMP(FT%Nrr, SIZE(x), 0:2)
        INTEGER:: I
        REAL(DP) ::y
        IF (MAX_ORDER_F0==3) THEN
            DO I=1,SIZE(II)
                y=R_TWO*x(I)**2
                TMP(:, I, 0)=POL_HORNER3(FT%Nrr, FT%F_cos     (:, :, II(I)),y)
                TMP(:, I, 1)=POL_HORNER2(FT%Nrr, FT%F_cos_der (:, :, II(I)),y)
                TMP(:, I, 2)=POL_HORNER1(FT%Nrr, FT%F_cos_der2(:, :, II(I)),y)
            ENDDO
        ELSE
            DO I=1,SIZE(II)
                y=R_TWO*x(I)**2
                TMP(:, I, 0)=POL_HORNER5(FT%Nrr, FT%F_cos     (:, :, II(I)),y)
                TMP(:, I, 1)=POL_HORNER4(FT%Nrr, FT%F_cos_der (:, :, II(I)),y)
                TMP(:, I, 2)=POL_HORNER3(FT%Nrr, FT%F_cos_der2(:, :, II(I)),y)
            ENDDO
        ENDIF
        RES(:,:,0)=TRANSPOSE(TMP(:,:,0))
        RES(:,:,1)=TRANSPOSE(TMP(:,:,1))
        RES(:,:,2)=TRANSPOSE(TMP(:,:,2))
    ENDFUNCTION








    SUBROUTINE CREATE_INTERVALS_COS22( min_x, max_x, min_step,g, X, X2)
        REAL(DP),INTENT(INOUT) :: min_x, min_step
        REAL(DP),INTENT(IN)::  max_x,  g
        REAL(DP),ALLOCATABLE,INTENT(OUT)::X(:)
        REAL(DP), ALLOCATABLE, INTENT(OUT), OPTIONAL::X2(:)
        INTEGER::N,I, N1(1)
        REAL(DP):: log_g, s, u0, x1, x11(1)
        log_g=LOG(g)
        x1=max_x-min_x
        IF (x1<=EPSILON(R_ONE)) RETURN
        x11=x1
        N1=GET_POSITION_LOG_DIST(x11,  min_step, g, log_g)+1
        N=N1(1)
        ALLOCATE(X(0:N))

        u0=min_step*(g**(N)-R_ONE)/(g-R_ONE)+min_x
        IF (u0 > R_ONE ) THEN 
            IF (min_x-(u0-R_ONE) > R_ZERO ) THEN
                min_x=min_x-(u0-R_ONE)
            ELSE
                min_step=min_step*max_x/u0
            ENDIF 
        ENDIF

        X(0)=min_x
        s=min_step
        DO I=1,N
            X(I)=X(I-1)+s
            s=s*g
        ENDDO
        X(N)=max_x

        IF (MAXVAL(X)>R_ONE) THEN
            DO I=0,N
                IF (X(I)>R_ONE) PRINT*, I, X(I)
            ENDDO
        ENDIF

        IF (PRESENT(X2)) THEN
            ALLOCATE(X2(0:N-1))
            X2=(X(1:N)+X(0:N-1))/R_TWO
            X2=R_TWO*X2**2
        ENDIF
        X=R_TWO*X**2
    ENDSUBROUTINE

    FUNCTION GET_FIRST_NODE(s, dtheta, dphi) RESULT(RES)
        REAL(DP),INTENT(IN)::s,dtheta,dphi
        REAL(DP)::RES
        RES=1e-10_DP*MIN(dtheta/DEG2RAD(R_ONE),&
            &dphi/DEG2RAD(R_ONE),s/1.5696e-4_DP)
    ENDFUNCTION



    SUBROUTINE GATHER_TABLES(GR_TABLE, mpi)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: I, Ir
        DO I=1, SIZE(GR_TABLE%TF)
            DO Ir=1, SIZE(GR_TABLE%TF(I)%F0,3)
                CALL GATHER_ARRAY(GR_TABLE%TF(I)%F0(:,:,Ir),mpi)
            ENDDO
        ENDDO
    ENDSUBROUTINE


    FUNCTION GET_NTHETA_R_MAX(GRID, Itheta_s) RESULT(RES)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        INTEGER, INTENT(IN) :: Itheta_s
        INTEGER:: RES
        RES=Itheta_s
        IF (GRID%Ntheta_obs>0) RES=GRID%Ntheta_obs
    ENDFUNCTION

    FUNCTION SQRT_INT(N) RESULT(M)
            INTEGER, INTENT(IN):: N
            INTEGER :: M
            INTEGER :: M1, M2, M0
            M=-1
            IF (N<0) RETURN
            M0=INT(SQRT(REAL(N,DP)),KIND(M))
            M1=M0-1
            M2=M0+1
            IF (M0**2==N) THEN
                M=M0
            ELSEIF (M1**2==N) THEN
                M=M1
            ELSEIF (M2**2==N) THEN
                M=M2
            ENDIF
    ENDFUNCTION

END MODULE  TABLE_FUNCTIONS
