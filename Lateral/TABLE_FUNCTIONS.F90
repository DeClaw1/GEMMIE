MODULE  TABLE_FUNCTIONS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE SERIES_ASYMPTOTICS
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE ANALYTICAL_INTEGRATION_MODULE, ONLY: MAX_COS_ORDER,&
        CONVERT_COEFFS_FOR_G_CMP , G_COEFFS_LEN

    USE Lateral_Integration_Utilities

    USE EXPAND_GREEN_SCALARS_MODULE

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

    INTEGER,PARAMETER:: GAUSS_N_S_MAX=512
    INTEGER,PARAMETER:: GAUSS_N_R_MAX=32

    INTEGER, PARAMETER :: MAX_ORDER_Y=MAX_COS_ORDER

    INTEGER, PARAMETER :: MAX_ORDER_Y0=1
    INTEGER, PARAMETER :: MAX_ORDER_F01=3

    INTEGER, PUBLIC, PARAMETER :: MAX_ORDER_F0=ABS(MAX_ORDER_F01)
    INTEGER, PARAMETER :: MAX_ORDER_Y12=MAX_ORDER_Y-2

    INTEGER, PARAMETER :: MAX_ORDER_S=3
    INTEGER, PARAMETER :: MAX_ORDER_LOC_P=7

    INTEGER, PARAMETER :: COMBINER_LEN=10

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
        COMPLEX(DP), ALLOCATABLE  :: F_cos1(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_cos2(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_cos0(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F0(:,:,:) !F_cos(0:MAX_ORDER_F0, :, Nrr)
        TYPE(COMPLEX_ARRAY3), ALLOCATABLE::G(:,:) !G(:, Nrr)
        COMPLEX(DP), ALLOCATABLE :: P_loc(:,:)
    ENDTYPE

    TYPE GREEN_SCALARS_TABLE_TYPE
        TYPE(TABLE_STRUCTURE) :: TABLE
        TYPE(TABLE_FUNCTION), ALLOCATABLE :: TF(:) !
        INTEGER  :: TENSOR_TYPE=IE_KERNEL
        REAL(DP) :: grad_start=-R_ONE
        REAL(DP) :: grad_step=-R_ONE
        REAL(DP), ALLOCATABLE :: grad_log(:) 
        REAL(DP) :: QUADRATURE_SWITCHES(0:5)=-R_ONE
    ENDTYPE


    PUBLIC :: TABLE_STRUCTURE, GREEN_SCALARS_TABLE_TYPE, TABLE_FUNCTION
    PUBLIC :: CREATE_TABLE_STRUCTURE, PREPARE_GREENS_SCALARS_TABLES


    PUBLIC :: SERIES_TO_TABLE_FUNC
    PUBLIC :: SERIES_TO_TABLE_FUNC2

    PUBLIC :: CALCULATE_FUNC_BY_TABLE_2
    PUBLIC :: CALCULATE_FUNC_BY_TABLE_DERIVATIVE_2

    PUBLIC :: DUMP_SCALAR, DUMP_SCALAR2
    PUBLIC :: GET_POSITION_LOG_DIST
    PUBLIC :: SET_MAX_CHUNK_SIZE

    PUBLIC ::CREATE_LOCAL_EXPANSION
CONTAINS

    FUNCTION PREPARE_GREENS_SCALARS_TABLES(GRID, s, N, mpi, NG, len_rr) RESULT(GR_TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP),INTENT(IN)::s
        INTEGER, INTENT(IN) :: N,  NG
        INTEGER, INTENT(IN) :: len_rr(NG)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(GREEN_SCALARS_TABLE_TYPE) :: GR_TABLE
        INTEGER::I, Ngrad


        CALL CREATE_TABLE_STRUCTURE(GRID,s, N, mpi, GR_TABLE%TABLE)
        ALLOCATE(GR_TABLE%TF(NG))
        GR_TABLE%grad_start=MAX(GRID%dphi, MAXVAL(GRID%Dtheta))*D_GAMMA_SCALE
        GR_TABLE%grad_step=GR_TABLE%grad_start*SQRT(R_TWO)
        IF (GR_TABLE%TABLE%Ny0 > 0 ) THEN
            Ngrad=CEILING(MAX(DEG2RAD(GAMMA_CHANGE_DEG), R_TWO*ASIN(GR_TABLE%TABLE%max_x))  /GR_TABLE%grad_step)
            ALLOCATE(GR_TABLE%grad_log(1:Ngrad))
            GR_TABLE%grad_log(1:Ngrad)=R_ZERO
            DO I=1,NG
                !ALLOCATE(GR_TABLE%TF(I)%F_cos0(0:MAX_ORDER_F0, 0: GR_TABLE%TABLE%Ny0-1))
                ALLOCATE(GR_TABLE%TF(I)%F_cos0(0: MAX_ORDER_F0, 0: GR_TABLE%TABLE%Ny0-1))
                ALLOCATE(GR_TABLE%TF(I)%F_cos( 0: MAX_ORDER_F0, len_rr(I),0: GR_TABLE%TABLE%Ny0-1))
                ALLOCATE(GR_TABLE%TF(I)%F_cos_der(0: MAX_ORDER_F0-1, len_rr(I),0: GR_TABLE%TABLE%Ny0-1))

                GR_TABLE%TF(I)%F_cos0=C_ZERO
                GR_TABLE%TF(I)%F_cos=C_ZERO
                GR_TABLE%TF(I)%F_cos_der=C_ZERO
            ENDDO
!            IF (GR_TABLE%TENSOR_TYPE/=IE_KERNEL) THEN
                DO I=1,NG
                    ALLOCATE(GR_TABLE%TF(I)%F_cos_der2( 0:MAX_ORDER_F0-2, len_rr(I),0: GR_TABLE%TABLE%Ny0-1))
                    GR_TABLE%TF(I)%F_cos_der2=C_ZERO
                ENDDO
!            ENDIF
        ENDIF

        IF (GR_TABLE%TABLE%Ny1 > -COMBINER_LEN ) THEN
            DO I=1,NG
                ALLOCATE(GR_TABLE%TF(I)%F_cos1(0 : MAX_ORDER_Y, -COMBINER_LEN : GR_TABLE%TABLE%Ny1-1))
                ALLOCATE(GR_TABLE%TF(I)%F_cos2(0 : MAX_ORDER_Y, -COMBINER_LEN : GR_TABLE%TABLE%Ny2-1))

                GR_TABLE%TF(I)%F_cos1=C_ZERO
                GR_TABLE%TF(I)%F_cos2=C_ZERO
            ENDDO
        ENDIF
        DO I=1,NG

            ALLOCATE(GR_TABLE%TF(I)%CORR_MULT(len_rr(I)))
            ALLOCATE(GR_TABLE%TF(I)%P_loc(0:MAX_ORDER_LOC_P, len_rr(I)))
            GR_TABLE%TF(I)%CORR_MULT=C_ZERO
            GR_TABLE%TF(I)%Nrr=len_rr(I)

        ENDDO

    ENDFUNCTION
    SUBROUTINE CREATE_TABLE_STRUCTURE(GRID,s, N, mpi, TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP), INTENT(IN)::s
        INTEGER,  INTENT(IN) :: N 
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(TABLE_STRUCTURE), INTENT(OUT)  :: TABLE
        REAL(DP) :: tmp, b0 
        REAL(DP) , ALLOCATABLE :: TMP_Y1(:), TMP_Y2(:)
        
        INTEGER::I,K
        IF (ALLOCATED(TABLE%MAPPER)) DEALLOCATE(TABLE%MAPPER)
        IF (ALLOCATED(TABLE%Y1)) DEALLOCATE(TABLE%Y1)
        IF (ALLOCATED(TABLE%Y2)) DEALLOCATE(TABLE%Y2)
        IF (ALLOCATED(TABLE%dist)) DEALLOCATE(TABLE%dist)
        ALLOCATE(TABLE%MAPPER(GRID%Ntheta,GRID%Ntheta,GRID%Nphi))

        TABLE%X_CHANGE=X_CHANGE
        TABLE%min_y0=GET_FIRST_NODE(s, GRID%dphi, MINVAL(GRID%Dtheta)) 

        TABLE%g=GEOM_STEP
        TABLE%g(2)=(GEOM_STEP)

        TABLE%lg=LOG(TABLE%g)

        CALL PREPARE_DISTRIBUTED_MAPPER(GRID, TABLE, mpi)
        CALL CREATE_INTERVALS_COS22( TABLE%min_y1, TABLE%max_y12, TABLE%min_step_y1  ,&
            & TABLE%g(2), TMP_Y1, TMP_Y2)
        IF (ALLOCATED(TMP_Y1)) THEN 
            ALLOCATE(TABLE%Y1(-COMBINER_LEN:UBOUND(TMP_Y1,1)))
            ALLOCATE(TABLE%Y2(-COMBINER_LEN:UBOUND(TMP_Y2,1)))
            TABLE%Y1(0:)=TMP_Y1
            TABLE%Y2(0:)=TMP_Y2


            TABLE%Ny1=UBOUND(TABLE%Y1, 1)
            TABLE%Ny2=UBOUND(TABLE%Y2, 1)
        ELSE

            TABLE%Ny1=-COMBINER_LEN-2
            TABLE%Ny2=-COMBINER_LEN-2
        ENDIF

        !CALL FINALIZE_DISTRIBUTED_MAPPER(GRID, TABLE)

        tmp=0

        TABLE%max_x=MIN(TABLE%max_x+TABLE%min_step_y1*R_TWO, R_ONE)
        b0=R_ZERO

        
        CALL CREATE_INTERVALS_COS22( b0, TABLE%max_x, TABLE%min_y0, TABLE%g(1), TABLE%Y0)
        IF (ALLOCATED(TMP_Y1)) THEN 
            K=MINLOC(DIM(TABLE%Y1(0),TABLE%Y0),1)-2
            TABLE%Y1(-COMBINER_LEN:-1)=TABLE%Y0(K-COMBINER_LEN+1:K)
            
            K=MINLOC(DIM(TABLE%Y2(0),TABLE%Y0),1)-2
            TABLE%Y2(-COMBINER_LEN:-1)=TABLE%Y0(K-COMBINER_LEN+1:K)
        ENDIF



        TABLE%Ny0=SIZE(TABLE%Y0)-1




        CALL LOGGER("******************* TABLE PARAMETERS ************");
        CALL PRINT_CALC_NUMBER("SWITCH FROM QUADRATURES TO SEMIANALYTICAL:   ", GAMMA_CHANGE_DEG)
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT NUMERICAL PART:          ", TABLE%g(1))
        CALL PRINT_CALC_NUMBER("POLYNOMIAL ORDER AT NUMERICAL PART:          ", MAX_ORDER_F0 )
        CALL PRINT_CALC_NUMBER("NUMBER OF INTERVALS AT NUMERICAL PART:       ", TABLE%Ny0)
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT ANALYTICAL PART:         ", TABLE%g(2))
        CALL PRINT_CALC_NUMBER("NUMBER OF INTERVALS AT ANALYTICAL PART:      ", MAX(TABLE%Ny1+TABLE%Ny2,0))
        CALL PRINT_CALC_NUMBER("POLYNOMIAL ORDER AT SEMIANALITICAL PART:     ", MAX_ORDER_Y )
        
        IF (tmp>0)  CALL PRINT_CALC_NUMBER("NUMERICAL INTEGRATION PORTION:   ", tmp)

        IF (ALLOCATED(TABLE%C_Y1)) DEALLOCATE(TABLE%C_Y1)
        IF (ALLOCATED(TABLE%C_Y2)) DEALLOCATE(TABLE%C_Y2)

        TABLE%N=N
        TABLE%N_int0=GET_SUB_ARRAY_INDEXES(TABLE%Ny0,&
            mpi%me, mpi%comm_size)-1
    !    ALLOCATE(TABLE%C_Y0(1 : N, 0 : MAX_ORDER_Y0, TABLE%N_int0(1):TABLE%N_int0(2)))

        CALL LOGGER("A")

        !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
        !$OMP DO SCHEDULE(GUIDED)
        DO I=TABLE%N_int0(1), TABLE%N_int0(2)
          !  TABLE%C_Y0(:, 0 : MAX_ORDER_Y0, I)=PROCESS_LEG_POLS_TYPE2(TABLE%Y0(I),TABLE%Y0(I+1), N, MAX_ORDER_Y0, 1)
        ENDDO
        !$OMP END DO
        !$OMP END PARALLEL

        CALL LOGGER("B")

        tmp=REAL(SIZE(TABLE%C_Y0), DP)
        IF (ALLOCATED(TMP_Y1)) THEN 
            TABLE%N_int1=GET_SUB_ARRAY_INDEXES(TABLE%Ny1+COMBINER_LEN,&
                mpi%me, mpi%comm_size)-COMBINER_LEN-1

            TABLE%N_int2=GET_SUB_ARRAY_INDEXES(TABLE%Ny2+COMBINER_LEN,&
                mpi%me, mpi%comm_size)-COMBINER_LEN-1
            ALLOCATE(TABLE%C_Y1(1 : N, 0 : MAX_ORDER_Y12, TABLE%N_int1(1):TABLE%N_int1(2)))
            ALLOCATE(TABLE%C_Y2(1 : N, 0 : MAX_ORDER_Y12, TABLE%N_int2(1):TABLE%N_int2(2)))
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
            !$OMP DO SCHEDULE(GUIDED)
            DO I=TABLE%N_int1(1), TABLE%N_int1(2)
                TABLE%C_Y1(:, 0 : MAX_ORDER_Y12, I )=PROCESS_LEG_POLS_TYPE2(TABLE%Y1(I),TABLE%Y1(I+1),N, MAX_ORDER_Y12, 1)
            ENDDO
            !$OMP END DO

            !$OMP DO SCHEDULE(GUIDED)
            DO I=TABLE%N_int2(1), TABLE%N_int2(2)
                TABLE%C_Y2(:, 0 : MAX_ORDER_Y12, I )=PROCESS_LEG_POLS_TYPE2(TABLE%Y2(I),TABLE%Y2(I+1),N, MAX_ORDER_Y12, 1)
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
            tmp=tmp+REAL(SIZE(TABLE%C_Y1), DP)+REAL(SIZE(TABLE%C_Y2), DP)
        ELSE
            TABLE%N_int1=-COMBINER_LEN-2
            TABLE%N_int2=-COMBINER_LEN-2

        ENDIF



        tmp=tmp*R_SIZE/(R_TWO**30)
        CALL PRINT_LOCAL_STORAGE_SIZE("STORAGE SPACE FOR TRANSFORMATION COEFFS: ", tmp)
    ENDSUBROUTINE

#ifdef validate_pos
    SUBROUTINE POSITION_VALIDATION(x,TABLE)
        REAL(DP),INTENT(IN)::x
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER::RES, TMP
        REAL(DP)::u
        RES=INT(-(LOG(TABLE%min_x0/x))/TABLE%lg(1))+1
        u=x/TABLE%x_corr
        TMP=EXPONENT(u**STEP_POW)-TABLE%N_corr*STEP_POW-1
        IF (RES-TMP/=0) THEN
            PRINT *,RES, TMP, x, -(LOG(TABLE%min_x0/x))/TABLE%lg(1)
        ENDIF
    ENDSUBROUTINE
#endif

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


    SUBROUTINE SERIES_TO_TABLE_FUNC(FC, GR_TABLE, Itf, Irr, F_IND, mpi,  A_CORR)
        USE SPLINE_MODULE
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf, Irr
        INTEGER,INTENT(IN)::F_IND(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        COMPLEX(DP)::Sy(0:MAX_ORDER_Y12)
        INTEGER::I, J,  NF, Nspline, Nexp
        INTEGER :: KKK
        COMPLEX(DP) :: CORR(0:3,1:3)
        NF=SIZE(FC)
        GR_TABLE%TF(Itf)%CORR_MULT(Irr)=A_CORR%A

        CORR=A_CORR%CORR+A_CORR%CORR_SMALL
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0,&
                Y1=>GR_TABLE%TABLE%Y1,&
                Y2=>GR_TABLE%TABLE%Y2,&
                C_Y0=>GR_TABLE%TABLE%C_Y0,&
                C_Y1=>GR_TABLE%TABLE%C_Y1,&
                C_Y2=>GR_TABLE%TABLE%C_Y2,&
                N_int0=>GR_TABLE%TABLE%N_int0,&
                N_int1=>GR_TABLE%TABLE%N_int1,&
                N_int2=>GR_TABLE%TABLE%N_int2&
                &)


            IF (ALLOCATED(GR_TABLE%TABLE%C_Y0)) THEN
                !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I, J, Sy)
                !$OMP DO SCHEDULE(GUIDED)
                DO I=N_int0(1), N_int0(2)

                    DO J=0, MAX_ORDER_Y0
                        Sy(J)=SUM(FC*GR_TABLE%TABLE%C_Y0(:,J,I))
                    ENDDO

                    Sy(0 : MAX_ORDER_Y0)=Sy(0 : MAX_ORDER_Y0)+&
                        PREPARE_ASYMPOTIC_PART(Y0(I:I+1), MAX_ORDER_Y0) 

                    GR_TABLE%TF(Itf)%F_cos0(0 : MAX_ORDER_Y0, I)=&
                        Sy(0 : MAX_ORDER_Y0)
                ENDDO
                !$OMP END DO
                !$OMP END PARALLEL

                CALL GATHER_ARRAY(GR_TABLE%TF(Itf)%F_cos0, mpi)
            ENDIF
            
            IF (ALLOCATED(GR_TABLE%TABLE%C_Y1)) THEN
                !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I, J, Sy)
                !$OMP DO SCHEDULE(GUIDED)
                DO I=N_int1(1), N_int1(2)

                    DO J=0, MAX_ORDER_Y12
                        Sy(J)=SUM(FC*C_Y1(:,J,I))
                    ENDDO

                    Sy(0:MAX_ORDER_Y12)=Sy(0:MAX_ORDER_Y12)+&
                        PREPARE_ASYMPOTIC_PART(Y1(I:I+1), MAX_ORDER_Y12)

                    GR_TABLE%TF(Itf)%F_cos1(0 : MAX_ORDER_Y12, I)=Sy(0:MAX_ORDER_Y12)
                ENDDO
                !$OMP END DO
                !$OMP END PARALLEL
                CALL GATHER_ARRAY(GR_TABLE%TF(Itf)%F_cos1, mpi)
            ENDIF


            IF (ALLOCATED(GR_TABLE%TABLE%C_Y2)) THEN
                !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I, J, Sy)
                !$OMP DO SCHEDULE(GUIDED)
                DO I=N_int2(1), N_int2(2)
                    DO J=0, MAX_ORDER_Y12
                        Sy(J)=SUM(FC*C_Y2(:,J,I))
                    ENDDO
                    Sy(0 : MAX_ORDER_Y12)=Sy(0 : MAX_ORDER_Y12)+&
                        PREPARE_ASYMPOTIC_PART(Y2(I:I+1), MAX_ORDER_Y12) 
                    GR_TABLE%TF(Itf)%F_cos2(0 : MAX_ORDER_Y12, I)=Sy(0:MAX_ORDER_Y12)
                ENDDO
                !$OMP END DO
                !$OMP END PARALLEL
                CALL GATHER_ARRAY(GR_TABLE%TF(Itf)%F_cos2, mpi)
            ENDIF

#define smooth_tail

#ifdef smooth_tail
            IF (ALLOCATED(GR_TABLE%TF(Itf)%F_cos0)) THEN 
                Nspline=GET_SPLINE_ORDER_NUM_PART(GR_TABLE,Itf)
                IF (Nspline /= 0) THEN
                    CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y0(1:), &
                        & GR_TABLE%TF(Itf)%F_cos0(:,1:), Nspline)
                ENDIF
            ENDIF

            Nspline=GET_SPLINE_ORDER(GR_TABLE,Itf)

            IF (ALLOCATED(GR_TABLE%TF(Itf)%F_cos1)) &
                & CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y1, GR_TABLE%TF(Itf)%F_cos1, Nspline)
            IF (ALLOCATED(GR_TABLE%TF(Itf)%F_cos2)) &
                & CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y2, GR_TABLE%TF(Itf)%F_cos2, Nspline)

#else
            IF (ALLOCATED(GR_TABLE%TF(Itf)%F_cos0))   GR_TABLE%TF(Itf)%F_cos0(2:,:)=C_ZERO
            IF (ALLOCATED(GR_TABLE%TF(Itf)%F_cos1))   GR_TABLE%TF(Itf)%F_cos1(2:,:)=C_ZERO
            IF (ALLOCATED(GR_TABLE%TF(Itf)%F_cos2))   GR_TABLE%TF(Itf)%F_cos2(2:,:)=C_ZERO
#endif

!#define loc_pol
            IF (ALLOCATED(GR_TABLE%TF(Itf)%F_cos0)) THEN 
                !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I, J)
                !$OMP DO SCHEDULE(GUIDED)
                DO I=0, GR_TABLE%TABLE%Ny0-1
#ifndef loc_pol
                    IF (MAX_ORDER_F0==3) THEN 
                        GR_TABLE%TF(Itf)%F_cos(:,Irr, I)=POL_LEG3_TO_POL_MONOM2(&
                            &GR_TABLE%TF(Itf)%F_cos0(:,I),Y0(I), Y0(I+1) )
                    ELSE
                        GR_TABLE%TF(Itf)%F_cos(:,Irr, I)=POL_LEG5_TO_POL_MONOM2(&
                            &GR_TABLE%TF(Itf)%F_cos0(:,I),Y0(I), Y0(I+1) )
                    ENDIF
#else
                    IF (MAX_ORDER_F0==3) THEN 
                        GR_TABLE%TF(Itf)%F_cos(:,Irr, I)=&
                            GR_TABLE%TF(Itf)%F_cos0(:,I) 
                    ELSE
                        GR_TABLE%TF(Itf)%F_cos(:,Irr, I)=&
                            &GR_TABLE%TF(Itf)%F_cos0(:,I)
                    ENDIF
#endif
                    DO J=1, MAX_ORDER_F0
                        GR_TABLE%TF(Itf)%F_cos_der(J-1, Irr, I)=-GR_TABLE%TF(Itf)%F_cos(J, Irr, I)*J
                    ENDDO

                    DO J=1, MAX_ORDER_F0-1
                        GR_TABLE%TF(Itf)%F_cos_der2(J-1, Irr, I)=-GR_TABLE%TF(Itf)%F_cos_der(J, Irr, I)*J
                    ENDDO
                ENDDO
                !$OMP ENDDO
                !$OMP ENDPARALLEL
            ENDIF

        END ASSOCIATE
        IF (ALLOCATED(GR_TABLE%TF(Itf)%F_cos0)) THEN
            Nexp=GET_NEXP(GR_TABLE, Itf)
            CALL  GET_SCALAR_GRAD_LOG(GR_TABLE, Itf, Nexp)
        ENDIF
        IF (ALLOCATED(GR_TABLE%TF(Itf)%F_cos1) .AND. ALLOCATED(GR_TABLE%TF(Itf)%F_cos2)) &
            & CALL CREATE_EXPANSION_ALONG_THETA_PHI(GR_TABLE%TABLE, F_IND, Irr, GR_TABLE%TF(Itf))
    CONTAINS
        FUNCTION PREPARE_ASYMPOTIC_PART(Y, M_order) RESULT(RES)
            REAL(DP), INTENT(IN) :: Y(2)
            INTEGER, INTENT(IN) :: M_order 
            COMPLEX(DP)::RES(0:M_order )
            COMPLEX(DP) :: CS(0:M_order)
            REAL(DP) :: TMP(0:3,0:3)
            INTEGER :: J
            RES=C_ZERO
            ASSOCIATE(C=>CORR)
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
                    !IF (Y(2)<A_corr%s**2/10)
                    !CS(1:)=C_ZERO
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
                        CS(J)=SUM(TMP(J,0:2)*C(0:2, ASYMP_POW_1))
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
            ENDASSOCIATE
        ENDFUNCTION
    ENDSUBROUTINE

#ifdef smooth_tail
#undef smooth_tail
#endif

    SUBROUTINE SERIES_TO_TABLE_FUNC2(SERIES,  GR_TABLE, mpi)
        USE SPLINE_MODULE
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP)::Sy(0:MAX_ORDER_Y12)
        INTEGER::I, J, Jfunc, Ir,  Nspline, Nexp
        COMPLEX (DP) :: C_Y0(1:SERIES(1)%Nterms,0:MAX_ORDER_Y0)
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0,&
                Ny0=>GR_TABLE%TABLE%Ny0,&
                N_int0=>GR_TABLE%TABLE%N_int0,&
                N=>SERIES(1)%Nterms,&
                Ns=>SIZE(SERIES)&
                &)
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
                C_Y0=&!GR_TABLE%TABLE%C_Y0(:,:,I)
                PROCESS_LEG_POLS_TYPE2(Y0(I),Y0(I+1), N, MAX_ORDER_Y0, 1)
                DO Jfunc=1, Ns 
                    DO Ir=1, SERIES(J)%Nrr
                        DO J=0, MAX_ORDER_Y0
                            Sy(J)=SUM(SERIES(Jfunc)%S(:,Ir)*C_Y0(:,J))
                        ENDDO


                        Sy(0 : MAX_ORDER_Y0)=Sy(0 : MAX_ORDER_Y0)+&
                            PREPARE_ASYMPOTIC_PART2(Y0(I:I+1), MAX_ORDER_Y0,&
                                SERIES(Jfunc)%A_CORR(Ir) )

                        GR_TABLE%TF(Jfunc)%F0(0 : MAX_ORDER_Y0, I, Ir)=&
                            Sy(0 : MAX_ORDER_Y0)

                    ENDDO
                ENDDO
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
            
            CALL GATHER_TABLES(GR_TABLE, mpi)

#define smooth_tail

            CALL LOGGER("PIECE WISE LINEAR SCALARS")
#ifdef smooth_tail
            DO Jfunc=1, Ns 
                Nspline=GET_SPLINE_ORDER_NUM_PART(GR_TABLE, Jfunc)
                DO Ir=1, SERIES(Jfunc)%Nrr
                    IF (Nspline /= 0) THEN
                        CALL CREATE_APPROX_SPLINE(Y0(1:), &
                            & GR_TABLE%TF(Jfunc)%F0(:,1:, Ir), Nspline)
                    ENDIF
                ENDDO
            ENDDO

            CALL LOGGER("SMOOTH SCALARS")
#endif

            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Jfunc, I, Ir, J)
            !$OMP DO SCHEDULE(GUIDED)
            DO Jfunc=1, Ns 
                ALLOCATE(GR_TABLE%TF(Jfunc)%F_cos(0:MAX_ORDER_F0,&
                    SERIES(Jfunc)%Nrr, 0:Ny0-1))
                ALLOCATE(GR_TABLE%TF(Jfunc)%F_cos_der(0:MAX_ORDER_F0-1,&
                    SERIES(Jfunc)%Nrr, 0:Ny0-1))
                ALLOCATE(GR_TABLE%TF(Jfunc)%F_cos_der2(0:MAX_ORDER_F0-2,&
                    SERIES(Jfunc)%Nrr, 0:Ny0-1))

                DO I=0, Ny0-1
                    DO Ir=1, SERIES(Jfunc)%Nrr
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

            DO Jfunc=1, Ns 
                Nexp=GET_NEXP(GR_TABLE, Jfunc)
                ALLOCATE(GR_TABLE%TF(Jfunc)%F_cos0(0:MAX_ORDER_F0,0:Ny0-1))
                DO Ir=1, SERIES(Jfunc)%Nrr
                   GR_TABLE%TF(Jfunc)%F_cos0=GR_TABLE%TF(Jfunc)%F0(:,:,Ir)
                    CALL  GET_SCALAR_GRAD_LOG(GR_TABLE, Jfunc, Nexp)
                ENDDO
            ENDDO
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
        C=A_CORR%CORR+A_CORR%CORR_SMALL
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
                CS(J)=SUM(TMP(J,0:2)*C(0:2, ASYMP_POW_1))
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

    FUNCTION GET_SPLINE_ORDER_NUM_PART(GR_TABLE, Itf) RESULT(RES)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        INTEGER:: RES
        RES=MAX_ORDER_F01
        SELECTCASE (GR_TABLE%TENSOR_TYPE)
            CASE(IE_KERNEL)
                IF (Itf==IE_LR ) RES=MIN(3, RES)
                IF (Itf==IE_LT ) RES=MIN(3, RES)
                IF (Itf==IE_RR) RES=0
            CASE(RC_EH_KERNEL)
                IF (Itf==RC_E_LR ) RES=MIN(3, RES)
                IF (Itf==RC_E_RL ) RES=MIN(3, RES)
                IF (Itf==RC_E_LT ) RES=MIN(3, RES)
                IF (Itf==RC_H_LT ) RES=MIN(3, RES)
                IF (Itf==RC_H_LP ) RES=MIN(3, RES)
            CASE DEFAULT
        ENDSELECT
    ENDFUNCTION

    FUNCTION GET_SPLINE_ORDER(GR_TABLE, Itf) RESULT(RES)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        INTEGER:: RES
        RES=MAX_ORDER_Y
        SELECTCASE (GR_TABLE%TENSOR_TYPE)
            CASE(IE_KERNEL)
                IF (Itf==IE_LR .OR. Itf==IE_RR) RES=-5
            CASE(RC_EH_KERNEL)
                IF (Itf==RC_E_LR .OR. Itf==RC_E_RL .OR. Itf==RC_E_RR) RES=-5
                IF (Itf==RC_H_LR .OR. Itf==RC_H_RL) RES=-5
            CASE DEFAULT
        ENDSELECT
    ENDFUNCTION

    FUNCTION GET_NEXP(GR_TABLE, Itf) RESULT(RES)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        INTEGER:: RES
        RES=2
        IF (GR_TABLE%TENSOR_TYPE==IE_KERNEL .AND. Itf==IE_RR) RES=1
        IF (GR_TABLE%TENSOR_TYPE==RC_EH_KERNEL .AND. Itf==RC_E_RR) RES=1
    ENDFUNCTION

    SUBROUTINE DUMP_SCALAR(GR_TABLE,Itf,fname)
        USE IO_UTILITIES 
        USE SPLINE_MODULE
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER, PARAMETER::NN=2
        REAL(DP)::x(NN), s, x1, deg(0:GR_TABLE%TABLE%Ny0)
        INTEGER::U,I, K
        COMPLEX(DP)::v1(NN),v2(NN)
        COMPLEX(DP)::v3(NN),v4(NN)
        U=OPEN_FOR_WRITE(".",fname)
       
       deg=ASIN(SQRT( GR_TABLE%TABLE%Y0/R_TWO))*R_TWO
        DO K=1, GR_TABLE%TABLE%Ny0-1
            !s=(GR_TABLE%TABLE%Y0(K+1)-GR_TABLE%TABLE%Y0(K))/(NN+1)
            !x1=GR_TABLE%TABLE%Y0(K)
            s=(deg(K+1)-deg(K))/(NN+1)
            x1=deg(K)
            !IF (x1>GR_TABLE%TABLE%max_y12) EXIT 
            x=[(x1+s*I, I=1, NN)]
            x=SIN(x/R_TWO)
            IF (MAXVAL(x)>R_ONE) THEN
                PRINT*, x
                PRINT*, s
                PRINT*, GR_TABLE%TABLE%Y0(K:K+1)
            ENDIF
            v1=C_ZERO
            v2=C_ZERO
            v3=C_ZERO
            DO I=1, NN
                v2(I)=CALCULATE_FUNC_BY_TABLE_2(GR_TABLE%TABLE,&
                    &GR_TABLE%TF(Itf),x(I))
                v4(I)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_21(GR_TABLE%TABLE,&
                    &GR_TABLE%TF(Itf),x(I))
            ENDDO
            DO I=1,NN
                WRITE(UNIT=U,FMT='(9ES20.10E3)') x(I), v1(I), v2(I), v3(I), v4(I)
            ENDDO
        ENDDO
        CLOSE(U)
    ENDSUBROUTINE

    SUBROUTINE DUMP_SCALAR2(GR_TABLE, Itf, dgamma, fname)
        USE IO_UTILITIES 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        REAL(DP), INTENT(IN) :: dgamma
        CHARACTER(len=*),INTENT(IN)::fname
        REAL(DP)::x,  x1
        INTEGER::U, I
        COMPLEX(DP)::v1, v2
        U=OPEN_FOR_WRITE(".",fname)
        I=1
        !x1=dgamma
        x1=GR_TABLE%grad_start
        x=SIN(x1/R_TWO)
        DO WHILE (x < GR_TABLE%TABLE%max_x)
            v1=CALCULATE_FUNC_BY_TABLE_2(GR_TABLE%TABLE,&
                &GR_TABLE%TF(Itf),x)
            v2=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_21(GR_TABLE%TABLE,&
                &GR_TABLE%TF(Itf),x)
            WRITE(UNIT=U,FMT='(5ES20.10E3)') x,  v1, v2
            x1=x1+GR_TABLE%grad_step 
            x=SIN(x1/R_TWO)
        ENDDO
        CLOSE(U)
    ENDSUBROUTINE


    SUBROUTINE GET_SCALAR_GRAD_LOG(GR_TABLE, Itf, I_f_d)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN)::  Itf, I_f_d
        REAL(DP)::x,  x1
        INTEGER:: I, Ng
        COMPLEX(DP)::v(2),  u(2)
        ASSOCIATE( step=>GR_TABLE%grad_step, alpha=>GR_TABLE%grad_log, QS=>GR_TABLE%QUADRATURE_SWITCHES)
            I=1
            x1=GR_TABLE%grad_start
            x=SIN(x1/R_TWO)
            QS(1)=MAX(QS(1),x)
            u(1)=CALCULATE_FUNC_BY_TABLE_2(GR_TABLE%TABLE,&
                &GR_TABLE%TF(Itf),x)
            u(2)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_21(GR_TABLE%TABLE,&
                &GR_TABLE%TF(Itf),x)
            x1=x1+step
            x=SIN(x1/R_TWO)
            DO 
                v(1)=CALCULATE_FUNC_BY_TABLE_2(GR_TABLE%TABLE,&
                    &GR_TABLE%TF(Itf),x)
                v(2)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_21(GR_TABLE%TABLE,&
                    &GR_TABLE%TF(Itf),x)

                IF (ABS(u(I_f_d))>TINY(x1)) THEN 
                    alpha(I)=MAX(alpha(I), (ABS(LOG(ABS(v(I_f_d))/ABS(u(I_f_d))))))
                    Ng=N_BY_GRAD_LOG(alpha(I))
                ELSE 
                    Ng=-1
                ENDIF
                x1=x1+step
                IF (x1 >PI) EXIT
                x=SIN(x1/R_TWO)
                IF (Ng>0)   QS(Ng)=MAX(QS(Ng),x)
                IF (x >=GR_TABLE%TABLE%max_x) EXIT
                I=I+1
                u=v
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


    FUNCTION CALCULATE_FUNC_BY_TABLE_2(TABLE,FT,x) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER:: I
        REAL(DP) ::y,  y1, y2

        IF (x<=TABLE%X_CHANGE) THEN 
            I=GET_POSITION_LOG21(x,TABLE%min_y0,TABLE%g(1), TABLE%lg(1))


            y1=TABLE%Y0(I+1)
            y2=TABLE%Y0(I)
            y=R_TWO*x**2
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_cos0(:,I)&
                &,y,y1,y2)
        ELSE
            I=GET_POSITION_LOG21(x-TABLE%min_y1,TABLE%min_step_y1, TABLE%g(2), TABLE%lg(2))
            y1=TABLE%Y1(I+1)
            y2=TABLE%Y1(I)
            y=R_TWO*x**2
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_cos1(:,I)&
                &,y,y1,y2)
        ENDIF
    ENDFUNCTION


    FUNCTION CALCULATE_FUNC_BY_TABLE_DERIVATIVE_2(TABLE,FT,x) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER:: I
        REAL(DP) ::y, y1, y2 
        IF (x<TABLE%X_CHANGE) THEN 
            I=GET_POSITION_LOG21(x,TABLE%min_y0,TABLE%g(1), TABLE%lg(1))
            y1=TABLE%Y0(I+1)
            y2=TABLE%Y0(I)
            y=R_TWO*x**2
            RES=-COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos0(:,I)&
                &,y,y1,y2)!*x*(-4.0_DP)
        ELSE

            I=GET_POSITION_LOG21(x-TABLE%min_y1,TABLE%min_step_y1, TABLE%g(2), TABLE%lg(2))
            y1=TABLE%Y1(I+1)
            y2=TABLE%Y1(I)
            y=R_TWO*x**2
            RES=-COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos1(:,I)&
                &,y,y1,y2)!*x*(-4.0_DP)
        ENDIF
    ENDFUNCTION

    FUNCTION CALCULATE_FUNC_BY_TABLE_DERIVATIVE_21(TABLE,FT,x) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER:: I
        REAL(DP) ::y, y1, y2
        IF (x<TABLE%X_CHANGE) THEN 
            I=GET_POSITION_LOG21(x,TABLE%min_y0,TABLE%g(1), TABLE%lg(1))
            y1=TABLE%Y0(I+1)
            y2=TABLE%Y0(I)
            y=R_TWO*x**2
            RES=-COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos0(:,I)&
                &,y,y1,y2)!*x*(-4.0_DP)
        ELSE

            I=GET_POSITION_LOG21(x-TABLE%min_y1,TABLE%min_step_y1, TABLE%g(2), TABLE%lg(2))
            y=R_TWO*x**2
            IF (I<TABLE%Ny1-2) THEN 
                IF (y<TABLE%Y2(I)) I=I-1 
                y1=TABLE%Y2(I+1)
                y2=TABLE%Y2(I)
                RES=-COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos2(:,I)&
                    &,y,y1,y2)!*x*(-4.0_DP)
            ELSE
                y1=TABLE%Y1(I+1)
                y2=TABLE%Y1(I)
                RES=-COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos1(:,I)&
                    &,y,y1,y2)!*x*(-4.0_DP)
            ENDIF
        ENDIF
    ENDFUNCTION





!#define check_log_pos
    FUNCTION GET_POSITION_LOG21(x, x0,  q, log_q) RESULT(RES)
        REAL(DP),INTENT(IN)::x, x0,  q, log_q 
        INTEGER::RES
        REAL(DP)::a
        REAL(DP) ::tmp(2)
        RES=0
        IF (x<=x0) RETURN


        a=x*(q-R_ONE)/x0+R_ONE
        RES=FLOOR((LOG(a)/log_q))
#ifdef check_log_pos
        tmp(1)=x0*(q**(RES)-R_ONE)/(q-R_ONE)
        tmp(2)=x0*(q**(RES+1)-R_ONE)/(q-R_ONE)

        IF (tmp(1)>x .OR. tmp(2) <x) THEN
            PRINT*, x
            PRINT*, tmp(1),x, tmp(2)
            PRINT*, RES, x0,  q
            PRINT*, "????"
            STOP
        ENDIF
#endif
    ENDFUNCTION







    SUBROUTINE CREATE_INTERVALS_COS22( min_x, max_x, min_step,g, X, X2)
        REAL(DP),INTENT(INOUT) :: min_x, min_step
        REAL(DP),INTENT(IN)::  max_x,  g
        REAL(DP),ALLOCATABLE,INTENT(OUT)::X(:)
        REAL(DP), ALLOCATABLE, INTENT(OUT), OPTIONAL::X2(:)
        INTEGER::N,I
        REAL(DP):: log_g, s, u0, x1
        log_g=LOG(g)
        x1=max_x-min_x
        IF (x1<=EPSILON(R_ONE)) RETURN
        N=GET_POSITION_LOG21(x1,  min_step, g, log_g)+1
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


    !#define test_by_g0

    SUBROUTINE CREATE_EXPANSION_ALONG_THETA_PHI(TABLE,F_IND, Irr, FT)
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER,INTENT(IN)::F_IND(:)
        INTEGER, INTENT(IN) :: Irr
        TYPE(TABLE_FUNCTION),INTENT(INOUT)::FT
        INTEGER::I, J, N, I0
        IF (MINVAL(F_IND)>0) THEN
            N=SIZE(F_IND)
        ELSE
            N=MINLOC(F_IND,1)-1
        ENDIF
#ifdef test_by_g0
        I0=0
#else
        I0=1
#endif
        CALL START_TIMER(T_A)
        IF (.NOT. ALLOCATED( FT%G)) ALLOCATE(FT%G(I0:N, FT%Nrr)) 
        DO J=1,N
            ALLOCATE(FT%G(J, Irr)%C(G_COEFFS_LEN(F_IND(J)),2,&
                MAX(TABLE%Ny1,TABLE%Ny2)))
        ENDDO

        DO J=1,N
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
            !$OMP DO SCHEDULE(GUIDED)
            DO I=1, TABLE%Ny1
                FT%G(J, Irr)%C(:,1,I)=CONVERT_COEFFS_FOR_G_CMP(F_IND(J),&
                    &FT%F_cos1(:,I-1),TABLE%Y1(I-1),TABLE%Y1(I))
            ENDDO
            !$OMP ENDDO
            !$OMP DO SCHEDULE(GUIDED)
            DO I=1, TABLE%Ny2
                FT%G(J, Irr)%C(:,2,I)=CONVERT_COEFFS_FOR_G_CMP(F_IND(J),&
                    &FT%F_cos2(:,I-1),TABLE%Y2(I-1),TABLE%Y2(I))
            ENDDO
            !$OMP ENDDO
            !$OMP END PARALLEL
        ENDDO

#ifdef test_by_g0
        ALLOCATE(FT%G(0)%C(G_COEFFS_LEN(0),2,N1))
        DO I=1, TABLE%Ny1
            FT%G(0)%C(:,1,I)=CONVERT_COEFFS_FOR_G_CMP(0,&
                &FT%F_cos1(:,I-1),TABLE%Y1(I-1),TABLE%Y1(I))
        ENDDO

        DO I=1, TABLE%Ny2
            FT%G(0)%C(:,2,I)=CONVERT_COEFFS_FOR_G_CMP(0,&
                &FT%F_cos2(:,I-1),TABLE%Y2(I-1),TABLE%Y2(I))
        ENDDO
#endif

        CALL STOP_TIMER(T_A)
    ENDSUBROUTINE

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

    SUBROUTINE CREATE_LOCAL_EXPANSION(GRID, GR_TABLE) 
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER  :: Iphi, Itheta_r, Itheta_s, Itheta2
        REAL(DP):: M(2) 
        INTEGER:: N_num_group(1:6) 
        N_num_group = 0
        ASSOCIATE(TABLE=>GR_TABLE%TABLE)    
        IF (GRID%Nphi_loc(1) <= GRID%Nphi_loc(2)) THEN
            DO Iphi = GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                Itheta2=0
                DO Itheta_s = 1, GRID%Ntheta
                    DO Itheta_r = 1, GET_NTHETA_R_MAX(GRID, Itheta_s)
                        Itheta2 = Itheta2+1
                        M = TABLE%DIST(:, Itheta2, Iphi)
                        IF (MAXVAL(M)>R_ONE) THEN
                            PRINT*, Iphi, Itheta_s, Itheta_r
                            PRINT*, M
                            CALL FINALIZE_GEMMIE()
                            STOP 22
                        ENDIF
                        CALL CREATE_LOCAL_POLYNOMIAL(M, GR_TABLE)
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    FUNCTION GET_NTHETA_R_MAX(GRID, Itheta_s) RESULT(RES)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        INTEGER, INTENT(IN) :: Itheta_s
        INTEGER:: RES
        RES=Itheta_s
        IF (GRID%Ntheta_obs>0) RES=GRID%Ntheta_obs
    ENDFUNCTION

    SUBROUTINE CREATE_LOCAL_POLYNOMIAL(M, GR_TABLE)
        REAL(DP), INTENT(IN) :: M(2)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER :: II(2), I, J, Irr
        REAL(DP) :: A(0: MAX_ORDER_LOC_P, 0:MAX_ORDER_F0)
        REAL(DP) ::  D
        COMPLEX(DP) :: v1, v2, s
        ASSOCIATE(TABLE=>GR_TABLE%TABLE)    
            IF (M(1)>TABLE%X_CHANGE) THEN
            ELSE

                II(1)= GET_POSITION_LOG21( M(1),TABLE%min_y0,TABLE%g(1), TABLE%lg(1))
                II(2)= GET_POSITION_LOG21( M(2),TABLE%min_y0,TABLE%g(1), TABLE%lg(1))

                IF (MINVAL(M)> GR_TABLE%QUADRATURE_SWITCHES(4)) THEN
                    S=R_ZERO
                    DO J=1, SIZE(GR_TABLE%TF)
                        GR_TABLE%TF(J)%P_loc=C_ZERO
                    ENDDO
                    DO I=II(1), II(2)
                        CALL GET_MATRIX_FOR_LOCAL_POLYNOMIAL(II, I, &
                            TABLE%Y0, A)
                        DO J=1, SIZE(GR_TABLE%TF)
                            DO Irr=1, GR_TABLE%TF(J)%Nrr
                                GR_TABLE%TF(J)%P_loc(:, Irr)=GR_TABLE%TF(J)%P_loc(:, Irr)+&
                                    MATMUL(A,GR_TABLE%TF(J)%F_cos(:, Irr, I ))
                            ENDDO
                        ENDDO
                    ENDDO
                    DO J=1, SIZE(GR_TABLE%TF)
                        v1=0
                        v2=0
                        s=1
                        DO I=0, MAX_ORDER_F0
                            v1=v1+s*GR_TABLE%TF(J)%P_loc(I, 1)
                            v2=v2+s*GR_TABLE%TF(J)%F_cos(I, 1,  II(2))
                            s=-s
                        ENDDO
                        DO I=MAX_ORDER_F0+1, MAX_ORDER_LOC_P
                            v1=v1+s*GR_TABLE%TF(J)%P_loc(I, 1)
                            s=-s
                        ENDDO

                        D= ABS(v1/v2-R_ONE)
                        DD=MAX(D,DD)
                    ENDDO
                ENDIF

            ENDIF
        ENDASSOCIATE
   ENDSUBROUTINE

END MODULE  TABLE_FUNCTIONS
