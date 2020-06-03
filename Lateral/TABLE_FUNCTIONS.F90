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



    INTEGER, PARAMETER :: MAX_ORDER_Y0=3
    INTEGER, PARAMETER :: MAX_ORDER_F01=3

    INTEGER, PUBLIC, PARAMETER :: MAX_ORDER_F0=ABS(MAX_ORDER_F01)

    INTEGER, PARAMETER :: CALC_FUNC=1
    INTEGER, PARAMETER :: CALC_DERIV_1=2
    INTEGER, PARAMETER :: CALC_DERIV_2=3

    INTEGER, PARAMETER :: FUNC=1
    INTEGER, PARAMETER :: DERIV_1=2
    INTEGER, PARAMETER :: DERIV_2=3

    INTEGER, PUBLIC, PARAMETER :: N_Q_SWITCH=5

    TYPE TABLE_FUNCTION
        INTEGER:: Nrr=-1
        INTEGER, ALLOCATABLE :: ASYMP_TYPE(:)
        COMPLEX(DP), ALLOCATABLE  :: CORR_MULT(:,:) 
        COMPLEX(DP), ALLOCATABLE  :: F_func_der(:,:,:,:) 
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
    ENDTYPE



    PUBLIC :: TABLE_STRUCTURE, GREEN_SCALARS_TABLE_TYPE, TABLE_FUNCTION
    PUBLIC :: CREATE_TABLE_STRUCTURE, PREPARE_GREENS_SCALARS_TABLES


    PUBLIC :: SERIES_TO_TABLE_FUNC
    PUBLIC ::CALCULATE_FUNC_BY_TABLE
    PUBLIC ::CALCULATE_DERIV_1_BY_TABLE
    PUBLIC ::CALCULATE_DERIV_12_BY_TABLE

    INTERFACE GET_INTERVAL
        MODULE PROCEDURE GET_SINGLE_INTERVAL
        MODULE PROCEDURE GET_MANY_INTERVALS
    ENDINTERFACE


    PUBLIC :: DUMP_SCALAR
    PUBLIC :: GET_INTERVAL
    PUBLIC :: SET_MAX_CHUNK_SIZE

    PUBLIC :: SET_QS_BY_LAT_CMPS
    PUBLIC :: SET_QS_BY_ALL_CMPS
    PUBLIC :: TEST_SERIES,  DUMP_SCALAR_LIN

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
        Ngrad=CEILING(R_TWO*ASIN(GR_TABLE%TABLE%max_x)  /GR_TABLE%grad_step)
        ALLOCATE(GR_TABLE%grad_log(1:Ngrad))
        GR_TABLE%grad_log(1:Ngrad)=R_ZERO

    ENDFUNCTION

    SUBROUTINE CREATE_TABLE_STRUCTURE(GRID,s, N, mpi, TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP), INTENT(IN)::s
        INTEGER,  INTENT(IN) :: N 
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(TABLE_STRUCTURE), INTENT(OUT)  :: TABLE
        REAL(DP) :: tmp 
        
        IF (ALLOCATED(TABLE%MAPPER)) DEALLOCATE(TABLE%MAPPER)
        IF (ALLOCATED(TABLE%dist)) DEALLOCATE(TABLE%dist)
        ALLOCATE(TABLE%MAPPER(GRID%Ntheta,GRID%Ntheta,GRID%Nphi))

        TABLE%min_y0=GET_FIRST_NODE(s, GRID%dphi, MINVAL(GRID%Dtheta)) 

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
        CALL PRINT_CALC_NUMBER("NUMBER OF INTERVALS AT NUMERICAL PART:       ", TABLE%Ny0)
        

        TABLE%N=N
        TABLE%N_int0=GET_SUB_ARRAY_INDEXES(TABLE%Ny0,&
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
        INTEGER,INTENT(IN) :: Itf
        INTEGER,PARAMETER :: Ng=1024 
        INTEGER,PARAMETER :: K=0
        !        INTEGER, PARAMETER :: NN=500/(K+1)
        REAL(DP) :: X(Ng), W(Ng)
        REAL(DP) ::  c, x1, x2, t1, t2
        COMPLEX(DP) :: v(Ng,1)
        COMPLEX(DP) :: A, B(1), A1, B1
        INTEGER :: I, II(Ng), JJ(2), KK, Js
        !        TYPE( TIMER_COUNTER) :: TC(2)
        REAL(DP) :: alpha1, alpha2
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0, alpha=>GR_TABLE%TABLE%alpha)
            A1=C_ZERO
            B1=C_ZERO
            DO KK=0, K
                JJ(1)=0
                JJ(2)=700
                c=Y0(0)
                !alpha1=SUM(alpha(JJ(1):JJ(1)+1))/R_TWO
                alpha1=alpha(JJ(1))!SUM(alpha(JJ(1):JJ(1)))/R_TWO
                alpha2=alpha(JJ(2))!SUM(alpha(JJ(2):JJ(2)+1))/R_TWO


                t1=SIN(alpha1/R_TWO)
                t2=SIN(alpha2/R_TWO)

                x1=FROM_SCALAR_GRID_TO_ANGLE(R_TWO*t1**2, c)
                x2=FROM_SCALAR_GRID_TO_ANGLE(R_TWO*t2**2, c)
                
                CALL GET_GAUSS_WEIGHTS_NODES(x1, x2, X, W)
                X=FROM_ANGLE_TO_SCALAR_ARG(X, c)

                II=GET_INTERVAL(X,GR_TABLE%TABLE)
                v=CALCULATE_FUNC_BY_TABLE(II, X, GR_TABLE%TF(Itf))
                A=SUM(v(:,1)*W)
                B=CALCULATE_ANTID_BY_TABLE(c, t1, t2,  GR_TABLE, Itf, FUNC)
                A1=A1+A
                B1=B1+B(1)
                PRINT*, KK, JJ(1),  ABS(A/B-R_ONE), ABS(A1/B1-R_ONE)

            ENDDO
            PRINT*, A1, B1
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
        REAL (DP) :: C_Y0(0:SERIES(1)%Nterms, 0:MAX_ORDER_Y0,0:2)
        COMPLEX(DP)  :: B_CORR(0:MAX_ORDER_Y0,0:1, Nr1*Nr2 , SIZE(SERIES))
        REAL(DP) :: PW(Ng_a,0:MAX_ORDER_Y0) 
        
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0,&
                Ny0=>GR_TABLE%TABLE%Ny0,&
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
                   GR_TABLE%TF(Jfunc)%Nrr, 0:Ny0-1, FUNC:DERIV_2))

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
                IF (GR_TABLE%TENSOR_TYPE==IE_KERNEL) THEN 
                    CALL PREPARE_ALL_ASYMP_PARTS_PACKED(Nr1, Nalpha,PW, Y0(I:I+1), SERIES, B_CORR)
                ELSE
                    CALL PREPARE_ALL_ASYMP_PARTS_NOT_PACKED(Nr1, Nr2, Nalpha,PW, Y0(I:I+1), SERIES, B_CORR)
                ENDIF

                DO Jfunc=1, Ns 
                    DO Ir=1, SERIES(Jfunc)%Nrr
                        Sy=C_ZERO
#ifndef first_harmonics
                        DO Ip=0,1
                            DO J=0, MAX_ORDER_Y0
                                Sy(J,Ip)=B_CORR(J,Ip,Ir, Jfunc)
                                DO II=1,N
#else
                        DO Ip=0,2
                            DO J=0, MAX_ORDER_Y0
                                DO II=1, first_harmonics
#endif
                                    Sy(J,Ip)=Sy(J,Ip)+SERIES(Jfunc)%S(II,Ir)*C_Y0(II,J,Ip)
                                ENDDO
                            ENDDO
                        ENDDO



                        GR_TABLE%TF(Jfunc)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, FUNC)=&
                            Sy(0 : MAX_ORDER_Y0, 0)

                        GR_TABLE%TF(Jfunc)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, DERIV_1)=&
                            Sy(0 : MAX_ORDER_Y0, 1)
#ifdef first_harmonics
                        GR_TABLE%TF(Jfunc)%F_func_der(0 : MAX_ORDER_Y0, Ir, I, DERIV_2)=&
                            Sy(0 : MAX_ORDER_Y0, 2)
#endif
                    ENDDO
                ENDDO
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
            CALL GATHER_TABLE_FUNCS(GR_TABLE, mpi)


            CALL LOGGER("NON CONTINIOUS SCALARS WERE COMPUTED")
           END ASSOCIATE

           CALL SMOOTH_SCALARS(GR_TABLE)
           CALL PREPARE_ANTIDS(GR_TABLE, mpi)
           CALL FINALIZE_TABLE_FUNCS(GR_TABLE)
    ENDSUBROUTINE

    SUBROUTINE SMOOTH_SCALARS(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER::Jfunc, Ir,  Nspline(3), SplineInfo
        
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0,&
                Ns=>SIZE(GR_TABLE%TF)&
                &)

            Nspline=[3,3,2]
            DO Jfunc=1, Ns 
                DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(1:), &
                        & GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, 1:, FUNC), &
                        & Nspline(1), Nspline(2), Nspline(3), &
                        SplineInfo)!, &
                    CALL CREATE_APPROX_SPLINE_X_NEAR_1(Y0(1:), &
                        & GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, 1:, DERIV_1), &
                        & Nspline(1), Nspline(2), Nspline(3), &
                        SplineInfo)!, &

#ifdef first_harmonics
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
        INTEGER::Ic, It, J, Jfunc, Ir
        REAL(DP):: C(0:3)
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0, alpha=>GR_TABLE%TABLE%alpha,&
                Ny0=>GR_TABLE%TABLE%Ny0,&
                N_int0=>GR_TABLE%TABLE%N_int0)
            DO Jfunc=1, SIZE(GR_TABLE%TF)
                ALLOCATE(GR_TABLE%TF(Jfunc)%F_antid(&
                    0:Ny0-1, 0:Ny0-1, GR_TABLE%TF(Jfunc)%Nrr, FUNC:DERIV_2))
                GR_TABLE%TF(Jfunc)%F_antid=C_ZERO
            ENDDO

            DO Ic=N_int0(1), N_int0(2)
                IF (Y0(Ic)>= R_ONE) EXIT
                DO It=Ic, Ny0-1
                    C=CALCULATE_CORRECTORS_FOR_TRIG_INT(Y0(Ic), Y0(It), Y0(It+1))
                    C=-C
                    DO Jfunc=1, SIZE(GR_TABLE%TF)
                        DO J=FUNC,  DERIV_2
                            DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                                GR_TABLE%TF(Jfunc)%F_antid(&
                                    It, Ic, Ir, J)= SUM(GR_TABLE%TF(Jfunc)%F_func_der(:,Ir,It, J)*C)
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
            CALL FIX_ANTID_NEAR_ZERO(GR_TABLE)
            CALL FINALIZE_ANTIDS(GR_TABLE)
            CALL GATHER_TABLE_ANTIDS(GR_TABLE, mpi)

        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_ANTIDS(GR_TABLE)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER::Ic, It, J, Jfunc, Ir
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0, alpha=>GR_TABLE%TABLE%alpha,&
                Ny0=>GR_TABLE%TABLE%Ny0,&
                N_int0=>GR_TABLE%TABLE%N_int0)

            DO Jfunc=1, SIZE(GR_TABLE%TF)
                DO J=FUNC, DERIV_2
                    DO Ir=1, GR_TABLE%TF(Jfunc)%Nrr
                        DO Ic=N_int0(1), N_int0(2)
                            DO It=Ny0-2, 0, -1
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
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0, alpha=>GR_TABLE%TABLE%alpha,&
                Ny0=>GR_TABLE%TABLE%Ny0,&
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
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0, alpha=>GR_TABLE%TABLE%alpha,&
                Ny0=>GR_TABLE%TABLE%Ny0,&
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
        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0,&
                Ny0=>GR_TABLE%TABLE%Ny0,&
                N_int0=>GR_TABLE%TABLE%N_int0,&
                Ns=>SIZE(GR_TABLE%TF),&
                TF=>GR_TABLE%TF&
                &)

            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Jfunc, I, Ir, J)
            !$OMP DO SCHEDULE(GUIDED)
            DO Jfunc=1, Ns 

                DO I=0, Ny0-1
                    DO Ir=1, TF(Jfunc)%Nrr
                        
                        GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, FUNC)=POL_LEG3_TO_POL_MONOM2(&
                            &GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, FUNC),Y0(I), Y0(I+1) )

                        GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_1)=POL_LEG3_TO_POL_MONOM2(&
                            &GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_1),Y0(I), Y0(I+1) )
#ifndef first_harmonics
                        GR_TABLE%TF(Jfunc)%F_func_der(:, Ir, I, DERIV_2)=C_ZERO
                        DO J=1, MAX_ORDER_F0
                            GR_TABLE%TF(Jfunc)%F_func_der(J-1, Ir, I, DERIV_2)=&
                                -GR_TABLE%TF(Jfunc)%F_func_der(J, Ir, I, DERIV_1)*J
                        ENDDO
#else
                        GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_2)=POL_LEG3_TO_POL_MONOM2(&
                            &GR_TABLE%TF(Jfunc)%F_func_der(:,Ir, I, DERIV_2),Y0(I), Y0(I+1) )
#endif
                    ENDDO
                ENDDO
            ENDDO
            !$OMP ENDDO
            !$OMP ENDPARALLEL
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE PREPARE_ALL_ASYMP_PARTS_PACKED(Nr, Nalpha, P, Y,  SERIES, B_CORR)
        INTEGER, INTENT(IN) :: Nr, Nalpha 
        REAL(DP), INTENT(IN) :: P(:,:)
        REAL(DP), INTENT(IN) :: Y(2)
        TYPE (TENSOR_COMPONENT_SERIES), INTENT(IN) :: SERIES(:) 
        COMPLEX(DP), INTENT(OUT)::B_CORR(0:MAX_ORDER_Y0, 0:1, Nr**2, SIZE(SERIES))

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
                    SERIES(IE_RR)%A_CORR(l))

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
        COMPLEX(DP), INTENT(OUT)::B_CORR(0:MAX_ORDER_Y0, 0:1, Nr1*Nr2, SIZE(SERIES))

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


    FUNCTION PREPARE_ASYMPOTIC_PART_FOR_FUNC(C, A_CORR) RESULT(RES)
        REAL(DP) :: C(1:, 0:, ASYMP_TYPE_MIN:,0: )
        TYPE (ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        COMPLEX(DP)::RES(0: MAX_ORDER_Y0,0:1 )

        INTEGER :: J, Ia, K
        RES=C_ZERO

        DO Ia=A_CORR%ASYMP_TYPE, ASYMP_TYPE_MAX
            DO K=0,1
                DO J=0,  MAX_ORDER_Y0
                    RES(J, K)=RES(J, K)+SUM(C(1:SIZE(A_CORR%TERMS(:, Ia)), J, Ia, K)*A_CORR%TERMS(:, Ia))
                ENDDO
            ENDDO
        ENDDO

        IF (A_CORR%ASYMP_TYPE==IE_RR_ASYMP) RES(0,0)=RES(0,0)+A_CORR%A0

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
        REAL(DP)::x(NN), xa(NN), s, x1, angle(0:GR_TABLE%TABLE%Ny0)
        INTEGER::U,I, K, II(NN), Jr
        COMPLEX(DP)::v(NN, GR_TABLE%TF(Itf)%Nrr,0:2)
        Jr=3
        IF (PRESENT(Ir)) Jr=Ir
        IF (Jr> GR_TABLE%TF(Itf)%Nrr) RETURN
        U=OPEN_FOR_WRITE(".",fname)
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF(Itf))
            angle=ASIN(SQRT( TABLE%Y0/R_TWO))*R_TWO
            DO K=1, GR_TABLE%TABLE%Ny0-1
                s=(angle(K+1)-angle(K))/(NN+1)
                x1=angle(K)
                xa=[(x1+s*I, I=1, NN)]
                x=SIN(xa/R_TWO)

                II=GET_INTERVAL(x,TABLE)
                v=CALCULATE_FUNC_AND_DERIVS_BY_TABLE(II, x, TF)
                DO I=1,NN
                    WRITE(UNIT=U, FMT='(7ES20.10E3)') xa(I), v(I, Jr,0), v(I, Jr,1), v(I, Jr,2)
                ENDDO
            ENDDO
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
        REAL(DP)::x(NN), xa(NN), s, x1, angle(0:GR_TABLE%TABLE%Ny0)
        INTEGER::U,I, K, II(NN), Jr
        COMPLEX(DP)::v(NN, GR_TABLE%TF(Itf)%Nrr,0:2)
        COMPLEX(DP)::v2(NN, GR_TABLE%TF(Itf)%Nrr,0:2)
        COMPLEX(DP)::ua(NN, GR_TABLE%TF(Itf)%Nrr)
        Jr=3
        IF (PRESENT(Ir)) Jr=Ir
        IF (Jr> GR_TABLE%TF(Itf)%Nrr) RETURN
        CALL TEST_INT_COS(GR_TABLE, Itf)
        U=OPEN_FOR_WRITE(".",fname)
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF(Itf))
            angle=ASIN(SQRT( TABLE%Y0/R_TWO))*R_TWO
            DO K=1, GR_TABLE%TABLE%Ny0-1
                s=(angle(K+1)-angle(K))/(NN+1)
                x1=angle(K)
                xa=[(x1+s*I, I=1, NN)]
                IF (MAXVAL(xa) >= R_TWO) EXIT
                x=SIN(xa/R_TWO)
        
                II=GET_INTERVAL(x, TABLE)
                v=CALCULATE_FUNC_AND_DERIVS_BY_TABLE(II, x, TF)
                II=GET_INTERVAL(xa/R_TWO, TABLE)
                v2=CALCULATE_FUNC_AND_DERIVS_BY_TABLE(II, xa/R_TWO, TF)
                !ua=CALCULATE_ANTID_BY_TABLE(II, xa/R_TWO, TF)
                DO I=1,NN
                    WRITE(UNIT=U, FMT='(15ES20.10E3)') xa(I)/R_TWO, v(I, Jr,0), v2(I, Jr, 0),&
                        v(I, Jr, 1), v2(I, Jr, 1), v(I, Jr, 2), v2(I, Jr, 2), ua(I, Jr)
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
!            DO I=RC_H_LP, RC_H_LT
!                CALL GET_SCALAR_GRAD_LOG(GR_TABLE, I)
!            ENDDO
!            CALL GET_SCALAR_GRAD_LOG(GR_TABLE, RC_H_RL)
        ENDSELECT
        GR_TABLE%QUADRATURE_SWITCHES(N_Q_SWITCH)=R_ONE
        DO I=1, N_Q_SWITCH
            GR_TABLE%QUADRATURE_SWITCHES(I)=&
                MAXVAL(GR_TABLE%QUADRATURE_SWITCHES(I-1:I))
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
        RES=CALCULATE_BY_TABLE(II, x, FT, FUNC)
    ENDFUNCTION

    FUNCTION CALCULATE_DERIV_1_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr)
        RES=CALCULATE_BY_TABLE(II, x, FT, DERIV_1)
    ENDFUNCTION

    FUNCTION CALCULATE_DERIV_12_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr,1:2)
        RES(:,:,1) = CALCULATE_BY_TABLE(II, x, FT, DERIV_1)
        RES(:,:,2) = CALCULATE_BY_TABLE(II, x, FT, DERIV_2)
    ENDFUNCTION

    FUNCTION CALCULATE_FUNC_AND_DERIVS_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr, FUNC:DERIV_2)
        INTEGER:: I
        DO I=FUNC, DERIV_2
            RES(:, :, I) = CALCULATE_BY_TABLE(II, x, FT, I)
        ENDDO
    ENDFUNCTION


    FUNCTION CALCULATE_BY_TABLE(II, x, FT, F_kind) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        INTEGER, INTENT(IN) :: F_kind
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
    
    FUNCTION CALCULATE_ANTID_BY_TABLE(c, t1, t2, GR_TABLE, Itf, F_kind) RESULT(RES)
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
                Y0=>GR_TABLE%TABLE%Y0,&
                alpha=>GR_TABLE%TABLE%alpha)   
            IF (c < TABLE%Y0(1)) THEN 
                Imult=0
                c0=R_ZERO
            ELSE
                c0=SQRT(c/R_TWO)
                Imult=GET_INTERVAL(c0, TABLE)
            ENDIF

            IF (t1 < TABLE%Y0(1)) THEN 
                Isc(1) = 0
            ELSE
                Isc(1)=GET_INTERVAL(t1, TABLE)
            ENDIF

            Isc(2)=GET_INTERVAL(t2, TABLE)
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
            RES=CALCULATE_TRILINEAR_FUNC(x1, y1, z1, x, y, z,  U)
        ENDASSOCIATE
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


    SUBROUTINE CREATE_INTERVALS(TABLE)
        TYPE( TABLE_STRUCTURE), INTENT(INOUT) :: TABLE
        REAL(DP) :: min_x, min_step
        REAL(DP) ::  max_x,  g
        INTEGER :: N,I, N1(1)
        REAL(DP):: log_g, s, u0, x1
        min_x=R_ZERO
        ASSOCIATE(log_g=>TABLE%lg, g=>TABLE%g, max_x=>TABLE%max_x,&
                y1=>TABLE%min_y0)
            log_g=LOG(g)
            x1=max_x-min_x
            IF (x1<=EPSILON(R_ONE)) RETURN
            N=GET_POSITION_LOG_DIST(x1,  y1, g, log_g)+1
            TABLE%Ny0=N
            ALLOCATE(TABLE%Y0(0:N))
            ASSOCIATE(X=>TABLE%Y0)
                u0=min_step*(g**(N)-R_ONE)/(g-R_ONE)+min_x
                IF (u0 > R_ONE ) THEN 
                    IF (min_x-(u0-R_ONE) > R_ZERO ) THEN
                        min_x=min_x-(u0-R_ONE)
                    ELSE
                        y1=y1*max_x/u0
                    ENDIF 
                ENDIF

                X(0)=min_x
                s=y1/R_TWO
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
                ALLOCATE(TABLE%alpha(0:N))
                TABLE%alpha=R_TWO*ASIN(X)
                X=R_TWO*X**2
            ENDASSOCIATE
        ENDASSOCIATE
    ENDSUBROUTINE

    FUNCTION GET_FIRST_NODE(s, dtheta, dphi) RESULT(RES)
        REAL(DP),INTENT(IN)::s,dtheta,dphi
        REAL(DP)::RES
        RES=1e-10_DP*MIN(dtheta/DEG2RAD(R_ONE),&
            &dphi/DEG2RAD(R_ONE),s/1.5696e-4_DP)
    ENDFUNCTION



    SUBROUTINE GATHER_TABLE_FUNCS(GR_TABLE, mpi)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: I
        DO I=1, SIZE(GR_TABLE%TF)
                CALL GATHER_ARRAY(GR_TABLE%TF(I)%F_func_der(:, :, :, FUNC),mpi)
                CALL GATHER_ARRAY(GR_TABLE%TF(I)%F_func_der(:, :, :, DERIV_1),mpi)
#ifdef first_harmonics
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

    PURE FUNCTION GET_SINGLE_INTERVAL(x,TABLE) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER::RES
        RES=GET_POSITION_LOG_DIST(x,TABLE%min_y0,TABLE%g, TABLE%lg)
    ENDFUNCTION

    PURE FUNCTION GET_MANY_INTERVALS(x,TABLE) RESULT(RES)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER::RES(SIZE(x))

        RES=GET_POSITION_LOG_DIST(x,TABLE%min_y0,TABLE%g, TABLE%lg)
    ENDFUNCTION

END MODULE  TABLE_FUNCTIONS
