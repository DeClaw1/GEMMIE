MODULE  TABLE_FUNCTIONS
    USE PRECISION_CONTROL_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE ANALYTICAL_INTEGRATION_MODULE, ONLY: MAX_COS_ORDER,&
        CONVERT_COEFFS_FOR_G_CMP , G_COEFFS_LEN
    USE Lateral_Integration_Utilities

    USE EXPAND_GREEN_SCALARS_MODULE
    USE LOGGER_MODULE
    USE INTEGRATION_TRICKS
    USE MPI_UTILITIES_MODULE
    USE TIMER_MODULE
    IMPLICIT NONE
    PRIVATE

    INTERFACE
        PURE FUNCTION REAL_FUNC(x) RESULT(RES)
            IMPORT DP
            REAL(DP),INTENT(IN)::x
            REAL(DP)::RES
        ENDFUNCTION
        PURE FUNCTION COMPLEX_FUNC(x) RESULT(RES)
            IMPORT DP
            REAL(DP),INTENT(IN)::x
            COMPLEX(DP)::RES
        ENDFUNCTION
        PURE FUNCTION REAL_FUNC2(x,s) RESULT(RES)
            IMPORT DP
            REAL(DP),INTENT(IN)::x,s
            REAL(DP)::RES
        ENDFUNCTION
    ENDINTERFACE




    INTEGER,         PARAMETER :: X_CHANGE_POW=2
    REAL(DP), PUBLIC, PARAMETER::X_CHANGE=R_TWO**(-X_CHANGE_POW)

    INTEGER,           PARAMETER::STEP_POW=32 !IT IS SAFER  NOT TO INCREASE!!!
    REAL(DP), PUBLIC,  PARAMETER::GEOM_STEP=R_TWO**(R_ONE/STEP_POW)

    REAL(DP), PUBLIC,  PARAMETER::LOG_GEOM_STEP=LOG(R_TWO)/STEP_POW
    REAL(DP), PUBLIC, PARAMETER::Y_CHANGE=R_ONE-R_TWO*X_CHANGE**2
    REAL(DP), PUBLIC, PARAMETER:: GAMMA_CHANGE_DEG=R_TWO*ASIN(X_CHANGE)/PI*180.0_DP

    REAL(DP), PARAMETER ::SCALE_B0=R_ONE-R_TWO**(-7)



    INTEGER,PARAMETER:: GAUSS_N_S_MAX=512
    INTEGER,PARAMETER:: GAUSS_N_R_MAX=32

    INTEGER, PARAMETER :: MAX_ORDER_Y=MAX_COS_ORDER

    INTEGER, PARAMETER :: MAX_ORDER_Y0=3
    INTEGER, PARAMETER :: MAX_ORDER_S=3

    INTEGER, PARAMETER :: COMBINER_LEN=10

    TYPE TABLE_STRUCTURE
        INTEGER, ALLOCATABLE :: MAPPER(:,:,:)
        REAL(DP) :: g(2)
        REAL(DP) :: lg(2)
        REAL(DP) :: min_x0, max_x, min_y1, min_y2, max_y
        REAL(DP) :: min_y0
        REAL(DP) :: min_step_y1
        INTEGER  :: min_x_pow2, max_x_pow2
        INTEGER  :: N_corr
        REAL(DP) :: x_corr 
        INTEGER :: My
        INTEGER :: Nx, Ny0, Ny1, Ny2
        INTEGER ::  Ly1, Ly2
        !       REAL(DP), ALLOCATABLE :: X(:)
        REAL(DP), ALLOCATABLE :: Y0(:), Y1(:), Y2(:)
        REAL(DP), ALLOCATABLE :: dist(:,:,:)
        INTEGER :: N
        INTEGER :: N_I1, N_I2 !to work only with intervals from N_I1 to N_I2
        REAL(DP), ALLOCATABLE :: C_Y0(:,:,:), C_Y1(:,:,:), C_Y2(:,:,:)
        !coefficients to transfrom series to function
    ENDTYPE

    TYPE COMPLEX_ARRAY3
        COMPLEX(DP), ALLOCATABLE:: C(:,:,:) 
    ENDTYPE

    TYPE TABLE_FUNCTION
        COMPLEX(DP) :: CORR_MULT=C_ZERO
        COMPLEX(DP) :: CORR_MULT2(3)=C_ZERO
        REAL(DP)    :: s=-R_ONE
        COMPLEX(DP), ALLOCATABLE  :: F_cos(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_cos_der(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_cos1(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_cos2(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_cos0(:,:)
        TYPE(COMPLEX_ARRAY3), ALLOCATABLE::G(:)
        PROCEDURE(REAL_FUNC), POINTER,NOPASS::CORR_FUNC=>NULL()
        PROCEDURE(REAL_FUNC), POINTER,NOPASS::CORR_DERIV_FUNC=>NULL()

        PROCEDURE(REAL_FUNC2), POINTER,NOPASS::CORR_FUNC2=>NULL()
        PROCEDURE(REAL_FUNC2), POINTER,NOPASS::CORR_DERIV_FUNC2=>NULL()
    ENDTYPE

    TYPE GREEN_SCALARS_TABLE_TYPE
        TYPE(TABLE_STRUCTURE) :: TABLE
        TYPE(TABLE_FUNCTION), ALLOCATABLE :: TF(:) ! 4 or 5 depends on tensor type 
    ENDTYPE


    PUBLIC :: TABLE_STRUCTURE, GREEN_SCALARS_TABLE_TYPE, TABLE_FUNCTION
    PUBLIC :: CREATE_TABLE_STRUCTURE, PREPARE_GREENS_SCALARS_TABLE

    PUBLIC :: REAL_FUNC, COMPLEX_FUNC

    PUBLIC :: SERIES_TO_TABLE_FUNC

    PUBLIC :: CALCULATE_FUNC_BY_TABLE_2
    PUBLIC :: CALCULATE_FUNC_BY_TABLE_DERIVATIVE_2

    PUBLIC::REAL_ZERO_CONST
    PUBLIC :: DUMP_SCALAR, VALIDATE_SPLINE
    PUBLIC :: GET_POSITION_LOG_DIST
CONTAINS

    FUNCTION PREPARE_GREENS_SCALARS_TABLE(GRID,s, N, N_I1, N_I2, NG,    Ng_s, Ng_r, m_y) RESULT(GR_TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP),INTENT(IN)::s
        INTEGER, INTENT(IN) :: N, N_I1, N_I2, NG
        TYPE(GREEN_SCALARS_TABLE_TYPE) :: GR_TABLE
        REAL(DP),INTENT(IN),OPTIONAL::m_y
        INTEGER, INTENT(IN), OPTIONAL::Ng_s, Ng_r
        INTEGER::I
        INTEGER::Ng_s1, Ng_r1

        Ng_s1=GAUSS_N_S_MAX
        Ng_r1=GAUSS_N_R_MAX

        IF (PRESENT(Ng_s)) Ng_s1=Ng_s
        IF (PRESENT(Ng_r)) Ng_r1=Ng_r

        IF (PRESENT(m_y)) THEN
            CALL CREATE_TABLE_STRUCTURE(GRID,s, N, N_I1, N_I2, GR_TABLE%TABLE, Ng_s1, Ng_r1, m_y)
        ELSE
            CALL CREATE_TABLE_STRUCTURE(GRID,s, N, N_I1, N_I2, GR_TABLE%TABLE, Ng_s1, Ng_r1, R_ONE)
        ENDIF
        ALLOCATE(GR_TABLE%TF(NG))

        DO I=1,NG

            ALLOCATE(GR_TABLE%TF(I)%F_cos0(0:MAX_ORDER_Y0, 0: GR_TABLE%TABLE%Ny0-1))
            ALLOCATE(GR_TABLE%TF(I)%F_cos(0:MAX_ORDER_Y0, 0: GR_TABLE%TABLE%Ny0-1))
            ALLOCATE(GR_TABLE%TF(I)%F_cos_der(1:MAX_ORDER_Y0, 0: GR_TABLE%TABLE%Ny0-1))

            ALLOCATE(GR_TABLE%TF(I)%F_cos1(0:GR_TABLE%TABLE%My, -COMBINER_LEN : GR_TABLE%TABLE%Ny1-1))
            ALLOCATE(GR_TABLE%TF(I)%F_cos2(0:GR_TABLE%TABLE%My, -COMBINER_LEN : GR_TABLE%TABLE%Ny2-1))


            GR_TABLE%TF(I)%F_cos0=C_ZERO
            GR_TABLE%TF(I)%F_cos1=C_ZERO
            GR_TABLE%TF(I)%F_cos2=C_ZERO
        ENDDO
    ENDFUNCTION

    SUBROUTINE CREATE_TABLE_STRUCTURE(GRID,s, N, N_I1, N_I2, TABLE,  Ng_s, Ng_r, m_y)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP), INTENT(IN)::s
        INTEGER,  INTENT(IN) :: N, N_I1, N_I2
        TYPE(TABLE_STRUCTURE), INTENT(OUT)  :: TABLE
        REAL(DP), INTENT(IN), OPTIONAL::m_y
        INTEGER, INTENT(IN), OPTIONAL::Ng_s, Ng_r
        REAL(DP) :: tmp,d0, b0
        REAL(DP) :: u1, u2, g_tmp
        REAL(DP) ::dist(2,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        REAL(DP) , ALLOCATABLE :: TMP_Y1(:), TMP_Y2(:)
        INTEGER::counts(3)
        INTEGER::I,K
        INTEGER::Ng_s1, Ng_r1
        IF (ALLOCATED(TABLE%MAPPER)) DEALLOCATE(TABLE%MAPPER)
        IF (ALLOCATED(TABLE%Y1)) DEALLOCATE(TABLE%Y1)
        IF (ALLOCATED(TABLE%Y2)) DEALLOCATE(TABLE%Y2)
        IF (ALLOCATED(TABLE%dist)) DEALLOCATE(TABLE%dist)
        ALLOCATE(TABLE%MAPPER(GRID%Ntheta,GRID%Ntheta,GRID%Nphi))
        ALLOCATE(TABLE%dist(GRID%Ntheta,GRID%Ntheta,GRID%Nphi))
        TABLE%max_y=R_ONE  
        IF (PRESENT(m_y)) TABLE%max_y=m_y

        Ng_s1=GAUSS_N_S_MAX
        Ng_r1=GAUSS_N_R_MAX
        IF (PRESENT(Ng_s)) Ng_s1=Ng_s
        IF (PRESENT(Ng_r)) Ng_r1=Ng_r

        !TABLE%min_x0=GET_FIRST_NODE(s, Ng_s1, Ng_r1, GRID%dphi, MINVAL(GRID%Dtheta) )
        !  TABLE%min_x0=GET_FIRST_NODE(s, 512, 512, GRID%dphi, MINVAL(GRID%Dtheta) )

        TABLE%min_y0=1d-10

        TABLE%g=GEOM_STEP
        TABLE%g(2)=(GEOM_STEP)

        TABLE%lg=LOG(TABLE%g)


        CALL OBTAIN_DISTANCES(GRID, dist,d0)
        TABLE%DIST=COS_DIST_2_SIN(dist)
        TABLE%min_step_y1=GET_SIN_STEP(d0)
        PRINT*, RAD2DEG(ACOS(d0))
        PRINT*, RAD2DEG(ASIN(TABLE%min_step_y1))
        TABLE%min_y1=X_CHANGE
        PRINT*, TABLE%min_y1
        CALL CREATE_INTERVALS_COS22( TABLE%min_y1, R_ONE, TABLE%min_step_y1  ,&
            & TABLE%g(2), TMP_Y1, TMP_Y2)
    
        ALLOCATE(TABLE%Y1(-COMBINER_LEN:UBOUND(TMP_Y1,1)))
        ALLOCATE(TABLE%Y2(-COMBINER_LEN:UBOUND(TMP_Y2,1)))
        TABLE%Y1(0:)=TMP_Y1
        TABLE%Y2(0:)=TMP_Y2


        TABLE%Ny1=UBOUND(TABLE%Y1, 1)
        TABLE%Ny2=UBOUND(TABLE%Y2, 1)

        CALL PREPARE_MAPPER(GRID, dist, TABLE, counts)

        TABLE%max_x=TABLE%max_x+TABLE%min_step_y1*2

!        TABLE%MAPPER=0

        b0=R_ZERO
        CALL CREATE_INTERVALS_COS22( b0, TABLE%max_x, TABLE%min_y0, TABLE%g(1), TABLE%Y0)

        K=MINLOC(ABS(TABLE%Y0-TABLE%Y1(0)),1)
        IF (TABLE%Y0(K)>TABLE%Y1(0)) K=K-1
        TABLE%Y1(-COMBINER_LEN:-1)=TABLE%Y0(K-COMBINER_LEN+1:K)

        K=MINLOC(ABS(TABLE%Y0-TABLE%Y2(0)),1)
        IF (TABLE%Y0(K)>TABLE%Y2(0)) K=K-1
        TABLE%Y2(-COMBINER_LEN:-1)=TABLE%Y0(K-COMBINER_LEN+1:K)

        PRINT*,TABLE%min_step_y1,TABLE%min_y1, TABLE%max_x, RAD2DEG(ACOS(d0))


        TABLE%Ny0=SIZE(TABLE%Y0)-1


        TABLE%My=MAX_ORDER_Y



        CALL LOGGER("******************* TABLE PARAMETERS ************");
        CALL PRINT_CALC_NUMBER("FORMAL GAMMA SWITCH:             ", GAMMA_CHANGE_DEG)
!        CALL PRINT_CALC_NUMBER("SWITCH FROM SINE TO COSINE AT:   ", R_TWO*ASIN(TABLE%max_x)/PI*180.0_DP)
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT NUMERICAL PART:   ", TABLE%g(1))
        CALL PRINT_CALC_NUMBER("INTERVALS AT NUMERICAL PART       :   ", TABLE%Ny0)
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT ANALYTICAL PART: ", TABLE%g(2))
        CALL PRINT_CALC_NUMBER("INTERVALS AT ANALYTICAL PART:        ", TABLE%Ny1+TABLE%Ny2)
        CALL PRINT_CALC_NUMBER("POLYNOMIAL ORDER AT COSINE PART: ", TABLE%My )

        tmp=counts(1)/REAL(SUM(counts))
        CALL PRINT_CALC_NUMBER("NUMERICAL INTEGRATION PORTION:   ", tmp)

        !        STOP "TEST"
        IF (ALLOCATED(TABLE%C_Y1)) DEALLOCATE(TABLE%C_Y1)
        IF (ALLOCATED(TABLE%C_Y2)) DEALLOCATE(TABLE%C_Y2)

        TABLE%N=N
        TABLE%N_I1=N_I1
        IF (N_I2 < 0) THEN
            TABLE%N_I2=TABLE%Nx-1
        ELSE
            TABLE%N_I2=N_I2
        ENDIF

        ALLOCATE(TABLE%C_Y0(1:N, 0:MAX_ORDER_Y0, 0:TABLE%Ny0-1))
        ALLOCATE(TABLE%C_Y1(1:N,0:TABLE%My, -COMBINER_LEN : TABLE%Ny1-1))
        ALLOCATE(TABLE%C_Y2(1:N,0:TABLE%My, -COMBINER_LEN : TABLE%Ny2-1))


        DO I=0, TABLE%Ny0-1
            TABLE%C_Y0(:,0:1,I)=PROCESS_LEG_POLS_TYPE2(TABLE%Y0(I),TABLE%Y0(I+1), N, 1)
        ENDDO

        DO I=-COMBINER_LEN, TABLE%Ny1-1
            TABLE%C_Y1(:,0:MAX_ORDER_Y-2,I)=PROCESS_LEG_POLS_TYPE2(TABLE%Y1(I),TABLE%Y1(I+1),N, MAX_ORDER_Y-2)
        ENDDO

        DO I=-COMBINER_LEN, TABLE%Ny2-1
            TABLE%C_Y2(:,0:MAX_ORDER_Y-2,I)=PROCESS_LEG_POLS_TYPE2(TABLE%Y2(I),TABLE%Y2(I+1),N, MAX_ORDER_Y-2)
        ENDDO

        tmp=(SIZE(TABLE%C_Y0)+SIZE(TABLE%C_Y1)+SIZE(TABLE%C_Y2))*R_SIZE/1024.0_DP/1024.0_DP/1024.0_DP

        CALL PRINT_LOCAL_STORAGE_SIZE("STORAGE SPACE FOR TRANSFORMATION COEFFS: ", tmp)
    ENDSUBROUTINE
    !#define safe_search
#define old_find_position
    ELEMENTAL FUNCTION GET_POSITION_X(x,TABLE) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER::RES, TMP
        REAL(DP)::u
#ifdef safe_search
        RES=0
        IF (x<TABLE%min_x0) RETURN
#endif
#ifdef old_find_position
        RES=INT(-(LOG(TABLE%min_x0/x))/TABLE%lg(1))+1
#else
        u=x/TABLE%x_corr
        u=u*u !u**2
        u=u*u !u**4
        u=u*u !u**8
        u=u*u !u**16
        u=u*u !u**32
        RES=EXPONENT(u)
        RES=RES-TABLE%N_corr*STEP_POW-1
#endif
    ENDFUNCTION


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


    !ELEMENTAL FUNCTION GET_POSITION_2(x,TABLE) RESULT(RES)
    FUNCTION GET_POSITION_2(x,TABLE) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER::RES
        RES=0
        RES=FLOOR(x/TABLE%min_y0)
        IF (x<RES*TABLE%min_y0 .OR. x>(RES+1)*TABLE%min_y0) THEN
            PRINT*,x, RES, TABLE%min_y0
            PRINT*, "SSSS"
            STOP
        ENDIF
    ENDFUNCTION



    !#define use_monoms

    !#define use_funcs

    SUBROUTINE SERIES_TO_TABLE_FUNC(FC, GR_TABLE, Itf, F_IND, A,  CORR_FUNC_COEFFS)
        USE SPLINE_MODULE
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        INTEGER,INTENT(IN)::F_IND(:)
        COMPLEX(DP), OPTIONAL,INTENT(IN)::A
        PROCEDURE(ASSYMP_COS_EXPAND), POINTER,INTENT(IN), OPTIONAL::CORR_FUNC_COEFFS
        INTEGER, PARAMETER ::QP = SELECTED_REAL_KIND(30)
        REAL(DP)::xx,yy
        COMPLEX(DP)::Sx(0:1)
        COMPLEX(DP)::Sy(0:GR_TABLE%TABLE%My)
        COMPLEX(DP)::CS(0:GR_TABLE%TABLE%My)
        COMPLEX(DP)::S_TMP(0:10), F3
        REAL(DP) :: TMP(0:3,0:3)
        INTEGER::I, J, N, NF, NP
        INTEGER::I_sin,I_cos
        NF=SIZE(FC)
        GR_TABLE%TF(Itf)%CORR_MULT=C_ZERO
        GR_TABLE%TF(Itf)%CORR_FUNC=>REAL_ZERO_CONST
        GR_TABLE%TF(Itf)%CORR_DERIV_FUNC=>REAL_ZERO_CONST
        IF (PRESENT(A)) THEN
            GR_TABLE%TF(Itf)%CORR_MULT=A
        ENDIF

        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0,&
                Y1=>GR_TABLE%TABLE%Y1,&
                Y2=>GR_TABLE%TABLE%Y2,&
                C_Y0=>GR_TABLE%TABLE%C_Y0,&
                C_Y1=>GR_TABLE%TABLE%C_Y1,&
                C_Y2=>GR_TABLE%TABLE%C_Y2,&
                My=>GR_TABLE%TABLE%My&
                &)

!#define old

            DO I=0, GR_TABLE%TABLE%Ny0-1
                DO J=0, 1
                    Sy(J)=SUM(FC*GR_TABLE%TABLE%C_Y0(:,J,I))
                ENDDO
                IF (PRESENT(A) ) THEN
#ifdef old
                    IF (Itf /= 4 ) THEN
                        CS(0:1)=A*CORR_FUNC_COEFFS(Y0(I), Y0(I+1), 1)
                        Sy(0: 1)=Sy(0: 1)+CS(0: 1)
                    ENDIF
                    IF (Itf==3) THEN 
                        IF (ABS(GR_TABLE%TF(Itf)%CORR_MULT2(3))>TINY(R_ONE)) THEN 
                            CS(0:1)=EXPAND_ASSYMP_3(SQRT(Y0(I)/R_TWO),&
                                SQRT(Y0(I+1)/R_TWO), &
                                GR_TABLE%TF(Itf)%s, GR_TABLE%TF(Itf)%CORR_MULT2(1), GR_TABLE%TF(Itf)%CORR_MULT2(2))
                            CS(0:1)=CS(0:1)*GR_TABLE%TF(Itf)%CORR_MULT2(3)
                            Sy(0:1)=Sy(0:1)+CS(0:1)
                            Sy(2:)=C_ZERO
                        ENDIF
#else
                    IF (Itf < 3 ) THEN
                        CS(0:1)=A*CORR_FUNC_COEFFS(Y0(I), Y0(I+1), 1)
                        Sy(0: 1)=Sy(0: 1)+CS(0: 1)
                    ENDIF
                    IF (Itf==3) THEN 
                        TMP(0:1,:)=EXPAND_LOG_MANY(Y0(I), Y0(I+1), GR_TABLE%TF(Itf)%s, 3, 1)
                        CS(0)=SUM(TMP(0,0:2)*GR_TABLE%TF(Itf)%CORR_MULT2)


                        CS(1)=SUM(TMP(1,0:2)*GR_TABLE%TF(Itf)%CORR_MULT2)

                        Sy(0:1)=Sy(0:1)+CS(0:1)
                        Sy(2:)=C_ZERO
#endif
                    ELSEIF (Itf==4) THEN
                        TMP=EXPAND_INV_SQRT_MANY(Y0(I), Y0(I+1), GR_TABLE%TF(Itf)%s, 3, 3)
                        CS(0)=TMP(0,0)*A+SUM(TMP(0,1:3)*GR_TABLE%TF(Itf)%CORR_MULT2)

                        CS(0)=CS(0)-(A+SUM(GR_TABLE%TF(Itf)%CORR_MULT2))

                        CS(1)=TMP(1,0)*A+SUM(TMP(1,1:3)*GR_TABLE%TF(Itf)%CORR_MULT2)
                        Sy(0:1)=Sy(0:1)+CS(0:1)
                        Sy(2:)=C_ZERO
                    ENDIF
                ENDIF
                GR_TABLE%TF(Itf)%F_cos0(0:1, I)=Sy(0:1)

            ENDDO



            DO I=-COMBINER_LEN, GR_TABLE%TABLE%Ny1-1

                DO J=0, MAX_ORDER_Y-2
                    Sy(J)=SUM(FC*GR_TABLE%TABLE%C_Y1(:,J,I))
                ENDDO
               
                IF (PRESENT(A) ) THEN
#ifdef old
                    IF (Itf /= 4 ) THEN
                        CS=A*CORR_FUNC_COEFFS(GR_TABLE%TABLE%Y1(I),&
                            GR_TABLE%TABLE%Y1(I+1), My)
                        Sy(0:MAX_ORDER_Y)=Sy(0:MAX_ORDER_Y)+CS(0:MAX_ORDER_Y)
                    ENDIF
                    IF (Itf==3) THEN 
                        IF (ABS(GR_TABLE%TF(Itf)%CORR_MULT2(3))>TINY(R_ONE)) THEN 
                            CS(0:1)=EXPAND_ASSYMP_3(SQRT(Y1(I)/R_TWO),&
                                SQRT(Y1(I+1)/R_TWO), &
                                GR_TABLE%TF(Itf)%s, GR_TABLE%TF(Itf)%CORR_MULT2(1),&
                                GR_TABLE%TF(Itf)%CORR_MULT2(2))
                            CS(0:1)=CS(0:1)*GR_TABLE%TF(Itf)%CORR_MULT2(3)
                            Sy(0:1)=Sy(0:1)+CS(0:1)
                            Sy(2:)=C_ZERO
                        ENDIF
#else
                    IF (Itf < 3 ) THEN
                        CS=A*CORR_FUNC_COEFFS(GR_TABLE%TABLE%Y1(I),&
                            GR_TABLE%TABLE%Y1(I+1), My)
                        Sy(0:MAX_ORDER_Y)=Sy(0:MAX_ORDER_Y)+CS(0:MAX_ORDER_Y)
                    ENDIF
                    IF (Itf==3) THEN
                        TMP=EXPAND_LOG_MANY(Y1(I), Y1(I+1), GR_TABLE%TF(Itf)%s, 3, 3)
                        DO J=0,  MAX_ORDER_Y-2
                            CS(J)=SUM(TMP(J,0:2)*GR_TABLE%TF(Itf)%CORR_MULT2)
                        ENDDO
                        Sy(0:MAX_ORDER_Y-2)=Sy(0:MAX_ORDER_Y-2)+CS(0:MAX_ORDER_Y-2)
#endif
                    ELSEIF (Itf == 4) THEN
                        TMP=EXPAND_INV_SQRT_MANY(Y1(I), Y1(I+1), GR_TABLE%TF(Itf)%s, 3, 3)
                        DO J=0,  MAX_ORDER_Y-2
                            CS(J)=TMP(J,0)*A+SUM(TMP(J,1:3)*GR_TABLE%TF(Itf)%CORR_MULT2)
                        ENDDO
                        CS(0)=CS(0)-(A+SUM(GR_TABLE%TF(Itf)%CORR_MULT2))
                        Sy(0:MAX_ORDER_Y-2)=Sy(0:MAX_ORDER_Y-2)+CS(0:MAX_ORDER_Y-2)
                    ENDIF
                ENDIF
                GR_TABLE%TF(Itf)%F_cos1(0:MAX_ORDER_Y-2,I)=Sy(0:MAX_ORDER_Y-2)
            ENDDO

            DO I=-COMBINER_LEN, GR_TABLE%TABLE%Ny2-1
                DO J=0, MAX_ORDER_Y-2
                    Sy(J)=SUM(FC*GR_TABLE%TABLE%C_Y2(:,J,I))
                ENDDO

                IF (PRESENT(A) ) THEN
#ifdef old
                    IF (Itf /= 4 ) THEN
                        CS=A*CORR_FUNC_COEFFS(GR_TABLE%TABLE%Y2(I),&
                            GR_TABLE%TABLE%Y2(I+1), My)
                        Sy(0:MAX_ORDER_Y)=Sy(0:MAX_ORDER_Y)+CS(0:MAX_ORDER_Y)
                    ENDIF
                    IF (Itf==3) THEN
                        IF (ABS(GR_TABLE%TF(Itf)%CORR_MULT2(3))>TINY(R_ONE)) THEN 
                            CS(0:1)=EXPAND_ASSYMP_3(SQRT(Y2(I)/R_TWO),&
                                SQRT(Y2(I+1)/R_TWO), &
                                GR_TABLE%TF(Itf)%s, GR_TABLE%TF(Itf)%CORR_MULT2(1),&
                                GR_TABLE%TF(Itf)%CORR_MULT2(2))
                            CS(0:1)=CS(0:1)*GR_TABLE%TF(Itf)%CORR_MULT2(3)
                            Sy(0:1)=Sy(0:1)+CS(0:1)
                            Sy(2:)=C_ZERO
                        ENDIF
#else
                    IF (Itf < 3 ) THEN
                        CS=A*CORR_FUNC_COEFFS(GR_TABLE%TABLE%Y2(I),&
                            GR_TABLE%TABLE%Y2(I+1), My)
                        Sy(0:MAX_ORDER_Y)=Sy(0:MAX_ORDER_Y)+CS(0:MAX_ORDER_Y)
                    ENDIF
                    IF (Itf==3) THEN
                        TMP=EXPAND_LOG_MANY(Y2(I), Y2(I+1), GR_TABLE%TF(Itf)%s, 3, 3)
                        DO J=0,  MAX_ORDER_Y-2
                            CS(J)=SUM(TMP(J,0:2)*GR_TABLE%TF(Itf)%CORR_MULT2)
                        ENDDO
                        Sy(0:MAX_ORDER_Y-2)=Sy(0:MAX_ORDER_Y-2)+CS(0:MAX_ORDER_Y-2)
#endif
                    ELSEIF (Itf == 4) THEN
                        TMP=EXPAND_INV_SQRT_MANY(Y2(I), Y2(I+1), GR_TABLE%TF(Itf)%s, 3, 3)
                        DO J=0,  MAX_ORDER_Y-2
                            CS(J)=TMP(J,0)*A+SUM(TMP(J,1:3)*GR_TABLE%TF(Itf)%CORR_MULT2)
                        ENDDO
                        CS(0)=CS(0)-(A+SUM(GR_TABLE%TF(Itf)%CORR_MULT2))
                        Sy(0:MAX_ORDER_Y-2)=Sy(0:MAX_ORDER_Y-2)+CS(0:MAX_ORDER_Y-2)
                    ENDIF
                ENDIF
                GR_TABLE%TF(Itf)%F_cos2(0:MAX_ORDER_Y-2,I)=Sy(0:MAX_ORDER_Y-2)
            ENDDO

#define smooth_tail
#ifdef smooth_tail
            
            CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y0, GR_TABLE%TF(Itf)%F_cos0, 3)

            IF (Itf/=3) THEN
               CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y1, GR_TABLE%TF(Itf)%F_cos1, MAX_ORDER_Y)
               CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y2, GR_TABLE%TF(Itf)%F_cos2, MAX_ORDER_Y)
            ELSE
                CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y1, GR_TABLE%TF(Itf)%F_cos1,  - 5)
                CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y2, GR_TABLE%TF(Itf)%F_cos2,  - 5)
            ENDIF
#else
            GR_TABLE%TF(Itf)%F_cos0(2:,:)=C_ZERO
            GR_TABLE%TF(Itf)%F_cos1(2:,:)=C_ZERO
            GR_TABLE%TF(Itf)%F_cos2(2:,:)=C_ZERO
#endif
            DO I=0, GR_TABLE%TABLE%Ny0-1
                GR_TABLE%TF(Itf)%F_cos(:,I)=POL_LEG3_TO_POL_MONOM2(&
                        &GR_TABLE%TF(Itf)%F_cos0(:,I),Y0(I), Y0(I+1) )
                DO J=1,3
                    GR_TABLE%TF(Itf)%F_cos_der(J,I)=-GR_TABLE%TF(Itf)%F_cos(J,I)*J
                ENDDO
            ENDDO

        END ASSOCIATE
      !  IF (Itf<3)
        CALL CREATE_EXPANSION_ALONG_THETA_PHI(GR_TABLE%TABLE,F_IND,GR_TABLE%TF(Itf))
    ENDSUBROUTINE

    SUBROUTINE DUMP_SCALAR(GR_TABLE,Itf,fname)
        USE IO_UTILITIES 
        USE SPLINE_MODULE
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER, PARAMETER::NN=50000
        REAL(DP)::x(NN),s,u1, u2, x1,x2
        INTEGER::U,I,J(NN)
        COMPLEX(DP)::v1(NN),v2(NN)
        COMPLEX(DP)::v3(NN),v4(NN)
        COMPLEX(DP):: CC(0:50)
        U=OPEN_FOR_WRITE(".",fname)
        x1=GR_TABLE%TABLE%Y0(1)
        x2=R_ONE!GR_TABLE%TABLE%MAX_X

        s=(x2-x1)/NN
        x=[(x1+s*I, I=0, NN-1)]
        J=GET_POSITION_ALL(x,GR_TABLE%TABLE)
        v1=C_ZERO
        v2=C_ZERO
        !        v1=CALCULATE_FUNC_BY_TABLE_ALL_IND(J,GR_TABLE%TABLE,GR_TABLE%TF(Itf),x)
        !        v3=CALCULATE_DERIV_BY_TABLE_ALL_IND(J,GR_TABLE%TABLE,GR_TABLE%TF(Itf),x)
        !            CALL LIN_2_LOG(GR_TABLE,Itf)
        !  v3=C_ZERO
        !  v4=C_ZERO
        IF (Itf/=6) THEN
            DO I=1, NN
                v2(I)=CALCULATE_FUNC_BY_TABLE_2(GR_TABLE%TABLE,&
                    &GR_TABLE%TF(Itf),x(I))
                v4(I)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_21(GR_TABLE%TABLE,&
                    &GR_TABLE%TF(Itf),x(I))
            ENDDO
        ENDIF
        DO I=1,NN
            WRITE(UNIT=U,FMT='(9ES20.10E3)') x(I), v1(I), v2(I), v3(I), v4(I)
        ENDDO
        CLOSE(U)
    ENDSUBROUTINE




    SUBROUTINE VALIDATE_SPLINE(GR_TABLE,Itf,fname)
        USE IO_UTILITIES 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        CHARACTER(len=*),INTENT(IN)::fname
        REAL(DP)::x,y,y1,y2, ly
        INTEGER::U,I,J(1)
        COMPLEX(DP)::v1, v2, v3, v4
        !  U=OPEN_FOR_WRITE(".",fname)

        DO I=1,10
            x=GR_TABLE%TABLE%Y0(I)
            ly=LOG(x)
            y1=R_ONE-(GR_TABLE%TABLE%Y0(I+1))
            y2=R_ONE-(GR_TABLE%TABLE%Y0(I))
            y=R_ONE-x

           ! PRINT*, REAL(v1),  REAL(v2), REAL(v3), REAL(v4)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE VALIDATE_SPLINE2(GR_TABLE,Itf,fname)
        USE IO_UTILITIES 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        CHARACTER(len=*),INTENT(IN)::fname
        REAL(DP)::x,y,y1,y2, ly
        INTEGER::U,I,J(1)
        COMPLEX(DP)::v1, v2, v3, v4
        !  U=OPEN_FOR_WRITE(".",fname)

        DO I=1,10
            x=GR_TABLE%TABLE%Y0(I)
            ly=LOG(x)
            y1=R_ONE-(GR_TABLE%TABLE%Y0(I+1))
            y2=R_ONE-(GR_TABLE%TABLE%Y0(I))
            y=R_ONE-x

            v1=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(GR_TABLE%TF(ITF)%F_cos0(:,I)&
                &,y,y1,y2)

            y1=R_ONE-(GR_TABLE%TABLE%Y0(I))
            y2=R_ONE-(GR_TABLE%TABLE%Y0(I-1))

            v2=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(GR_TABLE%TF(ITF)%F_cos0(:,I-1)&
                &,y,y1,y2)
            !            PRINT*, REAL(GR_TABLE%TF(ITF)%F_cos0(:,I-1))
            PRINT*, REAL(v1),  REAL(v2)! , REAL(v3), REAL(v4)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE VALIDATE_SPLINE3(GR_TABLE, Itf, s)
        USE IO_UTILITIES 
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        REAL(DP), INTENT(IN) :: s
        REAL(DP)::x,y,y1,y2, ly
        INTEGER::U,I,J(1)
        COMPLEX(DP)::v1, v2, v3, v4
        !  U=OPEN_FOR_WRITE(".",fname)

        DO I=1, 10!SIZE(GR_TABLE%TABLE%Y0(:))-1
            x=GR_TABLE%TABLE%Y0(I)
            y=x!R_ONE-x
            y=y/(y**2+s**2)
            v1=POL_HORNER3(GR_TABLE%TF(ITF)%F_cos0(:,I), y)
            v2=POL_HORNER3(GR_TABLE%TF(ITF)%F_cos0(:,I-1), y)

            !                v3 = HORNER_DERIVATIVE(GR_TABLE%TF(ITF)%F_cos0(:,I), y) 
            !                v4 = HORNER_DERIVATIVE(GR_TABLE%TF(ITF)%F_cos0(:,I-1), y) 
            !            PRINT*, REAL(GR_TABLE%TF(ITF)%F_cos0(:,I-1))
            PRINT*, REAL(v1),  REAL(v2)!, ABS(v1/v2-R_ONE) !, REAL(v3), REAL(v4)
        ENDDO
        STOP
    ENDSUBROUTINE

#define fast_calc





    FUNCTION CALCULATE_FUNC_BY_TABLE_2(TABLE,FT,x) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER:: I
        INTEGER:: J, J1(1)
        REAL(DP) ::y, ly,y1,y2, s1, v

        IF (x<X_CHANGE) THEN 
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
        INTEGER:: J, J1(1)
        REAL(DP) ::y, ly,y1,y2, v, s1
        IF (x<X_CHANGE) THEN 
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
        INTEGER:: J, J1(1)
        REAL(DP) ::y, ly,y1,y2, v, s1
        IF (x<X_CHANGE) THEN 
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

    SUBROUTINE PREPARE_MAPPER(GRID, DISTANCES,  TABLE,  counts) 
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        REAL(DP), INTENT(IN) :: DISTANCES(2,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        TYPE(TABLE_STRUCTURE), INTENT(INOUT) :: TABLE
        INTEGER,INTENT(OUT) :: counts(3)
        INTEGER  :: Iphi,Itheta_r,Itheta_s
        REAL(DP) :: M(2), Q(2)
        INTEGER :: N1, N2
        LOGICAL :: GOOD_G
        INTEGER :: II(2)
        counts=0
        TABLE%max_x=X_CHANGE
        DO Iphi=1,GRID%Nphi
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1,GRID%Ntheta
                    M=DISTANCES(:,Itheta_s,Itheta_r,Iphi)
                    IF (MINVAL(M)>Y_CHANGE) THEN 
                        Q=R_ZERO
                    ELSE
                        Q=SQRT((R_ONE-M)/R_TWO)
                    ENDIF
                    IF (MINVAL(Q)>X_CHANGE) THEN
                        II=GET_POSITION_LOG_DIST_ALL(Q, TABLE)
                        IF (II(1)==II(2) .OR. II(1)==TABLE%Ny1-1) THEN
                            TABLE%MAPPER(Itheta_s,Itheta_r,Iphi)=II(1)+1
                            counts(2)=counts(2)+1
                        ELSEIF (ABS(II(1)-II(2))==1 ) THEN
                            TABLE%MAPPER(Itheta_s,Itheta_r,Iphi)=-(II(1)+1)
                            counts(3)=counts(3)+1
                        ELSE
                            PRINT*,"ERROR!!", Iphi, Itheta_r, Itheta_s, II, M
                            PRINT*, R_TWO*RAD2DEG(ASIN(Q))
                            STOP 10
                        ENDIF
                    ELSE
                        TABLE%MAPPER(Itheta_s,Itheta_r,Iphi)=0
                        TABLE%max_x=MAX(TABLE%max_x, MAXVAL(Q))
                        counts(1)=counts(1)+1
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE OBTAIN_DISTANCES(GRID, DISTANCES, D_MAX) 
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        REAL(DP), INTENT(OUT) :: DISTANCES(2,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        REAL(DP), INTENT(OUT) :: D_max
        INTEGER  :: Iphi,Itheta_r,Itheta_s
        REAL(DP) :: M(2) ,D
        D_max=R_TWO
        DO Iphi=0,GRID%Nphi-1
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1,GRID%Ntheta
                    M=MINMAX_COS(GRID,Iphi,Itheta_r,Itheta_s)
                    DISTANCES(:,Itheta_s, Itheta_r, Iphi+1)=M
                    IF (M(2) <=Y_CHANGE .AND. MINVAL(M)>=0 ) THEN
                        D=COS_DIST(M)
                        D_MAX=MIN(D_MAX,D)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE




    FUNCTION MINMAX_COS(GRID,Iphi,Itheta_r,Itheta_s) RESULT(RES)
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        INTEGER,INTENT(IN)::Iphi,Itheta_r,Itheta_s
        REAL(DP)::RES(2)
        REAL(DP)::TMP(0:1,0:1)
        INTEGER::Is,Ir,I
        I=MAX(0,Iphi-1)
        DO Ir=0,1
            DO Is=0,1
                TMP(Is,Ir)=GRID%CosTheta(Itheta_r-Ir)*GRID%CosTheta(Itheta_s-Is)+&
                    GRID%SinTheta(Itheta_r-Ir)*GRID%SinTheta(Itheta_s-Is)*&
                    GRID%CosPhi(I)

            ENDDO
        ENDDO
        RES(1)=MAXVAL(TMP)
        DO Ir=0,1
            DO Is=0,1
                TMP(Is,Ir)=GRID%CosTheta(Itheta_r-Ir)*GRID%CosTheta(Itheta_s-Is)+&
                    GRID%SinTheta(Itheta_r-Ir)*GRID%SinTheta(Itheta_s-Is)*&
                    GRID%CosPhi(Iphi+1)
            ENDDO
        ENDDO
        RES(2)=MINVAL(TMP)
    ENDFUNCTION

    FUNCTION COS_DIST(M) RESULT(RES)
        REAL(DP), INTENT(IN) ::M(2)
        REAL(DP) ::RES
        RES=PRODUCT(M)+PRODUCT(SQRT(R_ONE-M**2))
    ENDFUNCTION

    FUNCTION COS_DIST_2_SIN(DIST) RESULT(RES)
        REAL(DP), INTENT(IN):: DIST(:,:,:,:)
        REAL(DP) :: RES(SIZE(DIST,2),SIZE(DIST,3), SIZE(DIST,4))
        RES=DIST(1,:,:,:)
        RES=DIM(R_ONE,RES)/R_TWO
        WHERE (RES>EPSILON(R_ONE))
            RES=SQRT(RES)
        ELSEWHERE
            RES=R_ZERO
        ENDWHERE
    ENDFUNCTION


    ELEMENTAL FUNCTION GET_POSITION_LOG(x,d0,log_g) RESULT(RES)
        REAL(DP),INTENT(IN)::x,d0,log_g
        INTEGER::RES
        RES=0
        IF (x<d0) RETURN
        RES=INT(-(LOG(d0/x))/log_g)+1
    ENDFUNCTION

    FUNCTION GET_POSITION_LOG2(x, x0, b0, q, log_q) RESULT(RES)
        REAL(DP),INTENT(IN)::x, x0, b0, q, log_q 
        INTEGER::RES
        REAL(DP)::a
        REAL(DP) ::tmp(2)
        RES=0
        IF (x<x0) THEN
            PRINT*, x, x0
            PRINT*, "???"
            STOP
        ENDIF
        IF ((x<x0+q*b0)) THEN
            RES=0
            tmp(1)=x0
            tmp(2)=x0+b0*q
        ELSE
            a=(x-x0)*(q-R_ONE)/b0+R_ONE
            RES=INT((LOG(a)/log_q))
            tmp(1)=x0+b0*(q**(RES)-R_ONE)/(q-R_ONE)
            tmp(2)=x0+b0*(q**(RES+1)-R_ONE)/(q-R_ONE)
        ENDIF
        IF (tmp(1)>x .OR. tmp(2) <x) THEN
            PRINT*, x
            PRINT*, tmp
            PRINT*, RES, x0, b0, q
            STOP
        ENDIF
    ENDFUNCTION

#define check_log_pos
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

    PURE FUNCTION GET_POSITION_LOG_DIST(x, x0,  q, log_q) RESULT(RES)
        REAL(DP),INTENT(IN)::x(:), x0,  q, log_q 
        INTEGER::RES(SIZE(x))
        REAL(DP)::a(SIZE(x))
!        WHERE(x<x0)
!            RES=0
!        ELSEWHERE
            a=x*(q-R_ONE)/x0+R_ONE
            RES=FLOOR((LOG(a)/log_q))
!        ENDWHERE
    ENDFUNCTION

    FUNCTION GET_POSITION_LOG_DIST_ALL(x,TABLE) RESULT(RES)
        REAL(DP), INTENT(IN) :: x(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER ::RES(SIZE(x))
        INTEGER:: I
        INTEGER:: J, J1(1)
        REAL(DP) ::y, ly,y1,y2, s1, v
        WHERE(x<TABLE%min_y1)
            RES=GET_POSITION_LOG_DIST(x,TABLE%min_y0,TABLE%g(1), TABLE%lg(1))
        ELSEWHERE
            RES=GET_POSITION_LOG_DIST(x-TABLE%min_y1,TABLE%min_step_y1, TABLE%g(2), TABLE%lg(2))
        ENDWHERE
    ENDFUNCTION


    FUNCTION CALC_COS_STEP(D) RESULT(RES)
        REAL(DP),INTENT(IN)::D
        REAL(DP)::RES
        INTEGER,PARAMETER::SP=SELECTED_REAL_KIND(5)
        REAL(SP)::TMP
        REAL(DP)::S
        S=SQRT(R_ONE+D/(X_CHANGE**2))
        S=REAL(INT(S*1024), KIND=DP)
        RES=S/1024.0_DP
    ENDFUNCTION

    FUNCTION CALC_COS_STEP2(D_max, Y_max, b) RESULT(RES)
        REAL(DP),INTENT(IN)::D_max, Y_max
        REAL(DP), INTENT(OUT)::b
        REAL(DP)::RES
        REAL(DP)::S, dx
        S=D_max/(SQRT(R_ONE-Y_max)+SQRT(R_ONE-Y_max-D_max))*SQRT(R_TWO)
        dx=SQRT(R_ONE-Y_max)/SQRT(R_TWO)-X_CHANGE
        RES=S/dx*(R_ONE-SCALE_B0)+R_ONE
        b=S*SCALE_B0
    ENDFUNCTION

    FUNCTION GET_SIN_STEP(d) RESULT(RES)
        REAL(DP), INTENT(IN)::d
        REAL(DP) ::RES
        REAL(DP) ::x1, x2
        RES=SQRT(R_TWO)*SQRT(R_ONE-d)
    ENDFUNCTION


    SUBROUTINE CREATE_INTERVALS_SIN(d0,X,g,max_x)
        REAL(DP),INTENT(INOUT)::d0
        REAL(DP),ALLOCATABLE,INTENT(OUT)::X(:)
        REAL(DP),OPTIONAL,INTENT(IN)::g,max_x
        INTEGER::N,I
        INTEGER::N1
        REAL(DP)::y,mx,log_g,gs
        mx=R_ONE
        log_g=LOG_GEOM_STEP
        gs=GEOM_STEP
        IF (PRESENT(g)) THEN
            gs=g
            log_g=LOG(g)
        ENDIF
        IF (PRESENT(max_x)) THEN
            N1=INT((-LOG(max_x))/log_g)
            mx=g**(-N1)
            IF (mx< max_x) THEN
                PRINT*, max_x, mx, N1, "???????"
                STOP 1
            ENDIF
        ENDIF
        N=INT((LOG(mx)-LOG(d0))/log_g)+2
        ALLOCATE(X(0:N))
        X(N)=mx
        DO I=N-1,0,-1
            X(I)=X(I+1)/gs
        ENDDO
#ifdef use_funcs
        !     X(0)=R_ZERO
#endif
        d0=X(1)
    ENDSUBROUTINE


    SUBROUTINE CREATE_INTERVALS_COS(d0,g,max_x,X)
        REAL(DP),INTENT(IN)::d0,g,max_x
        REAL(DP),ALLOCATABLE,INTENT(OUT)::X(:)
        INTEGER::N,I
        REAL(DP)::y
        N=INT((LOG(max_x)-LOG(d0))/log(g))+1
        ALLOCATE(X(0:N))
        X(0)=d0
        X(N)=max_x
        DO I=1,N-1
            X(I)=X(I-1)*g
        ENDDO
        X=R_ONE-R_TWO*X(N:0:-1)**2
    ENDSUBROUTINE


    SUBROUTINE CREATE_INTERVALS_COS2(x0, g, b0, max_x, X1, X2)
        REAL(DP),INTENT(IN)::x0, g, b0, max_x
        REAL(DP),ALLOCATABLE,INTENT(OUT)::X1(:), X2(:)
        INTEGER::N,I
        REAL(DP)::y, log_g,s
        log_g=LOG(g)
        N=GET_POSITION_LOG2(max_x, x0, b0, g, log_g)+1
        ALLOCATE(X1(0:N))
        ALLOCATE(X2(0:N-1))
        X1(0)=x0
        s=b0
        DO I=1,N
            X1(I)=X1(I-1)+s
            s=s*g
        ENDDO
        X2=(X1(0:N-1)+X1(1:N))/R_TWO
        IF (X1(N) >= max_x) THEN
            X1(N)=max_x
            X2(N-1)=max_x
        ELSE
            PRINT*,X1(N), max_x, N
            PRINT*, "COS",g, b0, x0
            PRINT*, "COS",x0+b0*(g**(N+1)-R_ONE)/(g-R_ONE)
            STOP
        ENDIF
        PRINT*, X1
        PRINT*, X2
        X1=R_ONE-R_TWO*X1(N:0:-1)**2
        X2=R_ONE-R_TWO*X2(N-1:0:-1)**2
        PRINT*, "X1 X2"
    ENDSUBROUTINE

    SUBROUTINE CREATE_INTERVALS_COS21(x0, g,  max_x, X)
        REAL(DP),INTENT(INOUT)::x0
        REAL(DP),INTENT(IN):: g,  max_x
        REAL(DP),ALLOCATABLE,INTENT(OUT)::X(:)
        INTEGER::N,I
        REAL(DP)::y, log_g,s, u0
        log_g=LOG(g)
        !N=GET_POSITION_LOG21(max_x,  x0, g, log_g)+1
        N=GET_POSITION_LOG21(R_ONE,  x0, g, log_g)+1
        ALLOCATE(X(0:N))
        u0=x0*(g**(N)-R_ONE)/(g-R_ONE)
        x0=x0*R_ONE/u0
        X(0)=0
        s=x0
        PRINT*, "N COS21=",N
        DO I=1,N
            X(I)=X(I-1)+s
            s=s*g
        ENDDO
        PRINT*,x0, X(N-2:)
        IF (X(N) < max_x) THEN
            PRINT*,X(N), max_x, N
            PRINT*, "COS",g,  x0
            STOP
        ENDIF
        IF (X(N)>=R_ONE) X(N)=R_ONE
        PRINT*,  FIND_STEP_LARGE(X,3.0_DP)
        X=R_TWO*X**2
    ENDSUBROUTINE

    SUBROUTINE CREATE_INTERVALS_COS22( min_x, max_x, min_step,g, X, X2)
        REAL(DP),INTENT(INOUT) :: min_x, min_step
        REAL(DP),INTENT(IN)::  max_x,  g
        REAL(DP),ALLOCATABLE,INTENT(OUT)::X(:)
        REAL(DP), ALLOCATABLE, INTENT(OUT), OPTIONAL::X2(:)
        INTEGER::N,I
        REAL(DP)::y, log_g,s, u0, x1
        log_g=LOG(g)
        x1=max_x-min_x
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
        IF (PRESENT(X2)) THEN
            ALLOCATE(X2(0:N-1))
            X2=(X(1:N)+X(0:N-1))/R_TWO
            X2=R_TWO*X2**2
        ENDIF
        X=R_TWO*X**2
    ENDSUBROUTINE

    FUNCTION GET_FIRST_NODE(s,Ns,Nr,dtheta,dphi) RESULT(RES)
        REAL(DP),INTENT(IN)::s,dtheta,dphi
        INTEGER,INTENT(IN)::Ns,Nr
        REAL(DP)::RES
        REAL(DP)::X(Ns,Ns),W(Ns,Ns),Y(Ns,Ns)
        REAL(DP)::Xr(Nr),Wr(Nr)
        REAL(DP)::X0,Y0
        REAL(DP)::gammas(Ns,Ns)
 !       CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dtheta,Xr,Wr)
 !       X0=MINVAL(Xr)
 !       CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi,Xr,Wr)
 !       Y0=MINVAL(Xr)

!        CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(X0, Y0, SIN(X0), R_ZERO, dphi,&
!            R_ZERO, dtheta, Ns/2, Ns/2, X, Y, W)
!        gammas=GET_ANGLE_SIN_HALF(X0, X, Y0, Y)
!        RES=MIN(MINVAL(gammas),s/100.0_DP)
            RES=1d-10
    ENDFUNCTION

    FUNCTION FIND_STEP_LARGE(X,d) RESULT (RES)
        REAL(DP), INTENT(IN) ::X(:)
        REAL(DP), INTENT(IN) ::d
        REAL(DP) :: RES(3)
        REAL(DP) :: g2(0:SIZE(X)-1)
        INTEGER :: I, N
        g2=RAD2DEG(ASIN(X)*R_TWO)
        N=SIZE(g2)
        I=MINLOC(ABS(g2(1:N-1)-g2(0:N-2)-d),1)
        RES=g2(I-1:I+1)
    ENDFUNCTION

!#define test_by_g0

    SUBROUTINE CREATE_EXPANSION_ALONG_THETA_PHI(TABLE,F_IND,FT)
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER,INTENT(IN)::F_IND(:)
        TYPE(TABLE_FUNCTION),INTENT(INOUT)::FT
        INTEGER::I,J,N1,N2,N,I0
        N=SIZE(F_IND)
#ifdef test_by_g0
        I0=0
#else
        I0=1
#endif
        IF (.NOT. ALLOCATED( FT%G)) THEN 
            ALLOCATE(FT%G(I0:N))
            DO J=1,N
                ALLOCATE(FT%G(J)%C(G_COEFFS_LEN(F_IND(J)),2,&
                    MAX(TABLE%Ny1,TABLE%Ny2)))
            ENDDO
        ENDIF
        DO J=1,N
            DO I=1, TABLE%Ny1
                FT%G(J)%C(:,1,I)=CONVERT_COEFFS_FOR_G_CMP(F_IND(J),&
                    &FT%F_cos1(:,I-1),TABLE%Y1(I-1),TABLE%Y1(I))
            ENDDO

            DO I=1, TABLE%Ny2
                FT%G(J)%C(:,2,I)=CONVERT_COEFFS_FOR_G_CMP(F_IND(J),&
                    &FT%F_cos2(:,I-1),TABLE%Y2(I-1),TABLE%Y2(I))
            ENDDO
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

    ENDSUBROUTINE
    PURE FUNCTION COMPLEX_ZERO_CONST(x) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        RES=C_ZERO
    ENDFUNCTION
    PURE FUNCTION REAL_ZERO_CONST(x) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        REAL(DP)::RES
        RES=R_ZERO
    ENDFUNCTION




    ELEMENTAL FUNCTION RAD2DEG(X) RESULT(RES)
        REAL(DP),INTENT(IN)::X
        REAL(DP)::RES
        RES=X/PI*180.0_DP
    ENDFUNCTION

    ELEMENTAL FUNCTION DEG2RAD(X) RESULT(RES)
        REAL(DP),INTENT(IN)::X
        REAL(DP)::RES
        RES=X/180.0_DP*PI
    ENDFUNCTION
    ELEMENTAL FUNCTION GPP_SINGULARITY_DERIV(x) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        REAL(DP)::RES
        RES=-R_TWO/x
    ENDFUNCTION

    ELEMENTAL FUNCTION GPP_SINGULARITY_FUNC(x) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        REAL(DP)::RES
        RES=-R_TWO*LOG(X)-R_ONE
    ENDFUNCTION
END MODULE  TABLE_FUNCTIONS
