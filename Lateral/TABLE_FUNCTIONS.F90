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

    INTERFACE COS_DIST_2_SIN
        MODULE PROCEDURE COS_DIST_2_SIN_SC
        MODULE PROCEDURE COS_DIST_2_SIN_VEC
    ENDINTERFACE



    !    INTEGER,         PARAMETER :: X_CHANGE_POW=2
    REAL(DP), PUBLIC, PARAMETER:: GAMMA_CHANGE_DEG=60!R_TWO*ASIN(X_CHANGE)/PI*180.0_DP
    REAL(DP), PUBLIC, PARAMETER::X_CHANGE=SIN(GAMMA_CHANGE_DEG/180.0_DP*PI/R_TWO)
    !REAL(DP), PUBLIC, PARAMETER::X_CHANGE=R_TWO**(-X_CHANGE_POW)

    INTEGER,           PARAMETER::STEP_POW=32 !IT IS SAFER  NOT TO INCREASE!!!
    REAL(DP), PUBLIC,  PARAMETER::GEOM_STEP=R_TWO**(R_ONE/STEP_POW)

    REAL(DP), PUBLIC,  PARAMETER::LOG_GEOM_STEP=LOG(R_TWO)/STEP_POW
    REAL(DP), PUBLIC, PARAMETER::Y_CHANGE=R_ONE-R_TWO*X_CHANGE**2

    REAL(DP), PARAMETER ::SCALE_B0=R_ONE-R_TWO**(-7)



    INTEGER,PARAMETER:: GAUSS_N_S_MAX=512
    INTEGER,PARAMETER:: GAUSS_N_R_MAX=32

    INTEGER, PARAMETER :: MAX_ORDER_Y=MAX_COS_ORDER

    INTEGER, PARAMETER :: MAX_ORDER_Y0=3
    INTEGER, PARAMETER :: MAX_ORDER_S=3

    INTEGER, PARAMETER :: COMBINER_LEN=10

    INTEGER, PARAMETER, PUBLIC ::    IE_LP=1
    INTEGER, PARAMETER, PUBLIC ::    IE_LT=2
    INTEGER, PARAMETER, PUBLIC ::    IE_LR=3
    INTEGER, PARAMETER, PUBLIC ::    IE_RR=4

    REAL(DP), PARAMETER :: QUADRATURE_SWITCHES(0:5)=[-R_ONE, 0.01_DP, 0.036_DP,&
        0.08_DP, 0.14_DP, 2.0_DP]

    TYPE LOCAL_MAPPER
        INTEGER(C_INT16_T), ALLOCATABLE :: int_kind(:,:,:,:)
        INTEGER :: counters(1:SIZE(QUADRATURE_SWITCHES))
    ENDTYPE

    TYPE TABLE_STRUCTURE
        TYPE(LOCAL_MAPPER) :: L_MAP
        INTEGER, ALLOCATABLE :: MAPPER(:,:,:)
        REAL(DP) :: g(2)
        REAL(DP) :: lg(2)
        REAL(DP) :: X_CHANGE
        REAL(DP) :: min_x0, max_x, min_y1, min_y2, max_y
        REAL(DP) :: min_y0
        REAL(DP) :: min_step_y1
        INTEGER  :: N_corr
        REAL(DP) :: x_corr 
        INTEGER :: My
        INTEGER :: Nx, Ny0, Ny1, Ny2
        INTEGER ::  Ly1, Ly2
        REAL(DP), ALLOCATABLE :: Y0(:), Y1(:), Y2(:)
        REAL(DP), ALLOCATABLE :: dist(:,:,:,:)
        INTEGER :: N
        INTEGER :: N_int0(2)
        INTEGER :: N_int1(2)
        INTEGER :: N_int2(2)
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
    ENDTYPE

    TYPE GREEN_SCALARS_TABLE_TYPE
        TYPE(TABLE_STRUCTURE) :: TABLE
        TYPE(TABLE_FUNCTION), ALLOCATABLE :: TF(:) ! 4 or 5 depends on tensor type 
    ENDTYPE


    PUBLIC :: TABLE_STRUCTURE, GREEN_SCALARS_TABLE_TYPE, TABLE_FUNCTION
    PUBLIC :: CREATE_TABLE_STRUCTURE, PREPARE_GREENS_SCALARS_TABLE


    PUBLIC :: SERIES_TO_TABLE_FUNC

    PUBLIC :: CALCULATE_FUNC_BY_TABLE_2
    PUBLIC :: CALCULATE_FUNC_BY_TABLE_DERIVATIVE_2

    PUBLIC :: DUMP_SCALAR
    PUBLIC :: GET_POSITION_LOG_DIST
CONTAINS

    FUNCTION PREPARE_GREENS_SCALARS_TABLE(GRID,s, N, mpi_pos, NG,    Ng_s, Ng_r, m_y) RESULT(GR_TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP),INTENT(IN)::s
        INTEGER, INTENT(IN) :: N,  NG
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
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
            CALL CREATE_TABLE_STRUCTURE(GRID,s, N, mpi_pos, GR_TABLE%TABLE, Ng_s1, Ng_r1, m_y)
        ELSE
            CALL CREATE_TABLE_STRUCTURE(GRID,s, N, mpi_pos, GR_TABLE%TABLE, Ng_s1, Ng_r1, R_ONE)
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

    SUBROUTINE CREATE_TABLE_STRUCTURE(GRID,s, N, mpi_pos, TABLE,  Ng_s, Ng_r, m_y)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP), INTENT(IN)::s
        INTEGER,  INTENT(IN) :: N 
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        TYPE(TABLE_STRUCTURE), INTENT(OUT)  :: TABLE
        REAL(DP), INTENT(IN), OPTIONAL::m_y
        INTEGER, INTENT(IN), OPTIONAL::Ng_s, Ng_r
        REAL(DP) :: tmp, d0, b0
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
!        ALLOCATE(TABLE%dist(GRID%Ntheta,GRID%Ntheta,GRID%Nphi))
        TABLE%max_y=R_ONE  
        IF (PRESENT(m_y)) TABLE%max_y=m_y

        Ng_s1=GAUSS_N_S_MAX
        Ng_r1=GAUSS_N_R_MAX
        IF (PRESENT(Ng_s)) Ng_s1=Ng_s
        IF (PRESENT(Ng_r)) Ng_r1=Ng_r

        TABLE%X_CHANGE=X_CHANGE
        TABLE%min_y0=GET_FIRST_NODE(s, GRID%dphi, MINVAL(GRID%Dtheta)) 

        TABLE%g=GEOM_STEP
        TABLE%g(2)=(GEOM_STEP)

        TABLE%lg=LOG(TABLE%g)
        CALL LOGGER_ERROR(" SEQUENTIAL PART IS DONE ")
        CALL LOGGER_ERROR(" MPI DISTRIBUTION") 
        CALL PREPARE_DISTRIBUTED_MAPPER(GRID, TABLE, mpi_pos)


    !    CALL OBTAIN_DISTANCES(GRID, dist,d0)
!        TABLE%DIST=COS_DIST_2_SIN(dist)
    !    TABLE%min_step_y1=GET_SIN_STEP(d0)

    !    TABLE%min_y1=TABLE%X_CHANGE

        CALL CREATE_INTERVALS_COS22( TABLE%min_y1, R_ONE, TABLE%min_step_y1  ,&
            & TABLE%g(2), TMP_Y1, TMP_Y2)

        ALLOCATE(TABLE%Y1(-COMBINER_LEN:UBOUND(TMP_Y1,1)))
        ALLOCATE(TABLE%Y2(-COMBINER_LEN:UBOUND(TMP_Y2,1)))
        TABLE%Y1(0:)=TMP_Y1
        TABLE%Y2(0:)=TMP_Y2


        TABLE%Ny1=UBOUND(TABLE%Y1, 1)
        TABLE%Ny2=UBOUND(TABLE%Y2, 1)

        !CALL PREPARE_MAPPER(GRID, dist, TABLE, counts)

        CALL PREPARE_DISTRIBUTED_MAPPER2(GRID, TABLE, mpi_pos) 
        TABLE%max_x=TABLE%max_x+TABLE%min_step_y1*2
        
        CALL FINALIZE_GEMMIE()
        STOP

        !        TABLE%MAPPER=0

        b0=R_ZERO
        CALL CREATE_INTERVALS_COS22( b0, TABLE%max_x, TABLE%min_y0, TABLE%g(1), TABLE%Y0)

        K=MINLOC(ABS(TABLE%Y0-TABLE%Y1(0)),1)
        IF (TABLE%Y0(K)>TABLE%Y1(0)) K=K-1
        TABLE%Y1(-COMBINER_LEN:-1)=TABLE%Y0(K-COMBINER_LEN+1:K)

        K=MINLOC(ABS(TABLE%Y0-TABLE%Y2(0)),1)
        IF (TABLE%Y0(K)>TABLE%Y2(0)) K=K-1
        TABLE%Y2(-COMBINER_LEN:-1)=TABLE%Y0(K-COMBINER_LEN+1:K)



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


        ALLOCATE(TABLE%C_Y0(1:N, 0:MAX_ORDER_Y0, 0:TABLE%Ny0-1))
        ALLOCATE(TABLE%C_Y1(1:N,0:TABLE%My, -COMBINER_LEN : TABLE%Ny1-1))
        ALLOCATE(TABLE%C_Y2(1:N,0:TABLE%My, -COMBINER_LEN : TABLE%Ny2-1))

        TABLE%N=N
        TABLE%N_int0=GET_SUB_ARRAY_INDEXES(SIZE(TABLE%C_Y0,3),&
            mpi_pos%me, mpi_pos%comm_size)+LBOUND(TABLE%C_Y0,3)-1
        TABLE%N_int1=GET_SUB_ARRAY_INDEXES(SIZE(TABLE%C_Y1,3),&
            mpi_pos%me, mpi_pos%comm_size)+LBOUND(TABLE%C_Y1,3)-1
        TABLE%N_int2=GET_SUB_ARRAY_INDEXES(SIZE(TABLE%C_Y2,3),&
            mpi_pos%me, mpi_pos%comm_size)+LBOUND(TABLE%C_Y2,3)-1


        DO I=TABLE%N_int0(1), TABLE%N_int0(2)
            TABLE%C_Y0(:,0:1,I)=PROCESS_LEG_POLS_TYPE2(TABLE%Y0(I),TABLE%Y0(I+1), N, 1)
        ENDDO

        DO I=TABLE%N_int1(1), TABLE%N_int1(2)
            TABLE%C_Y1(:,0:MAX_ORDER_Y-2,I)=PROCESS_LEG_POLS_TYPE2(TABLE%Y1(I),TABLE%Y1(I+1),N, MAX_ORDER_Y-2)
        ENDDO

        DO I=TABLE%N_int2(1), TABLE%N_int2(2)
            TABLE%C_Y2(:,0:MAX_ORDER_Y-2,I)=PROCESS_LEG_POLS_TYPE2(TABLE%Y2(I),TABLE%Y2(I+1),N, MAX_ORDER_Y-2)
        ENDDO

        tmp=(SIZE(TABLE%C_Y0)+SIZE(TABLE%C_Y1)+SIZE(TABLE%C_Y2))*R_SIZE/1024.0_DP/1024.0_DP/1024.0_DP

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





    SUBROUTINE SERIES_TO_TABLE_FUNC(FC, GR_TABLE, Itf, F_IND, mpi_pos,  A,  CORR_FUNC_COEFFS)
        USE SPLINE_MODULE
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        INTEGER,INTENT(IN)::F_IND(:)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP), OPTIONAL,INTENT(IN)::A
        PROCEDURE(ASSYMP_COS_EXPAND), POINTER,INTENT(IN), OPTIONAL::CORR_FUNC_COEFFS
        COMPLEX(DP)::Sy(0:GR_TABLE%TABLE%My)
        INTEGER::I, J,  NF

        CALL LOGGER("A")
        NF=SIZE(FC)
        GR_TABLE%TF(Itf)%CORR_MULT=C_ZERO
        IF (PRESENT(A)) THEN
            GR_TABLE%TF(Itf)%CORR_MULT=A
        ENDIF

        ASSOCIATE(Y0=>GR_TABLE%TABLE%Y0,&
                Y1=>GR_TABLE%TABLE%Y1,&
                Y2=>GR_TABLE%TABLE%Y2,&
                C_Y0=>GR_TABLE%TABLE%C_Y0,&
                C_Y1=>GR_TABLE%TABLE%C_Y1,&
                C_Y2=>GR_TABLE%TABLE%C_Y2,&
                My=>GR_TABLE%TABLE%My,&
                N_int0=>GR_TABLE%TABLE%N_int0,&
                N_int1=>GR_TABLE%TABLE%N_int1,&
                N_int2=>GR_TABLE%TABLE%N_int2&
                &)


            DO I=N_int0(1), N_int0(2)
                DO J=0, 1
                    Sy(J)=SUM(FC*GR_TABLE%TABLE%C_Y0(:,J,I))
                ENDDO
                Sy(0:1)=Sy(0:1)+ PREPARE_ASSYMPOTIC_PART(Y0(I:I+1), 1) 
                GR_TABLE%TF(Itf)%F_cos0(0:1, I)=Sy(0:1)
            ENDDO

            DO I=N_int1(1), N_int1(2)

                DO J=0, MAX_ORDER_Y-2
                    Sy(J)=SUM(FC*GR_TABLE%TABLE%C_Y1(:,J,I))
                ENDDO
                Sy(0:MAX_ORDER_Y-2)=Sy(0:MAX_ORDER_Y-2)+&
                    PREPARE_ASSYMPOTIC_PART(Y1(I:I+1), MAX_ORDER_Y-2) 
                GR_TABLE%TF(Itf)%F_cos1(0:MAX_ORDER_Y-2,I)=Sy(0:MAX_ORDER_Y-2)
            ENDDO

            DO I=N_int2(1), N_int2(2)
                DO J=0, MAX_ORDER_Y-2
                    Sy(J)=SUM(FC*GR_TABLE%TABLE%C_Y2(:,J,I))
                ENDDO
                Sy(0:MAX_ORDER_Y-2)=Sy(0:MAX_ORDER_Y-2)+&
                    PREPARE_ASSYMPOTIC_PART(Y2(I:I+1), MAX_ORDER_Y-2) 
                GR_TABLE%TF(Itf)%F_cos2(0:MAX_ORDER_Y-2,I)=Sy(0:MAX_ORDER_Y-2)
            ENDDO
            CALL GATHER_ARRAY(GR_TABLE%TF(Itf)%F_cos0, mpi_pos)
            CALL GATHER_ARRAY(GR_TABLE%TF(Itf)%F_cos1, mpi_pos)
            CALL GATHER_ARRAY(GR_TABLE%TF(Itf)%F_cos2, mpi_pos)
            CALL LOGGER("B")
#define smooth_tail
#ifdef smooth_tail

            CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y0, GR_TABLE%TF(Itf)%F_cos0, 3)

            CALL LOGGER("C")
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
            CALL LOGGER("D")
            DO I=0, GR_TABLE%TABLE%Ny0-1
                GR_TABLE%TF(Itf)%F_cos(:,I)=POL_LEG3_TO_POL_MONOM2(&
                    &GR_TABLE%TF(Itf)%F_cos0(:,I),Y0(I), Y0(I+1) )
                DO J=1,3
                    GR_TABLE%TF(Itf)%F_cos_der(J,I)=-GR_TABLE%TF(Itf)%F_cos(J,I)*J
                ENDDO
            ENDDO

            CALL LOGGER("E")
        END ASSOCIATE
        CALL CREATE_EXPANSION_ALONG_THETA_PHI(GR_TABLE%TABLE,F_IND,GR_TABLE%TF(Itf))
    CONTAINS
        FUNCTION PREPARE_ASSYMPOTIC_PART(Y, M_order) RESULT(RES)
            REAL(DP), INTENT(IN) :: Y(2)
            INTEGER, INTENT(IN) :: M_order 
            COMPLEX(DP)::RES(0:M_order )
            COMPLEX(DP) :: CS(0:M_order)
            REAL(DP) :: TMP(0:3,0:3)
            RES=C_ZERO
            SELECT CASE (Itf) 
            CASE(IE_LP)
                CS=A*CORR_FUNC_COEFFS(Y(1), Y(2), M_order)
                RES = CS
            CASE (IE_LR)
                TMP=EXPAND_LOG_MANY(Y(1), Y(2), GR_TABLE%TF(Itf)%s, 3, 3)
                DO J=0,  M_order
                    CS(J)=SUM(TMP(J,0:2)*GR_TABLE%TF(Itf)%CORR_MULT2)
                ENDDO
                RES=CS
            CASE (IE_RR)
                TMP=EXPAND_INV_SQRT_MANY(Y(1), Y(2), GR_TABLE%TF(Itf)%s, 3, 3)
                DO J=0,  M_order
                    CS(J)=TMP(J,0)*A+SUM(TMP(J,1:3)*GR_TABLE%TF(Itf)%CORR_MULT2)
                ENDDO
                CS(0)=CS(0)-(A+SUM(GR_TABLE%TF(Itf)%CORR_MULT2))
                RES=CS
            CASE DEFAULT 
                RES=C_ZERO
            ENDSELECT
        ENDFUNCTION
    ENDSUBROUTINE

    SUBROUTINE DUMP_SCALAR(GR_TABLE,Itf,fname)
        USE IO_UTILITIES 
        USE SPLINE_MODULE
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER, PARAMETER::NN=50000
        REAL(DP)::x(NN), s, x1, x2
        INTEGER::U,I,J(NN)
        COMPLEX(DP)::v1(NN),v2(NN)
        COMPLEX(DP)::v3(NN),v4(NN)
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





    FUNCTION CALCULATE_FUNC_BY_TABLE_2(TABLE,FT,x) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER:: I
        REAL(DP) ::y,  y1, y2

        IF (x<TABLE%X_CHANGE) THEN 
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

    SUBROUTINE PREPARE_MAPPER(GRID, DISTANCES,  TABLE,  counts) 
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        REAL(DP), INTENT(IN) :: DISTANCES(2,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        TYPE(TABLE_STRUCTURE), INTENT(INOUT) :: TABLE
        INTEGER,INTENT(OUT) :: counts(3)
        INTEGER  :: Iphi,Itheta_r,Itheta_s
        REAL(DP) :: M(2), Q(2)
        INTEGER :: II(2)
        counts=0
        TABLE%max_x=TABLE%X_CHANGE
        DO Iphi=1,GRID%Nphi
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1,GRID%Ntheta
                    M=DISTANCES(:,Itheta_s,Itheta_r,Iphi)
                    IF (MINVAL(M)>Y_CHANGE) THEN 
                        Q=R_ZERO
                    ELSE
                        Q=SQRT((R_ONE-M)/R_TWO)
                    ENDIF
                    IF (MINVAL(Q)>TABLE%X_CHANGE) THEN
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

    SUBROUTINE PREPARE_DISTRIBUTED_MAPPER(GRID, TABLE, mpi_pos) 
        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID
        TYPE(TABLE_STRUCTURE), INTENT(INOUT) :: TABLE
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        INTEGER  :: Iphi,Itheta_r,Itheta_s
        INTEGER  :: Itheta_s_lim(2), I, J
        REAL(DP) :: M(2) ,D, D_max

        D_max=R_TWO
        Itheta_s_lim=GET_SUB_ARRAY_INDEXES(GRID%Ntheta, mpi_pos%me, mpi_pos%comm_size)
        TABLE%max_x=TABLE%X_CHANGE

        ALLOCATE(TABLE%DIST(2, Itheta_s_lim(1):Itheta_s_lim(2), GRID%Ntheta, GRID%Nphi))
        DO Iphi=0,GRID%Nphi-1
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=Itheta_s_lim(1), Itheta_s_lim(2)
                    M=MINMAX_COS(GRID,Iphi,Itheta_r,Itheta_s)
                    IF (M(2) <=Y_CHANGE .AND. MINVAL(M)>=0 ) THEN
                        D=COS_DIST(M)
                        D_MAX=MIN(D_MAX,D)
                    ENDIF
                    M(1)=COS_DIST_2_SIN(M(1))
                    M(2)=COS_DIST_2_SIN(M(2))
                    TABLE%DIST(:,Itheta_s,Itheta_r,Iphi+1)=M
                ENDDO
            ENDDO
        ENDDO
        CALL GET_MAX(D_max, mpi_pos%comm)
        TABLE%min_step_y1=GET_SIN_STEP(D_max)

        TABLE%min_y1=TABLE%X_CHANGE
    ENDSUBROUTINE


    SUBROUTINE PREPARE_DISTRIBUTED_MAPPER2(GRID, TABLE, mpi_pos) 
        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID
        TYPE(TABLE_STRUCTURE), INTENT(INOUT) :: TABLE
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        INTEGER  :: Iphi,Itheta_r,Itheta_s
        INTEGER  :: Itheta_s_lim(2), I, J, II(2)
        REAL(DP) :: M(2) 
        INTEGER :: N_num_group(1:6), group_pos(1:6), group_shift(1:6)
        INTEGER :: group_distrib(1:6, 0:mpi_pos%comm_size-1)
        Itheta_s_lim=GET_SUB_ARRAY_INDEXES(GRID%Ntheta, mpi_pos%me, mpi_pos%comm_size)
        TABLE%max_x=TABLE%X_CHANGE
        N_num_group=0
        ALLOCATE(TABLE%L_MAP%int_kind(2, Itheta_s_lim(1):Itheta_s_lim(2), GRID%Ntheta, GRID%Nphi))
        DO Iphi=1,GRID%Nphi
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=Itheta_s_lim(1), Itheta_s_lim(2)
                    M=TABLE%DIST(:,Itheta_s,Itheta_r,Iphi)
                    IF (M(1)>TABLE%X_CHANGE) THEN
                        II=GET_POSITION_LOG_DIST_ALL(M, TABLE)
                        IF (II(1)==II(2) .OR. II(1)==TABLE%Ny1-1) THEN
                            TABLE%L_MAP%int_kind(2,Itheta_s,Itheta_r,Iphi)=II(1)+1
                        ELSEIF (ABS(II(1)-II(2))==1 ) THEN
                            TABLE%L_MAP%int_kind(2,Itheta_s,Itheta_r,Iphi)=-(II(1)+1)
                        ELSE
                            PRINT*,"ERROR!!", Iphi, Itheta_r, Itheta_s, II, M
                            PRINT*, R_TWO*RAD2DEG(ASIN(M))
                            STOP 10
                        ENDIF
                        TABLE%L_MAP%counters(SIZE(QUADRATURE_SWITCHES))=&
                            TABLE%L_MAP%counters(SIZE(QUADRATURE_SWITCHES))+1
                         TABLE%L_MAP%int_kind(1,Itheta_s,Itheta_r,Iphi)=0
                    ELSE
                        I=CHOOSE_QUADRATURE_ORDER(M(1))
                        TABLE%L_MAP%int_kind(1,Itheta_s,Itheta_r,Iphi)=I
                        TABLE%L_MAP%counters(I)=&
                            TABLE%L_MAP%counters(I)+1
                        TABLE%L_MAP%int_kind(2,Itheta_s,Itheta_r,Iphi)=0
                        TABLE%max_x=MAX(TABLE%max_x, M(2))
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        CALL GET_MAX(TABLE%max_x, mpi_pos%comm)
        DEALLOCATE(TABLE%DIST)
        PRINT*, mpi_pos%me, TABLE%L_MAP%counters, SUM(TABLE%L_MAP%counters)
    CONTAINS

        FUNCTION CHOOSE_QUADRATURE_ORDER(d) RESULT(RES)
            REAL(DP),INTENT(IN)::d
            INTEGER::RES
            RES=MINLOC(DIM(QUADRATURE_SWITCHES, d), 1, BACK=.TRUE.)
        ENDFUNCTION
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

    FUNCTION COS_DIST_2_SIN_VEC(DIST) RESULT(RES)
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

    FUNCTION COS_DIST_2_SIN_SC(d) RESULT(RES)
        REAL(DP), INTENT(IN):: d
        REAL(DP) :: RES
        RES=DIM(R_ONE, d)/R_TWO
        IF (RES > EPSILON(R_ONE)) THEN
            RES=SQRT(RES)
        ELSE
            RES=R_ZERO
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
        a=x*(q-R_ONE)/x0+R_ONE
        RES=FLOOR((LOG(a)/log_q))
    ENDFUNCTION


    FUNCTION GET_POSITION_LOG_DIST_ALL(x,TABLE) RESULT(RES)
        REAL(DP), INTENT(IN) :: x(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER ::RES(SIZE(x))
        WHERE(x<TABLE%min_y1)
            RES=GET_POSITION_LOG_DIST(x,TABLE%min_y0,TABLE%g(1), TABLE%lg(1))
        ELSEWHERE
            RES=GET_POSITION_LOG_DIST(x-TABLE%min_y1,TABLE%min_step_y1, TABLE%g(2), TABLE%lg(2))
        ENDWHERE
    ENDFUNCTION



    FUNCTION GET_SIN_STEP(d) RESULT(RES)
        REAL(DP), INTENT(IN)::d
        REAL(DP) ::RES
        RES=SQRT(R_TWO)*SQRT(R_ONE-d)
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

    FUNCTION GET_FIRST_NODE(s, dtheta, dphi) RESULT(RES)
        REAL(DP),INTENT(IN)::s,dtheta,dphi
        REAL(DP)::RES
        RES=1d-10*MIN(dtheta/DEG2RAD(R_ONE),&
            &dphi/DEG2RAD(R_ONE),s/1.5696e-4_DP)
    ENDFUNCTION


    !#define test_by_g0

    SUBROUTINE CREATE_EXPANSION_ALONG_THETA_PHI(TABLE,F_IND,FT)
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER,INTENT(IN)::F_IND(:)
        TYPE(TABLE_FUNCTION),INTENT(INOUT)::FT
        INTEGER::I, J, N, I0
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

END MODULE  TABLE_FUNCTIONS
