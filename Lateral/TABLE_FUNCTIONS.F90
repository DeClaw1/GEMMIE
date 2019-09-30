MODULE  TABLE_FUNCTIONS
    USE PRECISION_CONTROL_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE ANALYTICAL_INTEGRATION_MODULE
    USE Lateral_Integration_Utilities

    USE EXPAND_GREEN_SCALARS_MODULE, ONLY: PROCESS_LEG_POLS_TYPE1, &
            CALCULATE_MOMENTS_COEFFS, MOMENTS_TO_LEG_COEFFS,&
            CALCULATE_MOMENTS_COEFFS_QP, POL_LEG3_TO_POL_MONOM,&
            ASSYMP_COS_EXPAND,&
            POL_HORNER2, POL_HORNER3,&
            VECTOR_POL_HORNER2, VECTOR_POL_HORNER3,&
            COMPUTE_LEGENDRE_BASED_POLYNOMIAL,&
            COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE,&
            COMPUTE_LEG_EXPANSION_VECTOR,&
            COMPUTE_LEG_EXPANSION_DER_VECTOR
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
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
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_PHI_THETA_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_THETA_FUNCTION_C
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_THETA_FUNCTION_NC
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_PHI_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_FUNCTION_C
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_FUNCTION_NC
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_THETA_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_FUNCTION_C
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_FUNCTION_NC
    ENDINTERFACE

    REAL(DP), PUBLIC, PARAMETER::X_CHANGE=0.25_DP
    REAL(DP), PUBLIC, PARAMETER::Y_CHANGE=R_ONE-R_TWO*X_CHANGE**2
    REAL(DP), PUBLIC, PARAMETER:: GAMMA_CHANGE_DEG=R_TWO*ASIN(X_CHANGE)/PI*180.0_DP

    REAL(DP), PUBLIC, PARAMETER::STEP_POW=32.0_DP
    REAL(DP), PUBLIC,  PARAMETER::GEOM_STEP=R_TWO**(R_ONE/STEP_POW)
    REAL(DP), PUBLIC,  PARAMETER::LOG_GEOM_STEP=LOG(R_TWO)/STEP_POW

    INTEGER,PARAMETER:: GAUSS_N_S_MAX=512
    INTEGER,PARAMETER:: GAUSS_N_R_MAX=1

    INTEGER,PARAMETER::MAX_ORDER_X=3
    INTEGER,PARAMETER::MAX_ORDER_Y=PMAX-1

    TYPE TABLE_STRUCTURE
        INTEGER, ALLOCATABLE :: MAPPER(:,:,:)
        REAL(DP) ::g(3)
        REAL(DP) ::lg(3)
        REAL(DP) ::min_x0, max_x, min_y1, min_y2, max_y
        INTEGER :: Mx, My
        INTEGER :: Nx, Ny1, Ny2
        REAL(DP), ALLOCATABLE :: X(:),Y1(:), Y2(:)
        REAL(DP), ALLOCATABLE :: dist(:,:,:)
        INTEGER :: N
        INTEGER :: N_I1, N_I2 !to work only with intervals from N_I1 to N_I2
        REAL(DP), ALLOCATABLE :: C_X(:,:,:), C_Y1(:,:,:), C_Y2(:,:,:)
        !coefficients to transfrom series to function
    ENDTYPE

    TYPE COMPLEX_ARRAY3
        COMPLEX(DP), ALLOCATABLE:: C(:,:,:) 
    ENDTYPE

    TYPE TABLE_FUNCTION
        COMPLEX(DP)::CORR_MULT=C_ZERO
        COMPLEX(DP),ALLOCATABLE::F_sin(:,:)
        COMPLEX(DP),ALLOCATABLE::F_sin_der(:,:)
        COMPLEX(DP),ALLOCATABLE::F_cos1(:,:)
        COMPLEX(DP),ALLOCATABLE::F_cos2(:,:)
        TYPE(COMPLEX_ARRAY3), ALLOCATABLE::G(:)
        PROCEDURE(REAL_FUNC),POINTER,NOPASS::CORR_FUNC=>NULL()
        PROCEDURE(REAL_FUNC),POINTER,NOPASS::CORR_DERIV_FUNC=>NULL()
    ENDTYPE

    TYPE GREEN_SCALARS_TABLE_TYPE
        TYPE(TABLE_STRUCTURE) :: TABLE
        TYPE(TABLE_FUNCTION), ALLOCATABLE :: TF(:) ! 4 or 5 depends on tensor type 
    ENDTYPE


    PUBLIC :: TABLE_STRUCTURE, GREEN_SCALARS_TABLE_TYPE, TABLE_FUNCTION
    PUBLIC :: CREATE_TABLE_STRUCTURE, PREPARE_GREENS_SCALARS_TABLE

    PUBLIC :: PREPARE_MAPPER
    PUBLIC :: REAL_FUNC, COMPLEX_FUNC

    PUBLIC :: SERIES_TO_TABLE_FUNC


    PUBLIC:: INTEGRATE_ALONG_PHI_THETA_FUNCTION
    PUBLIC:: INTEGRATE_ALONG_PHI_FUNCTION
    PUBLIC:: INTEGRATE_ALONG_THETA_FUNCTION

    PUBLIC::REAL_ZERO_CONST
CONTAINS

    FUNCTION PREPARE_GREENS_SCALARS_TABLE(GRID,s, N, N_I1, N_I2, NG,   m_y) RESULT(GR_TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP),INTENT(IN)::s
        INTEGER, INTENT(IN) :: N, N_I1, N_I2, NG
        TYPE(GREEN_SCALARS_TABLE_TYPE) :: GR_TABLE
        REAL(DP),INTENT(IN),OPTIONAL::m_y
        INTEGER::I
        IF (PRESENT(m_y)) THEN
            CALL CREATE_TABLE_STRUCTURE(GRID,s, N, N_I1, N_I2, GR_TABLE%TABLE, m_y)
        ELSE
            CALL CREATE_TABLE_STRUCTURE(GRID,s, N, N_I1, N_I2, GR_TABLE%TABLE, R_ONE)
        ENDIF
        ALLOCATE(GR_TABLE%TF(NG))

        DO I=1,NG
            ALLOCATE(GR_TABLE%TF(I)%F_sin(0:GR_TABLE%TABLE%Mx,0:GR_TABLE%TABLE%Nx-1))
            ALLOCATE(GR_TABLE%TF(I)%F_sin_der(1:GR_TABLE%TABLE%Mx,0:GR_TABLE%TABLE%Nx-1))

            ALLOCATE(GR_TABLE%TF(I)%F_cos1(0:GR_TABLE%TABLE%My,0:GR_TABLE%TABLE%Ny1-1))
            ALLOCATE(GR_TABLE%TF(I)%F_cos2(0:GR_TABLE%TABLE%My,0:GR_TABLE%TABLE%Ny2-1))
            GR_TABLE%TF(I)%F_sin=C_ZERO
            GR_TABLE%TF(I)%F_sin_der=C_ZERO
            GR_TABLE%TF(I)%F_cos1=C_ZERO
            GR_TABLE%TF(I)%F_cos2=C_ZERO
        ENDDO
    ENDFUNCTION

    SUBROUTINE CREATE_TABLE_STRUCTURE(GRID,s, N, N_I1, N_I2, TABLE, m_y)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        REAL(DP),INTENT(IN)::s
        INTEGER, INTENT(IN) :: N, N_I1, N_I2
        TYPE(TABLE_STRUCTURE), INTENT(OUT)  :: TABLE
        REAL(DP),INTENT(IN),OPTIONAL::m_y
        REAL(DP) :: tmp,d0
        INTEGER::counts(3)
        INTEGER::I,K
        IF (ALLOCATED(TABLE%MAPPER)) DEALLOCATE(TABLE%MAPPER)
        IF (ALLOCATED(TABLE%X)) DEALLOCATE(TABLE%X)
        IF (ALLOCATED(TABLE%Y1)) DEALLOCATE(TABLE%Y1)
        IF (ALLOCATED(TABLE%Y2)) DEALLOCATE(TABLE%Y2)
        IF (ALLOCATED(TABLE%dist)) DEALLOCATE(TABLE%dist)
        ALLOCATE(TABLE%MAPPER(GRID%Ntheta,GRID%Ntheta,GRID%Nphi))
        ALLOCATE(TABLE%dist(GRID%Ntheta,GRID%Ntheta,GRID%Nphi))
        TABLE%max_y=R_ONE  
        IF (PRESENT(m_y)) TABLE%max_y=m_y

        CALL PREPARE_MAPPER(GRID,TABLE%MAPPER, TABLE%g(2) , TABLE%min_y1,&
                & TABLE%min_y2, TABLE%max_x, counts, TABLE%dist)

        TABLE%g(1)=GEOM_STEP
        TABLE%g(3)=TABLE%g(2)
        TABLE%lg=LOG(TABLE%g)

        TABLE%min_x0=GET_FIRST_NODE(s, GAUSS_N_S_MAX, GAUSS_N_R_MAX, GRID%dphi,MINVAL(GRID%Dtheta))
        CALL CREATE_INTERVALS_SIN(TABLE%min_x0,   TABLE%X,TABLE%g(1),TABLE%max_x)
        CALL CREATE_INTERVALS_COS(TABLE%min_y1, TABLE%g(2),TABLE%max_y,TABLE%Y1)
        CALL CREATE_INTERVALS_COS(TABLE%min_y2, TABLE%g(3),TABLE%max_y,TABLE%Y2)

        TABLE%Nx=SIZE(TABLE%X)-1
        TABLE%Ny1=SIZE(TABLE%Y1)-1
        TABLE%Ny2=SIZE(TABLE%Y2)-1

        TABLE%Mx=MAX_ORDER_X
        TABLE%My=MAX_ORDER_Y


        CALL LOGGER("******************* TABLE PARAMETERS ************");
        CALL PRINT_CALC_NUMBER("FORMAL GAMMA SWITCH:             ", GAMMA_CHANGE_DEG)
        CALL PRINT_CALC_NUMBER("SWITCH FROM SINE TO COSINE AT:   ", R_TWO*ASIN(TABLE%max_x)/PI*180.0_DP)
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT SINE PART:   ", TABLE%g(1))
        CALL PRINT_CALC_NUMBER("INTERVALS AT SINE PART       :   ", TABLE%Nx)
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT COSINE PART: ", TABLE%g(2))
        CALL PRINT_CALC_NUMBER("INTERVALS AT COSINE PART:        ", MAX(TABLE%Ny1, TABLE%Ny2))
        CALL PRINT_CALC_NUMBER("POLYNOMIAL ORDER AT COSINE PART: ", TABLE%My )

        tmp=counts(1)/REAL(SUM(counts))
        CALL PRINT_CALC_NUMBER("NUMERICAL INTEGRATION PORTION:   ", tmp)

        IF (ALLOCATED(TABLE%C_X)) DEALLOCATE(TABLE%C_X)
        IF (ALLOCATED(TABLE%C_Y1)) DEALLOCATE(TABLE%C_Y1)
        IF (ALLOCATED(TABLE%C_Y2)) DEALLOCATE(TABLE%C_Y2)

        TABLE%N=N
        TABLE%N_I1=N_I1
        IF (N_I2 < 0) THEN
            TABLE%N_I2=TABLE%Nx-1
        ELSE
            TABLE%N_I2=N_I2
        ENDIF

        ALLOCATE(TABLE%C_X(1:N,0:1, N_I1:TABLE%N_I2))
        ALLOCATE(TABLE%C_Y1(1:N,0:TABLE%My, 0:TABLE%Ny1-1))
        ALLOCATE(TABLE%C_Y2(1:N,0:TABLE%My, 0:TABLE%Ny2-1))


        DO I=N_I1,TABLE%N_I2
            TABLE%C_X(:,:,I)=CALCULATE_MOMENTS_COEFFS(TABLE%X(I),TABLE%X(I+1),N,1)
        ENDDO
        DO I=0,TABLE%Ny1-1
            TABLE%C_Y1(:,:,I)=PROCESS_LEG_POLS_TYPE1(TABLE%Y1(I),TABLE%Y1(I+1),N,TABLE%My)
        ENDDO
        DO I=0,TABLE%Ny2-1
            TABLE%C_Y2(:,:,I)=PROCESS_LEG_POLS_TYPE1(TABLE%Y2(I),TABLE%Y2(I+1),N,TABLE%My)
        ENDDO

        tmp=(SIZE(TABLE%C_X)*R_ONE+SIZE(TABLE%C_Y1)+SIZE(TABLE%Y2))*R_SIZE/1024.0_DP/1024.0_DP/1024.0_DP

        CALL PRINT_LOCAL_STORAGE_SIZE("STORAGE SPACE FOR TRANSFORMATION COEFFS: ", tmp)
    ENDSUBROUTINE

    ELEMENTAL FUNCTION GET_POSITION_X(x,TABLE) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER::RES
        RES=0
        IF (x<TABLE%min_x0) RETURN
        RES=INT(-(LOG(TABLE%min_x0/x))/TABLE%lg(1))+1
    ENDFUNCTION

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

    SUBROUTINE SERIES_TO_TABLE_FUNC(FC, GR_TABLE, Itf, F_IND, A, CORR_FUNC_COEFFS,&
                & CORR_DERIV_FUNC, CORR_FUNC)
        USE SPLINE_MODULE
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER :: Itf
        INTEGER,INTENT(IN)::F_IND(:)
        COMPLEX(DP), OPTIONAL,INTENT(IN)::A
        PROCEDURE(ASSYMP_COS_EXPAND), POINTER,INTENT(IN),OPTIONAL::CORR_FUNC_COEFFS
        PROCEDURE(REAL_FUNC), POINTER,INTENT(IN),OPTIONAL::CORR_DERIV_FUNC
        PROCEDURE(REAL_FUNC), POINTER,INTENT(IN),OPTIONAL::CORR_FUNC

        INTEGER, PARAMETER ::QP = SELECTED_REAL_KIND(30)
        REAL(DP)::W(SIZE(FC),0:GR_TABLE%TABLE%Mx)
        COMPLEX(DP)::Sx(0:1)
        COMPLEX(QP)::SQ(0:GR_TABLE%TABLE%Mx)
        COMPLEX(DP)::Sy(0:GR_TABLE%TABLE%My)
        COMPLEX(DP)::CS(0:GR_TABLE%TABLE%My)
        INTEGER::I, J, N, NF
        INTEGER::I_sin,I_cos
        NF=SIZE(FC)
        GR_TABLE%TF(Itf)%CORR_MULT=C_ZERO
        GR_TABLE%TF(Itf)%CORR_FUNC=>REAL_ZERO_CONST
        GR_TABLE%TF(Itf)%CORR_DERIV_FUNC=>REAL_ZERO_CONST
        IF (PRESENT(A)) THEN
            GR_TABLE%TF(Itf)%CORR_MULT=A
            IF (PRESENT(CORR_FUNC)) THEN  
                GR_TABLE%TF(Itf)%CORR_FUNC=>CORR_FUNC
            ENDIF
            IF (PRESENT(CORR_DERIV_FUNC)) THEN  
                GR_TABLE%TF(Itf)%CORR_DERIV_FUNC=>CORR_DERIV_FUNC
            ENDIF
        ENDIF

        ASSOCIATE(X=>GR_TABLE%TABLE%X,&
                    Y1=>GR_TABLE%TABLE%Y1,&
                    Y2=>GR_TABLE%TABLE%Y2,&
                    C_X=>GR_TABLE%TABLE%C_X,&
                    C_Y1=>GR_TABLE%TABLE%C_Y1,&
                    C_Y2=>GR_TABLE%TABLE%C_Y2,&
                    Mx=>GR_TABLE%TABLE%Mx,&
                    My=>GR_TABLE%TABLE%My&
                    &)


            DO I=GR_TABLE%TABLE%N_I1, GR_TABLE%TABLE%N_I2
                DO J=0,1
                    Sx(J)=SUM(FC*C_X(:,J,I))
                ENDDO
                GR_TABLE%TF(Itf)%F_sin(0:1,I)=MOMENTS_TO_LEG_COEFFS(Sx, X(I), X(I+1))
            ENDDO



            IF (GR_TABLE%TABLE%N_I1==0) THEN
                W=CALCULATE_MOMENTS_COEFFS_QP(X(0),X(1),NF,Mx)
                DO J=0,Mx
                    SQ(J)=SUM(FC*W(:,J))
                ENDDO
                GR_TABLE%TF(Itf)%F_sin(:,0)=MOMENTS_TO_LEG_COEFFS(SQ,X(0),X(1))
            ENDIF

            IF (GR_TABLE%TABLE%N_I2==GR_TABLE%TABLE%Nx-1) THEN
                W=CALCULATE_MOMENTS_COEFFS_QP(X(GR_TABLE%TABLE%Nx-1),&
                        &X(GR_TABLE%TABLE%Nx),NF,Mx)
                DO J=0,Mx
                    SQ(J)=SUM(FC*W(:,J))
                ENDDO
                GR_TABLE%TF(Itf)%F_sin(:,GR_TABLE%TABLE%Nx-1)=&
                        &MOMENTS_TO_LEG_COEFFS(SQ,X(GR_TABLE%TABLE%Nx-1),X(GR_TABLE%TABLE%Nx))
            ENDIF
            CALL GATHER_ARRAY(GR_TABLE%TF(Itf)%F_sin,GR_TABLE%TABLE%Mx+1,&
                    GR_TABLE%TABLE%Nx,&
                    GR_TABLE%TABLE%N_I1+1,&
                    GR_TABLE%TABLE%N_I2+1)

            CALL FIT_BY_LEG_BASED_SPLINE(X, GR_TABLE%TABLE%Nx, GR_TABLE%TF(Itf)%F_sin)


            DO I=0, GR_TABLE%TABLE%Nx-1
                GR_TABLE%TF(Itf)%F_sin(:,I)=&
                        &POL_LEG3_TO_POL_MONOM(GR_TABLE%TF(Itf)%F_sin(:,I), X(I), X(I+1))
                DO J=1, GR_TABLE%TABLE%Mx
                    GR_TABLE%TF(Itf)%F_sin_der(J,I)=GR_TABLE%TF(Itf)%F_sin(J,I)*J
                ENDDO
            ENDDO

            DO I=0, GR_TABLE%TABLE%Ny1-1
                DO J=0, My
                    Sy(J)=SUM(FC*C_Y1(:,J,I))
                ENDDO
                IF (PRESENT(A)) THEN
                    CS=A*CORR_FUNC_COEFFS(Y1(I),Y1(I+1), My)
                    GR_TABLE%TF(Itf)%F_cos1(:,I)=Sy+CS
                ELSE
                    GR_TABLE%TF(Itf)%F_cos1(:,I)=Sy
                ENDIF
            ENDDO

            DO I=0, GR_TABLE%TABLE%Ny2-1
                DO J=0, My
                    Sy(J)=SUM(FC*C_Y2(:,J,I))
                ENDDO

                IF (PRESENT(A)) THEN
                    CS=A*CORR_FUNC_COEFFS(Y2(I),Y2(I+1), My)
                    GR_TABLE%TF(Itf)%F_cos2(:,I)=Sy+CS
                ELSE
                    GR_TABLE%TF(Itf)%F_cos2(:,I)=Sy
                ENDIF
            ENDDO
            CALL CREATE_EXPANSION_ALONG_THETA_PHI(GR_TABLE%TABLE, F_IND, GR_TABLE%TF(Itf))
            
        END ASSOCIATE
    ENDSUBROUTINE


    !#define fast_calc

    PURE FUNCTION CALCULATE_FUNC_BY_TABLE_ALL_IND(I,TABLE,FT,x) RESULT(RES)
        INTEGER, INTENT(IN)::I(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        REAL(DP),INTENT(IN)::x(:)
        COMPLEX(DP)::RES(SIZE(x))
        INTEGER:: I1
        INTEGER:: J(SIZE(I))
        REAL(DP), DIMENSION(SIZE(x))::y, y1, y2
        FORALL (I1=1:SIZE(I), I(I1)>=0)
            RES(I1)=POL_HORNER3(FT%F_sin(:,I(I1)),x(I1))
            RES(I1)=RES(I1)+FT%CORR_MULT*FT%CORR_FUNC(x(I1))
        ENDFORALL
        FORALL (I1=1:SIZE(I), I(I1)<0)
            y(I1)=R_ONE-R_TWO*x(I1)**2
            J(I1)=TABLE%Ny1+I(I1)
            y1(I1)=TABLE%Y1(J(I1))
            y2(I1)=TABLE%Y1(J(I1)+1)
            RES(I1)=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_cos1(:,J(I1))&
                    &,y(I1),y1(I1),y2(I1))
        ENDFORALL

    ENDFUNCTION

    PURE FUNCTION CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND(I,FT,x) RESULT(RES)
        INTEGER, INTENT(IN)::I(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x(:)
        COMPLEX(DP)::RES(SIZE(x))
        INTEGER:: I1
        FORALL(I1=1:SIZE(I)) 
            RES(I1)=POL_HORNER3(FT%F_sin(:,I(I1)),x(I1))
            RES(I1)=RES(I1)+FT%CORR_MULT*FT%CORR_FUNC(x(I1))
        ENDFORALL
    ENDFUNCTION

    PURE FUNCTION CALCULATE_DERIV_BY_TABLE_ALL_IND(I,TABLE,FT,x) RESULT(RES)
        INTEGER,INTENT(IN)::I(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        REAL(DP),INTENT(IN)::x(:)
        COMPLEX(DP)::RES(SIZE(x))
        INTEGER:: I1
        INTEGER:: J(SIZE(I))
        REAL(DP), DIMENSION(SIZE(x))::y, y1, y2
        FORALL (I1=1:SIZE(I), I(I1)>=0)
            RES(I1)=POL_HORNER2(FT%F_sin_der(:,I(I1)),x(I1))
            RES(I1)=RES(I1)+FT%CORR_MULT*FT%CORR_DERIV_FUNC(x(I1))
        ENDFORALL
        FORALL (I1=1:SIZE(I), I(I1)<0)
            y(I1)=R_ONE-R_TWO*x(I1)**2
            J(I1)=TABLE%Ny1+I(I1)
            y1(I1)=TABLE%Y1(J(I1))
            y2(I1)=TABLE%Y1(J(I1)+1)
            RES(I1)=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos1(:,J(I1))&
                    &,y(I1),y1(I1),y2(I1))*x(I1)*(-4.0_DP)
        ENDFORALL
    ENDFUNCTION

    PURE FUNCTION CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND(I,FT,x) RESULT(RES)
        INTEGER,INTENT(IN)::I(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x(:)
        COMPLEX(DP)::RES(SIZE(x))
        INTEGER::I1
        FORALL(I1=1:SIZE(I)) 
            RES(I1)=POL_HORNER2(FT%F_sin_der(:,I(I1)),x(I1))
            RES(I1)=RES(I1)+FT%CORR_MULT*FT%CORR_DERIV_FUNC(x(I1))
        ENDFORALL
    ENDFUNCTION


    FUNCTION INTEGRATE_ALONG_PHI_THETA_FUNCTION_C(FT,DER_MASK,TABLE,Nphi,Ntheta_r,Ntheta_s,&
                &Iphi_r,Itheta_r,WN_phi,WN_theta) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        LOGICAL, INTENT(IN)::DER_MASK(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        INTEGER,INTENT(IN)::Nphi,Ntheta_r,Ntheta_s, Iphi_r, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP)::RES(SIZE(FT))
        REAL(DP) ::a(1:WN_theta%Ng_s)
        REAL(DP) ::c(1:WN_theta%Ng_s,0:1)
        COMPLEX(DP)::F(1:WN_theta%Ng_s,SIZE(FT)) 
        COMPLEX(DP) ::S(SIZE(FT))
        INTEGER :: Iphi_s,Itheta_s, II(1:WN_theta%Ng_s)
        INTEGER :: K
        RES=C_ZERO
        S=C_ZERO
        DO Iphi_s=1,WN_phi%Ng_s

            a=  WN_theta%Q_delta_sin2(:,Itheta_r,Ntheta_s,Ntheta_r)+&
                    WN_theta%Q_Sin_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Q_Sin_Theta_s(:,Ntheta_s)*&
                    WN_phi%Q_delta_sin2(Iphi_s,Iphi_r,Nphi)

            a=SQRT(a)
#ifndef fast_calc
            II=GET_POSITION_ALL(a,TABLE)
#else
            II=GET_POSITION_X(a,TABLE)
#endif

            c(:,0)=WN_theta%Q_Sin_Theta_s(:,Ntheta_s)
            c(:,1)=WN_theta%Q_delta_sin(:,Itheta_r,Ntheta_s,Ntheta_r)/R_TWO+&
                    WN_theta%Q_Cos_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Q_Sin_Theta_s(:,Ntheta_s)*&
                    WN_phi%Q_delta_sin2(Iphi_s,Iphi_r,Nphi)
            c(:,1)=c(:,1)/a/R_TWO*WN_theta%Q_Cos_Theta_s(:,Ntheta_s)

            DO K=1,SIZE(FT)
                IF (DER_MASK(K)) THEN

#ifndef fast_calc
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K)=S(K)+SUM(c(:,1)*F(:,K)*WN_theta%Ws(:,Ntheta_s))*WN_phi%Ws(Iphi_s)
                ELSE

#ifndef fast_calc
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K)=S(K)+SUM(c(:,0)*F(:,K)*WN_theta%Ws(:,Ntheta_s))*WN_phi%Ws(Iphi_s)
                ENDIF
            ENDDO
        ENDDO
        RES=S
    ENDFUNCTION

    FUNCTION INTEGRATE_ALONG_PHI_FUNCTION_C(FT,DER_MASK,TABLE,Nphi,Ntheta_r,Ntheta_s,&
                &Iphi_r,Itheta_r,WN_phi,WN_theta) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        LOGICAL, INTENT(IN)::DER_MASK(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        INTEGER,INTENT(IN)::Nphi,Ntheta_r,Ntheta_s, Iphi_r, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP)::RES(SIZE(FT))
        REAL(DP)::a(WN_phi%Ng_s),b(WN_phi%Ng_s)
        COMPLEX(DP)::F(WN_phi%Ng_s,SIZE(FT)),c(WN_phi%Ng_s,0:1)
        COMPLEX(DP)::S(SIZE(FT),2)
        INTEGER::I,J,K, II(WN_phi%Ng_s)
        RES=C_ZERO

        S=C_ZERO
        DO I=1,2

            b=WN_theta%G_Sin_Theta_s(Ntheta_s-1+I)*&
                    WN_phi%Q_delta_sin2(:,Iphi_r,Nphi)

            a=WN_theta%G_delta_sin2(I,Itheta_r,Ntheta_s,Ntheta_r)+&
                    b*WN_theta%Q_Sin_Theta_r(Itheta_r,Ntheta_r)

            a=SQRT(a)
#ifndef fast_calc
            II=GET_POSITION_ALL(a,TABLE)
#else
            II=GET_POSITION_X(a,TABLE)
#endif

            c(:,1)=WN_theta%G_delta_sin(I,Itheta_r,Ntheta_s,Ntheta_r)/R_TWO+&
                    b*WN_theta%Q_Cos_Theta_r(Itheta_r,Ntheta_r)

            c(:,1)=c(:,1)/a/R_TWO            

            c(:,0)=R_ONE


            DO K=1,SIZE(FT)
                IF (DER_MASK(K)) THEN
#ifndef fast_calc
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K,I)=S(K,I)+SUM(c(:,1)*F(:,K)*WN_phi%Ws)*WN_theta%G_Sin_Theta_s(Ntheta_s-1+I)
                ELSE

#ifndef fast_calc
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K,I)=S(K,I)+SUM(c(:,0)*F(:,K)*WN_phi%Ws)*WN_theta%G_Sin_Theta_s(Ntheta_s-1+I)
                ENDIF
            ENDDO

        ENDDO
        RES=(S(:,2)-S(:,1))
    ENDFUNCTION

    FUNCTION INTEGRATE_ALONG_THETA_FUNCTION_C(FT,DER_MASK,TABLE,Nphi,Ntheta_r,Ntheta_s,&
                &Iphi_r,Itheta_r,WN_phi,WN_theta) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        LOGICAL, INTENT(IN)::DER_MASK(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        INTEGER,INTENT(IN)::Nphi,Ntheta_r,Ntheta_s, Iphi_r, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP)::RES(SIZE(FT))
        REAL(DP)::a(WN_theta%Ng_s),b(WN_theta%Ng_s)
        COMPLEX(DP)::F(WN_theta%Ng_s,SIZE(FT)),c(WN_theta%Ng_s,0:1)
        COMPLEX(DP)::S(SIZE(FT),2)
        INTEGER::I,J,K, II(WN_theta%Ng_s)
        RES=C_ZERO

        S=C_ZERO
        DO I=1,2

            b=WN_theta%Q_Sin_Theta_s(:,Ntheta_s)*&
                    WN_phi%G_delta_sin2(I,Iphi_r,Nphi)

            a=WN_theta%Q_delta_sin2(:,Itheta_r,Ntheta_s,Ntheta_r)+&
                    b*WN_theta%Q_Sin_Theta_r(Itheta_r,Ntheta_r)

            a=SQRT(a)

#ifndef fast_calc
            II=GET_POSITION_ALL(a,TABLE)
#else
            II=GET_POSITION_X(a,TABLE)
#endif
            c(:,1) = WN_theta%Q_Sin_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Q_Sin_Theta_s(:,Ntheta_s)*&
                    WN_phi%G_delta_sin(I,Iphi_r,Nphi)/R_TWO

            c(:,1)=c(:,1)/a/R_TWO            

            c(:,0)=R_ONE


            DO K=1,SIZE(FT)
                IF (DER_MASK(K)) THEN

#ifndef fast_calc
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K,I)=S(K,I)+SUM(c(:,1)*F(:,K)*WN_theta%Ws(:,Ntheta_s))
                ELSE

#ifndef fast_calc
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K,I)=S(K,I)+SUM(c(:,0)*F(:,K)*WN_theta%Ws(:,Ntheta_s))
                ENDIF
            ENDDO

        ENDDO
        RES=(S(:,2)-S(:,1))
    ENDFUNCTION


    FUNCTION INTEGRATE_ALONG_PHI_THETA_FUNCTION_NC(FT,DER_MASK,TABLE,phi_r,theta_r,phi_s,theta_s,Kphi,Ktheta) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        LOGICAL, INTENT(IN)::DER_MASK(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)::Kphi, Ktheta
        COMPLEX(DP)::RES(SIZE(FT))
        REAL(DP)::Phi(Ktheta,Kphi),W(Ktheta,Kphi),Theta(Ktheta,Kphi)
        REAL(DP)::a(Ktheta),c(Ktheta,0:1)
        COMPLEX(DP)::F(Ktheta,SIZE(FT))
        COMPLEX(DP) ::S(SIZE(FT))
        INTEGER :: Iphi_s,Itheta_s, II(Ktheta)
        INTEGER :: K
        RES=C_ZERO
        S=C_ZERO
        IF (phi_r>phi_s(1) .AND. phi_r <phi_s(2) .AND. theta_r>theta_s(1) .AND. theta_r <theta_s(2) ) THEN
            CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(theta_r,phi_r,SIN(theta_r),theta_s(1),theta_s(2),&
                    phi_s(1),phi_s(2),Kphi/2,Ktheta/2,Theta,Phi,W)
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(&
                    &phi_s(1),phi_s(2),&
                    &theta_s(1),theta_s(2),Phi,Theta,W)
        ENDIF
        DO Iphi_s=1,Kphi

            a=GET_ANGLE_SIN_HALF(theta_r,Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))

#ifndef fast_calc
            II=GET_POSITION_ALL(a,TABLE)
#else
            II=GET_POSITION_X(a,TABLE)
#endif

            c(:,0)=SIN(Theta(:,Iphi_s))

            c(:,1)=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,&
                    Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))/a/R_TWO*COS(Theta(:,Iphi_s))

            DO K=1,SIZE(FT)
                IF (DER_MASK(K)) THEN

#ifndef fast_calc
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K)=S(K)+SUM(c(:,1)*F(:,K)*W(:,Iphi_s))

                ELSE
#ifndef fast_calc
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K)=S(K)+SUM(c(:,0)*F(:,K)*W(:,Iphi_s))
                ENDIF
            ENDDO
        ENDDO
        RES=S
    ENDFUNCTION

    FUNCTION INTEGRATE_ALONG_PHI_FUNCTION_NC(FT,DER_MASK,TABLE,phi_r,theta_r,phi_s,theta_s,Kphi) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        LOGICAL, INTENT(IN)::DER_MASK(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)::Kphi
        COMPLEX(DP)::RES(SIZE(FT))
        REAL(DP)::Phi(Kphi),W(Kphi)
        REAL(DP)::a(Kphi),c(Kphi,0:1)
        COMPLEX(DP)::F(Kphi,SIZE(FT))
        COMPLEX(DP) ::S(2,SIZE(FT))
        INTEGER :: Iphi_s,Itheta_s, II(Kphi)
        INTEGER :: I,K
        RES=C_ZERO
        S=C_ZERO
        CALL GET_GAUSS_WEIGHTS_NODES(&
                &phi_s(1),phi_s(2),Phi,W)

        DO I=1,2


            a=GET_ANGLE_SIN_HALF(theta_r,theta_s(I),phi_r,Phi(:))

#ifndef fast_calc
            II=GET_POSITION_ALL(a,TABLE)
#else
            II=GET_POSITION_X(a,TABLE)
#endif

            c(:,0)=SIN(theta_s(I))

            c(:,1)=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,&
                    theta_s(I),phi_r,Phi)/a/R_TWO
            F=C_ZERO
            DO K=1,SIZE(FT)
                IF (DER_MASK(K)) THEN

#ifndef fast_calc
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ALL_IND(II(:),TABLE,FT(K),a(:))
#else
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K,I)=SUM(c(:,1)*F(:,K)*W)*SIN(theta_s(I))

                ELSE
#ifndef fast_calc
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K,I)=SUM(c(:,0)*F(:,K)*W)*SIN(theta_s(I))
                ENDIF
            ENDDO
        ENDDO
        RES=(S(:,2)-S(:,1))
    ENDFUNCTION

    FUNCTION INTEGRATE_ALONG_THETA_FUNCTION_NC(FT,DER_MASK,TABLE,phi_r,theta_r,phi_s,theta_s,Ktheta) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        LOGICAL, INTENT(IN)::DER_MASK(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)::Ktheta
        COMPLEX(DP)::RES(SIZE(FT))
        REAL(DP)::Theta(Ktheta),W(Ktheta)
        REAL(DP)::a(Ktheta),c(Ktheta,0:1)
        COMPLEX(DP)::F(Ktheta,SIZE(FT))
        COMPLEX(DP) ::S(2,SIZE(FT))
        INTEGER :: Iphi_s,Itheta_s, II(Ktheta)
        INTEGER :: I,K
        RES=C_ZERO
        S=C_ZERO
        CALL GET_GAUSS_WEIGHTS_NODES(&
                &theta_s(1),theta_s(2),Theta,W)

        DO I=1,2


            a=GET_ANGLE_SIN_HALF(theta_r,Theta,phi_r,phi_s(I))
#ifndef fast_calc
            II=GET_POSITION_ALL(a,TABLE)
#else
            II=GET_POSITION_X(a,TABLE)
#endif
            c(:,1)=GET_ANGLE_SIN_HALF_PHI_DERIV_NUM(theta_r,Theta,phi_r,phi_s(I))
            c(:,1)=c(:,1)/a/R_TWO            

            c(:,0)=R_ONE
            F=C_ZERO
            DO K=1,SIZE(FT)
                IF (DER_MASK(K)) THEN

#ifndef fast_calc
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                    F(:,K)=CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K,I)=SUM(c(:,1)*F(:,K)*W)

                ELSE
#ifndef fast_calc
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                    F(:,K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                    S(K,I)=SUM(c(:,0)*F(:,K)*W)
                ENDIF
            ENDDO
        ENDDO
        RES=(S(:,2)-S(:,1))
    ENDFUNCTION

    SUBROUTINE PREPARE_MAPPER(GRID,MAPPER, g_cos, min_cos0, min_cos1, max_sin, counts, dist) 
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        INTEGER,INTENT(OUT)  :: MAPPER(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        REAL(DP),INTENT(OUT) :: g_cos, min_cos0, min_cos1, max_sin
        INTEGER,INTENT(OUT) :: counts(3)
        REAL(DP),OPTIONAL,INTENT(OUT) :: dist(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        INTEGER  :: Iphi,Itheta_r,Itheta_s
        REAL(DP) :: M(2), Q(2), M0, M1
        REAL(DP) :: D_change
        REAL(DP) :: DISTANCES(2,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        REAL(DP) :: e,lg
        INTEGER :: I1,I2,J1,J2
        INTEGER :: N1, N2
        LOGICAL :: GOOD_G
        INTEGER :: II
        GOOD_G=.FALSE.
        D_change=R_ZERO
        DO Iphi=0,GRID%Nphi-1
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1,GRID%Ntheta
                    M=MINMAX_COS(GRID,Iphi,Itheta_r,Itheta_s)
                    DISTANCES(:,Itheta_s,Itheta_r,Iphi+1)=M
                    IF (M(1)>=Y_CHANGE .AND. M(2) <=Y_CHANGE)&
                            & D_change=MAX(D_change,M(1)-M(2))
                ENDDO
            ENDDO
        ENDDO
        e=0.025
        II=0
        DO WHILE (.NOT. GOOD_G)
            counts=0
            II=II+1
            g_cos=CALC_COS_STEP(D_change*(R_ONE+e))
            lg=LOG(g_cos)
            min_cos0=X_CHANGE
            min_cos1=min_cos0*(g_cos+R_ONE)/R_TWO
            M1=R_ONE
            DO Iphi=1,GRID%Nphi
                DO Itheta_r=1,GRID%Ntheta
                    DO Itheta_s=1,GRID%Ntheta
                        M=DISTANCES(:,Itheta_s,Itheta_r,Iphi)
                        Q=SQRT((R_ONE-M)/R_TWO)
                        IF (MINVAL(Q)>X_CHANGE) THEN
                            I1=GET_POSITION_LOG(Q(1),min_cos0,lg)
                            I2=GET_POSITION_LOG(Q(2),min_cos0,lg)
                            IF (I1==I2) THEN
                                MAPPER(Itheta_s,Itheta_r,Iphi)=I1
                                counts(2)=counts(2)+1
                            ELSEIF (ABS(I1-I2)==1 ) THEN
                                J1=GET_POSITION_LOG(Q(1),min_cos1, lg)
                                J2=GET_POSITION_LOG(Q(2),min_cos1, lg)
                                IF (J1==J2) THEN 
                                    MAPPER(Itheta_s,Itheta_r,Iphi)=-J1
                                    counts(3)=counts(3)+1
                                ELSE
                                    e=e*R_TWO
                                    GO TO 42
                                ENDIF
                            ELSE
                                PRINT*,"ERROR!!", Iphi, Itheta_r, Itheta_s, I1,I2, M
                                STOP
                            ENDIF
                        ELSE
                            M1=MIN(M1,MINVAL(M))              
                            MAPPER(Itheta_s,Itheta_r,Iphi)=0
                            counts(1)=counts(1)+1
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
            GOOD_G=.TRUE.
            42 CONTINUE
        ENDDO
        max_sin=SQRT((R_ONE-M1)/R_TWO)*1.001_DP
        IF (PRESENT(dist)) THEN
            DISTANCES=SQRT( (R_ONE-DISTANCES)/R_TWO)
            dist=MINVAL(DISTANCES,1)
        ENDIF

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


    ELEMENTAL FUNCTION GET_POSITION_LOG(x,d0,log_g) RESULT(RES)
        REAL(DP),INTENT(IN)::x,d0,log_g
        INTEGER::RES
        RES=0
        IF (x<d0) RETURN
        RES=INT(-(LOG(d0/x))/log_g)+1
    ENDFUNCTION

    FUNCTION ESTIMATE_STEP(Y,D) RESULT(RES)
        REAL(DP),INTENT(IN)::Y,D
        REAL(DP)::RES
        REAL(DP)::S
        S=CALC_COS_STEP(D)
        RES=(R_ONE-Y)*S**2+Y-R_ONE
    ENDFUNCTION


    FUNCTION CALC_COS_STEP(D) RESULT(RES)
        REAL(DP),INTENT(IN)::D
        REAL(DP)::RES
        RES=SQRT(R_ONE+D/(X_CHANGE**2))
    ENDFUNCTION

    SUBROUTINE CREATE_INTERVALS_SIN(d0,X,g,max_x)
        REAL(DP),INTENT(IN)::d0
        REAL(DP),ALLOCATABLE,INTENT(OUT)::X(:)
        REAL(DP),OPTIONAL,INTENT(IN)::g,max_x
        INTEGER::N,I
        REAL(DP)::y,mx,log_g,gs
        mx=R_ONE
        log_g=LOG_GEOM_STEP
        gs=GEOM_STEP
        IF (PRESENT(g)) THEN
            gs=g
            log_g=LOG(g)
        ENDIF
        IF (PRESENT(max_x)) mx=max_x
        N=INT((LOG(mx)-LOG(d0))/log_g)+2
        ALLOCATE(X(0:N))
        X(0)=R_ZERO
        X(N)=mx
        DO I=N-1,1,-1
            X(I)=X(I+1)/gs
        ENDDO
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


    FUNCTION GET_FIRST_NODE(s,Ns,Nr,dtheta,dphi) RESULT(RES)
        REAL(DP),INTENT(IN)::s,dtheta,dphi
        INTEGER,INTENT(IN)::Ns,Nr
        REAL(DP)::RES
        REAL(DP)::X(Ns,Ns),W(Ns,Ns),Y(Ns,Ns)
        REAL(DP)::Xr(Nr),Wr(Nr)
        REAL(DP)::X0,Y0
        REAL(DP)::gammas(Ns,Ns)
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dtheta,Xr,Wr)
        X0=MINVAL(Xr)
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi,Xr,Wr)
        Y0=MINVAL(Xr)

        CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(Y0,X0,SIN(X0),R_ZERO,dphi,&
                R_ZERO,dtheta,Ns/2,Ns/2,Y,X,W)
        gammas=GET_SIN_HALF_ANGLE(X0,X,Y0,Y)
        RES=MIN(MINVAL(gammas),s/100.0_DP)

    ENDFUNCTION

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


    ELEMENTAL   FUNCTION GET_ANGLE_SIN_HALF(theta1,theta2,phi1,phi2) RESULT(RES)
        REAL(DP),INTENT(IN)::theta1,theta2,phi1,phi2
        REAL(DP)::RES
        RES=SQRT(SIN((theta1-theta2)/2.0_DP)**2+SIN(theta1)*SIN(theta2)*SIN((phi1-phi2)/2.0_DP)**2)
    ENDFUNCTION

    ELEMENTAL   FUNCTION GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta1,theta2,phi1,phi2) RESULT(RES)
        REAL(DP),INTENT(IN)::theta1,theta2,phi1,phi2
        REAL(DP)::RES
        RES=SIN((theta1-theta2))/R_TWO+COS(theta1)*SIN(theta2)*SIN((phi1-phi2)/2.0_DP)**2
    ENDFUNCTION
    ELEMENTAL   FUNCTION GET_ANGLE_SIN_HALF_PHI_DERIV_NUM(theta1,theta2,phi1,phi2) RESULT(RES)
        REAL(DP),INTENT(IN)::theta1,theta2,phi1,phi2
        REAL(DP)::RES
        RES=SIN(theta1)*SIN(theta2)*SIN((phi1-phi2))/2.0_DP
    ENDFUNCTION

END MODULE  TABLE_FUNCTIONS
