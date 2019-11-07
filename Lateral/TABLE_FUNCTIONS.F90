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

    INTERFACE INTEGRATE_ALONG_PHI_THETA_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_THETA_FUNCTION_C
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_THETA_FUNCTION_NC
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_THETA_FUNCTION_DERIV
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_PHI_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_FUNCTION_C
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_FUNCTION_NC
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_THETA_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_FUNCTION_C
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_FUNCTION_NC
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_PHI_PHI_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NC2
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NC3
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_THETA_THETA_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_THETA_FUNCTION_SPECIAL_NC2
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_THETA_FUNCTION_SPECIAL_C2

        MODULE PROCEDURE INTEGRATE_ALONG_THETA_THETA_DERIV_NC3
!        MODULE PROCEDURE INTEGRATE_ALONG_THETA_THETA_DERIV_C3
    ENDINTERFACE

#define only_sin

!#define only_num_int

#ifdef only_sin
    
#ifdef only_num_int
#undef only_num_int
#endif
    INTERFACE CALCULATE_FUNC_BY_TABLE
        MODULE PROCEDURE CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND
    ENDINTERFACE

    INTERFACE CALCULATE_DERIV_BY_TABLE
        MODULE PROCEDURE CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND
    ENDINTERFACE

    INTERFACE GET_INTERVAL_INDEX
        MODULE PROCEDURE GET_POSITION_X
    ENDINTERFACE

#define TBL 
#else

    INTERFACE CALCULATE_FUNC_BY_TABLE
        MODULE PROCEDURE CALCULATE_FUNC_BY_TABLE_ALL_IND
    ENDINTERFACE

    INTERFACE CALCULATE_DERIV_BY_TABLE
        MODULE PROCEDURE CALCULATE_DERIV_BY_TABLE_ALL_IND
    ENDINTERFACE

    INTERFACE GET_INTERVAL_INDEX
        MODULE PROCEDURE GET_POSITION_ALL
    ENDINTERFACE
#define TBL TABLE,
#endif


    INTEGER,         PARAMETER :: X_CHANGE_POW=2
    REAL(DP), PUBLIC, PARAMETER::X_CHANGE=R_TWO**(-X_CHANGE_POW)

    INTEGER,           PARAMETER::STEP_POW=32 !IT IS SAFER  NOT TO INCREASE!!!
    REAL(DP), PUBLIC,  PARAMETER::GEOM_STEP=R_TWO**(R_ONE/STEP_POW)

    REAL(DP), PUBLIC,  PARAMETER::LOG_GEOM_STEP=LOG(R_TWO)/STEP_POW
    REAL(DP), PUBLIC, PARAMETER::Y_CHANGE=R_ONE-R_TWO*X_CHANGE**2
    REAL(DP), PUBLIC, PARAMETER:: GAMMA_CHANGE_DEG=R_TWO*ASIN(X_CHANGE)/PI*180.0_DP

    REAL(DP), PARAMETER ::SCALE_B0=R_ONE-R_TWO**(-7)

    REAL(DP), PUBLIC, PROTECTED ::min_x(6)=10

    REAL(DP), PARAMETER :: SMOOTHING_NODES(*)=[0.025_DP, 0.1_DP,  1.5_DP, 3.0_DP,&
                                    10.0_DP, 20.0_DP,   60.0_DP] !degrees 



    REAL(DP), PUBLIC, PROTECTED :: timer(10)=0
    INTEGER, PUBLIC, PROTECTED :: N_FUNC=0


    INTEGER,PARAMETER:: GAUSS_N_S_MAX=512
    INTEGER,PARAMETER:: GAUSS_N_R_MAX=32

    INTEGER, PARAMETER :: MAX_ORDER_X=3
    INTEGER, PARAMETER :: MAX_ORDER_Y=MAX_COS_ORDER

    INTEGER, PARAMETER :: MAX_ORDER_Y0=3
    INTEGER, PARAMETER :: MAX_ORDER_S=3

    INTEGER,PARAMETER :: MAX_ORDER_SIN_COS=7

    TYPE TABLE_STRUCTURE
        INTEGER, ALLOCATABLE :: MAPPER(:,:,:)
        REAL(DP) :: g(5)
        REAL(DP) :: lg(5)
        REAL(DP) :: min_x0, max_x, min_y1, min_y2, max_y
        REAL(DP) :: min_y0
        INTEGER  :: min_x_pow2, max_x_pow2
        INTEGER  :: N_corr
        REAL(DP) :: x_corr 
        INTEGER :: Mx, My
        INTEGER :: Nx, Ny1, Ny2
        INTEGER ::  Ly1, Ly2
        REAL(DP), ALLOCATABLE :: X(:),Y1(:), Y2(:)
        REAL(DP), ALLOCATABLE :: Y0(:), Y01(:)
        REAL(DP), ALLOCATABLE :: TMP_Y1(:), TMP_Y2(:)
        REAL(DP), ALLOCATABLE :: dist(:,:,:)
        INTEGER :: N
        INTEGER :: N_I1, N_I2 !to work only with intervals from N_I1 to N_I2
        REAL(DP), ALLOCATABLE :: C_X(:,:,:), C_Y1(:,:,:), C_Y2(:,:,:)
        REAL(DP), ALLOCATABLE :: C_X_LOG(:, :, :)
        REAL(DP), ALLOCATABLE :: C_F3(:,:)
        !coefficients to transfrom series to function
    ENDTYPE

    TYPE COMPLEX_ARRAY3
        COMPLEX(DP), ALLOCATABLE:: C(:,:,:) 
    ENDTYPE

    TYPE TABLE_FUNCTION
        COMPLEX(DP) :: CORR_MULT=C_ZERO
        COMPLEX(DP) :: CORR_MULT2(3)=C_ZERO
        REAL(DP)    :: s=-R_ONE
        COMPLEX(DP), ALLOCATABLE  :: F_sin(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_sin_der(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_cos1(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_cos2(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_cos11(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_cos21(:,:)
        COMPLEX(DP), ALLOCATABLE  :: F_log(:,:,:)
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


    PUBLIC:: INTEGRATE_ALONG_PHI_THETA_FUNCTION
    PUBLIC:: INTEGRATE_ALONG_PHI_FUNCTION
    PUBLIC:: INTEGRATE_ALONG_THETA_FUNCTION
    PUBLIC:: INTEGRATE_ALONG_THETA_THETA_FUNCTION
    PUBLIC:: INTEGRATE_ALONG_PHI_PHI_FUNCTION

    PUBLIC::REAL_ZERO_CONST
    PUBLIC :: DUMP_SCALAR, VALIDATE_SPLINE

    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_DERIV_NOT_MATCH
    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_DERIV_MATCH_THETA
    PUBLIC :: INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE
    PUBLIC :: INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE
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
            ALLOCATE(GR_TABLE%TF(I)%F_sin(0:GR_TABLE%TABLE%Mx, 0:GR_TABLE%TABLE%Nx-1))
            ALLOCATE(GR_TABLE%TF(I)%F_sin_der(1:GR_TABLE%TABLE%Mx, 0:GR_TABLE%TABLE%Nx-1))

            ALLOCATE(GR_TABLE%TF(I)%F_log(0:2, 1:2, 0:SIZE(GR_TABLE%TABLE%Y0)-2))
            ALLOCATE(GR_TABLE%TF(I)%F_cos0(0:MAX_ORDER_Y0, 0:SIZE(GR_TABLE%TABLE%Y0)-2))

            ALLOCATE(GR_TABLE%TF(I)%F_cos1(0:GR_TABLE%TABLE%My, 0:GR_TABLE%TABLE%Ny1-1))
            ALLOCATE(GR_TABLE%TF(I)%F_cos2(0:GR_TABLE%TABLE%My, 0:GR_TABLE%TABLE%Ny2-1))

            ALLOCATE(GR_TABLE%TF(I)%F_cos11(0:GR_TABLE%TABLE%My, 0:GR_TABLE%TABLE%Ly1-1))
            ALLOCATE(GR_TABLE%TF(I)%F_cos21(0:GR_TABLE%TABLE%My, 0:GR_TABLE%TABLE%Ly2-1))

            GR_TABLE%TF(I)%F_sin=C_ZERO
            GR_TABLE%TF(I)%F_log=C_ZERO
            GR_TABLE%TF(I)%F_sin_der=C_ZERO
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
        INTEGER::counts(3)
        INTEGER::I,K
        INTEGER::Ng_s1, Ng_r1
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
            & TABLE%min_y2, TABLE%max_x, b0, counts, TABLE%dist)

        TABLE%g(1)=GEOM_STEP
        TABLE%g(3:)=TABLE%g(2)
        
        CALL CREATE_INTERVALS_COS(TABLE%min_y1, TABLE%g(4), TABLE%max_y,TABLE%TMP_Y1)
        CALL CREATE_INTERVALS_COS(TABLE%min_y2, TABLE%g(5), TABLE%max_y,TABLE%TMP_Y2)
        g_tmp=SQRT(SQRT(GEOM_STEP))
#ifdef only_num_int
        TABLE%MAPPER=0
#endif

        TABLE%lg=LOG(TABLE%g)
        Ng_s1=GAUSS_N_S_MAX
        Ng_r1=GAUSS_N_R_MAX
        IF (PRESENT(Ng_s)) Ng_s1=Ng_s
        IF (PRESENT(Ng_r)) Ng_r1=Ng_r


        !TABLE%min_x0=GET_FIRST_NODE(s, Ng_s1, Ng_r1, GRID%dphi, MINVAL(GRID%Dtheta) )
      !  TABLE%min_x0=GET_FIRST_NODE(s, 512, 512, GRID%dphi, MINVAL(GRID%Dtheta) )
        
      TABLE%min_x0=1d-10


        !   CALL CREATE_INTERVALS_SIN_POW2(TABLE)
        CALL CREATE_INTERVALS_SIN(TABLE%min_x0,   TABLE%X,TABLE%g(1),TABLE%max_x)
        TABLE%min_y0=1d-10
        TABLE%g(4)=GEOM_STEP**4!SQRT((SQRT(SQRT(SQRT(2.0_DP)))))
        PRINT*, TABLE%g(4)
        TABLE%lg(4)=LOG(TABLE%g(4))
        CALL CREATE_INTERVALS_COS21(TABLE%min_y0, TABLE%g(4), TABLE%max_x,   TABLE%Y0)
!        CALL CREATE_INTERVALS_SIN(TABLE%min_y0,   TABLE%Y0, TABLE%g(4), R_ONE)
        !CALL CREATE_INTERVALS_COS21(TABLE%min_y0, TABLE%g(4), TABLE%max_x,   TABLE%Y0)
!        PRINT*,  FIND_STEP_LARGE(TABLE%Y0,3.0_DP)
!        TABLE%Y0=R_TWO*TABLE%Y0**2
!        TABLE%max_x=R_ONE
        ALLOCATE(TABLE%Y01(0:SIZE(TABLE%Y0)-1))
        TABLE%Y01=R_ONE-TABLE%Y0(SIZE(TABLE%Y0)-1:0-1)
!        PRINT*, RAD2DEG(2*ASIN(SQRT(TABLE%Y0/2)))
        
        PRINT*,"DDDD"
!#define use_d_max
#ifndef use_d_max
#ifdef new_cos
        CALL CREATE_INTERVALS_COS3(TABLE%min_y1, g_tmp, TABLE%max_y,TABLE%Y1)
        CALL CREATE_INTERVALS_COS3(TABLE%min_y2, g_tmp, TABLE%max_y,TABLE%Y2)
#else
        CALL CREATE_INTERVALS_COS(TABLE%min_y1, TABLE%g(2), TABLE%max_y,TABLE%Y1)
        CALL CREATE_INTERVALS_COS(TABLE%min_y2, TABLE%g(3), TABLE%max_y,TABLE%Y2)
#endif
#else
        CALL CREATE_INTERVALS_COS2(TABLE%min_y1, TABLE%g(2),b0, TABLE%max_y,TABLE%Y1, TABLE%Y2)
#endif

!        PRINT*,RAD2DEG(ACOS(TABLE%Y1))
!        STOP

        TABLE%Nx=SIZE(TABLE%X)-1
        TABLE%Ny1=SIZE(TABLE%Y1)-1
        TABLE%Ny2=SIZE(TABLE%Y2)-1

        TABLE%Ly1=SIZE(TABLE%TMP_Y1)-1
        TABLE%Ly2=SIZE(TABLE%TMP_Y2)-1

        TABLE%Mx=MAX_ORDER_X
        TABLE%My=MAX_ORDER_Y



        CALL LOGGER("******************* TABLE PARAMETERS ************");
        CALL PRINT_CALC_NUMBER("FORMAL GAMMA SWITCH:             ", GAMMA_CHANGE_DEG)
        CALL PRINT_CALC_NUMBER("SWITCH FROM SINE TO COSINE AT:   ", R_TWO*ASIN(TABLE%max_x)/PI*180.0_DP)
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT SINE PART:   ", TABLE%g(1))
        CALL PRINT_CALC_NUMBER("INTERVALS AT SINE PART       :   ", TABLE%Nx)
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT COSINE PART: ", TABLE%g(2))
        CALL PRINT_CALC_NUMBER("INTERVALS AT COSINE PART:        ", TABLE%Ny1+TABLE%Ny2)
        CALL PRINT_CALC_NUMBER("POLYNOMIAL ORDER AT COSINE PART: ", TABLE%My )

        tmp=counts(1)/REAL(SUM(counts))
        CALL PRINT_CALC_NUMBER("NUMERICAL INTEGRATION PORTION:   ", tmp)

!        STOP "TEST"
        IF (ALLOCATED(TABLE%C_X)) DEALLOCATE(TABLE%C_X)
        IF (ALLOCATED(TABLE%C_Y1)) DEALLOCATE(TABLE%C_Y1)
        IF (ALLOCATED(TABLE%C_Y2)) DEALLOCATE(TABLE%C_Y2)
        IF (ALLOCATED(TABLE%C_F3)) DEALLOCATE(TABLE%C_F3)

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

        ALLOCATE(TABLE%C_X_LOG(1:N, 0:MAX_ORDER_Y0, 0:SIZE(TABLE%Y0)-2))

        ALLOCATE(TABLE%C_F3(1:N,0:MAX_ORDER_SIN_COS))

        DO I=N_I1,TABLE%N_I2
            TABLE%C_X(:,:,I)=CALCULATE_MOMENTS_COEFFS(TABLE%X(I),TABLE%X(I+1),N,1)
        ENDDO

        DO I=0, SIZE(TABLE%Y0)-2
!            TABLE%C_X_LOG(:,:,I)=PROCESS_LEG_POLS_TYPE1_QP(R_ONE-TABLE%Y0(I+1),R_ONE-TABLE%Y0(I), N, MAX_ORDER_Y0)
           TABLE%C_X_LOG(:,:,I)=PROCESS_LEG_POLS_TYPE2(TABLE%Y0(I),TABLE%Y0(I+1), N, MAX_ORDER_Y0)
        ENDDO
!#define try_q
#ifndef try_q
        DO I=0,TABLE%Ny1-1
            TABLE%C_Y1(:,:,I)=PROCESS_LEG_POLS_TYPE1(TABLE%Y1(I),TABLE%Y1(I+1),N,TABLE%My)
        ENDDO
        DO I=0,TABLE%Ny2-1
            TABLE%C_Y2(:,:,I)=PROCESS_LEG_POLS_TYPE1(TABLE%Y2(I),TABLE%Y2(I+1),N,TABLE%My)
        ENDDO
        u2=R_ONE-R_TWO*TABLE%X(TABLE%Nx-1)**2
        u1=R_ONE-R_TWO*TABLE%X(TABLE%Nx)**2
        TABLE%C_F3(:,:)=PROCESS_LEG_POLS_TYPE1_QP(u1,u2,N,MAX_ORDER_SIN_COS)
#else
        DO I=0,TABLE%Ny1-1
            TABLE%C_Y1(:,:,I)=PROCESS_LEG_POLS_TYPE1_QP(TABLE%Y1(I),TABLE%Y1(I+1),N,TABLE%My)
        ENDDO
        DO I=0,TABLE%Ny2-1
            TABLE%C_Y2(:,:,I)=PROCESS_LEG_POLS_TYPE1_QP(TABLE%Y2(I),TABLE%Y2(I+1),N,TABLE%My)
        ENDDO
        u2=R_ONE-R_TWO*TABLE%X(TABLE%Nx-1)**2
        u1=R_ONE-R_TWO*TABLE%X(TABLE%Nx)**2
        TABLE%C_F3(:,:)=PROCESS_LEG_POLS_TYPE1_QP(u1,u2,N,MAX_ORDER_SIN_COS)
#endif
        tmp=(SIZE(TABLE%C_X)*R_ONE+SIZE(TABLE%C_Y1)+SIZE(TABLE%Y2))*R_SIZE/1024.0_DP/1024.0_DP/1024.0_DP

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
#define smooth_scalars

!#define use_funcs

#ifdef use_funcs
    SUBROUTINE SERIES_TO_TABLE_FUNC(FC, GR_TABLE, Itf, F_IND, A, CORR_FUNC_COEFFS,&
            & CORR_DERIV_FUNC, CORR_FUNC)
        USE SPLINE_MODULE
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        INTEGER, INTENT(IN) :: Itf
        INTEGER,INTENT(IN)::F_IND(:)
        COMPLEX(DP), OPTIONAL,INTENT(IN)::A
        PROCEDURE(ASSYMP_COS_EXPAND), POINTER,INTENT(IN),OPTIONAL::CORR_FUNC_COEFFS
        PROCEDURE(REAL_FUNC), POINTER,INTENT(IN),OPTIONAL::CORR_DERIV_FUNC
        PROCEDURE(REAL_FUNC), POINTER,INTENT(IN),OPTIONAL::CORR_FUNC
#else
        SUBROUTINE SERIES_TO_TABLE_FUNC(FC, GR_TABLE, Itf, F_IND, A, CORR_FUNC_COEFFS_SIN,&
                & CORR_FUNC_COEFFS)
            USE SPLINE_MODULE
            COMPLEX(DP),INTENT(IN)::FC(1:)
            TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
            INTEGER, INTENT(IN) :: Itf
            INTEGER,INTENT(IN)::F_IND(:)
            COMPLEX(DP), OPTIONAL,INTENT(IN)::A
            PROCEDURE(ASSYMP_COS_EXPAND), POINTER,INTENT(IN),OPTIONAL::CORR_FUNC_COEFFS_SIN
            PROCEDURE(ASSYMP_COS_EXPAND), POINTER,INTENT(IN),OPTIONAL::CORR_FUNC_COEFFS
#endif
            INTEGER, PARAMETER ::QP = SELECTED_REAL_KIND(30)
            REAL(DP)::W(SIZE(FC),0:GR_TABLE%TABLE%Mx)
            REAL(DP)::xx,yy
            COMPLEX(DP)::Sx(0:1)
            COMPLEX(DP)::Sx_tmp(0:GR_TABLE%TABLE%Mx)
            COMPLEX(QP)::SQ(0:GR_TABLE%TABLE%Mx)
            COMPLEX(DP)::Sy(0:GR_TABLE%TABLE%My)
            COMPLEX(DP)::CS(0:GR_TABLE%TABLE%My)
            COMPLEX(DP)::S_TMP(0:10), F3
            COMPLEX(DP) :: TMP(0:MAX_ORDER_S, 0:SIZE(GR_TABLE%TABLE%Y0)-2)
            INTEGER::I, J, N, NF, NP
            INTEGER::I_sin,I_cos
            NF=SIZE(FC)
            GR_TABLE%TF(Itf)%CORR_MULT=C_ZERO
            GR_TABLE%TF(Itf)%CORR_FUNC=>REAL_ZERO_CONST
            GR_TABLE%TF(Itf)%CORR_DERIV_FUNC=>REAL_ZERO_CONST
            IF (PRESENT(A)) THEN
                GR_TABLE%TF(Itf)%CORR_MULT=A
#ifdef use_funcs
                IF (PRESENT(CORR_FUNC)) THEN  
                    GR_TABLE%TF(Itf)%CORR_FUNC=>CORR_FUNC
                ENDIF
                IF (PRESENT(CORR_DERIV_FUNC)) THEN  
                    GR_TABLE%TF(Itf)%CORR_DERIV_FUNC=>CORR_DERIV_FUNC
                ENDIF
#endif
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
                    GR_TABLE%TF(Itf)%F_sin(0:1,I)=MOMENTS_TO_COEFFS01(Sx, X(I), X(I+1))
#ifndef use_funcs
                    IF (PRESENT(CORR_FUNC_COEFFS_SIN)) THEN
                        Sx=CORR_FUNC_COEFFS_SIN(X(I),X(I+1),1)
                        GR_TABLE%TF(Itf)%F_sin(0:1,I)=&
                            GR_TABLE%TF(Itf)%F_sin(0:1,I)+Sx*A
                    ENDIF
#endif
                ENDDO


#ifndef  F0_BY_QUAD
                GR_TABLE%TF(Itf)%F_sin(3,0)=C_ZERO
#ifndef use_funcs
                IF (PRESENT(CORR_FUNC_COEFFS_SIN)) THEN
                    Sx_tmp=CORR_FUNC_COEFFS_SIN(X(0),X(1),GR_TABLE%TABLE%Mx)
                    GR_TABLE%TF(Itf)%F_sin(3,0)=Sx_tmp(3)*A
                ENDIF
#endif
#else
                IF (GR_TABLE%TABLE%N_I1==0) THEN
                    W=CALCULATE_MOMENTS_COEFFS_QP(X(0),X(1),NF,Mx)
                    DO J=0,Mx
                        SQ(J)=SUM(FC*W(:,J))
                    ENDDO
                    GR_TABLE%TF(Itf)%F_sin(:,0)=MOMENTS_TO_LEG_COEFFS(SQ,X(0),X(1))
                ENDIF
#endif
                IF (GR_TABLE%TABLE%N_I2==GR_TABLE%TABLE%Nx-1) THEN
#ifdef FN_BY_QUAD
                    W=CALCULATE_MOMENTS_COEFFS_QP(X(GR_TABLE%TABLE%Nx-1),&
                        &X(GR_TABLE%TABLE%Nx),NF,Mx)
                    DO J=0,Mx
                        SQ(J)=SUM(FC*W(:,J))
                    ENDDO
                    GR_TABLE%TF(Itf)%F_sin(:,GR_TABLE%TABLE%Nx-1)=&
                        &MOMENTS_TO_LEG_COEFFS(SQ,X(GR_TABLE%TABLE%Nx-1),X(GR_TABLE%TABLE%Nx))
#else
                    S_TMP=C_ZERO    
                    DO J=0,MAX_ORDER_SIN_COS
                        S_TMP(J)=SUM(FC*GR_TABLE%TABLE%C_F3(:,J))
                    ENDDO
                    F3=GET_3RD_TERM_BY_COS(S_TMP,X(GR_TABLE%TABLE%Nx)/X(GR_TABLE%TABLE%Nx-1))
                    GR_TABLE%TF(Itf)%F_sin(3,GR_TABLE%TABLE%Nx-1)=F3
#ifndef use_funcs
                    IF (PRESENT(CORR_FUNC_COEFFS_SIN)) THEN
                        Sx_tmp=CORR_FUNC_COEFFS_SIN(X(GR_TABLE%TABLE%Nx-1),&
                            X(GR_TABLE%TABLE%Nx),GR_TABLE%TABLE%Mx)

                        GR_TABLE%TF(Itf)%F_sin(3,GR_TABLE%TABLE%Nx-1)=&
                            GR_TABLE%TF(Itf)%F_sin(3,GR_TABLE%TABLE%Nx-1)+&
                            Sx_tmp(3)*A
                    ENDIF
#endif

#endif
                ENDIF
                CALL GATHER_ARRAY(GR_TABLE%TF(Itf)%F_sin,GR_TABLE%TABLE%Mx+1,&
                    GR_TABLE%TABLE%Nx,&
                    GR_TABLE%TABLE%N_I1+1,&
                    GR_TABLE%TABLE%N_I2+1)

               CALL FIT_BY_LEG_BASED_SPLINE(X, GR_TABLE%TABLE%Nx, GR_TABLE%TF(Itf)%F_sin)
#ifdef smooth_scalars
!                CALL SMOOTH_SCALAR(GR_TABLE,Itf)
#endif

#ifdef use_monoms
                DO I=0, GR_TABLE%TABLE%Nx-1
                    GR_TABLE%TF(Itf)%F_sin(:,I)=&
                        &POL_LEG3_TO_POL_MONOM(GR_TABLE%TF(Itf)%F_sin(:,I), X(I), X(I+1))
                    DO J=1, GR_TABLE%TABLE%Mx
                        GR_TABLE%TF(Itf)%F_sin_der(J,I)=GR_TABLE%TF(Itf)%F_sin(J,I)*J
                    ENDDO
                ENDDO
#endif
!#define separate
                DO I=0, SIZE(GR_TABLE%TABLE%Y0)-2
                    DO J=0, MAX_ORDER_Y0
                        Sy(J)=SUM(FC*GR_TABLE%TABLE%C_X_LOG(:,J,I))
                    ENDDO
                    IF (PRESENT(A) ) THEN
                        CS=A*CORR_FUNC_COEFFS(GR_TABLE%TABLE%Y0(I),&
                                GR_TABLE%TABLE%Y0(I+1), My)
                        Sy(0:MAX_ORDER_Y0)=Sy(0:MAX_ORDER_Y0)+CS(0:MAX_ORDER_Y0)
                        IF (GR_TABLE%TF(Itf)%s>0 ) THEN
#ifdef separate

                            CS(0:3)=EXPAND_ASSYMP_2(GR_TABLE%TABLE%Y0(I),&
                                    GR_TABLE%TABLE%Y0(I+1), GR_TABLE%TF(Itf)%s, 3)

                            CS(0:3)=CS(0:3)*GR_TABLE%TF(Itf)%CORR_MULT2(1)
                            Sy(0:3)=Sy(0:3)+CS(0:3)
                            
                            CS(0:3)=EXPAND_ASSYMP_2(GR_TABLE%TABLE%Y0(I),&
                                    GR_TABLE%TABLE%Y0(I+1), &
                                    R_TWO*GR_TABLE%TF(Itf)%s-GR_TABLE%TF(Itf)%s**2, 3)

                            CS(0:3)=CS(0:3)*GR_TABLE%TF(Itf)%CORR_MULT2(2)
                            Sy(0:3)=Sy(0:3)+CS(0:3)
#else
                            IF (ABS(GR_TABLE%TF(Itf)%CORR_MULT2(3))>TINY(R_ONE)) THEN 
                                CS(0:1)=EXPAND_ASSYMP_3(SQRT(GR_TABLE%TABLE%Y0(I)/R_TWO),&
                                        SQRT(GR_TABLE%TABLE%Y0(I+1)/R_TWO), &
                                        GR_TABLE%TF(Itf)%s, GR_TABLE%TF(Itf)%CORR_MULT2(1), GR_TABLE%TF(Itf)%CORR_MULT2(2))
                                CS(0:1)=CS(0:1)*GR_TABLE%TF(Itf)%CORR_MULT2(3)
                                Sy(0:1)=Sy(0:1)+CS(0:1)
                                Sy(2:)=C_ZERO
                            ENDIF
#endif
                        ELSE
                        ENDIF
                    ENDIF
                    GR_TABLE%TF(Itf)%F_cos0(0:MAX_ORDER_Y0,I)=Sy(0:MAX_ORDER_Y0)
                    
                 !   GR_TABLE%TF(Itf)%F_log( 0:1, :, I)=TRANSFORM_COS3_TO_LIN_LOG(&
                 !           GR_TABLE%TABLE%Y0(I), GR_TABLE%TABLE%Y0(I+1), Sy(0:3))

                    IF (PRESENT(A) .AND. I==0 ) THEN
                            GR_TABLE%TF(Itf)%F_log(0,1,I)=&
                                    GR_TABLE%TF(Itf)%F_log(0,1,I)-A
                            GR_TABLE%TF(Itf)%F_log(0,2,I)=&
                                    GR_TABLE%TF(Itf)%F_log(0,2,I)-A*(R_ONE-LOG(R_TWO))
                    ENDIF
                ENDDO
                PRINT*, "???", Itf, SUM(ABS(GR_TABLE%TF(Itf)%F_cos0(0:1,:)))
#define smooth_log2
#ifdef smooth_log3
                GR_TABLE%TF(Itf)%F_log(2,:,:)=C_ZERO

                IF (PRESENT(A)) THEN 
                    CALL CREATE_LEG_BASED_SPLINE_LOG3(GR_TABLE%TABLE%Y0, SIZE(GR_TABLE%TABLE%Y0)-1,&
                        GR_TABLE%TF(Itf)%F_cos0, GR_TABLE%TF(Itf)%F_log,&
                        [-A, -A*(R_ONE-LOG(R_TWO))], 1)
                ELSE
                    CALL CREATE_LEG_BASED_SPLINE_LOG3(GR_TABLE%TABLE%Y0, SIZE(GR_TABLE%TABLE%Y0)-1,&
                        GR_TABLE%TF(Itf)%F_cos0, GR_TABLE%TF(Itf)%F_log)
                ENDIF

                IF (Itf==3) CALL VALIDATE_SPLINE(GR_TABLE, Itf, "")

#endif

#ifdef smooth_log2
                ! CALL CREATE_LEG_BASED_SPLINE_LOG2(GR_TABLE%TABLE%Y0, SIZE(GR_TABLE%TABLE%Y0)-1,&
                !     GR_TABLE%TF(Itf)%F_log)
                !GR_TABLE%TF(Itf)%F_cos0(:,1:)=R_ZERO
                !                 GR_TABLE%TF(Itf)%F_cos0(0,1:)=R_ONE
                IF (PRESENT(A) .AND. ITF == 3 ) THEN
!                    IF (Itf == 3) NP=3
!#define split
#ifndef split
                    CALL CREATE_APPROX_SPLINE2(GR_TABLE%TABLE%Y0, SIZE(GR_TABLE%TABLE%Y0)-1,&
                            GR_TABLE%TF(Itf)%F_cos0, TMP(0:MAX_ORDER_S,:))!,ABS(A)/1d8, 0d0 )
!                   CALL CREATE_APPROX_SPLINE_INV(GR_TABLE%TABLE%Y0(0:70),70,&
!                           GR_TABLE%TF(Itf)%F_cos0, 0.00016_DP, TMP(0:1,0:69))!MAX_ORDER_S,:) )
!                    CALL CREATE_APPROX_SPLINE_INV(GR_TABLE%TABLE%Y0(99:106),7,&
!                            GR_TABLE%TF(Itf)%F_cos0, 0.00016_DP, TMP(0:1,99:105))!MAX_ORDER_S,:) )
!                        PRINT*, SIZE(GR_TABLE%TABLE%Y0)-1
#else
                    NP=GET_POSITION_LOG21(0.08_DP, GR_TABLE%TABLE%min_y0, GR_TABLE%TABLE%g(4), GR_TABLE%TABLE%lg(4))
                    PRINT*, "NP", NP, RAD2DEG(ACOS(R_ONE-GR_TABLE%TABLE%Y0(NP-2:NP+2)))
                    CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y0(0:NP+2), NP+2,&
                            GR_TABLE%TF(Itf)%F_cos0(:,0:NP+2), TMP(0:MAX_ORDER_S,0:NP+2),ABS(A)/1d8, 5 )

                    CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y0(NP-2:), SIZE(GR_TABLE%TABLE%Y0(NP-2:))-1,&
                            GR_TABLE%TF(Itf)%F_cos0(:,NP-2:), TMP(0:MAX_ORDER_S,NP-2:), ABS(A)/1d8, 5 )
#endif
                ELSE
                   CALL CREATE_APPROX_SPLINE(GR_TABLE%TABLE%Y0, SIZE(GR_TABLE%TABLE%Y0)-1,&
                           GR_TABLE%TF(Itf)%F_cos0, TMP(0:MAX_ORDER_S,:))
                ENDIF
                !GR_TABLE%TF(Itf)%F_cos0(MAX_ORDER_S+1:,:)=R_ZERO
                GR_TABLE%TF(Itf)%F_cos0(:,:)=C_ZERO
                GR_TABLE%TF(Itf)%F_cos0(0:MAX_ORDER_S,:)=TMP(0:MAX_ORDER_S,:)

               ! IF (Itf==3) CALL VALIDATE_SPLINE3(GR_TABLE, Itf, 0.00016_DP)
#endif
!                CALL FIT_BY_LEG_BASED_SPLINE(GR_TABLE%TABLE%Y0(1:), SIZE(GR_TABLE%TABLE%Y0)-2, MAX_ORDER_Y0,&
!                       GR_TABLE%TF(Itf)%F_cos0(:,1:),-1)

#define no_cos

#ifndef no_cos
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
                IF (MAX_ORDER_Y>5) THEN
                   GR_TABLE%TF(Itf)%F_cos1(MAX_ORDER_Y,0)=C_ZERO
                   GR_TABLE%TF(Itf)%F_cos2(MAX_ORDER_Y,0)=C_ZERO

                   GR_TABLE%TF(Itf)%F_cos1(MAX_ORDER_Y,GR_TABLE%TABLE%Ny1-1)=C_ZERO
                   GR_TABLE%TF(Itf)%F_cos2(MAX_ORDER_Y,GR_TABLE%TABLE%Ny2-1)=C_ZERO
                ENDIF
                CALL FIT_BY_LEG_BASED_SPLINE(Y1, GR_TABLE%TABLE%Ny1, MAX_ORDER_Y,  GR_TABLE%TF(Itf)%F_cos1)
                CALL FIT_BY_LEG_BASED_SPLINE(Y2, GR_TABLE%TABLE%Ny2, MAX_ORDER_Y,  GR_TABLE%TF(Itf)%F_cos2)

#define smooth_cos
#ifdef smooth_cos
                CALL SMOOTH_SPLINE_COS(GR_TABLE, Itf,GR_TABLE%TABLE%min_y1*1.000000001d0,R_ONE*(1-1d-13),7,5)
            !    DO I=0, GR_TABLE%TABLE%Ly1-1
            !        CALL SMOOTH_SPLINE_COS(GR_TABLE, Itf,&
            !            GR_TABLE%TABLE%TMP_Y1(I),&
            !            GR_TABLE%TABLE%TMP_Y1(I+1),&
            !        30,5)
            !    ENDDO

#endif
#ifndef only_num_int
!                CALL CREATE_EXPANSION_ALONG_THETA_PHI(GR_TABLE%TABLE, F_IND, GR_TABLE%TF(Itf))
#endif
#endif
            END ASSOCIATE
        ENDSUBROUTINE
        !#define no_func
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
            x1=GR_TABLE%TABLE%X(0)
            x2=R_ONE!GR_TABLE%TABLE%MAX_X

            s=(x2-x1)/NN
            x=[(x1+s*I, I=0, NN-1)]
            J=GET_POSITION_ALL(x,GR_TABLE%TABLE)
            v1=CALCULATE_FUNC_BY_TABLE_ALL_IND(J,GR_TABLE%TABLE,GR_TABLE%TF(Itf),x)
            v3=CALCULATE_DERIV_BY_TABLE_ALL_IND(J,GR_TABLE%TABLE,GR_TABLE%TF(Itf),x)
!            CALL LIN_2_LOG(GR_TABLE,Itf)
          !  v3=C_ZERO
          !  v4=C_ZERO
          IF (Itf/=6) THEN
                DO I=1, NN
                    v2(I)=CALCULATE_FUNC_BY_TABLE_2(GR_TABLE%TABLE,&
                            &GR_TABLE%TF(Itf),x(I))
                    v4(I)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_2(GR_TABLE%TABLE,&
                            &GR_TABLE%TF(Itf),x(I))
                ENDDO
            ELSE
                DO I=1, NN
                    v2(I)=CALCULATE_FUNC_BY_TABLE_3(GR_TABLE%TABLE,&
                            &GR_TABLE%TF(Itf),x(I), 0.00016_DP)
                    v4(I)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(GR_TABLE%TABLE,&
                            &GR_TABLE%TF(Itf),x(I), 0.00016_DP)
                ENDDO
            ENDIF
            DO I=1,NN
                WRITE(UNIT=U,FMT='(9ES20.10E3)') x(I), v1(I), v2(I), v3(I), v4(I)
            ENDDO
            CLOSE(U)
        ENDSUBROUTINE

        SUBROUTINE SPLINE_2_POL(GR_TABLE, Itf,x1,x2,N,RES)
            TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
            INTEGER, INTENT(IN) :: Itf
            REAL(DP), INTENT(INOUT)::x1,x2
            INTEGER, INTENT(IN)::N
            COMPLEX(DP), INTENT(OUT)::RES(0:N)
            REAL(DP) :: M(1:N,0:3)
            INTEGER::J(2), I, K
            REAL(DP) :: u1, u2, l
            J=GET_POSITION_ALL([x1,x2],GR_TABLE%TABLE)
            PRINT*,"number of intervals:", J(2)-J(1)
            ASSOCIATE(X=>GR_TABLE%TABLE%X)
                x1=X(J(1))
                x2=X(J(2)+1)
                l=x2-x1
                RES=C_ZERO
                DO I=J(1), J(2)
                    u1 = -(x1+x2-R_TWO*X(I))/l
                    u2 = -(x1+x2-R_TWO*X(I+1))/l
                    RES(0)=RES(0)+GR_TABLE%TF(Itf)%F_sin(0,I)*(X(I+1)-X(I))
                    M=R_ZERO
                    M=PROCESS_LEG_POLS_TYPE1(u1,u2,N,3)
                    DO K=0, 3
                        RES(1:)=RES(1:)+GR_TABLE%TF(Itf)%F_sin(K,I)*&
                                M(:,K)*(X(I+1)-X(I))/(R_TWO*K+R_ONE)
                    ENDDO
                ENDDO
            ENDASSOCIATE
            DO I=0,N
                RES(I)=RES(I)*(R_TWO*I+R_ONE)/l
            ENDDO
        ENDSUBROUTINE
       


        SUBROUTINE SMOOTH_SCALAR(GR_TABLE,Itf)
            USE SPLINE_MODULE
            TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
            INTEGER, INTENT(IN) :: Itf
            REAL(DP)::u1, u2
            INTEGER :: I, J
            INTEGER, PARAMETER :: MAX_POW=60
            u1=GR_TABLE%TABLE%X(0)
            u2=SIN(DEG2RAD(SMOOTHING_NODES(1))/R_TWO)
            CALL SMOOTH_SPLINE(GR_TABLE, Itf, u1, u2, MAX_POW)
            DO I=1, SIZE(SMOOTHING_NODES)-1
                u1=SIN(0.25*DEG2RAD(SMOOTHING_NODES(I))/R_TWO)
                u2=SIN(DEG2RAD(SMOOTHING_NODES(I+1))/R_TWO)
                IF (u2>GR_TABLE%TABLE%max_x) EXIT
                CALL SMOOTH_SPLINE(GR_TABLE, Itf, u1, u2, MAX_POW)
            ENDDO
            u2=GR_TABLE%TABLE%max_x*(R_ONE-1d-14)
            CALL SMOOTH_SPLINE(GR_TABLE, Itf, u1, u2, MAX_POW)
        ENDSUBROUTINE

        SUBROUTINE SMOOTH_SPLINE(GR_TABLE, Itf,x1,x2,N)
            TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
            INTEGER, INTENT(IN) :: Itf
            REAL(DP), INTENT(INOUT)::x1,x2
            INTEGER, INTENT(IN)::N
            COMPLEX(DP)::TMP(0:N)
            INTEGER, PARAMETER :: P_IN=3
            REAL(DP) :: M(1:N,0:MAX_ORDER_X)
            INTEGER::J(2), I, K
            REAL(DP) :: u1, u2, l
            J=GET_POSITION_ALL([x1,x2],GR_TABLE%TABLE)
        !    PRINT*,"number of intervals:", J(2)-J(1)
            ASSOCIATE(X=>GR_TABLE%TABLE%X)
                x1=X(J(1))
                x2=X(J(2)+1)
                l=x2-x1
                TMP=C_ZERO
                DO I=J(1), J(2)
                    u1 = -(x1+x2-R_TWO*X(I))/l
                    u2 = -(x1+x2-R_TWO*X(I+1))/l
                    TMP(0)=TMP(0)+GR_TABLE%TF(Itf)%F_sin(0,I)*(X(I+1)-X(I))
                    M=R_ZERO
                    M(:,0:P_IN)=PROCESS_LEG_POLS_TYPE1(u1,u2,N,P_IN)
                    DO K=0, P_IN
                        TMP(1:)=TMP(1:)+GR_TABLE%TF(Itf)%F_sin(K,I)*&
                                M(:,K)*(X(I+1)-X(I))/(R_TWO*K+R_ONE)
                    ENDDO
                ENDDO
                DO I=0,N
                    TMP(I)=TMP(I)*(R_TWO*I+R_ONE)/l
                ENDDO
                DO I=J(1), J(2)
                    u1 = -(x1+x2-R_TWO*X(I))/l
                    u2 = -(x1+x2-R_TWO*X(I+1))/l
                    M=R_ZERO
                    M=PROCESS_LEG_POLS_TYPE1(u1,u2,N,3)
                    DO K=0, MAX_ORDER_X
                        GR_TABLE%TF(Itf)%F_sin(K,I)=&
                                SUM(M(:,K)*TMP(1:))
                    ENDDO
                    GR_TABLE%TF(Itf)%F_sin(0,I)=&
                            GR_TABLE%TF(Itf)%F_sin(0,I)+TMP(0)
                ENDDO
            ENDASSOCIATE
        ENDSUBROUTINE

        SUBROUTINE SMOOTH_SPLINE_COS(GR_TABLE, Itf, p1, p2, N, P_IN)!, pos )
            TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
            INTEGER, INTENT(IN) :: Itf
            REAL(DP), INTENT(IN)::p1, p2
            INTEGER, INTENT(IN)::N, P_IN
     !       INTEGER, INTENT(IN), OPTIONAL :: pos
            COMPLEX(DP)::TMP(0:N)
            REAL(DP) :: M(1:N,0:MAX_ORDER_Y)
            INTEGER::J(2), I, K
            REAL(DP) :: u1, u2, l, x1, x2
            J=GET_POSITION_ALL([p2, p1],GR_TABLE%TABLE)
            WHERE (J>=0)
                J=GR_TABLE%TABLE%Ny1-1
            ELSEWHERE
                J=GR_TABLE%TABLE%Ny1+J
            ENDWHERE
        !    PRINT*,"number of intervals:", J(2)-J(1)
            
            ASSOCIATE(Y1=>GR_TABLE%TABLE%Y1)
                x1=Y1(J(1))
                x2=Y1(J(2)+1)
                l=x2-x1
                TMP=C_ZERO
                DO I=J(1), J(2)
                    u1 = -(x1+x2-R_TWO*Y1(I))/l
                    u2 = -(x1+x2-R_TWO*Y1(I+1))/l
                    TMP(0)=TMP(0)+GR_TABLE%TF(Itf)%F_cos1(0,I)*(Y1(I+1)-Y1(I))
                    M=R_ZERO
                    M(:,0:P_IN)=PROCESS_LEG_POLS_TYPE1(u1,u2,N,P_IN)
                    DO K=0, P_IN
                        TMP(1:)=TMP(1:)+GR_TABLE%TF(Itf)%F_cos1(K,I)*&
                                M(:,K)*(Y1(I+1)-Y1(I))/(R_TWO*K+R_ONE)
                    ENDDO
                ENDDO
                DO I=0,N
                    TMP(I)=TMP(I)*(R_TWO*I+R_ONE)/l
                ENDDO
                DO I=J(1), J(2)
                    u1 = -(x1+x2-R_TWO*Y1(I))/l
                    u2 = -(x1+x2-R_TWO*Y1(I+1))/l
                    M=R_ZERO
                    M=PROCESS_LEG_POLS_TYPE1(u1,u2,N,MAX_ORDER_Y)
                    DO K=0, MAX_ORDER_Y
                        GR_TABLE%TF(Itf)%F_cos1(K,I)=&
                                SUM(M(:,K)*TMP(1:))
                    ENDDO
                    GR_TABLE%TF(Itf)%F_cos1(0,I)=&
                            GR_TABLE%TF(Itf)%F_cos1(0,I)+TMP(0)
                ENDDO
            ENDASSOCIATE

        ENDSUBROUTINE

        SUBROUTINE LIN_2_LOG(GR_TABLE, Itf)
            USE SPLINE_MODULE
            TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
            INTEGER, INTENT(IN) :: Itf
            INTEGER ::I 
            REAL(DP) ::Z(0:SIZE(GR_TABLE%TABLE%X)-1)
            ASSOCIATE(X=>GR_TABLE%TABLE%X)
                Z=LOG(X)
                DO I=0, SIZE(X)-2
                    GR_TABLE%TF(Itf)%F_sin(0:1,I)=&
                            TRANSFORM_2_LOG_BASIS(X(I:I+1),GR_TABLE%TF(Itf)%F_sin(0:1,I))
                ENDDO
                GR_TABLE%TF(Itf)%F_sin(2:,0)=C_ZERO
!                GR_TABLE%TF(Itf)%F_sin(3,SIZE(X)-2)=C_ZERO
               CALL FIT_BY_LEG_BASED_SPLINE(Z, GR_TABLE%TABLE%Nx, GR_TABLE%TF(Itf)%F_sin)
            ENDASSOCIATE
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

                v1=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(GR_TABLE%TF(ITF)%F_log(:,1,I)&
                    &,y,y1,y2)*ly&
                    +  COMPUTE_LEGENDRE_BASED_POLYNOMIAL(GR_TABLE%TF(ITF)%F_log(:,2,I)&
                    &,y,y1,y2)

                v3=-COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(GR_TABLE%TF(ITF)%F_log(:,1,I)&
                    &,y,y1,y2)*ly&
                    +   COMPUTE_LEGENDRE_BASED_POLYNOMIAL(GR_TABLE%TF(ITF)%F_log(:,1,I)&
                    &,y,y1,y2)/x&
                    - COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(GR_TABLE%TF(ITF)%F_log(:,2,I)&
                    &,y,y1,y2)

                y1=R_ONE-(GR_TABLE%TABLE%Y0(I))
                y2=R_ONE-(GR_TABLE%TABLE%Y0(I-1))

                v2=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(GR_TABLE%TF(ITF)%F_log(:,1,I-1)&
                    &,y,y1,y2)*ly&
                    +  COMPUTE_LEGENDRE_BASED_POLYNOMIAL(GR_TABLE%TF(ITF)%F_log(:,2,I-1)&
                    &,y,y1,y2)

                v4= -COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(GR_TABLE%TF(ITF)%F_log(:,1,I-1)&
                    &,y,y1,y2)*ly&
                    +   COMPUTE_LEGENDRE_BASED_POLYNOMIAL(GR_TABLE%TF(ITF)%F_log(:,1,I-1)&
                    &,y,y1,y2)/x&
                    - COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(GR_TABLE%TF(ITF)%F_log(:,2,I-1)&
                    &,y,y1,y2)
                PRINT*, REAL(v1),  REAL(v2), REAL(v3), REAL(v4)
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
#ifdef use_monoms
                RES(I1)=POL_HORNER3(FT%F_sin(:,I(I1)),x(I1))
#ifdef use_funcs
#ifndef no_func
                RES(I1)=RES(I1)+FT%CORR_MULT*FT%CORR_FUNC(x(I1))
#endif
#endif
#else
                RES(I1)=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_sin(:,I(I1))&
                    &,x(I1),TABLE%X(I(I1)),TABLE%X(I(I1)+1))
#ifdef use_funcs
                RES(I1)=RES(I1)+FT%CORR_MULT*FT%CORR_FUNC(x(I1))
#endif
#endif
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

        PURE FUNCTION CALCULATE_FUNC_BY_TABLE_ALL_IND_LOG(I,TABLE,FT,x) RESULT(RES)
            INTEGER, INTENT(IN)::I
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
            REAL(DP),INTENT(IN)::x
            COMPLEX(DP)::RES
            INTEGER:: I1
            INTEGER:: J
            REAL(DP) ::y, y1, y2
            
            y=LOG(x)
            y1=LOG(TABLE%X(I))
            y2=LOG(TABLE%X(I+1))
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_sin(:,I)&
                    &,y,y1,y2)

        ENDFUNCTION

        FUNCTION CALCULATE_FUNC_BY_TABLE_LOG2(TABLE,FT,x) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
            REAL(DP),INTENT(IN)::x
            COMPLEX(DP)::RES
            INTEGER:: I
            INTEGER:: J
            REAL(DP) ::y, ly,y1,y2

            I=GET_POSITION_LOG21(x,TABLE%min_y0,TABLE%g(4), TABLE%lg(4))
            IF (I==0) THEN
                RES=CALCULATE_FUNC_BY_TABLE_LOG21(TABLE,FT,x)
            ELSE
                y1=R_ONE-(TABLE%Y0(I+1))
                y2=R_ONE-(TABLE%Y0(I))
                y=R_ONE-R_TWO*x**2
                RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_cos0(:,I)&
                        &,y,y1,y2)
            ENDIF
        ENDFUNCTION

        FUNCTION CALCULATE_FUNC_BY_TABLE_LOG21(TABLE,FT,x) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
            REAL(DP),INTENT(IN)::x
            COMPLEX(DP)::RES
            INTEGER:: I
            INTEGER:: J
            REAL(DP) ::y, ly,y1,y2

            I=GET_POSITION_LOG21(x,TABLE%min_y0,TABLE%g(4), TABLE%lg(4))

            ly=R_TWO*LOG(x)+LOG(R_TWO)
            y1=R_ONE-(TABLE%Y0(I+1))
            y2=R_ONE-(TABLE%Y0(I))
            y=R_ONE-R_TWO*x**2
            IF (y>y2 .OR. y <y1) THEN
                PRINT*, y1,y ,y2
                PRINT*, x, I, TABLE%min_y0
                STOP "WTF"
            ENDIF
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_log(:,1,I)&
                &,y,y1,y2)*ly+&
                COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_log(:,2,I)&
                &,y,y1,y2)
        ENDFUNCTION

        FUNCTION CALCULATE_FUNC_BY_TABLE_2(TABLE,FT,x) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
            REAL(DP),INTENT(IN)::x
            COMPLEX(DP)::RES
            INTEGER:: I
            INTEGER:: J, J1(1)
            REAL(DP) ::y, ly,y1,y2, s1, v

            I=GET_POSITION_LOG21(x,TABLE%min_y0,TABLE%g(4), TABLE%lg(4))

            J1=GET_POSITION_X([x],TABLE)
!            I=J1(1)

            y1=TABLE%Y0(I+1)
            y2=TABLE%Y0(I)
            y=R_TWO*x**2
        !    PRINT*,x, TABLE%Y0(I:I+1)
        !    PRINT*,y1, y2, y
        !    PRINT*, FT%F_cos0(:,I)
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_cos0(:,I)&
                &,y,y1,y2)
            IF (FT%s>0) THEN
                v=R_TWO*x**2
                s1=R_TWO*FT%s-FT%s**2
!                RES=RES+FT%CORR_FUNC2(v,FT%s)*FT%CORR_MULT2(1)+&
!                    FT%CORR_FUNC2(v,s1)*FT%CORR_MULT2(2)
            ENDIF
        ENDFUNCTION

        FUNCTION CALCULATE_FUNC_BY_TABLE_3(TABLE,FT,x,s) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
            REAL(DP),INTENT(IN)::x,s
            COMPLEX(DP)::RES
            INTEGER:: I
            INTEGER:: J
            REAL(DP) ::y, ly,y1,y2

            I=GET_POSITION_LOG21(x,TABLE%min_y0,TABLE%g(4), TABLE%lg(4))
            y=x/(x**2+s**2)
            RES=POL_HORNER3(FT%F_cos0(:,I),y)
        ENDFUNCTION

        FUNCTION CALCULATE_FUNC_BY_TABLE_DERIVATIVE_2(TABLE,FT,x) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
            REAL(DP),INTENT(IN)::x
            COMPLEX(DP)::RES
            INTEGER:: I
            INTEGER:: J, J1(1)
            REAL(DP) ::y, ly,y1,y2, v, s1

            I=GET_POSITION_LOG21(x,TABLE%min_y0,TABLE%g(4), TABLE%lg(4))
            
            J1=GET_POSITION_X([x],TABLE)
!            I=J1(1)

                y1=TABLE%Y0(I+1)
                y2=TABLE%Y0(I)
                y=R_TWO*x**2
                RES=-COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos0(:,I)&
                        &,y,y1,y2)!*x*(-4.0_DP)
            IF (FT%s>0) THEN
            !    v=R_TWO*x**2
            !    s1=R_TWO*FT%s-FT%s**2
            !    RES=RES+FT%CORR_DERIV_FUNC2(v,FT%s)*FT%CORR_MULT2(1)+&
            !        FT%CORR_DERIV_FUNC2(v,s1)*FT%CORR_MULT2(2)
            ENDIF
        ENDFUNCTION

        FUNCTION CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(TABLE,FT,x,s) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
            REAL(DP),INTENT(IN)::x,s
            COMPLEX(DP)::RES
            INTEGER:: I
            INTEGER:: J
            REAL(DP) ::y, ly,y1,y2

            I=GET_POSITION_LOG21(x,TABLE%min_y0,TABLE%g(4), TABLE%lg(4))
            y=x/(x**2+s**2)
            RES=HORNER_DERIVATIVE(FT%F_cos0(:,I),y)
            RES=RES*(s**2-x**2)*(x**2+s**2)**(-2)
        ENDFUNCTION

        PURE FUNCTION CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND(I,FT,x) RESULT(RES)
            INTEGER, INTENT(IN)::I(:)
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            REAL(DP),INTENT(IN)::x(:)
            COMPLEX(DP)::RES(SIZE(x))
            INTEGER:: I1, J1
                FORALL(I1=1:SIZE(I)) 
                    RES(I1)=POL_HORNER3(FT%F_sin(:,I(I1)),x(I1))
#ifdef use_funcs
                    RES(I1)=RES(I1)+FT%CORR_MULT*FT%CORR_FUNC(x(I1))
#endif
                ENDFORALL
        ENDFUNCTION

        PURE FUNCTION CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND2(I,FT,x) RESULT(RES)
            INTEGER, INTENT(IN)::I(:)
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            REAL(DP),INTENT(IN)::x(:)
            COMPLEX(DP)::RES(SIZE(x))
            INTEGER:: I1, J1
       !         FORALL(I1=1:SIZE(I)) 
                 DO I1=1, SIZE(I)
                    RES(I1)=POL_HORNER3(FT%F_sin(:,I(I1)),x(I1))
                ENDDO
        !        ENDFORALL
        ENDFUNCTION
        PURE FUNCTION CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND3(I,FT,x) RESULT(RES)
            INTEGER,INTENT(IN)::I(:,:,:)
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            REAL(DP),INTENT(IN)::x(:,:,:)
            COMPLEX(DP)::RES(SIZE(x,1),SIZE(x,2),SIZE(x,3))
            INTEGER::I1, I2, I3
            FORALL(I1=1:SIZE(I,1), I2=1:SIZE(I,2), I3=1:SIZE(I,3)) 
                RES(I1,I2,I3)=POL_HORNER3(FT%F_sin(:,I(I1,I2,I3))&
                    &,x(I1,I2,I3))
#ifdef use_funcs
                RES(I1,I2,I3)=RES(I1,I2,I3)+FT%CORR_MULT*&
                    &FT%CORR_FUNC(x(I1,I2,I3))
#endif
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
#ifdef use_monoms
                RES(I1)=POL_HORNER2(FT%F_sin_der(:,I(I1)),x(I1))
#ifdef use_funcs
                RES(I1)=RES(I1)+FT%CORR_MULT*FT%CORR_DERIV_FUNC(x(I1))
#endif
#else
                RES(I1)=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_sin(:,I(I1))&
                    &,x(I1),TABLE%X(I(I1)),TABLE%X(I(I1)+1))
#ifdef use_funcs
                RES(I1)=RES(I1)+FT%CORR_MULT*FT%CORR_DERIV_FUNC(x(I1))
#endif
#endif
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
            INTEGER::I1,J1
                FORALL(I1=1:SIZE(I)) 
                    RES(I1)=POL_HORNER2(FT%F_sin_der(:,I(I1)),x(I1))
#ifdef use_funcs
                    RES(I1)=RES(I1)+FT%CORR_MULT*FT%CORR_DERIV_FUNC(x(I1))
#endif
                ENDFORALL
        ENDFUNCTION

        PURE FUNCTION CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND2(I,FT,x) RESULT(RES)
            INTEGER,INTENT(IN)::I(:)
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            REAL(DP),INTENT(IN)::x(:)
            COMPLEX(DP)::RES(SIZE(x))
            INTEGER::I1,J1
                FORALL(I1=1:SIZE(I)) 
                    RES(I1)=POL_HORNER2(FT%F_sin_der(:,I(I1)),x(I1))
                ENDFORALL
        ENDFUNCTION
        PURE FUNCTION CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND3(I,FT,x) RESULT(RES)
            INTEGER,INTENT(IN)::I(:,:,:)
            TYPE(TABLE_FUNCTION),INTENT(IN)::FT
            REAL(DP),INTENT(IN)::x(:,:,:)
            COMPLEX(DP)::RES(SIZE(x,1),SIZE(x,2),SIZE(x,3))
            INTEGER::I1, I2, I3
            FORALL(I1=1:SIZE(I,1), I2=1:SIZE(I,2), I3=1:SIZE(I,3)) 
                RES(I1,I2,I3)=POL_HORNER2(FT%F_sin_der(:,I(I1,I2,I3))&
                    &,x(I1,I2,I3))
#ifdef use_funcs
                RES(I1,I2,I3)=RES(I1,I2,I3)+FT%CORR_MULT*&
                    &FT%CORR_DERIV_FUNC(x(I1,I2,I3))
#endif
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

                min_x(1)=MIN(min_x(1), MINVAL(a))
#ifndef fast_calc
                II=GET_POSITION_ALL(a,TABLE)
#else
                II=GET_POSITION_X(a,TABLE)
#endif

                c(:,0)=COS(Theta(:,Iphi_s))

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

        FUNCTION INTEGRATE_ALONG_PHI_THETA_FUNCTION_DERIV(FT,TABLE,phi_r,theta_r,phi_s,theta_s,Kphi,Ktheta) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP),INTENT(IN)::phi_r,theta_r
            REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
            INTEGER,INTENT(IN)::Kphi, Ktheta
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::Phi(Ktheta,Kphi),W(Ktheta,Kphi),Theta(Ktheta,Kphi)
            REAL(DP)::a(Ktheta),c(Ktheta,1)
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

                min_x(1)=MIN(min_x(1), MINVAL(a))
                II=GET_INTERVAL_INDEX(a,TABLE)

                c(:,1)=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,&
                    Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))/a/R_TWO*COS(Theta(:,Iphi_s))

                F(:,1)=CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND2(II,FT(1),a)
                F(:,1)=F(:,1)+FT(1)%CORR_MULT*GPP_SINGULARITY_DERIV(a)

                S(1)=S(1)+SUM(c(:,1)*F(:,1)*W(:,Iphi_s))

                F(:,2)=CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND2(II,FT(2),a)
                S(2)=S(2)+SUM(c(:,1)*F(:,2)*W(:,Iphi_s))

            ENDDO
            RES=S
        ENDFUNCTION

        !#define use_elliptic

        FUNCTION INTEGRATE_ALONG_PHI_FUNCTION_NC(FT,DER_MASK,TABLE,phi_r,theta_r,phi_s,theta_s,Kphi) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
            LOGICAL, INTENT(IN)::DER_MASK(:)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP),INTENT(IN)::phi_r,theta_r
            REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
            INTEGER,INTENT(IN)::Kphi
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::Phi(Kphi,2),W(Kphi,2)
            REAL(DP)::a(Kphi),c(Kphi,0:1)
            COMPLEX(DP)::F(Kphi,SIZE(FT))
            COMPLEX(DP) ::S(2,SIZE(FT))
            INTEGER :: Iphi_s,Itheta_s, II(Kphi)
            INTEGER :: I,K
            RES=C_ZERO
            S=C_ZERO
#ifdef use_elliptic
            IF (phi_r>phi_s(1) .AND. phi_r <phi_s(2) ) THEN
                CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X(phi_r,theta_r,SIN(theta_r),&
                    phi_s(1),phi_s(2),theta_s(1),Kphi,Phi(:,1),W(:,1))
                CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X(phi_r,theta_r,SIN(theta_r),&
                    phi_s(1),phi_s(2),theta_s(2),Kphi,Phi(:,2),W(:,2))
            ELSE
#else
                CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1),phi_s(2),Phi(:,1),W(:,1))
                Phi(:,2)=Phi(:,1)
                W(:,2)=W(:,1)
#endif
#ifdef use_elliptic
            ENDIF
#endif

            DO I=1,2

                IF (theta_s(I)==R_ZERO) THEN
                    S(:,I)=C_ZERO
                    CYCLE
                ENDIF

                a=GET_ANGLE_SIN_HALF(theta_r,theta_s(I),phi_r,Phi(:,I))

#ifndef fast_calc
                II=GET_POSITION_ALL(a,TABLE)
#else
                II=GET_POSITION_X(a,TABLE)
#endif

                c(:,0)=SIN(theta_s(I))

                c(:,1)=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,&
                    theta_s(I),phi_r,Phi(:,I))/a/R_TWO
                F=C_ZERO
                DO K=1,SIZE(FT)
                    IF (DER_MASK(K)) THEN

#ifndef fast_calc
                        F(:,K)=CALCULATE_DERIV_BY_TABLE_ALL_IND(II(:),TABLE,FT(K),a(:))
#else
                        F(:,K)=CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                        S(K,I)=SUM(c(:,1)*F(:,K)*W(:,I))*SIN(theta_s(I))

                    ELSE
#ifndef fast_calc
                        F(:,K)=CALCULATE_FUNC_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                        F(:,K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                        S(K,I)=SUM(c(:,0)*F(:,K)*W(:,I))!*SIN(theta_s(I))
                    ENDIF
                ENDDO
            ENDDO
            RES=(S(:,2)-S(:,1))
        ENDFUNCTION

        FUNCTION INTEGRATE_ALONG_PHI_PHI_FUNCTION_NC(FT,DER_MASK,TABLE,phi_r,theta_r,&
                phi_s,theta_s,Kphi) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
            LOGICAL, INTENT(IN)::DER_MASK(:)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP),INTENT(IN)::phi_r(2), theta_r(2)
            REAL(DP),INTENT(IN)::phi_s(2), theta_s(2)
            INTEGER,INTENT(IN)::Kphi
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
            REAL(DP)::a(Kphi,2,2),c(Kphi,2,2,0:1),phi0
            COMPLEX(DP)::F(Kphi,2,2,SIZE(FT))
            COMPLEX(DP)::F0(Kphi,SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: II(Kphi,2,2)
            INTEGER :: It1,It2,K, Ip
            RES=C_ZERO
            S=C_ZERO
            IF (ALL(phi_r==phi_s)) THEN
                phi0=SUM(phi_r)/R_TWO
                CALL GET_GAUSS_WEIGHTS_NODES_2D_POLAR(phi0,phi0,phi_s(1),phi_s(2),&
                    phi_r(1),phi_r(2),Kphi/2,Kphi/2,PhiNs,PhiNr,W)
            ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(&
                    phi_s(1),phi_s(2),&
                    phi_r(1),phi_r(2),PhiNs,PhiNr,W)
            ENDIF

            DO Ip=1, Kphi

                DO It1=1,2
                    DO It2=1,2
                        a(:,It1,It2)=GET_ANGLE_SIN_HALF(theta_r(It1),theta_s(It2),&
                            PhiNs(:,Ip),PhiNr(:,Ip))
                    ENDDO
                ENDDO
#ifndef fast_calc
                II=GET_POSITION_ALL(a,TABLE)
#else
                II=GET_POSITION_X(a,TABLE)
#endif
                IF (ANY(DER_MASK)) THEN
                    DO It1=1,2
                        DO It2=1,2
                            c(:,It1,It2,1)=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(&
                                theta_r(It1),theta_s(It2),PhiNs(:,Ip),PhiNr(:,Ip))&
                                *SIN(theta_r(It1))*SIN(theta_s(It2))
                        ENDDO
                    ENDDO
                    c(:,:,:,1)=c(:,:,:,1)/a/R_TWO
                ENDIF

                IF (ANY(.NOT. DER_MASK)) THEN
                    DO It1=1,2
                        DO It2=1,2
                            c(:,It1,It2,0)=SIN(theta_r(It1))*SIN(theta_s(It2))
                        ENDDO
                    ENDDO
                ENDIF

                F=C_ZERO

                DO K=1,SIZE(FT)
                    IF (DER_MASK(K)) THEN

#ifndef fast_calc
                        F(:,:,:,K)=CALCULATE_DERIV_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                        F(:,:,:,K)=CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND3(II,FT(K),a)
#endif

                        F(:,:,:,K)=F(:,:,:,K)*c(:,:,:,1)
                        F0(:,K)=F(:,2,2,K)-F(:,2,1,K)-F(:,1,2,K)+F(:,1,1,K)
                        S(K)=S(K)+SUM(F0(:,K)*W(:,Ip))

                    ELSE
#ifndef fast_calc
                        F(:,:,:,K)=CALCULATE_FUNC_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                        F(:,:,:,K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND3(II,FT(K),a)
#endif
                        F(:,:,:,K)=F(:,:,:,K)*c(:,:,:,0)
                        F0(:,K)=F(:,2,2,K)-F(:,2,1,K)-F(:,1,2,K)+F(:,1,1,K)
                        S(K)=S(K)+SUM(F0(:,K)*W(:,Ip))
                    ENDIF
                ENDDO
            ENDDO
            RES=S
        ENDFUNCTION

        FUNCTION INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NC(FT,TABLE,phi_r,&
                &theta_r,Kphi, phi_s) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP), INTENT(IN)::phi_r(2), theta_r(2)
            INTEGER, INTENT(IN)::Kphi
            REAL(DP), OPTIONAL, INTENT(IN)::phi_s(2)
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
            REAL(DP)::a(Kphi,0:2)
            COMPLEX(DP)::F(Kphi,0:2,SIZE(FT))
            COMPLEX(DP)::F0(Kphi,SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: II(Kphi,0:2)
            INTEGER :: It1,It2,K, Ip
            RES=C_ZERO
            S=C_ZERO
            IF ( .NOT. PRESENT(phi_s)) THEN
                CALL GET_GAUSS_WEIGHTS_NODES(phi_r(1), phi_r(2),&
                    PhiNs, PhiNr, W)
            ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(phi_r(1), phi_r(2), phi_s(1),&
                    phi_s(2), PhiNs, PhiNr, W)
            ENDIF

            DO Ip=1, Kphi

                a(:,0)=GET_ANGLE_SIN_HALF(theta_r(1),theta_r(1),&
                    PhiNs(:,Ip),PhiNr(:,Ip))

                a(:,1)=GET_ANGLE_SIN_HALF(theta_r(2),theta_r(2),&
                    PhiNs(:,Ip),PhiNr(:,Ip))

                a(:,2)=GET_ANGLE_SIN_HALF(theta_r(1),theta_r(2),&
                    PhiNs(:,Ip),PhiNr(:,Ip))

                II=GET_INTERVAL_INDEX(a,TABLE)

                F=C_ZERO

                DO K=1, 2

                    F(:, 0, K)=CALCULATE_FUNC_BY_TABLE(II(:,0)&
                        , TBL FT(K), a(:,0))

                    F(:, 1, K)=CALCULATE_FUNC_BY_TABLE(II(:,1)&
                        , TBL FT(K), a(:,1))

                    F(:, 2, K)=CALCULATE_FUNC_BY_TABLE(II(:,2)&
                        , TBL FT(K), a(:,2))

                ENDDO

                F(:,0,1)=F(:,0,1)+LOG(abs(PhiNs(:,Ip)-PhiNr(:,Ip)))*&
                    FT(1)%CORR_MULT*R_TWO
                F(:,1,1)=F(:,1,1)+LOG(abs(PhiNs(:,Ip)-PhiNr(:,Ip)))*&
                    FT(1)%CORR_MULT*R_TWO

                DO K=1, 2 
                    F0(:,K)=F(:,0,K)*SIN(theta_r(1))**2&
                        +F(:,1,K)*SIN(theta_r(2))**2&
                        -R_TWO*F(:,2,K)*SIN(theta_r(1))*SIN(theta_r(2))
                    S(K)=S(K)+SUM(F0(:,K)*W(:,Ip))
                ENDDO
            ENDDO
            RES=S
            IF (.NOT. PRESENT(phi_s)) THEN
                RES(1)=RES(1)-FT(1)%CORR_MULT*&
                    INT_LOG_SINGL_MATCH(phi_r(2)-phi_r(1))&
                    *(SIN(theta_r(1))**2+SIN(theta_r(2))**2)
            ELSE
                RES(1)=RES(1)-FT(1)%CORR_MULT*&
                    INT_LOG_SINGL_NEXT(phi_r(1),phi_r(2),phi_s(2))&
                    *(SIN(theta_r(1))**2+SIN(theta_r(2))**2)
            ENDIF
        ENDFUNCTION

        FUNCTION INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NC2(FT,TABLE,phi_s,&
                &theta_s, theta_r,Kphi, phi_r) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP), INTENT(IN)::phi_s(2), theta_s(0:1), theta_r(0:1)
            INTEGER, INTENT(IN)::Kphi
            REAL(DP), OPTIONAL, INTENT(IN)::phi_r(2)
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
            REAL(DP)::a(Kphi,0:1,0:1)
            COMPLEX(DP)::F(Kphi,0:1,0:1,SIZE(FT))
            COMPLEX(DP)::F0(Kphi,SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: II(Kphi,0:1,0:1)
            INTEGER :: It1,It2,K, Ip
            REAL(DP) ::phi_tmp(2), ALPHA(0:1,0:1)
            RES=C_ZERO
            S=C_ZERO
            IF ( .NOT. PRESENT(phi_r)) THEN
                CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
                    PhiNs, PhiNr, W)
                phi_tmp=phi_s
            ELSEIF( ALL(phi_r==phi_s)) THEN
                CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
                    PhiNs, PhiNr, W)
                phi_tmp=phi_s
            ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2), phi_r(1),&
                    phi_r(2), PhiNs, PhiNr, W)
                phi_tmp=phi_r
            ENDIF


            DO Ip=1, Kphi
                DO It1=0,1
                    DO It2=0,1
                        a(:,It2,It1)=GET_ANGLE_SIN_HALF(theta_s(It2),theta_r(It1),&
                            PhiNs(:,Ip),PhiNr(:,Ip))
                        IF (SIN(theta_s(It2)) > 1d-9 .OR. SIN(theta_r(It1)) > 1d-9 ) THEN
                            II(:,It2,It1)=GET_INTERVAL_INDEX(a(:,It2,It1),TABLE)
                            min_x(2)=MIN(min_x(2), MINVAL(a(:,It2,It1)))
                        ELSE
                            II(:,It2,It1)=0
                        ENDIF
                        IF (SIN(theta_s(It2)) > 1d-9 .AND. SIN(theta_r(It1)) > 1d-9 ) THEN
                            ALPHA(It2,It1)=SIN (ABS((theta_s(It2)-theta_r(It1)))/R_TWO)/&
                                SQRT(SIN(theta_s(It2))*SIN(theta_r(It1)))
                        ELSE
                            ALPHA(It2,It1)=-R_ONE
                        ENDIF
                    ENDDO
                ENDDO


                F=C_ZERO
                DO K=1, 2
                    DO It1=0,1
                        DO It2=0,1
                            IF (theta_s(It2)/=0 .OR. theta_r(It1)/=0 ) THEN
                                F(:, It2, It1, K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND2(II(:,It2, It1)&
                                    , TBL FT(K), a(:,It2, It1))
                                IF (K==1) THEN
                                    F(:, It2, It1, K)=&
                                        F(:, It2, It1, K)+FT(1)%CORR_MULT*&
                                            GPP_SINGULARITY_FUNC(a(:,It2,It1))
                                    F(:, It2, It1, K)=&
                                        F(:, It2, It1, K)+FT(1)%CORR_MULT*&
                                        &LOG_CORR_SIN(PhiNs(:,Ip), PhiNr(:,Ip), ALPHA(It2,It1))
                                ENDIF
                            ELSE
                                F(:, It2, It1, K)=C_ZERO
                            ENDIF
                        ENDDO
                    ENDDO

                ENDDO


                DO K=1, 2

                    F0(:,K)=  F(:,0,0,K)*SIN(theta_s(0))*SIN(theta_r(0))&
                        +F(:,1,1,K)*SIN(theta_s(1))*SIN(theta_r(1))&
                        -F(:,1,0,K)*SIN(theta_s(1))*SIN(theta_r(0))&
                        -F(:,0,1,K)*SIN(theta_s(0))*SIN(theta_r(1))

                    S(K)=S(K)+SUM(F0(:,K)*W(:,Ip))
                ENDDO

            ENDDO
            RES=S
            IF (ALPHA(0,0)> -1 ) THEN 
                RES(1)=RES(1)-FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_SIN(&
                    phi_s(1),  phi_s(2),&
                    phi_tmp(1), phi_tmp(2),ALPHA(0,0))&
                    *SIN(theta_s(0))*SIN(theta_r(0))
            ENDIF
            IF (ALPHA(1,1)> -1 ) THEN 
                RES(1)=RES(1)-FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_SIN(&
                    phi_s(1),  phi_s(2),&
                    phi_tmp(1), phi_tmp(2),ALPHA(1,1))&
                    *SIN(theta_s(1))*SIN(theta_r(1))
            ENDIF

            IF (ALPHA(1,0)> -1 ) THEN 
                RES(1)=RES(1)+FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_SIN(&
                    phi_s(1),  phi_s(2),&
                    phi_tmp(1), phi_tmp(2),ALPHA(1,0))&
                    *SIN(theta_s(1))*SIN(theta_r(0))
            ENDIF
            IF (ALPHA(0,1)> -1 ) THEN 
                RES(1)=RES(1)+FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_SIN(&
                    phi_s(1),  phi_s(2),&
                    phi_tmp(1), phi_tmp(2),ALPHA(0,1))&
                    *SIN(theta_s(0))*SIN(theta_r(1))
            ENDIF
        ENDFUNCTION

        FUNCTION INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NC3(FT,TABLE,phi_s,&
                &theta_s, theta_r,Kphi, phi_r) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP), INTENT(IN)::phi_s(2), theta_s(0:1), theta_r
            INTEGER, INTENT(IN)::Kphi
            REAL(DP), OPTIONAL, INTENT(IN)::phi_r(2)
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
            REAL(DP)::a(Kphi,0:1)
            COMPLEX(DP)::F(Kphi,0:1,SIZE(FT))
            COMPLEX(DP)::F0(Kphi,SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: II(Kphi,0:1)
            INTEGER :: It1,K, Ip
            REAL(DP) ::phi_tmp(2), ALPHA(0:1)
            RES=C_ZERO
            S=C_ZERO
            IF ( .NOT. PRESENT(phi_r)) THEN
                CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
                    PhiNs, PhiNr, W)
                phi_tmp=phi_s
            ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2), phi_r(1),&
                    phi_r(2), PhiNs, PhiNr, W)
                phi_tmp=phi_r
            ENDIF

            DO Ip=1, Kphi
                DO It1=0,1
                    a(:,It1)=GET_ANGLE_SIN_HALF(theta_s(It1),theta_r,&
                        PhiNs(:,Ip),PhiNr(:,Ip))
                    IF (theta_s(It1)/=0 ) THEN
                        II(:,It1)=GET_INTERVAL_INDEX(a(:,It1),TABLE)
                        min_x(3)=MIN(min_x(3), MINVAL(a(:,It1)))
                    ELSE
                        II(:,It1)=0
                    ENDIF
                    IF (theta_s(It1)/=0 .AND. SIN(theta_r) >=1d-4  ) THEN
                        ALPHA(It1)=SIN (ABS((theta_s(It1)-theta_r))/R_TWO)/&
                            SQRT(SIN(theta_s(It1))*SIN(theta_r))
                    ELSE
                        ALPHA(It1)=-R_ONE
                    ENDIF
                ENDDO


                F=C_ZERO

                DO K=1, 2
                    DO It1=0,1
                        IF (theta_s(It1)/=0 ) THEN
                            F(:, It1, K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND2(II(:, It1)&
                                , TBL FT(K), a(:, It1))
                            IF (K==1) THEN
                                F(:, It1, K)=&
                                    F(:,  It1, K)+FT(1)%CORR_MULT*GPP_SINGULARITY_FUNC(a(:,It1))

                                F(:, It1, K)=&
                                    F(:,  It1, K)+FT(1)%CORR_MULT*&
                                    &LOG_CORR_SIN(PhiNs(:,Ip), PhiNr(:,Ip), ALPHA(It1))
                            ENDIF
                        ELSE
                            F(:,  It1, K)=C_ZERO
                        ENDIF
                    ENDDO

                ENDDO


                DO K=1, 2

                    F0(:,K)=  F(:,1,K)*SIN(theta_s(1))&
                        -F(:,0,K)*SIN(theta_s(0))

                    S(K)=S(K)+SUM(F0(:,K)*W(:,Ip))
                ENDDO

            ENDDO
            RES=S
            IF (ALPHA(0)> -1 ) THEN 
                RES(1)=RES(1)+FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_SIN(&
                    phi_s(1),  phi_s(2),&
                    phi_tmp(1), phi_tmp(2),ALPHA(0))&
                    *SIN(theta_s(0))
            ENDIF
            IF (ALPHA(1)> -1 ) THEN 
                RES(1)=RES(1)-FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_SIN(&
                    phi_s(1),  phi_s(2),&
                    phi_tmp(1), phi_tmp(2),ALPHA(1))&
                    *SIN(theta_s(1))
            ENDIF

        ENDFUNCTION

        FUNCTION INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE(FT,TABLE,phi_s,&
                &theta_s, theta_r, NS, Kphi, phi_r) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP), INTENT(IN) :: phi_s(2), theta_s(0:1), theta_r
            INTEGER, INTENT(IN) :: NS
            INTEGER, INTENT(IN) :: Kphi
            REAL(DP), OPTIONAL, INTENT(IN)::phi_r(2)
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
            REAL(DP)::a(Kphi,0:1)
            COMPLEX(DP)::F(Kphi,0:1,SIZE(FT))
            COMPLEX(DP)::F0(Kphi,SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: II(Kphi,0:1)
            INTEGER :: It1,K, Ip
            REAL(DP) ::phi_tmp(2), ALPHA(0:1)
            RES=C_ZERO
            S=C_ZERO
            IF ( .NOT. PRESENT(phi_r)) THEN
                CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
                    PhiNs, PhiNr, W)
                phi_tmp=phi_s
            ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2), phi_r(1),&
                    phi_r(2), PhiNs, PhiNr, W)
                phi_tmp=phi_r
            ENDIF
            ALPHA=-R_ONE
            DO Ip=1, Kphi
                DO It1=0,1
                    a(:,It1)=GET_ANGLE_SIN_HALF(theta_s(It1),theta_r,&
                        PhiNs(:,Ip),PhiNr(:,Ip))
                ENDDO
                II(:,1-NS)=GET_INTERVAL_INDEX(a(:,1-NS),TABLE)
                II(:,NS)=0
                min_x(3)=MIN(min_x(3), MINVAL(a(:,1-NS)))
                ALPHA(1-NS)=SIN (ABS((theta_s(1-NS)-theta_r))/R_TWO)/&
                    SQRT(SIN(theta_s(1-NS))*SIN(theta_r))


                F=C_ZERO
                DO K=1, 2
                    F(:, 1-NS, K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND2(II(:, 1-NS)&
                        , TBL FT(K), a(:, 1-NS))
                    IF (K==1) THEN
                        F(:, 1-NS, K)=&
                            F(:,  1-NS, K)+FT(1)%CORR_MULT*GPP_SINGULARITY_FUNC(a(:,1-NS))

                        F(:, 1-NS, K)=&
                            F(:,  1-NS, K)+FT(1)%CORR_MULT*&
                            &LOG_CORR_SIN(PhiNs(:,Ip), PhiNr(:,Ip), ALPHA(1-NS))
                    ENDIF
                ENDDO

                DO K=1, 2
                    F(:,  NS, K)=C_ZERO
                ENDDO

                DO K=1, 2

                    F0(:,K)=  F(:,1,K)*SIN(theta_s(1))&
                        -F(:,0,K)*SIN(theta_s(0))

                    S(K)=S(K)+SUM(F0(:,K)*W(:,Ip))
                ENDDO

            ENDDO
            RES=S
            IF (ALPHA(0)> -1 ) THEN 
                RES(1)=RES(1)+FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_SIN(&
                    phi_s(1),  phi_s(2),&
                    phi_tmp(1), phi_tmp(2),ALPHA(0))&
                    *SIN(theta_s(0))
            ENDIF
            IF (ALPHA(1)> -1 ) THEN 
                RES(1)=RES(1)-FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_SIN(&
                    phi_s(1),  phi_s(2),&
                    phi_tmp(1), phi_tmp(2),ALPHA(1))&
                    *SIN(theta_s(1))
            ENDIF

        ENDFUNCTION

!#define corr

        FUNCTION INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE(FT,TABLE,phi_s,&
                &theta_s, theta_r,Kphi, phi_r) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP), INTENT(IN)::phi_s(2), theta_s(0:1), theta_r
            INTEGER, INTENT(IN)::Kphi
            REAL(DP), OPTIONAL, INTENT(IN)::phi_r(2)
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
            REAL(DP)::a(Kphi,0:1)
            COMPLEX(DP)::F(Kphi,0:1,SIZE(FT))
            COMPLEX(DP)::F0(Kphi,SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: II(Kphi,0:1)
            INTEGER :: It1,K, Ip, J
            REAL(DP) ::phi_tmp(2), ALPHA(0:1)
            REAL(DP) :: time1(3)
            RES=C_ZERO
            S=C_ZERO
        !    time1=GetTime()
            IF ( .NOT. PRESENT(phi_r)) THEN
                CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
                    PhiNs, PhiNr, W)
                phi_tmp=phi_s
            ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2), phi_r(1),&
                    phi_r(2), PhiNs, PhiNr, W)
                phi_tmp=phi_r
            ENDIF

            DO Ip=1, Kphi
         !       time1(1)=GetTime()
                DO It1=0,1
                    a(:,It1)=GET_ANGLE_SIN_HALF(theta_s(It1),theta_r,&   !1.6
                        PhiNs(:,Ip),PhiNr(:,Ip))

                    ALPHA(It1)=SIN (ABS((theta_s(It1)-theta_r))/R_TWO)/&
                        SQRT(SIN(theta_s(It1))*SIN(theta_r))
                ENDDO
          !      time1(2)=GetTime()
          !      timer(3)=timer(3)+time1(2)-time1(1)


                II=GET_INTERVAL_INDEX(a,TABLE)    ! 1.5
                min_x(3)=MIN(min_x(3), MINVAL(a))

                F=C_ZERO

           !     time1(1)=GetTime()
           !     timer(4)=timer(4)+time1(1)-time1(2)

                DO It1=0,1  !1.5
                    F(:, It1, 1)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND2(II(:, It1)&
                        , TBL FT(1), a(:, It1))
                ENDDO
            !    time1(2)=GetTime()
            !    timer(5)=timer(5)+time1(2)-time1(1)

#ifdef corr
                DO It1=0,1
                    F(:, It1, 1)=&
                        F(:,  It1, 1)+FT(1)%CORR_MULT*(&
                        GPP_SINGULARITY_FUNC(a(:,It1))+&
                        LOG_CORR_SIN(PhiNs(:,Ip), PhiNr(:,Ip), ALPHA(It1))&
                        )
                ENDDO
#else
                F(:,:,1)=F(:,  :, 1)+FT(1)%CORR_MULT*GPP_SINGULARITY_FUNC(a)
                        
#endif
             !   time1(1)=GetTime()

              !  timer(6)=timer(6)+time1(1)-time1(2)

                DO It1=0,1  !1.5
                    F(:, It1, 2)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND2(II(:, It1)&
                        , TBL FT(2), a(:, It1))
                ENDDO


                DO K=1, 2

                    F0(:,K)=  F(:,1,K)*SIN(theta_s(1))&
                        -F(:,0,K)*SIN(theta_s(0))

                    S(K)=S(K)+SUM(F0(:,K)*W(:,Ip))
                ENDDO

            ENDDO
            RES=S
        !    timer(2)=timer(2)+GetTime()-time1(3)
#ifdef corr
            RES(1)=RES(1)+FT(1)%CORR_MULT*&
                INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(0))&
                *SIN(theta_s(0))
            RES(1)=RES(1)-FT(1)%CORR_MULT*&
                INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(1))&
                *SIN(theta_s(1))
#undef corr
#endif
         !   timer(1)=timer(1)+GetTime()-time1(3)
        ENDFUNCTION

        FUNCTION INTEGRATE_ALONG_THETA_FUNCTION_NC(FT,DER_MASK,TABLE,phi_r,theta_r,phi_s,theta_s,Ktheta) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
            LOGICAL, INTENT(IN)::DER_MASK(:)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP),INTENT(IN)::phi_r,theta_r
            REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
            INTEGER,INTENT(IN)::Ktheta
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::Theta(Ktheta,2),W(Ktheta,2)
            REAL(DP)::a(Ktheta),c(Ktheta,0:1)
            COMPLEX(DP)::F(Ktheta,SIZE(FT))
            COMPLEX(DP) ::S(2,SIZE(FT))
            INTEGER :: Iphi_s,Itheta_s, II(Ktheta)
            INTEGER :: I,K
            RES=C_ZERO
            S=C_ZERO
#ifdef use_elliptic
            IF (theta_r>theta_s(1) .AND. theta_r <theta_s(2) ) THEN
                CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_Y(theta_r,phi_r,SIN(theta_r),&
                    &theta_s(1),theta_s(2),phi_s(1),Ktheta,Theta(:,1),W(:,1))
                CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_Y(theta_r,phi_r,SIN(theta_r),&
                    &theta_s(1),theta_s(2),phi_s(2),Ktheta,Theta(:,2),W(:,2))
            ELSE
#else
                CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1),theta_s(2),Theta(:,1),W(:,1))
                W(:,2)=W(:,1)
                Theta(:,2)=Theta(:,1)
#endif
#ifdef use_elliptic
            ENDIF
#endif

            DO I=1,2


                a=GET_ANGLE_SIN_HALF(theta_r,Theta(:,I),phi_r,phi_s(I))
#ifndef fast_calc
                II=GET_POSITION_ALL(a,TABLE)
#else
                II=GET_POSITION_X(a,TABLE)
#endif
                c(:,1)=GET_ANGLE_SIN_HALF_PHI_DERIV_NUM(theta_r,Theta(:,I),phi_r,phi_s(I))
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
                        S(K,I)=SUM(c(:,1)*F(:,K)*W(:,I))

                    ELSE
#ifndef fast_calc
                        F(:,K)=CALCULATE_FUNC_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                        F(:,K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND(II,FT(K),a)
#endif
                        S(K,I)=SUM(c(:,0)*F(:,K)*W(:,I))
                    ENDIF
                ENDDO
            ENDDO
            RES=(S(:,2)-S(:,1))
        ENDFUNCTION

        FUNCTION INTEGRATE_ALONG_THETA_THETA_FUNCTION_NC(FT,DER_MASK,TABLE,phi_r,theta_r,phi_s,theta_s,Ktheta) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
            LOGICAL, INTENT(IN)::DER_MASK(:)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP),INTENT(IN)::phi_r(2), theta_r(2)
            REAL(DP),INTENT(IN)::phi_s(2), theta_s(2)
            INTEGER,INTENT(IN)::Ktheta
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::ThetaNr(Ktheta,Ktheta), ThetaNs(Ktheta,Ktheta), W(Ktheta,Ktheta)
            REAL(DP)::a(Ktheta,2,2),c(Ktheta,2,2,0:1),theta0
            COMPLEX(DP)::F(Ktheta,2,2,SIZE(FT))
            COMPLEX(DP)::F0(Ktheta,SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: Iphi_s,Itheta_s, II(Ktheta,2,2)
            INTEGER :: Ip1,Ip2,K, It
            RES=C_ZERO
            S=C_ZERO
            IF (ALL(theta_r==theta_s)) THEN
                theta0=SUM(theta_r)/R_TWO
                CALL GET_GAUSS_WEIGHTS_NODES_2D_POLAR(theta0,theta0,theta_s(1),theta_s(2),&
                    theta_r(1),theta_r(2),Ktheta/2,Ktheta/2,ThetaNs,ThetaNr,W)
            ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(&
                    theta_s(1),theta_s(2),&
                    theta_r(1),theta_r(2),ThetaNs,ThetaNr,W)
            ENDIF

            DO It=1, Ktheta

                DO Ip1=1,2
                    DO Ip2=1,2
                        a(:,Ip1,Ip2)=GET_ANGLE_SIN_HALF(ThetaNr(:,It),ThetaNs(:,It),phi_r(Ip1),phi_s(Ip2))
                    ENDDO
                ENDDO
#ifndef fast_calc
                II=GET_POSITION_ALL(a,TABLE)
#else
                II=GET_POSITION_X(a,TABLE)
#endif
                IF (ANY(DER_MASK)) THEN
                    DO Ip1=1,2
                        DO Ip2=1,2
                            c(:,Ip1,Ip2,1)=GET_ANGLE_SIN_HALF_PHI_DERIV_NUM&
                                (ThetaNr(:,It),ThetaNs(:,It),phi_r(Ip1),phi_s(Ip2))
                        ENDDO
                    ENDDO
                    c(:,:,:,1)=c(:,:,:,1)/a/R_TWO
                ENDIF

                c(:,:,:,0)=R_ONE
                F=C_ZERO

                DO K=1,SIZE(FT)
                    IF (DER_MASK(K)) THEN

#ifndef fast_calc
                        F(:,:,:,K)=CALCULATE_DERIV_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                        F(:,:,:,K)=CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND3(II,FT(K),a)
#endif

                        F(:,:,:,K)=F(:,:,:,K)*c(:,:,:,1)
                        F0(:,K)=F(:,2,2,K)-F(:,2,1,K)-F(:,1,2,K)+F(:,1,1,K)
                        S(K)=S(K)+SUM(F0(:,K)*W(:,It))

                    ELSE
#ifndef fast_calc
                        F(:,:,:,K)=CALCULATE_FUNC_BY_TABLE_ALL_IND(II,TABLE,FT(K),a)
#else
                        F(:,:,:,K)=CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND3(II,FT(K),a)
#endif
                        F0(:,K)=F(:,2,2,K)-F(:,2,1,K)-F(:,1,2,K)+F(:,1,1,K)
                        S(K)=S(K)+SUM(F0(:,K)*W(:,It))
                    ENDIF
                ENDDO
            ENDDO
            RES=S
        ENDFUNCTION
        FUNCTION INTEGRATE_ALONG_THETA_THETA_FUNCTION_SPECIAL_NC(FT,TABLE,phi_s,theta_s,&
                Ktheta,theta_r) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP),INTENT(IN)::phi_s(2), theta_s(2)
            INTEGER,INTENT(IN)::Ktheta
            REAL(DP), INTENT(IN), OPTIONAL :: theta_r(2)
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::ThetaNr(Ktheta,Ktheta), ThetaNs(Ktheta,Ktheta), W(Ktheta,Ktheta)
            REAL(DP)::a(Ktheta,0:1)
            COMPLEX(DP)::F(Ktheta,0:1,SIZE(FT))
            COMPLEX(DP)::F0(Ktheta,SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: Iphi_s,Itheta_s, II(Ktheta,0:1)
            INTEGER :: Ip1,Ip2,K, It
            REAL(DP)::theta_tmp(2),ALPHA
            RES=C_ZERO
            S=C_ZERO
            ALPHA=SIN ((phi_s(2)-phi_s(1))/R_TWO)
            IF ( .NOT. PRESENT(theta_r)) THEN
                CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2),&
                    ThetaNs, ThetaNr, W)
                theta_tmp=theta_s
            ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2), theta_r(1),&
                    theta_r(2), ThetaNs, ThetaNr, W)
                theta_tmp=theta_r
            ENDIF

            IF (MAX(theta_s(2), theta_tmp(2))>=HIGH_LATTITUDES) THEN
                ALPHA=ALPHA*SQRT(SIN(SUM(theta_s)/R_TWO)*SIN(SUM(theta_tmp)/R_TWO))
            ENDIF

            DO It=1, Ktheta
                a(:,0)=GET_ANGLE_SIN_HALF(ThetaNr(:,It),ThetaNs(:,It),phi_s(1),phi_s(1))
                a(:,1)=GET_ANGLE_SIN_HALF(ThetaNr(:,It),ThetaNs(:,It),phi_s(1),phi_s(2))
                II=GET_INTERVAL_INDEX(a,TABLE)
                F=C_ZERO

                F(:,0,1)=CALCULATE_FUNC_BY_TABLE(II(:,0), TBL FT(1),a(:,0))
                F(:,1,1)=CALCULATE_FUNC_BY_TABLE(II(:,1), TBL  FT(1),a(:,1))

                F(:,0,2)=CALCULATE_FUNC_BY_TABLE(II(:,0), TBL FT(2),a(:,0))
                F(:,1,2)=CALCULATE_FUNC_BY_TABLE(II(:,1), TBL FT(2),a(:,1))

                F(:,0,1)=F(:,0,1)+FT(1)%CORR_MULT*&
                    &THETA_THETA_POLAR_CORR_FUNC(ThetaNs(:,It), ThetaNr(:,It),R_ZERO )

                IF (MAX(theta_s(2), theta_tmp(2))<HIGH_LATTITUDES) THEN
                    F(:,1,1)=F(:,1,1)+FT(1)%CORR_MULT*&
                        &THETA_THETA_POLAR_CORR_FUNC(ThetaNs(:,It), ThetaNr(:,It),ALPHA)
                ELSE
                    F(:,1,1)=F(:,1,1)+FT(1)%CORR_MULT*&
                        &LOG_CORR_LIN(ThetaNs(:,It), ThetaNr(:,It),ALPHA)
                ENDIF
                F0(:,1)=R_TWO*(F(:,0,1)-F(:,1,1)) 
                F0(:,2)=R_TWO*(F(:,0,2)-F(:,1,2)) 
                S(1)=S(1)+SUM(F0(:,1)*W(:,It))
                S(2)=S(2)+SUM(F0(:,2)*W(:,It))
            ENDDO
            RES=S
            IF (MAX(theta_s(2), theta_tmp(2))<HIGH_LATTITUDES) THEN
                RES(1)=RES(1)+FT(1)%CORR_MULT*R_TWO*&
                    INTEGRATE_THETA_THETA_POLAR(&
                    theta_s(1),  theta_s(2),&
                    theta_tmp(1), theta_tmp(2), R_ZERO,ALPHA)
            ELSE
                RES(1)=RES(1)+FT(1)%CORR_MULT*R_TWO*&
                    INTEGRATE_LOG_CORR_LIN(&
                    theta_s(1),  theta_s(2),&
                    theta_tmp(1), theta_tmp(2), R_ZERO,ALPHA)
            ENDIF

        ENDFUNCTION

        FUNCTION INTEGRATE_ALONG_THETA_THETA_FUNCTION_SPECIAL_NC2(FT,TABLE,phi_s,phi_r, theta_s,&
                theta_r, Ktheta) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP),INTENT(IN)::phi_s(2), phi_r(2), theta_s(2), theta_r(2)
            INTEGER,INTENT(IN)::Ktheta
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::ThetaNr(Ktheta,Ktheta), ThetaNs(Ktheta,Ktheta), W(Ktheta,Ktheta)
            REAL(DP)::a(Ktheta, 2, 2)
            COMPLEX(DP)::F(Ktheta, 2, 2,SIZE(FT))
            COMPLEX(DP)::F0(Ktheta,SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: Iphi_s,Itheta_s, II(Ktheta,2,2)
            INTEGER :: Ip1,Ip2,K, It
            REAL(DP)::theta_tmp(2),ALPHA(2,2)
            RES=C_ZERO
            S=C_ZERO
            DO Ip1=1,2
                DO Ip2=1,2
                    ALPHA(Ip2,Ip1)=SIN (ABS((phi_s(Ip2)-phi_r(Ip1)))/R_TWO)
                ENDDO
            ENDDO
            IF ( ALL(theta_r==theta_s) ) THEN ! .AND. (theta_s(1)==R_ZERO .OR. ALL(phi_s==phi_r)) ) THEN 
                CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2),&
                    ThetaNs, ThetaNr, W)
                theta_tmp=theta_s
            ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2), theta_r(1),&
                    theta_r(2), ThetaNs, ThetaNr, W)
                theta_tmp=theta_r
            ENDIF

            IF (MAX(theta_s(2), theta_tmp(2))>=HIGH_LATTITUDES) THEN
                ALPHA=ALPHA*SQRT(SIN(SUM(theta_s)/R_TWO)*SIN(SUM(theta_tmp)/R_TWO))
            ENDIF
#define corr
            DO It=1, Ktheta
                DO Ip1=1,2
                    DO Ip2=1,2
                        a(:,Ip2,Ip1)=GET_ANGLE_SIN_HALF(ThetaNr(:,It),ThetaNs(:,It),phi_s(Ip2),phi_r(Ip1))
                        II(:,Ip2,Ip1)=GET_INTERVAL_INDEX(a(:,Ip2,Ip1),TABLE)
                        min_x(4)=MIN(min_x(4),MINVAL(a(:,Ip2,Ip1)))
                        F(:, Ip2, Ip1,1)=&
                            &CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND2(II(:,Ip2, Ip1), TBL FT(1),a(:,Ip2,Ip1))
                        F(:,Ip2,Ip1,1)=F(:,Ip2,Ip1,1)+FT(1)%CORR_MULT*GPP_SINGULARITY_FUNC(a(:,Ip2,Ip1))
#ifdef corr
                        IF (MAX(theta_s(2), theta_tmp(2))<HIGH_LATTITUDES) THEN
                            F(:,Ip2,Ip1,1)=F(:,Ip2,Ip1,1)+FT(1)%CORR_MULT*&
                                &THETA_THETA_POLAR_CORR_FUNC(ThetaNs(:,It), ThetaNr(:,It),ALPHA(Ip2,Ip1))
                        ELSE
                            F(:,Ip2,Ip1,1)=F(:,Ip2,Ip1,1)+FT(1)%CORR_MULT*&
                                &LOG_CORR_LIN(ThetaNs(:,It), ThetaNr(:,It),ALPHA(Ip2,Ip1))
                        ENDIF
#endif                  
                        F(:, Ip2, Ip1,2)=&
                            &CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND2(II(:,Ip2, Ip1), TBL FT(2),a(:,Ip2,Ip1))
                    ENDDO
                ENDDO

                F0(:,1)=F(:,1,1,1)+F(:,2,2,1)-F(:,1,2,1)-F(:,2,1,1)
                F0(:,2)=F(:,1,1,2)+F(:,2,2,2)-F(:,1,2,2)-F(:,2,1,2)

                S(1)=S(1)+SUM(F0(:,1)*W(:,It))
                S(2)=S(2)+SUM(F0(:,2)*W(:,It))
            ENDDO
            RES=S
#ifdef corr            
            IF (MAX(theta_s(2), theta_tmp(2))<HIGH_LATTITUDES) THEN
                RES(1)=RES(1)+FT(1)%CORR_MULT*&
                    INTEGRATE_THETA_THETA_POLAR(&
                    theta_s(1),  theta_s(2),&
                    theta_tmp(1), theta_tmp(2), ALPHA(1,1),ALPHA(2,1))
                RES(1)=RES(1)-FT(1)%CORR_MULT*&
                    INTEGRATE_THETA_THETA_POLAR(&
                    theta_s(1),  theta_s(2),&
                    theta_tmp(1), theta_tmp(2), ALPHA(1,2),ALPHA(2,2))
            ELSE
                RES(1)=RES(1)+FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_LIN(&
                    theta_s(1),  theta_s(2),&
                    theta_tmp(1), theta_tmp(2), ALPHA(1,1),ALPHA(2,1))
                RES(1)=RES(1)-FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_LIN(&
                    theta_s(1),  theta_s(2),&
                    theta_tmp(1), theta_tmp(2), ALPHA(1,2),ALPHA(2,2))
            ENDIF
#undef corr
#endif
        ENDFUNCTION

        FUNCTION INTEGRATE_ALONG_THETA_THETA_FUNCTION_SPECIAL_C2(FT,TABLE,phi_s,phi_r, theta_s,&
                theta_r, Ktheta, WN_theta, I_src, I_recv) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP),INTENT(IN)::phi_s(2), phi_r(2), theta_s(2), theta_r(2)
            INTEGER,INTENT(IN)::Ktheta
            TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
            INTEGER,INTENT(IN):: I_src, I_recv
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::ThetaNr(Ktheta,Ktheta), ThetaNs(Ktheta,Ktheta), W(Ktheta,Ktheta)
            REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
            REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
            REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
            REAL(DP)::a(Ktheta, 2, 2)
            COMPLEX(DP)::F(Ktheta, 2, 2,SIZE(FT))
            COMPLEX(DP)::F0(Ktheta,SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: Iphi_s,Itheta_s, II(Ktheta,2,2)
            INTEGER :: Ip1,Ip2,K, It
            REAL(DP)::theta_tmp(2),ALPHA(2,2)
            RES=C_ZERO
            S=C_ZERO
            DO Ip1=1,2
                DO Ip2=1,2
                    ALPHA(Ip2,Ip1)=SIN (ABS((phi_s(Ip2)-phi_r(Ip1)))/R_TWO)
                ENDDO
            ENDDO
            IF ( ALL(theta_r==theta_s) ) THEN  
                CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2),&
                    ThetaNs, ThetaNr, W)
                theta_tmp=theta_s
                !W=WN_theta%W_match(:,:,I_src)
                Q_delta_sin2=WN_theta%M_delta_sin2(:,:,I_src)
                Q_Sin_Theta_s=WN_theta%M_Sin_Theta_s(:,:,I_src)
                Q_Sin_Theta_r=WN_theta%M_Sin_Theta_r(:,:,I_src)
            ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2), theta_r(1),&
                    theta_r(2), ThetaNs, ThetaNr, W)
                theta_tmp=theta_r
                DO It=1, WN_theta%Ng_s
                    !W(:,It)=WN_theta%Ws(:,I_src)*WN_theta%Ws(It,I_recv)
                    Q_Sin_Theta_s(:,It)=WN_theta%Q_Sin_Theta_s(:,I_src)
                    Q_Sin_Theta_r(It,:)=WN_theta%Q_Sin_Theta_s(:,I_recv)
                ENDDO
                Q_delta_sin2=WN_theta%Q_delta_sin2(:,:,I_src, I_recv)
            ENDIF

            IF (MAX(theta_s(2), theta_tmp(2))>=HIGH_LATTITUDES) THEN
                ALPHA=ALPHA*SQRT(SIN(SUM(theta_s)/R_TWO)*SIN(SUM(theta_tmp)/R_TWO))
            ENDIF
#define corr
            DO It=1, Ktheta
                DO Ip1=1,2
                    DO Ip2=1,2


                        a(:,Ip2,Ip1)= Q_delta_sin2(:,It)+&
                            Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                            SIN((phi_s(Ip2)-phi_r(Ip1))/2.0_DP)**2

                        a(:,Ip2,Ip1)=SQRT(a(:,Ip2,Ip1))



                        II(:,Ip2,Ip1)=GET_INTERVAL_INDEX(a(:,Ip2,Ip1),TABLE)
                        min_x(5)=MIN(min_x(5),MINVAL(a(:,Ip2,Ip1)))
                        F(:, Ip2, Ip1,1)=&
                            &CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND2(II(:,Ip2, Ip1), TBL  FT(1),a(:,Ip2,Ip1))
                        F(:,Ip2,Ip1,1)=F(:,Ip2,Ip1,1)+FT(1)%CORR_MULT*GPP_SINGULARITY_FUNC(a(:,Ip2,Ip1))
#ifdef corr
                        IF (MAX(theta_s(2), theta_tmp(2))<HIGH_LATTITUDES) THEN
                            F(:,Ip2,Ip1,1)=F(:,Ip2,Ip1,1)+FT(1)%CORR_MULT*&
                                &THETA_THETA_POLAR_CORR_FUNC(ThetaNs(:,It), ThetaNr(:,It),ALPHA(Ip2,Ip1))
                        ELSE
                            F(:,Ip2,Ip1,1)=F(:,Ip2,Ip1,1)+FT(1)%CORR_MULT*&
                                &LOG_CORR_LIN(ThetaNs(:,It), ThetaNr(:,It),ALPHA(Ip2,Ip1))
                        ENDIF
#endif                  
                        F(:, Ip2, Ip1,2)=&
                            &CALCULATE_FUNC_BY_TABLE_ONLY_SIN_IND2(II(:,Ip2, Ip1),TBL FT(2),a(:,Ip2,Ip1))
                    ENDDO
                ENDDO

                F0(:,1)=F(:,1,1,1)+F(:,2,2,1)-F(:,1,2,1)-F(:,2,1,1)
                F0(:,2)=F(:,1,1,2)+F(:,2,2,2)-F(:,1,2,2)-F(:,2,1,2)

                S(1)=S(1)+SUM(F0(:,1)*W(:,It))
                S(2)=S(2)+SUM(F0(:,2)*W(:,It))
            ENDDO
            RES=S
#ifdef corr            
            IF (MAX(theta_s(2), theta_tmp(2))<HIGH_LATTITUDES) THEN
                RES(1)=RES(1)+FT(1)%CORR_MULT*&
                    INTEGRATE_THETA_THETA_POLAR(&
                    theta_s(1),  theta_s(2),&
                    theta_tmp(1), theta_tmp(2), ALPHA(1,1),ALPHA(2,1))
                RES(1)=RES(1)-FT(1)%CORR_MULT*&
                    INTEGRATE_THETA_THETA_POLAR(&
                    theta_s(1),  theta_s(2),&
                    theta_tmp(1), theta_tmp(2), ALPHA(1,2),ALPHA(2,2))
            ELSE
                RES(1)=RES(1)+FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_LIN(&
                    theta_s(1),  theta_s(2),&
                    theta_tmp(1), theta_tmp(2), ALPHA(1,1),ALPHA(2,1))
                RES(1)=RES(1)-FT(1)%CORR_MULT*&
                    INTEGRATE_LOG_CORR_LIN(&
                    theta_s(1),  theta_s(2),&
                    theta_tmp(1), theta_tmp(2), ALPHA(1,2),ALPHA(2,2))
            ENDIF
#undef corr
#endif
        ENDFUNCTION
        FUNCTION INTEGRATE_ALONG_THETA_THETA_DERIV_NC3(FT,TABLE,phi_s,phi_r, theta_s,&
                theta_r, Ktheta) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP),INTENT(IN)::phi_s, phi_r, theta_s(2), theta_r(2)
            INTEGER,INTENT(IN)::Ktheta
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::ThetaNr(Ktheta,Ktheta), ThetaNs(Ktheta,Ktheta), W(Ktheta,Ktheta)
            REAL(DP)::a(Ktheta), c(Ktheta)
            COMPLEX(DP)::F(Ktheta, SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: Itheta_s, II(Ktheta)
            INTEGER :: K, It
            REAL(DP)::theta_tmp(2),ALPHA
            RES=C_ZERO
            S=C_ZERO

            ALPHA=SIN (ABS(phi_s-phi_r)/R_TWO)

            IF ( ALL(theta_r==theta_s) ) THEN  
                CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2),&
                    ThetaNs, ThetaNr, W)
                theta_tmp=theta_s
            ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2), theta_r(1),&
                    theta_r(2), ThetaNs, ThetaNr, W)
                theta_tmp=theta_r
            ENDIF

            IF (MAX(theta_s(2), theta_tmp(2))>=HIGH_LATTITUDES) THEN
                ALPHA=-R_ONE
            ENDIF
            !#define corr
            DO It=1, Ktheta
                a=GET_ANGLE_SIN_HALF( ThetaNr(:,It), ThetaNs(:,It), phi_s, phi_r )
                c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(ThetaNr(:,It),ThetaNs(:,It),&
                    phi_r,phi_s)/a/R_TWO*COS(ThetaNs(:,It))*SIN(ThetaNr(:,It))
                II=GET_INTERVAL_INDEX(a, TABLE)
                F(:,1)=&
                    &CALCULATE_DERIV_BY_TABLE(II, TBL FT(1),a)
                F(:,1)=F(:,1)*c
#ifdef corr
                F(:,1)=F(:,1)+FT(1)%CORR_MULT*&
                    &THETA_THETA_POLAR_CORR_DERIV(ThetaNs(:,It), ThetaNr(:,It),ALPHA)
#endif                  
                F(:,2)=&
                    &CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND(II,FT(2),a)
                F(:,2)=F(:,2)*c


                S(1)=S(1)+SUM(F(:,1)*W(:,It))
                S(2)=S(2)+SUM(F(:,2)*W(:,It))
            ENDDO
            RES=S
#ifdef corr            
            RES(1)=RES(1)-FT(1)%CORR_MULT*&
                INTEGRATE_THETA_THETA_POLAR_DERIV(&
                theta_s(1),  theta_s(2),&
                theta_tmp(1), theta_tmp(2), ALPHA)
#endif
        ENDFUNCTION

        FUNCTION INTEGRATE_ALONG_THETA_THETA_DERIV_NOT_MATCH(FT,TABLE,sin_delta_phi, theta_s,&
                theta_r, Ktheta, WN_theta, TrigMult, I_der_F1, I_der_F2,  I_src, I_recv) RESULT(RES)
            TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
            TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
            REAL(DP),INTENT(IN)::sin_delta_phi, theta_s(2), theta_r(2)
            INTEGER,INTENT(IN)::Ktheta
            TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
            REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
            INTEGER,INTENT(IN):: I_der_F1, I_der_F2
            INTEGER,INTENT(IN):: I_src, I_recv
            COMPLEX(DP)::RES(SIZE(FT))
            REAL(DP)::ThetaNr(Ktheta,Ktheta), ThetaNs(Ktheta,Ktheta), W(Ktheta,Ktheta)
            REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
            REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
            REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
            REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
            REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
            REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
            REAL(DP)::a(Ktheta), c(Ktheta,2)
            REAL(DP)::der_corr(Ktheta,2)
            COMPLEX(DP)::F(Ktheta, SIZE(FT))
            COMPLEX(DP) ::S(SIZE(FT))
            INTEGER :: Itheta_s, II(Ktheta)
            INTEGER :: K, It
            REAL(DP)::theta_tmp(2),ALPHA
            REAL(DP) ::time1
            RES=C_ZERO
            S=C_ZERO
#ifdef corr
            ALPHA=ABS(sin_delta_phi)
#endif

            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2), theta_r(1),&
                theta_r(2), ThetaNs, ThetaNr, W)
            theta_tmp=theta_r
            DO It=1, WN_theta%Ng_s
                W(:,It)=WN_theta%Ws(:,I_src)*WN_theta%Ws(It,I_recv)
                Q_Sin_Theta_s(:,It)=WN_theta%Q_Sin_Theta_s(:,I_src)
                Q_Sin_Theta_r(It,:)=WN_theta%Q_Sin_Theta_s(:,I_recv)
                Q_Cos_Theta_s(:,It)=WN_theta%Q_Cos_Theta_s(:,I_src)
                Q_Cos_Theta_r(It,:)=WN_theta%Q_Cos_Theta_s(:,I_recv)
            ENDDO
            Q_delta_sin2=WN_theta%Q_delta_sin2(:,:,I_src, I_recv)
            Q_delta_sin=WN_theta%Q_delta_sin(:,:,I_src, I_recv)
#ifdef corr
        IF (MAX(theta_s(2), theta_tmp(2))>=HIGH_LATTITUDES) THEN
            ALPHA=-R_ONE
        ENDIF
#endif
        DO It=1, Ktheta

            a= Q_delta_sin2(:,It)+&
                Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi**2

            a=SQRT(a)

            der_corr(:,1)=Q_delta_sin(:,It)/R_TWO+&
                Q_Cos_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi**2

            der_corr(:,2)=-Q_delta_sin(:,It)/R_TWO+&
                Q_Sin_Theta_r(:,It)*Q_Cos_Theta_s(:,It)*&
                sin_delta_phi**2


            c(:,1)=der_corr(:,I_der_F1)*TrigMult(:,It,1)/a/R_TWO
            c(:,2)=der_corr(:,I_der_F2)*TrigMult(:,It,2)/a/R_TWO


            II=GET_INTERVAL_INDEX(a, TABLE)
            min_x(6)=MIN(min_x(6),MINVAL(a))
            F(:,1)=&
                &CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND2(II, TBL FT(1),a)
            F(:,1)=F(:,1)+FT(1)%CORR_MULT*GPP_SINGULARITY_DERIV(a)

#ifdef corr
            F(:,1)=F(:,1)+FT(1)%CORR_MULT*&
                &THETA_THETA_POLAR_CORR_DERIV(ThetaNs(:,It), ThetaNr(:,It),ALPHA)
#endif                  
            F(:,1)=F(:,1)*c(:,1)

            F(:,2)=&
                &CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND2(II, TBL  FT(2),a)
            F(:,2)=F(:,2)*c(:,2)


            S(1)=S(1)+SUM(F(:,1)*W(:,It))
            S(2)=S(2)+SUM(F(:,2)*W(:,It))
        ENDDO
        RES=S
#ifdef corr            
        RES(1)=RES(1)-FT(1)%CORR_MULT*&
            INTEGRATE_THETA_THETA_POLAR_DERIV(&
            theta_s(1),  theta_s(2),&
            theta_tmp(1), theta_tmp(2), ALPHA)
#endif
    ENDFUNCTION

    FUNCTION INTEGRATE_ALONG_THETA_THETA_DERIV_MATCH_THETA(FT,TABLE,sin_delta_phi, theta_s,&
            theta_r, Ktheta, WN_theta, TrigMult, I_der_F1, I_der_F2, I_src, I_recv) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi, theta_s(2), theta_r(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_der_F1, I_der_F2
        INTEGER,INTENT(IN):: I_src, I_recv
        COMPLEX(DP)::RES(SIZE(FT))
        REAL(DP)::ThetaNr(Ktheta,Ktheta), ThetaNs(Ktheta,Ktheta), W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,2)
        REAL(DP)::der_corr(Ktheta,2)
        COMPLEX(DP)::F(Ktheta, SIZE(FT))
        COMPLEX(DP) ::S(SIZE(FT))
        INTEGER :: Itheta_s, II(Ktheta)
        INTEGER :: K, It
        REAL(DP)::theta_tmp(2),ALPHA
        REAL(DP) ::time1
        RES=C_ZERO
        S=C_ZERO

        ALPHA=ABS(sin_delta_phi)

        CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2),&
            ThetaNs, ThetaNr, W)
        theta_tmp=theta_s
        W=WN_theta%W_match(:,:,I_src)
        Q_delta_sin2=WN_theta%M_delta_sin2(:,:,I_src)
        Q_delta_sin=WN_theta%M_delta_sin(:,:,I_src)
        Q_Sin_Theta_s=WN_theta%M_Sin_Theta_s(:,:,I_src)
        Q_Sin_Theta_r=WN_theta%M_Sin_Theta_r(:,:,I_src)
        Q_Cos_Theta_s=WN_theta%M_Cos_Theta_s(:,:,I_src)
        Q_Cos_Theta_r=WN_theta%M_Cos_Theta_r(:,:,I_src)
#ifdef corr
        IF (MAX(theta_s(2), theta_tmp(2))>=HIGH_LATTITUDES) THEN
            ALPHA=-R_ONE
        ENDIF
#endif
        DO It=1, Ktheta

            a= Q_delta_sin2(:,It)+&
                Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi**2

            a=SQRT(a)

            der_corr(:,1)=Q_delta_sin(:,It)/R_TWO+&
                Q_Cos_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi**2

            der_corr(:,2)=-Q_delta_sin(:,It)/R_TWO+&
                Q_Sin_Theta_r(:,It)*Q_Cos_Theta_s(:,It)*&
                sin_delta_phi**2


            c(:,1)=der_corr(:,I_der_F1)*TrigMult(:,It,1)/a/R_TWO
            c(:,2)=der_corr(:,I_der_F2)*TrigMult(:,It,2)/a/R_TWO

            II=GET_INTERVAL_INDEX(a, TABLE)
            min_x(6)=MIN(min_x(6),MINVAL(a))
            F(:,1)=&
                &CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND2(II, TBL FT(1),a)
            F(:,1)=F(:,1)+FT(1)%CORR_MULT*GPP_SINGULARITY_DERIV(a)

#ifdef corr
            F(:,1)=F(:,1)+FT(1)%CORR_MULT*&
                &THETA_THETA_POLAR_CORR_DERIV(ThetaNs(:,It), ThetaNr(:,It),ALPHA)
#endif                  
            F(:,1)=F(:,1)*c(:,1)

            F(:,2)=&
                &CALCULATE_DERIV_BY_TABLE_ONLY_SIN_IND2(II, TBL  FT(2),a)
            F(:,2)=F(:,2)*c(:,2)


            S(1)=S(1)+SUM(F(:,1)*W(:,It))
            S(2)=S(2)+SUM(F(:,2)*W(:,It))
        ENDDO
        RES=S
#ifdef corr            
        RES(1)=RES(1)-FT(1)%CORR_MULT*&
            INTEGRATE_THETA_THETA_POLAR_DERIV(&
            theta_s(1),  theta_s(2),&
            theta_tmp(1), theta_tmp(2), ALPHA)
#endif
    ENDFUNCTION
        PURE FUNCTION INT_LOG_SINGL_MATCH(d) RESULT(RES)
            REAL(DP), INTENT(IN)::d
            REAL(DP)::RES
            RES=d**2*(R_TWO*LOG(d)-3.0_DP)!/R_TWO
        ENDFUNCTION

        PURE FUNCTION INT_LOG_SINGL_NEXT(x1,x2,x3) RESULT(RES)
            REAL(DP), INTENT(IN)::x1, x2, x3
            REAL(DP) :: RES
            RES=((x3-x1)**2*LOG(x3-x1)-(x3-x2)**2*LOG(x3-x2)+3.0_DP*(x1-x2)*x3&
                -LOG(x2-x1)*x1**2+x2*(2.0_DP*LOG(x2-x1)-3.0_DP)*x1&
                -x2**2*LOG(x2-x1)+3.0_DP*x2**2)!/R_TWO
        ENDFUNCTION

        SUBROUTINE PREPARE_MAPPER(GRID,MAPPER, g_cos, min_cos0, min_cos1, max_sin, b_shift,  counts, dist) 
            TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
            INTEGER,INTENT(OUT)  :: MAPPER(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
            REAL(DP),INTENT(OUT) :: g_cos, min_cos0, min_cos1, max_sin, b_shift
            INTEGER,INTENT(OUT) :: counts(3)
            REAL(DP),OPTIONAL,INTENT(OUT) :: dist(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
            INTEGER  :: Iphi,Itheta_r,Itheta_s
            REAL(DP) :: M(2), Q(2), M0, M1
            REAL(DP) :: D_change, D_max, D, D0
            REAL(DP) :: DISTANCES(2,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
            REAL(DP) ::e, lg, b, Y_max
            INTEGER :: I1,I2,J1,J2
            INTEGER :: N1, N2
            LOGICAL :: GOOD_G
            INTEGER :: II
            REAL(DP), PARAMETER :: INC_STEP=0.02734375_DP
            REAL(DP) ::dmin
            GOOD_G=.FALSE.
            dmin=MIN(GRID%dphi,MINVAL(GRID%Dtheta))
            D_change=R_ZERO
            D0=R_TWO
            DO Iphi=0,GRID%Nphi-1
                DO Itheta_r=1,GRID%Ntheta
                    DO Itheta_s=1,GRID%Ntheta
                        M=MINMAX_COS(GRID,Iphi,Itheta_r,Itheta_s)
                        DISTANCES(:,Itheta_s,Itheta_r,Iphi+1)=M
                        IF (M(1)>=Y_CHANGE .AND. M(2) <=Y_CHANGE)&
                            & D_change=MAX(D_change,M(1)-M(2))
                        IF (M(2) <=Y_CHANGE .AND. MINVAL(M)>=0 ) THEN
                            D=PRODUCT(M)+PRODUCT(SQRT(R_ONE-M**2))
                            IF (D0> D) THEN
                                D0=D
                                D_max=M(1)-M(2)
                                Y_max=M(2)
                            ENDIF
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
            e=INC_STEP
            II=0
!#ifndef use_d_max
            b=R_ZERO
            DO WHILE (.NOT. GOOD_G)
!#endif
                counts=0
                II=II+1
#ifndef use_d_max
                g_cos=CALC_COS_STEP(D_change*(R_ONE+e))
#else
                g_cos=CALC_COS_STEP2(D_max, Y_max, b)
#endif

                lg=LOG(g_cos)
                min_cos0=X_CHANGE
                min_cos1=min_cos0*(g_cos+R_ONE)/R_TWO
                M1=R_ONE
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
#ifndef use_d_max
                                I1=GET_POSITION_LOG(Q(1),min_cos0,lg)
                                I2=GET_POSITION_LOG(Q(2),min_cos0,lg)
#else
                                I1=GET_POSITION_LOG2(Q(1), min_cos0, b, g_cos ,lg)+1
                                I2=GET_POSITION_LOG2(Q(2), min_cos0, b, g_cos ,lg)+1
#endif
                                IF (I1==I2) THEN
                                    MAPPER(Itheta_s,Itheta_r,Iphi)=I1
                                    counts(2)=counts(2)+1
                                ELSEIF (ABS(I1-I2)==1 ) THEN
#ifndef use_d_max
                                    J1=GET_POSITION_LOG(Q(1),min_cos1, lg)
                                    J2=GET_POSITION_LOG(Q(2),min_cos1, lg)
#else
                                   J1=I1
                                   J2=I1

#endif
                                    IF (J1==J2) THEN 
                                        MAPPER(Itheta_s,Itheta_r,Iphi)=-J1
                                        counts(3)=counts(3)+1
                                    ELSE
#ifndef use_d_max
                                        e=e*R_TWO
                                        GO TO 42
#else
                                        PRINT*, J1, J2
                                        PRINT*, R_TWO*RAD2DEG(ASIN(Q))
                                        PRINT*, R_TWO*RAD2DEG(ASIN(min_cos1)), b, g_cos
                                        PRINT*, I1, I2 
                                        PRINT*, R_TWO*RAD2DEG(ASIN(min_cos0))
                                        STOP
#endif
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
!#ifndef use_d_max
            ENDDO
!#endif
            max_sin=SQRT((R_ONE-M1)/R_TWO)*1.001_DP
            IF (PRESENT(dist)) THEN
                DISTANCES=(R_ONE-DISTANCES)/R_TWO
                WHERE( DISTANCES>R_ZERO)
                    DISTANCES=SQRT(DISTANCES)
                ELSEWHERE
                    DISTANCES=R_ZERO
                ENDWHERE
                dist=MINVAL(DISTANCES,1)
            ENDIF
            b_shift=b
            IF (b/=R_ZERO) PRINT*, b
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

        FUNCTION GET_POSITION_LOG21(x, x0,  q, log_q) RESULT(RES)
            REAL(DP),INTENT(IN)::x, x0,  q, log_q 
            INTEGER::RES
            REAL(DP)::a
            REAL(DP) ::tmp(2)
            RES=0
            IF (x<x0) RETURN

            a=x*(q-R_ONE)/x0+R_ONE
            RES=INT((LOG(a)/log_q))
            tmp(1)=x0*(q**(RES)-R_ONE)/(q-R_ONE)
            tmp(2)=x0*(q**(RES+1)-R_ONE)/(q-R_ONE)

            IF (tmp(1)>x .OR. tmp(2) <x) THEN
                PRINT*, x
                PRINT*, tmp
                PRINT*, RES, x0,  q
                STOP
            ENDIF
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

        SUBROUTINE CREATE_INTERVALS_SIN_POW2(TABLE)
            TYPE(TABLE_STRUCTURE), INTENT(INOUT)  :: TABLE
            INTEGER::N,I
            INTEGER::N1, L
            REAL(DP)::y, mx, log_g, gs,g

            log_g=LOG_GEOM_STEP
            g=GEOM_STEP

            N1=INT((-LOG(TABLE%max_x))/log_g)
            mx=g**(-N1)
            IF (mx< TABLE%max_x) THEN
                PRINT*, TABLE%max_x, TABLE%mx, N1, "???????"
                STOP 1
            ENDIF
            TABLE%max_x_pow2=N1
            TABLE%max_x=mx
            N=INT((LOG(mx)-LOG(TABLE%min_x0))/log_g)+2
            ALLOCATE(TABLE%X(0:N))
            TABLE%Nx=N
            TABLE%X(N)=mx
            DO I=N-1,0,-1
                TABLE%X(I)=TABLE%X(I+1)/g
            ENDDO
            TABLE%min_x_pow2=N1+N
            L=((EXPONENT(HUGE(R_ONE))-N)/STEP_POW)-10
            TABLE%N_corr=L
            TABLE%x_corr=TABLE%X(0)*R_TWO**(-L)
            TABLE%min_x0=TABLE%X(1)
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
       
#ifdef ttt
        SUBROUTINE CREATE_INTERVALS_COS4(d0,X,g,max_x)
            REAL(DP), INTENT(INOUT)::d0
            REAL(DP), ALLOCATABLE,INTENT(OUT)::X(:)
            REAL(DP), INTENT(IN)::g,max_x
            INTEGER::N,I
            INTEGER::N1
            REAL(DP)::y,mx,log_g,gs
            gs=g
            log_g=LOG(g)
            N1=INT((-LOG(max_x))/log_g)
            mx=g**(-N1)
            N=INT((LOG(mx)-LOG(d0))/log_g)+2
            ALLOCATE(X(0:N))
            X(N)=mx
            DO I=N-1,0,-1
                X(I)=X(I+1)/gs
            ENDDO
            X(0)=R_ZERO
            d0=X(1)
            X=R_TWO*X**2
        ENDSUBROUTINE
#else
        SUBROUTINE CREATE_INTERVALS_COS4(d0,X,g,max_x)
            REAL(DP), INTENT(INOUT)::d0
            REAL(DP), ALLOCATABLE,INTENT(OUT)::X(:)
            REAL(DP), INTENT(IN)::g,max_x
            INTEGER::N,I
            INTEGER::N1
            REAL(DP)::y,mx,log_g,gs
            N=CEILING(max_x/d0)
            ALLOCATE(X(0:N))
            X(0)=0
            DO I=1,N
                X(I)=X(I-1)+d0
            ENDDO
            X=R_TWO*X**2
        ENDSUBROUTINE
#endif
        SUBROUTINE CREATE_INTERVALS_COS3(d0,g,max_x,X)
            REAL(DP),INTENT(INOUT)::d0
            REAL(DP),INTENT(IN)::g,max_x
            REAL(DP),ALLOCATABLE,INTENT(OUT)::X(:)
            INTEGER::N
            CALL CREATE_INTERVALS_SIN(d0,X,g,max_x)
            N=UBOUND(X,1)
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

            CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(X0, Y0, SIN(X0), R_ZERO, dphi,&
                R_ZERO, dtheta, Ns/2, Ns/2, X, Y, W)
            gammas=GET_ANGLE_SIN_HALF(X0, X, Y0, Y)
            RES=MIN(MINVAL(gammas),s/100.0_DP)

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
