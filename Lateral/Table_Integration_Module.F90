
!File=Lateral/Table_Integration_Module.F90
!Author=kruglyakovms
!Created=Fri 14 Jun 2019 05:48:46 PM CEST
!Last Modified=Fri 14 Jun 2019 05:48:46 PM CEST
MODULE  TABLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE EXPAND_GREEN_SCALARS_MODULE 
    USE GAUSS_INTEGRATION_MODULE
    IMPLICIT NONE
    PRIVATE


    REAL(DP),PARAMETER::GEOM_STEP=SQRT(SQRT(SQRT(SQRT(1.090507732665258e0_DP))))
!    REAL(DP),PARAMETER::GEOM_STEP=SQRT(SQRT(1.090507732665258e0_DP))
!    REAL(DP),PARAMETER::GEOM_STEP=1.090507732665258e0_DP

    REAL(DP),PARAMETER::LOG_GEOM_STEP=LOG(GEOM_STEP)
    REAL(DP),PARAMETER::LIN_STEP_DEG=10.0_DP
    REAL(DP),PARAMETER::LIN_STEP=LIN_STEP_DEG/180.0_DP*PI
    REAL(DP),PARAMETER::X_CHANGE=0.5_DP
    REAL(DP),PARAMETER::gamma_change=R_TWO*ASIN(X_CHANGE)

    INTEGER::K_series=0

    INTEGER:: K_hl=0
    

    INTERFACE INTEGRATE_BY_TABLE_G_PP
        MODULE PROCEDURE INTEGRATE_BY_TABLE_G_PP_1
        MODULE PROCEDURE INTEGRATE_BY_TABLE_G_PP_2
    ENDINTERFACE

    INTERFACE INTEGRATE_BY_TABLE_G_TT
        MODULE PROCEDURE INTEGRATE_BY_TABLE_G_TT_1
    ENDINTERFACE



    TYPE TABLE_FUNC
        REAL(DP)::d0=-R_ONE
        INTEGER::N=-1
        INTEGER::M=-1
        COMPLEX(DP)::CORR_MULT=C_ZERO
        REAL(DP),ALLOCATABLE::X(:)
        REAL(DP),ALLOCATABLE::Y(:)
        COMPLEX(DP),ALLOCATABLE::F_sin(:,:)
        COMPLEX(DP),ALLOCATABLE::F_cos(:,:)
    ENDTYPE

    TYPE TABLE_FUNC2
        REAL(DP)::d0=-R_ONE
        INTEGER::Nsin=-1
        INTEGER::Ncos=-1
        INTEGER::Msin=-1
        INTEGER::Mcos=-1
        COMPLEX(DP)::CORR_MULT=C_ZERO
        REAL(DP),ALLOCATABLE::X(:)
        REAL(DP),ALLOCATABLE::Y(:)
        COMPLEX(DP),ALLOCATABLE::F_sin(:,:)
        COMPLEX(DP),ALLOCATABLE::F_cos(:,:)
    ENDTYPE

    TYPE NODES_WEIGHTS_PHI_TYPE
        INTEGER::N1=-1,N2=-1
        INTEGER::Ng_r,Ng_s
        REAL(DP),ALLOCATABLE::delta_sin2(:,:,:) !Ng_s,Ng_r,N1:N2
        REAL(DP),ALLOCATABLE::delta_sin(:,:,:) !Ng_s,Ng_r,N1:N2
        REAL(DP),ALLOCATABLE::Ws(:) !Ng_s
        REAL(DP),ALLOCATABLE::Wr(:) !Ng_r
    ENDTYPE
    
    TYPE NODES_WEIGHTS_THETA_TYPE
        INTEGER::Ns1=-1,Ns2=-1
        INTEGER::Nr1=-1,Nr2=-1
        INTEGER::Ng_r,Ng_s
        REAL(DP),ALLOCATABLE::delta_sin(:,:,:,:) !Ng_s,Ng_r,Ns1:Ns2,Nr1:Nr2
        REAL(DP),ALLOCATABLE::delta_sin2(:,:,:,:) !Ng_s,Ng_r,Ns1:Ns2,Nr1:Nr2
        REAL(DP),ALLOCATABLE::Sin_Theta_s(:,:) !Ng_s,Ns1:Ns2
        REAL(DP),ALLOCATABLE::Cos_Theta_s(:,:) !Ng_s,Ns1:Ns2
        REAL(DP),ALLOCATABLE::Sin_Theta_r(:,:) !Ng_r,Nr1:Nr2
        REAL(DP),ALLOCATABLE::Cos_Theta_r(:,:) !Ng_r,Nr1:Nr2
        REAL(DP),ALLOCATABLE::Wr(:,:)
        REAL(DP),ALLOCATABLE::Ws(:,:)
    ENDTYPE


    TYPE GRID_TRIGONOMETRY
        INTEGER::Nphi=-1
        INTEGER::Ntheta=-1
        INTEGER::Pphi=-1,Ptheta=-1
        REAL(DP)::dphi=-1
        REAL(DP),ALLOCATABLE::thetas(:)
        REAL(DP),ALLOCATABLE::SinPhi(:,:) !Nphi,Pphi
        REAL(DP),ALLOCATABLE::CosPhi(:,:) !Nphi,Pphi
        REAL(DP),ALLOCATABLE::SinTheta(:,:) !Ntheta,Ptheta
        REAL(DP),ALLOCATABLE::CosTheta(:,:) !Ntheta,Ptheta
    ENDTYPE

    PUBLIC:: TABLE_FUNC,CREATE_TABLE,FILL_TABLE
    PUBLIC::NODES_WEIGHTS_PHI_TYPE, NODES_WEIGHTS_THETA_TYPE
    PUBLIC:: INTEGRATE_BY_TABLE_G_PP
    PUBLIC:: INTEGRATE_BY_TABLE_G_TT
    PUBLIC:: CALCULATE_BY_TABLE
    PUBLIC:: CALCULATE_BY_TABLE_DERIVATIVE

    PUBLIC PREPARE_PHI_WEIGHTS_NODES, PREPARE_THETA_WEIGHTS_NODES

    PUBLIC::GEOM_STEP

    PUBlIC:: GRID_TRIGONOMETRY
    PUBLIC:: LOAD_GRID_TRIGONOMETRY
    PUBLIC:: MINMAX_COS, CALC_MAX_INTERVAL

    PUBLIC::K_hl, K_series
CONTAINS

    FUNCTION LOAD_GRID_TRIGONOMETRY(dphi,thetas,Nphi,Pphi,Ptheta) RESULT(RES)
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::thetas(0:)
        INTEGER,INTENT(IN)::Nphi,Pphi,Ptheta
        TYPE(GRID_TRIGONOMETRY)::RES
        INTEGER::N,I,J
        N=SIZE(thetas)-1
        RES%Nphi=Nphi
        RES%Ntheta=N
        RES%Pphi=Pphi
        RES%Ptheta=Ptheta
        RES%dphi=dphi
        ALLOCATE(RES%thetas(0:N))
        RES%thetas=thetas
        ALLOCATE(RES%SinPhi(0:Nphi,Pphi))
        ALLOCATE(RES%CosPhi(0:Nphi,Pphi))
        ALLOCATE(RES%SinTheta(0:N,Ptheta))
        ALLOCATE(RES%CosTheta(0:N,Ptheta))
        DO I=0,Nphi
            RES%SinPhi(I,1)=SIN(dphi*I)
            RES%CosPhi(I,1)=COS(dphi*I)
        ENDDO
        RES%SinTheta(:,1)=SIN(thetas)
        RES%CosTheta(:,1)=COS(thetas)
        DO J=2,Pphi
            RES%SinPhi(:,J)=RES%SinPhi(:,J-1)*RES%SinPhi(:,1)
            RES%CosPhi(:,J)=RES%CosPhi(:,J-1)*RES%CosPhi(:,1)
        ENDDO
        DO J=2,Ptheta
            RES%SinTheta(:,J)=RES%SinTheta(:,J-1)*RES%SinTheta(:,1)
            RES%CosTheta(:,J)=RES%CosTheta(:,J-1)*RES%CosTheta(:,1)
        ENDDO
    ENDFUNCTION

    FUNCTION CALC_MAX_INTERVAL(GRID) RESULT(RES)
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        REAL(DP)::RES
        INTEGER::Iphi,Itheta_r,Itheta_s
        REAL(DP)::M(2)
        REAL(DP)::D
        D=R_ZERO
        DO Iphi=0,GRID%Nphi-1
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1,GRID%Ntheta
                    M=MINMAX_COS(GRID,Iphi,Itheta_r,Itheta_s)
                    D=MAX(D,ABS(M(1)-M(2)))
                ENDDO
            ENDDO
        ENDDO
        RES=D
    ENDFUNCTION


    FUNCTION MINMAX_COS(GRID,Iphi,Itheta_r,Itheta_s) RESULT(RES)
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        INTEGER,INTENT(IN)::Iphi,Itheta_r,Itheta_s
        REAL(DP)::RES(2)
        REAL(DP)::TMP(0:1,0:1)
        INTEGER::Is,Ir,I
        I=MAX(0,Iphi-1)
        DO Ir=0,1
            DO Is=0,1
                TMP(Is,Ir)=GRID%CosTheta(Itheta_r-Ir,1)*GRID%CosTheta(Itheta_s-Is,1)+&
                        GRID%SinTheta(Itheta_r-Ir,1)*GRID%SinTheta(Itheta_s-Is,1)*&
                        GRID%CosPhi(I,1)

            ENDDO
        ENDDO
        RES(1)=MAXVAL(TMP)
        DO Ir=0,1
            DO Is=0,1
                TMP(Is,Ir)=GRID%CosTheta(Itheta_r-Ir,1)*GRID%CosTheta(Itheta_s-Is,1)+&
                        GRID%SinTheta(Itheta_r-Ir,1)*GRID%SinTheta(Itheta_s-Is,1)*&
                        GRID%CosPhi(Iphi+1,1)
            ENDDO
        ENDDO
        RES(2)=MINVAL(TMP)
    ENDFUNCTION


    FUNCTION CREATE_TABLE(s,M,N,dtheta,dphi) RESULT(RES)
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::M,N
        REAL(DP)::dtheta,dphi
        TYPE(TABLE_FUNC)::RES
        REAL(DP)::d
        d=GET_TABLE_X1(s,N,dtheta,dphi)
        CALL CREATE_INTERVALS(d,RES%X)
        RES%d0=RES%X(1)
        RES%N=SIZE(RES%X)-1
        ALLOCATE(RES%Y(0:RES%N))
        RES%Y=R_ONE-R_TWO*RES%X(RES%N:0:-1)**2
        RES%M=M
        ALLOCATE(RES%F_sin(0:M,0:RES%N-1))
        ALLOCATE(RES%F_cos(0:M,0:RES%N-1))
        RES%F_sin=R_ZERO
        RES%F_cos=R_ZERO
    ENDFUNCTION


    SUBROUTINE CREATE_INTERVALS(d0,X,max_x)
        REAL(DP),INTENT(IN)::d0
        REAL(DP),ALLOCATABLE,INTENT(OUT)::X(:)
        REAL(DP),OPTIONAL,INTENT(IN)::max_x
        INTEGER::N,I
        REAL(DP)::y,mx
        mx=R_ONE
        IF (PRESENT(max_x)) mx=max_x
        N=INT((LOG(mx)-LOG(d0))/LOG_GEOM_STEP)+2
        ALLOCATE(X(0:N))
        X(0)=R_ZERO
        X(N)=mx
        DO I=N-1,1,-1
            X(I)=X(I+1)/GEOM_STEP
        ENDDO
    ENDSUBROUTINE


    FUNCTION GET_TABLE_X1(s,N,dtheta,dphi) RESULT(RES)
        REAL(DP),INTENT(IN)::s,dtheta,dphi
        INTEGER,INTENT(IN)::N
        REAL(DP)::RES
        REAL(DP)::X(N,N),W(N,N),Y(N,N)
        REAL(DP)::gammas(N,N)
        CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(dtheta/R_TWO,dphi/R_TWO,SIN(dtheta/R_TWO),R_ZERO,dtheta,&
                R_ZERO,dtheta,N/2,N/2,Y,X,W)
        gammas=GET_ANGLE_SIN_HALF(dtheta/R_TWO,Y,dphi/R_TWO,X)
        RES=MIN(MINVAL(gammas)/R_TWO,s/100.0_DP)

    ENDFUNCTION

    FUNCTION CREATE_TABLE2(s,M,N,dtheta,dphi) RESULT(RES)
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::M,N
        REAL(DP)::dtheta,dphi
        TYPE(TABLE_FUNC2)::RES
        REAL(DP)::d,gamma0
        INTEGER::I
        d=GET_TABLE_X1(s,N,dtheta,dphi)
        CALL CREATE_INTERVALS(d,RES%X,X_CHANGE)
        RES%d0=RES%X(1)
        RES%Nsin=SIZE(RES%X)-1
        RES%Msin=M
        RES%Mcos=M
        ALLOCATE(RES%F_sin(0:M,0:RES%Nsin-1))
        RES%Ncos=INT((X_CHANGE+R_ONE)/LIN_STEP)+1
        ALLOCATE(RES%Y(0:RES%Ncos))
        DO I=0,RES%Ncos
            RES%Y(I)=X_CHANGE+I*LIN_STEP
        ENDDO
        RES%Y(RES%Ncos)=R_ONE
        ALLOCATE(RES%F_cos(0:M,0:RES%Ncos-1))
        RES%F_sin=R_ZERO
        RES%F_cos=R_ZERO
    ENDFUNCTION


    ELEMENTAL FUNCTION GET_POSITION(x,d0) RESULT(RES)
        REAL(DP),INTENT(IN)::x,d0
        INTEGER::RES
        RES=0
        IF (x<d0) RETURN
        RES=INT(-(LOG(d0/x))/LOG_GEOM_STEP)+1
    ENDFUNCTION

    ELEMENTAL FUNCTION GET_POSITION_LIN(x,d0) RESULT(RES)
        REAL(DP),INTENT(IN)::x,d0
        INTEGER::RES
        REAL(DP)::y
        RES=-1
        IF (x<X_CHANGE) RETURN
        y=ACOS(x)
        RES=INT( (y-gamma_change)/LIN_STEP)+1
    ENDFUNCTION

#define use_monom

    SUBROUTINE FILL_TABLE(FC,FT,A)
        USE SPLINE_MODULE
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(TABLE_FUNC),INTENT(INOUT)::FT
        COMPLEX(DP),OPTIONAL,INTENT(IN)::A
        REAL(DP)::W(SIZE(FC),0:3)
        COMPLEX(DP)::S(0:3)
        INTEGER::I,J,N,M,NF,I1
        INTEGER::I_sin,I_cos
        N=FT%N
        NF=SIZE(FC)
        I_sin=-1
        I_cos=-1
        IF (PRESENT(A)) FT%CORR_MULT=A
        DO I=0,N-1
            IF ( (I==0) .OR. FT%X(I)>=X_CHANGE*GEOM_STEP ) THEN
                W=CALCULATE_MOMENTS_COEFFS(FT%X(I),FT%X(I+1),NF,3)
                M=3
            ELSE
                W(:,0:1)=CALCULATE_MOMENTS_COEFFS(FT%X(I),FT%X(I+1),NF,1)
                M=1
            ENDIF
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            FT%F_sin(0:M,I)=MOMENTS_TO_LEG_COEFFS(S(0:M),FT%X(I),FT%X(I+1))
            I_sin=I
            IF (FT%X(I)>=X_CHANGE*GEOM_STEP) EXIT
        ENDDO

        CALL FIT_BY_LEG_BASED_SPLINE(FT%X(0:I_sin+1),I_sin+1,FT%F_sin(:,0:I_sin))

#ifdef use_monom
        DO I=0,I_sin
            FT%F_sin(:,I)=POL_LEG3_TO_POL_MONOM(FT%F_sin(:,I),FT%X(I),FT%X(I+1))
        ENDDO
#endif
        DO I=0,N-1
            I1=N-I
            IF ( I==0 .OR. FT%X(I1-1)<X_CHANGE/GEOM_STEP) THEN
                W=PROCESS_LEG_POLS_TYPE1(FT%Y(I),FT%Y(I+1),NF,3)
                M=3
            ELSE
                W(:,0:1)=PROCESS_LEG_POLS_TYPE1(FT%Y(I),FT%Y(I+1),NF,1)
                M=1
            ENDIF
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            FT%F_cos(0:M,I)=S(0:M)
            I_cos=I
            IF (FT%X(I1-1)<X_CHANGE/GEOM_STEP) EXIT
        ENDDO
        CALL FIT_BY_LEG_BASED_SPLINE(FT%Y(0:I_cos+1),I_cos+1,FT%F_cos(:,0:I_cos))
#ifdef use_monom
        DO I=0,I_cos
            FT%F_cos(:,I)=POL_LEG3_TO_POL_MONOM(FT%F_cos(:,I),FT%Y(I),FT%Y(I+1))
        ENDDO
#endif
    ENDSUBROUTINE

    SUBROUTINE FILL_TABLE2(FC,FT,A,CORR_FUNC)
        USE SPLINE_MODULE
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(TABLE_FUNC2),INTENT(INOUT)::FT
        COMPLEX(DP),OPTIONAL,INTENT(IN)::A
        PROCEDURE(ASSYMP_MOMENTS),POINTER,INTENT(IN),OPTIONAL::CORR_FUNC
        REAL(DP)::W(SIZE(FC),0:3)
        COMPLEX(DP)::S(0:3)
        INTEGER::I,J,N,M,NF,I1
        INTEGER::I_sin,I_cos
        N=FT%Nsin
        NF=SIZE(FC)
        I_sin=-1
        I_cos=-1
        IF (PRESENT(A)) FT%CORR_MULT=A
        DO I=0,N-1
            IF ( (I==0) .OR. FT%X(I)>=X_CHANGE*GEOM_STEP ) THEN
                W=CALCULATE_MOMENTS_COEFFS(FT%X(I),FT%X(I+1),NF,3)
                M=3
            ELSE
                W(:,0:1)=CALCULATE_MOMENTS_COEFFS(FT%X(I),FT%X(I+1),NF,1)
                M=1
            ENDIF
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            FT%F_sin(0:M,I)=MOMENTS_TO_LEG_COEFFS(S(0:M),FT%X(I),FT%X(I+1))
            I_sin=I
            IF (FT%X(I)>=X_CHANGE*GEOM_STEP) EXIT
        ENDDO

        CALL FIT_BY_LEG_BASED_SPLINE(FT%X(0:I_sin+1),I_sin+1,FT%F_sin(:,0:I_sin))

#ifdef use_monom
        DO I=0,I_sin
            FT%F_sin(:,I)=POL_LEG3_TO_POL_MONOM(FT%F_sin(:,I),FT%X(I),FT%X(I+1))
        ENDDO
#endif
        DO I=0,N-1
            I1=N-I
            IF ( I==0 .OR. FT%X(I1-1)<X_CHANGE/GEOM_STEP) THEN
                W=PROCESS_LEG_POLS_TYPE1(FT%Y(I),FT%Y(I+1),NF,3)
                M=3
            ELSE
                W(:,0:1)=PROCESS_LEG_POLS_TYPE1(FT%Y(I),FT%Y(I+1),NF,1)
                M=1
            ENDIF
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            FT%F_cos(0:M,I)=S(0:M)
            I_cos=I
            IF (FT%X(I1-1)<X_CHANGE/GEOM_STEP) EXIT
        ENDDO
        CALL FIT_BY_LEG_BASED_SPLINE(FT%Y(0:I_cos+1),I_cos+1,FT%F_cos(:,0:I_cos))
#ifdef use_monom
        DO I=0,I_cos
            FT%F_cos(:,I)=POL_LEG3_TO_POL_MONOM(FT%F_cos(:,I),FT%Y(I),FT%Y(I+1))
        ENDDO
#endif
    ENDSUBROUTINE




    ELEMENTAL FUNCTION CALCULATE_BY_TABLE(FT,x) RESULT(RES)
        TYPE(TABLE_FUNC),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER::I,J
        REAL(DP)::y,y1,y2
        I=GET_POSITION(x,FT%d0)

        IF (X<X_CHANGE) THEN
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_sin(:,I),x,FT%X(I),FT%X(I+1))
        ELSE
            y=R_ONE-R_TWO*x**2
            J=FT%N-I-1
            y1=FT%Y(J)
            y2=FT%Y(J+1)
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_cos(:,J),y,y1,y2)
        ENDIF
    ENDFUNCTION

    ELEMENTAL FUNCTION CALCULATE_BY_TABLE_DERIVATIVE(FT,x) RESULT(RES)
        TYPE(TABLE_FUNC),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER::I,J
        REAL(DP)::y,y1,y2
        I=GET_POSITION(x,FT%d0)

        IF (X<X_CHANGE) THEN
#ifndef use_monom
           RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_sin(:,I),x,FT%X(I),FT%X(I+1))!/x/(-4.0_DP)
#else
            RES=HORNER_DERIVATIVE(FT%F_sin(:,I),x)
#endif
        ELSE
            y=R_ONE-R_TWO*x**2
            J=FT%N-I!-1
#ifndef use_monom
            y1=FT%Y(J)
            y2=FT%Y(J+1)
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos(:,J),y,y1,y2)*x*(-4.0_DP)
#else
            RES=HORNER_DERIVATIVE(FT%F_cos(:,J),y)*x*(-4.0_DP)
#endif
        ENDIF
    ENDFUNCTION


    FUNCTION PREPARE_PHI_WEIGHTS_NODES(dphi,N1,N2,Ng_s,Ng_r) RESULT(RES)
        REAL(DP),INTENT(IN)::dphi
        INTEGER,INTENT(IN)::N1,N2,Ng_s,Ng_r
        TYPE (NODES_WEIGHTS_PHI_TYPE)::RES
        REAL(DP)::Phi_s(Ng_s),Phi_r(Ng_r),d1,d2
        INTEGER::I,Is,Ir
        RES%N1=N1
        RES%N2=N2
        RES%Ng_r=Ng_r
        RES%Ng_s=Ng_s
        ALLOCATE(RES%delta_sin2(Ng_s,Ng_r,N1:N2))
        ALLOCATE(RES%delta_sin(Ng_s,Ng_r,N1:N2))
        ALLOCATE(RES%Ws(Ng_s),RES%Wr(Ng_r))
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi,Phi_s,RES%Ws)
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi,Phi_r,RES%Wr)
        DO I=N1, N2
            DO Ir=1, Ng_r
                DO Is=1, Ng_s
                    d1=Phi_r(Ir)-(Phi_s(Is)+I*dphi)
                    d2=SIN((d1/R_TWO))**2
                    d1=SIN(d1)
                    RES%delta_sin(Is,Ir,I)=d1
                    RES%delta_sin2(Is,Ir,I)=d2
                ENDDO
            ENDDO
        ENDDO
    ENDFUNCTION

    FUNCTION PREPARE_THETA_WEIGHTS_NODES(thetas,Ns1,Ns2,Nr1,Nr2,Ng_s,Ng_r) RESULT(RES)
        REAL(DP),INTENT(IN)::thetas(0:)
        INTEGER,INTENT(IN)::Ns1,Ns2,Nr1,Nr2,Ng_s,Ng_r
        TYPE (NODES_WEIGHTS_THETA_TYPE)::RES
        REAL(DP)::Theta_s(Ng_s,Ns1:Ns2),Theta_r(Ng_r,Nr1:Nr2),d1,d2
        INTEGER::I1,I2,Is,Ir

        RES%Ns1=Ns1
        RES%Ns2=Ns2
        
        RES%Nr1=Nr1
        RES%Nr2=Nr2
        
        RES%Ng_r=Ng_r
        RES%Ng_s=Ng_s


        
        ALLOCATE(RES%delta_sin2(Ng_s, Ng_r, Ns1:Ns2, Nr1:Nr2)) 
        ALLOCATE(RES%delta_sin(Ng_s, Ng_r, Ns1:Ns2, Nr1:Nr2))

        ALLOCATE(RES%Sin_Theta_s(Ng_s, Ns1: Ns2)) !Ng_s,Ns1:Ns2
        ALLOCATE(RES%Cos_Theta_s(Ng_s, Ns1: Ns2)) !Ng_s,Ns1:Ns2
        ALLOCATE(RES%Sin_Theta_r(Ng_r, Nr1: Nr2)) !Ng_s,Ns1:Ns2
        ALLOCATE(RES%Cos_Theta_r(Ng_r, Nr1: Nr2)) !Ng_s,Ns1:Ns2
        ALLOCATE(RES%Wr(Ng_r,Nr1:Nr2))
        ALLOCATE(RES%Ws(Ng_s,Ns1:Ns2))
        DO I1=Nr1, Nr2
            CALL GET_GAUSS_WEIGHTS_NODES(thetas(I1),thetas(I1+1),Theta_r(:,I1),RES%Wr(:,I1))
            RES%Sin_Theta_r(:,I1)=SIN(Theta_r(:,I1))
            RES%Cos_Theta_r(:,I1)=COS(Theta_r(:,I1))
        ENDDO

        DO I2=Ns1, Ns2
            CALL GET_GAUSS_WEIGHTS_NODES(thetas(I2),thetas(I2+1),Theta_s(:,I2),RES%Ws(:,I2))
            RES%Sin_Theta_s(:,I2)=SIN(Theta_s(:,I2))
            RES%Cos_Theta_s(:,I2)=COS(Theta_s(:,I2))
        ENDDO

        DO I1=Nr1,Nr2; DO I2=Ns1,Ns2
            DO Ir=1,Ng_r;DO Is=1,Ng_s
                d1=Theta_r(Ir,I1)-Theta_s(Is,I2)
                d2=SIN((d1/R_TWO))**2
                d1=SIN(d1)
                RES%delta_sin(Is,Ir,I2,I1)=d1
                RES%delta_sin2(Is,Ir,I2,I1)=d2
            ENDDO;ENDDO
       ENDDO;ENDDO

    ENDFUNCTION



    FUNCTION INTEGRATE_BY_TABLE_G_TT_1(FT,phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
        TYPE(TABLE_FUNC),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)::K
        COMPLEX(DP)::RES
        REAL(DP)::X(K,2),W(K,2)
        REAL(DP)::gammas(K)
        COMPLEX(DP)::F(K),c(K)
        COMPLEX(DP)::S(2)
        INTEGER::I
       IF (theta_r>theta_s(1) .AND. theta_r <theta_s(2) ) THEN
           CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_Y(theta_r,phi_r,SIN(theta_r),theta_s(1),theta_s(2),phi_s(1),K,X(:,1),W(:,1))
           CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_Y(theta_r,phi_r,SIN(theta_r),theta_s(1),theta_s(2),phi_s(2),K,X(:,2),W(:,2))
       ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1),theta_s(2),X(:,1),W(:,1))
            W(:,2)=W(:,1)
            X(:,2)=X(:,1)
        ENDIF
        DO I=1,2
            gammas=GET_ANGLE_SIN_HALF(theta_r,X(:,I),phi_r,phi_s(I))
            c=GET_ANGLE_SIN_HALF_PHI_DERIV_NUM(theta_r,X(:,I),phi_r,phi_s(I))/gammas/R_TWO
            F=CALCULATE_BY_TABLE_DERIVATIVE(FT,gammas)
            S(I)=SUM(c*F*W(:,I))
        ENDDO
        RES=(S(2)-S(1))/SIN(theta_r)
    ENDFUNCTION


    FUNCTION INTEGRATE_BY_TABLE_G_PP_1(FT,phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
        TYPE(TABLE_FUNC),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)::K
        COMPLEX(DP)::RES
        COMPLEX(DP)::F1,F2
        !F1=INTEGRATE_BY_TABLE_ALONG_PHI_1(FT,phi_r,theta_r,phi_s,theta_s,K)
        F2=INTEGRATE_BY_TABLE_ALONG_THETA_PHI_1(FT,phi_r,theta_r,phi_s,theta_s,K)
        !RES=F1-F2
        RES=-F2

    CONTAINS
        FUNCTION INTEGRATE_BY_TABLE_ALONG_PHI_1(FT,phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
            TYPE(TABLE_FUNC),INTENT(IN)::FT
            REAL(DP),INTENT(IN)::phi_r,theta_r
            REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
            INTEGER,INTENT(IN)::K
            COMPLEX(DP)::RES
            REAL(DP)::X(K,2),W(K,2)
            REAL(DP)::gammas(K,2)
            COMPLEX(DP)::F(K),c(K)
            COMPLEX(DP)::S(2)
            INTEGER::I,J,I1,I2
           IF (phi_r>phi_s(1) .AND. phi_r <phi_s(2) ) THEN
               CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X(phi_r,theta_r,SIN(theta_r),phi_s(1),phi_s(2),theta_s(1),K,X(:,1),W(:,1))
               gammas(:,1)=GET_ANGLE_SIN_HALF(theta_r,theta_s(1),phi_r,X(:,1))
               CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X(phi_r,theta_r,SIN(theta_r),phi_s(1),phi_s(2),theta_s(2),K,X(:,2),W(:,2))
               gammas(:,2)=GET_ANGLE_SIN_HALF(theta_r,theta_s(2),phi_r,X(:,2))
           ELSE
               CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1),phi_s(2),X(:,1),W(:,1))
               X(:,2)=X(:,1)
               W(:,2)=W(:,1)
               gammas(:,1)=GET_ANGLE_SIN_HALF(theta_r,theta_s(1),phi_r,X(:,1))
               gammas(:,2)=GET_ANGLE_SIN_HALF(theta_r,theta_s(2),phi_r,X(:,2))
           ENDIF

            RES=C_ZERO
            DO I=1,2
                c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,theta_s(I),phi_r,X(:,I))/gammas(:,I)/R_TWO
                F=CALCULATE_BY_TABLE_DERIVATIVE(FT,gammas(:,I))
                F=F-2.0_DP/gammas(:,I)*FT%CORR_MULT
                S(I)=SUM(c*F*W(:,I))*SIN(theta_s(I))
            ENDDO
            RES=(S(2)-S(1))
        ENDFUNCTION

        FUNCTION INTEGRATE_BY_TABLE_ALONG_THETA_PHI_1(FT,phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
            TYPE(TABLE_FUNC),INTENT(IN)::FT
            REAL(DP),INTENT(IN)::phi_r,theta_r
            REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
            INTEGER,INTENT(IN)::K
            COMPLEX(DP)::RES
            REAL(DP)::X(K,K),W(K,K),Y(K,K)
            REAL(DP)::gammas(K,K),c(K,K)
            COMPLEX(DP)::F(K,K)
            COMPLEX(DP)::S,F_tmp(0:3,1:FT%N)
            INTEGER::I1,I2
            INTEGER::I
            REAL(DP)::X1,X2
            !IF (phi_r>phi_s(1) .AND. phi_r <phi_s(2) .AND. theta_r>theta_s(1) .AND. theta_r <theta_s(2) ) THEN
             !   CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(theta_r,phi_r,SIN(theta_r),theta_s(1),theta_s(2),&
              !          phi_s(1),phi_s(2),K/2,K/2,Y,X,W)
           ! ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(&
                        &phi_s(1),phi_s(2),&
                        &theta_s(1),theta_s(2),X,Y,W)
           ! ENDIF

            RES=C_ZERO
            gammas=GET_ANGLE_SIN_HALF(theta_r,Y,phi_r,X)
            K_series=K_series+1
            IF (MINVAL(gammas)>0.25) RETURN
            c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,Y,phi_r,X)/gammas/R_TWO*COS(Y)
            F=CALCULATE_BY_TABLE_DERIVATIVE(FT,gammas)
            F=F-R_TWO/gammas*FT%CORR_MULT
            S=SUM(c*F*W)
            RES=S
        ENDFUNCTION 

    ENDFUNCTION

    FUNCTION INTEGRATE_BY_TABLE_G_PP_2(FT,Nphi,Ntheta_r,Ntheta_s,Iphi_r,Itheta_r,WN_phi,WN_theta) RESULT(RES)
        TYPE(TABLE_FUNC),INTENT(IN)::FT
        INTEGER,INTENT(IN)::Nphi,Ntheta_r,Ntheta_s, Iphi_r, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP)::RES
        COMPLEX(DP)::F1,F2
      !  F1=INTEGRATE_BY_TABLE_ALONG_PHI_1(FT,phi_r,theta_r,phi_s,theta_s,K)
        F2= INTEGRATE_BY_TABLE_ALONG_THETA_PHI_1(FT,Nphi,Ntheta_r,Ntheta_s,Iphi_r,Itheta_r,WN_phi,WN_theta) 
      !  RES=F1-F2
      RES=-F2

    CONTAINS
        FUNCTION INTEGRATE_BY_TABLE_ALONG_PHI_1(FT,phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
            TYPE(TABLE_FUNC),INTENT(IN)::FT
            REAL(DP),INTENT(IN)::phi_r,theta_r
            REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
            INTEGER,INTENT(IN)::K
            COMPLEX(DP)::RES
            REAL(DP)::X(K,2),W(K,2)
            REAL(DP)::gammas(K,2)
            COMPLEX(DP)::F(K),c(K)
            COMPLEX(DP)::S(2)
            INTEGER::I,J,I1,I2
           IF (phi_r>phi_s(1) .AND. phi_r <phi_s(2) ) THEN
               CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X(phi_r,theta_r,SIN(theta_r),phi_s(1),phi_s(2),theta_s(1),K,X(:,1),W(:,1))
               gammas(:,1)=GET_ANGLE_SIN_HALF(theta_r,theta_s(1),phi_r,X(:,1))
               CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X(phi_r,theta_r,SIN(theta_r),phi_s(1),phi_s(2),theta_s(2),K,X(:,2),W(:,2))
               gammas(:,2)=GET_ANGLE_SIN_HALF(theta_r,theta_s(2),phi_r,X(:,2))
           ELSE
               CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1),phi_s(2),X(:,1),W(:,1))
               X(:,2)=X(:,1)
               W(:,2)=W(:,1)
               gammas(:,1)=GET_ANGLE_SIN_HALF(theta_r,theta_s(1),phi_r,X(:,1))
               gammas(:,2)=GET_ANGLE_SIN_HALF(theta_r,theta_s(2),phi_r,X(:,2))
           ENDIF

            RES=C_ZERO
            DO I=1,2
                c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,theta_s(I),phi_r,X(:,I))/gammas(:,I)/R_TWO
                F=CALCULATE_BY_TABLE_DERIVATIVE(FT,gammas(:,I))
                F=F-2.0_DP/gammas(:,I)*FT%CORR_MULT
                S(I)=SUM(c*F*W(:,I))*SIN(theta_s(I))
            ENDDO
            RES=(S(2)-S(1))
        ENDFUNCTION

        FUNCTION INTEGRATE_BY_TABLE_ALONG_THETA_PHI_1(FT,Nphi,Ntheta_r,Ntheta_s,Iphi_r,Itheta_r,WN_phi,WN_theta) RESULT(RES)
            TYPE(TABLE_FUNC),INTENT(IN)::FT
            INTEGER,INTENT(IN)::Nphi,Ntheta_r,Ntheta_s, Iphi_r, Itheta_r
            TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
            TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
            COMPLEX(DP)::RES
            REAL(DP)::a,c
            COMPLEX(DP)::S,F
            INTEGER::Iphi,Itheta
            RES=C_ZERO
            S=C_ZERO
            DO Iphi=1,WN_phi%Ng_s
                DO Itheta=1,WN_theta%Ng_s
                    a=GET_ANGLE_SIN_HALF_2(Nphi, Ntheta_r, Ntheta_s, &
                        &Iphi, Iphi_r, Itheta, Itheta_r, WN_phi,WN_theta) 
                    c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM_2(Nphi, Ntheta_r, Ntheta_s, &
                    &Iphi, Iphi_r, Itheta, Itheta_r, WN_phi,WN_theta) /a/R_TWO*&
                        WN_theta%Cos_Theta_s(Itheta,Ntheta_s)


                    F=CALCULATE_BY_TABLE_DERIVATIVE(FT,a)
                    F=F-R_TWO/a*FT%CORR_MULT
                    S=S+c*F*WN_phi%Ws(Iphi)*WN_theta%Ws(Itheta,Ntheta_s)
                ENDDO
            ENDDO
            RES=S
        ENDFUNCTION 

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


    PURE FUNCTION GET_ANGLE_SIN_HALF_2(Nphi, Ntheta_r, Ntheta_s, &
            &Iphi_s, Iphi_r,Itheta_s, Itheta_r, WN_phi,WN_theta) RESULT(RES)
        INTEGER, INTENT(IN)::Nphi, Ntheta_r, Ntheta_s, &
                        &Iphi_s, Iphi_r,Itheta_s, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP)::RES
        RES=WN_theta%delta_sin2(Itheta_s,Itheta_r,Ntheta_s,Ntheta_r)+&
            WN_theta%Sin_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Sin_Theta_s(Itheta_s,Ntheta_s)*&
            WN_phi%delta_sin2(Iphi_s,Iphi_r,Nphi)
        RES=SQRT(RES)
    ENDFUNCTION

    PURE FUNCTION GET_ANGLE_SIN_HALF_THETA_DERIV_NUM_2(Nphi, Ntheta_r, Ntheta_s, &
            &Iphi_s, Iphi_r,Itheta_s, Itheta_r, WN_phi,WN_theta) RESULT(RES)
        INTEGER, INTENT(IN)::Nphi, Ntheta_r, Ntheta_s, &
                        &Iphi_s, Iphi_r,Itheta_s, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP)::RES
        RES=WN_theta%delta_sin(Itheta_s,Itheta_r,Ntheta_s,Ntheta_r)/R_TWO+&
            WN_theta%Cos_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Sin_Theta_s(Itheta_s,Ntheta_s)*&
            WN_phi%delta_sin2(Iphi_s,Iphi_r,Nphi)
    ENDFUNCTION
    PURE FUNCTION GET_ANGLE_SIN_HALF_PHI_DERIV_NUM_2(Nphi, Ntheta_r, Ntheta_s, &
            &Iphi_s, Iphi_r,Itheta_s, Itheta_r, WN_phi,WN_theta) RESULT(RES)
        INTEGER, INTENT(IN)::Nphi, Ntheta_r, Ntheta_s, &
                        &Iphi_s, Iphi_r,Itheta_s, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP)::RES
        RES= WN_theta%Sin_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Sin_Theta_s(Itheta_s,Ntheta_s)*&
            WN_phi%delta_sin(Iphi_s,Iphi_r,Nphi)/R_TWO
    ENDFUNCTION



END MODULE  TABLE_INTEGRATION_MODULE
