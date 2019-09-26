
!File=Lateral/Table_Integration_Module.F90
!Author=kruglyakovms
!Created=Fri 14 Jun 2019 05:48:46 PM CEST
!Last Modified=Fri 14 Jun 2019 05:48:46 PM CEST
MODULE  TABLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE EXPAND_GREEN_SCALARS_MODULE 
    USE GAUSS_INTEGRATION_MODULE
    USE Lateral_Integration_Utilities
    USE ANALYTICAL_INTEGRATION_MODULE
    IMPLICIT NONE
    PRIVATE


    REAL(DP),PARAMETER::LOG_GEOM_STEP=LOG(GEOM_STEP)


    INTEGER,PARAMETER::MSIN=3

!    REAL(DP),PARAMETER::X_CHANGE=0.0125_DP
!    REAL(DP),PARAMETER::Y_CHANGE=R_ONE-R_TWO*X_CHANGE**2

    INTEGER::K_series=0

    INTEGER:: K_hl=0


    INTERFACE INTEGRATE_BY_TABLE_G_PP
        MODULE PROCEDURE INTEGRATE_BY_TABLE_G_PP_1
        MODULE PROCEDURE INTEGRATE_BY_TABLE_G_PP_2
    ENDINTERFACE

    INTERFACE INTEGRATE_BY_TABLE_G_TT
        MODULE PROCEDURE INTEGRATE_BY_TABLE_G_TT_1
        MODULE PROCEDURE INTEGRATE_BY_TABLE_G_TT_2
    ENDINTERFACE

    INTERFACE FILL_TABLE
        MODULE PROCEDURE FILL_TABLE1
        MODULE PROCEDURE FILL_TABLE2
        MODULE PROCEDURE FILL_TABLE_ZEROS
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

    TYPE COEFFS_FOR_ANALYTICAL_INTEGRATION
        INTEGER::N
        COMPLEX(DP), ALLOCATABLE:: C(:,:,:) !C(N,2,Ncos)
    ENDTYPE


    TYPE TABLE_FUNC2
        REAL(DP)::d0(3)=-R_ONE
        REAL(DP)::dN(3)=-R_ONE
        REAL(DP)::gs(3)=-R_ONE
        INTEGER::Nsin=-1
        INTEGER::Ncos=-1
        INTEGER::Msin=-1
        INTEGER::Mcos=-1
        COMPLEX(DP)::CORR_MULT=C_ZERO
        REAL(DP),ALLOCATABLE::X(:)
        REAL(DP),ALLOCATABLE::Y1(:)
        REAL(DP),ALLOCATABLE::Y2(:)
        COMPLEX(DP),ALLOCATABLE::F_sin(:,:)
        COMPLEX(DP),ALLOCATABLE::F_sin_der(:,:)
        COMPLEX(DP),ALLOCATABLE::F_cos1(:,:)
        COMPLEX(DP),ALLOCATABLE::F_cos2(:,:)
        TYPE(COEFFS_FOR_ANALYTICAL_INTEGRATION), ALLOCATABLE::G(:)
    ENDTYPE

    INTERFACE
        SUBROUTINE PREPARE_COEFFS_FOR_ANALYTICAL_INTEGRATION(FT)
            IMPORT TABLE_FUNC2
            TYPE(TABLE_FUNC2),INTENT(INOUT)::FT
        ENDSUBROUTINE
    ENDINTERFACE

    TYPE NODES_WEIGHTS_PHI_TYPE
        INTEGER::N1=-1,N2=-1
        INTEGER::Ng_r,Ng_s
        REAL(DP),ALLOCATABLE::Q_delta_sin2(:,:,:) !Ng_s,Ng_r,N1:N2
        REAL(DP),ALLOCATABLE::Q_delta_sin(:,:,:) !Ng_s,Ng_r,N1:N2
        REAL(DP),ALLOCATABLE::Ws(:) !Ng_s
        REAL(DP),ALLOCATABLE::Wr(:) !Ng_r
        REAL(DP),ALLOCATABLE::G_delta_sin2(:,:,:) !2,Ng_r,N1:N2
        REAL(DP),ALLOCATABLE::G_delta_sin(:,:,:) !2,Ng_r,N1:N2
    ENDTYPE

    TYPE NODES_WEIGHTS_THETA_TYPE
        INTEGER::Ns1=-1,Ns2=-1
        INTEGER::Nr1=-1,Nr2=-1
        INTEGER::Ng_r,Ng_s
        REAL(DP),ALLOCATABLE::Q_delta_sin(:,:,:,:) !Ng_s,Ng_r,Ns1:Ns2,Nr1:Nr2
        REAL(DP),ALLOCATABLE::Q_delta_sin2(:,:,:,:) !Ng_s,Ng_r,Ns1:Ns2,Nr1:Nr2
        REAL(DP),ALLOCATABLE::Q_Sin_Theta_s(:,:) !Ng_s,Ns1:Ns2
        REAL(DP),ALLOCATABLE::Q_Cos_Theta_s(:,:) !Ng_s,Ns1:Ns2
        REAL(DP),ALLOCATABLE::Q_Sin_Theta_r(:,:) !Ng_r,Nr1:Nr2
        REAL(DP),ALLOCATABLE::Q_Cos_Theta_r(:,:) !Ng_r,Nr1:Nr2
        REAL(DP),ALLOCATABLE::Wr(:,:)
        REAL(DP),ALLOCATABLE::Ws(:,:)
        REAL(DP),ALLOCATABLE::G_delta_sin(:,:,:,:) !2,Ng_r,Ns1:Ns2,Nr1:Nr2
        REAL(DP),ALLOCATABLE::G_delta_sin2(:,:,:,:) !2,Ng_r,Ns1:Ns2,Nr1:Nr2
        REAL(DP),ALLOCATABLE::G_Sin_Theta_s(:) !Ns1:Ns2+1
        REAL(DP),ALLOCATABLE::G_Cos_Theta_s(:) !Ns1:Ns2+1
    ENDTYPE



    PUBLIC:: TABLE_FUNC, CREATE_TABLE, FILL_TABLE
    PUBLIC:: TABLE_FUNC2, CREATE_TABLE2, FILL_TABLE2

    PUBLIC::NODES_WEIGHTS_PHI_TYPE, NODES_WEIGHTS_THETA_TYPE

    PUBLIC:: INTEGRATE_BY_TABLE_G_PP
    PUBLIC:: INTEGRATE_BY_TABLE_G_TT

    PUBLIC:: CALCULATE_BY_TABLE
    PUBLIC:: CALCULATE_BY_TABLE_DERIVATIVE
    PUBLIC:: CALCULATE_BY_TABLE_DERIVATIVE_ALL

    PUBLIC PREPARE_PHI_WEIGHTS_NODES, PREPARE_THETA_WEIGHTS_NODES

    PUBLIC::GEOM_STEP, GET_FIRST_NODE

    PUBLIC:: PREPARE_COEFFS_FOR_ANALYTICAL_INTEGRATION
    PUBLIC:: PREPARE_COEFFS_FOR_G_TT
    PUBLIC:: PREPARE_COEFFS_FOR_G_PP

    PUBLIC:: VALIDATE_BY_G0
    PUBLIC:: INTEGRATE_G_PP_LOG

    PUBLIC:: K_hl, K_series
CONTAINS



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
        ALLOCATE(RES%F_sin(0: M, 0 :RES%N-1))
        ALLOCATE(RES%F_cos(0: M, 0 :RES%N-1))
        RES%F_sin=R_ZERO
        RES%F_cos=R_ZERO
    ENDFUNCTION


    SUBROUTINE CREATE_INTERVALS(d0,X,g,max_x)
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


    FUNCTION GET_TABLE_X1(s,N,dtheta,dphi) RESULT(RES)
        REAL(DP),INTENT(IN)::s,dtheta,dphi
        INTEGER,INTENT(IN)::N
        REAL(DP)::RES
        REAL(DP)::X(N,N),W(N,N),Y(N,N)
        REAL(DP)::gammas(N,N)
        CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(dphi/R_TWO,dtheta/R_TWO,SIN(dtheta/R_TWO),R_ZERO,dphi,&
            R_ZERO,dtheta,N/2,N/2,X,Y,W)
        gammas=GET_ANGLE_SIN_HALF(dtheta/R_TWO,X,dphi/R_TWO,Y)
        RES=MIN(MINVAL(gammas)/R_TWO,s/100.0_DP)

    ENDFUNCTION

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
        gammas=GET_ANGLE_SIN_HALF(X0,X,Y0,Y)
        RES=MIN(MINVAL(gammas),s/100.0_DP)

    ENDFUNCTION

    FUNCTION CREATE_TABLE2(d0,dN,g, Mcos) RESULT(RES)
        REAL(DP),INTENT(IN)::d0(3),dN(3),g(3)
        INTEGER,INTENT(IN)::Mcos
        TYPE(TABLE_FUNC2)::RES
        INTEGER::I

        CALL CREATE_INTERVALS(d0(1),RES%X,g(1),dN(1))
        CALL CREATE_INTERVALS_COS(d0(2),g(2),dN(2),RES%Y1)
        CALL CREATE_INTERVALS_COS(d0(3),g(3),dN(3),RES%Y2)

        RES%d0=d0
        RES%dN=dN
        RES%gs=LOG(g)
        RES%Nsin=SIZE(RES%X)-1
        RES%Ncos=SIZE(RES%Y1)-1
        RES%Mcos=Mcos

        ALLOCATE(RES%F_sin(0:MSIN,0:RES%Nsin-1))
        ALLOCATE(RES%F_sin_der(1:MSIN,0:RES%Nsin-1))
        ALLOCATE(RES%F_cos1(0:Mcos,0:RES%Ncos-1))
        ALLOCATE(RES%F_cos2(0:Mcos,0:RES%Ncos-1))

        RES%F_sin=R_ZERO
        RES%F_cos1=R_ZERO
        RES%F_cos2=R_ZERO
    ENDFUNCTION


    ELEMENTAL FUNCTION GET_POSITION(x,d0) RESULT(RES)
        REAL(DP),INTENT(IN)::x,d0
        INTEGER::RES
        RES=0
        IF (x<d0) RETURN
        RES=INT(-(LOG(d0/x))/LOG_GEOM_STEP)+1
    ENDFUNCTION

    ELEMENTAL FUNCTION GET_POSITION_SINE(x,d0,lg0) RESULT(RES)
        REAL(DP),INTENT(IN)::x,d0,lg0
        INTEGER::RES
        RES=0
        IF (x<d0) RETURN
        RES=INT(-(LOG(d0/x))/lg0)+1
    ENDFUNCTION
    
    PURE FUNCTION GET_POSITION_ALL(x,d0,dN,g) RESULT(RES)
        REAL(DP),INTENT(IN)::x, d0(3), dN(3), g(3)
        INTEGER::RES
        RES=0
        IF (x<d0(1)) THEN
            RETURN
        !ELSEIF (x<dN(1)) THEN
        ELSEIF (x<X_CHANGE) THEN
            RES=INT(-(LOG(d0(1)/x))/g(1))+1
        ELSE
            RES=INT(-(LOG(d0(2)/x))/g(2))+1
            RES=-RES
        ENDIF
    ENDFUNCTION

#define use_monom

    SUBROUTINE FILL_TABLE1(FC,FT,A)
        USE SPLINE_MODULE
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(TABLE_FUNC),INTENT(INOUT)::FT
        COMPLEX(DP),OPTIONAL,INTENT(IN)::A
        REAL(DP)::W(SIZE(FC),0:5)
        COMPLEX(DP)::S(0:5)
        INTEGER::I,J,N,M,NF,I1
        INTEGER::I_sin,I_cos
        N=FT%N
        NF=SIZE(FC)
        I_sin=-1
        I_cos=-1
        IF (PRESENT(A)) FT%CORR_MULT=A
        DO I=0,N-1
            IF ( (I==0) .OR. FT%X(I)>=X_CHANGE*GEOM_STEP ) THEN
                M=3
            ELSE
                M=1
            ENDIF
            W(:,0:M)=CALCULATE_MOMENTS_COEFFS(FT%X(I),FT%X(I+1),NF,M)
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
                M=3
            ELSE
                M=1
            ENDIF
            W(:,0:M)=PROCESS_LEG_POLS_TYPE1(FT%Y(I),FT%Y(I+1),NF,M)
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

    SUBROUTINE FILL_TABLE2(FC, FT, TRANSFORM_COEFFS, A, CORR_FUNC)
        USE SPLINE_MODULE
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(TABLE_FUNC2),INTENT(INOUT)::FT
        COMPLEX(DP),OPTIONAL,INTENT(IN)::A
        PROCEDURE(ASSYMP_COS_EXPAND),POINTER,INTENT(IN),OPTIONAL::CORR_FUNC
        PROCEDURE(PREPARE_COEFFS_FOR_ANALYTICAL_INTEGRATION),&
                        &POINTER, INTENT(IN):: TRANSFORM_COEFFS
        INTEGER, PARAMETER ::QP = SELECTED_REAL_KIND(30)
        REAL(DP)::W(SIZE(FC),0:MAX(MSIN,FT%Mcos))
        COMPLEX(DP)::S(0:MAX(MSIN,FT%Mcos))
        COMPLEX(DP)::CS(0:FT%Mcos)
        COMPLEX(QP)::SQ(0:FT%Mcos)
        INTEGER::I,J,N,M,NF,I1
        INTEGER::I_sin,I_cos
        N=FT%Nsin
        NF=SIZE(FC)
        FT%CORR_MULT=C_ZERO
        IF (PRESENT(A)) FT%CORR_MULT=A
        M=1
        DO I=1,N-2
            W(:,0:M)=CALCULATE_MOMENTS_COEFFS(FT%X(I),FT%X(I+1),NF,M)
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            FT%F_sin(0:M,I)=MOMENTS_TO_LEG_COEFFS(S(0:M),FT%X(I),FT%X(I+1))
        ENDDO
        M=MSIN
        DO I=0,N-1,N-1
            W(:,0:M)=CALCULATE_MOMENTS_COEFFS_QP(FT%X(I),FT%X(I+1),NF,M)
            DO J=0,M
                SQ(J)=SUM(FC*W(:,J))
            ENDDO
            FT%F_sin(0:M,I)=MOMENTS_TO_LEG_COEFFS(SQ(0:M),FT%X(I),FT%X(I+1))
        ENDDO

        CALL FIT_BY_LEG_BASED_SPLINE(FT%X,N,FT%F_sin)
        

        DO I=0, N-1
            FT%F_sin(:,I)=POL_LEG3_TO_POL_MONOM(FT%F_sin(:,I),FT%X(I),FT%X(I+1))
            DO J=1, MSIN
                FT%F_sin_der(J,I)=FT%F_sin(J,I)*J
            ENDDO
        ENDDO

        DO I=0,FT%Ncos-1
            I1=N-I
            W=PROCESS_LEG_POLS_TYPE1(FT%Y1(I),FT%Y1(I+1),NF,FT%Mcos)
            DO J=0,FT%Mcos
                S(J)=SUM(FC*W(:,J))
            ENDDO
            
            IF (PRESENT(A)) THEN
                 CS=A*CORR_FUNC(FT%Y1(I),FT%Y1(I+1),FT%Mcos)
             ELSE
                 CS=C_ZERO
            ENDIF
            FT%F_cos1(:,I)=S(0:FT%Mcos)+CS
            
            IF (UBOUND(FT%Y2,1)>=I+1) THEN
                W=PROCESS_LEG_POLS_TYPE1(FT%Y2(I),FT%Y2(I+1),NF,FT%Mcos)
                DO J=0,FT%Mcos
                    S(J)=SUM(FC*W(:,J))
                ENDDO
                IF (PRESENT(A)) THEN
                     CS=A*CORR_FUNC(FT%Y2(I),FT%Y2(I+1),FT%Mcos)
                 ELSE
                     CS=C_ZERO
                ENDIF
                FT%F_cos2(:,I)=S(0:FT%Mcos)+CS
            ENDIF
        ENDDO
        CALL TRANSFORM_COEFFS(FT)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_COEFFS_FOR_G_TT(FT)
        TYPE(TABLE_FUNC2),INTENT(INOUT)::FT
        INTEGER,PARAMETER::N_TT=2
        INTEGER::I,J

                
        ALLOCATE(FT%G(0:N_TT))
        DO J=0,N_TT
            FT%G(J)%N=G_COEFFS_LEN(J)
            ALLOCATE(FT%G(J)%C(G_COEFFS_LEN(J),2,FT%Ncos))
            DO I=1, FT%Ncos
                FT%G(J)%C(:,1,I)=CONVERT_COEFFS_FOR_G_CMP(J,&
                    &FT%F_cos1(:,I-1),FT%Y1(I-1),FT%Y1(I))
                IF (UBOUND(FT%Y2,1)>=I) THEN
                    FT%G(J)%C(:,2,I)=CONVERT_COEFFS_FOR_G_CMP(J,&
                        &FT%F_cos2(:,I-1),FT%Y2(I-1),FT%Y2(I))
                ENDIF
            ENDDO
        ENDDO
        
    ENDSUBROUTINE


    SUBROUTINE PREPARE_COEFFS_FOR_G_PP(FT)
        TYPE(TABLE_FUNC2),INTENT(INOUT)::FT
        INTEGER,PARAMETER::N_PP=2
        INTEGER::I,J

                
        ALLOCATE(FT%G(0:N_PP))
        DO J=0,N_PP
            FT%G(J)%N=G_COEFFS_LEN(J)
            ALLOCATE(FT%G(J)%C(G_COEFFS_LEN(J),2,FT%Ncos))
            DO I=1, FT%Ncos
                FT%G(J)%C(:,1,I)=CONVERT_COEFFS_FOR_G_CMP(J,&
                    &FT%F_cos1(:,I-1),FT%Y1(I-1),FT%Y1(I))
                IF (UBOUND(FT%Y2,1)>=I) THEN
                    FT%G(J)%C(:,2,I)=CONVERT_COEFFS_FOR_G_CMP(J,&
                        &FT%F_cos2(:,I-1),FT%Y2(I-1),FT%Y2(I))
                ENDIF
            ENDDO
        ENDDO
        
    ENDSUBROUTINE


    SUBROUTINE VALIDATE_BY_G0(FT,x,y,z) 
        TYPE(TABLE_FUNC2),INTENT(INOUT)::FT
        REAL(DP),INTENT(IN)::x,y,z
        REAL(DP)::a,b,y1,y2,c
        COMPLEX(DP)::R1,R2
        INTEGER::I,J
        REAL(DP)::SC_X(PMAX,2),SC_Y(PMAX,2),SC_Z(PMAX,3)
        REAL(DP)::S0_X, S0_Y, S0_Z
        REAL(DP),PARAMETER::phi=R_ZERO
        PRINT*,x,y,z,phi
        a=GET_ANGLE_SIN_HALF(x,y,z,phi)
        I=GET_POSITION_ALL(a,FT%d0,FT%dN,FT%gs)
        IF (I>=0) THEN
            STOP "WRONG INPUT FOR VALIDATOR"
        ELSE
            I=-I
            b=R_ONE-R_TWO*a**2
            J=FT%Ncos-I!-1
            y1=FT%Y1(J)
            y2=FT%Y1(J+1)
            R1=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos1(:,J),b,y1,y2)*(-4.0_DP)
            c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(x,y,z,phi)
            PRINT*, "c",c
            R1=c/R_TWO*R1
           PRINT*,I,J 
        ENDIF
        SC_X(:,1)=COS_KX(x,6)
        SC_Y(:,1)=COS_KX(y,6)
        SC_Z(:,1)=COS_KX(z-phi,6)
        
        SC_X(:,2)=SIN_KX(x,6)
        SC_Y(:,2)=SIN_KX(y,6)
        SC_Z(:,2)=SIN_KX(z-phi,6)

        S0_X=R_ONE
        S0_Y=R_ONE
        S0_Z=R_ONE
        R2=CALCULATE_ANALYTICALLY_G_0(S0_X, S0_Y, S0_Z,&
                     SC_X, SC_Y, SC_Z, FT%G(0)%C(:,1,J+1)) 
        PRINT*, R1, R2, ABS(R1/R2-R_ONE)
    ENDSUBROUTINE


    SUBROUTINE FILL_TABLE_ZEROS(FT,A)
        TYPE(TABLE_FUNC2),INTENT(INOUT)::FT
        COMPLEX(DP),OPTIONAL,INTENT(IN)::A
        FT%CORR_MULT=C_ZERO
        IF (PRESENT(A)) FT%CORR_MULT=A

        
        FT%F_sin=C_ZERO
        FT%F_sin_der=C_ZERO
        FT%F_cos1=C_ZERO
        FT%F_cos2=C_ZERO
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
        I=MIN(I,FT%N-1)
        IF (X<X_CHANGE) THEN
#ifndef use_monom
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_sin(:,I),x,FT%X(I),FT%X(I+1))!/x/(-4.0_DP)
#else
            RES=HORNER_DERIVATIVE(FT%F_sin(:,I),x)
#endif
        ELSE
            y=R_ONE-R_TWO*x**2
            J=FT%N-I-1
#ifndef use_monom
            y1=FT%Y(J)
            y2=FT%Y(J+1)
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos(:,J),y,y1,y2)*x*(-4.0_DP)
#else
            RES=HORNER_DERIVATIVE(FT%F_cos(:,J),y)*x*(-4.0_DP)
#endif
        ENDIF
    ENDFUNCTION

   ELEMENTAL FUNCTION CALCULATE_BY_TABLE_DERIVATIVE2(FT,x) RESULT(RES)
        TYPE(TABLE_FUNC2),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER::I,J
        REAL(DP)::y,y1,y2
        I=GET_POSITION_SINE(x,FT%d0(1),FT%gs(1))
#ifndef use_monom
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_sin(:,I),x,FT%X(I),FT%X(I+1))!/x/(-4.0_DP)
#else
        !    RES=HORNER_DERIVATIVE(FT%F_sin(:,I),x)
            RES=POL_HORNER2(FT%F_sin_der(:,I),x)
#endif
    ENDFUNCTION

   ELEMENTAL FUNCTION CALCULATE_BY_TABLE_DERIVATIVE_ALL(FT,x) RESULT(RES)
        TYPE(TABLE_FUNC2),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER::I,J
        REAL(DP)::y,y1,y2
        I=GET_POSITION_ALL(x,FT%d0,FT%dN,FT%gs)
        IF (I>=0) THEN
#ifndef use_monom
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_sin(:,I),x,FT%X(I),FT%X(I+1))!/x/(-4.0_DP)
#else
        !    RES=HORNER_DERIVATIVE(FT%F_sin(:,I),x)
            RES=POL_HORNER2(FT%F_sin_der(:,I),x)
            RES=RES-R_TWO/x*FT%CORR_MULT
#endif
        ELSE
            
            I=-I
            y=R_ONE-R_TWO*x**2
            J=FT%Ncos-I!-1
            y1=FT%Y1(J)
            y2=FT%Y1(J+1)
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos1(:,J),y,y1,y2)*x*(-4.0_DP)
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
        ALLOCATE(RES%Q_delta_sin2(Ng_s,Ng_r,N1:N2))
        ALLOCATE(RES%Q_delta_sin(Ng_s,Ng_r,N1:N2))
        ALLOCATE(RES%G_delta_sin2(2,Ng_r,N1:N2))
        ALLOCATE(RES%G_delta_sin(2,Ng_r,N1:N2))
        ALLOCATE(RES%Ws(Ng_s),RES%Wr(Ng_r))
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi,Phi_s,RES%Ws)
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi,Phi_r,RES%Wr)
        DO I=N1, N2
            DO Ir=1, Ng_r
                DO Is=1, Ng_s
                    d1=Phi_r(Ir)-(Phi_s(Is)+I*dphi)
                    d2=SIN((d1/R_TWO))**2
                    d1=SIN(d1)
                    RES%Q_delta_sin(Is,Ir,I)=d1
                    RES%Q_delta_sin2(Is,Ir,I)=d2
                ENDDO
                d1=Phi_r(Ir)-(I*dphi)
                d2=SIN((d1/R_TWO))**2
                d1=SIN(d1)
                RES%G_delta_sin(1,Ir,I)=d1
                RES%G_delta_sin2(1,Ir,I)=d2
                d1=Phi_r(Ir)-((I+1)*dphi)
                d2=SIN((d1/R_TWO))**2
                d1=SIN(d1)
                RES%G_delta_sin(2,Ir,I)=d1
                RES%G_delta_sin2(2,Ir,I)=d2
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



        ALLOCATE(RES%Q_delta_sin2(Ng_s, Ng_r, Ns1:Ns2, Nr1:Nr2)) 
        ALLOCATE(RES%Q_delta_sin(Ng_s, Ng_r, Ns1:Ns2, Nr1:Nr2))
        ALLOCATE(RES%G_delta_sin2(2,Ng_r,Ns1:Ns2,Nr1:Nr2))
        ALLOCATE(RES%G_delta_sin(2,Ng_r,Ns1:Ns2,Nr1:Nr2))

        ALLOCATE(RES%Q_Sin_Theta_s(Ng_s, Ns1: Ns2)) !Ng_s,Ns1:Ns2
        ALLOCATE(RES%Q_Cos_Theta_s(Ng_s, Ns1: Ns2)) !Ng_s,Ns1:Ns2
        ALLOCATE(RES%Q_Sin_Theta_r(Ng_r, Nr1: Nr2)) !Ng_s,Ns1:Ns2
        ALLOCATE(RES%Q_Cos_Theta_r(Ng_r, Nr1: Nr2)) !Ng_s,Ns1:Ns2
        ALLOCATE(RES%G_Sin_Theta_s( Ns1: Ns2+1)) !Ns1:Ns2
        ALLOCATE(RES%G_Cos_Theta_s( Ns1: Ns2+1)) !Ns1:Ns2

        ALLOCATE(RES%Wr(Ng_r,Nr1:Nr2))
        ALLOCATE(RES%Ws(Ng_s,Ns1:Ns2))
        DO I1=Nr1, Nr2
            CALL GET_GAUSS_WEIGHTS_NODES(thetas(I1),thetas(I1+1),Theta_r(:,I1),RES%Wr(:,I1))
            RES%Q_Sin_Theta_r(:,I1)=SIN(Theta_r(:,I1))
            RES%Q_Cos_Theta_r(:,I1)=COS(Theta_r(:,I1))
        ENDDO

        DO I2=Ns1, Ns2
            CALL GET_GAUSS_WEIGHTS_NODES(thetas(I2),thetas(I2+1),Theta_s(:,I2),RES%Ws(:,I2))
            RES%Q_Sin_Theta_s(:,I2)=SIN(Theta_s(:,I2))
            RES%Q_Cos_Theta_s(:,I2)=COS(Theta_s(:,I2))
            
            RES%G_Sin_Theta_s(I2)=SIN(thetas(I2))
            RES%G_Cos_Theta_s(I2)=COS(thetas(I2))
        ENDDO
        RES%G_Sin_Theta_s(Ns2+1)=SIN(thetas(Ns2+1))
        RES%G_Cos_Theta_s(Ns2+1)=COS(thetas(Ns2+1))

        DO I1=Nr1,Nr2; DO I2=Ns1,Ns2
            DO Ir=1,Ng_r
                DO Is=1,Ng_s
                    d1=Theta_r(Ir,I1)-Theta_s(Is,I2)
                    d2=SIN((d1/R_TWO))**2
                    d1=SIN(d1)
                    RES%Q_delta_sin(Is,Ir,I2,I1)=d1
                    RES%Q_delta_sin2(Is,Ir,I2,I1)=d2
                ENDDO
                    d1=Theta_r(Ir,I1)-thetas(I2)
                    d2=SIN((d1/R_TWO))**2
                    d1=SIN(d1)
                    RES%G_delta_sin(1,Ir,I2,I1)=d1
                    RES%G_delta_sin2(1,Ir,I2,I1)=d2

                    d1=Theta_r(Ir,I1)-thetas(I2+1)
                    d2=SIN((d1/R_TWO))**2
                    d1=SIN(d1)
                    RES%G_delta_sin(2,Ir,I2,I1)=d1
                    RES%G_delta_sin2(2,Ir,I2,I1)=d2
            ENDDO
        ENDDO;ENDDO

    ENDFUNCTION

#define use_elliptic

    FUNCTION INTEGRATE_BY_TABLE_G_TT_1(FT,phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
        TYPE(TABLE_FUNC2),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)::K
        COMPLEX(DP)::RES
        REAL(DP)::X(K,2),W(K,2)
        REAL(DP)::gammas(K)
        COMPLEX(DP)::F(K),c(K)
        COMPLEX(DP)::S(2)
        INTEGER::I
#ifdef use_elliptic
        IF (theta_r>theta_s(1) .AND. theta_r <theta_s(2) ) THEN
            CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_Y(theta_r,phi_r,SIN(theta_r),theta_s(1),theta_s(2),phi_s(1),K,X(:,1),W(:,1))
            CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_Y(theta_r,phi_r,SIN(theta_r),theta_s(1),theta_s(2),phi_s(2),K,X(:,2),W(:,2))
        ELSE
#else
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1),theta_s(2),X(:,1),W(:,1))
            W(:,2)=W(:,1)
            X(:,2)=X(:,1)
#endif
#ifdef use_elliptic
        ENDIF
#endif
        DO I=1,2
            gammas=GET_ANGLE_SIN_HALF(theta_r,X(:,I),phi_r,phi_s(I))
            c=GET_ANGLE_SIN_HALF_PHI_DERIV_NUM(theta_r,X(:,I),phi_r,phi_s(I))/gammas/R_TWO
            F=CALCULATE_BY_TABLE_DERIVATIVE_ALL(FT,gammas)
            S(I)=SUM(c*F*W(:,I))
        ENDDO
        RES=(S(2)-S(1))/SIN(theta_r)
    ENDFUNCTION
    
    FUNCTION INTEGRATE_BY_TABLE_G_TT_2(FT, Nphi, Ntheta_r, Ntheta_s, Iphi_r, Itheta_r, WN_phi, WN_theta) RESULT(RES)
        TYPE(TABLE_FUNC2),INTENT(IN)::FT
        INTEGER,INTENT(IN)::Nphi,Ntheta_r,Ntheta_s, Iphi_r, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP)::RES
        REAL(DP)::a(WN_theta%Ng_s), b(WN_theta%Ng_s)
        COMPLEX(DP)::F(WN_theta%Ng_s), c(WN_theta%Ng_s)
        COMPLEX(DP)::S(2)
        INTEGER::I

        DO I=1, 2
            b=WN_theta%Q_Sin_Theta_s(:,Ntheta_s)*&
                WN_phi%G_delta_sin2(I,Iphi_r,Nphi)

            a=WN_theta%Q_delta_sin2(:,Itheta_r,Ntheta_s,Ntheta_r)+&
                b*WN_theta%Q_Sin_Theta_r(Itheta_r,Ntheta_r)

            a=SQRT(a)

            c = WN_theta%Q_Sin_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Q_Sin_Theta_s(:,Ntheta_s)*&
                WN_phi%G_delta_sin(I,Iphi_r,Nphi)/R_TWO
            
            c=c/a/R_TWO            
            F=CALCULATE_BY_TABLE_DERIVATIVE2(FT,a)
            S(I)=SUM(c*F*WN_theta%Ws(:,Ntheta_s))
        ENDDO
        RES=(S(2)-S(1))
    ENDFUNCTION


    FUNCTION INTEGRATE_BY_TABLE_G_PP_1(FT,phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
        TYPE(TABLE_FUNC2),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)::K
        COMPLEX(DP)::RES
        COMPLEX(DP)::F1,F2
        F1=INTEGRATE_BY_TABLE_ALONG_PHI_1(FT,phi_r,theta_r,phi_s,theta_s,K)
        F2=INTEGRATE_BY_TABLE_ALONG_THETA_PHI_1(FT,phi_r,theta_r,phi_s,theta_s,K)
        RES=F1-F2
    CONTAINS
        FUNCTION INTEGRATE_BY_TABLE_ALONG_PHI_1(FT,phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
            TYPE(TABLE_FUNC2),INTENT(IN)::FT
            REAL(DP),INTENT(IN)::phi_r,theta_r
            REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
            INTEGER,INTENT(IN)::K
            COMPLEX(DP)::RES
            REAL(DP)::X(K,2),W(K,2)
            REAL(DP)::gammas(K,2)
            COMPLEX(DP)::F(K),c(K)
            COMPLEX(DP)::S(2)
            INTEGER::I,J,I1,I2
#ifdef use_elliptic
            IF (phi_r>phi_s(1) .AND. phi_r <phi_s(2) ) THEN
                CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X(phi_r,theta_r,SIN(theta_r),phi_s(1),phi_s(2),theta_s(1),K,X(:,1),W(:,1))
                gammas(:,1)=GET_ANGLE_SIN_HALF(theta_r,theta_s(1),phi_r,X(:,1))
                CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X(phi_r,theta_r,SIN(theta_r),phi_s(1),phi_s(2),theta_s(2),K,X(:,2),W(:,2))
                gammas(:,2)=GET_ANGLE_SIN_HALF(theta_r,theta_s(2),phi_r,X(:,2))
            ELSE
#else
               CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1),phi_s(2),X(:,1),W(:,1))
               X(:,2)=X(:,1)
               W(:,2)=W(:,1)
               gammas(:,1)=GET_ANGLE_SIN_HALF(theta_r,theta_s(1),phi_r,X(:,1))
               gammas(:,2)=GET_ANGLE_SIN_HALF(theta_r,theta_s(2),phi_r,X(:,2))

#endif
#ifdef use_elliptic
            ENDIF
#endif

            RES=C_ZERO
            DO I=1,2
                c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,theta_s(I),phi_r,X(:,I))/gammas(:,I)/R_TWO
                F=CALCULATE_BY_TABLE_DERIVATIVE_ALL(FT,gammas(:,I))
        !        F=F-R_TWO/gammas(:,I)*FT%CORR_MULT
                S(I)=SUM(c*F*W(:,I))*SIN(theta_s(I))
            ENDDO
            RES=(S(2)-S(1))
        ENDFUNCTION

        FUNCTION INTEGRATE_BY_TABLE_ALONG_THETA_PHI_1(FT,phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
            TYPE(TABLE_FUNC2),INTENT(IN)::FT
            REAL(DP),INTENT(IN)::phi_r,theta_r
            REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
            INTEGER,INTENT(IN)::K
            COMPLEX(DP)::RES
            REAL(DP)::X(K,K),W(K,K),Y(K,K)
            REAL(DP)::gammas(K,K),c(K,K)
            COMPLEX(DP)::F(K,K)
            COMPLEX(DP)::S
            INTEGER::I1,I2
            INTEGER::I
            REAL(DP)::X1,X2
            IF (phi_r>phi_s(1) .AND. phi_r <phi_s(2) .AND. theta_r>theta_s(1) .AND. theta_r <theta_s(2) ) THEN
               CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(theta_r,phi_r,SIN(theta_r),theta_s(1),theta_s(2),&
                      phi_s(1),phi_s(2),K/2,K/2,Y,X,W)
             ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(&
                    &phi_s(1),phi_s(2),&
                    &theta_s(1),theta_s(2),X,Y,W)
             ENDIF

            RES=C_ZERO
            gammas=GET_ANGLE_SIN_HALF(theta_r,Y,phi_r,X)
            c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,Y,phi_r,X)/gammas/R_TWO*COS(Y)
            F=CALCULATE_BY_TABLE_DERIVATIVE_ALL(FT,gammas)
        !    F=F-R_TWO/gammas*FT%CORR_MULT
            S=SUM(c*F*W)
            RES=S
        ENDFUNCTION 

    ENDFUNCTION

    FUNCTION INTEGRATE_G_PP_LOG(phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)::K
        COMPLEX(DP)::RES
        COMPLEX(DP)::F1,F2
        F1=INTEGRATE_BY_TABLE_ALONG_PHI_1(phi_r,theta_r,phi_s,theta_s,K)
        F2=INTEGRATE_BY_TABLE_ALONG_THETA_PHI_1(phi_r,theta_r,phi_s,theta_s,K)
        RES=F1-F2

    CONTAINS
        FUNCTION INTEGRATE_BY_TABLE_ALONG_PHI_1(phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
            REAL(DP),INTENT(IN)::phi_r,theta_r
            REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
            INTEGER,INTENT(IN)::K
            COMPLEX(DP)::RES
            REAL(DP)::X(K,2),W(K,2)
            REAL(DP)::gammas(K,2)
            COMPLEX(DP)::F(K),c(K)
            COMPLEX(DP)::S(2)
            INTEGER::I,J,I1,I2
#ifdef use_elliptic
            IF (phi_r>phi_s(1) .AND. phi_r <phi_s(2) ) THEN
                CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X(phi_r,theta_r,SIN(theta_r),phi_s(1),phi_s(2),theta_s(1),K,X(:,1),W(:,1))
                gammas(:,1)=GET_ANGLE_SIN_HALF(theta_r,theta_s(1),phi_r,X(:,1))
                CALL GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X(phi_r,theta_r,SIN(theta_r),phi_s(1),phi_s(2),theta_s(2),K,X(:,2),W(:,2))
                gammas(:,2)=GET_ANGLE_SIN_HALF(theta_r,theta_s(2),phi_r,X(:,2))
            ELSE
#else
               CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1),phi_s(2),X(:,1),W(:,1))
               X(:,2)=X(:,1)
               W(:,2)=W(:,1)
               gammas(:,1)=GET_ANGLE_SIN_HALF(theta_r,theta_s(1),phi_r,X(:,1))
               gammas(:,2)=GET_ANGLE_SIN_HALF(theta_r,theta_s(2),phi_r,X(:,2))

#endif
#ifdef use_elliptic
            ENDIF
#endif

            RES=C_ZERO
            DO I=1,2
                F=-R_TWO/gammas(:,I)
                c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,theta_s(I),phi_r,X(:,I))/gammas(:,I)/R_TWO
                S(I)=SUM(c*F*W(:,I))*SIN(theta_s(I))
            ENDDO
            RES=(S(2)-S(1))
        ENDFUNCTION

        FUNCTION INTEGRATE_BY_TABLE_ALONG_THETA_PHI_1(phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
            REAL(DP),INTENT(IN)::phi_r,theta_r
            REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
            INTEGER,INTENT(IN)::K
            COMPLEX(DP)::RES
            REAL(DP)::X(K,K),W(K,K),Y(K,K)
            REAL(DP)::gammas(K,K),c(K,K)
            COMPLEX(DP)::F(K,K)
            COMPLEX(DP)::S
            INTEGER::I1,I2
            INTEGER::I
            REAL(DP)::X1,X2
            IF (phi_r>phi_s(1) .AND. phi_r <phi_s(2) .AND. theta_r>theta_s(1) .AND. theta_r <theta_s(2) ) THEN
               CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(theta_r,phi_r,SIN(theta_r),theta_s(1),theta_s(2),&
                      phi_s(1),phi_s(2),K/2,K/2,Y,X,W)
             ELSE
                CALL GET_GAUSS_WEIGHTS_NODES(&
                    &phi_s(1),phi_s(2),&
                    &theta_s(1),theta_s(2),X,Y,W)
             ENDIF

            RES=C_ZERO
            gammas=GET_ANGLE_SIN_HALF(theta_r,Y,phi_r,X)
            F=-R_TWO/gammas
            c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,Y,phi_r,X)/gammas/R_TWO*COS(Y)
            S=SUM(c*F*W)
            RES=S
        ENDFUNCTION 

    ENDFUNCTION

    FUNCTION INTEGRATE_BY_TABLE_G_PP_2(FT,Nphi,Ntheta_r,Ntheta_s,Iphi_r,Itheta_r,WN_phi,WN_theta) RESULT(RES)
        TYPE(TABLE_FUNC2),INTENT(IN)::FT
        INTEGER,INTENT(IN)::Nphi,Ntheta_r,Ntheta_s, Iphi_r, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP)::RES
        COMPLEX(DP)::F1,F2
        F1=INTEGRATE_BY_TABLE_ALONG_PHI_1(FT, Nphi, Ntheta_r, Ntheta_s, Iphi_r, Itheta_r, WN_phi, WN_theta)
        F2= INTEGRATE_BY_TABLE_ALONG_THETA_PHI_1(FT,Nphi,Ntheta_r,Ntheta_s,Iphi_r,Itheta_r,WN_phi,WN_theta) 
        RES=F1-F2

    CONTAINS
        FUNCTION INTEGRATE_BY_TABLE_ALONG_PHI_1(FT, Nphi, Ntheta_r, Ntheta_s, Iphi_r, Itheta_r, WN_phi, WN_theta) RESULT(RES)
            TYPE(TABLE_FUNC2),INTENT(IN)::FT
            INTEGER,INTENT(IN)::Nphi,Ntheta_r,Ntheta_s, Iphi_r, Itheta_r
            TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
            TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
            COMPLEX(DP)::RES
            REAL(DP)::a(WN_phi%Ng_s),b(WN_phi%Ng_s)
            COMPLEX(DP)::F(WN_phi%Ng_s),c(WN_phi%Ng_s)
            COMPLEX(DP)::S(2)
            INTEGER::I,J,I1,I2
            RES=C_ZERO

            DO I=1,2

                b=WN_theta%G_Sin_Theta_s(Ntheta_s-1+I)*&
                    WN_phi%Q_delta_sin2(:,Iphi_r,Nphi)

                a=WN_theta%G_delta_sin2(I,Itheta_r,Ntheta_s,Ntheta_r)+&
                    b*WN_theta%Q_Sin_Theta_r(Itheta_r,Ntheta_r)

                a=SQRT(a)

                c=WN_theta%G_delta_sin(I,Itheta_r,Ntheta_s,Ntheta_r)/R_TWO+&
                    b*WN_theta%Q_Cos_Theta_r(Itheta_r,Ntheta_r)
                
                c=c/a/R_TWO            
                F=CALCULATE_BY_TABLE_DERIVATIVE2(FT,a)
                F=F-C_TWO/a*FT%CORR_MULT
                
                S(I)=SUM(c*F*WN_phi%Ws)*WN_theta%G_Sin_Theta_s(Ntheta_s-1+I)
            ENDDO
            RES=(S(2)-S(1))
        ENDFUNCTION

        FUNCTION INTEGRATE_BY_TABLE_ALONG_THETA_PHI_1(FT,Nphi,Ntheta_r,Ntheta_s,Iphi_r,Itheta_r,WN_phi,WN_theta) RESULT(RES)
            TYPE(TABLE_FUNC2),INTENT(IN)::FT
            INTEGER,INTENT(IN)::Nphi,Ntheta_r,Ntheta_s, Iphi_r, Itheta_r
            TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
            TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
            COMPLEX(DP)::RES
            REAL(DP), DIMENSION(1:WN_theta%Ng_s)::a,c
            COMPLEX(DP)::S,F(1:WN_theta%Ng_s)
            INTEGER::Iphi_s,Itheta_s,II,K
            RES=C_ZERO
            S=C_ZERO
            DO Iphi_s=1,WN_phi%Ng_s
                    a=  WN_theta%Q_delta_sin2(:,Itheta_r,Ntheta_s,Ntheta_r)+&
                        WN_theta%Q_Sin_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Q_Sin_Theta_s(:,Ntheta_s)*&
                        WN_phi%Q_delta_sin2(Iphi_s,Iphi_r,Nphi)

                    a=SQRT(a)

                    c=WN_theta%Q_delta_sin(:,Itheta_r,Ntheta_s,Ntheta_r)/R_TWO+&
                        WN_theta%Q_Cos_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Q_Sin_Theta_s(:,Ntheta_s)*&
                        WN_phi%Q_delta_sin2(Iphi_s,Iphi_r,Nphi)

                    c=c/a/R_TWO*WN_theta%Q_Cos_Theta_s(:,Ntheta_s)


                    F=CALCULATE_BY_TABLE_DERIVATIVE2(FT,a)
                    F=F-R_TWO/a*FT%CORR_MULT
                    S=S+SUM(c*F*WN_theta%Ws(:,Ntheta_s))*WN_phi%Ws(Iphi_s)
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


    ELEMENTAL FUNCTION GET_ANGLE_SIN_HALF_2(Nphi, Ntheta_r, Ntheta_s, &
            &Iphi_s, Iphi_r,Itheta_s, Itheta_r, WN_phi,WN_theta) RESULT(RES)
        INTEGER, INTENT(IN)::Nphi, Ntheta_r, Ntheta_s, &
            &Iphi_s, Iphi_r,Itheta_s, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP)::RES
        RES=WN_theta%Q_delta_sin2(Itheta_s,Itheta_r,Ntheta_s,Ntheta_r)+&
            WN_theta%Q_Sin_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Q_Sin_Theta_s(Itheta_s,Ntheta_s)*&
            WN_phi%Q_delta_sin2(Iphi_s,Iphi_r,Nphi)
        RES=SQRT(RES)
    ENDFUNCTION

    ELEMENTAL FUNCTION GET_ANGLE_SIN_HALF_THETA_DERIV_NUM_2(Nphi, Ntheta_r, Ntheta_s, &
            &Iphi_s, Iphi_r,Itheta_s, Itheta_r, WN_phi,WN_theta) RESULT(RES)
        INTEGER, INTENT(IN)::Nphi, Ntheta_r, Ntheta_s, &
            &Iphi_s, Iphi_r,Itheta_s, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP)::RES
        RES=WN_theta%Q_delta_sin(Itheta_s,Itheta_r,Ntheta_s,Ntheta_r)/R_TWO+&
            WN_theta%Q_Cos_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Q_Sin_Theta_s(Itheta_s,Ntheta_s)*&
            WN_phi%Q_delta_sin2(Iphi_s,Iphi_r,Nphi)
    ENDFUNCTION
    PURE FUNCTION GET_ANGLE_SIN_HALF_PHI_DERIV_NUM_2(Nphi, Ntheta_r, Ntheta_s, &
            &Iphi_s, Iphi_r,Itheta_s, Itheta_r, WN_phi,WN_theta) RESULT(RES)
        INTEGER, INTENT(IN)::Nphi, Ntheta_r, Ntheta_s, &
            &Iphi_s, Iphi_r,Itheta_s, Itheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP)::RES
        RES= WN_theta%Q_Sin_Theta_r(Itheta_r,Ntheta_r)*WN_theta%Q_Sin_Theta_s(Itheta_s,Ntheta_s)*&
            WN_phi%Q_delta_sin(Iphi_s,Iphi_r,Nphi)/R_TWO
    ENDFUNCTION



END MODULE  TABLE_INTEGRATION_MODULE
