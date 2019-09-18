
!File=Lateral/Table_Integration_Module.F90
!Author=kruglyakovms
!Created=Fri 14 Jun 2019 05:48:46 PM CEST
!Last Modified=Fri 14 Jun 2019 05:48:46 PM CEST
MODULE  TABLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE EXPAND_GREEN_SCALARS_MODULE 
    USE GAUSS_INTEGRATION_MODULE
    USE NEWTON_COTES_INTEGRATION_MODULE
    USE HORNER_SCHEME_MODULE
    IMPLICIT NONE
    PRIVATE


    !REAL(DP),PARAMETER::GEOM_STEP=SQRT(SQRT(SQRT(SQRT(1.090507732665258e0_DP))))
    REAL(DP),PARAMETER::GEOM_STEP=SQRT(SQRT(1.090507732665258e0_DP))
    !REAL(DP),PARAMETER::GEOM_STEP=1.090507732665258e0_DP

    REAL(DP),PARAMETER::LOG_GEOM_STEP=LOG(GEOM_STEP)

    REAL(DP),PARAMETER::X_CHANGE=0.5_DP

    INTEGER::K_series=0

    INTERFACE INTEGRATE_BY_TABLE_G_PP
        MODULE PROCEDURE INTEGRATE_BY_TABLE_G_PP_1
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

    PUBLIC:: TABLE_FUNC,CREATE_TABLE,FILL_TABLE
    PUBLIC:: INTEGRATE_BY_TABLE_G_PP
    PUBLIC:: INTEGRATE_BY_TABLE_G_TT
    PUBLIC:: CALCULATE_BY_TABLE
    PUBLIC:: CALCULATE_BY_TABLE_DERIVATIVE


    PUBLIC::GEOM_STEP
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
        ALLOCATE(RES%F_sin(0:M,0:RES%N-1))
        ALLOCATE(RES%F_cos(0:M,0:RES%N-1))
        RES%F_sin=R_ZERO
        RES%F_cos=R_ZERO
    ENDFUNCTION


    SUBROUTINE CREATE_INTERVALS(d0,X)
        REAL(DP),INTENT(IN)::d0
        REAL(DP),ALLOCATABLE,INTENT(OUT)::X(:)
        INTEGER::N,I
        REAL(DP)::y
        N=INT(-(LOG(d0))/LOG_GEOM_STEP)+2
        ALLOCATE(X(0:N))
        X(0)=R_ZERO
        X(N)=R_ONE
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


    ELEMENTAL FUNCTION GET_POSITION(x,d0) RESULT(RES)
        REAL(DP),INTENT(IN)::x,d0
        INTEGER::RES
        RES=0
        IF (x<d0) RETURN
        RES=INT(-(LOG(d0/x))/LOG_GEOM_STEP)+1
    ENDFUNCTION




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
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_sin(:,I),x,FT%X(I),FT%X(I+1))!/x/(-4.0_DP)
        ELSE
            y=R_ONE-R_TWO*x**2
            J=FT%N-I-1
            y1=FT%Y(J)
            y2=FT%Y(J+1)
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F_cos(:,J),y,y1,y2)*x*(-4.0_DP)
        ENDIF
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
        TYPE(TABLE_FUNC),INTENT(INOUT)::FT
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
            TYPE(TABLE_FUNC),INTENT(INOUT)::FT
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
            TYPE(TABLE_FUNC),INTENT(INOUT)::FT
            REAL(DP),INTENT(IN)::phi_r,theta_r
            REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
            INTEGER,INTENT(IN)::K
            COMPLEX(DP)::RES
            REAL(DP)::X(K,K),W(K,K),Y(K,K)
            REAL(DP)::gammas(K,K)
            COMPLEX(DP)::F(K,K),c(K,K)
            COMPLEX(DP)::S,F_tmp(0:3,1:FT%N)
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
            F=CALCULATE_BY_TABLE_DERIVATIVE(FT,gammas)
            F=F-2.0_DP/gammas*FT%CORR_MULT
            S=SUM(c*F*W)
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



END MODULE  TABLE_INTEGRATION_MODULE
