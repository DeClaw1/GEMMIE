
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


    REAL(DP),PARAMETER::GEOM_STEP=SQRT((SQRT(1.090507732665258e0_DP)))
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
        REAL(DP),ALLOCATABLE::X(:)
        REAL(DP),ALLOCATABLE::Y(:)
        COMPLEX(DP),ALLOCATABLE::F_sin(:,:)
        COMPLEX(DP),ALLOCATABLE::F_cos(:,:)
        COMPLEX(DP)::D2(2)
    ENDTYPE

    PUBLIC:: TABLE_FUNC,CREATE_TABLE,FILL_TABLE
    PUBLIC:: INTEGRATE_BY_TABLE_G_PP
    PUBLIC:: INTEGRATE_BY_TABLE_G_TT
    PUBLIC:: CALCULATE_BY_TABLE
    PUBLIC:: CALCULATE_BY_TABLE_DERIVATIVE


    PUBLIC::GEOM_STEP
CONTAINS


    FUNCTION CREATE_TABLE(d,M) RESULT(RES)
        REAL(DP),INTENT(IN)::d
        INTEGER,INTENT(IN)::M
        TYPE(TABLE_FUNC)::RES
        CALL CREATE_INTERVALS(d,RES%X)
        RES%d0=d
        RES%N=SIZE(RES%X)-1
        ALLOCATE(RES%Y(0:RES%N))
        RES%Y=R_ONE-R_TWO*RES%X(RES%N:0:-1)**2
        RES%M=M
        ALLOCATE(RES%F_sin(0:M,0:RES%N-1))
        ALLOCATE(RES%F_cos(0:M,0:RES%N-1))
    ENDFUNCTION


    SUBROUTINE CREATE_INTERVALS(d0,X)
        REAL(DP),INTENT(IN)::d0
        REAL(DP),ALLOCATABLE,INTENT(OUT)::X(:)
        INTEGER::N,I
        REAL(DP)::y
        N=INT(-(LOG(d0/R_TWO))/LOG_GEOM_STEP)+2
        ALLOCATE(X(0:N))
        X(0)=R_ZERO
        X(1)=d0/R_TWO
        DO I=2,N-1
            X(I)=X(I-1)*GEOM_STEP
        ENDDO
        X(N)=R_ONE
    ENDSUBROUTINE


    SUBROUTINE FILL_TABLE(FC,FT,A,COR_FUNC,COR_FUNC2)
        USE SPLINE_MODULE
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(TABLE_FUNC),INTENT(INOUT)::FT
        COMPLEX(DP),OPTIONAL,INTENT(IN)::A
        PROCEDURE(ASSYMP_MOMENTS),POINTER,OPTIONAL,INTENT(IN)::COR_FUNC
        PROCEDURE(ASSYMP_MOMENTS10),POINTER,OPTIONAL,INTENT(IN)::COR_FUNC2
        REAL(DP)::W(SIZE(FC),0:FT%M)
        COMPLEX(DP)::S(0:FT%M)
        COMPLEX(DP)::MM(0:5)
        COMPLEX(DP)::C(0:10)
        INTEGER::I,J,N,M,NF,I1
        INTEGER::I_sin,I_cos
        N=FT%N
        M=FT%M
        NF=SIZE(FC)
        I_sin=-1
        I_cos=-1

        DO I=0,N-1
            CALL CALCULATE_MOMENT_COEFFS_MANY2(FT%X(I),FT%X(I+1),NF,M,W)
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            IF (PRESENT(A)) THEN
                MM=COR_FUNC(FT%X(I),FT%X(I+1))
                S=MM(0:M)*A+S
            ENDIF
            FT%F_sin(:,I)=MOMENTS_TO_LEG_COEFFS(S,FT%X(I),FT%X(I+1))
            I_sin=I
            IF (FT%X(I)>=X_CHANGE*GEOM_STEP) EXIT
        ENDDO

        CALL FIT_BY_LEG_BASED_SPLINE(FT%X(0:I_sin+1),I_sin+1,FT%F_sin(:,0:I_sin))
        
        DO I=0,N-1
            I1=N-I
            W=PROCESS_LEG_POLS_TYPE1(FT%Y(I),FT%Y(I+1),NF,FT%M)
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            IF (PRESENT(A)) THEN
                C=A*COR_FUNC2(FT%X(I1-1),FT%X(I1))
                S=S+C(0:FT%M)
            ENDIF
            FT%F_cos(:,I)=S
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

    ELEMENTAL FUNCTION GET_POSITION(x,d0) RESULT(RES)
        REAL(DP),INTENT(IN)::x,d0
        INTEGER::RES
        RES=0
        IF (x<d0/R_TWO) RETURN
        RES=INT(-(LOG(d0/R_TWO/x))/LOG_GEOM_STEP)+1
    ENDFUNCTION

#define USE_GAUSS
    FUNCTION INTEGRATE_BY_TABLE_G_TT_1(FT,phi_r,theta_r,phi_s,theta_s,K) RESULT(RES)
        TYPE(TABLE_FUNC),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)::K
        COMPLEX(DP)::RES
        REAL(DP)::X(K),W(K)
        REAL(DP)::gammas(K)
        COMPLEX(DP)::F(K),c(K)
        COMPLEX(DP)::S(2)
        INTEGER::I
#ifdef USE_GAUSS
        CALL GET_GAUSS_WEIGHTS_NODES(&
#else
            CALL GET_NEWTON_COTES_WEIGHTS_NODES(&
#endif
                &theta_s(1),theta_s(2),X,W)
                RES=(D_NAN,D_NAN)
                DO I=1,2
                    gammas=GET_ANGLE_SIN_HALF(theta_r,X,phi_r,phi_s(I))

                    IF (MINVAL(gammas)<FT%d0 .AND. LBOUND(FT%X,1)>0) THEN
                        K_series=K_series+1
                        RETURN
                    ENDIF


                    c=GET_ANGLE_SIN_HALF_PHI_DERIV_NUM(theta_r,X,phi_r,phi_s(I))/gammas/R_TWO
                    F=CALCULATE_BY_TABLE_DERIVATIVE(FT,gammas)
                    S(I)=SUM(c*F*W)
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
                    REAL(DP)::X(K),W(K)
                    REAL(DP)::gammas(K,2)
                    COMPLEX(DP)::F(K),c(K)
                    COMPLEX(DP)::S(2)
                    REAL(DP)::X1,X2
                    INTEGER::I,J,I1,I2
#ifdef USE_GAUSS
                    CALL GET_GAUSS_WEIGHTS_NODES(&
#else
                        CALL GET_NEWTON_COTES_WEIGHTS_NODES(&
#endif
                            &phi_s(1),phi_s(2),X,W)

                            RES=C_ZERO
                            RES=(D_NAN,D_NAN)
                            gammas(:,1)=GET_ANGLE_SIN_HALF(theta_r,theta_s(1),phi_r,X)
                            gammas(:,2)=GET_ANGLE_SIN_HALF(theta_r,theta_s(2),phi_r,X)
                            IF (MINVAL(gammas)<FT%d0 .AND. LBOUND(FT%X,1)>0) RETURN
                            X1=MINVAL(gammas)
                            X2=MAXVAL(gammas)
                            !P=GET_LOCAL_LEG(FT,X1,X2)
                            !               CALL SET_LOCAL_SPLINE(FT,I1,I2,F_tmp(:,I1:I2))
                            DO I=1,2
                                c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,theta_s(I),phi_r,X)/gammas(:,I)/R_TWO
                                F=CALCULATE_BY_TABLE_DERIVATIVE(FT,gammas(:,I))
                                !F=CALCULATE_LOC_POL_DERIVATIVE(P,gammas(:,I))
                                S(I)=SUM(c*F*W)*SIN(theta_s(I))
                            ENDDO
                            !               FT%F(:,I1:I2)=F_tmp(:,I1:I2)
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
#ifdef USE_GAUSS
                            CALL GET_GAUSS_WEIGHTS_NODES(&
#else
                                CALL GET_NEWTON_COTES_WEIGHTS_NODES(&
#endif
                                    &phi_s(1),phi_s(2),&
                                        &theta_s(1),theta_s(2),X,Y,W)

                                    RES=C_ZERO
                                    RES=(D_NAN,D_NAN)
                                    gammas=GET_ANGLE_SIN_HALF(theta_r,Y,phi_r,X)
                                    X1=MINVAL(gammas)
                                    IF (MINVAL(gammas)<FT%d0 .AND. LBOUND(FT%X,1)>0) RETURN
                                    X2=MAXVAL(gammas)
                                    !   CALL SET_LOCAL_SPLINE(FT,I1,I2,F_tmp(:,I1:I2))
                                    !   P=GET_LOCAL_LEG(FT,X1,X2)
                                    c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,Y,phi_r,X)/gammas/R_TWO*COS(Y)
                                    F=CALCULATE_BY_TABLE_DERIVATIVE(FT,gammas)

                                    !F=CALCULATE_LOC_POL_DERIVATIVE(P,gammas)
                                    !   FT%F(:,I1:I2)=F_tmp(:,I1:I2)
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
