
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


    REAL(DP),PARAMETER::GEOM_STEP=1.090507732665258e0_DP**2

    REAL(DP),PARAMETER::LOG_GEOM_STEP=LOG(GEOM_STEP)
    INTEGER,PARAMETER :: QUADRATURE_ORDER=13

    REAL(DP),PARAMETER::X_CHANGE=0.5_DP

    INTEGER::K_series=0
    INTERFACE FILL_TABLE
        MODULE PROCEDURE FILL_TABLE_GENERAL
        MODULE PROCEDURE FILL_TABLE_CORRECTION
    ENDINTERFACE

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
        COMPLEX(DP),ALLOCATABLE::F(:,:)
        COMPLEX(DP)::D2(2)
    ENDTYPE

    TYPE TABLE_FUNC2
        REAL(DP)::d0=-R_ONE
        INTEGER::N=-1
        INTEGER::M=-1
        REAL(DP),ALLOCATABLE::X(:)
        COMPLEX(DP),ALLOCATABLE::F_sin(:,:)
        COMPLEX(DP),ALLOCATABLE::F_cos(:,:)
        COMPLEX(DP)::D2(2)
    ENDTYPE

    TYPE LOCAL_POL
        REAL(DP)::x1,x2
        COMPLEX(DP)::F(0:3)
    ENDTYPE	
    INTERFACE
        ELEMENTAL FUNCTION WEIGHT_FUNC(x) RESULT(RES)
            IMPORT DP
            REAL(DP),INTENT(IN)::x
            REAL(DP)::RES
        ENDFUNCTION

        ELEMENTAL FUNCTION ELEM_FUNC(x) RESULT(RES)
            IMPORT DP
            REAL(DP),INTENT(IN)::x
            REAL(DP)::RES
        ENDFUNCTION
    ENDINTERFACE


CONTAINS
    !#define USE_SPLINE	
    FUNCTION CREATE_TABLE(d,M) RESULT(RES)
        REAL(DP),INTENT(IN)::d
        INTEGER,INTENT(IN)::M
        TYPE(TABLE_FUNC)::RES
        CALL CREATE_INTERVALS(d,RES%X)
        RES%d0=d
        RES%N=SIZE(RES%X)
        RES%M=M
        ALLOCATE(RES%F(0:M,RES%N-1))
    ENDFUNCTION

    FUNCTION CREATE_TABLE2(d,M) RESULT(RES)
        REAL(DP),INTENT(IN)::d
        INTEGER,INTENT(IN)::M
        TYPE(TABLE_FUNC)::RES
        CALL CREATE_INTERVALS2(d,RES%X)
        RES%d0=d
        RES%N=SIZE(RES%X)-1
        RES%M=M
        ALLOCATE(RES%F(0:M,0:RES%N-1))
    ENDFUNCTION

    FUNCTION CREATE_TABLE3(d,M) RESULT(RES)
        REAL(DP),INTENT(IN)::d
        INTEGER,INTENT(IN)::M
        TYPE(TABLE_FUNC2)::RES
        CALL CREATE_INTERVALS2(d,RES%X)
        RES%d0=d
        RES%N=SIZE(RES%X)-1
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
        ALLOCATE(X(1:N))
        X(1)=d0/R_TWO
        DO I=2,N-1
            X(I)=X(I-1)*GEOM_STEP
        ENDDO
        X(N)=R_ONE
    ENDSUBROUTINE

    SUBROUTINE CREATE_INTERVALS2(d0,X)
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

    SUBROUTINE FILL_TABLE_GENERAL(FC,FT)
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(TABLE_FUNC),INTENT(INOUT)::FT
        REAL(DP)::W(SIZE(FC),0:FT%M)
        COMPLEX(DP)::S(0:FT%M)
        INTEGER::I,J,N,M,NF,I0
        N=FT%N
        M=FT%M
        NF=SIZE(FC)
        I0=LBOUND(FT%X,1)
        DO I=I0,N-1
            CALL CALCULATE_MOMENT_COEFFS_MANY2(FT%X(I),FT%X(I+1),NF,M,W)
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            FT%F(:,I)=MOMENTS_TO_LEG_COEFFS(S,FT%X(I),FT%X(I+1))
        ENDDO
        !IF (FT%M==3) CALL FIX_DISCONTINUTIES(FT)
#ifdef USE_SPLINE
        CALL GET_SECOND_DERIVATIVES_AT_ENDS()
        CALL CONVERT2SPLINE(FT)
#endif
    CONTAINS
        SUBROUTINE GET_SECOND_DERIVATIVES_AT_ENDS()
            COMPLEX(DP)::S(0:3)
            REAL(DP),PARAMETER::G1=1.090507732665258e0_DP
            REAL(DP),PARAMETER::x2=R_ONE/G1
            REAL(DP)::W(SIZE(FC),0:3)
            REAL(DP)::l
            IF (I0>0) THEN
                CALL CALCULATE_MOMENT_COEFFS_MANY2(FT%X(I0),FT%X(I0)*G1,SIZE(FC),3,W)
            ELSE
                CALL CALCULATE_MOMENT_COEFFS_MANY2(FT%X(I0),FT%X(I0+1)/G1,SIZE(FC),3,W)
            ENDIF
            DO J=0,3
                S(J)=SUM(FC*W(:,J))
            ENDDO
            IF (I0>0) THEN
                S=MOMENTS_TO_LEG_COEFFS(S,FT%X(1),FT%X(1)*G1)
                l=FT%X(1)*(G1-R_ONE)/R_TWO
            ELSE
                S=MOMENTS_TO_LEG_COEFFS(S,FT%X(I0),FT%X(I0+1)/G1)
                l=FT%X(1)/R_TWO
            ENDIF
            FT%D2(1)=(3.0_DP*S(2)-15.0_DP*S(3))/l/l

            CALL CALCULATE_MOMENT_COEFFS_MANY2(x2,R_ONE,SIZE(FC),3,W)
            DO J=0,3
                S(J)=SUM(FC*W(:,J))
            ENDDO
            S=MOMENTS_TO_LEG_COEFFS(S,x2,R_ONE)

            l=(R_ONE-x2)/R_TWO
            FT%D2(2)=(3.0_DP*S(2)+15.0_DP*S(3))/l/l

        ENDSUBROUTINE
    ENDSUBROUTINE

    SUBROUTINE FILL_TABLE_GENERAL2(FC,FT)
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(TABLE_FUNC),INTENT(INOUT)::FT
        REAL(DP)::W(SIZE(FC),0:FT%M)
        COMPLEX(DP)::S(0:FT%M)
        INTEGER::I,J,N,M,NF
        N=FT%N
        M=FT%M
        NF=SIZE(FC)
        DO I=0,N-1
            CALL CALCULATE_MOMENT_COEFFS_MANY2(FT%X(I),FT%X(I+1),NF,M,W)
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            FT%F(:,I)=MOMENTS_TO_LEG_COEFFS(S,FT%X(I),FT%X(I+1))
        ENDDO
        !IF (FT%M==3) CALL FIX_DISCONTINUTIES(FT)
#ifdef USE_SPLINE
        CALL GET_SECOND_DERIVATIVES_AT_ENDS()
        CALL CONVERT2SPLINE(FT)
#endif
    CONTAINS
        SUBROUTINE GET_SECOND_DERIVATIVES_AT_ENDS()
            COMPLEX(DP)::S(0:3)
            REAL(DP),PARAMETER::G1=1.090507732665258e0_DP
            REAL(DP),PARAMETER::x2=R_ONE/G1
            REAL(DP)::W(SIZE(FC),0:3)
            REAL(DP)::l
            CALL CALCULATE_MOMENT_COEFFS_MANY2(FT%X(0),FT%X(1)/G1,SIZE(FC),3,W)
            DO J=0,3
                S(J)=SUM(FC*W(:,J))
            ENDDO
            S=MOMENTS_TO_LEG_COEFFS(S,FT%X(0),FT%X(1)/G1)

            l=FT%X(1)/G1/R_TWO
            FT%D2(1)=(3.0_DP*S(2)-15.0_DP*S(3))/l/l

            CALL CALCULATE_MOMENT_COEFFS_MANY2(x2,R_ONE,SIZE(FC),3,W)
            DO J=0,3
                S(J)=SUM(FC*W(:,J))
            ENDDO
            S=MOMENTS_TO_LEG_COEFFS(S,x2,R_ONE)

            l=(R_ONE-x2)/R_TWO
            FT%D2(2)=(3.0_DP*S(2)+15.0_DP*S(3))/l/l
        ENDSUBROUTINE
    ENDSUBROUTINE	

    SUBROUTINE FILL_TABLE_COS(FC,FT,A,COR_FUNC)
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(TABLE_FUNC),INTENT(INOUT)::FT
        COMPLEX(DP),OPTIONAL,INTENT(IN)::A
        PROCEDURE(ASSYMP_MOMENTS10),POINTER,OPTIONAL,INTENT(IN)::COR_FUNC
        REAL(DP)::W(SIZE(FC),0:FT%M)
        COMPLEX(DP)::S(0:FT%M)
        REAL(DP)::Y(LBOUND(FT%X,1):UBOUND(FT%X,1))
        COMPLEX(DP)::C(0:10)
        INTEGER::I,J,N,M,NF,I0
        N=FT%N
        M=FT%M
        NF=SIZE(FC)
        I0=LBOUND(FT%X,1)
        Y=R_ONE-R_TWO*FT%X**2

        DO I=N-1,I0,-1
            W=PROCESS_LEG_POLS_TYPE1(Y(I+1),Y(I),NF,FT%M)
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            IF (PRESENT(A)) THEN
                C=A*COR_FUNC(FT%X(I),FT%X(I+1))
                FT%F(:,I)=S+C(0:FT%M)
            ELSE
                FT%F(:,I)=S
            ENDIF
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE FILL_TABLE_SINCOS(FC,FT,A,COR_FUNC,COR_FUNC2)
        COMPLEX(DP),INTENT(IN)::FC(1:)
        TYPE(TABLE_FUNC2),INTENT(INOUT)::FT
        COMPLEX(DP),OPTIONAL,INTENT(IN)::A
        PROCEDURE(ASSYMP_MOMENTS),POINTER,INTENT(IN)::COR_FUNC
        PROCEDURE(ASSYMP_MOMENTS10),POINTER,OPTIONAL,INTENT(IN)::COR_FUNC2
        REAL(DP)::W(SIZE(FC),0:FT%M)
        COMPLEX(DP)::S(0:FT%M)
        COMPLEX(DP)::MM(0:5)
        REAL(DP)::Y(LBOUND(FT%X,1):UBOUND(FT%X,1))
        COMPLEX(DP)::C(0:10)
        INTEGER::I,J,N,M,NF,I0
        N=FT%N
        M=FT%M
        NF=SIZE(FC)
        I0=LBOUND(FT%X,1)
        Y=R_ONE-R_TWO*FT%X**2

        DO I=0,N-1
            CALL CALCULATE_MOMENT_COEFFS_MANY2(FT%X(I),FT%X(I+1),NF,M,W)
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            MM=COR_FUNC(FT%X(I),FT%X(I+1))
            S=MM(0:M)*A+S
            FT%F_sin(:,I)=MOMENTS_TO_LEG_COEFFS(S,FT%X(I),FT%X(I+1))
            IF (FT%X(I+1)>=X_CHANGE) EXIT
        ENDDO

        DO I=N-1,I0,-1
            W=PROCESS_LEG_POLS_TYPE1(Y(I+1),Y(I),NF,FT%M)
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            IF (PRESENT(A)) THEN
                C=A*COR_FUNC2(FT%X(I),FT%X(I+1))
                FT%F_cos(:,I)=S+C(0:FT%M)
            ELSE
                FT%F_cos(:,I)=S
            ENDIF
            IF (FT%X(I)<=X_CHANGE) EXIT
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE FILL_TABLE_CORRECTION(FC,A,COR_FUNC,FT)
        COMPLEX(DP),INTENT(IN)::FC(1:)
        COMPLEX(DP),INTENT(IN)::A
        PROCEDURE(ASSYMP_MOMENTS),POINTER,INTENT(IN)::COR_FUNC
        TYPE(TABLE_FUNC),INTENT(INOUT)::FT
        REAL(DP)::W(SIZE(FC),0:FT%M)
        COMPLEX(DP)::S(0:FT%M)
        COMPLEX(DP)::MM(0:5)
        INTEGER::I,J,N,M,NF,I0
        N=FT%N
        M=FT%M
        NF=SIZE(FC)
        I0=LBOUND(FT%X,1)
        DO I=I0,N-1
            CALL CALCULATE_MOMENT_COEFFS_MANY2(FT%X(I),FT%X(I+1),NF,M,W)
            DO J=0,M
                S(J)=SUM(FC*W(:,J))
            ENDDO
            MM=COR_FUNC(FT%X(I),FT%X(I+1))
            S=MM(0:M)*A+S
            FT%F(:,I)=MOMENTS_TO_LEG_COEFFS(S,FT%X(I),FT%X(I+1))
        ENDDO
        IF (FT%M==3)  THEN
            !CALL CONVERT2SPLINE(FT) 
            !CALL CONVERT2SPLINE_D1(FT) 
        ENDIF
#ifdef USE_SPLINE
        CALL GET_SECOND_DERIVATIVES_AT_ENDS()
        CALL CONVERT2SPLINE(FT)
#endif
        !CALL FIX_DISCONTINUTIES(FT)
    CONTAINS
        SUBROUTINE GET_SECOND_DERIVATIVES_AT_ENDS()
            COMPLEX(DP)::S(0:3)
            REAL(DP),PARAMETER::G1=1.090507732665258e0_DP
            REAL(DP),PARAMETER::x2=R_ONE/G1
            REAL(DP)::W(SIZE(FC),0:3)
            REAL(DP)::l
            COMPLEX(DP)::MM(0:5)
            IF (I0>0) THEN
                CALL CALCULATE_MOMENT_COEFFS_MANY2(FT%X(I0),FT%X(I0)*G1,SIZE(FC),3,W)
            ELSE
                CALL CALCULATE_MOMENT_COEFFS_MANY2(FT%X(I0),FT%X(I0+1)/G1,SIZE(FC),3,W)
            ENDIF
            DO J=0,3
                S(J)=SUM(FC*W(:,J))
            ENDDO
            IF (I0>0) THEN
                MM=A*COR_FUNC(FT%X(I0),FT%X(I0)*G1)
                S=S+MM(0:3)
                S=MOMENTS_TO_LEG_COEFFS(S,FT%X(I0),FT%X(I0)*G1)
                l=FT%X(I0)*(G1-R_ONE)/R_TWO
            ELSE
                CALL CALCULATE_MOMENT_COEFFS_MANY2(FT%X(I0),FT%X(I0+1)/G1,SIZE(FC),3,W)
                MM=A*COR_FUNC(FT%X(I0),FT%X(I0+1)/G1)
                S=S+MM(0:3)
                S=MOMENTS_TO_LEG_COEFFS(S,FT%X(I0),FT%X(I0+1)/G1)
                l=FT%X(I0+1)/G1/R_TWO
            ENDIF

            FT%D2(1)=(3.0_DP*S(2)-15.0_DP*S(3))/l/l

            CALL CALCULATE_MOMENT_COEFFS_MANY2(x2,R_ONE,SIZE(FC),3,W)
            DO J=0,3
                S(J)=SUM(FC*W(:,J))
            ENDDO
            MM=A*COR_FUNC(x2,R_ONE)
            S=S+MM(0:3)
            S=MOMENTS_TO_LEG_COEFFS(S,x2,R_ONE)

            l=(R_ONE-x2)/R_TWO
            FT%D2(2)=(3.0_DP*S(2)+15.0_DP*S(3))/l/l

        ENDSUBROUTINE
    ENDSUBROUTINE		

    SUBROUTINE FIX_DISCONTINUTIES(FT)
        TYPE(TABLE_FUNC),INTENT(INOUT)::FT
        INTEGER::I,N
        COMPLEX(DP)::F1,F2,DF1,DF2
        COMPLEX(DP)::TMP(0:3,1:FT%N)
        REAL(DP)::l
        l=(FT%X(2)-FT%X(1))
        F1=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,1),FT%X(1),FT%X(1),FT%X(2))
        DF1=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,1),FT%X(1),FT%X(1),FT%X(2))

        F2=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,1),FT%X(2),FT%X(1),FT%X(2))
        F2=(F2+COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,2),FT%X(2),FT%X(2),FT%X(3)))/R_TWO

        DF2=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,1),FT%X(2),FT%X(1),FT%X(2))
        DF2=(DF2+COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,2),FT%X(2),FT%X(2),FT%X(3)))/R_TWO

        DF1=DF1*l/R_TWO
        DF2=DF2*l/R_TWO

        TMP(:,1)=UPDATE_COEFS(F1,F2,DF1,DF2)
        DO I=2,FT%N-2
            l=(FT%X(I+1)-FT%X(I))
            F1=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,I-1),FT%X(I),FT%X(I-1),FT%X(I))
            F1=(F1+COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,I),FT%X(I),FT%X(I),FT%X(I+1)))/R_TWO

            DF1=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,I-1),FT%X(I),FT%X(I-1),FT%X(I))
            DF1=(DF1+COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,I),FT%X(I),FT%X(I),FT%X(I+1)))/R_TWO

            F2=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,I+1),FT%X(I+1),FT%X(I+1),FT%X(I+2))
            F2=(F2+COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,I),FT%X(I+1),FT%X(I),FT%X(I+1)))/R_TWO

            DF2=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,I+1),FT%X(I+1),FT%X(I+1),FT%X(I+2))
            DF2=(DF2+COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,I),FT%X(I+1),FT%X(I),FT%X(I+1)))/R_TWO


            DF1=DF1*l/R_TWO
            DF2=DF2*l/R_TWO
            TMP(:,I)=UPDATE_COEFS(F1,F2,DF1,DF2)
        ENDDO
        I=FT%N-1

        l=(FT%X(I+1)-FT%X(I))
        F1=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,I-1),FT%X(I),FT%X(I-1),FT%X(I))
        F1=(F1+COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,I),FT%X(I),FT%X(I),FT%X(I+1)))/R_TWO

        DF1=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,I-1),FT%X(I),FT%X(I-1),FT%X(I))
        DF1=(DF1+COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,I),FT%X(I),FT%X(I),FT%X(I+1)))/R_TWO

        F2=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,I),FT%X(I+1),FT%X(I),FT%X(I+1))
        DF2=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,I),FT%X(I+1),FT%X(I),FT%X(I+1))

        DF1=DF1*l/R_TWO
        DF2=DF2*l/R_TWO
        TMP(:,I)=UPDATE_COEFS(F1,F2,DF1,DF2)

        FT%F=TMP
    CONTAINS
        FUNCTION UPDATE_COEFS(F1,F2,DF1,DF2) RESULT(RES)
            COMPLEX(DP),INTENT(IN)::F1,F2,DF1,DF2
            COMPLEX(DP)::RES(0:3)
            RES(0) =  F2/2e0_DP+F1/2e0_DP-DF2/6e0_DP+DF1/6.0_DP
            RES(1) = (3e0_DP*F2)/5e0_DP&
                &+((-3e0_DP)*F1)/5e0_DP-DF2/10.0_DP-DF1/10.0_DP
            RES(2) = DF2/6.0_DP-DF1/6.0_DP
            RES(3) = (-F2/10.0_DP)+F1/10.0_DP&
                &+DF2/10.0_DP+DF1/10.0_DP
        ENDFUNCTION
    ENDSUBROUTINE

    SUBROUTINE CONVERT2SPLINE(FT)
        USE SPLINE_MODULE 
        TYPE(TABLE_FUNC),INTENT(INOUT)::FT
        INTEGER::I,N,I0
        COMPLEX(DP)::F(0:4,LBOUND(FT%X,1):FT%N),Y(LBOUND(FT%X,1):FT%N)
        COMPLEX(DP)::d2(2)
        COMPLEX(DP)::w1,w2
        REAL(DP)::l
        N=FT%N
        I0=LBOUND(FT%X,1)
        !		Y(I0)=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,I0),FT%X(I0),FT%X(I0),FT%X(I0+1))
        DO I=I0,N-1
            Y(I)=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,I),FT%X(I),FT%X(I),FT%X(I+1))
        ENDDO
        Y(N)=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,N-1),FT%X(N),FT%X(N-1),FT%X(N))

        IF (FT%M /= 3 ) THEN
            FT%M=3
            DEALLOCATE(FT%F)
            ALLOCATE(FT%F(0:3,I0:N-1))
        ENDIF
        FT%F=CREATE_SPLINE(FT%X,Y,[1,1],FT%D2)
        !		DO I=I0,N-1
        !			PRINT*,I, FT%F(:,I)
        !		ENDDO
        !		FT%F=F(4:1:-1,:)
    ENDSUBROUTINE

    SUBROUTINE CONVERT2SPLINE2(FT)
        USE SPLINE_MODULE 
        TYPE(TABLE_FUNC),INTENT(INOUT)::FT
        INTEGER::I,N
        COMPLEX(DP)::F(0:4,1:FT%N),Y(1:FT%N)
        COMPLEX(DP)::d2(2)
        COMPLEX(DP)::w1,w2
        REAL(DP)::l
        N=FT%N
        Y=FT%F(0,:)
        IF (FT%M /= 3 ) THEN
            FT%M=3
            DEALLOCATE(FT%F)
            ALLOCATE(FT%F(0:3,1:N))
        ENDIF

        FT%F=CREATE_SPLINE(FT%X,Y,[1,1],FT%D2)

        !		FT%F=F(4:1:-1,:)
    ENDSUBROUTINE


    ELEMENTAL FUNCTION CALCULATE_BY_SPLINE_TABLE(FT,x,K) RESULT(RES)
        TYPE(TABLE_FUNC),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x
        INTEGER,OPTIONAL,INTENT(IN)::K
        COMPLEX(DP)::RES
        INTEGER::I,K1
        REAL(DP)::y
        I=GET_POSITION(x,FT%d0)

        IF (I<LBOUND(FT%X,1)) THEN
            !			STOP
        ENDIF
        y=x-FT%X(I)
        RES=COMPUTE_POLYNOMIAL(FT%F(:,I),y)		
    ENDFUNCTION



    ELEMENTAL FUNCTION CALCULATE_BY_TABLE(FT,x,K) RESULT(RES)
        TYPE(TABLE_FUNC),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x
        INTEGER,OPTIONAL,INTENT(IN)::K
        COMPLEX(DP)::RES
        INTEGER::I,K1
        I=GET_POSITION(x,FT%d0)

        IF (I<LBOUND(FT%X,1)) THEN
            !			STOP
        ENDIF

        IF (.NOT. PRESENT(K))  THEN
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,I),x,FT%X(I),FT%X(I+1))
        ELSE
            K1=MIN(K,FT%M)
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(0:K1,I),x,FT%X(I),FT%X(I+1))
        ENDIF
    ENDFUNCTION

    ELEMENTAL FUNCTION CALCULATE_BY_TABLE2(FT,x,K) RESULT(RES)
        TYPE(TABLE_FUNC2),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x
        INTEGER,OPTIONAL,INTENT(IN)::K
        COMPLEX(DP)::RES
        INTEGER::I,K1
        REAL(DP)::y,y1,y2
        I=GET_POSITION(x,FT%d0)

        IF (I<LBOUND(FT%X,1)) THEN
            !			STOP
        ENDIF
       
        K1=FT%M
        IF (PRESENT(K))  K1=MIN(K1,K)
        IF (X<X_CHANGE) THEN
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_sin(0:K1,I),x,FT%X(I),FT%X(I+1))
        ELSE
            y=R_ONE-R_TWO*x**2
            y1=R_ONE-R_TWO*FT%X(I+1)**2
            y2=R_ONE-R_TWO*FT%X(I)**2
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F_cos(:,I),y,y1,y2)
        ENDIF
    ENDFUNCTION

    ELEMENTAL FUNCTION CALCULATE_BY_TABLE_DERIVATIVE(FT,x,K) RESULT(RES)
        TYPE(TABLE_FUNC),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x
        INTEGER,OPTIONAL,INTENT(IN)::K
        COMPLEX(DP)::RES
        INTEGER::I,K1
        I=GET_POSITION(x,FT%d0)

        IF (I<LBOUND(FT%X,1)) THEN
            STOP
        ENDIF

        IF (.NOT. PRESENT(K))  THEN
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,I),x,FT%X(I),FT%X(I+1))
        ELSE
            K1=MIN(K,FT%M)
            RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(0:K1,I),x,FT%X(I),FT%X(I+1))
        ENDIF
    ENDFUNCTION
    ELEMENTAL FUNCTION CALCULATE_BY_TABLE_COS(FT,x,K) RESULT(RES)
        TYPE(TABLE_FUNC),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x
        INTEGER,OPTIONAL,INTENT(IN)::K
        COMPLEX(DP)::RES
        INTEGER::I,K1
        REAL(DP)::y,y1,y2
        I=GET_POSITION(x,FT%d0)
        y=R_ONE-R_TWO*x**2
        IF (I<LBOUND(FT%X,1)) THEN
            STOP
        ENDIF
        y1=R_ONE-R_TWO*FT%X(I+1)**2
        y2=R_ONE-R_TWO*FT%X(I)**2
        RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(FT%F(:,I),y,y1,y2)
    ENDFUNCTION

    ELEMENTAL FUNCTION CALCULATE_BY_TABLE_DERIVATIVE_COS(FT,x,K) RESULT(RES)
        TYPE(TABLE_FUNC),INTENT(IN)::FT
        REAL(DP),INTENT(IN)::x
        INTEGER,OPTIONAL,INTENT(IN)::K
        COMPLEX(DP)::RES
        INTEGER::I,K1
        REAL(DP)::y,y1,y2
        I=GET_POSITION(x,FT%d0)
        y=R_ONE-R_TWO*x**2
        IF (I<LBOUND(FT%X,1)) THEN
            STOP
        ENDIF
        y1=R_ONE-R_TWO*FT%X(I+1)**2
        y2=R_ONE-R_TWO*FT%X(I)**2
        RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(FT%F(:,I),y,y1,y2)
    ENDFUNCTION


    ELEMENTAL FUNCTION CALCULATE_LOC_POL_DERIVATIVE(P,x) RESULT(RES)
        TYPE(LOCAL_POL),INTENT(IN)::P
        REAL(DP),INTENT(IN)::x
        COMPLEX(DP)::RES
        INTEGER::I,K1
        RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL_DERIVATIVE(P%F,x,P%X1,P%X2)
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
                    TYPE(LOCAL_POL)::P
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
                            !				CALL SET_LOCAL_SPLINE(FT,I1,I2,F_tmp(:,I1:I2))
                            DO I=1,2
                                c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,theta_s(I),phi_r,X)/gammas(:,I)/R_TWO
                                F=CALCULATE_BY_TABLE_DERIVATIVE(FT,gammas(:,I))
                                !F=CALCULATE_LOC_POL_DERIVATIVE(P,gammas(:,I))
                                S(I)=SUM(c*F*W)*SIN(theta_s(I))
                            ENDDO
                            !				FT%F(:,I1:I2)=F_tmp(:,I1:I2)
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
                            TYPE(LOCAL_POL)::P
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
                                    !	CALL SET_LOCAL_SPLINE(FT,I1,I2,F_tmp(:,I1:I2))
                                    !	P=GET_LOCAL_LEG(FT,X1,X2)
                                    c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,Y,phi_r,X)/gammas/R_TWO*COS(Y)
                                    F=CALCULATE_BY_TABLE_DERIVATIVE(FT,gammas)

                                    !F=CALCULATE_LOC_POL_DERIVATIVE(P,gammas)
                                    !	FT%F(:,I1:I2)=F_tmp(:,I1:I2)
                                    S=SUM(c*F*W)
                                    RES=S
                                ENDFUNCTION 

                            ENDFUNCTION

                            ELEMENTAL	FUNCTION GET_ANGLE_SIN_HALF(theta1,theta2,phi1,phi2) RESULT(RES)
                                REAL(DP),INTENT(IN)::theta1,theta2,phi1,phi2
                                REAL(DP)::RES
                                RES=SQRT(SIN((theta1-theta2)/2.0_DP)**2+SIN(theta1)*SIN(theta2)*SIN((phi1-phi2)/2.0_DP)**2)
                            ENDFUNCTION

                            ELEMENTAL	FUNCTION GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta1,theta2,phi1,phi2) RESULT(RES)
                                REAL(DP),INTENT(IN)::theta1,theta2,phi1,phi2
                                REAL(DP)::RES
                                RES=SIN((theta1-theta2))/R_TWO+COS(theta1)*SIN(theta2)*SIN((phi1-phi2)/2.0_DP)**2
                            ENDFUNCTION
                            ELEMENTAL	FUNCTION GET_ANGLE_SIN_HALF_PHI_DERIV_NUM(theta1,theta2,phi1,phi2) RESULT(RES)
                                REAL(DP),INTENT(IN)::theta1,theta2,phi1,phi2
                                REAL(DP)::RES
                                RES=SIN(theta1)*SIN(theta2)*SIN((phi1-phi2))/2.0_DP
                            ENDFUNCTION


                            ELEMENTAL FUNCTION CONST_ONE(x) RESULT(RES)
                                REAL(DP),INTENT(IN)::x
                                REAL(DP)::RES
                                RES=R_ONE
                            ENDFUNCTION

                        END MODULE  TABLE_INTEGRATION_MODULE
