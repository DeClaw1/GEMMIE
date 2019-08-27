!Formulas from ../Notes/legendre_polynomials.pdf
!Author=Mikhail Kruglyakov
!Created=Tue 02 Oct 2018 05:26:16 PM CEST
MODULE  LEGENDRE_POLYNOMIALS_MODULE
    USE LATERAL_DATA_TYPES_MODULE
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PRIVATE

    INTEGER,PUBLIC,PARAMETER:: PolS=1
    INTEGER,PUBLIC,PARAMETER:: PolD=2

    INTERFACE GET_NEXT_POL !\eqref{calc_P}
        MODULE PROCEDURE GET_NEXT_POL_VEC,&
            & GET_NEXT_POL_SCAL, GET_NEXT_POL_VEC2
        MODULE PROCEDURE GET_NEXT_POL_SCAL_SCALED
    ENDINTERFACE
    !!!!!!!! DERIVATIVES ARE SCALED by n !!!!
    INTERFACE GET_NEXT_DER_POL !\eqref{calc_P}
        MODULE PROCEDURE GET_NEXT_DER_POL_VEC,&
            & GET_NEXT_DER_POL_SCAL, GET_NEXT_DER_POL_VEC2
        MODULE PROCEDURE GET_NEXT_DER_POL_VEC_SCALED
        MODULE PROCEDURE GET_NEXT_DER_POL_VEC2_SCALED
        MODULE PROCEDURE GET_NEXT_DER_POL_SCAL_SCALED
    ENDINTERFACE

    !!!!!!!! SECOND DERIVATIVES ARE SCALED by n^2 !!!!
    INTERFACE GET_NEXT_DER2_POL !\eqref{calc_P}
        MODULE PROCEDURE GET_NEXT_DER2_POL_VEC,&
            & GET_NEXT_DER2_POL_SCAL, GET_NEXT_DER2_POL_VEC2
        MODULE PROCEDURE GET_NEXT_DER2_POL_VEC_SCALED
        MODULE PROCEDURE GET_NEXT_DER2_POL_VEC2_SCALED
    ENDINTERFACE

    INTERFACE GET_INITIAL_FOR_DER_POLS
        MODULE PROCEDURE GET_INITIAL_FOR_DER_POLS1
        MODULE PROCEDURE GET_INITIAL_FOR_DER_POLS2
    ENDINTERFACE

    INTERFACE  GET_NEXT_DDELTA_POL
        MODULE PROCEDURE GET_NEXT_DDELTA_POL1,GET_NEXT_DDELTA_POL2
        MODULE PROCEDURE GET_NEXT_DDELTA_POL1_SCALED,GET_NEXT_DDELTA_POL2_SCALED
    ENDINTERFACE

    INTERFACE  GET_NEXT_DDELTA_POL_DERIV
        MODULE PROCEDURE GET_NEXT_DDELTA_POL_DERIV_AS_IS
        MODULE PROCEDURE GET_NEXT_DDELTA_POL_DERIV_SCALED
    ENDINTERFACE

    INTERFACE GET_INITIAL_FOR_POLS
        MODULE PROCEDURE GET_INITIAL_FOR_POLS_PHI,GET_INITAL_FOR_POLS_THETA
        MODULE PROCEDURE GET_INITIAL_FOR_POLS_DOUBLE
    ENDINTERFACE

    INTERFACE UPDATE_REC
        MODULE PROCEDURE UPDATE_REC_SCAL
        MODULE PROCEDURE UPDATE_REC_VEC
        MODULE PROCEDURE UPDATE_REC_VEC2
    ENDINTERFACE

    PUBLIC:: GET_NEXT_POL
    PUBLIC:: GET_NEXT_DER_POL
    PUBLIC:: GET_NEXT_DER2_POL
    PUBLIC:: GET_INITIAL_FOR_DER_POLS
    PUBLIC:: GET_INITIAL_FOR_POLS
    PUBLIC:: UPDATE_REC
    PUBLIC:: GET_NEXT_INT_POL
    PUBLIC:: GET_NEXT_DELTA_POL
    PUBLIC:: GET_NEXT_DDELTA_POL
    PUBLIC:: GET_NEXT_DDELTA_POL_DERIV
    PUBLIC:: INITIALIZE_DELTA_POLS
CONTAINS
    FUNCTION GET_NEXT_POL_SCAL(N,z,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::z,P1,P2
        REAL(DP)::RES
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*z*P1-(R_ONE-t)*P2
    ENDFUNCTION

    FUNCTION GET_NEXT_POL_SCAL_SCALED(N,z,P1,P2,ALPHA2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::z,P1,P2,ALPHA2
        REAL(DP)::RES
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*z*P1-(R_ONE-t)*P2*ALPHA2
    ENDFUNCTION
    FUNCTION GET_NEXT_POL_VEC(N,z,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::z(:),P1(:),P2(:)
        REAL(DP)::RES(SIZE(z))
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*z*P1-(R_ONE-t)*P2
    ENDFUNCTION

    FUNCTION GET_NEXT_POL_VEC2(N,z,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::z(:,:),P1(:,:),P2(:,:)
        REAL(DP)::RES(SIZE(z,1),SIZE(z,2))
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*z*P1-(R_ONE-t)*P2
    ENDFUNCTION

    FUNCTION GET_NEXT_DER_POL_SCAL(N,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1,P2
        REAL(DP)::RES
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*P1+P2*(R_ONE-R_TWO*t)
    ENDFUNCTION
    FUNCTION GET_NEXT_DER_POL_VEC(N,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1(:),P2(:)
        REAL(DP)::RES(SIZE(P1))
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*P1+P2*(R_ONE-R_TWO*t)
    ENDFUNCTION


    FUNCTION GET_NEXT_DER_POL_VEC2(N,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1(:,:),P2(:,:)
        REAL(DP)::RES(SIZE(P1,1),SIZE(P2,2))
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*P1+P2*(R_ONE-R_TWO*t)
    ENDFUNCTION

    FUNCTION GET_NEXT_DER_POL_SCAL_SCALED(N,P1,P2,ALPHA2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1,P2,ALPHA2
        REAL(DP)::RES
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*P1+P2*(R_ONE-R_TWO*t)*ALPHA2
    ENDFUNCTION
    FUNCTION GET_NEXT_DER_POL_VEC_SCALED(N,P1,P2,ALPHA2) RESULT(RES) 
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1(:),P2(:)
        REAL(DP),INTENT(IN)::ALPHA2
        REAL(DP)::RES(SIZE(P1))
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*P1+P2*(R_ONE-R_TWO*t)*ALPHA2
    ENDFUNCTION
    FUNCTION GET_NEXT_DER_POL_VEC2_SCALED(N,P1,P2,ALPHA2) RESULT(RES) 
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1(:,:),P2(:,:)
        REAL(DP),INTENT(IN)::ALPHA2
        REAL(DP)::RES(SIZE(P1,1),SIZE(P2,2))
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*P1+P2*(R_ONE-R_TWO*t)*ALPHA2
    ENDFUNCTION

    FUNCTION GET_NEXT_DER2_POL_SCAL(N,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1,P2
        REAL(DP)::RES
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*(R_ONE-t)*P1+P2*(R_ONE-R_TWO*t)**R_TWO
    ENDFUNCTION
    FUNCTION GET_NEXT_DER2_POL_VEC(N,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1(:),P2(:)
        REAL(DP)::RES(SIZE(P1))
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*(R_ONE-t)*P1+P2*(R_ONE-R_TWO*t)**R_TWO
    ENDFUNCTION


    FUNCTION GET_NEXT_DER2_POL_VEC2(N,P1,P2) RESULT(RES) !\eqref{calc_P}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1(:,:),P2(:,:)
        REAL(DP)::RES(SIZE(P1,1),SIZE(P2,2))
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*(R_ONE-t)*P1+P2*(R_ONE-R_TWO*t)**R_TWO
    ENDFUNCTION

    FUNCTION GET_NEXT_DER2_POL_VEC_SCALED(N,P1,P2,ALPHA2) RESULT(RES) 
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1(:),P2(:)
        REAL(DP),INTENT(IN)::ALPHA2
        REAL(DP)::RES(SIZE(P1))
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*(R_ONE-t)*P1+P2*(R_ONE-R_TWO*t)**R_TWO*ALPHA2
    ENDFUNCTION

    FUNCTION GET_NEXT_DER2_POL_VEC2_SCALED(N,P1,P2,ALPHA2) RESULT(RES) 
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::P1(:,:),P2(:,:)
        REAL(DP),INTENT(IN)::ALPHA2
        REAL(DP)::RES(SIZE(P1,1),SIZE(P2,2))
        REAL(DP)::t
        t=R_ONE/N
        RES=(R_TWO-t)*(R_ONE-t)*P1+P2*(R_ONE-R_TWO*t)**R_TWO*ALPHA2
    ENDFUNCTION

    FUNCTION GET_NEXT_INT_POL(N,z,W1,W2) RESULT(RES)
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::z(2)
        REAL(DP),INTENT(IN)::W1(2,2),W2(2,2)
        REAL(DP)::RES(2,2)
        REAL(DP)::t,q1(2),q2(2)
        t=R_ONE/(N+R_ONE)
        q1=(W1(:,1)+W1(:,2))/R_TWO
        q2=(W2(:,1)+W2(:,2))/R_TWO
        RES(:,1)=(R_TWO-R_ONE*t)*z*q1+t*q2
        RES(:,2)=(R_TWO-R_ONE*t)*z*q1-(R_TWO-t)*q2
    ENDFUNCTION

    FUNCTION GET_NEXT_DELTA_POL(N,s,l,W1,W2) RESULT(RES)  !\eqref{def_DP, calc_DP}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::s,l
        REAL(DP),INTENT(IN)::W1(PolS:PolD),W2(PolS:PolD)
        REAL(DP)::RES(PolS:PolD)
        REAL(DP)::t,q(PolS:PolD)
        t=R_ONE/(N)
        q(PolS)=s*W1(PolS)+l*W1(PolD)
        q(PolD)=s*W1(PolD)+l*W1(PolS)
        RES=(R_TWO-t)*q-(R_ONE-t)*W2
    ENDFUNCTION

    FUNCTION GET_NEXT_DDELTA_POL1(N,F,W1,W2) RESULT(RES)  !\eqref{def_DP, calc_DP}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::F(PolS:PolD,PolS:PolD)
        REAL(DP),INTENT(IN)::W1(PolS:PolD,PolS:PolD),W2(Pols:PolD,PolS:PolD)
        REAL(DP)::RES(PolS:PolD,PolS:PolD)
        REAL(DP)::t,q(PolS:PolD,PolS:PolD)
        t=R_ONE/(N)
        q(PolS,PolS)=    F(PolS,PolS)*W1(PolS,PolS)+F(PolS,PolD)*W1(PolS,PolD)+&
            &F(PolD,PolS)*W1(PolD,PolS)+F(PolD,PolD)*W1(PolD,PolD)

        q(PolD,PolS)=    F(PolS,PolS)*W1(PolD,PolS)+F(PolS,PolD)*W1(PolD,PolD)+&
            &F(PolD,PolS)*W1(PolS,PolS)+F(PolD,PolD)*W1(PolS,PolD)

        q(PolS,PolD)=    F(PolS,PolS)*W1(PolS,PolD)+F(PolS,PolD)*W1(PolS,PolS)+&
            &F(PolD,PolS)*W1(PolD,PolD)+F(PolD,PolD)*W1(PolD,PolS)

        q(PolD,PolD)=    F(PolS,PolS)*W1(PolD,PolD)+F(PolS,PolD)*W1(PolD,PolS)+&
            &F(PolD,PolS)*W1(PolS,PolD)+F(PolD,PolD)*W1(PolS,PolS)

        RES=(R_TWO-t)*q-(R_ONE-t)*W2
    ENDFUNCTION

    FUNCTION GET_NEXT_DDELTA_POL2(N,F1,F2,W1,W2) RESULT(RES)  !\eqref{def_DP, calc_DP}
        INTEGER,INTENT(IN)::N
        REAL(DP),DIMENSION(PolS:PolD,PolS:PolD), INTENT(IN)::F1,F2
        REAL(DP),DIMENSION(PolS:PolD,PolS:PolD),INTENT(IN)::W1,W2
        REAL(DP)::RES(PolS:PolD,PolS:PolD)
        REAL(DP)::t,q(PolS:PolD,PolS:PolD)
        t=R_ONE/(N)
        q(PolS,PolS)=    F1(PolS,PolS)*W1(PolS,PolS)+F2(PolS,PolD)*W1(PolS,PolD)+&
            &F1(PolD,PolS)*W1(PolD,PolS)+F2(PolD,PolD)*W1(PolD,PolD)

        q(PolD,PolS)=    F1(PolS,PolS)*W1(PolD,PolS)+F2(PolS,PolD)*W1(PolD,PolD)+&
            &F1(PolD,PolS)*W1(PolS,PolS)+F2(PolD,PolD)*W1(PolS,PolD)

        q(PolS,PolD)=    F1(PolS,PolS)*W1(PolS,PolD)+F1(PolS,PolD)*W1(PolS,PolS)+&
            &F1(PolD,PolS)*W1(PolD,PolD)+F1(PolD,PolD)*W1(PolD,PolS)

        q(PolD,PolD)=    F1(PolS,PolS)*W1(PolD,PolD)+F1(PolS,PolD)*W1(PolD,PolS)+&
            &F1(PolD,PolS)*W1(PolS,PolD)+F1(PolD,PolD)*W1(PolS,PolS)

        RES=(R_TWO-t)*q-(R_ONE-t)*W2
    ENDFUNCTION

    FUNCTION GET_NEXT_DDELTA_POL_DERIV_AS_IS(N,F0,F1,F2,DW1,DW2,W1) RESULT(RES)  !\eqref{def_DP, calc_DP}
        INTEGER,INTENT(IN)::N
        REAL(DP),DIMENSION(PolS:PolD,PolS:PolD), INTENT(IN)::F0,F1,F2
        REAL(DP),DIMENSION(PolS:PolD,PolS:PolD),INTENT(IN)::DW1,DW2
        REAL(DP),DIMENSION(PolS:PolD,PolS:PolD),INTENT(IN)::W1
        REAL(DP)::RES(PolS:PolD,PolS:PolD)
        REAL(DP)::t,q(PolS:PolD,PolS:PolD)
        t=R_ONE/(N)
        q(PolS,PolS)=    F0(PolS,PolS)*DW1(PolS,PolS)+F0(PolS,PolD)*DW1(PolS,PolD)+&
            &F0(PolD,PolS)*DW1(PolD,PolS)+F0(PolD,PolD)*DW1(PolD,PolD)

        q(PolD,PolS)=    F0(PolS,PolS)*DW1(PolD,PolS)+F0(PolS,PolD)*DW1(PolD,PolD)+&
            &F0(PolD,PolS)*DW1(PolS,PolS)+F0(PolD,PolD)*DW1(PolS,PolD)

        q(PolS,PolD)=    F0(PolS,PolS)*DW1(PolS,PolD)+F0(PolS,PolD)*DW1(PolS,PolS)+&
            &F0(PolD,PolS)*DW1(PolD,PolD)+F0(PolD,PolD)*DW1(PolD,PolS)

        q(PolD,PolD)=    F0(PolS,PolS)*DW1(PolD,PolD)+F0(PolS,PolD)*DW1(PolD,PolS)+&
            &F0(PolD,PolS)*DW1(PolS,PolD)+F0(PolD,PolD)*DW1(PolS,PolS)

        RES=(R_TWO-t)*q-(R_ONE-t)*DW2
        q(PolS,PolS)=    F1(PolS,PolS)*W1(PolS,PolS)+F1(PolS,PolD)*W1(PolS,PolD)+&
            &F1(PolD,PolS)*W1(PolD,PolS)+F1(PolD,PolD)*W1(PolD,PolD)

        q(PolD,PolS)=    F1(PolS,PolS)*W1(PolD,PolS)+F1(PolS,PolD)*W1(PolD,PolD)+&
            &F1(PolD,PolS)*W1(PolS,PolS)+F1(PolD,PolD)*W1(PolS,PolD)

        q(PolS,PolD)=    F2(PolS,PolS)*W1(PolS,PolD)+F2(PolS,PolD)*W1(PolS,PolS)+&
            &F2(PolD,PolS)*W1(PolD,PolD)+F2(PolD,PolD)*W1(PolD,PolS)

        q(PolD,PolD)=    F2(PolS,PolS)*W1(PolD,PolD)+F2(PolS,PolD)*W1(PolD,PolS)+&
            &F2(PolD,PolS)*W1(PolS,PolD)+F2(PolD,PolD)*W1(PolS,PolS)
        RES=RES+q*(R_TWO-t)
    ENDFUNCTION

    FUNCTION GET_NEXT_DDELTA_POL1_SCALED(N,F,W1,W2,ALPHA2) RESULT(RES)  !\eqref{def_DP, calc_DP}
        INTEGER,INTENT(IN)::N
        REAL(DP),INTENT(IN)::F(PolS:PolD,PolS:PolD)
        REAL(DP),INTENT(IN)::W1(PolS:PolD,PolS:PolD),W2(Pols:PolD,PolS:PolD)
        REAL(DP),INTENT(IN)::ALPHA2
        REAL(DP)::RES(PolS:PolD,PolS:PolD)
        REAL(DP)::t,q(PolS:PolD,PolS:PolD)
        t=R_ONE/(N)
        q(PolS,PolS)=    F(PolS,PolS)*W1(PolS,PolS)+F(PolS,PolD)*W1(PolS,PolD)+&
            &F(PolD,PolS)*W1(PolD,PolS)+F(PolD,PolD)*W1(PolD,PolD)

        q(PolD,PolS)=    F(PolS,PolS)*W1(PolD,PolS)+F(PolS,PolD)*W1(PolD,PolD)+&
            &F(PolD,PolS)*W1(PolS,PolS)+F(PolD,PolD)*W1(PolS,PolD)

        q(PolS,PolD)=    F(PolS,PolS)*W1(PolS,PolD)+F(PolS,PolD)*W1(PolS,PolS)+&
            &F(PolD,PolS)*W1(PolD,PolD)+F(PolD,PolD)*W1(PolD,PolS)

        q(PolD,PolD)=    F(PolS,PolS)*W1(PolD,PolD)+F(PolS,PolD)*W1(PolD,PolS)+&
            &F(PolD,PolS)*W1(PolS,PolD)+F(PolD,PolD)*W1(PolS,PolS)

        RES=(R_TWO-t)*q-(R_ONE-t)*W2*ALPHA2
    ENDFUNCTION

    FUNCTION GET_NEXT_DDELTA_POL2_SCALED(N,F1,F2,W1,W2,ALPHA2) RESULT(RES)  !\eqref{def_DP, calc_DP}
        INTEGER,INTENT(IN)::N
        REAL(DP),DIMENSION(PolS:PolD,PolS:PolD), INTENT(IN)::F1,F2
        REAL(DP),DIMENSION(PolS:PolD,PolS:PolD),INTENT(IN)::W1,W2
        REAL(DP),INTENT(IN)::ALPHA2
        REAL(DP)::RES(PolS:PolD,PolS:PolD)
        REAL(DP)::t,q(PolS:PolD,PolS:PolD)
        t=R_ONE/(N)
        q(PolS,PolS)=    F1(PolS,PolS)*W1(PolS,PolS)+F2(PolS,PolD)*W1(PolS,PolD)+&
            &F1(PolD,PolS)*W1(PolD,PolS)+F2(PolD,PolD)*W1(PolD,PolD)

        q(PolD,PolS)=    F1(PolS,PolS)*W1(PolD,PolS)+F2(PolS,PolD)*W1(PolD,PolD)+&
            &F1(PolD,PolS)*W1(PolS,PolS)+F2(PolD,PolD)*W1(PolS,PolD)

        q(PolS,PolD)=    F1(PolS,PolS)*W1(PolS,PolD)+F1(PolS,PolD)*W1(PolS,PolS)+&
            &F1(PolD,PolS)*W1(PolD,PolD)+F1(PolD,PolD)*W1(PolD,PolS)

        q(PolD,PolD)=    F1(PolS,PolS)*W1(PolD,PolD)+F1(PolS,PolD)*W1(PolD,PolS)+&
            &F1(PolD,PolS)*W1(PolS,PolD)+F1(PolD,PolD)*W1(PolS,PolS)

        RES=(R_TWO-t)*q-(R_ONE-t)*W2*ALPHA2
    ENDFUNCTION

    FUNCTION GET_NEXT_DDELTA_POL_DERIV_SCALED(N,F0,F1,F2,DW1,DW2,W1,ALPHA2) RESULT(RES)  !\eqref{def_DP, calc_DP}
        INTEGER,INTENT(IN)::N
        REAL(DP),DIMENSION(PolS:PolD,PolS:PolD), INTENT(IN)::F0,F1,F2
        REAL(DP),DIMENSION(PolS:PolD,PolS:PolD),INTENT(IN)::DW1,DW2
        REAL(DP),DIMENSION(PolS:PolD,PolS:PolD),INTENT(IN)::W1
        REAL(DP),INTENT(IN)::ALPHA2
        REAL(DP)::RES(PolS:PolD,PolS:PolD)
        REAL(DP)::t,q(PolS:PolD,PolS:PolD)
        t=R_ONE/(N)
        q(PolS,PolS)=    F0(PolS,PolS)*DW1(PolS,PolS)+F0(PolS,PolD)*DW1(PolS,PolD)+&
            &F0(PolD,PolS)*DW1(PolD,PolS)+F0(PolD,PolD)*DW1(PolD,PolD)

        q(PolD,PolS)=    F0(PolS,PolS)*DW1(PolD,PolS)+F0(PolS,PolD)*DW1(PolD,PolD)+&
            &F0(PolD,PolS)*DW1(PolS,PolS)+F0(PolD,PolD)*DW1(PolS,PolD)

        q(PolS,PolD)=    F0(PolS,PolS)*DW1(PolS,PolD)+F0(PolS,PolD)*DW1(PolS,PolS)+&
            &F0(PolD,PolS)*DW1(PolD,PolD)+F0(PolD,PolD)*DW1(PolD,PolS)

        q(PolD,PolD)=    F0(PolS,PolS)*DW1(PolD,PolD)+F0(PolS,PolD)*DW1(PolD,PolS)+&
            &F0(PolD,PolS)*DW1(PolS,PolD)+F0(PolD,PolD)*DW1(PolS,PolS)

        RES=(R_TWO-t)*q-(R_ONE-t)*DW2*ALPHA2
        q(PolS,PolS)=    F1(PolS,PolS)*W1(PolS,PolS)+F1(PolS,PolD)*W1(PolS,PolD)+&
            &F1(PolD,PolS)*W1(PolD,PolS)+F1(PolD,PolD)*W1(PolD,PolD)

        q(PolD,PolS)=    F1(PolS,PolS)*W1(PolD,PolS)+F1(PolS,PolD)*W1(PolD,PolD)+&
            &F1(PolD,PolS)*W1(PolS,PolS)+F1(PolD,PolD)*W1(PolS,PolD)

        q(PolS,PolD)=    F2(PolS,PolS)*W1(PolS,PolD)+F2(PolS,PolD)*W1(PolS,PolS)+&
            &F2(PolD,PolS)*W1(PolD,PolD)+F2(PolD,PolD)*W1(PolD,PolS)

        q(PolD,PolD)=    F2(PolS,PolS)*W1(PolD,PolD)+F2(PolS,PolD)*W1(PolD,PolS)+&
            &F2(PolD,PolS)*W1(PolS,PolD)+F2(PolD,PolD)*W1(PolS,PolS)
        RES=RES+q*(R_TWO-t)
    ENDFUNCTION

    SUBROUTINE GET_INITIAL_FOR_DER_POLS1(DP0,DP1)
        REAL(DP),INTENT(INOUT)::DP0(:),DP1(:)
        DP0=R_ZERO
        DP1=R_ONE
    ENDSUBROUTINE
    SUBROUTINE GET_INITIAL_FOR_DER_POLS2(DP0,DP1)
        REAL(DP),INTENT(INOUT)::DP0(:,:),DP1(:,:)
        DP0=R_ZERO
        DP1=R_ONE
    ENDSUBROUTINE
    SUBROUTINE GET_INITAL_FOR_POLS_THETA(a,b,u,v,z,ct,st,P0,P1)
        REAL(DP),INTENT(IN)::a,b,u,v
        REAL(DP),INTENT(INOUT),DIMENSION(2)::z,ct,st,P0,P1
        P0=R_ONE
        z(1)=a*COS(u)+b*SIN(u)
        z(2)=a*COS(v)+b*SIN(v)
        P1=z
        ct(1)=COS(u)
        ct(2)=COS(v)
        st(1)=SIN(u)
        st(2)=SIN(v)
    ENDSUBROUTINE
    SUBROUTINE GET_INITIAL_FOR_POLS_PHI(a,b,p,q,phi,z,s,P0,P1)
        REAL(DP),INTENT(IN)::a,b,p,q,phi
        REAL(DP),INTENT(INOUT)::P0(2),P1(2)
        REAL(DP),INTENT(INOUT)::z(2),s(2)
        REAL(DP)::sp,sq,cp,cq,cphi,sphi
        REAL(DP)::sp2,sq2,cp2,cq2,cphi2,sphi2
        P0=R_ONE
        s(1)=SIN(phi-p)
        s(2)=SIN(phi-q)
        z(1)=a+b*COS(phi-p)
        z(2)=a+b*COS(phi-q)
        P1=z
    ENDSUBROUTINE

    SUBROUTINE INITIALIZE_DELTA_POLS(CR,alpha,gamma,&
            &DELTA_pol0,DELTA_pol_dtheta0,DELTA_pol_dphi0,&
            &DELTA_pol1,DELTA_pol_dtheta1,DELTA_pol_dphi1,&
            &F_0,F_nrm,F_theta,F_phi,&
            &F_nrm2,F_theta2,F_phi2)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,gamma
        REAL(DP),DIMENSION(2,2),INTENT(OUT)::DELTA_pol0,&
            &DELTA_pol_dtheta0,DELTA_pol_dphi0
        REAL(DP),DIMENSION(2,2),INTENT(OUT)::DELTA_pol1,&
            &DELTA_pol_dtheta1,DELTA_pol_dphi1
        REAL(DP),DIMENSION(2,2),INTENT(OUT)::F_0,F_nrm,F_theta,F_phi
        REAL(DP),DIMENSION(2,2),INTENT(OUT)::F_nrm2,F_theta2,F_phi2
        CALL GET_MATRICIES_FOR_DELTA_POLS(CR,alpha,gamma,F_0,F_nrm,F_theta,F_phi)

        DELTA_pol0=R_ZERO
        DELTA_pol0(PolS,PolS)=R_FOUR
        DELTA_pol_dphi0=R_ZERO
        DELTA_pol_dtheta0=R_ZERO

        DELTA_pol1=R_FOUR*F_nrm
        DELTA_pol_dphi1=R_FOUR*F_phi
        DELTA_pol_dtheta1=R_FOUR*F_theta

        F_nrm2=F_nrm
        F_nrm2(:,PolD)=CR%SinTheta2*F_nrm2(:,PolD)

        F_theta2=F_theta
        F_theta2(:,PolS)=CR%SinTheta*F_theta2(:,PolS)
        F_theta(:,PolD)=CR%SinTheta*F_theta(:,PolD)

        F_phi2=F_phi
        F_phi2(:,PolS)=CR%SinTheta*F_phi2(:,PolS)
        F_phi(:,PolD)=CR%SinTheta*F_phi(:,PolD)
    ENDSUBROUTINE


    SUBROUTINE GET_MATRICIES_FOR_DELTA_POLS(CR,alpha,gamma,F_0,F_nrm,F_theta,F_phi)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,gamma
        REAL(DP),DIMENSION(2,2),INTENT(OUT)::F_0,F_nrm,F_theta,F_phi
        ASSOCIATE(skappa=>CR%SinKappa,ckappa=>CR%CosKappa,&
                &stau=>CR%SinTau,ctau=>CR%CosTau,&
                &smu=>CR%SinMu,cmu=>CR%CosMu,&
                &snu=>CR%SinNu,cnu=>CR%CosNu,&
                &stheta=>CR%SinTheta,ctheta=>CR%CosTheta&
                &)
            INCLUDE "include/Lateral/initial_DPol.F90"
        ENDASSOCIATE

    ENDSUBROUTINE



    SUBROUTINE GET_INITIAL_FOR_POLS_DOUBLE(cell,recv,w,z,P0,P1)
        TYPE(CELL_TRIG_DATA),INTENT(IN)::cell
        TYPE(RECV_TRIG_DATA),INTENT(IN)::recv
        REAL(DP),INTENT(IN)::w(2)
        REAL(DP),INTENT(INOUT)::z(2,2)
        REAL(DP),INTENT(INOUT)::P0(2,2),P1(2,2)
        P0=R_ONE

        z(1,1)=cell%CosTheta_1*recv%CosTheta+&
            &cell%SinTheta_1*recv%SinTheta*w(1)
        z(2,1)=cell%CosTheta_1*recv%CosTheta+&
            &cell%SinTheta_1*recv%SinTheta*w(2)
        z(1,2)=cell%CosTheta_2*recv%CosTheta+&
            &cell%SinTheta_2*recv%SinTheta*w(1)
        z(2,2)=cell%CosTheta_2*recv%CosTheta+&
            &cell%SinTheta_2*recv%SinTheta*w(2)
        P1=z
    ENDSUBROUTINE
    SUBROUTINE UPDATE_REC_SCAL(V0,V1,V2)
        REAL(DP),INTENT(INOUT)::V0,V1,V2
        V2=V1
        V1=V0
    ENDSUBROUTINE
    SUBROUTINE UPDATE_REC_VEC(V0,V1,V2)
        REAL(DP),INTENT(INOUT)::V0(:),V1(:),V2(:)
        V2=V1
        V1=V0
    ENDSUBROUTINE
    SUBROUTINE UPDATE_REC_VEC2(V0,V1,V2)
        REAL(DP),INTENT(INOUT)::V0(:,:),V1(:,:),V2(:,:)
        V2=V1
        V1=V0
    ENDSUBROUTINE
ENDMODULE  LEGENDRE_POLYNOMIALS_MODULE
