!Formulas from ../Notes/lateral_integration.pdf
!File=Global_Lateral_Integration_Module.F90
!Author= Mikhail Kruglyakov
!Created=Mon 10 Sep 2018 02:07:37 PM CEST
MODULE  GLOBAL_LATERAL_INTEGRATION_2D_MODULE
    !   USE GLOBAL_LATERAL_INTEGRATION_1D_MODULE
    USE LEGENDRE_POLYNOMIALS_MODULE
    USE LATERAL_DATA_TYPES_MODULE
    USE GLOBAL_LATERAL_INTEGRATION_COEFFICIENTS_MODULE
    IMPLICIT NONE
    PRIVATE

    INTEGER,PARAMETER,PUBLIC::AS=1 
    INTEGER,PARAMETER,PUBLIC::AC=2
    INTEGER,PARAMETER,PUBLIC::AD0=3
    INTEGER,PARAMETER,PUBLIC::ADS=4
    INTEGER,PARAMETER,PUBLIC::ADC=5
    INTEGER,PARAMETER,PUBLIC::ADD0=6 
    INTEGER,PARAMETER,PUBLIC::ADDS=7
    INTEGER,PARAMETER,PUBLIC::ADDC=8

    INTEGER,PARAMETER,PUBLIC::BS=1  
    INTEGER,PARAMETER,PUBLIC::BC=2 
    INTEGER,PARAMETER,PUBLIC::B0=3 
    INTEGER,PARAMETER,PUBLIC::BDSS=4 
    INTEGER,PARAMETER,PUBLIC::BDSC=5
    INTEGER,PARAMETER,PUBLIC::BDS=6
    INTEGER,PARAMETER,PUBLIC::BDC=7
    INTEGER,PARAMETER,PUBLIC::BD0=8
    INTEGER,PARAMETER,PUBLIC::BDDSS=9
    INTEGER,PARAMETER,PUBLIC::BDDSC=10
    INTEGER,PARAMETER,PUBLIC::BDDS=11
    INTEGER,PARAMETER,PUBLIC::BDDC=12 
    INTEGER,PARAMETER,PUBLIC::BDD0=13
    !\eqref{calc_A, calc_der_theta_A,calc_B, calc_der_theta_B}  (20), (23), (29), (33)
    PUBLIC::COMPUTE_ALL_INTEGRALS

CONTAINS

    !\eqref{GGAMMA}  (10)
    SUBROUTINE COMPUTE_ALL_INTEGRALS(N,CR,ALPHA_TAB,GAMMA_TAB,RES) 
        INTEGER(LINT),INTENT(IN)::N
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::GAMMA_TAB,ALPHA_TAB
        REAL(DP),INTENT(INOUT)::RES(12,0:N)

        REAL(DP),DIMENSION(BS:BDD0)::VB0,VB1,VB2
        REAL(DP),DIMENSION(BS:BDD0)::DVB0,DVB1,DVB2

        REAL(DP),DIMENSION(AS:ADDC)::VA0,VA1,VA2
        REAL(DP),DIMENSION(AS:ADDC)::DVA0,DVA1,DVA2

        REAL(DP),DIMENSION(JS:JD0,2)::DELTA_J0,DELTA_J1,DELTA_J2
        REAL(DP),DIMENSION(I0:IDC,2)::DELTA_I0,DELTA_I1,DELTA_I2


        REAL(DP),DIMENSION(JS:JD0,2)::DELTA_DJ0,DELTA_DJ1,DELTA_DJ2
        REAL(DP),DIMENSION(JS:JD0,2)::DELTA_DPHI_J0,DELTA_DPHI_J1,DELTA_DPHI_J2

        REAL(DP),DIMENSION(I0:IDC,2)::DELTA_DI0,DELTA_DI1,DELTA_DI2
        REAL(DP),DIMENSION(2,2)::DELTA_pol0,&
            &DELTA_pol_dtheta0,DELTA_pol_dphi0
        REAL(DP),DIMENSION(2,2)::DELTA_pol1,&
            &DELTA_pol_dtheta1,DELTA_pol_dphi1
        REAL(DP),DIMENSION(2,2)::DELTA_pol2,&
            &DELTA_pol_dtheta2,DELTA_pol_dphi2

        REAL(DP),DIMENSION(2,2)::F_0,F_nrm,F_theta,F_phi
        REAL(DP),DIMENSION(2,2)::F_nrm2,F_theta2,F_phi2
        REAL(DP),DIMENSION(PolS:PolD)::B_J
        REAL(DP),DIMENSION(PolS:PolD,JS:JC)::ZETA
        REAL(DP)::XI_J,A_J
        REAL(DP)::B_DJ,B_DPHIJ
        REAL(DP),DIMENSION(PolS:PolD)::DA_DJ,DB_DJ,DXI_DJ
        REAL(DP),DIMENSION(PolS:PolD)::DA_DPHIJ,DB_DPHIJ
        REAL(DP),DIMENSION(PolS:PolD)::A_I,B_I,ETA_I
        REAL(DP),DIMENSION(PolS:PolD)::DA_I,DB_I,ETA_DI
        REAL(DP),DIMENSION(PolS:PolD)::DELTA,PSI
        REAL(DP)::A_B(2)
        REAL(DP)::TEST0,TEST1,TEST2
        REAL(DP)::TGAMMA,ALPHA2
        INTEGER::I
        CALL INITIALIZE_DELTA_POLS(CR,ALPHA_TAB,GAMMA_TAB,&
            &DELTA_pol0,DELTA_pol_dtheta0,DELTA_pol_dphi0,&
            &DELTA_pol1,DELTA_pol_dtheta1,DELTA_pol_dphi1,&
            &F_0,F_nrm,F_theta,F_phi,&
            &F_nrm2,F_theta2,F_phi2)
        CALL LOAD_COEFFS_DI(CR,ALPHA_TAB,GAMMA_TAB,A_I,B_I,ETA_I) 
        CALL LOAD_COEFFS_DTHETA_DI(CR,ALPHA_TAB,GAMMA_TAB,DA_I,DB_I,ETA_DI) 
        CALL LOAD_COEFFS_DJ(CR,ALPHA_TAB,GAMMA_TAB,A_J,B_J,ZETA,XI_J)
        CALL LOAD_COEFFS_DTHETA_DJ(CR,ALPHA_TAB,GAMMA_TAB,B_DJ,DA_DJ,DB_DJ,DXI_DJ)
        CALL LOAD_COEFFS_DPHI_DJ(CR,ALPHA_TAB,GAMMA_TAB,B_DPHIJ,DA_DPHIJ,DB_DPHIJ)

        TGAMMA=GAMMA_TAB/ALPHA_TAB
        ALPHA2=ALPHA_TAB**(-R_TWO)
        CALL LOAD_COEFFS_B(CR,PSI,DELTA)
        A_B(1)=CR%CosTheta!*ALPHA_TAB
        A_B(2)=CR%SinTheta!*ALPHA_TAB


        CALL GET_INITAL_FOR_DI(CR,ALPHA_TAB,GAMMA_TAB,DELTA_I0,DELTA_I1)
        CALL GET_INITAL_FOR_DTHETA_DI(CR,ALPHA_TAB,GAMMA_TAB,DELTA_DI0,DELTA_DI1)
        CALL GET_INITAL_FOR_DJ(CR,ALPHA_TAB,GAMMA_TAB,DELTA_J0,DELTA_J1)
        CALL GET_INITAL_FOR_DTHETA_DJ(CR,ALPHA_TAB,GAMMA_TAB,DELTA_DJ0,DELTA_DJ1)
        CALL GET_INITAL_FOR_DPHI_DJ(CR,ALPHA_TAB,GAMMA_TAB,DELTA_DPHI_J0,DELTA_DPHI_J1)


        CALL GET_INITAL_FOR_B(CR,ALPHA_TAB,GAMMA_TAB,VB0,VB1)
        CALL GET_INITAL_FOR_DTHETA_B(CR,ALPHA_TAB,GAMMA_TAB,DVB0,DVB1)


        CALL GET_INITAL_FOR_A(CR,ALPHA_TAB,GAMMA_TAB,VA0,VA1)
        CALL GET_INITAL_FOR_DTHETA_A(CR,ALPHA_TAB,GAMMA_TAB,DVA0,DVA1)

        RES(1,0)=DELTA_DPHI_J0(J0,PolD)
        RES(2,0)=ZETA(PolS,JC)*DELTA_DI0(I0,PolD)+ZETA(PolD,JC)*DELTA_DI0(I0,PolS)
        RES(3,0)=DVB0(BC)
        RES(4,0)=ZETA(PolS,JC)*DELTA_pol0(PolD,PolD)+ZETA(PolD,JC)*DELTA_pol0(PolS,PolD)
        RES(5,0)=DELTA_J0(JC,PolD)
        RES(6,0)=DELTA_DJ0(J0,PolD)
        RES(7,0)=DVA0(AS)
        RES(8,0)=DELTA_J0(JS,PolD)
        RES(9,0)=ZETA(PolS,JC)*DELTA_I0(I0,PolD)+ZETA(PolD,JC)*DELTA_I0(I0,PolS)
        RES(10,0)=VB0(BC)
        RES(11,0)=DELTA_J0(J0,PolD)
        RES(12,0)=VA0(AS)
        IF (N==0) RETURN

        RES(1,1)=DELTA_DPHI_J1(J0,PolD)
        RES(2,1)=ZETA(PolS,JC)*DELTA_DI1(I0,PolD)+ZETA(PolD,JC)*DELTA_DI1(I0,PolS)
        RES(3,1)=DVB1(BC)
        RES(4,1)=ZETA(PolS,JC)*DELTA_pol1(PolD,PolD)+ZETA(PolD,JC)*DELTA_pol1(PolS,PolD)
        RES(5,1)=DELTA_J1(JC,PolD)
        RES(6,1)=DELTA_DJ1(J0,PolD)
        RES(7,1)=DVA1(AS)
        RES(8,1)=DELTA_J1(JS,PolD)
        RES(9,1)=ZETA(PolS,JC)*DELTA_I1(I0,PolD)+ZETA(PolD,JC)*DELTA_I1(I0,PolS)
        RES(10,1)=VB1(BC)
        RES(11,1)=DELTA_J1(J0,PolD)
        RES(12,1)=VA1(AS)



        TEST0=XI_J*DELTA_J0(JD0,PolD)+TGAMMA*DELTA_J0(JDC,PolD)
        TEST1=XI_J*DELTA_J1(JD0,PolD)+TGAMMA*DELTA_J1(JDC,PolD)


        IF (N==1) RETURN
        DO I=2,N

            DELTA_pol2=GET_NEXT_DDELTA_POL(I,F_nrm,F_nrm2,DELTA_pol1,DELTA_pol0,ALPHA2)
            DELTA_pol_dphi2=GET_NEXT_DDELTA_POL_DERIV(I,F_0,F_phi,F_phi2,&
                &DELTA_pol_dphi1,DELTA_pol_dphi0,DELTA_pol1,ALPHA2)

            DELTA_pol_dtheta2=GET_NEXT_DDELTA_POL_DERIV(I,F_0,F_theta,F_theta2,&
                &DELTA_pol_dtheta1,DELTA_pol_dtheta0,DELTA_pol1,ALPHA2)

            CALL UPDATE_REC(DELTA_pol2,DELTA_pol1,DELTA_pol0)
            CALL UPDATE_REC(DELTA_pol_dphi2,DELTA_pol_dphi1,DELTA_pol_dphi0)
            CALL UPDATE_REC(DELTA_pol_dtheta2,DELTA_pol_dtheta1,DELTA_pol_dtheta0)

            DELTA_J2=GET_NEXT_DJ(I,A_J,B_J,ZETA,XI_J,TGAMMA,ALPHA2,DELTA_J0,DELTA_J1,Delta_pol2)

            TEST2=GET_NEXT_DJ2(I,A_J,B_J,ZETA,XI_J,TGAMMA,ALPHA2,TEST0,DELTA_J1,Delta_pol2)

            !               PRINT*,"AAA",I,TEST2,TEST2/(XI_J*DELTA_J2(JD0,PolD)+TGAMMA*DELTA_J2(JDC,PolD))-R_ONE
            DELTA_DJ2=GET_NEXT_DTHETA_DJ(I,A_J,B_DJ,ZETA,XI_J,TGAMMA,ALPHA2,&
                &DA_DJ,DB_DJ,DXI_DJ,DELTA_J2,DELTA_J1,DELTA_DJ0,DELTA_DJ1,&
                &DELTA_pol_dtheta2)


            CALL UPDATE_REC(TEST2,TEST1,TEST0)
            DELTA_DPHI_J2=GET_NEXT_DPHI_DJ(I,A_J,B_DJ,ZETA,XI_J,TGAMMA,ALPHA2,&
                &DA_DPHIJ,DB_DPHIJ,DELTA_J2,DELTA_J1,DELTA_DPHI_J0,DELTA_DPHI_J1,&
                &DELTA_pol_dphi2)

            CALL UPDATE_REC(DELTA_J2,DELTA_J1,DELTA_J0)
            CALL UPDATE_REC(DELTA_DJ2,DELTA_DJ1,DELTA_DJ0)
            CALL UPDATE_REC(DELTA_DPHI_J2,DELTA_DPHI_J1,DELTA_DPHI_J0)

            DELTA_I2=GET_NEXT_DI(I,A_I,B_I,ETA_I,DELTA_I0,DELTA_I1,Delta_Pol2,ALPHA2)

            DELTA_DI2=GET_NEXT_DTHETA_DI(I,A_I,B_I,ETA_DI,DA_I,DB_I,&
                &DELTA_I2,DELTA_I1,DELTA_DI0,DELTA_DI1,&
                &DELTA_pol_dtheta2,ALPHA2)
            !               PRINT*,I,DELTA_I2(I0,:),"GGG"
            CALL UPDATE_REC(DELTA_I2,DELTA_I1,DELTA_I0)
            CALL UPDATE_REC(DELTA_DI2,DELTA_DI1,DELTA_DI0)

            VB2= GET_NEXT_B(I,A_B,ETA_I,ZETA(:,JC),PSI,DELTA,VB1,VB0,DELTA_I2,DELTA_J2,TGAMMA,ALPHA2)

            DVB2(BDSS:BDD0)=GET_NEXT_B_DERIVATIVES(I,A_B,PSI,DELTA,DVB1,DVB0,DELTA_DI2,TGAMMA,ALPHA2)
            CALL ADD_TERM_DERIV_THETA_B_DERIVATIVES(I,A_B,VB2,DVB2)

            DVB2(BS:B0)=GET_NEXT_B_FUNCS(I,A_B,ETA_DI,ZETA(:,JC),&
                &DVB2(BDSS:BDD0),DVB1,DVB0,DELTA_DI2,DELTA_DJ2,TGAMMA,ALPHA2)

            CALL ADD_TERM_DERIV_THETA_B_FUNCS(I,A_B,VB2,VB1,DVB2)

            CALL UPDATE_REC(VB2,VB1,VB0)
            CALL UPDATE_REC(DVB2,DVB1,DVB0)

            VA2= GET_NEXT_A(I,A_B,ETA_I,ZETA,VA1,VA0,DELTA_I2,DELTA_J2,TGAMMA,ALPHA2)

            DVA2(AD0:ADDC)=GET_NEXT_A_DERIVATIVES(I,A_B,ETA_DI,DVA1,DVA0,DELTA_DJ2,TGAMMA,ALPHA2)
            CALL ADD_TERM_DERIV_THETA_A_DERIVATIVES(I,A_B,VA2,DVA2)

            DVA2(AS:AC)=GET_NEXT_A_FUNCS(I,A_B,ZETA,DVA2(AD0:ADDC),DVA1,DELTA_DI2,TGAMMA,ALPHA2)
            CALL ADD_TERM_DERIV_THETA_A_FUNCS(I,A_B,VA2,DVA2)

            CALL UPDATE_REC(VA2,VA1,VA0)
            CALL UPDATE_REC(DVA2,DVA1,DVA0)
            RES(1,I)=DELTA_DPHI_J2(J0,PolD)
            RES(2,I)=ZETA(PolS,JC)*DELTA_DI2(I0,PolD)+ZETA(PolD,JC)*DELTA_DI2(I0,PolS)
            RES(3,I)=DVB2(BC)
            RES(4,I)=ZETA(PolS,JC)*DELTA_pol2(PolD,PolD)+ZETA(PolD,JC)*DELTA_pol2(PolS,PolD)
            RES(5,I)=DELTA_J2(JC,PolD)
            RES(6,I)=DELTA_DJ2(J0,PolD)
            RES(7,I)=DVA2(AS)
            RES(8,I)=DELTA_J2(JS,PolD)
            RES(9,I)=ZETA(PolS,JC)*DELTA_I2(I0,PolD)+ZETA(PolD,JC)*DELTA_I2(I0,PolS)
            RES(10,I)=VB2(BC)
            RES(11,I)=DELTA_J2(J0,PolD)
            RES(12,I)=VA2(AS)

        ENDDO
    ENDSUBROUTINE
    !--------------------------------------!\eqref{calc_A}  (20)
    FUNCTION GET_NEXT_A(N,A,ETA,ZETA,Ain1,Ain2,DI,DJ,TGAMMA,ALPHA2) RESULT(Aout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A(2),TGAMMA,ALPHA2
        REAL(DP),INTENT(IN)::ETA(PolS:PolD)
        REAL(DP),INTENT(IN)::ZETA(PolS:PolD,JS:JC)
        REAL(DP),INTENT(IN)::DI(I0:IDC,PolS:PolD)
        REAL(DP),INTENT(IN)::DJ(JS:JD0,PolS:PolD)
        REAL(DP),INTENT(IN)::Ain1(AS:ADDC),Ain2(AS:ADDC)
        REAL(DP)::Aout(AS:ADDC)

        Aout(AD0:ADDC)=GET_NEXT_A_DERIVATIVES(N,A,ETA,Ain1,Ain2,DJ,TGAMMA,ALPHA2)
        Aout(AS:AC)=GET_NEXT_A_FUNCS(N,A,ZETA,Aout(AD0:ADDC),Ain1,DI,TGAMMA,ALPHA2)
    ENDFUNCTION
    FUNCTION GET_NEXT_A_DERIVATIVES(N,A,ETA,Ain1,Ain2,DJ,TGAMMA,ALPHA2) RESULT(Aout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A(2),TGAMMA,ALPHA2
        REAL(DP),INTENT(IN)::ETA(PolS:PolD)
        REAL(DP),INTENT(IN)::DJ(JS:JD0,PolS:PolD)
        REAL(DP),INTENT(IN)::Ain1(AS:ADDC),Ain2(AS:ADDC)
        REAL(DP)::Aout(AD0:ADDC)
        REAL(DP)::t,t1,t2,t3,t4
        t=R_ONE/N
        t1=R_ONE/(N+R_ONE)
        t2=R_ONE-t1
        t3=R_ONE-R_TWO*t1
        t4=(R_ONE-t)**R_TWO


        Aout(ADD0:ADDC)=GET_NEXT_DER2_POL(N,Ain1(AD0:ADC),Ain2(ADD0:ADDC),ALPHA2)
        Aout(ADS:ADC)=GET_NEXT_DER_POL(N,Ain1(AS:AC),Ain2(ADS:ADC),ALPHA2)
        Aout(AD0)=A(2)*Aout(ADDS)+A(1)*Aout(ADDC)-ALPHA2*Ain1(ADD0)*t4+&
            &TGAMMA*Aout(ADD0)+&
            &t*(ETA(PolS)*DJ(JD0,PolD)+ETA(PolD)*DJ(JD0,PolS))
    ENDFUNCTION
    FUNCTION GET_NEXT_A_FUNCS(N,A,ZETA,Ain0,Ain1,DI,TGAMMA,ALPHA2) RESULT(Aout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A(2),TGAMMA,ALPHA2
        REAL(DP),INTENT(IN)::ZETA(PolS:PolD,JS:JC)
        REAL(DP),INTENT(IN)::DI(I0:IDC,PolS:PolD)
        REAL(DP),INTENT(IN)::Ain0(AD0:ADDC),Ain1(AS:ADDC)
        REAL(DP)::Aout(AS:AC)
        REAL(DP)::t,t1,t2,t3,t4
        t=R_ONE/N
        t1=R_ONE/(N+R_ONE)
        t2=R_ONE-t1
        t3=R_ONE-R_TWO*t1
        t4=(R_ONE-t)**R_TWO


        Aout(AS)=A(2)*Ain0(AD0)*t2-ALPHA2*Ain1(ADS)*t3+&
            &t2*TGAMMA*Ain0(ADS)+&
            &t1*(ZETA(PolS,JS)*DI(I0,PolD)+ZETA(PolD,JS)*DI(I0,PolS))
        Aout(AC)=A(1)*Ain0(AD0)*t2-ALPHA2*Ain1(ADC)*t3+&
            &t2*TGAMMA*Ain0(ADC)+&
            &t1*(ZETA(PolS,JC)*DI(IC,PolD)+ZETA(PolD,JC)*DI(IC,PolS))
    ENDFUNCTION
    !--------------------------!\eqref{calc_der_theta_A}  (23)
    SUBROUTINE ADD_TERM_DERIV_THETA_A_DERIVATIVES(N,A,VA2,DAout) 
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A(2)
        REAL(DP),DIMENSION(AS:ADDC),INTENT(IN)::VA2
        REAL(DP),INTENT(INOUT)::DAout(AS:ADDC)
        DAout(AD0)=DAout(AD0)+A(1)*VA2(ADDS)-&
            &A(2)*VA2(ADDC)
    ENDSUBROUTINE
    SUBROUTINE ADD_TERM_DERIV_THETA_A_FUNCS(N,A,VA2,DAout) 
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A(2)
        REAL(DP),DIMENSION(AS:ADDC),INTENT(IN)::VA2
        REAL(DP),INTENT(INOUT)::DAout(AS:ADDC)
        REAL(DP)::t,t1,t2
        t=R_ONE/N
        t1=R_ONE/(N+R_ONE)
        t2=R_ONE-t1
        DAout(AS)=DAout(AS)+A(1)*VA2(AD0)*t2
        DAout(AC)=DAout(AC)-A(2)*VA2(AD0)*t2
    ENDSUBROUTINE


    !-------------------------------!\eqref{calc_B}  (29)
    FUNCTION GET_NEXT_B(N,A,ETA,ZETA,PSI,DELTA,Bin1,Bin2,DI,DJ,TGAMMA,ALPHA2) RESULT(Bout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A(2),TGAMMA,ALPHA2
        REAL(DP),INTENT(IN)::ETA(PolS:PolD),ZETA(PolS:PolD)
        REAL(DP),INTENT(IN)::PSI(PolS:PolD),DELTA(PolS:PolD)
        REAL(DP),INTENT(IN)::DI(I0:IDC,PolS:PolD)
        REAL(DP),INTENT(IN)::DJ(JS:JD0,PolS:PolD)
        REAL(DP),INTENT(IN)::Bin1(BS:BDD0),Bin2(BS:BDD0)
        REAL(DP)::Bout(BS:BDD0)
        Bout(BDSS:BDD0)=GET_NEXT_B_DERIVATIVES(N,A,PSI,DELTA,Bin1,Bin2,DI,TGAMMA,ALPHA2)
        Bout(BS:B0)=GET_NEXT_B_FUNCS(N,A,ETA,ZETA,Bout(BDSS:BDD0),Bin1,Bin2,DI,DJ,TGAMMA,ALPHA2)
    ENDFUNCTION
    FUNCTION GET_NEXT_B_DERIVATIVES(N,A,PSI,DELTA,Bin1,Bin2,DI,TGAMMA,ALPHA2) RESULT(Bout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A(2),TGAMMA,ALPHA2
        REAL(DP),INTENT(IN)::PSI(PolS:PolD),DELTA(PolS:PolD)
        REAL(DP),INTENT(IN)::DI(I0:IDC,PolS:PolD)
        REAL(DP),INTENT(IN)::Bin1(BS:BDD0),Bin2(BS:BDD0)
        REAL(DP)::Bout(BDSS:BDD0)
        REAL(DP)::t,t1,t2,t3,t4
        t=R_ONE/N
        t1=R_ONE/(N+R_ONE)
        t2=R_ONE-t1
        t3=R_ONE-R_TWO*t1
        t4=(R_ONE-t)*t3

        Bout(BDS:BD0)=GET_NEXT_DER_POL(N,Bin1(BS:B0),Bin2(BDS:BD0),ALPHA2)
        Bout(BDDSS:BDD0)=GET_NEXT_DER2_POL(N,Bin1(BDSS:BD0),Bin2(BDDSS:BDD0),ALPHA2)

        Bout(BDSC)=A(1)*Bout(BDDS)*t2-ALPHA2*Bin1(BDDSC)*t4+&
            &t2*TGAMMA*Bout(BDDSC)+&
            &t1*(PSI(PolS)*DI(IDC,PolD)+PSI(PolD)*DI(IDC,PolS))
        Bout(BDSS)=A(2)*Bout(BDDS)*t2-ALPHA2*Bin1(BDDSS)*t4+t1*Bout(BD0)+&
            &t2*TGAMMA*Bout(BDDSS)+&
            &t1*(DELTA(PolS)*DI(ID0,PolD)+DELTA(PolD)*DI(ID0,PolS))
    ENDFUNCTION
    FUNCTION GET_NEXT_B_FUNCS(N,A,ETA,ZETA,Bin0,Bin1,Bin2,DI,DJ,TGAMMA,ALPHA2) RESULT(Bout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A(2),TGAMMA,ALPHA2
        REAL(DP),INTENT(IN)::ETA(PolS:PolD),ZETA(PolS:PolD)
        REAL(DP),INTENT(IN)::DI(I0:IDC,PolS:PolD)
        REAL(DP),INTENT(IN)::DJ(JS:JD0,PolS:PolD)
        REAL(DP),INTENT(IN)::Bin0(BDSS:BDD0),Bin1(BS:BDD0),Bin2(BS:BDD0)
        REAL(DP)::Bout(BS:B0)
        REAL(DP)::t,t1,t2,t3,t4
        REAL(DP)::sindJ(2),sI(2)
        t=R_ONE/N
        t1=R_ONE/(N+R_ONE)
        t2=R_ONE-t1
        t3=R_ONE-R_TWO*t1
        t4=(R_ONE-t)*t3

        Bout(BS)=t2*(A(1)*Bin0(BDSC)+A(2)*Bin0(BDSS))-ALPHA2*Bin1(BDS)*t3+&
            &t2*TGAMMA*Bin0(BDS)+&
            &t1*(ETA(PolS)*DJ(JS,PolD)+ETA(PolD)*DJ(JS,PolS))
        Bout(B0)=(R_TWO-t)*(A(1)*Bin1(BC)+A(2)*Bin1(BS)+&
            &TGAMMA*Bin1(B0)&
            &)-ALPHA2*(R_ONE-t)*Bin2(B0)
        Bout(BC)=A(1)*Bin0(BD0)*t2-ALPHA2*Bin1(BDC)*t3+&
            &t2*TGAMMA*Bin0(BDC)+&
            &t1*(ZETA(PolS)*DI(I0,PolD)+ZETA(PolD)*DI(I0,PolS))
    ENDFUNCTION
    !---------------------------------!\eqref{calc_der_theta_B}  (33)
    SUBROUTINE ADD_TERM_DERIV_THETA_B_DERIVATIVES(N,A,VB2,DBout) 
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A(2)
        REAL(DP),DIMENSION(BS:BDD0),INTENT(IN)::VB2
        REAL(DP),INTENT(INOUT)::DBout(BS:BDD0)
        REAL(DP)::t,t1
        t1=R_ONE-R_ONE/(N+R_ONE)
        DBout(BDSC)=DBout(BDSC)-A(2)*VB2(BDDS)*t1
        DBout(BDSS)=DBout(BDSS)+A(1)*VB2(BDDS)*t1
    ENDSUBROUTINE
    SUBROUTINE ADD_TERM_DERIV_THETA_B_FUNCS(N,A,VB2,VB1,DBout) 
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A(2)
        REAL(DP),DIMENSION(BS:BDD0),INTENT(IN)::VB1,VB2
        REAL(DP),INTENT(INOUT)::DBout(BS:BDD0)
        REAL(DP)::t,t1
        t=R_ONE/N
        t1=R_ONE-R_ONE/(N+R_ONE)
        DBout(BS)=DBout(BS)+(-A(2)*VB2(BDSC)+A(1)*VB2(BDSS))*t1
        DBout(B0)=DBout(B0)+(R_TWO-t)*(-A(2)*VB1(BC)+A(1)*VB1(BS))
        DBout(BC)=DBout(BC)-A(2)*VB2(BD0)*t1
    ENDSUBROUTINE
    !--------------------------------------------------!\eqref{calc_DI}  (39)
    FUNCTION GET_NEXT_DI(N,A,B,ETA,V0,V1,DeltaP,ALPHA2) RESULT(Vout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),DIMENSION(PolS:PolD),INTENT(IN)::A,B,ETA
        REAL(DP),INTENT(IN)::V0(I0:IDC,PolS:PolD),V1(I0:IDC,PolS:PolD)
        REAL(DP),INTENT(IN)::DeltaP(PolS:PolD,PolS:PolD)
        REAL(DP),INTENT(IN)::ALPHA2
        REAL(DP)::Vout(I0:IDC,PolS:PolD)
        REAL(DP)::t,t1,t2,t3,t4,t5,t6
        Vout(ID0:IDC,:)=GET_NEXT_DER_POL(N,V1(I0:IC,:),V0(ID0:IDC,:),ALPHA2)
        t=R_ONE/N
        t1=R_TWO-t
        t3=R_ONE-t
        t6=R_ONE/(R_ONE+N)
        t4=R_ONE-t6
        t5=R_ONE-R_TWO*t6
        Vout(I0,:)=t1*(A(PolS)*V1(I0,:)+B(PolS)*V1(IC,:)+&
            & A(PolD)*V1(I0,[PolD,PolS])+B(PolD)*V1(IC,[PolD,PolS]))-&
            & ALPHA2*t3*V0(I0,:)

        Vout(IC,:)=t4*(A(PolS)*Vout(IDC,:)+B(PolS)*Vout(ID0,:)+&
            & A(PolD)*Vout(IDC,[PolD,PolS])+B(PolD)*Vout(ID0,[PolD,PolS]))-&
            &t5*ALPHA2*V1(IDC,:)+&
            &t6*(ETA(PolS)*DeltaP(:,PolD)+ETA(PolD)*DeltaP(:,PolS))

    ENDFUNCTION
    !--------------------------------------------------!\eqref{calc_der_theta_DI}  (44)
    FUNCTION GET_NEXT_DTHETA_DI(N,A,B,ETA,DA,DB,V2,V1,DV0,DV1,DDeltaP,ALPHA2) RESULT(DVout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),DIMENSION(PolS:PolD),INTENT(IN)::A,B,ETA,DA,DB
        REAL(DP),INTENT(IN)::V2(I0:IDC,PolS:PolD),V1(I0:IDC,PolS:PolD)
        REAL(DP),INTENT(IN)::DV0(I0:IDC,PolS:PolD),DV1(I0:IDC,PolS:PolD)
        REAL(DP),INTENT(IN)::DDeltaP(PolS:PolD,PolS:PolD)
        REAL(DP),INTENT(IN)::ALPHA2
        REAL(DP)::DVout(I0:IDC,PolS:PolD)
        REAL(DP)::t,t1,t2,t3,t4,t5,t6
        DVout=GET_NEXT_DI(N,A,B,ETA,DV0,DV1,DDeltaP,ALPHA2)
        t=R_ONE/N
        t1=R_TWO-t
        t2=R_ONE-R_ONE/(N+R_ONE)
        DVout(I0,:)=DVout(I0,:)+&
            &t1*(DA(PolS)*V1(I0,:)+DB(PolS)*V1(IC,:)+&
            &    DA(PolD)*V1(I0,[PolD,PolS])+DB(PolD)*V1(IC,[PolD,PolS]))

        DVout(IC,:)=DVout(IC,:)+&
            &t2*(DA(PolS)*V2(IDC,:)+DB(PolS)*V2(ID0,:)+&
            &    DA(PolD)*V2(IDC,[PolD,PolS])+DB(PolD)*V2(ID0,[PolD,PolS]))


    ENDFUNCTION

    !--------------------------------------------------!\eqref{calc_DJ}  (49)
    FUNCTION GET_NEXT_DJ(N,A,B,ZETA,XI,TGAMMA,ALPHA2,V0,V1,DeltaP) RESULT(Vout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A,B(PolS:PolD),ZETA(PolS:PolD,JS:JC),XI
        REAL(DP),INTENT(IN)::TGAMMA,ALPHA2
        REAL(DP),INTENT(IN)::V0(JS:JD0,2),V1(JS:JD0,2)
        REAL(DP),INTENT(IN)::DeltaP(PolS:PolD,PolS:PolD)
        REAL(DP)::Vout(JS:JD0,PolS:PolD)
        REAL(DP)::t,t1,t2,t3,t4,t5,t6
        Vout(JDS:JD0,:)=GET_NEXT_DER_POL(N,V1(JS:J0,:),V0(JDS:JD0,:),ALPHA2)
        t=R_ONE/(N+R_ONE)
        t1=R_ONE-t
        t2=R_ONE-R_TWO*t
        t3=R_TWO-R_ONE/N
        t4=R_ONE-R_ONE/N
        Vout(JS,:)=t1*(A*Vout(JD0,:)+B(:)*Vout(JD0,[PolD,PolS]))-&
            &t2*ALPHA2*V1(JDS,:)+t1*TGAMMA*Vout(JDS,:)+&
            &t*(ZETA(PolS,JS)*DeltaP(PolD,:)+ZETA(PolD,JS)*DeltaP(PolS,:))

        Vout(JC,:)=XI*t1*Vout(JD0,:)-t2*ALPHA2*V1(JDC,:)+&
            &TGAMMA*t1*Vout(JDC,:)+&
            &t*(ZETA(PolS,JC)*DeltaP(PolD,:)+ZETA(PolD,JC)*DeltaP(PolS,:))
        !           PRINT*,N,XI*Vout(JD0,PolD)/(TGAMMA*Vout(JDC,PolD))+R_ONE,A*Vout(JD0,PolD)/(TGAMMA*Vout(JDS,PolD))+R_ONE,"BBB"
        !                   & Vout(JDS,PolD)/Vout(JDC,PolD),"BBB"
        !           PRINT*,N,XI*Vout(JD0,PolS)/(TGAMMA*Vout(JDC,PolS))+R_ONE,A*Vout(JD0,PolS)/(TGAMMA*Vout(JDS,PolS))+R_ONE,"CCC"
        !                   & Vout(JDS,PolS)/Vout(JDC,PolS),"CCC"
        !           PRINT*,N,XI*Vout(J0,PolD),TGAMMA*Vout(JC,PolD)
        !                   &t*(ZETA(PolS,JC)*DeltaP(PolD,PolD)+ZETA(PolD,JC)*DeltaP(PolS,PolD))
        !           PRINT*,N,Vout(JC,PolD)
        Vout(J0,:)=t3*(XI*V1(JC,:)+A*V1(JS,:)+B(:)*V1(JS,[PolD,PolS])+TGAMMA*V1(J0,:))&
            &-ALPHA2*t4*V0(J0,:)
    ENDFUNCTION
    FUNCTION GET_NEXT_DJ2(N,A,B,ZETA,XI,TGAMMA,ALPHA2,V0,V1,DeltaP) RESULT(Vout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A,B(PolS:PolD),ZETA(PolS:PolD,JS:JC),XI
        REAL(DP),INTENT(IN)::TGAMMA,ALPHA2
        REAL(DP),INTENT(IN)::V0,V1(JS:JD0,2)
        REAL(DP),INTENT(IN)::DeltaP(PolS:PolD,PolS:PolD)
        REAL(DP)::Vout
        REAL(DP)::t,t1,t2,t3,t4,t5,t6,tmp
        tmp=XI*V1(J0,PolD)+TGAMMA*V1(JC,PolD)
        Vout=GET_NEXT_DER_POL(N,tmp,V0,ALPHA2)
    ENDFUNCTION
    !--------------------------------------------------!\eqref{calc_der_theta_DJ}  (53)
    FUNCTION GET_NEXT_DTHETA_DJ(N,A,B,ZETA,XI,TGAMMA,ALPHA2,DA,DB,DXI,V2,V1,DV0,DV1,DDeltaP) RESULT(DVout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A,B,ZETA(PolS:PolD,JS:JC),XI
        REAL(DP),INTENT(IN)::TGAMMA,ALPHA2
        REAL(DP),DIMENSION(PolS:PolD),INTENT(IN)::DA,DB,DXI
        REAL(DP),INTENT(IN)::V2(JS:JD0,PolS:PolD),V1(JS:JD0,PolS:PolD)
        REAL(DP),INTENT(IN)::DV0(JS:JD0,PolS:PolD),DV1(JS:JD0,PolS:PolD)
        REAL(DP),INTENT(IN)::DDeltaP(PolS:PolD,PolS:PolD)
        REAL(DP)::DVout(JS:JD0,PolS:PolD)
        REAL(DP)::t,t1,t2,t3,t4,t5,t6
        DVout=GET_NEXT_DJ(N,A,[B,B],ZETA,XI,TGAMMA,ALPHA2,DV0,DV1,DDeltaP)
        t=R_ONE/(N+R_ONE)
        t1=R_ONE-t
        t2=R_TWO-R_ONE/N
        DVout(JS,:)=DVout(JS,:)+&
            & t1*DA([PolD,PolS])*V2(JD0,:)+t1*DB(:)*V2(JD0,[PolD,PolS])

        DVout(JC,:)=DVout(JC,:)+t1*DXI([PolD,PolS])*V2(JD0,:)

        DVout(J0,:)=DVout(J0,:)+&
            &t2*(DXI([PolD,PolS])*V1(JC,:)+DA([PolD,PolS])*V1(JS,:)+DB(:)*V1(JS,[PolD,PolS]))
    ENDFUNCTION

    !--------------------------------------------------!\eqref{calc_der_phi_DJ}  (57)
    FUNCTION GET_NEXT_DPHI_DJ(N,A,B,ZETA,XI,TGAMMA,ALPHA2,DA,DB,V2,V1,DV0,DV1,DDeltaP) RESULT(DVout)
        INTEGER(LINT),INTENT(IN)::N
        REAL(DP),INTENT(IN)::A,B,ZETA(PolS:PolD,JS:JC),XI
        REAL(DP),INTENT(IN)::TGAMMA,ALPHA2
        REAL(DP),INTENT(IN)::DA(PolS:PolD),DB(PolS:PolD)
        REAL(DP),INTENT(IN)::V2(JS:JD0,PolS:PolD),V1(JS:JD0,PolS:PolD)
        REAL(DP),INTENT(IN)::DV0(JS:JD0,PolS:PolD),DV1(JS:JD0,PolS:PolD)
        REAL(DP),INTENT(IN)::DDeltaP(PolS:PolD,PolS:PolD)
        REAL(DP)::DVout(JS:JD0,PolS:PolD)
        REAL(DP)::t,t1,t2,t3,t4,t5,t6
        DVout=GET_NEXT_DJ(N,A,[B,B],ZETA,XI,TGAMMA,ALPHA2,DV0,DV1,DDeltaP)
        t=R_ONE/(N+R_ONE)
        t1=R_ONE-t
        t2=R_TWO-R_ONE/N
        DVout(JS,:)=DVout(JS,:)+&
            & t1*DA([PolD,PolS])*V2(JD0,:)+t1*DB(:)*V2(JD0,[PolD,PolS])
        DVout(J0,:)=DVout(J0,:)+&
            & t2*(DA([PolD,PolS])*V1(JS,:)+DB(:)*V1(JS,[PolD,PolS]))

    ENDFUNCTION
    !-------------------------------------------------------------------------------------------!
    !\eqref{initial_A_0, initial_A_1}  (21), (22)
    SUBROUTINE GET_INITAL_FOR_A(cr,alpha,GAMMA_SHIFT,V0,V1)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),INTENT(INOUT)::V0(AS:ADDC),V1(AS:ADDC)
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/initial_A.F90"
        END ASSOCIATE
    ENDSUBROUTINE
    !\eqref{initial_der_1_theta_A_0,initial_der_1_theta_A_1}  (24), (25)
    SUBROUTINE GET_INITAL_FOR_DTHETA_A(cr,alpha,GAMMA_SHIFT,V0,V1)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),INTENT(INOUT)::V0(AS:ADDC),V1(AS:ADDC)
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/initial_der_1_theta_A.F90"
        END ASSOCIATE
    ENDSUBROUTINE
    !-------------------------------------------------------------------------------------------!
    !\eqref{initial_B_0, initial_B_1}  (31), (32)
    SUBROUTINE GET_INITAL_FOR_B(cr,alpha,GAMMA_SHIFT,V0,V1)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),INTENT(INOUT)::V0(BS:BDD0),V1(BS:BDD0)
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/initial_B.F90"
        END ASSOCIATE
    ENDSUBROUTINE

    !--------------------------------------!\eqref{initial_der_1_theta_B_0, initial_der_1_theta_B_1}  (34), (35)
    SUBROUTINE GET_INITAL_FOR_DTHETA_B(cr,alpha,GAMMA_SHIFT,V0,V1)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),INTENT(INOUT)::V0(BS:BDD0),V1(BS:BDD0)
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/initial_der_1_theta_B.F90"
        END ASSOCIATE
    ENDSUBROUTINE
    !------------------------------------!\eqref{initial_DI}  (40)
    SUBROUTINE GET_INITAL_FOR_DI(cr,alpha,GAMMA_SHIFT,DV0,DV1)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),INTENT(INOUT)::DV0(I0:IDC,PolS:PolD)
        REAL(DP),INTENT(INOUT)::DV1(I0:IDC,PolS:PolD)
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/initial_DI.F90"
        END ASSOCIATE
    ENDSUBROUTINE
    !------------------------------------!\eqref{initial_der_1_theta_DI}  (45)
    SUBROUTINE GET_INITAL_FOR_DTHETA_DI(cr,alpha,GAMMA_SHIFT,DV0,DV1)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),INTENT(INOUT)::DV0(I0:IDC,PolS:PolD)
        REAL(DP),INTENT(INOUT)::DV1(I0:IDC,PolS:PolD)
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/initial_der_1_theta_DI.F90"
        END ASSOCIATE
    ENDSUBROUTINE

    !------------------------------------!\eqref{initial_DJ}  (50)
    SUBROUTINE GET_INITAL_FOR_DJ(cr,alpha,GAMMA_SHIFT,DV0,DV1)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),INTENT(INOUT)::DV0(JS:JD0,PolS:PolD)
        REAL(DP),INTENT(INOUT)::DV1(JS:JD0,PolS:PolD)
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/initial_DJ.F90"
        END ASSOCIATE
    ENDSUBROUTINE
    !------------------------------------!\eqref{initial_der_1_theta_DJ}  (54)
    SUBROUTINE GET_INITAL_FOR_DTHETA_DJ(cr,alpha,GAMMA_SHIFT,DV0,DV1)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),INTENT(INOUT)::DV0(JS:JD0,PolS:PolD),DV1(JS:JD0,PolS:PolD)
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/initial_der_1_theta_DJ.F90"
        END ASSOCIATE
    ENDSUBROUTINE
    !------------------------------------!\eqref{initial_der_1_phi_DJ}  (58)
    SUBROUTINE GET_INITAL_FOR_DPHI_DJ(cr,alpha,GAMMA_SHIFT,DV0,DV1)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),INTENT(INOUT)::DV0(JS:JD0,PolS:PolD),DV1(JS:JD0,PolS:PolD)
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/initial_der_1_phi_DJ.F90"
        END ASSOCIATE
    ENDSUBROUTINE
END MODULE  GLOBAL_LATERAL_INTEGRATION_2D_MODULE
