!File=LATERAL_DATA_TYPES_MODULE.F90
!Author=Mikhail Kruglyakov
!Created=Wed 03 Oct 2018 01:30:12 PM CEST
MODULE  LATERAL_DATA_TYPES_MODULE
    USE ISO_C_BINDING
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PRIVATE
    TYPE :: CELL_TRIG_DATA
        REAL(DP)::Theta_1,Theta_2,Phi_1,Phi_2
        REAL(DP)::SinTheta_1,SinTheta_2,CosTheta_1,CosTheta_2
        REAL(DP)::SinTheta2_1,SinTheta2_2,CosTheta2_1,CosTheta2_2
        REAL(DP)::SinPhi_1,SinPhi_2,CosPhi_1,CosPhi_2
        REAL(DP)::SinPhi2_1,SinPhi2_2,CosPhi2_1,CosPhi2_2
    ENDTYPE

    TYPE :: RECV_TRIG_DATA
        REAL(DP)::Phi,Theta
        REAL(DP)::SinPhi,CosPhi,SinPhi2,CosPhi2
        REAL(DP)::SinTheta,CosTheta,SinTheta2,CosTheta2
    ENDTYPE
    TYPE :: CELL_RECV_TRIG_DATA
        REAL(DP)::Kappa,Tau,Mu,Nu,Theta
        REAL(DP)::SinKappa,CosKappa,SinTau,CosTau
        REAL(DP)::SinMu,CosMu,SinNu,CosNu
        REAL(DP)::SinKappa2,CosKappa2,SinTau2,CosTau2
        REAL(DP)::SinMu2,CosMu2,SinNu2,CosNu2
        REAL(DP)::SinTheta,CosTheta,SinTheta2,CosTheta2
    ENDTYPE

    REAL(DP),PARAMETER,PUBLIC :: R_FOUR=4.0_DP

    INTERFACE LOAD_CELL_TRIG_DATA
        MODULE PROCEDURE LOAD_CELL_TRIG_DATA_ANGL, LOAD_CELL_TRIG_DATA_TRIG
    ENDINTERFACE

    INTERFACE LOAD_RECV_TRIG_DATA
        MODULE PROCEDURE LOAD_RECV_TRIG_DATA_ANGL, LOAD_RECV_TRIG_DATA_TRIG
    ENDINTERFACE
    INTERFACE LOAD_CELL_RECV_TRIG_DATA
        MODULE PROCEDURE LOAD_CELL_RECV_TRIG_DATA_CR,LOAD_CELL_RECV_TRIG_DATA_ANG
    ENDINTERFACE

    PUBLIC:: RECV_TRIG_DATA,CELL_TRIG_DATA
    PUBLIC:: CELL_RECV_TRIG_DATA
    PUBLIC:: LOAD_CELL_TRIG_DATA, LOAD_RECV_TRIG_DATA
    PUBLIC:: LOAD_CELL_RECV_TRIG_DATA

CONTAINS
    FUNCTION LOAD_CELL_RECV_TRIG_DATA_CR(cell,recv) RESULT(CR)
        TYPE(CELL_TRIG_DATA)::cell
        TYPE(RECV_TRIG_DATA)::recv
        TYPE(CELL_RECV_TRIG_DATA)::CR
        CR=LOAD_CELL_RECV_TRIG_DATA_ANG(recv%Theta,recv%Phi,&
            &cell%Theta_1,cell%Theta_2,&
            &cell%Phi_1,cell%Phi_2)
    ENDFUNCTION
    FUNCTION LOAD_CELL_RECV_TRIG_DATA_ANG(theta,phi,theta1,theta2,phi1,phi2) RESULT(CR)
        REAL(DP),INTENT(IN)::theta,phi,theta1,theta2,phi1,phi2
        TYPE(CELL_RECV_TRIG_DATA)::CR

        CR%Kappa=(theta1+theta2)/R_TWO
        CR%Tau=(theta2-theta1)/R_TWO
        CR%mu=(phi2-phi1)/R_TWO
        CR%nu=phi-(phi2+phi1)/R_TWO
        CR%theta=theta

        CR%SinKappa=SIN(CR%Kappa)
        CR%CosKappa=COS(CR%Kappa)

        CR%SinTau=SIN(CR%Tau)
        CR%CosTau=COS(CR%Tau)

        CR%SinMu=SIN(CR%Mu)
        CR%CosMu=COS(CR%Mu)

        CR%SinNu=SIN(CR%Nu)
        CR%CosNu=COS(CR%Nu)

        CR%CosTheta=COS(Theta)
        CR%SinTheta=SIN(Theta)

        CR%SinKappa2=CR%SinKappa**R_TWO
        CR%CosKappa2=CR%CosKappa**R_TWO

        CR%SinTau2  =CR%SinTau**R_TWO 
        CR%CosTau2  =CR%CosTau**R_TWO 

        CR%SinMu2   =CR%SinMu**R_TWO   
        CR%CosMu2   =CR%CosMu**R_TWO   

        CR%SinNu2   =CR%SinNu**R_TWO   
        CR%CosNu2   =CR%CosNu**R_TWO   

        CR%CosTheta2=CR%CosTheta**R_TWO
        CR%SinTheta2=CR%SinTheta**R_TWO
    ENDFUNCTION

    FUNCTION LOAD_CELL_TRIG_DATA_TRIG(u,v,p,q,su,sv,cu,cv,sp,sq,cp,cq) RESULT (CELL)
        REAL(DP),INTENT(IN)::u,v,p,q
        REAL(DP),INTENT(IN)::sp,sq,cp,cq
        REAL(DP),INTENT(IN)::su,sv,cu,cv
        TYPE(CELL_TRIG_DATA)::CELL

        CELL%Theta_1=u
        CELL%Theta_2=v
        CELL%Phi_1=p
        CELL%Phi_2=q

        CELL%SinTheta_1=su
        CELL%SinTheta_2=sv
        CELL%CosTheta_1=cu
        CELL%CosTheta_2=cv

        CELL%SinPhi_1=sp
        CELL%SinPhi_2=sq
        CELL%CosPhi_1=cp
        CELL%CosPhi_2=cq

        CELL%SinTheta2_1=su*su
        CELL%SinTheta2_2=sv*sv
        CELL%CosTheta2_1=cu*cu
        CELL%CosTheta2_2=cv*cv


        CELL%SinPhi2_1=sp*sp
        CELL%SinPhi2_2=sq*sq
        CELL%CosPhi2_1=cp*cp
        CELL%CosPhi2_2=cq*cq
    ENDFUNCTION
    FUNCTION LOAD_CELL_TRIG_DATA_ANGL(u,v,p,q) RESULT (CELL)
        REAL(DP),INTENT(IN)::u,v,p,q
        TYPE(CELL_TRIG_DATA)::CELL

        CELL%Theta_1=u
        CELL%Theta_2=v
        CELL%Phi_1=p
        CELL%Phi_2=q

        CELL%SinTheta_1=SIN(u)
        CELL%SinTheta_2=SIN(v)
        CELL%CosTheta_1=COS(u)
        CELL%CosTheta_2=COS(v)


        CELL%SinPhi_1=SIN(p)
        CELL%SinPhi_2=SIN(q)
        CELL%CosPhi_1=COS(p)
        CELL%CosPhi_2=COS(q)

        CELL%SinTheta2_1=CELL%SinTheta_1**R_TWO
        CELL%SinTheta2_2=CELL%SinTheta_2**R_TWO
        CELL%CosTheta2_1=CELL%CosTheta_1**R_TWO
        CELL%CosTheta2_2=CELL%CosTheta_2**R_TWO


        CELL%SinPhi2_1=  CELL%SinPhi_1**R_TWO
        CELL%SinPhi2_2=  CELL%SinPhi_2**R_TWO
        CELL%CosPhi2_1=  CELL%CosPhi_1**R_TWO
        CELL%CosPhi2_2=  CELL%CosPhi_2**R_TWO
    ENDFUNCTION
    FUNCTION LOAD_RECV_TRIG_DATA_TRIG(phi,theta,sphi,cphi,stheta,ctheta) RESULT (RECV)
        REAL(DP),INTENT(IN)::phi
        REAL(DP),INTENT(IN)::theta
        REAL(DP),INTENT(IN)::sphi,cphi
        REAL(DP),INTENT(IN)::stheta,ctheta
        TYPE(RECV_TRIG_DATA)::RECV

        recv%Phi=phi
        recv%theta=theta
        recv%SinPhi=    sphi    
        recv%CosPhi=    cphi    
        recv%SinTheta=  stheta
        recv%CosTheta=  ctheta
        recv%SinPhi2=   recv%SinPhi**R_TWO  
        recv%CosPhi2=   recv%CosPhi**R_TWO  
        recv%SinTheta2= recv%SinTheta**R_TWO    
        recv%CosTheta2= recv%CosTheta**R_TWO    
    ENDFUNCTION

    FUNCTION LOAD_RECV_TRIG_DATA_ANGL(phi,theta) RESULT (RECV)
        REAL(DP),INTENT(IN)::phi
        REAL(DP),INTENT(IN)::theta
        TYPE(RECV_TRIG_DATA)::RECV
        recv%Phi=phi
        recv%theta=theta
        recv%SinPhi=SIN(phi)    
        recv%CosPhi=COS(phi)    
        recv%SinTheta=SIN(theta)
        recv%CosTheta=COS(theta)
        recv%SinPhi2=   recv%SinPhi**R_TWO  
        recv%CosPhi2=   recv%CosPhi**R_TWO  
        recv%SinTheta2= recv%SinTheta**R_TWO    
        recv%CosTheta2= recv%CosTheta**R_TWO    
    ENDFUNCTION
ENDMODULE  LATERAL_DATA_TYPES_MODULE
