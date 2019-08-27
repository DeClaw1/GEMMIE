!Formulas from ../Notes/lateral_integration.pdf
!Author=Mikhail Kruglyakov
!Created=Thu 04 Oct 2018 02:26:07 PM CEST
MODULE  GLOBAL_TABULAR_INTEGRATION_MODULE
    USE LATERAL_DATA_TYPES_MODULE
    USE LEGENDRE_POLYNOMIALS_MODULE
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PRIVATE
    PUBLIC::CALC_LOCAL_EXPANTION_COEFFS
CONTAINS

    SUBROUTINE CALC_LOCAL_EXPANTION_COEFFS(N,Ns,z1,z2,C) !\eqref{def_C, calc_C}  (14), (15)
        INTEGER,INTENT(IN)::N,Ns
        REAL(DP),INTENT(IN)::z1,z2  
        REAL(DP),INTENT(OUT)::C(1:N,0:Ns)
        REAL(DP)::D(0:N,0:Ns)
        REAL(DP)::PD2(2,0:N+1)

        REAL(DP)::l,s,z(2),t1,t2,s2,l2,q,t3
        INTEGER::Jn,Js,K
        C=R_ZERO
        D=R_ZERO
        z=[z1,z2]
        l=z2-z1
        l2=l/R_TWO
        s=z2+z1
        s2=s/R_TWO
        K=N+1
        PD2(1,0)=R_TWO/l
        PD2(2,0)=R_ZERO
        PD2(1,1)=s/l
        PD2(2,1)=R_ONE
        DO Jn=2,K
            PD2(:,Jn)=GET_NEXT_DELTA_POL(Jn,s2,l2,PD2(:,Jn-1),PD2(:,Jn-2))
        ENDDO
        DO Jn=1,N 
            C(Jn,0)=(PD2(2,Jn+1)-PD2(2,Jn-1))/(R_TWO*Jn+R_ONE)
            D(Jn,0)=PD2(2,Jn)/Jn
        ENDDO

        IF (Ns==0) RETURN

        q=l2
        DO Js=1,Ns
            C(Js,Js)=q!R_ONE
            D(Js,Js)=R_ZERO
            t3=(R_TWO*Js+R_ONE)/(R_TWO*Js-R_ONE)
            DO Jn=Js+1,N
                t2=R_ONE-R_ONE/Jn
                t1=R_ONE/(R_ONE+(Js+R_ONE)/Jn)
                D(Jn,Js)=GET_NEXT_DER_POL(Jn,C(Jn-1,Js),D(Jn-2,Js))
                C(Jn,Js)=(-t2*D(Jn-1,Js)+s2*D(Jn,Js)+l2*t3*D(Jn,Js-1))*t1
                !C(Jn,Js)=(-t2*D(Jn-1,Js)+s2*D(Jn,Js)+t3*D(Jn,Js-1))*t1
            ENDDO
            q=q*l2
        ENDDO
    ENDSUBROUTINE
END MODULE  GLOBAL_TABULAR_INTEGRATION_MODULE
