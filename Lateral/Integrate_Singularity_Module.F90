MODULE  INTEGRATE_SINGULARITY_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GAUSS_INTEGRATION_MODULE
    IMPLICIT NONE
    PRIVATE
    INTEGER,PARAMETER::N=21
    INTEGER,PARAMETER::N_NODES=NODES_NUMBER(N)
    PUBLIC::INTEGRATE_LOG_DTHETA_ALONG_PHI1
    PUBLIC::INTEGRATE_LOG_DTHETA_ALONG_PHI_THETA1
CONTAINS
    FUNCTION INTEGRATE_LOG_DTHETA_ALONG_PHI1(phi_r,theta_r,phi_s,theta_s) RESULT(RES)
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        REAL(DP)::RES
        REAL(DP)::dphi(2),a(2),b(2),c(2),d(2),a1,cdphi(2),s(2)
        dphi=phi_r-phi_s
        b=INTEGRATE_LOG_DTHETA_MAIN(phi_s(2)-phi_s(1),dphi(1),dphi(2),theta_r,theta_s)
        d=(b-COS(theta_r)*(phi_s(2)-phi_s(1)))*SIN(theta_s)!/SIN(theta_r)

        RES=(d(2)-d(1))/SIN(theta_r)
    ENDFUNCTION

    FUNCTION INTEGRATE_LOG_DTHETA_ALONG_PHI_THETA1(phi_r,theta_r,phi_s,theta_s) RESULT(RES)
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        REAL(DP)::RES
        REAL(DP)::dtheta(2),dphi(2),d1,dt2,st2

        REAL(DP)::X(N_NODES),W(N_NODES),F(N_NODES),S,S1,S2
        INTEGER::I              
        dtheta=theta_s-theta_r
        d1=phi_s(2)-phi_s(1)
        dphi=phi_r-phi_s
        dt2=(theta_s(2)-theta_s(1))/R_TWO
        st2=(theta_s(2)+theta_s(1))/R_TWO
        S=-R_TWO*COS(theta_r)*d1*SIN(dt2)*COS(st2)
        IF (PRODUCT(dtheta)>R_ZERO)  THEN
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1),theta_s(2),X,W)
            F=INTEGRATE_LOG_DTHETA_MAIN(d1,dphi(1),dphi(2),theta_r,X)
            S=S+SUM(F*W*COS(X))
            RES=S/SIN(theta_r)
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,theta_s(2)-theta_r,X,W)
            !       F=INTEGRATE_LOG_DTHETA_SINGULARITY_D_1(d1,dphi(1),dphi(2),theta_r,X)
            !       S=S+SUM(F*W*SIN(X))*SIN(theta_r)
            !       F=INTEGRATE_LOG_DTHETA_SINGULARITY_S_1(d1,dphi(1),dphi(2),theta_r,X)
            !       S=S-SUM(F*W*COS(X))*COS(theta_r)
            F=INTEGRATE_LOG_DTHETA_SINGULARITY_1(d1,dphi(1),dphi(2),theta_r,X)
            S=S+SUM(F*W)
            RES=S/SIN(theta_r)
        ENDIF
    ENDFUNCTION
#define TODO
#ifndef TODO
    FUNCTION INTEGRATE_LOG_DPHI_ALONG_THETA1(phi_r,theta_r,phi_s,theta_s) RESULT(RES)
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        REAL(DP)::RES
        REAL(DP)::S1(2),S2(2),S3(2)
        REAL(DP)::t(2)
        t=phi_r-phi_s
        S1=-(COS(theta_r)*SIN(theta_r)*LOG(ABS((&
            &COS(t)*SIN(theta_r)*SIN(theta_s(2))&
            &+COS(theta_r)*COS(theta_s(2))-R_ONE)&
            &/(COS(t)*SIN(theta_r)*SIN(theta_s(1))&
            &+COS(theta_r)*COS(theta_s(1))-R_ONE)))&
            &/((SIN(t)**2*SIN(theta_r)**2-R_ONE))

        S3=COS(t)*SIN(x)**2*(theta_s(2)-theta_s(1))&
            &/((SIN(t)**2*SIN(theta_r)**2-R_ONE))

        %o97(2) = -(2*cos(t)*sin(x)*(atan(((cos(x)+1)*sin(y2)-cos(t)*sin(&
            &x)*cos(y2)-cos(t)*sin(x))/(sin(t)*sin(x)*(cos(y2)+1)))-atan(((cos&
            &(x)+1)*sin(y1)-cos(t)*sin(x)*cos(y1)-cos(t)*sin(x))/(sin(t)*sin(x&
            &)*(cos(y1)+1)))))/(sin(t)*(sin(t)*sin(x)-1)*(sin(t)*sin(x)+1))
    ENDFUNCTION
#endif

    ELEMENTAL FUNCTION INTEGRATE_LOG_DTHETA_MAIN(dphi,phi1,phi2,theta_r,theta_s) RESULT(RES)
        REAL(DP),INTENT(IN)::dphi,phi1,phi2
        REAL(DP),INTENT(IN)::theta_r,theta_s
        REAL(DP)::RES
        REAL(DP)::c,c1,c2,a1,a2,d,b
        c=(R_ONE-COS(theta_r+theta_s))/(COS(theta_r)-COS(theta_s))
        c1=COS(phi1/R_TWO)
        c2=COS(phi2/R_TWO)
        a1=TAN(phi1/R_TWO)
        a2=TAN(phi2/R_TWO)
        d=SIN(dphi/R_TWO)/c1/c2
        b=c*d/(R_ONE+c*c*a1*a2)
        b=ATAN(b)
        RES=R_TWO*b
    ENDFUNCTION

    ELEMENTAL FUNCTION INTEGRATE_LOG_DTHETA_SINGULARITY_S_1(dphi,phi1,phi2,theta_r,x) RESULT(RES)
        REAL(DP),INTENT(IN)::dphi,phi1,phi2
        REAL(DP),INTENT(IN)::theta_r,x
        REAL(DP)::RES
        REAL(DP)::cs,a(2),b(2),c(2),w
        cs=R_TWO*COS(theta_r)

        a(1)=TAN(phi1/R_TWO)
        a(2)=TAN(phi2/R_TWO)

        c=R_ONE+a**2*(COS(x)-COS(R_TWO*theta_r))/(R_ONE-COS(x))
        b=a*cs/c
        w=(b(2)-b(1))/(R_ONE+b(2)*b(1))
        RES=R_TWO*ATAN(w)
    ENDFUNCTION

    ELEMENTAL FUNCTION INTEGRATE_LOG_DTHETA_SINGULARITY_D_1(dphi,phi1,phi2,theta_r,x) RESULT(RES)
        REAL(DP),INTENT(IN)::dphi,phi1,phi2
        REAL(DP),INTENT(IN)::theta_r,x
        REAL(DP)::RES
        REAL(DP)::cs,a(2),b(2),c(2),w
        cs=R_TWO*COS(x/R_TWO)*SIN(theta_r)/SIN(x/R_TWO)

        a(1)=TAN(phi1/R_TWO)
        a(2)=TAN(phi2/R_TWO)

        c=R_ONE-a**2*(COS(x)-COS(R_TWO*theta_r))/(R_ONE-COS(x))
        b=a*cs/c
        w=(b(2)-b(1))/(R_ONE+b(2)*b(1))
        RES=R_TWO*ATAN(w)
    ENDFUNCTION
    ELEMENTAL FUNCTION INTEGRATE_LOG_DTHETA_SINGULARITY_1(dphi,phi1,phi2,theta_r,x) RESULT(RES)
        REAL(DP),INTENT(IN)::dphi,phi1,phi2
        REAL(DP),INTENT(IN)::theta_r,x
        REAL(DP)::RES
        REAL(DP)::cs,cd,a(2),bs(2),bd(2),c(2),ws,wd,q
        cs=R_TWO*COS(theta_r)
        cd=R_TWO*COS(x/R_TWO)*SIN(theta_r)/SIN(x/R_TWO)

        a(1)=TAN(phi1/R_TWO)
        a(2)=TAN(phi2/R_TWO)

        c=a**2*(COS(x)-COS(R_TWO*theta_r))/R_TWO/SIN(x/R_TWO)/SIN(x/R_TWO)
        bs=a*cs/(R_ONE+c)
        bd=a*cd/(R_ONE-c)
        ws=(bs(2)-bs(1))/(R_ONE+bs(2)*bs(1))
        wd=(bd(2)-bd(1))/(R_ONE+bd(2)*bd(1))
        ws=ATAN(ws)
        wd=ATAN(wd)

        IF (c(2)>R_ONE .AND. c(1)<=R_ONE .AND. PRODUCT(bd) > -R_ONE )  wd=wd-PI

        RES=R_TWO*(wd*SIN(x)*SIN(theta_r)-ws*COS(x)*COS(theta_r))
    ENDFUNCTION
    !-(cos(2*x)-cos(d))/(cos(d)-1)
    !(2*cos(d/2.d+0)*sin(x))/sin(d/2.d+0)
    !2 cos(x)

END MODULE  INTEGRATE_SINGULARITY_MODULE
