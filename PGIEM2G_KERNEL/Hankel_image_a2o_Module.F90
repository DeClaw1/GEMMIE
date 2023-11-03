!Copyright (c) 2016 Mikhail Kruglyakov 
!This file is part of GIEM2G.
!
!GIEM2G is free software: you can redistribute it and/or modify
!it under the terms of the GNU General Public License as published by
!the Free Software Foundation, either version 2 of the License.
!
!GIEM2G is distributed in the hope that it will be useful,
!but WITHOUT ANY WARRANTY; without even the implied warranty of
!MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!GNU General Public License for more details.
!
!You should have received a copy of the GNU General Public License
!along with GIEM2G.  If not, see <http://www.gnu.org/licenses/>.
!
!
!

MODULE  HANKEL_IMAGE_A2O_MODULE 
    USE CONST_MODULE
    USE DATA_TYPES_MODULE
    USE APQ_Module
    USE LEGENDRE_VERTICAL_MODULE
    USE INTEGRAL_CODES_UTILITIES
    USE LEGENDRE_VERTICAL_OPTIONS_MODULE

    USE Timer_Module 
    IMPLICIT NONE   
    PRIVATE


#define no_compile
    PUBLIC::  Calc_Integral_U2

CONTAINS




    SUBROUTINE Calc_Integral_U2(anomaly,bkg,recv,lms,WT,Np,Npxy,in_cell,G_E,G_H,calc_time)
        TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        TYPE (RECEIVER_TYPE),INTENT(IN)::recv
        REAL (RealParm), INTENT(IN) ::lms
        INTEGER,INTENT(IN)::Np,Npxy
        LOGICAL,INTENT(IN)::in_cell
        REAL (RealParm), INTENT(IN) ::WT(Npxy,1:6)
        COMPLEX(REALPARM),INTENT(INOUT):: G_E(Npxy,REXX:REZZ,0:Np,1:anomaly%Nz)
        COMPLEX(REALPARM),INTENT(INOUT):: G_H(Npxy,RHXX:RHZY,0:Np,1:anomaly%Nz)
        REAL(REALPARM),INTENT(INOUT)::calc_time(2)

        COMPLEX(REALPARM)::A(bkg%Nl,bkg%Nl,2),p(bkg%Nl,2),q(bkg%Nl,2),eta(bkg%Nl),Arr(bkg%Nl,2)
        COMPLEX(REALPARM)::expz(anomaly%Nz)

        COMPLEX(REALPARM)::Psi(0:Np)
        COMPLEX(REALPARM)::fcont_t(2,anomaly%Nz),pez(2,anomaly%Nz)
        COMPLEX(REALPARM)::fcont_b(2,anomaly%Nz),qez(2,anomaly%Nz)
        COMPLEX(REALPARM)::t_frame(3,0:1,anomaly%Nz),b_frame(3,0:1,anomaly%Nz)
        COMPLEX(REALPARM)::frecv_t(2,2),frecv_b(2,2),kappa,rho_r
        COMPLEX(REALPARM)::G(RC_G1:RC_G2),G11(RC_G1:RC_G2,0:1),G12,eta_r2
        REAL(KIND = RealParm) ::lm2,time1,time2
        INTEGER::N,Nz
        INTEGER:: Iz,l,Ip,rl
#ifdef internal_timer
        time1=GetTime()
#endif
        lm2=lms*lms
        CALL Calc_APQ(bkg,lms,Arr,p,q,eta,A)
        DO Iz=1,anomaly%Nz
            l=anomaly%Lnumber(Iz)
            expz(Iz)=EXP(-eta(l)*(anomaly%dz(Iz)))
        ENDDO
        Nz=anomaly%Nz
        eta_r2=lm2-bkg%k2(recv%recv_layer)
        rho_r=C_ONE/bkg%csigma(recv%recv_layer)
        rl=recv%recv_layer
        N=recv%anom_cell
        IF (N<1) THEN
            CALL Calc_Recv_Part_Top(bkg,anomaly,A,p,q,eta,recv,ONE,frecv_t)
            CALL Calc_qexpz(bkg,anomaly,expz,eta,q,qez)
            CALL OBTAIN_ALL_BOTTOM_FRAMES(bkg,anomaly,ONE,expz,eta,qez,fcont_b,b_frame)
#ifdef internal_timer
            time2=GetTime()
            calc_time(2)=calc_time(2)+time2-time1
#endif
            CALL Calc_G_not_match(1,Nz,1,Nz,Np,Npxy,anomaly,eta,expz,&
                &frecv_t,fcont_b,b_frame,bkg%iwm,rho_r,lm2,WT,G_E,G_H)                
#ifdef internal_timer
            time1=GetTime()
            calc_time(1)=calc_time(1)+time1-time2
#endif

        ELSEIF (N>Nz) THEN

            CALL Calc_Recv_Part_Bottom(bkg,anomaly,A,p,q,eta,recv,Nz,frecv_b)
            CALL Calc_pexpz(bkg,anomaly,expz,eta,p,pez)
            CALL OBTAIN_ALL_TOP_FRAMES(bkg,anomaly,ZERO,expz,eta,pez,fcont_t,t_frame)
#ifdef internal_timer
            time2=GetTime()
            calc_time(2)=calc_time(2)+time2-time1
#endif
            CALL Calc_G_not_match(Nz,1,-1,Nz,Np,Npxy,anomaly,eta,expz,&
                &frecv_b,fcont_t,t_frame,bkg%iwm,rho_r,lm2,WT,G_E,G_H)                
#ifdef internal_timer
            time1=GetTime()
            calc_time(1)=calc_time(1)+time1-time2
#endif
        ELSE
            CALL Calc_qexpz(bkg,anomaly,expz,eta,q,qez)
            CALL Calc_pexpz(bkg,anomaly,expz,eta,p,pez)
            IF (N<Nz)THEN
                CALL Calc_Recv_Part_Top(bkg,anomaly,A,p,q,eta,recv,N+1,frecv_t)
                CALL OBTAIN_ALL_BOTTOM_FRAMES(bkg,anomaly,N+1,expz,eta,qez,fcont_b,b_frame)
#ifdef internal_timer
                time2=GetTime()
                calc_time(2)=calc_time(2)+time2-time1
#endif
                CALL Calc_G_not_match(N+1,Nz,1,Nz,Np,Npxy,anomaly,eta,expz,&
                    &frecv_t,fcont_b,b_frame,bkg%iwm,rho_r,lm2,WT,G_E,G_H)                
#ifdef internal_timer
                time1=GetTime()
                calc_time(1)=calc_time(1)+time1-time2
#endif
            ENDIF
#ifndef RECIEVERS_AT_CELL_BORDERS
            IF (N>1) THEN
                CALL Calc_Recv_Part_Bottom(bkg,anomaly,A,p,q,eta,recv,N-1,frecv_b)
                CALL OBTAIN_ALL_TOP_FRAMES(bkg,anomaly,Nz-N+1,expz,eta,pez,fcont_t,t_frame)
#else
                IF (N>=1) THEN
                    CALL Calc_Recv_Part_Bottom(bkg,anomaly,A,p,q,eta,recv,N,frecv_b)
                    CALL OBTAIN_ALL_TOP_FRAMES(bkg,anomaly,Nz-N,expz,eta,pez,fcont_t,t_frame)
#endif
#ifdef internal_timer
                    time2=GetTime()
                    calc_time(2)=calc_time(2)+time2-time1
#endif
#ifndef RECIEVERS_AT_CELL_BORDERS
                    CALL Calc_G_not_match(N-1,1,-1,Nz,Np,Npxy,anomaly,eta,expz,&
                        &frecv_b,fcont_t,t_frame,bkg%iwm,rho_r,lm2,WT,G_E,G_H)             
#else
                    CALL Calc_G_not_match(N,1,-1,Nz,Np,Npxy,anomaly,eta,expz,&
                        &frecv_b,fcont_t,t_frame,bkg%iwm,rho_r,lm2,WT,G_E,G_H)             
#endif   
#ifdef internal_timer
                    time1=GetTime()
                    calc_time(1)=calc_time(1)+time1-time2
#endif
                ENDIF
#ifdef internal_timer
                time2=GetTime()
                calc_time(2)=calc_time(2)+time2-time1
#endif
#ifndef RECIEVERS_AT_CELL_BORDERS
                CALL  Calc_G_match(N,Np,Npxy,in_cell,anomaly,pez(:,N),qez(:,N),Arr(rl,:),&
                    eta(rl),recv%zrecv,rho_r,bkg%iwm,lm2,WT,G_E,G_H)
#endif

#ifdef internal_timer
                time1=GetTime()
                calc_time(1)=calc_time(1)+time1-time2
#endif
            ENDIF
        END SUBROUTINE

        SUBROUTINE   Calc_G_not_match(N1,N2,dir,Nz,Np,Npxy,anomaly,eta,expz,&
                &frecv0,fcont,frame,iwm,rho_r,lm2,WT,G_E,G_H)
            INTEGER,INTENT(IN)::N1,N2,dir,Nz,Np,Npxy
            TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
            COMPLEX(REALPARM),INTENT(IN)::eta(:),expz(Nz)
            COMPLEX(REALPARM),INTENT(IN)::frecv0(2,2)
            COMPLEX(REALPARM),INTENT(IN)::fcont(2,Nz)
            COMPLEX(REALPARM),INTENT(IN)::frame(3,0:1,Nz)          
            COMPLEX (RealParm), INTENT(IN) ::rho_r,iwm
            REAL (RealParm), INTENT(IN) ::lm2
            REAL (RealParm), INTENT(IN) ::WT(Npxy,1:6)
            COMPLEX(REALPARM),INTENT(INOUT):: G_E(Npxy,REXX:REZZ,0:Np,1:Nz)
            COMPLEX(REALPARM),INTENT(INOUT):: G_H(Npxy,RHXX:RHZY,0:Np,1:Nz)
            COMPLEX(REALPARM)::Psi(0:Np)
            COMPLEX(REALPARM)::G(RC_G1:RC_G2,0:1)
            COMPLEX(REALPARM)::G11(RC_G1:RC_G2,0:Np)
            COMPLEX(REALPARM)::frecv(2,2),kappa
            INTEGER::Iz,l
            frecv=frecv0
            Psi(0:MIN(1,Np))=C_ONE
            DO Iz=N1,N2,dir

                l=anomaly%Lnumber(Iz)
                kappa=eta(l)*anomaly%dz(Iz)/C_TWO
                CALL CALC_PSIMULT(kappa,expz(Iz),Np,Psi(2:Np))

                G(RC_G1,:)=frecv(1,1)*frame(1,:,Iz)

                G(RC_G3DZ,:)=-frecv(2,2)*frame(2,:,Iz)!*rho_r

                G(RC_G2DZ,:)=frecv(2,2)*frame(3,:,Iz)!*rho_r
                G(RC_G2DZ0,:)=-frecv(1,2)*frame(2,:,Iz)!*rho_r

                G(RC_G2DZDZ,:)=frecv(1,2)*frame(3,:,Iz)*lm2!*rho_r

                G(RC_G3,:)=-frecv(1,2)*frame(2,:,Iz)/rho_r-&
                    &frecv(2,1)*frame(1,:,Iz)

                G(RC_G1DZ,:)=frecv(2,1)*frame(1,:,Iz)
                G(RC_G2,:)=frecv(1,2)*frame(3,:,Iz)/rho_r

                G11=Set_G_Local(Np,G,Psi)
                !                                PRINT*, "AAA", sqrt(lm2), G11(RC_G2DZDZ,5)
                CALL Set_G_To_Tensor(G11,iwm,Np,Npxy,WT,G_E(:,:,:,Iz),G_H(:,:,:,Iz))

                frecv(:,1)=frecv(:,1)*fcont(1,Iz)
                frecv(:,2)=frecv(:,2)*fcont(2,Iz)
            END DO
        ENDSUBROUTINE

        FUNCTION Set_G_Local(Np,G,Psi) RESULT(Gout)
            INTEGER,INTENT(IN)::Np
            COMPLEX(REALPARM),INTENT(IN)::G(RC_G1:RC_G2,0:1)          
            COMPLEX(REALPARM),INTENT(IN)::Psi(0:Np)
            COMPLEX(REALPARM)::Gout(RC_G1:RC_G2,0:Np)
            INTEGER:: Ip
            Gout(:,0:MIN(1,Np))=G(:,0:MIN(1,Np))
            DO Ip=2,Np
                Gout(:,Ip)=G(:,MOD(Ip,2))*Psi(Ip)
            ENDDO
        ENDFUNCTION

        SUBROUTINE Correct_G_Local(Np,x,rho_r,in_cell,G) 
            INTEGER,INTENT(IN)::Np
            LOGICAL,INTENT(IN)::in_cell
            REAL(REALPARM),INTENT(IN)::x         
            COMPLEX(REALPARM),INTENT(IN)::rho_r
            COMPLEX(REALPARM),INTENT(INOUT)::G(RC_G1:RC_G2,0:Np)
            INTEGER:: I
            COMPLEX(REALPARM)::s
            IF (.NOT. in_cell) THEN
                IF (x<BORDER_THRESHOLD) THEN
                    s=rho_r
                    DO I=0,Np
                        G(RC_G2DZDZ,I)=G(RC_G2DZDZ,I)+s
                        s=-s;
                    ENDDO
                ELSEIF(x>R_ONE-BORDER_THRESHOLD) THEN
                    s=rho_r
                    DO I=0,Np
                        G(RC_G2DZDZ,I)=G(RC_G2DZDZ,I)+s
                    ENDDO
                ELSE
                    RETURN
                ENDIF
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE   Set_G_To_Tensor(G11,iwm,Np,Npxy,WT,G_E,G_H)
            COMPLEX(REALPARM),INTENT(IN)::G11(RC_G1:RC_G2,0:Np),iwm          
            INTEGER,INTENT(IN)::Np,Npxy
            REAL (RealParm), INTENT(IN) ::WT(Npxy,1:6)
            COMPLEX(REALPARM),INTENT(INOUT):: G_E(Npxy,REXX:REZZ,0:Np)
            COMPLEX(REALPARM),INTENT(INOUT):: G_H(Npxy,RHXX:RHZY,0:Np)
            COMPLEX(REALPARM)::G(RC_G1:RC_G2),G12
            INTEGER:: Ip
            DO Ip=0,Np
                G=G11(:,Ip)
                !--------------------------------- G_E ----------------------------------------------!
                G12=G(RC_G1)*iwm

                G_E(:,REXX,Ip)=G_E(:,REXX,Ip)+G12*WT(:,RC_D0)&
                    &+(G(RC_G3DZ)+G12)*WT(:,RC_DXX)
                G_E(:,REXY,Ip)=G_E(:,REXY,Ip)+(G(RC_G3DZ)+G12)*WT(:,RC_DXY)

                G_E(:,REXZ,Ip)=G_E(:,REXZ,Ip)+G(RC_G2DZ)*WT(:,RC_DX)

                G_E(:,REYY,Ip)=G_E(:,REYY,Ip)+G12*WT(:,RC_D0)&
                    &+(G(RC_G3DZ)+G12)*WT(:,RC_DYY)

                G_E(:,REYZ,Ip)=G_E(:,REYZ,Ip)+G(RC_G2DZ)*WT(:,RC_DY)

                G_E(:,REZX,Ip)=G_E(:,REZX,Ip)+G(RC_G2DZ0)*WT(:,RC_DX)
                G_E(:,REZY,Ip)=G_E(:,REZY,Ip)+G(RC_G2DZ0)*WT(:,RC_DY)

                G_E(:,REZZ,Ip)=G_E(:,REZZ,Ip)+G(RC_G2DZDZ)*WT(:,RC_D0)
                !--------------------------------- G_H ----------------------------------------------!
                G_H(:,RHXX,Ip)=G_H(:,RHXX,Ip)+G(RC_G3)*WT(:,RC_DXY)
                G_H(:,RHXY,Ip)=G_H(:,RHXY,Ip)+G(RC_G3)*WT(:,RC_DYY)&
                    &-G(RC_G1DZ)*WT(:,RC_D0)
                G_H(:,RHXZ,Ip)=G_H(:,RHXZ,Ip)+G(RC_G2)*WT(:,RC_DY)

                G_H(:,RHYX,Ip)=G_H(:,RHYX,Ip)+G(RC_G1DZ)*WT(:,RC_D0)-G(RC_G3)*WT(:,RC_DXX)
                G_H(:,RHYZ,Ip)=G_H(:,RHYZ,Ip)-G(RC_G2)*WT(:,RC_DX)

                G_H(:,RHZX,Ip)=G_H(:,RHZX,Ip)-G(RC_G1)*WT(:,RC_DY)
                G_H(:,RHZY,Ip)=G_H(:,RHZY,Ip)+G(RC_G1)*WT(:,RC_DX)
                !------------------------------------------------------------------------------------!                        
            ENDDO

        ENDSUBROUTINE
        SUBROUTINE Calc_Recv_Part_Bottom(bkg,anomaly,A,p,q,eta,recv,It,f)
            TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
            TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
            COMPLEX(REALPARM),INTENT(IN)::A(bkg%Nl,bkg%Nl,2)
            COMPLEX(REALPARM),INTENT(IN)::p(bkg%Nl,2),q(bkg%Nl,2),eta(bkg%Nl)
            TYPE (RECEIVER_TYPE),INTENT(IN)::recv
            INTEGER,INTENT(IN)::It
            COMPLEX(REALPARM),INTENT(INOUT)::f(2,2)
            INTEGER::l, rl
            COMPLEX(REALPARM)::eta_r,eta_s,zs,eta_zs,w(2),s
            COMPLEX(REALPARM)::zr,eta_zr,eta_ds
            COMPLEX(REALPARM) :: d_eta_sr, d_z

            rl=recv%recv_layer
            eta_r=eta(rl)
            zr=recv%zrecv
            eta_zr=eta_r*zr

            l=anomaly%Lnumber(It)
            zs=anomaly%z(It)
            eta_s=eta(l)
            
            d_eta_sr=(bkg%k2(rl)-bkg%k2(l))/(eta_s+eta_r)
            d_z=zs-zr
            f=EXP(zr*d_eta_sr+d_z*eta_s)

            f(2,:)=-f(2,:)*eta_r
            IF (rl<bkg%Nl) THEN
                eta_zs=-eta_r*(C_TWO*bkg%depth(rl)-zr)+eta_s*zs

                d_z=zs-(C_TWO*bkg%depth(rl)-zr)
                eta_zs=zr*d_eta_sr+d_z*eta_s
                s=EXP(eta_zs)
                f(1,1)=f(1,1)+q(rl,1)*s
                f(2,1)=f(2,1)+q(rl,1)*s*eta_r

                f(1,2)=f(1,2)+q(rl,2)*s
                f(2,2)=f(2,2)+q(rl,2)*s*eta_r
            ENDIF
            f(:,1)=f(:,1)*A(l,rl,1)
            f(:,2)=f(:,2)*A(l,rl,2)
            eta_ds=C_ZERO
            IF (l>1) THEN
                eta_ds=-C_TWO*eta_s*(zs-bkg%depth(l-1))
            ELSE
                eta_ds=-C_TWO*eta_s*zs
            ENDIF
            w=EXP(eta_ds)*p(l,:)
            f(:,1)=f(:,1)*(C_ONE+w(1))
            f(:,2)=f(:,2)*(C_ONE+w(2))
        END SUBROUTINE

        SUBROUTINE Calc_Recv_Part_Top(bkg,anomaly,A,p,q,eta,recv,It,f)
            TYPE (BKG_DATA_TYPE), INTENT(IN) :: bkg
            TYPE (ANOMALY_TYPE), INTENT(IN) :: anomaly
            COMPLEX(REALPARM), INTENT(IN) :: A(bkg%Nl,bkg%Nl,2)
            COMPLEX(REALPARM), INTENT(IN) :: p(bkg%Nl,2),q(bkg%Nl,2),eta(bkg%Nl)
            TYPE (RECEIVER_TYPE), INTENT(IN) :: recv
            INTEGER,INTENT(IN)::It
            COMPLEX(REALPARM), INTENT(INOUT) :: f(2,2)
            INTEGER :: l, rl
            COMPLEX(REALPARM) :: eta_r,  eta_s, zs, eta_zs, w(2), s
            COMPLEX(REALPARM) :: zr, eta_zr, eta_dr, rc(2,2)
            COMPLEX(REALPARM) :: d_eta_rs, d_z


            rl=recv%recv_layer
            eta_r=eta(rl)
            zr=recv%zrecv
            eta_zr=eta_r*zr

            l=anomaly%Lnumber(It)
            zs=anomaly%z(It-1)
            eta_s=eta(l)
            d_eta_rs=(bkg%k2(l)-bkg%k2(rl))/(eta_r+eta_s)
            d_z=zr-zs
            f=EXP(zr*d_eta_rs+d_z*eta_s)
            
            IF (l<bkg%Nl) THEN
                d_z=zr-(C_TWO*bkg%depth(l)-zs)
                eta_zs=zr*d_eta_rs+d_z*eta_s
                s=EXP(eta_zs)
                f(:,1)=f(:,1)+q(l,1)*s
                f(:,2)=f(:,2)+q(l,2)*s
            ENDIF
            f(:,1)=f(:,1)*A(l, rl, 1)
            f(:,2)=f(:,2)*A(l, rl, 2)
            eta_dr=C_ZERO
            IF (rl>1) THEN
                eta_dr=-C_TWO*eta_r*(zr-bkg%depth(rl-1))
            ELSE
                eta_dr=-C_TWO*eta_r*zr
            ENDIF
            w=EXP(eta_dr)*p(rl,:)
            rc(1,:)=C_ONE+w
            rc(2,:)=eta_r*(C_ONE-w)
            f=f*rc
            f(:,2)=f(:,2)
        END SUBROUTINE

        FUNCTION MatchLayerContinousPart(eta,p,q,A,zs,zr,d1,d2) RESULT(R)
            COMPLEX(REALPARM),INTENT(IN)::eta,p(2),q(2),A(2)
            REAL(REALPARM),INTENT(IN)::zs(2),zr,d1,d2
            COMPLEX(REALPARM)::R(2,2,2)
            COMPLEX(REALPARM)::e1(2),e2(2)
            COMPLEX(REALPARM)::m1(2,2),m2(2,2)
            e1=-eta*(zr+zs-C_TWO*d1)
            e2=-eta*(C_TWO*d2-zr-zs)
            e1=EXP(e1)
            e2=EXP(e2)
            m1(:,1)=e1*p(1)*A(1)
            m1(:,2)=e1*p(2)*A(2)
            m2(:,1)=e2*q(1)*A(1)
            m2(:,2)=e2*q(2)*A(2)
            R(:,:,1)=m1+m2
            R(:,:,2)=-eta*(m1-m2)
        ENDFUNCTION

        FUNCTION MatchLayerDiscontinousPart(eta,pq,A,zs,zr,d) RESULT(R)
            COMPLEX(REALPARM),INTENT(IN)::eta,pq(2),A(2)
            REAL(REALPARM),INTENT(IN)::zs(2),zr,d
            COMPLEX(REALPARM)::R(3,2,2)
            COMPLEX(REALPARM)::e1(2),e2(2)
            COMPLEX(REALPARM)::m1,m2
            e1=-eta*ABS(zr-zs)
            e2=-eta*(C_TWO*d-ABS(zr-zs))
            e1=EXP(e1)
            e2=EXP(e2)
            R=C_ZERO
            m1=C_TWO-(e1(1)+e1(2))
            m2=C_TWO-(e2(1)+e2(2))
            R(1,1,:)=(m1-pq*m2)*A/eta

            m1=(-(e1(1)+e1(2)))
            m2=(-(e2(1)+e2(2)))
            R(3,1,:)=(m1-pq*m2)*A*eta

            m1=e1(2)-e1(1)
            m2=e2(2)-e2(1)
            R(2,1,:)=(m1-pq*m2)*A

            R(1,2,:)=R(1,1,:)
            R(2,2,:)=-R(2,1,:)

        ENDFUNCTION
    END MODULE 
