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

MODULE HANKEL_IMAGE_A2A_MODULE 
    USE CONST_MODULE
    USE DATA_TYPES_MODULE
    USE APQ_Module
    USE LEGENDRE_VERTICAL_MODULE
    USE INTEGRAL_CODES_UTILITIES
    USE Timer_Module 
    IMPLICIT NONE   
    PRIVATE


    PUBLIC::  CALC_DOUBLE_INTEGRALS_ALONG_Z


CONTAINS



    SUBROUTINE CALC_DOUBLE_INTEGRALS_ALONG_Z(anomaly,bkg,Np,Npxy,lms,WT,G,calc_time, Nsr)
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
        INTEGER,INTENT(IN)::Np,Npxy
        REAL (RealParm), INTENT(IN) ::lms
        REAL (RealParm), INTENT(IN) ::WT(Npxy,1:6)
        REAL(REALPARM),INTENT(INOUT)::calc_time(2)
        COMPLEX(REALPARM),INTENT(INOUT):: G(Npxy,0:Np,0:Np,EXX:EZZ,1:anomaly%Nz,1:anomaly%Nz)
        INTEGER, INTENT(IN), OPTIONAL :: Nsr(2,2)


        COMPLEX(REALPARM)::p(bkg%Nl,2),q(bkg%Nl,2),eta(bkg%Nl),Arr(bkg%Nl,2)
        COMPLEX(REALPARM)::expz(anomaly%Nz)

        COMPLEX(REALPARM)::fcont_t(2,anomaly%Nz),pez(2,anomaly%Nz)
        COMPLEX(REALPARM)::fcont_b(anomaly%Nz),qez(2,anomaly%Nz)
        COMPLEX(REALPARM)::fcont_b2(anomaly%Nz),b_frame2(0:1,anomaly%Nz)

        COMPLEX(REALPARM)::t_frame(3,0:1,anomaly%Nz),b_frame(0:1,anomaly%Nz)
        COMPLEX(REALPARM)::Psi(0:Np,anomaly%Nz)

        COMPLEX(REALPARM)::Ft(0:1,3,anomaly%Nz),Fb(0:1,anomaly%Nz)
        COMPLEX(REALPARM)::GII(0:Np,0:Np,4,anomaly%Nz)

        COMPLEX(REALPARM),DIMENSION(0:Np,0:Np) ::f1wdxx,f1wdyy,f1wdxy
        COMPLEX(REALPARM),DIMENSION(0:Np,0:Np) ::f2wdx,f2wdy,f2wdzz
        COMPLEX(REALPARM),DIMENSION(0:Np,0:Np) ::f3wdxx,f3wdyy,f3wdxy
        COMPLEX(REALPARM),DIMENSION(0:Np,0:Np) ::f1wd0

        COMPLEX(REALPARM)::e,kappa
        REAL(KIND = RealParm) ::lm2,time1,time2
        INTEGER:: Iz,l,Ipp, Nsrc(2), Nrecv(2)
        INTEGER :: J_runs, N_runs, I
#ifdef internal_timer
        time1=GetTime()
#endif
        Nsrc(1)=1
        Nsrc(2)=anomaly%Nz

        Nrecv(1)=1
        Nrecv(2)=anomaly%Nz
        N_runs=1
        IF (PRESENT(Nsr)) THEN
            Nsrc=Nsr(:,1)
            Nrecv=Nsr(:,2)
            N_runs=2
        ENDIF
        CALL Calc_APQ(bkg,lms,Arr,p,q,eta)

        DO Iz=1,anomaly%Nz
            l=anomaly%Lnumber(Iz)
            e=EXP(-eta(l)*anomaly%dz(Iz))
            kappa=eta(l)*anomaly%dz(Iz)/C_TWO
            Psi(0:MIN(Np,2),Iz)=C_ONE
            !CALL CALC_PSIMULT(kappa,e,Np, Psi(2:Np,Iz))
             CALL CALCULATE_PSI(Np, kappa, e, Psi(2:Np, Iz))
            expz(Iz)=e
        ENDDO
        lm2=lms*lms
        CALL Calc_pexpz(bkg,anomaly,expz,eta,p,pez)
        CALL OBTAIN_TOP_FRAMES_FOR_IE_KERNEL(bkg,anomaly,expz,eta,pez,fcont_t,t_frame)
        CALL Calc_qexpz(bkg,anomaly,expz,eta,q,qez)
        CALL OBTAIN_BOTTOM_FRAMES_FOR_IE_KERNEL(bkg,anomaly,expz,eta,qez,fcont_b,b_frame)
        CALL OBTAIN_FIELDS_AT_SOURCE_DOMAIN(bkg,anomaly,expz,pez,qez,eta,Arr,Np,Psi,lm2,Ft,Fb,GII)

        DO Iz=1, anomaly%Nz
            DO I=4, Np
                Psi(I, Iz)=Psi(I-2, Iz)*Psi(I, Iz)
            ENDDO
        ENDDO
       

#ifdef internal_timer
        time2=GetTime()
        calc_time(1)=calc_time(1)+time2-time1
#endif
        DO J_runs=1, N_runs
            DO Iz=Nsrc(1), Nsrc(2)
#ifdef internal_timer
                time1=GetTime()
#endif
                l=anomaly%Lnumber(Iz)
                DO Ipp=1,Npxy
                    f1wd0(:,:)=GII(:,:,1,Iz)*WT(Ipp,IE_D0)*bkg%iwm
                    f1wdxx(:,:)=GII(:,:,1,Iz)*WT(Ipp,IE_DXX)*lm2
                    f1wdyy(:,:)=GII(:,:,1,Iz)*WT(Ipp,IE_DYY)*lm2
                    f1wdxy(:,:)=GII(:,:,1,Iz)*WT(Ipp,IE_DXY)*lm2

                    f2wdx(:,:)=GII(:,:,2,Iz)*WT(Ipp,IE_DX)
                    f2wdy(:,:)=GII(:,:,2,Iz)*WT(Ipp,IE_DY)
                    f2wdzz(:,:)=(GII(:,:,3,Iz))*WT(Ipp,IE_D0)

                    f3wdxx(:,:)=GII(:,:,4,Iz)*WT(Ipp,IE_DXX)
                    f3wdyy(:,:)=GII(:,:,4,Iz)*WT(Ipp,IE_DYY)
                    f3wdxy(:,:)=GII(:,:,4,Iz)*WT(Ipp,IE_DXY)

                    G(Ipp,:,:,EXX,Iz,Iz)=G(Ipp,:,:,EXX,Iz,Iz)+f1wd0+(f1wdxx+f3wdxx)/bkg%csigma(l)
                    G(Ipp,:,:,EXY,Iz,Iz)=G(Ipp,:,:,EXY,Iz,Iz)+(f1wdxy+f3wdxy)/bkg%csigma(l)
                    G(Ipp,:,:,EXZ,Iz,Iz)=G(Ipp,:,:,EXZ,Iz,Iz)+f2wdx/bkg%csigma(l)
                    G(Ipp,:,:,EYY,Iz,Iz)=G(Ipp,:,:,EYY,Iz,Iz)+f1wd0+(f1wdyy+f3wdyy)/bkg%csigma(l)
                    G(Ipp,:,:,EYZ,Iz,Iz)=G(Ipp,:,:,EYZ,Iz,Iz)+f2wdy/bkg%csigma(l)
                    G(Ipp,:,:,EZZ,Iz,Iz)=G(Ipp,:,:,EZZ,Iz,Iz)+f2wdzz
                ENDDO

#ifdef internal_timer
                time2=GetTime()
                calc_time(1)=calc_time(1)+time2-time1
                time1=GetTime()
#endif
                IF (Iz>Nrecv(1)) THEN 
                    IF (Np==0) THEN
                        CALL GoByShellsU_ZeroOrder(Iz, Nrecv, anomaly%Nz,Np,Npxy,Psi,lm2,Ft(:,:,Iz),&
                            &fcont_t,t_frame,WT,bkg%iwm,G(:,:,:,:,:,Iz))
                    ELSE
                        CALL GoByShellsU(Iz, Nrecv,  anomaly%Nz,Np,Npxy,Psi,lm2,Ft(:,:,Iz),&
                            &fcont_t,t_frame,WT,bkg%iwm,G(:,:,:,:,:,Iz))
                    ENDIF
                ENDIF

                IF (Iz<Nrecv(2)) THEN
                    IF (Np==0) THEN
                        CALL GoByShellsL_ZeroOrder(Iz, Nrecv, anomaly%Nz,Np,Npxy,Psi,Fb(:,Iz),&
                            &fcont_b,b_frame,WT,G(:,:,:,:,:,Iz))
                    ELSE
                        CALL GoByShellsL(Iz, Nrecv, anomaly%Nz,Np,Npxy,Psi,Fb(:,Iz),&
                            &fcont_b,b_frame,WT,G(:,:,:,:,:,Iz))
                    ENDIF
                ENDIF
#ifdef internal_timer
                time2=GetTime() 
                calc_time(2)=calc_time(2)+time2-time1
#endif

            END DO
            IF (PRESENT(Nsr)) THEN
                Nsrc=Nsr(:,2)
                Nrecv=Nsr(:,1)
            ENDIF

        ENDDO
    END SUBROUTINE


    SUBROUTINE GoByShellsU_ZeroOrder(Izs, Nrecv, Nz, Np, Npxy, Psi, lms2, f_base,f_cont,frame,WT,iwm,G)
        INTEGER,INTENT(IN) :: Izs,  Nz, Np, Npxy
        INTEGER, INTENT(IN) :: Nrecv(2)
        REAL (REALPARM), INTENT(IN) ::lms2
        COMPLEX(REALPARM), INTENT(IN)::f_base(0:1,3)
        COMPLEX(REALPARM), INTENT(IN) ::f_cont(2,1:Nz),frame(3,0:1,Nz)
        COMPLEX(REALPARM), INTENT(IN)::Psi(0:Np,1:Nz)
        REAL(REALPARM),INTENT(IN)::WT(Npxy,6)
        COMPLEX(REALPARM),INTENT(IN)::iwm
        COMPLEX(REALPARM),INTENT(INOUT)::G(Npxy,0:Np,0:Np,EXX:EZZ,Nz)
        COMPLEX(REALPARM),DIMENSION(Npxy) :: f1wdxx,f1wdyy,f1wdxy, f1wd0
        COMPLEX(REALPARM),DIMENSION(Npxy) :: f2wdx,f2wdy,f2wdzz
        COMPLEX(REALPARM),DIMENSION(Npxy) :: f3wdxx,f3wdyy,f3wdxy

        COMPLEX(REALPARM)::GG(EXX:EZZ),GG1,GXZ,GXZ1,GYZ,GYZ1


        INTEGER::Izr
        INTEGER::N1,Ins,Ins1,Inr,Inr1,Ic,Ipp
        f1wdxx=f_base(0,1)*(WT(:,IE_DXX)+WT(:,IE_D0))*iwm
        f1wdyy=f_base(0,1)*(WT(:,IE_DYY)+WT(:,IE_D0))*iwm
        f1wdxy=f_base(0,1)*WT(:,IE_DXY)*iwm

        f2wdx=f_base(0,2)*WT(:,IE_DX)
        f2wdy=f_base(0,2)*WT(:,IE_DY)
        f2wdzz=f_base(0,2)*WT(:,IE_D0)*lms2

        f3wdxx=f_base(0,3)*WT(:,IE_DXX)
        f3wdyy=f_base(0,3)*WT(:,IE_DYY)
        f3wdxy=f_base(0,3)*WT(:,IE_DXY)

        DO Izr=Izs-1, Nrecv(1),-1
            GG=C_ZERO
            Inr=0   
            Ins=0
            Ins1=0
            Inr1=0

            G(:,Inr1,Ins1,EXX,Izr)=G(:,Inr1,Ins1,EXX,Izr)+f1wdxx*frame(1,Inr,Izr)+f3wdxx*frame(2,Inr,Izr)
            G(:,Inr1,Ins1,EXY,Izr)=G(:,Inr1,Ins1,EXY,Izr)+f3wdxy*frame(2,Inr,Izr)+f1wdxy*frame(1,Inr,Izr)
            G(:,Inr1,Ins1,EXZ,Izr)=G(:,Inr1,Ins1,EXZ,Izr)+f2wdx*frame(2,Inr,Izr)
            G(:,Inr1,Ins1,EYY,Izr)=G(:,Inr1,Ins1,EYY,Izr)+f1wdyy*frame(1,Inr,Izr)+f3wdyy*frame(2,Inr,Izr)
            G(:,Inr1,Ins1,EYZ,Izr)=G(:,Inr1,Ins1,EYZ,Izr)+f2wdy*frame(2,Inr,Izr)
            G(:,Inr1,Ins1,EZZ,Izr)=G(:,Inr1,Ins1,EZZ,Izr)+f2wdzz*frame(3,Inr,Izr)

            !                          PRINT "(5ES20.10E4)",SQRT(lms2),f_base(0,1),f_base(0,3)


            f1wdxx=f1wdxx*f_cont(1,Izr)
            f1wdyy=f1wdyy*f_cont(1,Izr)
            f1wdxy=f1wdxy*f_cont(1,Izr)

            f2wdx=f2wdx*f_cont(2,Izr)
            f2wdy=f2wdy*f_cont(2,Izr)
            f2wdzz=f2wdzz*f_cont(2,Izr)

            f3wdxx=f3wdxx*f_cont(2,Izr)
            f3wdyy=f3wdyy*f_cont(2,Izr)
            f3wdxy=f3wdxy*f_cont(2,Izr)

        END DO
    END SUBROUTINE

    SUBROUTINE GoByShellsU(Izs, Nrecv, Nz,Np,Npxy,Psi,lms2,f_base,f_cont,frame,WT,iwm,G)
        INTEGER,INTENT(IN) ::Izs,  Nrecv(2)
        INTEGER,INTENT(IN) :: Nz, Np, Npxy
        REAL (REALPARM), INTENT(IN) ::lms2
        COMPLEX(REALPARM), INTENT(IN)::f_base(0:1,3)
        COMPLEX(REALPARM), INTENT(IN) ::f_cont(2,1:Nz),frame(3,0:1,Nz)
        COMPLEX(REALPARM), INTENT(IN)::Psi(0:Np,1:Nz)
        REAL(REALPARM),INTENT(IN)::WT(Npxy,6)
        COMPLEX(REALPARM),INTENT(IN)::iwm
        COMPLEX(REALPARM),INTENT(INOUT)::G(Npxy,0:Np,0:Np,EXX:EZZ,Nz)
        COMPLEX(REALPARM),DIMENSION(Npxy,0:1) ::f1wdxx,f1wdyy,f1wdxy, f1wd0
        COMPLEX(REALPARM),DIMENSION(Npxy,0:1) ::f2wdx,f2wdy,f2wdzz
        COMPLEX(REALPARM),DIMENSION(Npxy,0:1) ::f3wdxx,f3wdyy,f3wdxy

        COMPLEX(REALPARM),DIMENSION(Npxy,EXX:EZZ)::GG,GG1,GG2
        COMPLEX(REALPARM)::FF(3,0:1)

        INTEGER::Izr
        INTEGER::N1,Ins,Ins1,Inr,Inr1,Ic,Ipp
        N1=1

        DO Ipp=0,1
            f1wdxx(:,Ipp)=f_base(Ipp,1)*(WT(:,IE_DXX)+WT(:,IE_D0))*iwm
            f1wdyy(:,Ipp)=f_base(Ipp,1)*(WT(:,IE_DYY)+WT(:,IE_D0))*iwm
            f1wdxy(:,Ipp)=f_base(Ipp,1)*WT(:,IE_DXY)*iwm

            f2wdx(:,Ipp)=f_base(Ipp,2)*WT(:,IE_DX)
            f2wdy(:,Ipp)=f_base(Ipp,2)*WT(:,IE_DY)
            f2wdzz(:,Ipp)=f_base(Ipp,2)*WT(:,IE_D0)*lms2

            f3wdxx(:,Ipp)=f_base(Ipp,3)*WT(:,IE_DXX)
            f3wdyy(:,Ipp)=f_base(Ipp,3)*WT(:,IE_DYY)
            f3wdxy(:,Ipp)=f_base(Ipp,3)*WT(:,IE_DXY)
        ENDDO

        DO Izr=Izs-1, Nrecv(1),-1
            GG=C_ZERO
            FF=frame(:,:,Izr)
            DO Ins=0,N1
                DO Inr=0,N1
                    GG(:,EXX)=f1wdxx(:,Ins)*FF(1,Inr)+f3wdxx(:,Ins)*FF(2,Inr)
                    GG(:,EXY)=f3wdxy(:,Ins)*FF(2,Inr)+f1wdxy(:,Ins)*FF(1,Inr)
                    GG(:,EXZ)=f2wdx(:,Ins)*FF(2,Inr)
                    GG(:,EYY)=f1wdyy(:,Ins)*FF(1,Inr)+f3wdyy(:,Ins)*FF(2,Inr)
                    GG(:,EYZ)=f2wdy(:,Ins)*FF(2,Inr)
                    GG(:,EZZ)=f2wdzz(:,Ins)*FF(3,Inr)

                    Ins1=Ins
                    Inr1=Inr
                    DO Ic=EXX,EZZ
                        G(:,Inr1,Ins1,Ic,Izr)=G(:,Inr1,Ins1,Ic,Izr)+GG(:,Ic)
                    ENDDO
                    DO Inr1=Inr+2,Np,2
                        GG1=GG*Psi(Inr1,Izr)
                        DO Ic=EXX,EZZ
                            G(:,Inr1,Ins1,Ic,Izr)=G(:,Inr1,Ins1,Ic,Izr)+GG1(:,Ic)
                        ENDDO
                    ENDDO
                    DO Ins1=Ins+2,Np,2
                        GG1=GG*Psi(Ins1,Izs)
                        Inr1=Inr
                        DO Ic=EXX,EZZ
                            G(:,Inr1,Ins1,Ic,Izr)=G(:,Inr1,Ins1,Ic,Izr)+GG1(:,Ic)
                        ENDDO
                        DO Inr1=Inr+2,Np,2
                            GG2=GG1*Psi(Inr1,Izr)
                            DO Ic=EXX,EZZ
                                G(:,Inr1,Ins1,Ic,Izr)=G(:,Inr1,Ins1,Ic,Izr)+GG2(:,Ic)
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO


            f1wdxx=f1wdxx*f_cont(1,Izr)
            f1wdyy=f1wdyy*f_cont(1,Izr)
            f1wdxy=f1wdxy*f_cont(1,Izr)

            f2wdx=f2wdx*f_cont(2,Izr)
            f2wdy=f2wdy*f_cont(2,Izr)
            f2wdzz=f2wdzz*f_cont(2,Izr)

            f3wdxx=f3wdxx*f_cont(2,Izr)
            f3wdyy=f3wdyy*f_cont(2,Izr)
            f3wdxy=f3wdxy*f_cont(2,Izr)

        END DO
    END SUBROUTINE
    SUBROUTINE GoByShellsL_ZeroOrder(Izs, Nrecv,  Nz,Np,Npxy,Psi,f_base,f_cont,frame,WT,G)
        INTEGER,INTENT(IN) ::Izs,Nz,Np,Npxy
        INTEGER,INTENT(IN) :: Nrecv(2)
        COMPLEX(REALPARM), INTENT(IN)::Psi(0:Np,1:Nz)
        COMPLEX(REALPARM), INTENT(IN)::f_base(0:1)
        COMPLEX(REALPARM), INTENT(IN) ::f_cont(1:Nz),frame(0:1,1:Nz)
        REAL(REALPARM),INTENT(IN)::WT(Npxy,6)
        COMPLEX(REALPARM),INTENT(INOUT)::G(Npxy,0:Np,0:Np,EXX:EZZ,Nz)
        COMPLEX(REALPARM) ::f2wdx(Npxy),f2wdy(Npxy)
        COMPLEX(REALPARM) ::GG,GG1
        INTEGER::Izr
        INTEGER::N1,Ins,Ins1,Inr,Inr1
        N1=0

        f2wdx=f_base(0)*WT(:,IE_DX)
        f2wdy=f_base(0)*WT(:,IE_DY)


        DO Izr=Izs+1, Nrecv(2)
            Ins=0
            Inr=0
            Ins1=0
            Inr1=0
            G(:,Inr1,Ins1,EXZ,Izr)=G(:,Inr1,Ins1,EXZ,Izr)+f2wdx*frame(Inr,Izr)
            G(:,Inr1,Ins1,EYZ,Izr)=G(:,Inr1,Ins1,EYZ,Izr)+f2wdy*frame(Inr,Izr)
            f2wdx=f2wdx*f_cont(Izr)
            f2wdy=f2wdy*f_cont(Izr)

        END DO
    END SUBROUTINE

    SUBROUTINE GoByShellsL(Izs, Nrecv, Nz,Np,Npxy,Psi,f_base,f_cont,frame,WT,G)
        INTEGER,INTENT(IN) ::Izs,Nz,Np,Npxy
        INTEGER,INTENT(IN) :: Nrecv(2)
        COMPLEX(REALPARM), INTENT(IN)::Psi(0:Np,1:Nz)
        COMPLEX(REALPARM), INTENT(IN)::f_base(0:1)
        COMPLEX(REALPARM), INTENT(IN) ::f_cont(1:Nz),frame(0:1,1:Nz)
        REAL(REALPARM),INTENT(IN)::WT(Npxy,6)
        COMPLEX(REALPARM),INTENT(INOUT)::G(Npxy,0:Np,0:Np,EXX:EZZ,Nz)
        COMPLEX(REALPARM) ::f2wdx(Npxy,0:1),f2wdy(Npxy,0:1)
        COMPLEX(REALPARM) ::GG(Npxy,2),GG1(Npxy,2),GG2(Npxy,2)
        INTEGER::Izr
        INTEGER::N1,Ins,Ins1,Inr,Inr1,Ipp
        N1=1

        f2wdx(:,0)=f_base(0)*WT(:,IE_DX)
        f2wdx(:,1)=f_base(1)*WT(:,IE_DX)

        f2wdy(:,0)=f_base(0)*WT(:,IE_DY)
        f2wdy(:,1)=f_base(1)*WT(:,IE_DY)


        DO Izr=Izs+1, Nrecv(2)
            DO Ins=0,N1
                DO Inr=0,N1
                    GG(:,1)=f2wdx(:,Ins)*frame(Inr,Izr)
                    GG(:,2)=f2wdy(:,Ins)*frame(Inr,Izr)

                    Ins1=Ins
                    GG1=GG
                    Inr1=Inr
                    G(:,Inr1,Ins1,EXZ,Izr)=G(:,Inr1,Ins1,EXZ,Izr)+GG1(:,1)
                    G(:,Inr1,Ins1,EYZ,Izr)=G(:,Inr1,Ins1,EYZ,Izr)+GG1(:,2)

                    DO Inr1=Inr+2,Np,2
                        GG1=GG*Psi(Inr1,Izr)
                        G(:,Inr1,Ins1,EXZ,Izr)=G(:,Inr1,Ins1,EXZ,Izr)+GG1(:,1)
                        G(:,Inr1,Ins1,EYZ,Izr)=G(:,Inr1,Ins1,EYZ,Izr)+GG1(:,2)
                    ENDDO
                    DO Ins1=Ins+2,Np,2
                        GG1=GG*Psi(Ins1,Izs)
                        Inr1=Inr
                        G(:,Inr1,Ins1,EXZ,Izr)=G(:,Inr1,Ins1,EXZ,Izr)+GG1(:,1)
                        G(:,Inr1,Ins1,EYZ,Izr)=G(:,Inr1,Ins1,EYZ,Izr)+GG1(:,2)
                        DO Inr1=Inr+2,Np,2
                            GG2=GG1*Psi(Inr1,Izr)
                            G(:,Inr1,Ins1,EXZ,Izr)=G(:,Inr1,Ins1,EXZ,Izr)+GG2(:,1)
                            G(:,Inr1,Ins1,EYZ,Izr)=G(:,Inr1,Ins1,EYZ,Izr)+GG2(:,2)
                        ENDDO
                    ENDDO

                ENDDO
            ENDDO


            f2wdx=f2wdx*f_cont(Izr)
            f2wdy=f2wdy*f_cont(Izr)

        END DO
    END SUBROUTINE





END MODULE 
