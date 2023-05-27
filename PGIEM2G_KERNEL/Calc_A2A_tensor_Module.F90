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

MODULE CALC_A2A_TENSOR_MODULE
    USE CONST_MODULE
    USE FFTW3
    USE MPI_MODULE

    USE Timer_Module
    USE PGIEM2G_CHECK_MEMORY 
    USE DATA_TYPES_MODULE
    USE POLYNOMIAL_UTILITIES_MODULE
    USE HANKEL_IMAGE_A2A_MODULE 
    USE OPERATORS_MODULE
    USE INTEGRAL_CODES_UTILITIES
    USE VOLUME_HANKEL_TRANSFORMS_ZERO_ORDER, ONLY: PWC_INIT=>VBTransformInit,&
            PWC_HANKEL_WEIGHTS=>VBTransformWeightsAllDoubleInt
    USE VOLUME_HANKEL_TRANSFORMS_POLYNOMIAL, ONLY: HOP_INIT=>VHTransformInit,&
            HOP_HANKEL_WEIGHTS=>VBTransformWeightsAllDoubleInt,Nfirst,Nlast

    USE PGIEM2G_LOGGER_MODULE
    IMPLICIT NONE
    PRIVATE
    REAL(REALPARM)::lms(Nfirst:Nlast)
    REAL(REALPARM),PARAMETER::Wt_Threshold=1d-12
    !   TYPE(LOCAL_OMP_FFT_DATA),POINTER::LFFT
    PUBLIC::CalcIntegralGreenTensor
    PUBLIC :: CALC_SRC_TO_ANOMALY_TENSOR
CONTAINS
    SUBROUTINE CalcIntegralGreenTensor(ie_op)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        TYPE (BKG_DATA_TYPE)::bkg
        TYPE (ANOMALY_TYPE)::anomaly
        TYPE (POL_ORDER_TYPE)::P

        COMPLEX(REALPARM),POINTER::G_symmP(:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::G_asymP(:,:,:,:,:,:,:)

        INTEGER(MPI_CTL_KIND)::IERROR
        INTEGER::Ix,Iy,ly,Ic
        INTEGER::Nx,Ny,Ny_loc,Ny_offset,Nd,Nx2
        REAL(REALPARM)::dx,dy,rmin
        INTEGER::xfirst
        REAL(8)::time(4),time_all!,Wt_Threshold
        REAL(8)::time_max(4),time_min(4)
        REAL(8)::time1,time2,time3,time4
        PROCEDURE(PRINT_KERNEL_CALC_TIME),POINTER::DETAILED_INFO
        REAL(REALPARM)::r_scale,fr_scale
        time_all=GetTime()
        CALL PRINT_BORDER
        CALL LOGGER('Start IE kernel calculation')
        bkg=ie_op%col%bkg
        anomaly=GET_ANOMALY(ie_op)
        P=CREATE_POL_DATA(ie_op%col%Px,ie_op%col%Py,ie_op%col%Pz)
        time=0d0
        Nx=ie_op%Nx 
        Nx2=Nx/2
        Ny=ie_op%Ny 
        Ny_loc=ie_op%Ny_loc 
        Ny_offset=ie_op%Ny_offset
        Nd=ie_op%col%Nd


        G_symmP=>ie_op%G_symmP
        G_asymP=>ie_op%G_asymP

        G_asymP=C_ZERO
        G_symmP=C_ZERO


        dx=anomaly%dx
        dy=anomaly%dy
        CALL    PreparePreconditioner(ie_op,bkg,anomaly)
        rmin=SQRT(dx*dx+dy*dy)/2

#ifdef USE_OLD_LATERAL_PWC
        IF (P%Nx>0 .OR. P%Ny > 0) THEN
#endif
            CALL HOP_INIT(rmin,P%Nx,P%Ny,Nfirst,Nlast,lms,r_scale)
#ifdef USE_OLD_LATERAL_PWC
        ELSE
            CALL PWC_INIT(rmin, lms)
            r_scale=R_ONE
        ENDIF
#endif
        CALL NORMALIZE_MODEL(r_scale,anomaly,bkg)
        IF (Ny_offset<Ny) THEN
            xfirst=0
        ELSE
            xfirst=Nx2
        ENDIF

        !$OMP PARALLEL PRIVATE(Ix,Iy,ly),  DEFAULT(SHARED)&
        !$OMP &FIRSTPRIVATE(time)
#ifdef internal_timer
        !$OMP DO SCHEDULE(GUIDED)&
        !$OMP& REDUCTION (MAX:time1,time2,time3,time4)
#else
        !$OMP DO SCHEDULE(GUIDED)
#endif
        DO Ix=0,Nx2-1
            DO Iy=Ny_offset,Ny_offset+Ny_loc-1
                ly=MODULO(Iy,Ny)
                CALL CalcIntegralGreenTensor3dElementGeneral(Ix+xfirst,ly,anomaly,&
                    &bkg,P,ie_op%col%Nd,r_scale,&
                    &G_symmP(:,:,:,:,Iy,Ix),G_asymP(:,:,:,:,:,Iy,Ix),time)
                !                                        PRINT*, ie_op%mpi%me,Ix+xfirst,ly,G_symmP(1,0,0,S_EXX,Iy,Ix)
            ENDDO
        ENDDO
        !$OMP ENDDO
#ifdef internal_timer
        time1=time(1)
        time2=time(2)
        time3=time(3)
        time4=time(4)
        !$OMP END PARALLEL
        time(1)=time1
        time(2)=time2
        time(3)=time3
        time(4)=time4
#else
        !$OMP END PARALLEL
#endif
#ifndef NO_TIMER
        DETAILED_INFO=>PRINT_A2A_KERNEL_TIME
        CALL GATHER_TIMERS(ie_op%mpi,'IE kernel has been computed!',&
        &time_all,time,ie_op%counter,&
            &DETAILED_INFO)
#endif
        CALL DELETE_ANOMALY(anomaly)
#ifdef check_for_nans
        IF ( ANY(ISNAN(REAL(G_symmP))) .OR. ANY(ISNAN(AIMAG(G_symmP))) .OR. &
                & ANY( ISNAN(REAL(G_asymP))) .OR. ANY(ISNAN(AIMAG(G_asymP))))  THEN
                PRINT*, "THERE ARE NANS in A2A TENSOR !!!"
                STOP 42
        ENDIF
#endif
    END SUBROUTINE
    !---------------------------------------------------------------------------------------------------------------------------------------------!

    SUBROUTINE CALC_SRC_TO_ANOMALY_TENSOR(src, ie_op) !source is strictly outside anomaly
        TYPE (ANOMALY_TYPE), INTENT(IN):: src
        TYPE(Operator_A2A),  INTENT(INOUT)::ie_op
        TYPE (BKG_DATA_TYPE)::bkg
        TYPE (ANOMALY_TYPE)::anomaly
        TYPE (POL_ORDER_TYPE)::P

        COMPLEX(REALPARM),POINTER::G_symmP(:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::G_asymP(:,:,:,:,:,:,:)

        INTEGER(MPI_CTL_KIND)::IERROR
        INTEGER::Ix,Iy,ly,Ic
        INTEGER::Nx,Ny,Ny_loc,Ny_offset,Nd,Nx2
        REAL(REALPARM)::dx,dy,rmin
        INTEGER::xfirst
        REAL(8)::time(4),time_all!,Wt_Threshold
        REAL(8)::time_max(4),time_min(4)
        REAL(8)::time1,time2,time3,time4
        PROCEDURE(PRINT_KERNEL_CALC_TIME),POINTER::DETAILED_INFO
        REAL(REALPARM)::r_scale,fr_scale
        INTEGER :: Nsrc(2), Nrecv(2)
        time_all=GetTime()
        CALL PRINT_BORDER
        CALL LOGGER('Start S2A kernel calculation')
        bkg=ie_op%col%bkg
        anomaly=GET_ANOMALY(ie_op)
        CALL ADD_VERTICAL_DOMAIN_TO_ANOMALY(src, anomaly, Nsrc, Nrecv)
        CALL SET_BKG_LAYERS(bkg, anomaly)

        P=CREATE_POL_DATA(ie_op%col%Px,ie_op%col%Py,ie_op%col%Pz)
        time=0d0
        Nx=ie_op%Nx 
        Nx2=Nx/2
        Ny=ie_op%Ny 
        Ny_loc=ie_op%Ny_loc 
        Ny_offset=ie_op%Ny_offset
        Nd=ie_op%col%Nd


        G_symmP=>ie_op%G_symmP
        G_asymP=>ie_op%G_asymP

        G_asymP=C_ZERO
        G_symmP=C_ZERO


        dx=anomaly%dx
        dy=anomaly%dy
        rmin=SQRT(dx*dx+dy*dy)/2
#ifdef USE_OLD_LATERAL_PWC
        IF (P%Nx>0 .OR. P%Ny > 0) THEN
#endif
            CALL HOP_INIT(rmin,P%Nx,P%Ny,Nfirst,Nlast,lms,r_scale)
#ifdef USE_OLD_LATERAL_PWC
        ELSE
            CALL PWC_INIT(rmin, lms)
            r_scale=R_ONE
        ENDIF
#endif
        CALL NORMALIZE_MODEL(r_scale,anomaly,bkg)
        IF (Ny_offset<Ny) THEN
            xfirst=0
        ELSE
            xfirst=Nx2
        ENDIF

        !$OMP PARALLEL PRIVATE(Ix,Iy,ly),  DEFAULT(SHARED)&
        !$OMP &FIRSTPRIVATE(time)
#ifdef internal_timer
        !$OMP DO SCHEDULE(GUIDED)&
        !$OMP& REDUCTION (MAX:time1,time2,time3,time4)
#else
        !$OMP DO SCHEDULE(GUIDED)
#endif
        DO Ix=0,Nx2-1
            DO Iy=Ny_offset,Ny_offset+Ny_loc-1
                ly=MODULO(Iy,Ny)
                CALL CALC_SRC_TO_ANOMALY_MATRIX_COEFF(Ix+xfirst,ly,anomaly,&
                    &bkg,P, Nrecv, Nsrc, r_scale,&
                    &G_symmP(:,:,:,:,Iy,Ix),G_asymP(:,:,:,:,:,Iy,Ix),time)
!                 PRINT*, ie_op%mpi%me,Ix+xfirst,ly,G_symmP(1,0, 0,S_EXX,Iy,Ix)
            ENDDO
        ENDDO
        !$OMP ENDDO
#ifdef internal_timer
        time1=time(1)
        time2=time(2)
        time3=time(3)
        time4=time(4)
        !$OMP END PARALLEL
        time(1)=time1
        time(2)=time2
        time(3)=time3
        time(4)=time4
#else
        !$OMP END PARALLEL
#endif
#ifndef NO_TIMER
        DETAILED_INFO=>PRINT_A2A_KERNEL_TIME
        CALL GATHER_TIMERS(ie_op%mpi,'IE kernel has been computed!',&
        &time_all,time,ie_op%counter,&
            &DETAILED_INFO)
#endif
        CALL DELETE_ANOMALY(anomaly)
#ifdef check_for_nans
        IF ( ANY(ISNAN(REAL(G_symmP))) .OR. ANY(ISNAN(AIMAG(G_symmP))) .OR. &
                & ANY( ISNAN(REAL(G_asymP))) .OR. ANY(ISNAN(AIMAG(G_asymP))))  THEN
                PRINT*, "THERE ARE NANS in S2A TENSOR !!!"
                STOP 42
        ENDIF
#endif
    END SUBROUTINE

    SUBROUTINE CalcIntegralGreenTensor3dElementGeneral(lx,ly,anomaly,bkg,P,Nd,r_scale,G_symm,G_asym,calc_time)
        INTEGER, INTENT(IN)::lx,ly
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
        TYPE (POL_ORDER_TYPE),INTENT(IN)::P
        INTEGER,INTENT(IN)::Nd
        REAL(REALPARM),INTENT(IN)::r_scale
        COMPLEX(REALPARM),INTENT(INOUT)::G_symm(Nd*(Nd+1)/2,0:P%Lx-1,0:P%Ly-1,S_EXX:S_EZZ)
        COMPLEX(REALPARM),INTENT(INOUT)::G_asym(Nd,Nd,0:P%Lx-1,0:P%Ly-1,A_EXZ:A_EYZ)
        REAL(REALPARM),INTENT(INOUT)::calc_time(4)
        COMPLEX(REALPARM)::G1(P%Lxy,0:P%Nz,0:P%Nz,EXX:EZZ,anomaly%Nz,anomaly%Nz)
        REAL(REALPARM2):: W(P%Lxy,1:6),dx,dy
        REAL(REALPARM2)::WT(1:6,0:P%Lxy-1,Nfirst:Nlast)
        REAL(REALPARM)::lm, time1, time2, r
        INTEGER::K
        time1=GetTime()
        dx=anomaly%dx
        dy=anomaly%dy
        CALL COMPUTE_WEIGHTS(P,lx,ly,dx,dy,WT)
        r=SQRT(dx*dx*(lx-0.5)*(lx-0.5)+dy*dy*(ly-0.5)*(ly-0.5))
#ifdef internal_timer
        time2=GetTime()
        calc_time(1)=calc_time(1)+time2-time1
        time1=time2
#endif
        G1=C_ZERO   
        DO K=Nfirst,Nlast
            IF (MAXVAL(ABS(WT(:,:,K)))>TINY(R_ONE)) THEN
                
                lm=lms(K)

                W(:,IE_DXX)=WT(IE_DXX,:,K)/lm
                W(:,IE_DYY)=WT(IE_DYY,:,K)/lm
                W(:,IE_DXY)=WT(IE_DXY,:,K)/lm
                W(:,IE_DX)=WT(IE_DX,:,K)*lm
                W(:,IE_DY)=WT(IE_DY,:,K)*lm
                W(:,IE_D0)=WT(IE_D0,:,K)*lm
                CALL CALC_DOUBLE_INTEGRALS_ALONG_Z(anomaly,bkg,P%Nz,P%Lxy,lm,W,G1,calc_time(3:4))
            ENDIF
        ENDDO

#ifdef internal_timer
        time1=GetTime()
#endif
        CALL FILL_TENSORS(G1,anomaly%Nz,r_scale,P,G_symm,G_asym)
#ifdef internal_timer
        time2=GetTime()
        calc_time(2)=calc_time(2)+time2-time1
#endif
    END SUBROUTINE

    SUBROUTINE CALC_SRC_TO_ANOMALY_MATRIX_COEFF(lx,ly, anomaly, bkg, P, Nrecv,  Nsrc,&
            r_scale, G_symm, G_asym, calc_time)
        INTEGER, INTENT(IN)::lx,ly
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
        TYPE (POL_ORDER_TYPE),INTENT(IN)::P
        INTEGER,INTENT(IN):: Nrecv(2), Nsrc(2)
        REAL(REALPARM),INTENT(IN)::r_scale
        COMPLEX(REALPARM),INTENT(INOUT)::G_symm(:, :, :, :)
        COMPLEX(REALPARM),INTENT(INOUT)::G_asym(:, :, :, :, :)
        REAL(REALPARM),INTENT(INOUT)::calc_time(4)
        COMPLEX(REALPARM)::G1(P%Lxy,0:P%Nz,0:P%Nz,EXX:EZZ,anomaly%Nz,anomaly%Nz)
        REAL(REALPARM2)::W(P%Lxy,1:6),dx,dy
        REAL(REALPARM2)::WT(1:6,0:P%Lxy-1,Nfirst:Nlast)
        REAL(REALPARM)::lm,time1,time2,r
        INTEGER::K, Nsr(2,2)
        time1=GetTime()
        dx=anomaly%dx
        dy=anomaly%dy
        Nsr(:,1)=Nsrc
        Nsr(:,2)=Nrecv

        CALL COMPUTE_WEIGHTS(P,lx,ly,dx,dy,WT)
        r=SQRT(dx*dx*(lx-0.5)*(lx-0.5)+dy*dy*(ly-0.5)*(ly-0.5))
#ifdef internal_timer
        time2=GetTime()
        calc_time(1)=calc_time(1)+time2-time1
        time1=time2
#endif
        G1=C_ZERO   
        DO K=Nfirst,Nlast
            IF (MAXVAL(ABS(WT(:,:,K)))>TINY(R_ONE)) THEN

                lm=lms(K)

                W(:,IE_DXX)=WT(IE_DXX,:,K)/lm
                W(:,IE_DYY)=WT(IE_DYY,:,K)/lm
                W(:,IE_DXY)=WT(IE_DXY,:,K)/lm
                W(:,IE_DX)=WT(IE_DX,:,K)*lm
                W(:,IE_DY)=WT(IE_DY,:,K)*lm
                W(:,IE_D0)=WT(IE_D0,:,K)*lm

                CALL CALC_DOUBLE_INTEGRALS_ALONG_Z(anomaly, bkg, P%Nz, P%Lxy, lm, W,&
                    G1, calc_time(3:4), Nsr)
            ENDIF
        ENDDO
#ifdef internal_timer
        time1=GetTime()
#endif
        CALL FILL_TENSORS_S2D(G1, Nrecv,  Nsrc, anomaly%Nz, r_scale, P, G_symm, G_asym)
#ifdef internal_timer
        time2=GetTime()
        calc_time(2)=calc_time(2)+time2-time1
#endif
    END SUBROUTINE

    SUBROUTINE FILL_TENSORS(G,Nz,r_scale,P,G_symm,G_asym)
        INTEGER,INTENT(IN)::Nz
        TYPE (POL_ORDER_TYPE),INTENT(IN)::P
        REAL(REALPARM),INTENT(IN)::r_scale
        COMPLEX(REALPARM),INTENT(IN)::G(0:P%Lxy-1,0:P%Nz,0:P%Nz,EXX:EZZ,Nz,Nz)
        COMPLEX(REALPARM),INTENT(OUT)::G_symm(1:,0:,0:,S_EXX:)
        COMPLEX(REALPARM),INTENT(OUT)::G_asym(1:,1:,0:,0:,A_EXZ:)
        REAL(REALPARM),PARAMETER::PI4=PI*4.0_REALPARM
        REAL(REALPARM)::S
        INTEGER::Np
        INTEGER::Izs,Izr,Ips,Ipr
        INTEGER::Ids,Idr,Idrs
        INTEGER::Ipx,Ipy,Ipxy
        Np=P%Nz
        Ipxy=0
        S=r_scale/PI4
        DO Ipy=0,P%Ly-1
            DO Ipx=0,P%Lx-1
                Idrs=1
                DO Izs=1,Nz
                    DO Ips=0,Np
                        DO Izr=1,Izs-1
                            DO Ipr=0,Np
                                G_symm(Idrs,Ipx,Ipy,S_EXX)=G(Ipxy,Ipr,Ips,EXX,Izr,Izs)*S
                                G_symm(Idrs,Ipx,Ipy,S_EXY)=G(Ipxy,Ipr,Ips,EXY,Izr,Izs)*S
                                G_symm(Idrs,Ipx,Ipy,S_EYY)=G(Ipxy,Ipr,Ips,EYY,Izr,Izs)*S
                                G_symm(Idrs,Ipx,Ipy,S_EZZ)=G(Ipxy,Ipr,Ips,EZZ,Izr,Izs)*S

                                Idrs=Idrs+1
                            ENDDO
                        ENDDO
                        DO Ipr=0,Ips
                            G_symm(Idrs,Ipx,Ipy,S_EXX)=G(Ipxy,Ipr,Ips,EXX,Izs,Izs)*S
                            G_symm(Idrs,Ipx,Ipy,S_EXY)=G(Ipxy,Ipr,Ips,EXY,Izs,Izs)*S
                            G_symm(Idrs,Ipx,Ipy,S_EYY)=G(Ipxy,Ipr,Ips,EYY,Izs,Izs)*S
                            G_symm(Idrs,Ipx,Ipy,S_EZZ)=G(Ipxy,Ipr,Ips,EZZ,Izs,Izs)*S
                            Idrs=Idrs+1
                        ENDDO
                    ENDDO
                ENDDO

                Ids=1
                Idr=1

                DO Izs=1,Nz
                    DO Ips=0,Np
                        DO Izr=1,Nz
                            DO Ipr=0,Np
                                G_asym(Idr,Ids,Ipx,Ipy,A_EXZ)=G(Ipxy,Ipr,Ips,EXZ,Izr,Izs)*S
                                G_asym(Idr,Ids,Ipx,Ipy,A_EYZ)=G(Ipxy,Ipr,Ips,EYZ,Izr,Izs)*S
                                Idr=Idr+1
                            ENDDO
                        ENDDO
                        Ids=Ids+1
                        Idr=1
                    ENDDO
                ENDDO
                Ipxy=Ipxy+1
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE FILL_TENSORS_S2D(G, Nrecv, Nsrc, Nz, r_scale, P, G_symm, G_asym)
        INTEGER,INTENT(IN)::Nsrc(2), Nrecv(2), Nz
        TYPE (POL_ORDER_TYPE),INTENT(IN)::P
        REAL(REALPARM),INTENT(IN)::r_scale
        COMPLEX(REALPARM),INTENT(IN)::G(0:P%Lxy-1,0:P%Nz,0:P%Nz,EXX:EZZ,Nz,Nz)

        COMPLEX(REALPARM),INTENT(OUT)::G_symm((Nsrc(2)-Nsrc(1)+1),&
            (Nrecv(2)-Nrecv(1)+1)*(P%Nz+1), &
            0:P%Lx-1,0:P%Ly-1, S_EXX:S_EZZ)                                    
        COMPLEX(REALPARM),INTENT(OUT)::G_asym((Nsrc(2)-Nsrc(1)+1),&
            (Nrecv(2)-Nrecv(1)+1)*(P%Nz+1), &
            0:P%Lx-1,0:P%Ly-1, A_EZX:A_EZY)

        REAL(REALPARM),PARAMETER::PI4=PI*4.0_REALPARM
        REAL(REALPARM)::S
        INTEGER ::  Np
        INTEGER ::  Izs,Izr,Ips,Ipr
        INTEGER ::  Ids,Idr
        INTEGER ::  Ipx,Ipy,Ipxy
        INTEGER :: Izr1, Izs1
        Np=P%Nz
        Ipxy=0
        S=r_scale/PI4
        DO Ipy=0,P%Ly-1
            DO Ipx=0,P%Lx-1
                Ids=1
                Idr=1
                DO Izr=Nrecv(1), Nrecv(2)
                    DO Ipr=0,Np
                        DO Izs=Nsrc(1), Nsrc(2)
                            Izr1=MIN(Izr, Izs)
                            Izs1=MAX(Izr, Izs)
                            DO Ips=0, 0

                                G_symm(Ids, Idr, Ipx, Ipy, S_EXX)=G(Ipxy, Ipr, Ips, EXX, Izr1, Izs1)*S
                                G_symm(Ids, Idr, Ipx, Ipy, S_EXY)=G(Ipxy, Ipr, Ips, EXY, Izr1, Izs1)*S
                                G_symm(Ids, Idr, Ipx, Ipy, S_EYY)=G(Ipxy, Ipr, Ips, EYY, Izr1, Izs1)*S
                                G_symm(Ids, Idr, Ipx, Ipy, S_EZZ)=G(Ipxy, Ipr, Ips, EZZ, Izr1, Izs1)*S
                                                
                                G_asym(Ids, Idr, Ipx,Ipy,A_EZX)=G(Ipxy,Ipr,Ips,EXZ,Izs, Izr)*S
                                G_asym(Ids, Idr, Ipx,Ipy,A_EZY)=G(Ipxy,Ipr,Ips,EYZ,Izs, Izr)*S
                                Ids=Ids+1
                            ENDDO
                        ENDDO
                        Idr=Idr+1
                        Ids=1
                    ENDDO
                ENDDO
                Ipxy=Ipxy+1
            ENDDO
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE PreparePreconditioner(ie_op,bkg,anomaly)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        TYPE (BKG_DATA_TYPE),TARGET,INTENT(INOUT)::bkg
        TYPE (ANOMALY_TYPE),TARGET,INTENT(INOUT)::anomaly
        INTEGER::Iz
        DO Iz=1,ie_op%col%Nz
            ie_op%csigb(Iz)=bkg%csigma(anomaly%Lnumber(Iz))
            ie_op%sqsigb(Iz)=SQRT(REAL(bkg%csigma(anomaly%Lnumber(Iz))))
        ENDDO
    END SUBROUTINE

    SUBROUTINE COMPUTE_WEIGHTS(P,lx,ly,dx,dy,WT)
        TYPE (POL_ORDER_TYPE),INTENT(IN)::P
        INTEGER,INTENT(IN)::lx,ly
        REAL(REALPARM),INTENT(IN)::dx,dy
        REAL(REALPARM),INTENT(OUT)::WT(1:6,0:P%Lxy-1,Nfirst:Nlast)
		REAL(REALPARM2)::WT0(Nfirst:Nlast,1:6)
        REAL(REALPARM)::x,y,lm,r, MW(6)
        REAL(REALPARM)::WT_THRESHOLD=1d-12
        INTEGER::II,J,I1
        x=lx*dx+dx/R_TWO
        y=ly*dy+dy/R_TWO
        r=SQRT(x*x+y*y)
#ifdef USE_OLD_LATERAL_PWC
        IF (P%Nx > 0 .OR. P%Ny > 0 ) THEN
#endif
           CALL  HOP_HANKEL_WEIGHTS(lx,ly,dx,dy,P%Nx,P%Ny,P%Lx,P%Ly,WT)
#ifdef USE_OLD_LATERAL_PWC
       ELSE
            CALL  PWC_HANKEL_WEIGHTS(x,y,dx,dy,WT0)
            WT(IE_D0 ,0,:)=WT0(:,1)
            WT(IE_DXX,0,:)=WT0(:,2)
            WT(IE_DXY,0,:)=WT0(:,3)
            WT(IE_DX ,0,:)=WT0(:,4)
            WT(IE_DYY,0,:)=WT0(:,5)
            WT(IE_DY ,0,:)=WT0(:,6)
       ENDIF
#endif
        DO II=0,P%Lxy-1
            MW=MAXVAL(ABS(WT(:,II,NFIRST:NLAST)),2)
            MW=MW*WT_THRESHOLD
            DO J=NFIRST,NLAST
                DO I1=1,6
                    IF (ABS(WT(I1,II,J))<MW(I1)) WT(I1,II,J)=R_ZERO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE TRANSFORM_CONSTANT(P,lx,ly,dx,dy,WT)
        TYPE (POL_ORDER_TYPE),INTENT(IN)::P
        INTEGER,INTENT(IN)::lx,ly
        REAL(REALPARM),INTENT(IN)::dx,dy
        REAL(REALPARM),INTENT(IN)::WT(1:6,0:P%Lxy-1,Nfirst:Nlast)
        INTEGER::Ipx1,Ipy1,Ipx2,Ipy2
        INTEGER::II,K
        II=0
        DO Ipy1=0,P%Ny
            DO Ipy2=0,Ipy1
                DO Ipx1=0,P%Nx
                    DO Ipx2=0,Ipx1
                        IF (Ipy1==Ipy2) THEN
                            !                                                        DO K=Nfirst,Nlast
                            PRINT*,"AA",lx,ly,Ipy1,Ipx1,Ipx2,SUM(WT(IE_DXX,II,:)/lms)
                            !                                                       ENDDO
                        ENDIF
                        II=II+1
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE PRINT_A2A_KERNEL_TIME(message,time_all,time_max,time_min,other)
        CHARACTER(LEN=*),INTENT(IN)::message
        REAL(DOUBLEPARM),INTENT(IN)::time_all,time_min(4),time_max(4),other
        CALL PRINT_BORDER
        CALL LOGGER(message)
        CALL PRINT_CALC_TIME(CALC_IE_FULL_TIME,time_all)
        CALL PRINT_CALC_TIME(CALC_IE_WEIGHTS, time_max(1))
        CALL PRINT_CALC_TIME(CALC_IE_LINEAR, time_max(3))
        CALL PRINT_CALC_TIME(CALC_IE_SQ,    time_max(4))
        CALL PRINT_CALC_TIME(CALC_IE_FILL_TENSOR,    time_max(2))
        CALL PRINT_CALC_TIME(CALC_IE_OTHER,other)
        CALL PRINT_BORDER
    ENDSUBROUTINE
ENDMODULE
