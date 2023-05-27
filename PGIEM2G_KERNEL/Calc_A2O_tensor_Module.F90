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

MODULE CALC_A2O_TENSOR_MODULE
    USE CONST_MODULE
    USE FFTW3
    USE MPI_MODULE

    USE Timer_Module 
    USE DATA_TYPES_MODULE
    USE HANKEL_IMAGE_A2O_MODULE 
    USE OPERATORS_MODULE
    USE POLYNOMIAL_UTILITIES_MODULE
    USE VOLUME_HANKEL_TRANSFORMS_ZERO_ORDER, ONLY: PWC_INIT=>VBTransformInit,&
            PWC_HANKEL_WEIGHTS=>VBTransformWeightsAllSingleInt
    USE VOLUME_HANKEL_TRANSFORMS_POLYNOMIAL, ONLY: HOP_INIT=>VHTransformInit,&
            HOP_HANKEL_WEIGHTS=>VBTransformWeightsAllSingleInt,Nfirst,Nlast,RC_FIRST,RC_LAST
    USE INTEGRAL_CODES_UTILITIES
    USE PGIEM2G_LOGGER_MODULE
    !        USE HANKEL_TRANSFORM_UTILITIES,ONLY: LM0_THRESHOLD,Q0_THRESHOLD
    IMPLICIT NONE
    REAL(REALPARM)::lms(MIN(RC_FIRST,NFIRST):MAX(NLAST,RC_LAST))
    PUBLIC::CalcRecalculationGreenTensor


!    INTERFACE COMPUTE_WEIGHTS
!        MODULE PROCEDURE COMPUTE_WEIGHTS_MAP
!    ENDINTERFACE

CONTAINS
    SUBROUTINE CalcRecalculationGreenTensor(rc_op)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        TYPE (BKG_DATA_TYPE)::bkg
        TYPE (ANOMALY_TYPE)::anomaly
        COMPLEX(REALPARM),POINTER::G_E(:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::G_H(:,:,:,:,:)
        TYPE (POL_ORDER_TYPE)::P
        INTEGER::Ix,Iy,ly,Ic
        INTEGER(MPI_CTL_KIND)::IERROR
        INTEGER::Nx,Ny,Ny_loc,Ny_offset,Nz,Nx2,Npxy
        REAL(REALPARM)::dx,dy,rmin,r_scale
        INTEGER::xfirst,xlast
        REAL(8)::time(4),time_all
        REAL(8)::time_max(4),time_min(4)
        REAL(8)::time1,time2,time3,time4
        PROCEDURE(PRINT_KERNEL_CALC_TIME),POINTER::DETAILED_INFO
        time_all=GetTime()
        CALL PRINT_BORDER
        CALL LOGGER('Start RC kernel calculation')
        bkg=rc_op%col%bkg
        anomaly=GET_ANOMALY(rc_op)
        time=0d0
        Nx=rc_op%Nx 
        Nx2=Nx/2
        Ny=rc_op%Ny 
        Ny_loc=rc_op%Ny_loc 
        Ny_offset=rc_op%Ny_offset
        Nz=rc_op%col%Nz
        G_E=>rc_op%G_E
        G_H=>rc_op%G_H
        G_E=C_ZERO
        G_H=C_ZERO
        P%Nx=rc_op%col%Px
        P%Ny=rc_op%col%Py
        P%Nz=rc_op%col%Pz

        P%Lx=P%Nx+1
        P%Ly=P%Ny+1
        P%Lxy=P%Lx*P%Ly
        dx=anomaly%dx
        dy=anomaly%dy
        rmin=SQRT(dx*dx+dy*dy)/2!/r_scale

#ifdef USE_OLD_LATERAL_PWC
        IF (P%Nx>0 .OR. P%Ny > 0) THEN
#endif
            CALL HOP_INIT(rmin,P%Nx,P%Ny,RC_FIRST,RC_LAST,lms(RC_FIRST:RC_LAST),r_scale)
#ifdef USE_OLD_LATERAL_PWC
        ELSE
            CALL PWC_INIT(rmin, lms(NFIRST:NLAST))
            r_scale=R_ONE
        ENDIF
#endif

        CALL NORMALIZE_MODEL(r_scale,anomaly,bkg)
!        CALL INITIALIZE_VERTICAL_INTEGRATION_SINGLE(P%Nz)
        CALL SET_BKG_CONDUCTIVITY(rc_op,bkg,anomaly)

        DO Iy=Ny_offset,Ny_offset+Ny_loc-1
            IF (Iy==Ny) THEN

                !               !$OMP PARALLEL DEFAULT(SHARED)
                !               !$OMP WORKSHARE
                G_E(:,:,:,:,Iy)=C_ZERO
                G_H(:,:,:,:,Iy)=C_ZERO
                !               !$OMP END WORKSHARE
                !               !$OMP END PARALLEL
                CYCLE
            ENDIF
            IF (Ny_offset<Ny) THEN
                ly=Iy
            ELSE
                ly=Iy-2*Ny
            ENDIF

!            !$OMP PARALLEL PRIVATE(Ix),DEFAULT(SHARED)&
!            !$OMP &FIRSTPRIVATE(time)
#ifdef internal_timer
!            !$OMP DO SCHEDULE(GUIDED)&
!            !$OMP& REDUCTION (MAX:time1,time2,time3,time4)
#else
!            !$OMP DO SCHEDULE(GUIDED)
#endif
            DO Ix=0,Nx-1
                CALL CalcRecalculationGreenTensor3dElement(Ix,ly,&
                    &anomaly,bkg,rc_op%recvs,P,r_scale,&
                    &G_H(:,:,:,Ix,Iy),G_E(:,:,:,Ix,Iy),time)
            ENDDO
!            !$OMP ENDDO
#ifdef internal_timer
!            !$OMP DO SCHEDULE(GUIDED)&
!            !$OMP& REDUCTION (MAX:time1,time2,time3,time4)
#else
!            !$OMP DO SCHEDULE(GUIDED)
#endif
            DO Ix=Nx+1,2*Nx-1
                CALL CalcRecalculationGreenTensor3dElement(Ix-2*Nx,ly,&
                    &anomaly,bkg,rc_op%recvs,P,r_scale,&
                    &G_H(:,:,:,Ix,Iy),G_E(:,:,:,Ix,Iy),time)
            ENDDO
!            !$OMP ENDDO

            !               !$OMP WORKSHARE
!            !$OMP SINGLE
            G_E(:,:,:,Nx,Iy)=C_ZERO
            G_H(:,:,:,Nx,Iy)=C_ZERO
!            !$OMP ENDSINGLE
            !               !$OMP END WORKSHARE
#ifdef internal_timer
            time1=time(1)
            time2=time(2)
            time3=time(3)
            time4=time(4)
!            !$OMP END PARALLEL
            time(1)=time1
            time(2)=time2
            time(3)=time3
            time(4)=time4
#else
!            !$OMP END PARALLEL
#endif
        ENDDO
        CALL DELETE_ANOMALY(anomaly)
        DETAILED_INFO=>PRINT_A2O_KERNEL_TIME
        CALL GATHER_TIMERS(rc_op%mpi,'RC kernel has been computed!',&
        &time_all,time,rc_op%counter,&
            &DETAILED_INFO)
#ifdef check_for_nans
        IF ( ANY(ISNAN(REAL(G_H))) .OR. ANY(ISNAN(AIMAG(G_H))) .OR. &
                & ANY( ISNAN(REAL(G_E))) .OR. ANY(ISNAN(AIMAG(G_E))))  THEN
                PRINT*, "THERE ARE NANS in A2O TENSOR !!!"
                STOP 42
        ENDIF
#endif
    END SUBROUTINE
    !---------------------------------------------------------------------------------------------------------------------------------------------!
    SUBROUTINE CalcRecalculationGreenTensor3dElement(lx,ly,anomaly,bkg,recvs,P,r_scale,G_H,G_E,calc_time)
        INTEGER, INTENT(IN)::lx,ly
        TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        TYPE (POL_ORDER_TYPE),INTENT(IN)::P
        REAL(REALPARM),INTENT(IN)::r_scale
        TYPE (RECEIVERS_TYPE),INTENT(IN)::recvs
        COMPLEX(REALPARM),INTENT(OUT)::G_H(anomaly%Nz*(P%Nz+1)*P%Lxy,recvs%Nr,RHXX:RHZY)
        COMPLEX(REALPARM),INTENT(OUT)::G_E(anomaly%Nz*(P%Nz+1)*P%Lxy,recvs%Nr,REXX:REZZ)
        REAL(REALPARM),INTENT(INOUT)::calc_time(4)
        INTEGER::Nstart,I
        REAL(DOUBLEPARM)::time3,time2
        Nstart=1
        DO I=1,recvs%Nd
            CALL COMPUTE_OBSERVATION_DOMAIN(recvs%doms(I),lx,ly,anomaly,bkg,P,r_scale,Nstart,G_E,G_H,calc_time)
        ENDDO

    END SUBROUTINE

    SUBROUTINE COMPUTE_OBSERVATION_DOMAIN(dom,lx,ly,anomaly,bkg,P,r_scale,Nstart,G_E,G_H,calc_time)
        TYPE(OBSERVATIONS_DOMAIN),INTENT(IN)::dom
        INTEGER,INTENT(IN)::lx,ly
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
        TYPE (POL_ORDER_TYPE),INTENT(IN)::P
        REAL(REALPARM),INTENT(IN)::r_scale
        INTEGER,INTENT(INOUT)::Nstart
        COMPLEX(REALPARM),INTENT(INOUT):: G_E(1:,1:,1:)
        COMPLEX(REALPARM),INTENT(INOUT):: G_H(1:,1:,1:)
        REAL(REALPARM),INTENT(INOUT)::calc_time(1:4)
        COMPLEX(REALPARM):: G_E1(P%Lxy*dom%Nm,REXX:REZZ,0:P%Nz,anomaly%Nz,1:dom%Nd)
        COMPLEX(REALPARM):: G_H1(P%Lxy*dom%Nm,RHXX:RHZY,0:P%Nz,anomaly%Nz,1:dom%Nd)
        REAL(REALPARM2)::WT(1:6,P%Lxy,RC_FIRST:RC_LAST,dom%Nm)
        REAL(REALPARM2)::WT2(P%Lxy*dom%Nm,1:6)
        REAL (RealParm) ::lm,s2
        INTEGER::I,M,L,K,N,Ic
        REAL(REALPARM)::time1,time2
        CALL COMPUTE_WEIGHTS_MAP(dom,lx,ly,anomaly%dx,anomaly%dy,r_scale,P,WT,calc_time(1))
        G_E1=C_ZERO     
        G_H1=C_ZERO 
        N=P%Lxy
        DO K=RC_FIRST,RC_LAST
            IF (MAXVAL(ABS(WT(:,:,K,:)))>ZERO) THEN
                lm=lms(K)!/r
                CALL PREPARE_WEIGHTS(WT,lm,dom%Nm,K,P%Lxy,WT2)
                CALL COMPUTE_IMAGES(dom,anomaly,bkg,P,r_scale,WT2,lm,G_E1,G_H1,calc_time(3:4))
            ENDIF
        ENDDO
#ifdef internal_timer
        time1=GetTime()
#endif
        DO Ic=REXX,REZZ
            CALL FILL_TENSOR_COMPONENT(G_E1,dom,P,anomaly%Nz,Ic,Nstart,R_ONE,G_E(:,Nstart:,Ic))
        ENDDO
        DO Ic=RHXX,RHZY
            CALL FILL_TENSOR_COMPONENT(G_H1,dom,P,anomaly%Nz,Ic,Nstart,r_scale,G_H(:,Nstart:,Ic))
        ENDDO
#ifdef internal_timer
        time2=GetTime()
        calc_time(2)=calc_time(2)+time2-time1
#endif
        Nstart=Nstart+dom%Nm*dom%Nd
    ENDSUBROUTINE

    SUBROUTINE COMPUTE_WEIGHTS_MAP(dom,lx,ly,dx,dy,r_scale,P,WT,calc_time)
        TYPE(OBSERVATIONS_DOMAIN),INTENT(IN)::dom
        INTEGER,INTENT(IN)::lx,ly
        REAL(REALPARM),INTENT(IN)::dx,dy,r_scale
        TYPE (POL_ORDER_TYPE),INTENT(IN)::P
        REAL(REALPARM),INTENT(INOUT)::WT(1:,1:,1:,1:)
        REAL(REALPARM2)::WT0(Nfirst:Nlast,1:6)
        REAL(REALPARM),INTENT(INOUT)::calc_time
        REAL(REALPARM)::x,y
        INTEGER::I
        REAL(DOUBLEPARM)::time1,time2
#ifdef internal_timer
        time1=GetTime()
#endif
        WT=R_ZERO 

        DO I=1,dom%Nm
#ifdef USE_OLD_LATERAL_PWC
            IF (P%Nx>0 .OR. P%Ny > 0 ) THEN
#endif
                x=dom%xshift(I)/r_scale
                y=dom%yshift(I)/r_scale
                CALL HOP_HANKEL_WEIGHTS(lx,ly,dx,dy,&
                    &x,y,P%Nx,P%Ny,WT(:,:,:,I))
#ifdef USE_OLD_LATERAL_PWC
            ELSE
                x=lx*dx-dx/R_TWO+dom%xshift(I)
                y=ly*dy-dy/R_TWO+dom%yshift(I)
                CALL PWC_HANKEL_WEIGHTS(x,y,dx,dy,WT0)
                WT(RC_D0,1,:,I)=WT0(:,1)
                WT(RC_DXX,1,:,I)=WT0(:,2)
                WT(RC_DXY,1,:,I)=WT0(:,3)
                WT(RC_DX,1,:,I)=WT0(:,4)
                WT(RC_DYY,1,:,I)=WT0(:,5)
                WT(RC_DY,1,:,I)=WT0(:,6)
            ENDIF
#endif
        ENDDO
#ifdef internal_timer
        time2=GetTime()
        calc_time=calc_time+time2-time1
#endif
    ENDSUBROUTINE

    SUBROUTINE PREPARE_WEIGHTS(WT_in,lm,N,K,L,WT_out)
        REAL(REALPARM),INTENT(IN)::WT_in(1:6,L,RC_FIRST:RC_LAST,N)
        REAL(REALPARM)::lm
        INTEGER,INTENT(IN)::N,K,L
        REAL(REALPARM),INTENT(INOUT)::WT_out(1:N*L,1:6)
        INTEGER::I,M
        M=0
        DO I=1,N
            WT_out(M+1:M+L,RC_DXX)=WT_in(RC_DXX,:,K,I)/lm
            WT_out(M+1:M+L,RC_DYY)=WT_in(RC_DYY,:,K,I)/lm
            WT_out(M+1:M+L,RC_DXY)=WT_in(RC_DXY,:,K,I)/lm
            WT_out(M+1:M+L,RC_DX)= WT_in(RC_DX,:,K,I)*lm
            WT_out(M+1:M+L,RC_DY)= WT_in(RC_DY,:,K,I)*lm
            WT_out(M+1:M+L,RC_D0)= WT_in(RC_D0,:,K,I)*lm
            M=M+L
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE COMPUTE_IMAGES(dom,anomaly,bkg,P,r_scale,WT,lms,G_E,G_H,calc_time)
        TYPE(OBSERVATIONS_DOMAIN),INTENT(IN)::dom
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
        TYPE (POL_ORDER_TYPE),INTENT(IN)::P
        REAL (RealParm), INTENT(IN) ::r_scale
        REAL (RealParm), INTENT(IN) ::lms
        REAL (RealParm), INTENT(IN) ::WT(:,:)
        COMPLEX(REALPARM),INTENT(INOUT):: G_E(:,:,:,:,:)
        COMPLEX(REALPARM),INTENT(INOUT):: G_H(:,:,:,:,:)
        REAL(REALPARM),INTENT(INOUT)::calc_time(2)
        TYPE (RECEIVER_TYPE)::recv
        INTEGER::I,N,M
        N=dom%Nm*P%Lxy
        M=0
        DO I=1,dom%Nd
            recv%zrecv=dom%depth(I)/r_scale
            recv%recv_layer=dom%recv_layer(I)
            recv%anom_cell=dom%anom_cell(I)
            CALL Calc_Integral_U2(anomaly,bkg,recv,&
                &lms,WT,P%Nz,N,.FALSE.,G_E(:,:,:,:,I),G_H(:,:,:,:,I),calc_time)
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE FILL_TENSOR_COMPONENT(Gin,dom,P,Nz,Ic,Nstart,r_scale,Gout)
        COMPLEX(REALPARM),INTENT(IN):: Gin(1:,1:,0:,1:,1:)
        TYPE(OBSERVATIONS_DOMAIN),INTENT(IN)::dom
        TYPE (POL_ORDER_TYPE),INTENT(IN)::P
        INTEGER,INTENT(IN)::Nz,Ic,Nstart
        REAL(REALPARM),INTENT(IN)::r_scale
        COMPLEX(REALPARM),INTENT(INOUT):: Gout(1:,1:)
        INTEGER::I,J,Ixy,Ipz,Iz
        INTEGER::ls,lr,M
        REAL(REALPARM)::S
        S=r_scale/PI/4
        DO I=1,dom%Nd
            DO J=1,dom%Nm
                lr=J+(I-1)*dom%Nm
                DO Iz=1,Nz
                    DO Ixy=1,P%Lxy
                        M=Ixy+(J-1)*P%Lxy
                        DO Ipz=0,P%Nz
                            ls=Ipz+(Ixy-1)*(P%Nz+1)+&
                                &(Iz-1)*(P%Nz+1)*P%Lxy+1
                            Gout(ls,lr)=Gin(M,Ic,Ipz,Iz,I)*S
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SET_BKG_CONDUCTIVITY(rc_op,bkg,anomaly)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        REAL(REALPARM)::w
        INTEGER::Iz,Ix,Iy
        IF (rc_op%real_space) THEN
            IF (ASSOCIATED(rc_op%csigb)) DEALLOCATE(rc_op%csigb)
            ALLOCATE(rc_op%csigb(rc_op%col%Nz))
            DO Iz=1,rc_op%col%Nz
                rc_op%csigb(Iz)=bkg%csigma(anomaly%Lnumber(Iz))
            ENDDO
        ENDIF
    END SUBROUTINE
    SUBROUTINE PRINT_A2O_KERNEL_TIME(message,time_all,time_max,time_min,other)
        CHARACTER(LEN=*),INTENT(IN)::message
        REAL(DOUBLEPARM),INTENT(IN)::time_all,time_min(4),time_max(4),other
        CALL PRINT_BORDER
        CALL LOGGER(message)
        CALL PRINT_CALC_TIME(CALC_IE_FULL_TIME,time_all)
        CALL PRINT_CALC_RANGE('Weights:      ',time_min(1),time_max(1),' s')
        CALL PRINT_CALC_RANGE('Hankel image: ',time_min(3),time_max(3),' s')
        CALL PRINT_CALC_RANGE('Addition:     ',time_min(4),time_max(4),' s')
        CALL PRINT_CALC_RANGE('Fill tensor:  ',time_min(2),time_max(2),' s')
        CALL PRINT_CALC_TIME(CALC_IE_OTHER,other)
        CALL PRINT_BORDER
    ENDSUBROUTINE
ENDMODULE
