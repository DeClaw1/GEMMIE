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

MODULE  OPERATORS_MODULE 
    USE CONST_MODULE
    USE FFTW3
    USE MPI_MODULE
    USE DATA_TYPES_MODULE
    USE DISTRIBUTED_FFT_MODULE
    USE MEMORY_MANAGER_MODULE
    USE POLYNOMIAL_UTILITIES_MODULE

    USE Timer_Module 
    USE PGIEM2G_LOGGER_MODULE
    IMPLICIT NONE

    INTEGER,PARAMETER::COUNTER_ALL=1
    INTEGER,PARAMETER::COUNTER_WT=2
    INTEGER,PARAMETER::COUNTER_LIN=3
    INTEGER,PARAMETER::COUNTER_SQR=4
    INTEGER,PARAMETER::COUNTER_OTHER=5

    INTEGER(MPI_CTL_KIND),PARAMETER::MPI_TWO=2
    INTEGER(MPI_CTL_KIND),PARAMETER::MPI_ONE=1
    PRIVATE:: MPI_TWO,MPI_ONE

    INTERFACE
        SUBROUTINE MULT_MV(TRANS, ALPHA, Ndu,  G, p_in, p_out)
            IMPORT REALPARM
            CHARACTER,INTENT(IN)::TRANS
            COMPLEX(REALPARM),INTENT(IN)::ALPHA
            INTEGER, INTENT(IN) :: Ndu
            COMPLEX(REALPARM),INTENT(IN)::G(:)
            COMPLEX(REALPARM),INTENT(IN)::p_in(1:)
            COMPLEX(REALPARM),INTENT(INOUT)::p_out(1:)

        ENDSUBROUTINE
    END INTERFACE

    TYPE MPI_POSITION_TYPE
        INTEGER(MPI_CTL_KIND)::comm
        INTEGER(MPI_CTL_KIND)::real_comm
        INTEGER(MPI_CTL_KIND)::me
        INTEGER(MPI_CTL_KIND)::partner
        INTEGER(MPI_CTL_KIND)::master_proc
        INTEGER(MPI_CTL_KIND)::comm_size
        LOGICAL::real_space
    ENDTYPE

    TYPE VERTICAL_DOMAIN
        INTEGER::Nz
        INTEGER::Px,Py,Pz
        INTEGER::Nu !Nu=Nz*(Px+1)*(Py+1)*(Pz+1)
        INTEGER::Nd !Nd=Nz*(Pz+1)
        REAL(REALPARM),ALLOCATABLE::z(:)
        REAL(REALPARM),ALLOCATABLE::dz(:)
        REAL(REALPARM),ALLOCATABLE::sqdz(:)
        REAL(REALPARM),ALLOCATABLE::pnorm(:,:,:)
        REAL(REALPARM)::dx,dy
        INTEGER,ALLOCATABLE::Lnumber(:)
        TYPE(BKG_DATA_TYPE)::bkg
    ENDTYPE

    TYPE  OPERATOR_COUNTER_TYPE   
        REAL(8)::plans
        REAL(8)::tensor_calc(5)
        REAL(8)::tensor_fft
        REAL(8)::mult_fftw
        REAL(8)::mult_fftw_b
        REAL(8)::mult_zgemv
        REAL(8)::apply
        REAL(8)::dotprod
        REAL(8)::solving
        INTEGER::mult_num
        INTEGER::dotprod_num
    ENDTYPE

    TYPE OPERATOR_A2A
        INTEGER::Nx,Ny
        TYPE(VERTICAL_DOMAIN)::col
        INTEGER::Lx,Ly !(P*+1)*(P*+2)/2

        INTEGER::Nx_loc,Ny_loc,Ny_offset
        INTEGER::NxHalf
        INTEGER::NxNy_loc
        !---------------------------------------------------------------------------------------------------!
        TYPE(OPERATOR_C_PTR)::cptrs
        LOGICAL:: SELF_ALLOCATED=.FALSE.
        COMPLEX(REALPARM),POINTER:: G_asymP (:,:,:,:,:,:,:)=>NULL()!G(Nd,Nd,Lpx,Lpy,EXZ:EYZ,Nx_loc,Ny_loc)
        COMPLEX(REALPARM),POINTER:: G_asymPT(:,:,:,:,:,:)=>NULL() !G(Nd*Nd,Lpx,Lpy,EXZ:EYZ,Nx_loc,Ny_loc)

        COMPLEX(REALPARM),POINTER:: G_symmP(:,:,:,:,:,:)=>NULL() !G(Nd*(Nd+1)/2,Lpx,Lpy,EXX:EZZ,Nx_loc,Ny_loc)
        COMPLEX(REALPARM),POINTER:: G_symmPT(:,:,:,:,:,:)=>NULL()!G(Nd*(Nd+1)/2,Lpx,Lpy,EXX:EZZ,Nx_loc,Ny_loc)
        INTEGER :: G_LDA=-1

        !---------------------------------------------------------------------------------------------------!
        TYPE(MPI_POSITION_TYPE)::mpi
        LOGICAL::master
        !---------------------------------------------------------------------------------------------------!            
        LOGICAL::fftw_threads_ok
        TYPE(DistributedFourierData)::DFD

        COMPLEX(REALPARM),POINTER::field_inP(:,:,:,:,:,:,:),field_outP(:,:,:,:,:,:,:)

        !---------------------------------------------------------------------------------------------------!
        REAL(REALPARM),POINTER ::sqsigb(:)=>NULL()
        COMPLEX(REALPARM),POINTER::csigb(:)=>NULL()
        COMPLEX(REALPARM),POINTER::csiga(:,:,:)=>NULL()
        COMPLEX(REALPARM),POINTER::GammaT(:,:,:,:,:)=>NULL()
        !---------------------------------------------------------------------------------------------------!

        LOGICAL::real_space
        TYPE(OPERATOR_COUNTER_TYPE)::counter
        LOGICAL::UPSCALING=.FALSE.

        PROCEDURE (MULT_MV), POINTER, NOPASS :: MULT_SYMM
        PROCEDURE (MULT_MV), POINTER, NOPASS :: MULT_ASYM
    ENDTYPE
    TYPE OPERATOR_A2O
        INTEGER::Nx,Ny
        TYPE(VERTICAL_DOMAIN)::col

        INTEGER::Nr
        INTEGER::Ny_loc,Ny_offset
        INTEGER::Nx2Ny2
        INTEGER::Nx2Ny_loc
        COMPLEX(REALPARM),POINTER:: G_E(:,:,:,:,:)=>NULL()!G(Nd,Nr,REXX:REZZ,2*Nx,Ny_loc)
        COMPLEX(REALPARM),POINTER:: G_E_fftw(:,:,:,:,:)=>NULL()! for fft(G)
        COMPLEX(REALPARM),POINTER:: G_E4(:,:,:,:)=>NULL() !for distribudted calc G(Nz,Nr,REXX:REZZ,2*Nx*Ny_loc)

        COMPLEX(REALPARM),POINTER:: G_H(:,:,:,:,:)=>NULL()!G(Nd,Nr,RHXX:RHYZ,2*Nx,Ny_loc)
        COMPLEX(REALPARM),POINTER:: G_H_fftw(:,:,:,:,:)=>NULL()! for fft(G)
        COMPLEX(REALPARM),POINTER:: G_H4(:,:,:,:)=>NULL() !for distribudted calc G(Nz,Nr,RHXX:RHYZ,2*Nx*Ny_loc)


        TYPE(OPERATOR_C_PTR)::cptrs
        LOGICAL:: SELF_ALLOCATED=.TRUE.
        TYPE(MPI_POSITION_TYPE)::mpi
        LOGICAL::master

        TYPE(RECEIVERS_TYPE)::recvs

        REAL(REALPARM),ALLOCATABLE::stations(:,:)

        REAL(REALPARM) :: bounds_x(2)=[-HUGE(R_ONE), HUGE(R_ONE)]
        REAL(REALPARM) :: bounds_y(2)=[-HUGE(R_ONE), HUGE(R_ONE)]

        COMPLEX(REALPARM),POINTER::field_in4(:,:,:,:)=>NULL(),field_out4(:,:,:,:)=>NULL()
        COMPLEX(REALPARM),POINTER::field_in3(:,:,:)=>NULL(),field_out3(:,:,:)=>NULL()
        COMPLEX(REALPARM),POINTER ::csiga(:,:,:)=>NULL()
        COMPLEX(REALPARM),POINTER ::csigb(:)=>NULL()
        COMPLEX(REALPARM),POINTER::GammaT(:,:,:,:,:)=>NULL()
        LOGICAL::real_space
        LOGICAL::fftw_threads_ok
        TYPE(DistributedFourierData)::DFD_Current
        TYPE(DistributedFourierData)::DFD_Result
        TYPE(OPERATOR_COUNTER_TYPE)::counter
        LOGICAL::UPSCALING=.FALSE.
    ENDTYPE

    TYPE OPERATOR_S2R !SAME LATERAL POSITION!

        INTEGER::Nx,Ny
        TYPE(VERTICAL_DOMAIN)::src
        TYPE(VERTICAL_DOMAIN)::recv
        INTEGER::Lx,Ly 
        INTEGER::Pxmin,Pxmax
        INTEGER::Pymin,Pymax

        INTEGER::Nx_loc,Ny_loc,Ny_offset
        INTEGER::NxHalf
        INTEGER::NxNy_loc
        INTEGER::TensorKind
        !---------------------------------------------------------------------------------------------------!
        TYPE(OPERATOR_C_PTR)::cptrs
        LOGICAL:: SELF_ALLOCATED
        COMPLEX(REALPARM),POINTER:: G(:,:,:,:,:,:,:)=>NULL()!G(Nd,Nd,Lpx,Lpy,EXZ:EYZ,Nx_loc,Ny_loc)
        COMPLEX(REALPARM),POINTER:: GT(:,:,:,:,:,:)=>NULL()!G(Nd*Nd,Lpx,Lpy,EXZ:EYZ,Nx_loc,Ny_loc)


        !---------------------------------------------------------------------------------------------------!
        TYPE(MPI_POSITION_TYPE)::mpi
        LOGICAL::master
        !---------------------------------------------------------------------------------------------------!            
        LOGICAL::fftw_threads_ok

        TYPE(DistributedFourierData)::DFD_src
        TYPE(DistributedFourierData)::DFD_recv

        COMPLEX(REALPARM),POINTER::field_in(:,:,:,:,:,:,:)=>NULL(),field_out(:,:,:,:,:,:,:)=>NULL()

        REAL(REALPARM),POINTER::dz(:)=>NULL()

        LOGICAL::real_space
        TYPE(OPERATOR_COUNTER_TYPE)::counter
        LOGICAL::UPSCALING=.FALSE.
    ENDTYPE


    INTERFACE GET_ANOMALY
        MODULE PROCEDURE ANOMALY_BY_A2A_OPERATOR
        MODULE PROCEDURE ANOMALY_BY_A2O_OPERATOR
        MODULE PROCEDURE VERTICAL_DOMAIN_TO_ANOMALY
    ENDINTERFACE

CONTAINS

    FUNCTION GET_VERTICAL_DOMAIN(Nz,P) RESULT(col)
        INTEGER,INTENT(IN)::Nz
        TYPE(POL_ORDER_TYPE),INTENT(IN)::P
        TYPE(VERTICAL_DOMAIN)::col
        INTEGER::Ix,Iy,Iz
        col%Nz=Nz
        col%Px=P%Nx
        col%Py=P%Ny
        col%Pz=P%Nz
        col%Nd=Nz*(P%Nz+1)
        col%Nu=col%Nd*(P%Nx+1)*(P%Ny+1)
        IF (ALLOCATED(col%pnorm)) DEALLOCATE(col%pnorm)
        ALLOCATE(col%pnorm(0:P%Nz,0:P%Nx,0:P%Ny))
        DO Iy=0,P%Ny
            DO Ix=0,P%Nx
                DO Iz=0,P%Nz
                    col%pnorm(Iz,Ix,Iy)=CALC_SQR_NORM(Ix,Iy,Iz)  
                ENDDO
            ENDDO
        ENDDO
    ENDFUNCTION

    SUBROUTINE BKG_TO_VERTICAL_DOMAIN(bkg,col)
        TYPE(BKG_DATA_TYPE),INTENT(IN)::bkg
        TYPE(VERTICAL_DOMAIN),INTENT(INOUT)::col
        col%bkg=bkg
    ENDSUBROUTINE

    SUBROUTINE ANOMALY_TO_VERTICAL_DOMAIN(anomaly,col) 
        TYPE(ANOMALY_TYPE),INTENT(IN)::anomaly
        TYPE(VERTICAL_DOMAIN),INTENT(INOUT)::col
        INTEGER::Nz
        Nz=anomaly%Nz
        IF (ALLOCATED(col%z)) DEALLOCATE(col%z) 
        IF (ALLOCATED(col%dz)) DEALLOCATE(col%dz) 
        IF (ALLOCATED(col%sqdz)) DEALLOCATE(col%sqdz) 
        ALLOCATE(col%z(0:Nz))
        ALLOCATE(col%dz(Nz))
        ALLOCATE(col%sqdz(Nz))
        col%dz=anomaly%dz
        col%sqdz=SQRT(col%dz)
        col%z=anomaly%z
        IF (ALLOCATED(anomaly%Lnumber)) THEN
            IF (ALLOCATED(col%Lnumber)) DEALLOCATE(col%Lnumber)
            ALLOCATE(col%Lnumber(0:Nz))
            col%Lnumber=anomaly%Lnumber
        ENDIF
        col%dx=anomaly%dx
        col%dy=anomaly%dy
    ENDSUBROUTINE

    FUNCTION VERTICAL_DOMAIN_TO_ANOMALY(col) RESULT(anomaly) 
        TYPE(VERTICAL_DOMAIN),INTENT(IN)::col
        TYPE(ANOMALY_TYPE)::anomaly
        INTEGER::Nz
        Nz=col%Nz
        ALLOCATE(anomaly%z(0:Nz))
        ALLOCATE(anomaly%dz(Nz))
        anomaly%dz=col%dz
        anomaly%z=col%z
        IF (ALLOCATED(col%Lnumber)) THEN
            ALLOCATE(anomaly%Lnumber(0:Nz))
            anomaly%Lnumber=col%Lnumber
        ENDIF
        anomaly%Nz=Nz
        anomaly%dx=col%dx
        anomaly%dy=col%dy
    ENDFUNCTION

    FUNCTION ANOMALY_BY_A2O_OPERATOR(rc_op) RESULT(anomaly) 
        TYPE(OPERATOR_A2O),INTENT(IN)::rc_op
        TYPE(ANOMALY_TYPE)::anomaly
        anomaly=VERTICAL_DOMAIN_TO_ANOMALY(rc_op%col)
        anomaly%Nx=rc_op%Nx
        anomaly%Ny_loc=rc_op%Ny_loc
    ENDFUNCTION

    FUNCTION ANOMALY_BY_A2A_OPERATOR(ie_op) RESULT(anomaly) 
        TYPE(OPERATOR_A2A),INTENT(IN)::ie_op
        TYPE(ANOMALY_TYPE)::anomaly
        anomaly=VERTICAL_DOMAIN_TO_ANOMALY(ie_op%col)
        anomaly%Nx=ie_op%Nx
        anomaly%Ny_loc=ie_op%Ny_loc
    ENDFUNCTION

    FUNCTION GET_MPI_DATA(comm,Ny) RESULT(mpi)
        INTEGER(MPI_CTL_KIND),INTENT(IN)::comm 
        INTEGER,OPTIONAL,INTENT(IN)::Ny
        TYPE(MPI_POSITION_TYPE)::mpi
        INTEGER(MPI_CTL_KIND)::comm_size,IERROR,me
        INTEGER::Ny_loc,Ny_offset
        CALL MPI_BARRIER(comm,IERROR);
        CALL MPI_COMM_RANK(comm, me, IERROR)
        CALL MPI_COMM_SIZE(comm,comm_size,IERROR) 
        mpi%comm=comm
        mpi%me=me
        mpi%comm_size=comm_size
        mpi%partner=MODULO(me+comm_size/2,comm_size)
        mpi%master_proc=0
        mpi%real_space=.TRUE.
        IF (PRESENT(Ny))        THEN
            Ny_loc=2*Ny/comm_size
            Ny_offset=me*Ny_loc
            IF (Ny_offset >= Ny) THEN   
                mpi%real_space=.FALSE.
                CALL MPI_COMM_SPLIT(comm,MPI_TWO, me, mpi%real_comm, IERROR)
            ELSE
                mpi%real_space=.TRUE.
                CALL MPI_COMM_SPLIT(comm,MPI_ONE, me, mpi%real_comm, IERROR)
            ENDIF
        ENDIF
    ENDFUNCTION

    SUBROUTINE CALC_FFT_OF_TENSOR_COMPONENT(DFD,mpi,xb,N,Ipy,comp,sx,sy,G)
        TYPE(DistributedFourierData),TARGET,INTENT(INOUT)::DFD
        TYPE(MPI_POSITION_TYPE), INTENT(IN)::mpi
        COMPLEX(REALPARM), INTENT(INOUT)::G(1:, 1:, 1:, 1:, 1:)
        INTEGER, INTENT(IN)::N, xb, Ipy, comp
        COMPLEX(REALPARM), INTENT(IN)::sx, sy
        COMPLEX(REALPARM), POINTER::p_in(:, :, :)
        COMPLEX(REALPARM), POINTER::p_out(:, :, :)
        COMPLEX(REALPARM)::tmp(DFD%Nc), s, ss
        INTEGER::M, Nd3, Nx, l
        INTEGER::Ix, Iy
        INTEGER::NxHalf, xfirst, xlast, Ny_loc
        INTEGER(MPI_CTL_KIND)::proc, recv_start, data_length

        INTEGER(MPI_CTL_KIND)::requests(2),IERROR
        Nx=DFD%Nx/2
        NxHalf=Nx/2
        Nd3=DFD%Nc
        Ny_loc=DFD%Ny_loc
        M=1
        l=MIN(Nd3,N-M+1)
        p_in(1:Nd3,1:Ny_loc,1:2*Nx)=>DFD%field_out
        p_out(1:Nd3,1:Ny_loc,1:2*Nx)=>DFD%field_out
        proc=mpi%partner
        ss=C_ONE
        IF (mpi%real_space) THEN
            xfirst=1
            xlast=NxHalf
            recv_start=NxHalf+1
        ELSE
            recv_start=1
            xfirst=NxHalf+1
            xlast=Nx
            IF (MODULO(NxHalf,2)==1) ss=-C_ONE
        ENDIF
        data_length=Nd3*Ny_loc*NxHalf
        DO
            CALL  MPI_IRECV(p_in(:,:,recv_start:),data_length,MPI_DOUBLE_COMPLEX,proc,proc,&
                &mpi%comm,requests(1),IERROR)
           ! !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Ix,Iy)
           ! !$OMP DO SCHEDULE(GUIDED) 
            DO Ix=1,NxHalf
                DO Iy=1,Ny_loc
                    CALL ZCOPY(l,G(M+xb:,Ipy,comp,Iy,Ix),ONE,p_in(:,Iy,Ix+xfirst-1),ONE)  
                ENDDO
            ENDDO
           ! !$OMP END DO
           ! !$OMP END PARALLEL
            CALL  MPI_ISEND(p_in(:,:,xfirst:),data_length,MPI_DOUBLE_COMPLEX,proc,mpi%me,&
                &mpi%comm,requests(2),IERROR)

            CALL MPI_WAITALL(2, requests,  MPI_STATUSES_IGNORE, IERROR)

           ! !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Ix,Iy)
           ! !$OMP DO SCHEDULE(GUIDED) 
            DO Ix=1,Nx-1
                p_in(:,:,2*Nx-Ix+1)=sx*p_in(:,:,Ix+1)       
            ENDDO
          !  !$OMP END DO
          !  !$OMP END PARALLEL

            p_in(:,:,Nx+1)=C_ZERO
            CALL CalcForwardIETensorFFT(DFD,sy)

          !  !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Ix,Iy)
          !  !$OMP DO SCHEDULE(GUIDED) 
            DO Ix=1,NxHalf
                DO Iy=1,Ny_loc
                    CALL ZCOPY(l,p_out(:,Iy,Ix+xfirst-1),ONE,G(M+xb:,Ipy,comp,Iy,Ix),ONE) 
                ENDDO
            ENDDO
          !  !$OMP END DO
          !  !$OMP END PARALLEL
            DO Iy=1,Ny_loc
                CALL ZCOPY(l,p_out(:,Iy,Nx+1),ONE,tmp,ONE)
                s=ss
                DO Ix=1,NxHalf
                    G(M+xb:M+l-1+xb,Ipy,comp,Iy,Ix)=G(M+xb:M+l-1+xb,Ipy,comp,Iy,Ix)-tmp(1:l)*s
                    s=-s
                ENDDO
            ENDDO
            M=M+l
            IF (M==N+1) EXIT
            l=MIN(Nd3,N-M+1)
        ENDDO
    END SUBROUTINE

    SUBROUTINE GATHER_TIMERS(mpi, message, time_all, time, counter, DETAILED_INFO)
        TYPE(MPI_POSITION_TYPE), INTENT(IN)::mpi
        CHARACTER(LEN=*), INTENT(IN)::message
        REAL(DOUBLEPARM), INTENT(INOUT)::time_all, time(4)
        TYPE(OPERATOR_COUNTER_TYPE), INTENT(INOUT)::counter
        PROCEDURE(PRINT_KERNEL_CALC_TIME), POINTER, OPTIONAL, INTENT(IN)::DETAILED_INFO
        REAL(DOUBLEPARM)::time_min(4), time_max(4), other
        INTEGER(MPI_CTL_KIND)::IERROR
#ifdef internal_timer
        CALL MPI_REDUCE(time, time_min, 4, MPI_DOUBLE, MPI_MIN, mpi%master_proc, mpi%comm, IERROR)
        CALL MPI_REDUCE(time, time_max, 4, MPI_DOUBLE, MPI_MAX, mpi%master_proc, mpi%comm, IERROR)
#endif
        time_all=GetTime()-time_all

#ifdef internal_timer
        IF (mpi%master_proc==mpi%me) THEN
            counter%tensor_calc(COUNTER_ALL)=time_all 
            counter%tensor_calc(COUNTER_WT)=time_max(1) 
            counter%tensor_calc(COUNTER_LIN)=time_max(3) 
            counter%tensor_calc(COUNTER_SQR)=time_max(4) 
            counter%tensor_calc(COUNTER_OTHER)=time_all-SUM(time_max)   
            IF (VERBOSE) THEN
                other=counter%tensor_calc(COUNTER_OTHER)
                IF (PRESENT(DETAILED_INFO))&
                    &  CALL DETAILED_INFO(message,time_all,time_max,time_min,other)
            ENDIF
        ELSE
            counter%tensor_calc(COUNTER_ALL)=time_all 
            counter%tensor_calc(COUNTER_WT)=time(1) 
            counter%tensor_calc(COUNTER_LIN)=time(3) 
            counter%tensor_calc(COUNTER_SQR)=time(4) 
            counter%tensor_calc(COUNTER_OTHER)=time_all-SUM(time)   

        ENDIF
        counter%tensor_calc(COUNTER_ALL)=time_all 
#else
        CALL LOGGER(message)
        CALL PRINT_CALC_TIME(CALC_IE_FULL_TIME,time_all)
        CALL PRINT_BORDER
#endif
    ENDSUBROUTINE
ENDMODULE
