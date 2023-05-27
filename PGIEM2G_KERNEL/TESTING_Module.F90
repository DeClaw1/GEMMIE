MODULE TESTING_MODULE
    USE MPI_SAVELOAD_MODULE
    USE DATA_TYPES_MODULE   
    USE CALC_A2A_TENSOR_MODULE
    USE CALC_A2O_TENSOR_MODULE
    USE OPERATOR_A2A_MODULE
    USE OPERATOR_A2O_MODULE
    USE SOURCES_MODULE
    USE IE_SOLVER_MODULE
    USE PGIEM2G_CHECK_MEMORY
    USE PGIEM2G_LOGGER_MODULE
    USE Timer_Module
    USE UPSCALING_MODULE
    USE GURU_INTERFACE_MODULE
    USE APPLY_PROJECTORS_MODULE 

    USE PGIEM2G_APPLY_OPERATOR_A2O_MODULE
    USE PGIEM2G_APPLY_OPERATOR_A2A_MODULE
    IMPLICIT NONE
CONTAINS

    SUBROUTINE TEST_IE_OP4(ie_op,freq,solver_ctl)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        REAL(REALPARM),INTENT(IN)::freq
        TYPE(SOLVER_CTL_TYPE)::solver_ctl
        CHARACTER(len=256)::message
        COMPLEX(REALPARM),POINTER::fft_buff(:,:,:)
        INTEGER::Nx,Ny,N,K,I,J,I1,I2,Id
        TYPE(C_PTR)::fft_buff_in
        TYPE(C_PTR)::fft_buff_out
        INTEGER(C_INTPTR_T)::buff_len
        INTEGER(MPI_CTL_KIND)::IERROR
        COMPLEX(REALPARM)::a,b
        COMPLEX(REALPARM)::a1,b1
        TYPE(FSON_VALUE), POINTER :: input_data
        REAL(REALPARM),ALLOCATABLE::tmp(:)
        REAL(REALPARM)::LM0,Q0
        PRINT*,ie_op%mpi%me
!        IF (ie_op%mpi%me==0) THEN
            CALL Set_Freq(ie_op%col%bkg,freq)
            CALL CalcIntegralGreenTensor(ie_op)
            !        CALL MPI_BARRIER(ie_op%mpi%comm,IERROR)
        !    CALL DUMP_SINGULARITY(ie_op,solver_ctl%input_data)
            !        CALL CALC_FFT_OF_A2A_KERNEL(ie_op)
            I=0
            DO I1=0,ie_op%col%Py 
                PRINT*
                DO I2=0,I1
                    DO J=LBOUND(ie_op%G_symmP,5), UBOUND(ie_op%G_symmP,5)
                        !           IF (I2==MODULO(I1,2)) THEN
                        DO Id=1,SIZE(ie_op%G_symmP,1)
                            PRINT*,Id, "EXX:",I1,I2,J, (ie_op%G_symmP(Id,0,I,S_EXX,J,:))!,&
                            PRINT*,Id, "EXY:",I1,I2,J, (ie_op%G_symmP(Id,0,I,S_EXY,J,:))!,&
                            PRINT*,Id, "EYY:",I1,I2,J, (ie_op%G_symmP(Id,0,I,S_EYY,J,:))!,&
                            PRINT*,Id, "EZZ:",I1,I2,J, (ie_op%G_symmP(Id,0,I,S_EZZ,J,:))!,&
                        ENDDO
                        DO Id=1,SIZE(ie_op%G_asymP,1)
                            PRINT*,Id, 1, "EXZ:",I1,I2,J, (ie_op%G_asymP(Id,1,0,I,A_EXZ,J,:))!,&
                            PRINT*,Id, 1, "EYZ:",I1,I2,J, (ie_op%G_asymP(Id,1,0,I,A_EYZ,J,:))!,&
                            IF (SIZE(ie_op%G_asymP,1)>1 ) THEN
                                PRINT*,Id, 2, "EXZ:",I1,I2,J, (ie_op%G_asymP(Id,2,0,I,A_EXZ,J,:))!,&
                                PRINT*,Id, 2, "EYZ:",I1,I2,J, (ie_op%G_asymP(Id,2,0,I,A_EYZ,J,:))!,&
                            ENDIF
                        ENDDO
                        !   & ABS(ie_op%G_symmP(1,0,I,S_EZZ,J-1,0))
                        !               ENDIF
                        !           IF (I2==I1) THEN
                        !                   PRINT*,"EXX:",I1,I2,J-1, (ie_op%G_symmP(1,0,I,S_EXX,J-1,:))!,&
                        !                   & ABS(ie_op%G_symmP(1,0,I,S_EZZ,J-1,0))
                        !               ENDIF
                        !            PRINT*,"EXX:",I,ABS(ie_op%G_symmP(1,0,I,S_EXX,:,:))

                    ENDDO
                    I=I+1
                ENDDO
            ENDDO
!        ENDIF

        PRINT*,ie_op%mpi%me,"done"
    ENDSUBROUTINE
    SUBROUTINE TEST_IE_OP(ie_op,freq,solver_ctl)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        REAL(REALPARM),INTENT(IN)::freq
        TYPE(SOLVER_CTL_TYPE)::solver_ctl
        CHARACTER(len=256)::message
        COMPLEX(REALPARM),POINTER::fft_buff(:,:,:)
        INTEGER::Nx,Ny,N,K,I,J,I1,I2,Id
        TYPE(C_PTR)::fft_buff_in
        TYPE(C_PTR)::fft_buff_out
        INTEGER(C_INTPTR_T)::buff_len
        INTEGER(MPI_CTL_KIND)::IERROR
        COMPLEX(REALPARM)::a,b
        COMPLEX(REALPARM)::a1,b1
        TYPE(FSON_VALUE), POINTER :: input_data
        REAL(REALPARM),ALLOCATABLE::tmp(:)
        REAL(REALPARM)::LM0,Q0
        CALL Set_Freq(ie_op%col%bkg,freq)
        CALL CalcIntegralGreenTensor(ie_op)
        CALL MPI_BARRIER(ie_op%mpi%comm,IERROR)
        CALL DUMP_SINGULARITY(ie_op,solver_ctl%input_data)
        !        CALL CALC_FFT_OF_A2A_KERNEL(ie_op)
        IF (ie_op%mpi%me==0) THEN
            I=0
            DO I1=0,ie_op%col%Py 
                PRINT*
                DO I2=0,I1
                    DO J=1,SIZE(ie_op%G_symmP,5)
                        !           IF (I2==MODULO(I1,2)) THEN
                        DO Id=1,SIZE(ie_op%G_symmP,1)
                            PRINT*,Id, "EXX:",I1,I2,J-1, (ie_op%G_symmP(Id,0,I,S_EXX,J-1,:))!,&
                            PRINT*,Id, "EYY:",I1,I2,J-1, (ie_op%G_symmP(Id,0,I,S_EYY,J-1,:))!,&
                            PRINT*,Id, "EZZ:",I1,I2,J-1, (ie_op%G_symmP(Id,0,I,S_EZZ,J-1,:))!,&
                        ENDDO
                        !   & ABS(ie_op%G_symmP(1,0,I,S_EZZ,J-1,0))
                        !               ENDIF
                        !           IF (I2==I1) THEN
                        !                   PRINT*,"EXX:",I1,I2,J-1, (ie_op%G_symmP(1,0,I,S_EXX,J-1,:))!,&
                        !                   & ABS(ie_op%G_symmP(1,0,I,S_EZZ,J-1,0))
                        !               ENDIF
                        !            PRINT*,"EXX:",I,ABS(ie_op%G_symmP(1,0,I,S_EXX,:,:))

                    ENDDO
                    I=I+1
                ENDDO
            ENDDO
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE TEST_IE_OP3(ie_op,freq,solver_ctl)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        REAL(REALPARM),INTENT(IN)::freq
        TYPE(SOLVER_CTL_TYPE)::solver_ctl
        CHARACTER(len=256)::message
        COMPLEX(REALPARM),POINTER::fft_buff(:,:,:)
        INTEGER::Nx,Ny,N,K,I,J,I1,I2
        TYPE(C_PTR)::fft_buff_in
        TYPE(C_PTR)::fft_buff_out
        INTEGER(C_INTPTR_T)::buff_len
        INTEGER(MPI_CTL_KIND)::IERROR
        COMPLEX(REALPARM)::a,b
        COMPLEX(REALPARM)::a1,b1
        TYPE(FSON_VALUE), POINTER :: input_data
        REAL(REALPARM),ALLOCATABLE::tmp(:)
        REAL(REALPARM)::LM0,Q0
        CALL Set_Freq(ie_op%col%bkg,freq)
        CALL CalcIntegralGreenTensor(ie_op)
        !        CALL CALC_FFT_OF_A2A_KERNEL(ie_op)
        CALL MPI_BARRIER(ie_op%mpi%comm,IERROR)
#ifndef _VERSION
#define _VERSION 0
#endif               
        CALL  PRINT_TENSOR_COMPONENT(ie_op%G_symmP,1,_VERSION+ie_op%mpi%me)
        CALL  PRINT_TENSOR_COMPONENT(ie_op%G_symmP,2,_VERSION+ie_op%mpi%me)
        CALL  PRINT_TENSOR_COMPONENT(ie_op%G_symmP,4,_VERSION+ie_op%mpi%me)

    ENDSUBROUTINE
    SUBROUTINE TEST_IE_OP2(ie_op,freq,solver_ctl)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        REAL(REALPARM),INTENT(IN)::freq
        TYPE(SOLVER_CTL_TYPE)::solver_ctl
        CHARACTER(len=256)::message
        COMPLEX(REALPARM),POINTER::fft_buff(:,:,:)
        INTEGER::Nx,Ny,N,K,I,J,I1,I2,J1,J2
        TYPE(C_PTR)::fft_buff_in
        TYPE(C_PTR)::fft_buff_out
        INTEGER(C_INTPTR_T)::buff_len
        INTEGER(MPI_CTL_KIND)::IERROR
        COMPLEX(REALPARM)::a(SIZE(ie_op%G_symmP,6))
        COMPLEX(REALPARM)::a1,b1
        TYPE(FSON_VALUE), POINTER :: input_data
        REAL(REALPARM),ALLOCATABLE::tmp(:)
        REAL(REALPARM)::LM0,Q0
        INTEGER,PARAMETER::MMM=2
        REAL(REALPARM)::T(0:ie_op%col%Py,0:ie_op%col%Py,1:MMM)
        CALL Set_Freq(ie_op%col%bkg,freq)
        CALL CalcIntegralGreenTensor(ie_op)
        CALL MPI_BARRIER(ie_op%mpi%comm,IERROR)
        CALL INITILIZE_PROJECTORS 

        CALL NESTED_PROJECTION_COEFFICIENTS_MERGE(ie_op%col%Py,ie_op%col%Py,MMM,T)

        !        CALL CALC_FFT_OF_A2A_KERNEL(ie_op)
        IF (ie_op%mpi%me==0) THEN
            CALL APPLY_PROJECTION_TO_GXX_ALONG_Y_MERGE(ie_op,T)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE TEST_RC_OP(rc_op,freq)
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        REAL(REALPARM),INTENT(IN)::freq
        INTEGER:: Ix, Iy, Iz
        CALL Set_Freq(rc_op%col%bkg,freq)
        CALL CalcRecalculationGreenTensor(rc_op)
        DO Iz=1,SIZE(rc_op%G_E,1)
            DO Ix=LBOUND(rc_op%G_E,4), UBOUND(rc_op%G_E,4)
                DO Iy=LBOUND(rc_op%G_E,5), UBOUND(rc_op%G_E,5)
                    PRINT*, "REXX",  Iz, Ix,Iy, (rc_op%G_E(Iz,1,REXX,Ix,Iy))
                    PRINT*, "REXY",  Iz, Ix,Iy, (rc_op%G_E(Iz,1,REXY,Ix,Iy))
                    PRINT*, "REYY",  Iz, Ix,Iy, (rc_op%G_E(Iz,1,REYY,Ix,Iy))
                    PRINT*, "REXZ",  Iz, Ix,Iy, (rc_op%G_E(Iz,1,REXZ,Ix,Iy))
                    PRINT*, "REZX",  Iz, Ix,Iy, (rc_op%G_E(Iz,1,REZX,Ix,Iy))
                    PRINT*, "REYZ",  Iz, Ix,Iy, (rc_op%G_E(Iz,1,REYZ,Ix,Iy))
                    PRINT*, "REZY",  Iz, Ix,Iy, (rc_op%G_E(Iz,1,REZY,Ix,Iy))
                    PRINT*
                    PRINT*, "RHXX",  Iz, Ix,Iy, (rc_op%G_H(Iz,1,RHXX,Ix,Iy))
                    PRINT*, "RHXY",  Iz, Ix,Iy, (rc_op%G_H(Iz,1,RHXY,Ix,Iy))
                    PRINT*, "RHYY",  Iz, Ix,Iy, (rc_op%G_H(Iz,1,RHYY,Ix,Iy))
                    PRINT*, "RHXZ",  Iz, Ix,Iy, (rc_op%G_H(Iz,1,RHXZ,Ix,Iy))
                    PRINT*, "RHZX",  Iz, Ix,Iy, (rc_op%G_H(Iz,1,RHZX,Ix,Iy))
                    PRINT*, "RHYZ",  Iz, Ix,Iy, (rc_op%G_H(Iz,1,RHYZ,Ix,Iy))
                    PRINT*, "RHZY",  Iz, Ix,Iy, (rc_op%G_H(Iz,1,RHZY,Ix,Iy))
                    PRINT*
                ENDDO
            ENDDO
        ENDDO


    ENDSUBROUTINE

    SUBROUTINE TEST_DFT(ie_op)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        CHARACTER(len=256)::message
        REAL(REALPARM),ALLOCATABLE::tmp(:,:,:)
        COMPLEX(REALPARM),POINTER::fft_buff(:,:,:)
        INTEGER::Nx,Ny,N,K,I
        TYPE(C_PTR)::fft_buff_in
        TYPE(C_PTR)::fft_buff_out
        INTEGER(C_INTPTR_T)::buff_len
        CALL IDENTITY_OP(ie_op)
        ALLOCATE(tmp(1:2*ie_op%Nx,1:ie_op%Ny_loc,1:3))
        CALL RANDOM_NUMBER(tmp)
        fft_buff(1:2*ie_op%Nx,1:ie_op%Ny_loc,1:3)=>ie_op%DFD%field_in
        fft_buff=tmp
        fft_buff(ie_op%Nx+1:,:,:)=C_ZERO
        IF (.NOT. ie_op%real_space) fft_buff=C_ZERO
        N=ie_op%Nx*ie_op%Ny*4
        CALL MULT_IE_OP(ie_op)
        fft_buff(1:2*ie_op%Nx,1:ie_op%Ny_loc,1:3)=>ie_op%DFD%field_in
        IF (ie_op%real_space) THEN
            DO I=1,ie_op%Ny_loc
                PRINT*,ie_op%mpi%me,ABS(tmp(1:ie_op%Nx,I,1)-fft_buff(1:ie_op%Nx,I,1)/N)
            ENDDO
        ENDIF

    ENDSUBROUTINE
    SUBROUTINE IDENTITY_OP(ie_op)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        ie_op%G_symmP=C_ZERO
        ie_op%G_asymP=C_ZERO
        IF (ie_op%Ny_offset==0) THEN
            ie_op%G_symmP(1,0,0,S_EXX,0,0)=C_ONE
            ie_op%G_symmP(1,0,0,S_EYY,0,0)=C_ONE
            ie_op%G_symmP(1,0,0,S_EZZ,0,0)=C_ONE
        ENDIF
        CALL CALC_FFT_OF_A2A_KERNEL(ie_op)

    ENDSUBROUTINE

    SUBROUTINE APPLY_PROJECTION_TO_GXX_ALONG_Y_MERGE(ie_op,Ty)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        REAL(REALPARM),INTENT(IN)::Ty(0:,0:,0:)
        INTEGER::Py1
        INTEGER::Py2,Ly
        INTEGER::Jr,Js
        INTEGER::Jpr1,Jpr2
        INTEGER::Iy1,Iy2,I
        INTEGER::Ips1,Ips2,Ip
        INTEGER::sgI,sgIp
        INTEGER::sg
        COMPLEX(REALPARM)::S(SIZE(ie_op%G_symmP,6)),ALPHA,BETA,ZEROF
        Py1=SIZE(Ty,1)-1
        Py2=SIZE(Ty,2)-1
        Ly=SIZE(Ty,3)
        S=C_ZERO
        DO Jr=0,SIZE(ie_op%G_symmP,5)/Ly-1
            DO Jpr1=0,Py1
                DO Jpr2=0,Jpr1
                    S=C_ZERO
                    BETA=((R_TWO*Jpr1+R_ONE)*(R_TWO*Jpr2+R_ONE))
                    DO Iy1=0,Ly-1
                        DO Iy2=0,Ly-1
                            I=Jr*Ly+Iy2-Iy1
                            sgI=SIGN(ONE,I)
                            I=ABS(I)
                            DO Ips1=0,Py2
                                DO Ips2=0,Py2
                                    Ip=GET_NAIVE_INDEX(Ips1,Ips2)
                                    sg=SIGN_P(sgI,Ips1,Ips2)
                                    ALPHA=Ly*((R_TWO*Ips1+R_ONE)*(R_TWO*Ips2+R_ONE))/BETA
                                    ZEROF=ZEROISEG(I,MAX(Ips1,Ips2))
                                    S=S+sg*ALPHA*ZEROF*&
                                        &ie_op%G_symmP(1,0,Ip,S_EXX,I,:)&
                                        &*Ty(Jpr1,Ips1,Iy1)&
                                        &*Ty(Jpr2,Ips2,Iy2)
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                    IF (Jpr2==MODULO(Jpr1,2)) PRINT*,Jr,Jpr1,Jpr2,ABS(S)    
                    IF (Jpr2==Jpr1) PRINT*,Jr,Jpr1,Jpr2,ABS(S)  
                ENDDO
            ENDDO
            !       PRINT*,
        ENDDO
    ENDSUBROUTINE

    FUNCTION GET_NAIVE_INDEX(Ip1,Ip2) RESULT(Ip)
        INTEGER,INTENT(IN)::Ip1,Ip2
        INTEGER::Ip
        INTEGER::J1,J2
        J1=MAX(Ip1,Ip2)
        J2=MIN(Ip1,Ip2)
        Ip=J2+(J1*(J1+1))/2
    ENDFUNCTION

    FUNCTION SIGN_P(sgI,Ip1,Ip2) RESULT (sg)
        INTEGER,INTENT(IN)::sgI,Ip1,Ip2
        INTEGER::sg
        IF (MODULO(Ip1+Ip2,2)==0) THEN
            sg=ONE
        ELSEIF (Ip1>Ip2) THEN
            sg=sgI
        ELSE
            sg=-sgI
        ENDIF
    ENDFUNCTION

    FUNCTION ZEROISEG(I,Ip) RESULT (RES)
        INTEGER,INTENT(IN)::I,Ip
        COMPLEX(REALPARM)::RES
        RES=C_ONE
        !       IF (I==2 .AND. Ip>5) RES=C_ZERO
    ENDFUNCTION


    SUBROUTINE DUMP_SINGULARITY(ie_op,input_data)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER(len=:), ALLOCATABLE::fname
        INTEGER::fd
        COMPLEX(REALPARM),POINTER::G(:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::Gout(:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER:: ptr(:)
        COMPLEX(REALPARM),POINTER:: ptr_symm(:)
        COMPLEX(REALPARM),POINTER:: ptr_asym(:)
        INTEGER::Ipy,Ly,Lpx,Lmx,Lx,Ic,N,Nc,Nd
        CALL FSON_GET(input_data, "DumpFile",fname)
        Nd=ie_op%col%Nd

        Lx=ie_op%Lx
        Ly=ie_op%Ly
        Lpx=CALC_SAME_SIGN_LENGTH(ie_op%col%Px)
        Lmx=CALC_DIFF_SIGN_LENGTH(ie_op%col%Px)

        Nc=(Nd*(Nd+1))/2
        N=Nc*Lx
        fd=89
        IF (ie_op%mpi%me==0) THEN
            CALL C_F_POINTER(ie_op%cptrs%kernel,ptr,(/ie_op%cptrs%kernel_length/))
            ptr_symm=>ptr(SIZE(ie_op%G_asymP)+1:)
            G(1:N,1:Ly,1:4,1:ie_op%Ny_loc,1:ie_op%NxHalf)=>ptr_symm
            Gout(1:Nc,1:Lx,1:Ly,1:4,1:ie_op%Ny_loc,1:ie_op%NxHalf)=>ptr_symm
            CALL REPACK_TENSOR(G,Nc,Lpx,Lx,Ly,4,ie_op,Gout)
            ptr_asym=>ptr
            OPEN(UNIT = fd,STATUS='replace',FILE=trim(fname)//'_symm.bin',form='unformatted',access="stream")
            WRITE(UNIT=FD) 0
            WRITE(UNIT=FD) SHAPE(ie_op%G_symmP(:,:,:,:,:,:))
            WRITE(UNIT=FD) ie_op%G_symmP(:,:,:,:,:,:)
            CLOSE(fd)

            !                        PRINT*,"QQQQQ",Gout(Lx,Lx,Lx,:,1,1)
            ptr_asym=>ptr
            Nc=Nd*Nd
            N=Nc*Lx
            G(1:N,1:Ly,1:2,1:ie_op%Ny_loc,1:ie_op%NxHalf)=>ptr_asym
            Gout(1:Nc,1:Lx,1:Ly,1:2,1:ie_op%Ny_loc,1:ie_op%NxHalf)=>ptr_asym

            CALL REPACK_TENSOR(G,Nc,Lpx,Lx,Ly,2,ie_op,Gout)
            OPEN(UNIT = fd,STATUS='replace',FILE=trim(fname)//'_asym.bin',form='unformatted',access="stream")
            WRITE(UNIT=FD) SHAPE(ie_op%G_asymP(:,:,:,:,:,:,:))
            WRITE(UNIT=FD) ie_op%G_asymP(:,:,:,:,:,:,:)
            CLOSE(fd)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE TEST_S2A(solver_ctl)
        TYPE(SOLVER_CTL_TYPE), INTENT(IN)::solver_ctl

        TYPE(Operator_A2A)::ie_op
        CHARACTER(len=256)::message
        TYPE (ANOMALY_TYPE) ::anomaly,  src
        TYPE (BKG_DATA_TYPE)::bkg
        TYPE(POL_ORDER_TYPE):: P
        INTEGER (MPI_CTL_KIND) :: comm
        comm=MPI_COMM_WORLD
        CALL LoadBackground(bkg,comm,solver_ctl%input_data)
        CALL LoadAnomalyShape(anomaly,bkg,comm,solver_ctl%input_data)

        CALL LOAD_POLYNOMIAL_DATA(solver_ctl%input_data, p)

        CALL LOAD_DOMAIN_SHAPE(src, "Source Domain", comm, solver_ctl%input_data)

        CALL PREPARE_OPERATOR_S2A(ie_op, src,  anomaly, bkg, P, comm,&
            .TRUE.)

        CALL Set_Freq(ie_op%col%bkg, 1d0)
        

        CALL CALC_SRC_TO_ANOMALY_TENSOR(src, ie_op)
        PRINT*, ie_op%mpi%me, "tensor computed"
        CALL CALC_FFT_OF_A2A_KERNEL(ie_op)
    PRINT*,ie_op%mpi%me,"done"
ENDSUBROUTINE

ENDMODULE
