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

MODULE PGIEM2G_APPLY_OPERATOR_A2A_MODULE 
    USE CONST_MODULE
    USE FFTW3
    USE MPI_MODULE
    USE DATA_TYPES_MODULE
    USE OPERATOR_A2A_MODULE 
    USE POLYNOMIAL_UTILITIES_MODULE
    USE FIELDS_AND_CURRENTS_MODULE
    USE Timer_Module 
    USE PGIEM2G_LOGGER_MODULE
    IMPLICIT NONE
    PRIVATE

    !For integral equation kernel!

    INTERFACE APPLY_IE_OP
        MODULE PROCEDURE APPLY_PRECOND, APPLY_IE_ZEROS
    END INTERFACE

    LOGICAL, PUBLIC,  PARAMETER :: APPLY_TO_CURRENT=.TRUE.
    LOGICAL, PUBLIC,  PARAMETER :: APPLY_TO_FIELD=.NOT. APPLY_TO_CURRENT

    PUBLIC:: APPLY_IE_OP,APPLY_PRECOND, APPLY_IE_ZEROS,APPLY_GREENS_OPERATOR

    PUBLIC :: APPLY_SRC_TO_ANOMALY_OPERATOR

    PUBLIC:: MULT_IE_OP

!#define only_lat

CONTAINS

    SUBROUTINE APPLY_PRECOND(ie_op,v_in,v_out)
        TYPE(Operator_A2A),TARGET,INTENT(INOUT)::ie_op
        COMPLEX(REALPARM),TARGET,INTENT(IN)::v_in(:)
        COMPLEX(REALPARM),TARGET,INTENT(INOUT)::v_out(:)
        COMPLEX(REALPARM),POINTER::field_in(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::field_out(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::fft_buff(:,:,:,:,:,:,:)

        COMPLEX(REALPARM),POINTER::Acx(:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::Acy(:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::Acz(:,:,:,:,:,:)
        COMPLEX(REALPARM)::Ac(3,0:ie_op%col%Pz,0:ie_op%col%Px,0:ie_op%col%Py)
        REAL(REALPARM)::S
        REAL(8)::time1,time2
        INTEGER ::Ix,Iy,Iz,Ic,N
        INTEGER ::Px,Py,Pz,Nz
        INTEGER ::Ipx,Ipy,Ipz
        time1=GetTime()
        Px=ie_op%col%Px
        Py=ie_op%col%Py
        Pz=ie_op%col%Pz
        Nz=ie_op%col%Nz
        field_in(1:3,0:Pz,0:Px,0:Py,1:ie_op%Nx,1:ie_op%Ny_loc,1:Nz)=>v_in
        field_out(1:3,0:Pz,0:Px,0:Py,1:ie_op%Nx,1:ie_op%Ny_loc,1:Nz)=>v_out
        fft_buff(1:2*ie_op%Nx,1:ie_op%Ny_loc,0:Pz,1:Nz,0:Px,0:Py,1:3)=>ie_op%DFD%field_in
        IF ( .NOT.  ie_op%UPSCALING) THEN
            !$OMP PARALLEL DEFAULT(SHARED),PRIVATE(Ix,Iz,Iy,Ipx,Ipy,Ipz,Ic)
#if ( !defined(IBM_Bluegene)  &&   !defined(SX_ACE)  )
            !$OMP DO SCHEDULE(GUIDED) COLLAPSE(7)
#else
            !$OMP DO SCHEDULE(GUIDED) 
#endif
            DO Ic=EX,EZ
                DO Ipy=0,Py
                    DO Ipx=0,Px
                        DO Ipz=0,Pz
                            DO Iz=1,Nz
                                DO Iy=1,ie_op%Ny_loc
                                    DO Ix=1,ie_op%Nx
                                        fft_buff(Ix,Iy,Ipz,Iz,Ipx,Ipy,Ic)=&
                                            &FIELD_TO_CURRENT(field_in(:,:,:,:,Ix,Iy,Iz),&
                                            &ie_op%csigb(Iz),ie_op%sqsigb(Iz),&
                                            &ie_op%csiga(Ix,Iy,Iz),&
                                            &Ic,Ipz,Ipx,Ipy,&
                                            &ie_op%col%sqdz(Iz))
                                    ENDDO
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
        ELSE
            DO Iz=1,Nz
                DO Iy=1,ie_op%Ny_loc
                    DO Ix=1,ie_op%Nx
                        fft_buff(Ix,Iy,:,Iz,:,:,:)=&
                            &FIELD_TO_CURRENT(field_in(:,:,:,:,Ix,Iy,Iz),&
                            &ie_op%sqsigb(Iz),ie_op%GammaT(:,:,Iz,Ix,Iy),&
                            &ie_op%col%pnorm,&
                            &ie_op%col%sqdz(Iz))
                    ENDDO
                ENDDO
            ENDDO
        ENDIF

        fft_buff(ie_op%Nx+1:,:,:,:,:,:,:)=C_ZERO

        CALL    MULT_IE_OP(ie_op)

        field_in(1:3,0:Pz,0:Px,0:Py,1:ie_op%Nx,1:ie_op%Ny_loc,1:Nz)=>v_in
        field_out(1:3,0:Pz,0:Px,0:Py,1:ie_op%Nx,1:ie_op%Ny_loc,1:Nz)=>v_out
        fft_buff(1:2*ie_op%Nx,1:ie_op%Ny_loc,0:Pz,1:Nz,0:Px,0:Py,1:3)=>ie_op%DFD%field_in

        Acx(1:,1:,0:,1:,0:,0:)=>fft_buff(:,:,:,:,:,:,1)
        Acy(1:,1:,0:,1:,0:,0:)=>fft_buff(:,:,:,:,:,:,2)
        Acz(1:,1:,0:,1:,0:,0:)=>fft_buff(:,:,:,:,:,:,3)
        N=4*ie_op%Nx*ie_op%Ny
        !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Iy,Ix,Iz,Ac,S,Ipy,Ipx,Ipz)
#if ( !defined(IBM_Bluegene)  &&   !defined(SX_ACE))
        !$OMP DO SCHEDULE(GUIDED) COLLAPSE(3)
#else
        !$OMP DO SCHEDULE(GUIDED) 
#endif
        DO Iz=1,Nz
            DO Iy=1,ie_op%Ny_loc
                DO Ix=1,ie_op%Nx

                    DO Ipy=0,Py
                        DO Ipx=0,Px
                            DO Ipz=0,Pz
                                Ac(EX,Ipz,Ipx,Ipy)=fft_buff(Ix,Iy,Ipz,Iz,Ipx,Ipy,1)
                                Ac(EY,Ipz,Ipx,Ipy)=fft_buff(Ix,Iy,Ipz,Iz,Ipx,Ipy,2)
                                Ac(EZ,Ipz,Ipx,Ipy)=fft_buff(Ix,Iy,Ipz,Iz,Ipx,Ipy,3)
                            ENDDO
                        ENDDO
                    ENDDO

                    S=SQRT(ie_op%col%dz(Iz))*N
                    IF ( .NOT.  ie_op%UPSCALING) THEN
                        field_out(:,:,:,:,Ix,Iy,Iz)=CURRENT_TO_FIELD(Ac,field_in(:,:,:,:,Ix,Iy,Iz),&
                            &ie_op%csigb(Iz),ie_op%sqsigb(Iz),&
                            &ie_op%csiga(Ix,Iy,Iz),S)
                    ELSE
                        field_out(:,:,:,:,Ix,Iy,Iz)=CURRENT_TO_FIELD(Ac,field_in(:,:,:,:,Ix,Iy,Iz),&
                            &ie_op%sqsigb(Iz),ie_op%col%pnorm,&
                            &ie_op%GammaT(:,:,Iz,Ix,Iy),S)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        !$OMP END DO
        !$OMP END PARALLEL
        time2=GetTime()
        ie_op%counter%apply=ie_op%counter%apply+time2-time1
    END SUBROUTINE

    SUBROUTINE APPLY_GREENS_OPERATOR(ie_op,field_in,field_out, E_or_J)
        TYPE(Operator_A2A),TARGET,INTENT(INOUT)::ie_op
        COMPLEX(REALPARM),INTENT(IN),POINTER::field_in(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),INTENT(IN),POINTER::field_out(:,:,:,:,:,:,:)
        LOGICAL, OPTIONAL, INTENT(IN) :: E_or_J
        IF (ie_op%real_space)   THEN
            IF (PRESENT(E_or_J)) THEN
                CALL APPLY_GREENS_OPERATOR_MAIN(ie_op,field_in,field_out, E_or_J)
            ELSE
                CALL APPLY_GREENS_OPERATOR_MAIN(ie_op,field_in,field_out)
            ENDIF
        ELSE    
            CALL APPLY_IE_ZEROS(ie_op)
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE APPLY_SRC_TO_ANOMALY_OPERATOR(ie_op,field_in,field_out)
        TYPE(Operator_A2A),TARGET,INTENT(INOUT)::ie_op
        COMPLEX(REALPARM),INTENT(IN),POINTER::field_in(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),INTENT(IN),POINTER::field_out(:,:,:,:,:,:,:)
        IF (ie_op%real_space)   THEN
            CALL APPLY_SRC_TO_ANOMALY_OPERATOR_MAIN(ie_op,field_in,field_out)
        ELSE    
            CALL APPLY_IE_ZEROS(ie_op)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE APPLY_GREENS_OPERATOR_MAIN(ie_op, field_in, field_out, E_or_J)
        TYPE(Operator_A2A),TARGET,INTENT(INOUT)::ie_op
        COMPLEX(REALPARM),INTENT(IN),POINTER::field_in(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),INTENT(IN),POINTER::field_out(:,:,:,:,:,:,:)
        LOGICAL, INTENT(IN), OPTIONAL :: E_or_J
        REAL(8)::time1,time2
        time1=GetTime()
        IF (PRESENT(E_or_J)) THEN
            IF (E_or_J .EQV. APPLY_TO_CURRENT) THEN
                CALL LOAD_CURRENT_TO_FFT_BUFFER(ie_op, field_in )
            ELSE
                CALL LOAD_FIELD_TO_FFT_BUFFER(ie_op, field_in )
            ENDIF
        ELSE
            CALL LOAD_CURRENT_TO_FFT_BUFFER(ie_op, field_in )
        ENDIF

        CALL    MULT_IE_OP(ie_op)
        CALL GET_FIELD_FROM_FFT_BUFFER(ie_op, field_out)
        time2=GetTime()
        ie_op%counter%apply=ie_op%counter%apply+time2-time1
    END SUBROUTINE

    SUBROUTINE LOAD_CURRENT_TO_FFT_BUFFER(ie_op, field_in )
        TYPE(Operator_A2A),TARGET,INTENT(INOUT)::ie_op
        COMPLEX(REALPARM),INTENT(IN),POINTER::field_in(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::fft_buff(:,:,:,:,:,:,:)
        INTEGER ::Ix,Iy,Iz,Ic
        INTEGER ::Px,Py,Pz,Nz
        INTEGER ::Ipx,Ipy,Ipz
        Px=ie_op%col%Px
        Py=ie_op%col%Py
        Pz=ie_op%col%Pz
        Nz=ie_op%col%Nz
        fft_buff(1:2*ie_op%Nx,1:ie_op%Ny_loc,0:Pz,1:Nz,0:Px,0:Py,1:3)=>ie_op%DFD%field_in
        !$OMP PARALLEL DEFAULT(SHARED),PRIVATE(Ix,Iz,Iy,Ipx,Ipy,Ipz,Ic)
#if ( !defined(IBM_Bluegene)  &&   !defined(SX_ACE))
        !$OMP DO SCHEDULE(GUIDED) COLLAPSE(7)
#else
        !$OMP DO SCHEDULE(GUIDED) 
#endif
        DO Ic=EX,EZ
            DO Ipy=0,Py
                DO Ipx=0,Px
                    DO Ipz=0,Pz
                        DO Iz=1,Nz
                            DO Iy=1,ie_op%Ny_loc
                                DO Ix=1,ie_op%Nx
                                    fft_buff(Ix,Iy,Ipz,Iz,Ipx,Ipy,Ic)=&
                                        field_in(Ic,Ipz,Ipx,Ipy,Ix,Iy,Iz)
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
        !$OMP END DO
        !$OMP END PARALLEL
        fft_buff(ie_op%Nx+1:,:,:,:,:,:,:)=C_ZERO
    ENDSUBROUTINE

    SUBROUTINE LOAD_FIELD_TO_FFT_BUFFER(ie_op, field_in )
        TYPE(Operator_A2A),TARGET,INTENT(INOUT)::ie_op
        COMPLEX(REALPARM),INTENT(IN),POINTER::field_in(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::fft_buff(:,:,:,:,:,:,:)
        INTEGER ::Ix,Iy,Iz,Ic
        INTEGER ::Px,Py,Pz,Nz
        INTEGER ::Ipx,Ipy,Ipz
        COMPLEX(REALPARM) :: dsig
        Px=ie_op%col%Px
        Py=ie_op%col%Py
        Pz=ie_op%col%Pz
        Nz=ie_op%col%Nz
        fft_buff(1:2*ie_op%Nx,1:ie_op%Ny_loc,0:Pz,1:Nz,0:Px,0:Py,1:3)=>ie_op%DFD%field_in
        !$OMP PARALLEL DEFAULT(SHARED),PRIVATE(Ix,Iz,Iy,Ipx,Ipy,Ipz,Ic, dsig)
#if ( !defined(IBM_Bluegene)  &&   !defined(SX_ACE))
        !$OMP DO SCHEDULE(GUIDED) COLLAPSE(7)
#else
        !$OMP DO SCHEDULE(GUIDED) 
#endif
        DO Ic=EX,EZ
            DO Ipy=0,Py
                DO Ipx=0,Px
                    DO Ipz=0,Pz
                        DO Iz=1,Nz
                            DO Iy=1,ie_op%Ny_loc
                                DO Ix=1,ie_op%Nx
                                    dsig=ie_op%csiga(Ix, Iy, Iz)-ie_op%csigb(Iz)
                                    fft_buff(Ix,Iy,Ipz,Iz,Ipx,Ipy,Ic)=&
                                        field_in(Ic,Ipz,Ipx,Ipy,Ix,Iy,Iz)*dsig
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
        !$OMP END DO
        !$OMP END PARALLEL
        fft_buff(ie_op%Nx+1:,:,:,:,:,:,:)=C_ZERO
    ENDSUBROUTINE

    SUBROUTINE GET_FIELD_FROM_FFT_BUFFER(ie_op, field_out)
        TYPE(Operator_A2A),TARGET,INTENT(INOUT)::ie_op
        COMPLEX(REALPARM),INTENT(IN),POINTER::field_out(:,:,:,:,:,:,:)

        COMPLEX(REALPARM),POINTER::fft_buff(:,:,:,:,:,:,:)
        REAL(REALPARM)::S,Sn
        INTEGER ::Ix,Iy,Iz,Ic,N
        INTEGER ::Px,Py,Pz,Nz
        INTEGER ::Ipx,Ipy,Ipz
        Px=ie_op%col%Px
        Py=ie_op%col%Py
        Pz=ie_op%col%Pz
        Nz=ie_op%col%Nz

        fft_buff(1:2*ie_op%Nx,1:ie_op%Ny_loc,0:Pz,1:Nz,0:Px,0:Py,1:3)=>ie_op%DFD%field_in

        N=4*ie_op%Nx*ie_op%Ny

        !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Iy,Ix,Iz,Sn,S,Ipy,Ipx,Ipz)
#if ( !defined(IBM_Bluegene)  &&   !defined(SX_ACE))
        !$OMP DO SCHEDULE(GUIDED) COLLAPSE(3)
#else
        !$OMP DO SCHEDULE(GUIDED) 
#endif
        DO Iz=1,Nz
            DO Iy=1,ie_op%Ny_loc
                DO Ix=1,ie_op%Nx

                    S=ie_op%col%dz(Iz)*N
                    DO Ipy=0,Py
                        DO Ipx=0,Px
                            DO Ipz=0,Pz
                                Sn=S/((R_TWO*Ipz+1)*(R_TWO*Ipx+1)*(R_TWO*Ipy+1))
                                DO Ic=1,3
                                    field_out(Ic,Ipz,Ipx,Ipy,Ix,Iy,Iz)=&
                                        &fft_buff(Ix,Iy,Ipz,Iz,Ipx,Ipy,Ic)/Sn
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO


                ENDDO
            ENDDO
        ENDDO
        !$OMP END DO
        !$OMP END PARALLEL
    END SUBROUTINE

    SUBROUTINE APPLY_SRC_TO_ANOMALY_OPERATOR_MAIN(ie_op,field_in,field_out)
        TYPE(Operator_A2A),TARGET,INTENT(INOUT)::ie_op
        COMPLEX(REALPARM), INTENT(IN), POINTER::field_in(:,:,:,:,:,:,:)
        COMPLEX(REALPARM), INTENT(IN), POINTER::field_out(:,:,:,:,:,:,:)

        COMPLEX(REALPARM),POINTER::fft_buff(:,:,:,:,:,:,:)
        REAL(REALPARM)::S,Sn
        INTEGER::IERROR
        INTEGER ::Ix,Iy,Iz,Ic,N
        INTEGER ::Px,Py,Pz,Nz
        INTEGER ::Ipx,Ipy,Ipz
        Px=ie_op%col%Px
        Py=ie_op%col%Py
        Pz=ie_op%col%Pz
        Nz=ie_op%col%Nz
        fft_buff(1:2*ie_op%Nx,1:ie_op%Ny_loc,0:Pz,1:Nz,0:Px,0:Py,1:3)=>ie_op%DFD%field_in
        ie_op%DFD%field_in=C_ZERO
        !$OMP PARALLEL DEFAULT(SHARED),PRIVATE(Ix,Iz,Iy,Ipx,Ipy,Ipz,Ic)
#if ( !defined(IBM_Bluegene)  &&   !defined(SX_ACE))
        !$OMP DO SCHEDULE(GUIDED) COLLAPSE(7)
#else
        !$OMP DO SCHEDULE(GUIDED) 
#endif
        DO Ic=EX, EY
            DO Ipy=0, Py
                DO Ipx=0, Px
                    DO Ipz=0, 0
                        DO Iz=1, SIZE(field_in,7)
                            DO Iy=1,ie_op%Ny_loc
                                DO Ix=1,ie_op%Nx
                                    fft_buff(Ix,Iy,Ipz,Iz,Ipx,Ipy,Ic)=&
                                        field_in(Ic,Ipz,Ipx,Ipy,Ix,Iy,Iz)
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
        !$OMP END DO
        !$OMP END PARALLEL
        fft_buff(ie_op%Nx+1:,:,:,:,:,:,:)=C_ZERO

        CALL    MULT_IE_OP(ie_op)

        fft_buff(1:2*ie_op%Nx,1:ie_op%Ny_loc,0:Pz,1:Nz,0:Px,0:Py,1:3)=>ie_op%DFD%field_in


        N=4*ie_op%Nx*ie_op%Ny

        !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Iy,Ix,Iz,Sn,S,Ipy,Ipx,Ipz)
#if ( !defined(IBM_Bluegene)  &&   !defined(SX_ACE))
        !$OMP DO SCHEDULE(GUIDED) COLLAPSE(3)
#else
        !$OMP DO SCHEDULE(GUIDED) 
#endif
        DO Iz=1,Nz
            DO Iy=1,ie_op%Ny_loc
                DO Ix=1,ie_op%Nx

                    S=ie_op%col%dz(Iz)*N
                    DO Ipy=0,Py
                        DO Ipx=0,Px
                            DO Ipz=0,Pz
                                Sn=S/((R_TWO*Ipz+1)*(R_TWO*Ipx+1)*(R_TWO*Ipy+1))
                                DO Ic=1,3
                                    field_out(Ic,Ipz,Ipx,Ipy,Ix,Iy,Iz)=&
                                        &fft_buff(Ix,Iy,Ipz,Iz,Ipx,Ipy,Ic)/Sn
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO


                ENDDO
            ENDDO
        ENDDO
        !$OMP END DO
        !$OMP END PARALLEL
    END SUBROUTINE

    SUBROUTINE APPLY_IE_ZEROS(ie_op)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op

        ie_op%DFD%field_in=C_ZERO
        CALL MULT_IE_OP(ie_op)
    ENDSUBROUTINE
    SUBROUTINE MULT_IE_OP(ie_op)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        INTEGER::Ixy
        REAL(8)::time1,time2,time3,time4

        COMPLEX(REALPARM),POINTER::p_send(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::p_recv(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::p_in(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::p_out(:,:,:,:,:,:,:)
        INTEGER(MPI_CTL_KIND)::NxHalf,xfirst,xlast,data_length
        INTEGER(MPI_CTL_KIND)::proc,recv_start
        INTEGER(MPI_CTL_KIND)::requests(2),IERROR
        COMPLEX(REALPARM)::MirrorY
        time1=GetTime()
        CALL A2A_FFTW_FWD_PREPARED(ie_op)

        time2=GetTime()
        ie_op%counter%mult_fftw=ie_op%counter%mult_fftw+time2-time1

        NxHalf=ie_op%NxHalf
        data_length=3*ie_op%col%Nu*ie_op%Ny_loc*ie_op%Nx

        IF (ie_op%real_space) THEN
            p_send=>ie_op%field_inP(:,:,:,:,:,:,NxHalf:)
            p_recv=>ie_op%field_outP(:,:,:,:,:,:,NxHalf:)
            MirrorY=C_ONE
        ELSE
            p_send=>ie_op%field_inP(:,:,:,:,:,:,0:)
            p_recv=>ie_op%field_outP(:,:,:,:,:,:,0:)
            MirrorY=-C_ONE
        ENDIF

        proc=ie_op%mpi%partner

        CALL  MPI_IRECV(p_recv,data_length,MPI_DOUBLE_COMPLEX,proc,proc,&
            &ie_op%mpi%comm,requests(1),IERROR)
        CALL  MPI_ISEND(p_send,data_length,MPI_DOUBLE_COMPLEX,proc,ie_op%mpi%me,&
            &ie_op%mpi%comm,requests(2),IERROR)
        p_in=>ie_op%field_inP
        p_out=>ie_op%field_outP


        IF (ie_op%real_space) THEN
            p_out(:,:,:,:,:,:,0:NxHalf-1)=C_ZERO
            CALL VERTICAL_MULT_GENERAL(ie_op,0,1,NxHalf-1,MirrorY,0,p_in,p_out)
            CALL VERTICAL_MULT_GENERAL_ZERO(ie_op,MirrorY,0,p_in,p_out)
        ELSE
            p_out(:,:,:,:,:,:,NxHalf:ie_op%Nx-1)=C_ZERO
            CALL VERTICAL_MULT_GENERAL(ie_op,0,NxHalf,ie_op%Nx-1,MirrorY,1,p_in,p_out)
        ENDIF

        CALL MPI_WAITALL(2, requests,  MPI_STATUSES_IGNORE, IERROR)

        MirrorY=-MirrorY
        IF (ie_op%real_space) THEN
            p_in(1:,0:,0:,1:,1:,1:,0:)=>p_recv
            p_out(1:,0:,0:,1:,1:,1:,0:)=>p_send 
            p_out(:,:,:,:,:,:,0:NxHalf-1)=C_ZERO
            CALL VERTICAL_MULT_GENERAL(ie_op,0,1,NxHalf-1,MirrorY,1,p_in,p_out)
            CALL VERTICAL_MULT_GENERAL_ZERO(ie_op,MirrorY,1,p_in,p_out)
        ELSE
            p_in(1:,0:,0:,1:,1:,1:,NxHalf:)=>p_recv 
            p_out(1:,0:,0:,1:,1:,1:,NxHalf:)=>p_send 
            p_out(:,:,:,:,:,:,NxHalf:ie_op%Nx-1)=C_ZERO
            CALL VERTICAL_MULT_GENERAL(ie_op,NxHalf,NxHalf,ie_op%Nx-1,MirrorY,0,p_in,p_out)
        ENDIF
        CALL  MPI_IRECV(p_recv,data_length,MPI_DOUBLE_COMPLEX,proc,proc,&
            &ie_op%mpi%comm,requests(1),IERROR)
        CALL  MPI_ISEND(p_send,data_length,MPI_DOUBLE_COMPLEX,proc,ie_op%mpi%me,&
            &ie_op%mpi%comm,requests(2),IERROR)

        CALL MPI_WAITALL(2, requests,  MPI_STATUSES_IGNORE, IERROR)
        time3=GetTime()
        CALL A2A_FFTW_BWD_PREPARED(ie_op)
        time4=GetTime()
        ie_op%counter%mult_fftw_b=ie_op%counter%mult_fftw_b+time4-time3
        ie_op%counter%mult_zgemv=ie_op%counter%mult_zgemv+time3-time2

    ENDSUBROUTINE
    !----------------------------------------------------------------------------------------------------------------!
    SUBROUTINE VERTICAL_MULT_GENERAL(ie_op,xf,xfirst,xlast,MirrorY,spy,p_in,p_out)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        INTEGER,INTENT(IN)::xf,xfirst,xlast,spy
        COMPLEX(REALPARM),INTENT(IN)::MirrorY
        COMPLEX(REALPARM),INTENT(IN)::p_in(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),INTENT(INOUT)::p_out(1:,0:,0:,1:,1:,1:,xf:)

        INTEGER::Ix,Iy
        !$OMP PARALLEL  PRIVATE(Ix,Iy) DEFAULT(SHARED)
        !$OMP DO SCHEDULE(GUIDED) 
        DO Ix=xfirst,xlast
            DO Iy=1,ie_op%Ny_loc
                CALL IE_OP_ZGEMV_SYMM_DOUBLE(ie_op,xf,S_EXX,EX,EX,Ix,Iy,C_ONE,C_ONE,spy,p_in,p_out)

                CALL IE_OP_ZGEMV_SYMM_DOUBLE(ie_op,xf,S_EXY,EY,EX,Ix,Iy,MirrorY,-MirrorY,spy,p_in,p_out)
                CALL IE_OP_ZGEMV_SYMM_DOUBLE(ie_op,xf,S_EYX,EX,EY,Ix,Iy,MirrorY,-MirrorY,spy,p_in,p_out)

                CALL IE_OP_ZGEMV_SYMM_DOUBLE(ie_op,xf,S_EYY,EY,EY,Ix,Iy,C_ONE,C_ONE,spy,p_in,p_out)
#ifndef only_lat
                CALL IE_OP_ZGEMV_SYMM_DOUBLE(ie_op,xf,S_EZZ,EZ,EZ,Ix,Iy,C_ONE,C_ONE,spy,p_in,p_out)

                CALL IE_OP_ZGEMV_ASYM_DOUBLE(ie_op,'N',xf,A_EXZ,EZ,EX,Ix,Iy,C_ONE,-C_ONE,spy,p_in,p_out)
                CALL IE_OP_ZGEMV_ASYM_DOUBLE(ie_op,'T',xf,A_EZX,EX,EZ,Ix,Iy,-C_ONE,C_ONE,spy,p_in,p_out)

                CALL IE_OP_ZGEMV_ASYM_DOUBLE(ie_op,'N',xf,A_EYZ,EZ,EY,Ix,Iy,MirrorY,MirrorY,spy,p_in,p_out)
                CALL IE_OP_ZGEMV_ASYM_DOUBLE(ie_op,'T',xf,A_EZY,EY,EZ,Ix,Iy,-MirrorY,-MirrorY,spy,p_in,p_out)
#endif
            ENDDO
        ENDDO
        !$OMP END DO
        !$OMP END  PARALLEL
    ENDSUBROUTINE

    SUBROUTINE VERTICAL_MULT_GENERAL_ZERO(ie_op,MirrorY,spy,p_in,p_out)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        COMPLEX(REALPARM),INTENT(IN)::MirrorY
        INTEGER,INTENT(IN)::spy
        COMPLEX(REALPARM),INTENT(IN)::p_in(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),INTENT(INOUT)::p_out(1:,0:,0:,1:,1:,1:,0:)
        INTEGER::Iy

        !$OMP PARALLEL  PRIVATE(Iy) DEFAULT(SHARED)
        !$OMP DO SCHEDULE(GUIDED)
        DO Iy=1,ie_op%Ny_loc
            CALL IE_OP_ZGEMV_SYMM_ZERO(ie_op,S_EXX,EX,EX,Iy,C_ONE,spy,p_in,p_out)

            CALL IE_OP_ZGEMV_SYMM_ZERO(ie_op,S_EXY,EY,EX,Iy,MirrorY,spy,p_in,p_out)
            CALL IE_OP_ZGEMV_SYMM_ZERO(ie_op,S_EYX,EX,EY,Iy,MirrorY,spy,p_in,p_out)

            CALL IE_OP_ZGEMV_SYMM_ZERO(ie_op,S_EYY,EY,EY,Iy,C_ONE,spy,p_in,p_out)


#ifndef only_lat
            CALL IE_OP_ZGEMV_SYMM_ZERO(ie_op,S_EZZ,EZ,EZ,Iy,C_ONE,spy,p_in,p_out)

            CALL IE_OP_ZGEMV_ASYM_ZERO(ie_op,'N',A_EXZ,EZ,EX,Iy,C_ONE,spy,p_in,p_out)
            CALL IE_OP_ZGEMV_ASYM_ZERO(ie_op,'T',A_EZX,EX,EZ,Iy,-C_ONE,spy,p_in,p_out)

            CALL IE_OP_ZGEMV_ASYM_ZERO(ie_op,'N',A_EYZ,EZ,EY,Iy,MirrorY,spy,p_in,p_out)
            CALL IE_OP_ZGEMV_ASYM_ZERO(ie_op,'T',A_EZY,EY,EZ,Iy,-MirrorY,spy,p_in,p_out)
#endif
        ENDDO
        !$OMP END DO
        !$OMP END  PARALLEL
    ENDSUBROUTINE

    SUBROUTINE IE_OP_ZGEMV_SYMM_ZERO(ie_op,Tc,c_in,c_out,Iy,ALPHA,spy,p_in,p_out)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        INTEGER,INTENT(IN)::Tc,c_in,c_out,Iy,spy
        COMPLEX(REALPARM),INTENT(IN)::ALPHA
        COMPLEX(REALPARM),INTENT(IN)::p_in(1:,0:,0:,1:,1:,1:,0:)
        COMPLEX(REALPARM),INTENT(INOUT)::p_out(1:,0:,0:,1:,1:,1:,0:)
        PROCEDURE(MULT_MV),POINTER::MV_FUNC
        INTEGER::N2
        ASSOCIATE(Px=>ie_op%col%Px,  Py=>ie_op%col%Py ,&
                Lx=>ie_op%Lx, Ly=>ie_op%Ly )

            N2=SIZE(ie_op%G_symmP,1)
            MV_FUNC=>IE_OP%MULT_SYMM
            CALL MULT_POL_MATRIX_VECTOR(MV_FUNC,'U',N2,Px,Py,Lx,Ly,ALPHA,0,spy,&
                &ie_op%G_symmPT(:,:,:,Tc,Iy,ZERO),p_in(:,:,:,1,c_in,Iy,ZERO),&
                &p_out(:,:,:,1,c_out,Iy,ZERO))

        END ASSOCIATE

    END SUBROUTINE
    SUBROUTINE IE_OP_ZGEMV_ASYM_ZERO(ie_op,TRANS,Tc,c_in,c_out,Iy,ALPHA,spy,p_in,p_out)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        CHARACTER,INTENT(IN)::TRANS
        INTEGER,INTENT(IN)::Tc,c_in,c_out,Iy,spy
        COMPLEX(REALPARM),INTENT(IN)::ALPHA
        COMPLEX(REALPARM),INTENT(IN)::p_in(1:,0:,0:,1:,1:,1:,0:)
        COMPLEX(REALPARM),INTENT(INOUT)::p_out(1:,0:,0:,1:,1:,1:,0:)
        PROCEDURE(MULT_MV),POINTER::MV_FUNC
        INTEGER::N2

        ASSOCIATE(Px=>ie_op%col%Px,  Py=>ie_op%col%Py ,&
                Lx=>ie_op%Lx, Ly=>ie_op%Ly )

            N2=SIZE(ie_op%G_asymP,1)*SIZE(ie_op%G_asymP,2)
            MV_FUNC=>ie_op%MULT_ASYM
            CALL MULT_POL_MATRIX_VECTOR(MV_FUNC,TRANS,N2,Px,Py,Lx,Ly,ALPHA,0,spy,&
                &ie_op%G_asymPT(:,:,:,Tc,Iy,ZERO),p_in(:,:,:,1,c_in,Iy,ZERO),&
                &p_out(:,:,:,1,c_out,Iy,ZERO))
        END ASSOCIATE
    END SUBROUTINE

    SUBROUTINE IE_OP_ZGEMV_SYMM_DOUBLE(ie_op,xs,Tc,c_in,c_out,Ix,Iy,ALPHA1,ALPHA2,spy,p_in,p_out)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        INTEGER,INTENT(IN)::xs,Tc,c_in,c_out,Ix,Iy,spy
        COMPLEX(REALPARM),INTENT(IN)::ALPHA1,ALPHA2
        COMPLEX(REALPARM),INTENT(IN)::p_in(1:,0:,0:,1:,1:,1:,xs:)
        COMPLEX(REALPARM),INTENT(INOUT)::p_out(1:,0:,0:,1:,1:,1:,xs:)
        PROCEDURE(MULT_MV),POINTER::MV_FUNC
        INTEGER::N2


        ASSOCIATE(Px=>ie_op%col%Px,  Py=>ie_op%col%Py ,&
                Lx=>ie_op%Lx, Ly=>ie_op%Ly )

            N2=SIZE(ie_op%G_symmP,1)
            MV_FUNC=>ie_op%MULT_SYMM
            CALL MULT_POL_MATRIX_VECTOR(MV_FUNC,'U',N2,Px,Py,Lx,Ly,ALPHA1,0,spy,&
                &ie_op%G_symmPT(:,:,:,Tc,Iy,Ix),p_in(:,:,:,1,c_in,Iy,Ix),&
                &p_out(:,:,:,1,c_out,Iy,Ix))

            CALL MULT_POL_MATRIX_VECTOR(MV_FUNC,'U',N2,Px,Py,Lx,Ly,ALPHA2,1,spy,&
                &ie_op%G_symmPT(:,:,:,Tc,Iy,Ix),p_in(:,:,:,2,c_in,Iy,Ix),&
                &p_out(:,:,:,2,c_out,Iy,Ix))
        END ASSOCIATE
    END SUBROUTINE

    SUBROUTINE  IE_OP_ZGEMV_ASYM_DOUBLE(ie_op,TRANS,xs,Tc,c_in,c_out,Ix,Iy,ALPHA1,ALPHA2,spy,p_in,p_out)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        CHARACTER,INTENT(IN)::TRANS
        INTEGER,INTENT(IN)::xs,Tc,c_in,c_out,Ix,Iy,spy
        COMPLEX(REALPARM),INTENT(IN)::ALPHA1,ALPHA2
        COMPLEX(REALPARM),INTENT(IN)::p_in(1:,0:,0:,1:,1:,1:,xs:)
        COMPLEX(REALPARM),INTENT(INOUT)::p_out(1:,0:,0:,1:,1:,1:,xs:)
        PROCEDURE(MULT_MV),POINTER::MV_FUNC
        INTEGER::N2

        ASSOCIATE(Px=>ie_op%col%Px,  Py=>ie_op%col%Py ,&
                Lx=>ie_op%Lx, Ly=>ie_op%Ly )

            N2=SIZE(ie_op%G_asymP,1)*SIZE(ie_op%G_asymP,2)

            MV_FUNC=>ie_op%MULT_ASYM
            CALL MULT_POL_MATRIX_VECTOR(MV_FUNC,TRANS,N2,Px,Py,Lx,Ly,ALPHA1,0,spy,&
                &ie_op%G_asymPT(:,:,:,Tc,Iy,Ix),p_in(:,:,:,1,c_in,Iy,Ix),&
                &p_out(:,:,:,1,c_out,Iy,Ix))

            CALL MULT_POL_MATRIX_VECTOR(MV_FUNC,TRANS,N2,Px,Py,Lx,Ly,ALPHA2,1,spy,&
                &ie_op%G_asymPT(:,:,:,Tc,Iy,Ix),p_in(:,:,:,2,c_in,Iy,Ix),&
                &p_out(:,:,:,2,c_out,Iy,Ix))
        END ASSOCIATE
    END SUBROUTINE
    !------------------------------------------------------------------------------------------------------------------!
    SUBROUTINE MULT_POL_MATRIX_VECTOR(MV_FUNC, TRANS, N2, Px, Py, Lx, Ly, ALPHA, spx, spy, G, p_in, p_out)
        PROCEDURE(MULT_MV),POINTER,INTENT(IN)::MV_FUNC
        CHARACTER,INTENT(IN)::TRANS
        INTEGER,INTENT(IN):: N2, Px, Py, Lx, Ly
        COMPLEX(REALPARM),INTENT(IN)::ALPHA
        INTEGER,INTENT(IN)::spx,spy
        COMPLEX(REALPARM),INTENT(IN)::G(1:N2,0:Lx-1,0:Ly-1)
        COMPLEX(REALPARM),INTENT(IN)::p_in(1:, 0:, 0: )
        COMPLEX(REALPARM),INTENT(INOUT)::p_out(1:, 0:, 0:)
        INTEGER::Ipxs,Ipxr,Ipys,Ipyr,Ipx,Ipy
        COMPLEX(REALPARM)::sx1,sx2,sy1,sy2,sa
        Ipx=0
        Ipy=0
        Ipxs=0
        Ipys=0
        DO Ipys=0,Py
            DO Ipyr=0,Ipys-1
                Ipx=0

                sy1=GET_SIGN_NAIVE(Ipy+1)*spy+1-spy   
                sy2=GET_SIGN_NAIVE(Ipy+1)*(1-spy)+spy   

                DO Ipxs=0,Px
                    DO Ipxr=0,Ipxs-1
                        sx1=GET_SIGN_NAIVE(Ipx+1)*spx+1-spx   
                        sx2=GET_SIGN_NAIVE(Ipx+1)*(1-spx)+spx    

                        sa=ALPHA*sx1*sy1
                        CALL MV_FUNC(TRANS, sa, G(:,Ipx,Ipy),&
                            &p_in(:,Ipxs,Ipys), p_out(:,Ipxr,Ipyr))

                        sa=ALPHA*sx2*sy1
                        CALL MV_FUNC(TRANS,sa, G(:,Ipx,Ipy),&
                            &p_in(:,Ipxr,Ipys),p_out(:,Ipxs,Ipyr))

                        sa=ALPHA*sx1*sy2
                        CALL MV_FUNC(TRANS,sa, G(:,Ipx,Ipy),&
                            &p_in(:,Ipxs,Ipyr),p_out(:,Ipxr,Ipys))


                        sa=ALPHA*sx2*sy2
                        CALL MV_FUNC(TRANS, sa, G(:,Ipx,Ipy),&
                            &p_in(:,Ipxr,Ipyr),p_out(:,Ipxs,Ipys))

                        Ipx=Ipx+1
                    ENDDO

                    sa=ALPHA*sy1
                    CALL MV_FUNC(TRANS, sa, G(:,Ipx,Ipy),&
                        &p_in(:,Ipxr,Ipys), p_out(:,Ipxr,Ipyr))

                    sa=ALPHA*sy2

                    CALL MV_FUNC(TRANS, sa, G(:,Ipx,Ipy),&
                        &p_in(:,Ipxr,Ipyr),p_out(:,Ipxr,Ipys))

                    Ipx=Ipx+1
                ENDDO
                Ipy=Ipy+1
            ENDDO
            Ipx=0
            DO Ipxs=0,Px
                DO Ipxr=0,Ipxs-1
                    sx1=GET_SIGN_NAIVE(Ipx+1)*spx+1-spx   
                    sx2=GET_SIGN_NAIVE(Ipx+1)*(1-spx)+spx    

                    sa=ALPHA*sx1

                    CALL MV_FUNC(TRANS, sa, G(:,Ipx,Ipy),&
                        &p_in(:,Ipxs,Ipyr), p_out(:,Ipxr,Ipyr))

                    sa=ALPHA*sx2
                    CALL MV_FUNC(TRANS, sa, G(:,Ipx,Ipy),&
                        &p_in(:,Ipxr,Ipyr), p_out(:,Ipxs,Ipyr))

                    Ipx=Ipx+1
                ENDDO
                CALL MV_FUNC(TRANS, ALPHA, G(:,Ipx,Ipy),&
                    &p_in(:,Ipxr,Ipyr), p_out(:,Ipxr,Ipyr))

                Ipx=Ipx+1
            ENDDO
            Ipy=Ipy+1
        ENDDO
    END SUBROUTINE


    !--------------------------------------------------------------------------------------------------------------------!       
END MODULE  
