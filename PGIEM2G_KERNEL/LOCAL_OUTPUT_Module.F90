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

MODULE LOCAL_OUTPUT_MODULE
    USE CONST_MODULE
    USE DATA_TYPES_MODULE
    IMPLICIT NONE

CONTAINS
    SUBROUTINE PRINT_TENSOR_COMPONENT(G,Ic,tag)
        COMPLEX(REALPARM),INTENT(IN)::G(1:,0:,0:,1:,1:,1:) 
        INTEGER,INTENT(IN)::tag,Ic
        INTEGER::FD,SH(6)
        INTEGER::Ipz,Ipx,Ipy,Ix,Iy
        CHARACTER(len=24)::fn
        FD=89
        SH=SHAPE(G)
        WRITE (fn,"(I4.4, A, I2.2)") tag,"_",Ic
        OPEN(UNIT = fd,STATUS='replace',FILE='GGG_'//trim(fn)//'.dat')
        DO Iy=1,SH(5)
            DO Ix=1,SH(6)
                WRITE (UNIT =fd,FMT="(I5, I5)",ADVANCE="NO") Iy,Ix
                DO Ipy=0,SH(3)-1
                    DO Ipx=0,SH(2)-1
                        DO Ipz=1,SH(1)
                            WRITE (UNIT =fd,FMT="(2ES20.10E4, A)",ADVANCE="NO") &
                                    & G(Ipz,Ipx,Ipy,Ic,Iy,Ix), " " 
                        ENDDO
                    ENDDO
                ENDDO
                WRITE (UNIT =fd,FMT="(A)")  "" 
            ENDDO
        ENDDO
        CLOSE(FD)
    ENDSUBROUTINE

    SUBROUTINE PRINT_TENSOR_COMPONENT2(G,Ic,Ipz,tag,fname)
        COMPLEX(REALPARM),INTENT(IN)::G(1:,0:,0:,1:,1:,1:) 
        INTEGER,INTENT(IN)::tag,Ic,Ipz
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER::FD,SH(6)
        INTEGER::Ipx,Ipy,Ix,Iy
        CHARACTER(len=24)::fn
        FD=89
        SH=SHAPE(G)
        WRITE (fn,"(I4.4, A, I2.2)") tag,"_",Ic
        OPEN(UNIT = fd,STATUS='replace',FILE=trim(fname)//trim(fn)//'.dat')
        DO Iy=1,SH(5)
            DO Ix=1,SH(6)
                WRITE (UNIT =fd,FMT="(I5, I5)",ADVANCE="NO") Iy,Ix
                DO Ipy=0,SH(3)-1
                    DO Ipx=0,SH(2)-1
                        WRITE (UNIT =fd,FMT="(2ES20.10E4, A)",ADVANCE="NO") &
                                & G(Ipz,Ipx,Ipy,Ic,Iy,Ix), " " 
                    ENDDO
                ENDDO
                WRITE (UNIT =fd,FMT="(A)")  "" 
            ENDDO
        ENDDO
        CLOSE(FD)
    ENDSUBROUTINE
    SUBROUTINE PRINT_RC_TENSOR_COMPONENT(G,Ic,tag)
        COMPLEX(REALPARM),INTENT(IN)::G(1:,1:,1:,1:,1:) 
        INTEGER,INTENT(IN)::tag,Ic
        INTEGER::FD,SH(5)
        INTEGER::I1,I2,Ix,Iy
        CHARACTER(len=24)::fn
        FD=89
        SH=SHAPE(G)
        PRINT*,SH
        WRITE (fn,"(I4.4, A, I2.2)") tag,"_",Ic
        OPEN(UNIT = fd,STATUS='replace',FILE='RC0_'//trim(fn)//'.dat')
        DO Iy=1,1
            DO Ix=1,SH(4)
                WRITE (UNIT =fd,FMT="(I5, I5)",ADVANCE="NO") Iy,Ix
                DO I1=1,SH(1)
                    DO I2=1,SH(2)
                        WRITE (UNIT =fd,FMT="(2ES20.10E4, A)",ADVANCE="NO") &
                                & G(I1,I2,Ic,Ix,Iy), " " 
                    ENDDO
                ENDDO
                WRITE (UNIT =fd,FMT="(A)")  "" 
            ENDDO
        ENDDO
        CLOSE(FD)
    ENDSUBROUTINE
    SUBROUTINE DUMP_SOLUTION(E,tag)
        COMPLEX(REALPARM),INTENT(IN)::E(:,:,:,:,:,:,:) 
        INTEGER,INTENT(IN)::tag
        INTEGER::FD,SH(7),S
        INTEGER::I1,I2,Ix,Iy
        CHARACTER(len=24)::fn
        FD=89
        SH=SHAPE(E)
        S=SIZE(E)
        WRITE (fn,"(I4.4,A,I2.2,A,I2.2,A,I3.3)") tag,"_",SH(3),"_",SH(4),"_",SH(6)
        OPEN(UNIT = fd,STATUS='replace',FILE='ET_'//trim(fn)//'.bin',form='unformatted',access="stream")
        WRITE (UNIT =fd) SH
        WRITE (UNIT =fd) E
        CLOSE(FD)
    ENDSUBROUTINE

    SUBROUTINE PRINT_FIELDS(fd,recvs,anomaly,I,freq,Ea,Et,Ha,Ht,stations)
        INTEGER,INTENT(IN)::fd
        TYPE (RECEIVERS_TYPE),INTENT(IN)::recvs
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        REAL(REALPARM),INTENT(IN)::freq
        INTEGER,INTENT(IN)::I
        COMPLEX(REALPARM),INTENT(IN)::Ea(:,EX:,:,:)
        COMPLEX(REALPARM),INTENT(IN)::Et(:,EX:,:,:)
        COMPLEX(REALPARM),INTENT(IN)::Ha(:,HX:,:,:)
        COMPLEX(REALPARM),INTENT(IN)::Ht(:,HX:,:,:)
        REAL(REALPARM),INTENT(IN),OPTIONAL::stations(:,:)
        CHARACTER(LEN=*), PARAMETER  :: output_fmt = "(A1, 28ES20.10E3)"
        INTEGER::Idom,Idepth,Imap,Ix,Iy,Ir
        REAL(REALPARM)::x,y,z
        LOGICAL::pr
        Ir=0
        pr=.TRUE.
        DO Idom=1,recvs%Nd
            DO Idepth=1,recvs%doms(Idom)%Nd 
                z=recvs%doms(Idom)%depth(Idepth)
                DO Imap=1,recvs%doms(Idom)%Nm
                    Ir=Ir+1
                    DO Iy=1,anomaly%Ny_loc
                        y=(Iy+I*anomaly%Ny_loc)*anomaly%dy+&
                                &recvs%doms(Idom)%yshift(Imap)-anomaly%dy/2d0
                        DO Ix=1,anomaly%Nx
                            x=Ix*anomaly%dx+&
                                    &recvs%doms(Idom)%xshift(Imap)-anomaly%dx/2d0
                            IF (PRESENT (stations)) &
                                    & pr=CHECK_STATIONS(x,y,z,anomaly%dx,anomaly%dy,stations)
                            IF (pr) &
                                    &WRITE (UNIT= fd,FMT=output_fmt) " ",x,y,z,freq,&
                                    & Ea(Ir,EX,Ix,Iy), Ea(Ir,EY,Ix,Iy), Ea(Ir,EZ,Ix,Iy),&
                                    & Ha(Ir,HX,Ix,Iy), Ha(Ir,HY,Ix,Iy), Ha(Ir,HZ,Ix,Iy),&
                                    & Et(Ir,EX,Ix,Iy), Et(Ir,EY,Ix,Iy), Et(Ir,EZ,Ix,Iy),&
                                    & Ht(Ir,HX,Ix,Iy), Ht(Ir,HY,Ix,Iy), Ht(Ir,HZ,Ix,Iy)
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE PRINT_TOTAL_FIELDS(fd,recvs,anomaly,I,freq,Et,Ht, bounds_x, bounds_y, stations)
        INTEGER,INTENT(IN)::fd
        TYPE (RECEIVERS_TYPE),INTENT(IN)::recvs
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        REAL(REALPARM),INTENT(IN)::freq
        INTEGER,INTENT(IN)::I
        COMPLEX(REALPARM),INTENT(IN)::Et(:,EX:,:,:)
        COMPLEX(REALPARM),INTENT(IN)::Ht(:,HX:,:,:)
        REAL(REALPARM), INTENT(IN), OPTIONAL :: bounds_x(2), bounds_y(2)
        REAL(REALPARM),INTENT(IN),OPTIONAL::stations(:,:)
        CHARACTER(LEN=*), PARAMETER  :: output_fmt = "(A1, 16ES20.10E3)"
        INTEGER::Idom,Idepth,Imap,Ix,Iy,Ir
        REAL(REALPARM)::x,y,z
        LOGICAL::pr
        INTEGER :: lx(2), ly(2)
        Ir=0
        DO Idom=1,recvs%Nd
            DO Idepth=1,recvs%doms(Idom)%Nd 
                z=recvs%doms(Idom)%depth(Idepth)
                DO Imap=1,recvs%doms(Idom)%Nm
                    Ir=Ir+1
                    DO Iy=1,anomaly%Ny_loc
                        y=(Iy+I*anomaly%Ny_loc)*anomaly%dy+&
                                &recvs%doms(Idom)%yshift(Imap)-anomaly%dy/2d0
                        DO Ix=1,anomaly%Nx
                            x=Ix*anomaly%dx+&
                                    &recvs%doms(Idom)%xshift(Imap)-anomaly%dx/2d0
                            pr=.TRUE.
                            IF (PRESENT(bounds_x)) &
                                    pr=pr .AND. (x>=bounds_x(1) .AND. x<=bounds_x(2))
                            IF (PRESENT(bounds_y)) &
                                    pr=pr .AND. (y>=bounds_y(1) .AND. y<=bounds_y(2))
                            IF (PRESENT (stations)) &
                                    & pr= pr .AND. CHECK_STATIONS(x,y,z,anomaly%dx,anomaly%dy,stations)
                            IF (pr) &
                                    &WRITE (UNIT= fd,FMT=output_fmt) " ",x,y,z,freq,&
                                    & Et(Ir,EX,Ix,Iy),Et(Ir,EY,Ix,Iy),&
                                    & Et(Ir,EZ,Ix,Iy),Ht(Ir,HX,Ix,Iy),&
                                    & Ht(Ir,HY,Ix,Iy),Ht(Ir,HZ,Ix,Iy)
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE


    FUNCTION CHECK_STATIONS(x,y,z,dx,dy,stations) RESULT(res)
        REAL(REALPARM),INTENT(IN)::stations(:,:)
        REAL(REALPARM),INTENT(IN)::x,y,z,dx,dy
        LOGICAL:: RES
        INTEGER::I,Ns
        Ns=SIZE(stations,2)
        RES=.FALSE.
        DO I=1,Ns
            RES=NEAR_STATION(x,y,z,stations(:,I),dx,dy)
            IF (RES) RETURN
        ENDDO
    ENDFUNCTION

    FUNCTION NEAR_STATION(x,y,z,station,dx,dy) RESULT(RES)
        REAL(REALPARM),INTENT(IN)::station(3)
        REAL(REALPARM),INTENT(IN)::x,y,z,dx,dy
        LOGICAL:: RES
        RES=.FALSE.
        IF (ABS((x-station(1))/dx)>0.025) RETURN
        IF (ABS((y-station(2))/dy)>0.025) RETURN
        RES=.TRUE.
        IF (ABS(z)<1e-7 .AND. ABS(station(3))<1e-7) RETURN
        IF (ABS(z/station(3)-1)<0.025) RETURN
        RES=.FALSE.
    ENDFUNCTION

ENDMODULE
