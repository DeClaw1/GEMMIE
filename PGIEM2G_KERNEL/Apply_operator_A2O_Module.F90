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

MODULE PGIEM2G_APPLY_OPERATOR_A2O_MODULE 
    USE CONST_MODULE
    USE FFTW3
    USE MPI_MODULE
    USE DATA_TYPES_MODULE
    USE OPERATOR_A2O_MODULE 
    USE POLYNOMIAL_UTILITIES_MODULE
    USE FIELDS_AND_CURRENTS_MODULE
    USE Timer_Module 
    USE PGIEM2G_LOGGER_MODULE
    IMPLICIT NONE
    PRIVATE
    
    LOGICAL, PARAMETER :: APPLY_TO_ELECTRIC=.TRUE.
    LOGICAL, PARAMETER :: APPLY_TO_MAGNETIC=.NOT. APPLY_TO_ELECTRIC

    PUBLIC ::      ReCalculation, Calculate_Adjoint_RHS
CONTAINS
    SUBROUTINE ReCalculation(rc_op,Eint,Ea,Ha)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Eint(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Ea(:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Ha(:,:,:,:)
        INTEGER(MPI_CTL_KIND)::IERROR
        COMPLEX(REALPARM)::dsig
        INTEGER::Nx,N,Iy
        CHARACTER(LEN=*), PARAMETER  :: info_fmt = "(A, ES10.2E3)"
        REAL(8)::time1,time2
        CALL PRINT_BORDER
        CALL LOGGER('Recalculation started')
        time1=GetTime()
        Nx=rc_op%Nx
        CALL LoadEint(rc_op,Eint)
        CALL MPI_BARRIER(rc_op%mpi%comm,IERROR)
        CALL APPLY_RC_E_OP(rc_op)

        N=rc_op%Nr*3*Nx

        IF (rc_op%real_space) THEN
            !$OMP PARALLEL  DEFAULT(SHARED), PRIVATE(Iy)
            !$OMP DO SCHEDULE(GUIDED)
            DO Iy=1,rc_op%Ny_loc
                CALL ZCOPY(N,rc_op%field_out4(:,:,:,Iy),&
                    &ONE,Ea(:,:,:,Iy),ONE)
            ENDDO
            !$OMP ENDDO
            !$OMP END PARALLEL
        ENDIF

        CALL LoadEint(rc_op,Eint)
        CALL APPLY_RC_H_OP(rc_op)
        IF (rc_op%real_space) THEN
            !$OMP PARALLEL  DEFAULT(SHARED), PRIVATE(Iy)
            !$OMP DO SCHEDULE(GUIDED)
            DO Iy=1,rc_op%Ny_loc
                CALL ZCOPY(N,rc_op%field_out4(:,:,:,Iy),&
                    &ONE,Ha(:,:,:,Iy),ONE)
            ENDDO
            !$OMP ENDDO
            !$OMP END PARALLEL
        ENDIF
        time2=GetTime()
        CALL LOGGER('Recalculation finished')
        CALL PRINT_CALC_TIME('Total time: ',time2-time1)
        CALL PRINT_BORDER

    END SUBROUTINE
    SUBROUTINE LoadEint(rc_op,Eint)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Eint(:,:,:,:,:,:,:)
        INTEGER::Nz,Nx,Ny_loc
        INTEGER::Iz,Ix,Iy,Ic,Id,l
        COMPLEX(REALPARM)::dsig
        Nx=rc_op%Nx
        Ny_loc=rc_op%Ny_loc
        Nz=rc_op%col%Nz
        Id=1
        l=(rc_op%col%Px+1)*(rc_op%col%Py+1)*(rc_op%col%Pz+1)
        IF (rc_op%real_space) THEN
            IF (.NOT. rc_op%UPSCALING) THEN
                DO Iy=1,Ny_loc
                    DO Ix=1,Nx
                        Id=1
                        DO Iz=1,Nz
                            rc_op%field_in4(Id:Id+l-1,:,Ix,Iy)=FIELD_TO_CURRENT(Eint(:,:,:,:,Ix,Iy,Iz),&
                                &rc_op%csigb(Iz),rc_op%csiga(Ix,Iy,Iz))
                            Id=Id+l
                        ENDDO
                    ENDDO
                ENDDO
            ELSE
                DO Iy=1,Ny_loc
                    DO Ix=1,Nx
                        Id=1
                        DO Iz=1,Nz
                            rc_op%field_in4(Id:Id+l-1,:,Ix,Iy)=FIELD_TO_CURRENT(Eint(:,:,:,:,Ix,Iy,Iz),&
                                &rc_op%GammaT(:,:,Iz,Ix,Iy))
                            Id=Id+l
                        ENDDO
                    ENDDO
                ENDDO
            ENDIF
            rc_op%field_in4(:,:,Nx+1:,:)=C_ZERO
        ELSE
            rc_op%field_in4=C_ZERO
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE APPLY_RC_E_OP(rc_op)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        INTEGER::Ixy
        REAL(8)::time1,time2,time3,time4
        COMPLEX(REALPARM),POINTER::G(:,:,:,:)
        time1=GetTime()
        CALL A2O_FFTW_FWD(rc_op)
        time2=GetTime()
        rc_op%counter%mult_fftw=rc_op%counter%mult_fftw+time2-time1
        G=>rc_op%G_E4
        !$OMP PARALLEL  PRIVATE(Ixy) DEFAULT(SHARED)
        !$OMP DO SCHEDULE(GUIDED) 
        DO Ixy=1,rc_op%Nx2Ny_loc

            CALL RC_OP_ZGEMV(rc_op,G,REXX,EX,EX,Ixy,C_ONE,C_ZERO)
            CALL RC_OP_ZGEMV(rc_op,G,REXY,EY,EX,Ixy,C_ONE,C_ONE)
            CALL RC_OP_ZGEMV(rc_op,G,REXZ,EZ,EX,Ixy,C_ONE,C_ONE)

            CALL RC_OP_ZGEMV(rc_op,G,REYX,EX,EY,Ixy,C_ONE,C_ZERO)
            CALL RC_OP_ZGEMV(rc_op,G,REYY,EY,EY,Ixy,C_ONE,C_ONE)
            CALL RC_OP_ZGEMV(rc_op,G,REYZ,EZ,EY,Ixy,C_ONE,C_ONE)


            CALL RC_OP_ZGEMV(rc_op,G,REZX,EX,EZ,Ixy,C_ONE,C_ZERO)
            CALL RC_OP_ZGEMV(rc_op,G,REZY,EY,EZ,Ixy,C_ONE,C_ONE)
            CALL RC_OP_ZGEMV(rc_op,G,REZZ,EZ,EZ,Ixy,C_ONE,C_ONE)
        ENDDO
        !$OMP END DO
        !$OMP END  PARALLEL
        time3=GetTime()
        CALL A2O_FFTW_BWD(rc_op)
        time4=GetTime()
        rc_op%counter%mult_fftw=rc_op%counter%mult_fftw+time4-time3
        rc_op%counter%mult_zgemv=rc_op%counter%mult_zgemv+time3-time2
    ENDSUBROUTINE

    SUBROUTINE APPLY_RC_H_OP(rc_op)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        INTEGER::Ixy
        REAL(8)::time1,time2,time3,time4
        COMPLEX(REALPARM),POINTER::G(:,:,:,:)
        !------ ONLY IN THIS SUBROUTINE !!!!
        INTEGER, PARAMETER :: HX=1
        INTEGER, PARAMETER :: HY=2
        INTEGER, PARAMETER :: HZ=3
        !------ ONLY IN THIS SUBROUTINE !!!!
        time1=GetTime()
        CALL A2O_FFTW_FWD(rc_op)
        time2=GetTime()
        rc_op%counter%mult_fftw=rc_op%counter%mult_fftw+time2-time1
        G=>rc_op%G_H4
        !$OMP PARALLEL  PRIVATE(Ixy) DEFAULT(SHARED)
        !$OMP DO SCHEDULE(GUIDED) 
        DO Ixy=1,rc_op%Nx2Ny_loc

            CALL RC_OP_ZGEMV(rc_op,G,RHXX,EX,HX,Ixy,C_ONE,C_ZERO)
            CALL RC_OP_ZGEMV(rc_op,G,RHXY,EY,HX,Ixy,C_ONE,C_ONE)
            CALL RC_OP_ZGEMV(rc_op,G,RHXZ,EZ,HX,Ixy,C_ONE,C_ONE)

            CALL RC_OP_ZGEMV(rc_op,G,RHYX,EX,HY,Ixy,C_ONE,C_ZERO)
            CALL RC_OP_ZGEMV(rc_op,G,RHYY,EY,HY,Ixy,-C_ONE,C_ONE)
            CALL RC_OP_ZGEMV(rc_op,G,RHYZ,EZ,HY,Ixy,C_ONE,C_ONE)

            CALL RC_OP_ZGEMV(rc_op,G,RHZX,EX,HZ,Ixy,C_ONE,C_ZERO)
            CALL RC_OP_ZGEMV(rc_op,G,RHZY,EY,HZ,Ixy,C_ONE,C_ONE)
        ENDDO
        !$OMP END DO
        !$OMP END  PARALLEL
        time3=GetTime()
        CALL A2O_FFTW_BWD(rc_op)
        time4=GetTime()
        rc_op%counter%mult_fftw=rc_op%counter%mult_fftw+time4-time3
        rc_op%counter%mult_zgemv=rc_op%counter%mult_zgemv+time3-time2
    ENDSUBROUTINE

    SUBROUTINE RC_OP_ZGEMV(rc_op,G,Tc,c_in,c_out,I,ALPHA,BETA)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        COMPLEX(REALPARM),POINTER,INTENT(IN)::G(:,:,:,:)
        INTEGER,INTENT(IN)::c_in,c_out,I,TC
        COMPLEX(REALPARM),INTENT(IN)::ALPHA,BETA
        CALL ZGEMV('T',rc_op%col%Nu,rc_op%Nr,ALPHA,G(:,:,Tc,I),rc_op%col%Nu,&
            &rc_op%field_in3(:,c_in,I),ONE,BETA,rc_op%field_out3(:,c_out,I),ONE)
    END SUBROUTINE

    SUBROUTINE Calculate_Adjoint_RHS(rc_op, E, H, Eint)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Eint(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::E(:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::H(:,:,:,:)
        INTEGER(MPI_CTL_KIND)::IERROR
        CHARACTER(LEN=*), PARAMETER  :: info_fmt = "(A, ES10.2E3)"
        INTEGER, PARAMETER :: PERM_ORDER(7)=[2, 3, 4, 7, 1, 5, 6]
        REAL(8)::time1,time2
        CALL PRINT_BORDER
        CALL LOGGER('Adjoint RHS started')
        time1=GetTime()

        rc_op%field_out4=C_ZERO
        IF (rc_op%real_space) THEN
            rc_op%field_out4(:,:,1:rc_op%Nx,:)=E
        ENDIF

        CALL APPLY_RC_OP_ADJOINT(rc_op, APPLY_TO_ELECTRIC)
        
        IF (rc_op%real_space) THEN
            Eint=RESHAPE(rc_op%field_in4(:,:,1:rc_op%Nx,:), SHAPE(Eint), &
                ORDER=PERM_ORDER)
        ENDIF

        rc_op%field_out4=C_ZERO
        IF (rc_op%real_space) THEN
            rc_op%field_out4(:,:,1:rc_op%Nx,:)=H
        ENDIF

        CALL APPLY_RC_OP_ADJOINT(rc_op, APPLY_TO_MAGNETIC)
        
        IF (rc_op%real_space) THEN
            Eint=Eint + RESHAPE(rc_op%field_in4(:,:,1:rc_op%Nx,:), SHAPE(Eint), &
                ORDER=PERM_ORDER)
        ENDIF

        CALL NORMALIZE_EINT(rc_op, Eint)
        time2=GetTime()
        CALL LOGGER('Adjoint RHS finished')
        CALL PRINT_CALC_TIME('Total time: ',time2-time1)
        CALL PRINT_BORDER

    END SUBROUTINE

    SUBROUTINE NORMALIZE_EINT(rc_op, Eint)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        COMPLEX(REALPARM), INTENT(INOUT)::Eint(EX:, 0:, 0:, 0:, 1:, 1:, 1:)
        INTEGER :: Ipz, Ipx, Ipy, Iz
        REAL(REALPARM) :: S, Sx, Sy, Sz, Sdxy
        IF (rc_op%real_space) THEN
            Sdxy=rc_op%col%dx*rc_op%col%dy
            DO Iz=1, rc_op%col%Nz
                DO Ipy=0, rc_op%col%Py
                    Sy=R_TWO*Ipy+R_ONE
                    DO Ipx=0, rc_op%col%Px
                        Sx=R_TWO*Ipx+R_ONE
                        DO Ipz=0, rc_op%col%Pz
                            Sz=R_TWO*Ipz+R_ONE
                            S=Sy*Sx*Sz/rc_op%col%dz(Iz)/Sdxy
                            Eint(:,Ipz, Ipx, Ipy, :,:, Iz)=S*Eint(:, Ipz, Ipx, Ipy, :,:, Iz)
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE APPLY_RC_OP_ADJOINT(rc_op, F_TYPE)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        LOGICAL, INTENT(IN) :: F_TYPE
        REAL(8)::time1,time2,time3,time4
        time1=GetTime()
        CALL A2O_FFTW_BWD(rc_op)
        CALL CORRECTION_MULT_FOR_FFT(rc_op%Ny, rc_op%Ny_offset, C_IONE, rc_op%field_out4)

        time2=GetTime()
        rc_op%counter%mult_fftw=rc_op%counter%mult_fftw+time2-time1

        IF (F_TYPE .EQV. APPLY_TO_ELECTRIC) THEN
            CALL APPLY_RC_E_OP_ALONG_Z_ADJOINT(rc_op)
        ELSE
            CALL APPLY_RC_H_OP_ALONG_Z_ADJOINT(rc_op)
        ENDIF

        time3=GetTime()
        CALL CORRECTION_MULT_FOR_FFT(rc_op%Ny, rc_op%Ny_offset, -C_IONE, rc_op%field_in4)
        CALL A2O_FFTW_FWD(rc_op)
        time4=GetTime()
        rc_op%counter%mult_fftw=rc_op%counter%mult_fftw+time4-time3
        rc_op%counter%mult_zgemv=rc_op%counter%mult_zgemv+time3-time2
    ENDSUBROUTINE

    SUBROUTINE APPLY_RC_E_OP_ALONG_Z_ADJOINT(rc_op)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        INTEGER::Ixy
        ASSOCIATE(        G=>rc_op%G_E4)
            !$OMP PARALLEL  PRIVATE(Ixy) DEFAULT(SHARED)
            !$OMP DO SCHEDULE(GUIDED) 
            DO Ixy=1,rc_op%Nx2Ny_loc

                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,REXX,EX,EX,Ixy,C_ONE,C_ZERO)
                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,REXY,EY,EX,Ixy,C_ONE,C_ZERO)
                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,REXZ,EZ,EX,Ixy,C_ONE,C_ZERO)

                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,REYX,EX,EY,Ixy,C_ONE,C_ONE)
                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,REYY,EY,EY,Ixy,C_ONE,C_ONE)
                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,REYZ,EZ,EY,Ixy,C_ONE,C_ONE)


                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,REZX,EX,EZ,Ixy,C_ONE,C_ONE)
                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,REZY,EY,EZ,Ixy,C_ONE,C_ONE)
                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,REZZ,EZ,EZ,Ixy,C_ONE,C_ONE)
            ENDDO
            !$OMP END DO
            !$OMP END  PARALLEL
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE APPLY_RC_H_OP_ALONG_Z_ADJOINT(rc_op)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        INTEGER::Ixy
        REAL(8)::time1,time2,time3,time4
        !------ ONLY IN THIS SUBROUTINE !!!!
        INTEGER, PARAMETER :: HX=1
        INTEGER, PARAMETER :: HY=2
        INTEGER, PARAMETER :: HZ=3
        !------ ONLY IN THIS SUBROUTINE !!!!
        ASSOCIATE(G=>rc_op%G_H4)
            !$OMP PARALLEL  PRIVATE(Ixy) DEFAULT(SHARED)
            !$OMP DO SCHEDULE(GUIDED) 
            DO Ixy=1,rc_op%Nx2Ny_loc

                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,RHXX,EX,HX,Ixy,C_ONE,C_ZERO)
                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,RHXY,EY,HX,Ixy,C_ONE,C_ZERO)
                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,RHXZ,EZ,HX,Ixy,C_ONE,C_ZERO)

                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,RHYX,EX,HY,Ixy,C_ONE,C_ONE)
                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,RHYY,EY,HY,Ixy,-C_ONE,C_ONE)
                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,RHYZ,EZ,HY,Ixy,C_ONE,C_ONE)

                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,RHZX,EX,HZ,Ixy,C_ONE,C_ONE)
                CALL RC_OP_ZGEMV_ADJOINT(rc_op,G,RHZY,EY,HZ,Ixy,C_ONE,C_ONE)
            ENDDO
            !$OMP END DO
            !$OMP END  PARALLEL
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CORRECTION_MULT_FOR_FFT(Ny, Ny_offset, c, field)
        INTEGER, INTENT(IN) :: Ny, Ny_offset
        COMPLEX(REALPARM), INTENT(IN) :: c
        COMPLEX(REALPARM), INTENT(INOUT) :: field(:,:,0:,0:)
        INTEGER :: Ix, Iy, Jy, Nx
        COMPLEX(REALPARM) :: Fy, Fx
        Jy=Ny_offset
        Nx=SIZE(field,3)
        DO Iy=0, UBOUND(field,4)
            Fy=EXP((PI*c*Jy)/Ny)
            DO Ix=0, UBOUND(field,3)
                Fx=EXP((PI*c*Ix)/Nx)
                field(:,:,Ix, Iy)=Fx*Fy*field(:,:,Ix, Iy)
            ENDDO
            Jy=Jy+1
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE RC_OP_ZGEMV_ADJOINT(rc_op,G,Tc,c_in,c_out,I,ALPHA,BETA)
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        COMPLEX(REALPARM),POINTER,INTENT(IN)::G(:,:,:,:)
        INTEGER,INTENT(IN)::c_in,c_out,I,TC
        COMPLEX(REALPARM),INTENT(IN)::ALPHA,BETA
        CALL ZGEMV('N', rc_op%col%Nu, rc_op%Nr, ALPHA, G(:,:,Tc,I), rc_op%col%Nu,&
            &rc_op%field_out3(:, c_out, I), ONE, BETA, rc_op%field_in3(:, c_in, I),ONE)
    END SUBROUTINE
END MODULE  
