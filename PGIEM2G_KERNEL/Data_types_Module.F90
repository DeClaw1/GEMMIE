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

MODULE Data_Types_Module
    USE CONST_MODULE
    USE FSON
    IMPLICIT NONE
    PRIVATE
    TYPE BKG_DATA_TYPE
        INTEGER :: Nl=-1
        REAL(REALPARM) :: sigma_space=DEFAULT_SPACE_CONDUCTIVITY
        REAL (REALPARM),ALLOCATABLE:: sigma(:)
        REAL (REALPARM),ALLOCATABLE:: thick(:)
        REAL (REALPARM),ALLOCATABLE::  depth(:)
        COMPLEX(REALPARM),ALLOCATABLE::csigma(:)
        REAL (REALPARM) :: freq,omega
        COMPLEX (RealParm),ALLOCATABLE :: k(:)
        COMPLEX (RealParm),ALLOCATABLE :: k2(:)
        COMPLEX(REALPARM)::iwm
    ENDTYPE

    TYPE ANOMALY_TYPE
        INTEGER :: Nx,Ny,Nz
        INTEGER::Ny_loc=-1
        REAL(REALPARM)::dx,dy
        REAL(REALPARM),ALLOCATABLE::z(:)
        REAL(REALPARM),ALLOCATABLE::siga(:,:,:)
        REAL(REALPARM),ALLOCATABLE::epsa(:,:,:)
        REAL(REALPARM),ALLOCATABLE::dz(:)
        INTEGER,ALLOCATABLE::Lnumber(:)
        COMPLEX(REALPARM),ALLOCATABLE::sigt(:,:,:,:,:)
    ENDTYPE

    TYPE RECEIVER_TYPE
        REAL(REALPARM)::zrecv,x_shift,y_shift
        INTEGER::recv_layer
        INTEGER:: anom_cell !anom_cell<1 recv is upper anomaly , anom_cell >Nz recv is lower anomaly
    END TYPE


    TYPE OBSERVATIONS_DOMAIN
        INTEGER::Nd,Nm
        REAL(REALPARM),ALLOCATABLE::depth(:)
        INTEGER,ALLOCATABLE::recv_layer(:)
        INTEGER,ALLOCATABLE:: anom_cell(:) !anom_cell<1 recv is upper anomaly , anom_cell >Nz recv is lower anomaly
        REAL(REALPARM),ALLOCATABLE::xshift(:)
        REAL(REALPARM),ALLOCATABLE::yshift(:)
    ENDTYPE

    TYPE RECEIVERS_TYPE
        INTEGER::Nr,Nd
        TYPE (OBSERVATIONS_DOMAIN),ALLOCATABLE::doms(:)
    END TYPE

    TYPE FGMRES_CTL_TYPE
        REAL(REALPARM)::misfit
        INTEGER::fgmres_maxit
        INTEGER::gmres_buf
        INTEGER::fgmres_buf
        INTEGER, ALLOCATABLE :: params(:)
    END TYPE

    TYPE SOLVER_CTL_TYPE
        CHARACTER(len=DEFAULT_STRING_LEN) ::PROBLEM
        INTEGER(KIND(MT))::PROBLEM_TYPE
        LOGICAL :: SOLVE_EQUATION
        LOGICAL :: SAVE_SOLUTION
        LOGICAL :: LOAD_SOLUTION
        CHARACTER(len=DEFAULT_STRING_LEN) ::PATH_FOR_IE_SAVE
        CHARACTER(len=DEFAULT_STRING_LEN) ::PATH_FOR_IE_LOAD
        LOGICAL :: COMPUTE_EM_FIELD
        LOGICAL :: COMPUTE_ONLY_ANOMALOUS_EM=.FALSE.
        LOGICAL :: SAVE_ONLY_TOTAL_EM=.FALSE.
        LOGICAL::AT_STATIONS_ONLY
        CHARACTER(len=DEFAULT_STRING_LEN)::PATH_FOR_STATIONS
        CHARACTER(len=DEFAULT_STRING_LEN)::PATH_FOR_EM_SAVE
        TYPE(FSON_VALUE), POINTER :: input_data=>NULL()
    ENDTYPE

    INTERFACE GetLayer
        MODULE PROCEDURE GetLayerSingle,GetLayerArray
    END INTERFACE

    PUBLIC:: BKG_DATA_TYPE,ANOMALY_TYPE, RECEIVER_TYPE
    PUBLIC:: RECEIVERS_TYPE, OBSERVATIONS_DOMAIN
    PUBLIC:: FGMRES_CTL_TYPE,SOLVER_CTL_TYPE
    PUBLIC::DELETE_ANOMALY,DELETE_RECVS,COPY_RECVS 
    PUBLIC::NORMALIZE_MODEL
    PUBLIC::GetLayer,SET_FREQ
    !   PUBLIC::PrepareRecvs, AllocateSiga
    PUBLIC:: AllocateSiga
    PUBLIC::PREPARE_RECV_DOMAINS
    
    PUBLIC :: ADD_VERTICAL_DOMAIN_TO_ANOMALY
    PUBLIC :: SET_BKG_LAYERS
CONTAINS

    SUBROUTINE DELETE_ANOMALY(anomaly)
        TYPE(ANOMALY_TYPE),INTENT(INOUT)::anomaly
        IF (ALLOCATED(anomaly%z)) DEALLOCATE(anomaly%z)
        IF (ALLOCATED(anomaly%siga)) DEALLOCATE(anomaly%siga)
        IF (ALLOCATED(anomaly%epsa)) DEALLOCATE(anomaly%epsa)
        IF (ALLOCATED(anomaly%dz)) DEALLOCATE(anomaly%dz)
        IF (ALLOCATED(anomaly%Lnumber)) DEALLOCATE(anomaly%Lnumber)
        IF (ALLOCATED(anomaly%sigt)) DEALLOCATE(anomaly%sigt)
        anomaly%dx=-R_ONE
        anomaly%dy=-R_ONE
        anomaly%Nx=-ONE
        anomaly%Ny=-ONE
    ENDSUBROUTINE

    SUBROUTINE ADD_VERTICAL_DOMAIN_TO_ANOMALY(domain, anomaly, Ns, Nr)
        TYPE(ANOMALY_TYPE),INTENT(IN)::domain
        TYPE(ANOMALY_TYPE),INTENT(INOUT)::anomaly
        INTEGER, OPTIONAL, INTENT(OUT) :: Ns(2), Nr(2)
        REAL(REALPARM)::z(0:SIZE(domain%z)+SIZE(anomaly%z)-1)
       
        IF (anomaly%z(0)>domain%z(domain%Nz)) THEN
            z(0:domain%Nz)=domain%z
            z(domain%Nz+1:)=anomaly%z
            IF (PRESENT(Ns)) THEN
                Ns(1)=1
                Ns(2)=domain%Nz
            ENDIF
            IF (PRESENT(Nr)) THEN
                Nr(1)=domain%Nz+2
                Nr(2)=SIZE(z)-1
            ENDIF
        ELSEIF(anomaly%z(anomaly%Nz)<domain%z(0)) THEN
            z(0:anomaly%Nz)=anomaly%z
            z(anomaly%Nz+1:)=domain%z
            IF (PRESENT(Ns)) THEN
                Ns(1)=anomaly%Nz+2
                Ns(2)=SIZE(z)-1
            ENDIF
            IF (PRESENT(Nr)) THEN
                Nr(1)=1
                Nr(2)=anomaly%Nz
            ENDIF
        ELSE
            PRINT*, "UNSUPPORTED COMBINATION OF ANOMALY AND DOMAIN IN", __FILE__
            STOP 2
        ENDIF
        DEALLOCATE(anomaly%z)
        IF (ALLOCATED(anomaly%dz)) DEALLOCATE(anomaly%dz)
        anomaly%Nz=SIZE(z)-1
        ALLOCATE(anomaly%z(0:anomaly%Nz))
        anomaly%z=z
        ALLOCATE(anomaly%dz(1:anomaly%Nz))
        anomaly%dz=anomaly%z(1:)-anomaly%z(:anomaly%Nz-1)

        IF (ALLOCATED(anomaly%siga)) DEALLOCATE(anomaly%siga)
        IF (ALLOCATED(anomaly%epsa)) DEALLOCATE(anomaly%epsa)
        IF (ALLOCATED(anomaly%Lnumber)) DEALLOCATE(anomaly%Lnumber)
        IF (ALLOCATED(anomaly%sigt)) DEALLOCATE(anomaly%sigt)

    ENDSUBROUTINE

    SUBROUTINE SET_BKG_LAYERS(bkg, anomaly)
        TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
        TYPE(ANOMALY_TYPE),INTENT(INOUT)::anomaly
       
        IF (ALLOCATED(anomaly%Lnumber)) DEALLOCATE(anomaly%Lnumber) 
        ASSOCIATE(Nz=>anomaly%Nz)
            ALLOCATE(anomaly%Lnumber(0:Nz))
            anomaly%Lnumber(1:Nz)=GetLayer((anomaly%z(0:Nz-1)+anomaly%z(1:Nz))/2d0,bkg)
            anomaly%Lnumber(0)=GetLayer(anomaly%z(0)*(1d0-1d-7),bkg)
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE NORMALIZE_MODEL(r,anomaly,bkg)
        REAL(REALPARM),INTENT(IN)::r
        TYPE(ANOMALY_TYPE),INTENT(INOUT)::anomaly
        TYPE (BKG_DATA_TYPE),INTENT(INOUT)::bkg
        REAL(REALPARM)::freq
        anomaly%dx=anomaly%dx/r
        anomaly%dy=anomaly%dy/r
        anomaly%z=anomaly%z/r
        anomaly%dz=anomaly%dz/r
        bkg%thick=bkg%thick/r
        bkg%depth=bkg%depth/r
        freq=bkg%freq*r*r
        CALL Set_Freq(bkg,freq)
    ENDSUBROUTINE

    SUBROUTINE COPY_RECVS(recvs_in,recvs)
        TYPE (RECEIVERS_TYPE),INTENT(IN)::recvs_in
        TYPE (RECEIVERS_TYPE),INTENT(INOUT)::recvs
        INTEGER::I,Nd,Nz,Nm,Nr
        Nr=recvs_in%Nr
        Nd=recvs_in%Nd
        recvs%Nr=Nr
        recvs%Nd=Nd
        CALL DELETE_RECVS(recvs)
        ALLOCATE(recvs%doms(Nd))
        DO I=1,Nd
            Nz=recvs_in%doms(I)%Nd
            Nm=recvs_in%doms(I)%Nm
            ALLOCATE(recvs%doms(I)%depth(Nz))
            ALLOCATE(recvs%doms(I)%recv_layer(Nz)) 
            ALLOCATE(recvs%doms(I)%anom_cell(Nz))
            ALLOCATE(recvs%doms(I)%xshift(Nm)) 
            ALLOCATE(recvs%doms(I)%yshift(Nm))

            recvs%doms(I)%depth=recvs_in%doms(I)%depth 
            recvs%doms(I)%recv_layer=recvs_in%doms(I)%recv_layer 
            recvs%doms(I)%anom_cell=recvs_in%doms(I)%anom_cell
            recvs%doms(I)%xshift=recvs_in%doms(I)%xshift 
            recvs%doms(I)%yshift=recvs_in%doms(I)%yshift
            recvs%doms(I)%Nd=Nz 
            recvs%doms(I)%Nm=Nm 
        ENDDO
    ENDSUBROUTINE
    SUBROUTINE DELETE_RECVS(recvs)
        TYPE(RECEIVERS_TYPE),INTENT(INOUT)::recvs
        INTEGER::I
        IF (ALLOCATED(recvs%doms)) THEN
            DO I=1,SIZE(recvs%doms)
                IF (ALLOCATED(recvs%doms(I)%depth)) DEALLOCATE (recvs%doms(I)%depth)
                IF (ALLOCATED(recvs%doms(I)%recv_layer)) DEALLOCATE (recvs%doms(I)%recv_layer)
                IF (ALLOCATED(recvs%doms(I)%anom_cell)) DEALLOCATE (recvs%doms(I)%anom_cell)
                IF (ALLOCATED(recvs%doms(I)%xshift)) DEALLOCATE (recvs%doms(I)%xshift)
                IF (ALLOCATED(recvs%doms(I)%yshift)) DEALLOCATE (recvs%doms(I)%yshift)
            ENDDO
            DEALLOCATE(recvs%doms)
        ENDIF
    ENDSUBROUTINE

    FUNCTION GetLayerArray(z,bkg) RESULT(lnum)
        REAL (KIND = RealParm), INTENT(IN) ::z(:)
        TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
        INTEGER ::lnum(SIZE(z))
        INTEGER ::I
        DO I=1,SIZE(z)
            lnum(I)=GetLayerSingle(z(I),bkg)
        ENDDO
    END FUNCTION
    FUNCTION GetLayerSingle(z,bkg) RESULT(lnum)
        REAL (KIND = RealParm), INTENT(IN) ::z
        TYPE (BKG_DATA_TYPE),INTENT(IN)::bkg
        INTEGER ::lnum
        IF (ABS(z)<1d-15) THEN
            lnum=0
            RETURN
        ENDIF

        IF (z<0) THEN
            lnum=-1
            RETURN
        ENDIF

        IF (bkg%Nl==1) THEN
            lnum=1
            RETURN
        ENDIF

        lnum=1
        IF (z>bkg%depth(bkg%Nl-1)) THEN
            lnum=bkg%Nl
            RETURN
        ELSE
            DO WHILE (z>bkg%depth(lnum))
                lnum=lnum+1
            ENDDO
        ENDIF
    END FUNCTION

    SUBROUTINE SET_FREQ(bkg,f)
        TYPE (BKG_DATA_TYPE),INTENT(INOUT)::bkg
        REAL(KIND=RealParm),INTENT(IN)::f
        bkg%freq=f
        bkg%omega=f*2D0*PI
#ifndef NO_DISPLACEMENT_CURRENTS
        bkg%csigma(0)=bkg%sigma_space-C_IONE*bkg%omega*EPS0
        bkg%csigma(1:)=bkg%sigma-C_IONE*bkg%omega*EPS0
#else
        bkg%csigma(0)=bkg%sigma_space
        bkg%csigma(1:)=bkg%sigma
#endif
        bkg%k2=C_IONE*bkg%csigma*MU0*bkg%omega
        bkg%k=SQRT(bkg%k2)
        bkg%iwm=C_IONE*MU0*bkg%omega
    END SUBROUTINE


    SUBROUTINE SET_MODEL_DATA(recv,anomaly,bkg)
        TYPE (RECEIVER_TYPE),INTENT(INOUT)::recv
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        TYPE (BKG_DATA_TYPE),TARGET,INTENT(IN)::bkg
        INTEGER::I,Nr,l,Iz
        REAL(REALPARM)::zrecv
        zrecv=recv%zrecv
        recv%recv_layer=MAX(GetLayer(zrecv,bkg),1)
        IF (zrecv<=anomaly%z(0)) THEN
            recv%anom_cell=0
        ELSEIF (zrecv>=anomaly%z(anomaly%Nz)) THEN
            recv%anom_cell=anomaly%Nz+1
        ELSE
            DO Iz=1,anomaly%Nz
                IF (zrecv>anomaly%z(Iz-1) .AND. zrecv<=anomaly%z(Iz)) THEN
                    recv%anom_cell=Iz
                    EXIT
                ENDIF
            ENDDO
        ENDIF
    END SUBROUTINE

    SUBROUTINE PREPARE_RECV_DOMAINS(recvs,anomaly,bkg)
        TYPE (RECEIVERS_TYPE),INTENT(INOUT)::recvs
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        TYPE (BKG_DATA_TYPE),TARGET,INTENT(IN)::bkg
        TYPE (RECEIVER_TYPE)::recv
        INTEGER::I,J
        REAL(REALPARM)::tmp
        DO I=1,recvs%Nd
            DO J=1,recvs%doms(I)%Nd
                recv%zrecv=recvs%doms(I)%depth(J)
                CALL SET_MODEL_DATA(recv,anomaly,bkg)
                recvs%doms(I)%anom_cell(J)=recv%anom_cell
                recvs%doms(I)%recv_layer(J)=recv%recv_layer
#ifdef RECIEVERS_AT_CELL_BORDERS
                !Enforce reciever to be placed at the bottom of the corresponding cell
                IF (recv%anom_cell>0 .AND. recv%anom_cell<=anomaly%Nz) THEN
                    recvs%doms(I)%depth(J)=&
                        anomaly%z(recv%anom_cell)
                ENDIF
#endif
            ENDDO
        ENDDO
    END SUBROUTINE

    

    SUBROUTINE PrepareRecvs2(recvs,anomaly,bkg)
        TYPE (RECEIVER_TYPE),POINTER,INTENT(INOUT)::recvs(:)
        TYPE (ANOMALY_TYPE),INTENT(IN)::anomaly
        TYPE (BKG_DATA_TYPE),TARGET,INTENT(IN)::bkg
        INTEGER::I,Nr,l
        REAL(REALPARM)::zrecv
        Nr=SIZE(recvs)
        DO I=1,Nr
            zrecv=recvs(I)%zrecv
            recvs(I)%recv_layer=MAX(GetLayer(zrecv,bkg),1)
            IF (zrecv<=anomaly%z(0)) THEN
                recvs(I)%anom_cell=0

            ELSEIF (zrecv>=anomaly%z(anomaly%Nz)) THEN
                recvs(I)%anom_cell=anomaly%Nz+1
            ELSE
                l=1
                DO WHILE (zrecv>anomaly%z(l))
                    l=l+1
                ENDDO
                recvs(I)%anom_cell=l
            ENDIF
        ENDDO
    END SUBROUTINE
    SUBROUTINE AllocateSiga(anomaly)
        TYPE (ANOMALY_TYPE),INTENT(INOUT)::anomaly
        IF (ALLOCATED(anomaly%siga))    DEALLOCATE(anomaly%siga)
        ALLOCATE(anomaly%siga(anomaly%Nz,anomaly%Nx,anomaly%Ny_loc))
    ENDSUBROUTINE

ENDMODULE

