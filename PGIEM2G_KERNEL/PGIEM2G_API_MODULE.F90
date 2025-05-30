!Copyright (c) 2020 Mikhail Kruglyakov 
!This file is part of PGIEM2G.
!
!PGIEM2G is free software: you can redistribute it and/or modify
!it under the terms of the GNU General Public License as published by
!the Free Software Foundation, either version 2 of the License.
!
!PGIEM2G is distributed in the hope that it will be useful,
!but WITHOUT ANY WARRANTY; without even the implied warranty of
!MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!GNU General Public License for more details.
!
!You should have received a copy of the GNU General Public License
!along with PGIEM2G.  If not, see <http://www.gnu.org/licenses/>.
!
!
!
MODULE PGIEM2G_API_MODULE

    USE CONST_MODULE
    USE MPI_MODULE

    USE IE_SOLVER_MODULE
    USE POLYNOMIAL_UTILITIES_MODULE

    USE FIELDS_AND_CURRENTS_MODULE, ONLY: ALLOCATE_E, ALLOCATE_EH

    USE MEMORY_MANAGER_MODULE
    USE PGIEM2G_LOGGER_MODULE
    USE POLYNOMIAL_UTILITIES_MODULE
    USE CALC_A2A_TENSOR_MODULE

    USE CALC_A2O_TENSOR_MODULE
    USE PGIEM2G_APPLY_OPERATOR_A2A_MODULE
    USE OPERATORS_MODULE
    USE OPERATOR_A2A_MODULE
    USE OPERATOR_A2O_MODULE
    USE PGIEM2G_APPLY_OPERATOR_A2O_MODULE
    USE MT_SOURCE_MODULE
    USE ALIGNED_MEMORY_MANAGER
    USE DATA_TYPES_MODULE   

    IMPLICIT NONE

    PRIVATE
    INTERFACE SET_ANOMALOUS_CONDUCTIVITY
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_IE_SCALAR            
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_RC_SCALAR            
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_IE_TENSOR            
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_RC_TENSOR            
    ENDINTERFACE

#ifndef intel_compiler
    PUBLIC :: PREPARE_PGIEM2G_RUN
#else
    PUBLIC :: INIT_PGIEM2G_INTEL
#endif

    PUBLIC :: EX, EY, EZ, HX, HY, HZ

    PUBLIC :: BKG_DATA_TYPE,ANOMALY_TYPE, RECEIVER_TYPE, POL_ORDER_TYPE
    PUBLIC :: CREATE_POL_DATA
    PUBLIC :: SET_BKG_LAYERS 

    PUBLIC :: OPERATOR_A2A
    PUBLIC :: PREPARE_OPERATOR_A2A, SET_FREQ, SET_ANOMALOUS_CONDUCTIVITY
    PUBLIC :: DELETE_OPERATOR_A2A, DELETE_OPERATOR_A2O
    PUBLIC :: CalcIntegralGreenTensor
    PUBLIC :: CALC_FFT_OF_A2A_KERNEL
    PUBLIC :: SolveEquation, FGMRES_CTL_TYPE
    PUBLIC::  APPLY_IE_OP, APPLY_PRECOND, APPLY_IE_ZEROS,APPLY_GREENS_OPERATOR
    PUBLIC :: APPLY_TO_CURRENT, APPLY_TO_FIELD
    PUBLIC :: ALLOCATE_E, ALLOCATE_EH

    PUBLIC ::OPERATOR_A2O
    PUBLIC :: ALLOCATE_OPERATOR_A2O, SET_FAKE_CONDUCTIVITY

    PUBLIC  :: CalcRecalculationGreenTensor, CALC_FFT_OF_A2O_KERNEL, ReCalculation
    PUBLIC  ::PREPARE_OPERATOR_S2A, CALC_SRC_TO_ANOMALY_TENSOR
    PUBLIC :: APPLY_SRC_TO_ANOMALY_OPERATOR
    PUBLIC :: PLANE_WAVE, PlaneWaveIntegralP2

    PUBLIC :: Calculate_Adjoint_RHS
    PUBLIC :: SHRINK_ANOMALOUS_CONDUCTIVITY_TO_LOW_CONTRAST
    PUBLIC :: UPDATE_REAL_PART_OF_ANOMALOUS_CONDUCTIVITY
    PUBLIC :: COMPLEX_ALLOCATOR
    PUBLIC :: COMPLEX_DEALLOCATOR
CONTAINS

    SUBROUTINE INIT_PGIEM2G_INTEL(NO_CACHE_OP)
        LOGICAL, INTENT(IN) :: NO_CACHE_OP
        PROCEDURE(COMPLEX_ALLOCATOR), POINTER  :: alloc_ptr
        PROCEDURE(COMPLEX_DEALLOCATOR), POINTER :: free_ptr
            IF (NO_CACHE_OP) THEN
                alloc_ptr=>GEMMIE_COMPLEX_ALLOCATOR
            ELSE
                alloc_ptr=>GEMMIE_COMPLEX_ALLOCATOR_ZERO_TOL
            ENDIF
            free_ptr=>GEMMIE_COMPLEX_DEALLOCATOR
            CALL PREPARE_PGIEM2G_RUN(alloc_ptr, free_ptr)
    ENDSUBROUTINE
    
    SUBROUTINE PREPARE_PGIEM2G_RUN(alloc_ptr,free_ptr)
        PROCEDURE(COMPLEX_ALLOCATOR), POINTER, INTENT(IN)::alloc_ptr
        PROCEDURE(COMPLEX_DEALLOCATOR), POINTER, INTENT(IN)::free_ptr
        IF (ASSOCIATED(alloc_ptr) .AND. ASSOCIATED(free_ptr)) THEN
            CALL SET_ALLOCATOR(alloc_ptr,free_ptr)
        ELSE 
            CALL SET_DEFAULT_MEMORY_MANAGER()
        ENDIF

	CALL PRINT_PGIEM2G_OPTIONS()
ENDSUBROUTINE

    SUBROUTINE PRINT_PGIEM2G_OPTIONS()
#ifndef MPI_TIMER
        CALL LOGGER("Timer is based on SYSTEM_CLOCK")
#else
        CALL LOGGER("Timer is based on MPI_Wtime()")
#endif

#ifdef NO_SINGULARITY
        CALL LOGGER("====================================================")
        CALL LOGGER("SPECIAL TESTING CASE!!!!: NO SINGULARITY IN KERNEL  ")
        CALL LOGGER("====================================================")
#endif

#ifdef UNIFORM_SPACE
        CALL LOGGER("====================================================")
        CALL LOGGER("SPECIAL TESTING CASE!!!!:  KERNEL FOR UNIFORM SPACE  ")
        CALL LOGGER("====================================================")
#endif

        CALL POLYNOMIALS_INITIALIZATION()

        CALL PRINT_CALC_NUMBER("Supported lateral polynomials with order up to:",MAX_LATERAL_ORDER)

#if defined(FORBID_RECIEVERS_INSIDE_CELLS) || defined(RECIEVERS_AT_CELL_BORDERS)
        CALL LOGGER("Recievers inside the anomaly cells are UNSUPPORTED in this build!")
        !CALL PRINT_CALC_NUMBER("Supported vertical polynomials with order up to:", NP_MAX)
#else
        CALL PRINT_CALC_NUMBER("Supported vertical polynomials with order up to:", MAX_VERTICAL_ORDER)
#endif

#ifdef PWC_SOURCE
        CALL LOGGER("The distributed source MUST be piece-wise constant!")
#endif

#ifdef GURU_INTERFACE_ENABLE
#ifndef OLD_CONVOLUTION
        CALL LOGGER("Linear convolution is used in weights calculation")
#else
        CALL LOGGER("Cyclic convolution is used in weights calculation")
#endif

#ifndef QUADWEIGHTS
        CALL LOGGER("Convolution weights are computed using double	 precision")
#else
        CALL LOGGER("Convolution weights are computed using QUADRUPLE	 precision")
#endif

#ifndef LONGTRANSFORM
        CALL LOGGER("Length of input/output for filters is 1024 ")
#else
        CALL LOGGER("Length of input/output for filters is 2048 ")
#endif
#endif

#ifndef NO_DISPLACEMENT_CURRENTS 
        CALL LOGGER("Displacement currents are modelled")
#else
        CALL LOGGER("Displacement currents are ignored")
#endif

    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_OPERATOR_A2O(depths, xshifts, yshifts, anomaly, bkg, porder, comm, threads_ok, rc_op)
        REAL(REALPARM), INTENT(IN) :: depths(:), xshifts(:), yshifts(:)
        TYPE (ANOMALY_TYPE),INTENT(INOUT)::anomaly
        TYPE(BKG_DATA_TYPE),INTENT(IN)::bkg
        TYPE(POL_ORDER_TYPE)::porder
        INTEGER(MPI_CTL_KIND),INTENT(IN)::comm 
        LOGICAL,INTENT(IN) :: threads_ok
        TYPE(OPERATOR_A2O),INTENT(INOUT)::rc_op
        TYPE (RECEIVERS_TYPE)::recvs
        INTEGER:: Nz, Nm
        ALLOCATE(recvs%doms(1))
        Nz=SIZE(depths)
        Nm=SIZE(xshifts)
        recvs%Nd=1
        recvs%Nr=Nz*Nm
        ALLOCATE(recvs%doms(1)%depth(Nz))
        recvs%doms(1)%depth=depths
        recvs%doms(1)%Nd=Nz
        recvs%doms(1)%Nm=Nm
        ALLOCATE(recvs%doms(1)%recv_layer(Nz))
        ALLOCATE(recvs%doms(1)%anom_cell(Nz))
        ALLOCATE(recvs%doms(1)%xshift(Nm))
        ALLOCATE(recvs%doms(1)%yshift(Nm))
        recvs%doms(1)%xshift=xshifts
        recvs%doms(1)%yshift=yshifts
        CALL PREPARE_RECV_DOMAINS(recvs,anomaly,bkg)
        CALL PREPARE_OPERATOR_A2O(rc_op, anomaly, bkg, recvs, porder, comm, threads_ok)

    ENDSUBROUTINE

    SUBROUTINE SET_FAKE_CONDUCTIVITY(rc_op)
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        INTEGER::Ix,Iy,Iz
        rc_op%UPSCALING=.FALSE.
        IF (rc_op%real_space) THEN
            IF (ASSOCIATED(rc_op%csiga)) DEALLOCATE(rc_op%csiga)
            ALLOCATE(rc_op%csiga(rc_op%Nx,rc_op%Ny_loc,rc_op%col%Nz))
            DO Iz=1,rc_op%col%Nz
                DO Iy=1,rc_op%Ny_loc
                    DO Ix=1,rc_op%Nx
                        rc_op%csiga(Ix,Iy,Iz)=C_ONE+rc_op%csigb(Iz)
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_IE_SCALAR(ie_op,siga,freq)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        REAL(REALPARM),INTENT(IN),POINTER::siga(:,:,:)
        REAL(REALPARM),INTENT(IN)::freq
        COMPLEX(REALPARM), POINTER :: p(:)
        REAL(REALPARM)::w
        INTEGER::Ix,Iy,Iz
        ie_op%UPSCALING=.FALSE.
        IF (ie_op%real_space) THEN
            IF (ASSOCIATED(ie_op%csiga)) CALL FREE_GEMMIE_BUFFER(ie_op%csiga)
            CALL ALLOCATE_GEMMIE_BUFFER(SIZE(siga), p)
            ie_op%csiga(1:ie_op%Nx, 1:ie_op%Ny_loc, 1:ie_op%col%Nz)=>p
            w=freq*PI*R_TWO
            DO Iz=1,ie_op%col%Nz
                DO Iy=1,ie_op%Ny_loc
                    DO Ix=1,ie_op%Nx
#ifndef NO_DISPLACEMENT_CURRENTS
                        ie_op%csiga(Ix,Iy,Iz)=siga(Iz,Ix,Iy)-C_IONE*w*EPS0  
#else
                        ie_op%csiga(Ix,Iy,Iz)=siga(Iz,Ix,Iy)    
#endif
                    ENDDO
                ENDDO
            ENDDO
        ENDIF

    ENDSUBROUTINE
    
    SUBROUTINE SHRINK_ANOMALOUS_CONDUCTIVITY_TO_LOW_CONTRAST(ie_op, th)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        REAL(REALPARM), INTENT(IN) :: th
        REAL(REALPARM):: sig, sigb, q
        INTEGER::Ix,Iy,Iz
        IF (ie_op%real_space) THEN
            DO Iz=1,ie_op%col%Nz
                sigb=REAL(ie_op%csigb(Iz), REALPARM)
                DO Iy=1,ie_op%Ny_loc
                    DO Ix=1,ie_op%Nx
                        sig=REAL(ie_op%csiga(Ix, Iy, Iz), REALPARM)
                        q=AIMAG(ie_op%csiga(Ix, Iy, Iz))
                        IF (sig>sigb) THEN
                            sig=MIN(sig, sigb*th)
                        ELSE
                            sig=MAX(sig, sigb/th)
                        ENDIF
                       ie_op%csiga(Ix,Iy,Iz)=CMPLX(sig, q, REALPARM)
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE UPDATE_REAL_PART_OF_ANOMALOUS_CONDUCTIVITY(ie_op, sig_re)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        REAL(REALPARM), INTENT(IN) :: sig_re(:,:,:)
        REAL(REALPARM):: q, sig
        INTEGER::Ix,Iy,Iz
        IF (ie_op%real_space) THEN
            DO Iz=1,ie_op%col%Nz
                DO Iy=1,ie_op%Ny_loc
                    DO Ix=1,ie_op%Nx
                        q=AIMAG(ie_op%csiga(Ix,Iy,Iz))
                        sig=sig_re(Iz,Ix,Iy)
                        ie_op%csiga(Ix,Iy,Iz)=&
                            CMPLX(sig, q, REALPARM)
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_IE_TENSOR(ie_op,GammaT)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        COMPLEX(REALPARM),INTENT(IN),POINTER::GammaT(:,:,:,:,:)
        INTEGER:: Nc
        ie_op%UPSCALING=.TRUE.
        IF (ie_op%real_space) THEN
            IF (ASSOCIATED(ie_op%csiga)) DEALLOCATE(ie_op%csiga)
            IF (ASSOCIATED(ie_op%GammaT)) DEALLOCATE(ie_op%GammaT)
            Nc=SIZE(GammaT,1)
            ALLOCATE(ie_op%GammaT(Nc,Nc,ie_op%col%Nz,ie_op%Nx,ie_op%Ny_loc))
            ie_op%GammaT=GammaT
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_RC_SCALAR(rc_op,siga,freq)
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        REAL(REALPARM),INTENT(IN),POINTER::siga(:,:,:)
        REAL(REALPARM),INTENT(IN)::freq
        REAL(REALPARM)::w
        INTEGER::Ix,Iy,Iz
        rc_op%UPSCALING=.FALSE.
        IF (rc_op%real_space) THEN
            IF (ASSOCIATED(rc_op%csiga)) DEALLOCATE(rc_op%csiga)
            ALLOCATE(rc_op%csiga(rc_op%Nx,rc_op%Ny_loc,rc_op%col%Nz))
            w=freq*PI*2
            DO Iz=1,rc_op%col%Nz
                DO Iy=1,rc_op%Ny_loc
                    DO Ix=1,rc_op%Nx
#ifndef NO_DISPLACEMENT_CURRENTS
                        rc_op%csiga(Ix,Iy,Iz)=siga(Iz,Ix,Iy)-C_IONE*w*EPS0  
#else
                        rc_op%csiga(Ix,Iy,Iz)=siga(Iz,Ix,Iy)    
#endif
                    ENDDO
                ENDDO
            ENDDO
        ENDIF

    ENDSUBROUTINE
    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_RC_TENSOR(rc_op,GammaT)
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        COMPLEX(REALPARM),INTENT(IN),POINTER::GammaT(:,:,:,:,:)
        INTEGER :: Nc
        rc_op%UPSCALING=.TRUE.
        IF (rc_op%real_space) THEN
            IF (ASSOCIATED(rc_op%csiga)) DEALLOCATE(rc_op%csiga)
            IF (ASSOCIATED(rc_op%GammaT)) DEALLOCATE(rc_op%GammaT)
            Nc=SIZE(GammaT,1)
            ALLOCATE(rc_op%GammaT(Nc,Nc,rc_op%col%Nz,rc_op%Nx,rc_op%Ny_loc))
            rc_op%GammaT=GammaT
        ENDIF

    ENDSUBROUTINE
ENDMODULE
