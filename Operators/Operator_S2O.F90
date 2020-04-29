
MODULE  S2O_OPERATOR_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE TIMER_MODULE
    USE LOGGER_MODULE
    USE INTEGRAL_OPERATORS_MODULE
    USE SERIES_ASYMPTOTICS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE

    USE RADIAL_DATA_TYPES_MODULE
    USE Lateral_Integration_Utilities
    USE TABLE_FUNCTIONS
    USE MAPPERS_MODULE
    USE LATERAL_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    USE IO_UTILITIES
    USE FFT_Module
    USE CTL_TYPES
    IMPLICIT NONE
    PRIVATE 


    INTERFACE SET_ANOMALOUS_CONDUCTIVITY
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_S2O
    ENDINTERFACE

    INTERFACE PREPARE_OPERATOR
        MODULE PROCEDURE PREPARE_OPERATOR_S2O
    ENDINTERFACE

    INTERFACE DUMP_TENSOR_COMPONENT
        MODULE PROCEDURE DUMP_TENSOR_COMPONENT_S2O
    ENDINTERFACE

    LOGICAL, PARAMETER, PUBLIC:: DUMP_E=.TRUE.
    LOGICAL, PARAMETER, PUBLIC:: DUMP_H= .NOT. DUMP_E


    PUBLIC :: OPERATOR_D2O
    PUBLIC :: PREPARE_OPERATOR
    PUBLIC :: CALCULATE_S2O
    PUBLIC :: BARRIER 
    PUBLIC :: SET_ANOMALOUS_CONDUCTIVITY
    PUBLIC ::  DUMP_TENSOR_COMPONENT
    !    PUBLIC :: PRINT_IE_FOR_CMP, DUMP_TENSOR_COMPONENT

CONTAINS
!#define dump_series

    SUBROUTINE PREPARE_OPERATOR_S2O(bkg, anomaly, cpt,  comm, thetas_obs, r_obs, S2O_OP)
        TYPE(BACKGROUND_TYPE), INTENT(IN) :: bkg
        TYPE(DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        TYPE(COMPUTATIONAL_PARAMETERS_TYPE), INTENT(IN) :: cpt
        INTEGER (MPI_CTL_KIND), INTENT(IN) :: comm
        REAL(DP), INTENT(IN) :: r_obs
        REAL(DP), INTENT(IN) :: thetas_obs(:)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        TYPE(BACKGROUND_TYPE) :: tmp_bkg
        TYPE(DOMAIN_SHAPE_TYPE) :: tmp_domain
        REAL(DP) :: anom_bnd(2)

        S2O_OP%r_obs=r_obs

        CALL ADD_LAYER_TO_DOMAIN(r_obs, anomaly, bkg, tmp_domain, tmp_bkg)

        CALL PREPARE_OPERATOR(tmp_bkg, tmp_domain, cpt,  comm, S2O_OP%IE_OP, thetas_obs)


        S2O_OP%L_obs=GET_OBS_LAYER_INDEX(r_obs, S2O_OP%IE_OP%bkg%R)
        anom_bnd(1)=anomaly%r(0)
        anom_bnd(2)=anomaly%r(anomaly%Nr)
        S2O_OP%L_src=GET_BACKGROUND_LAYER_INDEX(anom_bnd, S2O_OP%IE_OP%bkg%R)

        S2O_OP%Nr_src=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
        S2O_OP%IE_OP%TENSOR_TYPE=RC_EH_KERNEL
        S2O_OP%IE_OP%TN_rr=17*S2O_OP%Nr_src
        

        IF (ALLOCATED(S2O_OP%theta_obs)) DEALLOCATE(S2O_OP%theta_obs)
        ALLOCATE(S2O_OP%theta_obs(SIZE(thetas_obs)))
        S2O_OP%theta_obs=thetas_obs    
        S2O_OP%Ntheta_obs=SIZE(thetas_obs)

        IF (ALLOCATED(S2O_OP%siga))   DEALLOCATE(S2O_OP%siga)


#ifndef dump_series

        CALL PREPARE_TABLES_FOR_GREENS_SCALARS(S2O_OP%IE_OP)


#endif
    ENDSUBROUTINE

!#define dump_scalar
    SUBROUTINE CALCULATE_S2O(freq, S2O_OP, siga)
        REAL(DP), INTENT(IN) :: freq
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        REAL(DP), INTENT(IN), OPTIONAL :: siga(:,:,:)

        INTEGER:: Ir_s 
        INTEGER:: L

        CALL ALLOCATE_SERIES_S2O(S2O_OP)

        ASSOCIATE(bkg=>S2O_OP%IE_OP%bkg, Domain=>S2O_OP%IE_OP%Domain,&
                Nterms=>S2O_OP%IE_OP%Nterms, mpi=>S2O_OP%IE_OP%mpi,&
                IE_OP=>S2O_OP%IE_OP, rad_op=>S2O_OP%IE_OP%rad_op, &
                SERIES=>S2O_OP%IE_OP%SERIES, GR_TABLE=>S2O_OP%IE_OP%GR_TABLE)

            IF (PRESENT(siga)) THEN
                CALL SET_OPTIMAL_CONDUCTIVITY(siga, S2O_OP%L_src, &
                    Domain%GLOBE,  mpi, BKG)
            ENDIF

            CALL SET_MODEL_RADIUS(bkg)

            CALL SET_FREQUENCY(freq, bkg)

            CALL VALIDATE_FOR_INTEGRATION(S2O_OP%L_src, bkg)

            IF (PRESENT(siga)) THEN
                CALL SET_ANOMALOUS_CONDUCTIVITY(siga, S2O_OP)
            ELSEIF (ALLOCATED(S2O_OP%siga)) THEN
                DEALLOCATE(S2O_OP%siga)
            ENDIF

            CALL PREPARE_SPECTRAL_OPERATOR(IE_OP)


            CALL LOGGER("SERIES CALCULATION STARTED")
            L=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
            DO Ir_s=1, L
                CALL INTEGRATE_RADIAL_D2O(bkg, rad_op, Ir_s,&
                    S2O_OP%L_obs, S2O_OP%IE_OP%Nterms_loc, SERIES)

            ENDDO

            CALL GATHER_SERIES(IE_OP)
            CALL LOGGER("SERIES WERE OBTAINED")
#ifdef dump_series
                CALL DUMP_SERIES_S2O_1(S2O_OP)
#endif
            

            CALL SERIES_TO_TABLE_FUNC(S2O_OP%IE_OP%SERIES, L, 1, S2O_OP%IE_OP%GR_TABLE, mpi)
            CALL DEALLOCATE_SERIES(S2O_OP)

            CALL LOGGER("SCALARS WERE OBTAINED")
            CALL SET_QS_BY_LAT_CMPS(S2O_OP%IE_OP%GR_TABLE)
#ifdef dump_scalar
            CALL DUMP_S2O_SCALARS(GR_TABLE, mpi)
            CALL FINALIZE_GEMMIE()
            STOP "DUMP SCALARS"
#endif
            CALL FINALIZE_DISTRIBUTED_MAPPER(IE_OP%GRID_LAT, IE_OP%GR_TABLE%QUADRATURE_SWITCHES, IE_OP%GR_TABLE%TABLE)
            PRINT*, IE_OP%GR_TABLE%TABLE%L_MAP%counters
            PRINT*, R_TWO*(ASIN(IE_OP%GR_TABLE%QUADRATURE_SWITCHES))/PI*180
            CALL LOGGER("MAPPER WAS FINALIZED")


            CALL INTEGRATE_S2O_COMPONENTS_LATERALLY(S2O_OP)
            CALL LOGGER("INTEGRATION IS DONE")
#define gather_tensor
#ifdef gather_tensor
            CALL GATHER_TENSOR(S2O_OP)
#endif

            CALL CALC_FFT_S2O(S2O_OP)
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_S2O(siga, IE_OP )
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: IE_OP
        REAL(DP), INTENT(IN) :: siga(:,:,:)

        IF (ALLOCATED(IE_OP%siga))   DEALLOCATE(IE_OP%siga)
        ASSOCIATE(Nr=>IE_OP%IE_OP%Domain%Nr,&
                Nt=>IE_OP%IE_OP%Domain%Ntheta, &
                Nphi_a=>IE_OP%IE_OP%Domain%Nphi_loc,&
                w=>IE_OP%IE_OP%BKG%w)
            ALLOCATE(IE_OP%siga(Nr, Nt, &
                Nphi_a(1): Nphi_a(2)))

            IE_OP%siga=siga-C_IONE*w*EPS0
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_SERIES_S2O( S2O_OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        INTEGER :: I,L 
        ASSOCIATE(Nterms=>S2O_OP%IE_OP%Nterms, &
                SERIES=>S2O_OP%IE_OP%SERIES,  Nr=>S2O_OP%IE_OP%Domain%Nr)
            ALLOCATE(S2O_OP%IE_OP%SERIES(RC_E_LP:RC_H_RL))
            L=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
            DO I=RC_E_LP, RC_H_RL
                CALL ALLOCATE_SERIES(Nterms, L, S2O_OP%IE_OP%SERIES(I))
            ENDDO

        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_SERIES_S2O(mpi, SC_COEFFS)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT)  :: SC_COEFFS(1:,1:)
        INTEGER :: I

        DO I=1, N_S2O_SCALARS
            CALL GATHER_ARRAY(SC_COEFFS(:,I), mpi)
        ENDDO

    ENDSUBROUTINE


    SUBROUTINE DUMP_SERIES_S2O_1(S2O_OP) 
        TYPE (OPERATOR_D2O), INTENT(IN) :: S2O_OP
        CHARACTER(len=*), PARAMETER :: fnames(9)=[ &
            "RC_E_LP.dat",&
            "RC_E_LT.dat",&
            "RC_E_LR.dat",&
            "RC_E_RL.dat",&
            "RC_E_RR.dat",&
            "RC_H_LP.dat",&
            "RC_H_LT.dat",&
            "RC_H_LR.dat",&
            "RC_H_RL.dat" ]

        INTEGER :: I
        ASSOCIATE( SERIES=>S2O_OP%IE_OP%SERIES,&
                mpi=>S2O_OP%IE_OP%mpi)
            IF (mpi%master) THEN 
                DO I=RC_E_LP, RC_H_RL
                    CALL DUMP_ARRAY_CHARACTER(SERIES(I)%S(:, 1), fnames(I))
                    IF (SERIES(I)%Nrr>1)& 
                        CALL DUMP_ARRAY_CHARACTER(SERIES(I)%S(:, 2), "Q2_"//fnames(I))
                ENDDO
            ENDIF
        ENDASSOCIATE
        CALL FINALIZE_GEMMIE()
        STOP "DUMP SERIES"
    ENDSUBROUTINE

    SUBROUTINE DUMP_S2O_SCALARS(GR_TABLE, mpi)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT)  :: GR_TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        CHARACTER(len=*), PARAMETER :: fnames(9)=[ &
            "G_RC_E_LP.dat",&
            "G_RC_E_LT.dat",&
            "G_RC_E_LR.dat",&
            "G_RC_E_RL.dat",&
            "G_RC_E_RR.dat",&
            "G_RC_H_LP.dat",&
            "G_RC_H_LT.dat",&
            "G_RC_H_LR.dat",&
            "G_RC_H_RL.dat" ]

        INTEGER :: I


        IF (mpi%me==0) THEN 
            DO I=RC_E_LP, RC_H_RL
                CALL DUMP_SCALAR(GR_TABLE, I, "Q1_"//fnames(I),1)
                IF (GR_TABLE%TF(1)%Nrr>1) CALL DUMP_SCALAR(GR_TABLE, I, "Q2_"//fnames(I),2)
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_S2O_COMPONENTS_LATERALLY(S2O_OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP


        INTEGER(C_INT64_T) :: cells(S2O_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        COMPLEX(DP) :: tensor_elems(S2O_OP%IE_OP%TN_rr,&
            S2O_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        INTEGER :: shifts(0: S2O_OP%IE_OP%mpi%comm_size)
        INTEGER :: Iphi, Itheta_r, Itheta_s
        INTEGER ::  J , KK, Ns1, Nr1,  I2, Ikind, K_chunk, L_chunk
        ASSOCIATE(Nr=>S2O_OP%Nr_src,  &
                Nphi_op=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc, &
                Ntheta=>S2O_OP%IE_OP%GRID_LAT%Ntheta,&
                Ntheta2=>S2O_OP%IE_OP%GRID_LAT%Ntheta2,&
                GRID=>S2O_OP%IE_OP%GRID_LAT,&
                INT_GRID=>S2O_OP%IE_OP%INT_GRID_LAT,&
                GR_TABLE=>S2O_OP%IE_OP%GR_TABLE,&
                TABLE=>S2O_OP%IE_OP%GR_TABLE%TABLE,&
                mpi=>S2O_OP%IE_OP%mpi)

            IF (Nphi_op(1) <= Nphi_op(2)) THEN
                ALLOCATE(S2O_OP%G_E(Nr, Ntheta, S2O_OP%Ntheta_obs, &
                    Nphi_op(1):Nphi_op(2), S2O_E_TT:S2O_E_RR))  
                ALLOCATE(S2O_OP%G_H(Nr, Ntheta, S2O_OP%Ntheta_obs, &
                    Nphi_op(1):Nphi_op(2), S2O_H_TT:S2O_H_RP))  
            ENDIF

            DO Ikind=1, SIZE(TABLE%L_MAP%counters)
                K_chunk=1
                CHUNKS_N: DO WHILE (K_chunk>0) 
                    CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi,&
                        [0, Ikind], K_chunk, cells, L_chunk, shifts)
                    IF (shifts(mpi%comm_size) <=0 ) EXIT CHUNKS_N
                    DO KK=1, L_chunk
                        CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                            Itheta_r, I2, J)
                        Ns1=INT_GRID(J)%WN_theta%Ng_s
                        Nr1=INT_GRID(J)%WN_phi%Ng_r
                        tensor_elems(:, KK) = INTEGRATE_G_COMPONENTS_SINGLE(&
                            &NR, GR_TABLE%TF,TABLE,Iphi-1,GRID%dphi,&
                            &GRID%thetas(Itheta_s-1:Itheta_s),&
                            &GRID%thetas_obs(Itheta_r),&
                            &Ns1,Nr1,&
                            Itheta_s-1, Itheta_r-1,&
                            INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
                    ENDDO
                    CALL REPACK_OUTPUT_OF_SINGLE_INTEGRATION(GRID, TABLE, mpi, &
                        & [0, Ikind], K_chunk, tensor_elems, &
                        shifts, Nr,  S2O_OP%G_E, S2O_OP%G_H)
                ENDDO CHUNKS_N
            ENDDO
            S2O_OP%G_H=S2O_OP%G_H*S2O_OP%IE_OP%BKG%ProblemRadius
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_S2O(S2O_OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        INTEGER :: N
        N=S2O_OP%IE_OP%GRID_LAT%Ntheta2*S2O_OP%Nr_src

        ASSOCIATE(G_E=>S2O_OP%G_E, G_H=>S2O_OP%G_H, &
                IE_OP=>S2O_OP%IE_OP, FFT_calc=>S2O_OP%IE_OP%FFT_calc )
            IF (IE_OP%GRID_LAT%Nphi_loc(1) <= IE_OP%GRID_LAT%Nphi_loc(2)) THEN
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_E(:,:,:,:, S2O_E_TT)) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_ASYM, G_E(:,:,:,:, S2O_E_TP))

                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_ASYM, G_E(:,:,:,:, S2O_E_TR))

                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_E(:,:,:,:, S2O_E_PP)) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_ASYM, G_E(:,:,:,:, S2O_E_PT)) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_ASYM, G_E(:,:,:,:, S2O_E_PR)) 

                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_E(:,:,:,:, S2O_E_RT)) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_ASYM, G_E(:,:,:,:, S2O_E_RP)) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_E(:,:,:,:, S2O_E_RR)) 

                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_ASYM, G_H(:,:,:,:, S2O_H_TT)) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_H(:,:,:,:, S2O_H_TP))
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_ASYM, G_H(:,:,:,:, S2O_H_TR))

                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_H(:,:,:,:, S2O_H_PT)) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_ASYM, G_H(:,:,:,:, S2O_H_PP)) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_H(:,:,:,:, S2O_H_PR)) 

                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_ASYM, G_H(:,:,:,:, S2O_E_RT)) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( &
                    FFT_calc, FFT_FWD, SET_SYMM, G_H(:,:,:,:, S2O_E_RP)) 
            ELSE
                CALL CALC_FFT_FOR_LARGE_ARRAY(N, & 
                    FFT_calc, FFT_FWD, SET_SYMM ) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_ASYM )

                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_ASYM )

                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_SYMM ) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_ASYM ) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_ASYM ) 

                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_SYMM ) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_ASYM ) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_SYMM ) 

                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_ASYM ) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_SYMM )
                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_ASYM )

                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_SYMM ) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_ASYM ) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_SYMM ) 

                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_ASYM ) 
                CALL CALC_FFT_FOR_LARGE_ARRAY( N, &
                    FFT_calc, FFT_FWD, SET_SYMM ) 
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE GATHER_TENSOR(S2O_OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        COMPLEX(DP) :: G_E1(0, 0, 0, 0, S2O_E_TT:S2O_E_RR)
        COMPLEX(DP) :: G_H1(0, 0, 0, 0, S2O_H_TT:S2O_E_RP)
        INTEGER ::  J
        IF (ALLOCATED(S2O_OP%G_E_tot)) DEALLOCATE(S2O_OP%G_E_tot)
        IF (ALLOCATED(S2O_OP%G_H_tot)) DEALLOCATE(S2O_OP%G_H_tot)
        ASSOCIATE(Nr=>S2O_OP%Nr_src,  &
                Ntheta=>S2O_OP%IE_OP%GRID_LAT%Ntheta,&
                G_E=>S2O_OP%G_E, G_H=>S2O_OP%G_H, &
                mpi=>S2O_OP%IE_OP%mpi)

            IF (S2O_OP%IE_OP%mpi%master) THEN
                ALLOCATE(S2O_OP%G_E_tot(Nr, Ntheta, S2O_OP%Ntheta_obs, &
                    1: S2O_OP%IE_OP%GRID_LAT%Nphi , S2O_E_TT:S2O_E_RR))  
                ALLOCATE(S2O_OP%G_H_tot(Nr, Ntheta, S2O_OP%Ntheta_obs, &
                    1: S2O_OP%IE_OP%GRID_LAT%Nphi, S2O_H_TT:S2O_H_RP))

                DO J=S2O_E_TT,S2O_E_RR
                    CALL GATHER_QUND_ARRAY_AT_MASTER(G_E(:,:,:,:,J), mpi, S2O_OP%G_E_tot(:,:,:,:,J)) 
                ENDDO

                DO J=S2O_H_TT,S2O_H_RP
                    CALL GATHER_QUND_ARRAY_AT_MASTER(G_H(:,:,:,:,J), mpi, S2O_OP%G_H_tot(:,:,:,:,J)) 
                ENDDO

            ELSE
                DO J=S2O_E_TT,S2O_E_RR
                    CALL GATHER_QUND_ARRAY_AT_MASTER(G_E(:,:,:,:,J), mpi, G_E1(:,:,:,:,J)) 
                ENDDO

                DO J=S2O_H_TT,S2O_H_RP
                    CALL GATHER_QUND_ARRAY_AT_MASTER(G_H(:,:,:,:,J), mpi, G_H1(:,:,:,:,J)) 
                ENDDO
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE DUMP_TENSOR_COMPONENT_S2O(S2O_OP, EH, I_cmp,  fname)
        TYPE (OPERATOR_D2O), INTENT(IN) :: S2O_OP
        LOGICAL, INTENT(IN) :: EH
        INTEGER, INTENT(IN) :: I_cmp
        INTEGER :: N_dims(5) 
        CHARACTER(len=*), INTENT(IN):: fname
        IF (S2O_OP%IE_OP%mpi%master) THEN 
            IF (EH .EQV. DUMP_E ) THEN
                N_dims=SHAPE(S2O_OP%G_E_tot)
                CALL DUMP_ARRAY_COMPLEX(N_dims(1:4), S2O_OP%G_E_tot(:, :, :,:, I_cmp), fname)
            ELSE
                N_dims=SHAPE(S2O_OP%G_H_tot)
                CALL DUMP_ARRAY_COMPLEX(N_dims(1:4), S2O_OP%G_H_tot(:, :, :,:, I_cmp), fname)
            ENDIF
        ENDIF
    ENDSUBROUTINE
ENDMODULE 
