
MODULE  S2O_OPERATOR_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE TIMER_MODULE
    USE LOGGER_MODULE
    USE INTEGRAL_OPERATORS_MODULE
    USE SERIES_ASYMPTOTICS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE Distributed_IO_Module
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
    USE GLOBE_SOURCES
    USE  CHECK_MEMORY
    IMPLICIT NONE
    PRIVATE 


    INTERFACE SET_ANOMALOUS_CONDUCTIVITY
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_S2O
    ENDINTERFACE

    INTERFACE PREPARE_OPERATOR
        MODULE PROCEDURE PREPARE_OPERATOR_S2O
    ENDINTERFACE

    INTERFACE DUMP_TENSOR_COMPONENT
        MODULE PROCEDURE DUMP_TENSOR_COMPONENT_S2O_2
    ENDINTERFACE

    INTERFACE CALC_FFT_OF_TENSOR
        MODULE PROCEDURE CALC_FFT_S2O
    ENDINTERFACE

    LOGICAL, PARAMETER, PUBLIC:: DUMP_E=.TRUE.
    LOGICAL, PARAMETER, PUBLIC:: DUMP_H= .NOT. DUMP_E


    PUBLIC :: OPERATOR_D2O
    PUBLIC :: PREPARE_OPERATOR
    PUBLIC :: CALCULATE_S2O
    PUBLIC :: BARRIER 
    PUBLIC :: SET_ANOMALOUS_CONDUCTIVITY
    PUBLIC ::  DUMP_TENSOR_COMPONENT
    PUBLIC :: FFT_FIELDS_BACKWARD
    PUBLIC :: NO_FFT_FIELDS_BACKWARD
    PUBLIC :: NO_FFT_CURRENTS_FORWARD
    PUBLIC :: DUMP_WHOLE_S2O_TENSOR

    PUBLIC :: CALC_FFT_OF_TENSOR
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
        S2O_OP%Ns=S2O_OP%IE_OP%GRID_LAT%Ntheta*S2O_OP%Nr_src
        IF (ALLOCATED(S2O_OP%siga))   DEALLOCATE(S2O_OP%siga)

        IF (ALLOCATED(S2O_OP%G_E)) DEALLOCATE(S2O_OP%G_E)
        IF (ALLOCATED(S2O_OP%G_H)) DEALLOCATE(S2O_OP%G_H)

#ifndef dump_series

        CALL PREPARE_TABLES_FOR_GREENS_SCALARS(S2O_OP%IE_OP)

        S2O_OP%FFT_calc_obs=CREATE_DISTRIBUTED_FFT_CALCULATOR(3*S2O_OP%Ntheta_obs,&
            S2O_OP%IE_OP%FFT_calc%loc_calc%Nf, S2O_OP%IE_OP%mpi)
#endif

        CALL  CHECK_MEM("S2O HAS BEEN PREPARED", S2O_OP%IE_OP%MPI)
    ENDSUBROUTINE
!#define dump_scalar
    SUBROUTINE CALCULATE_S2O(freq, S2O_OP, OPT_COND, siga)
        REAL(DP), INTENT(IN) :: freq
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        LOGICAL, INTENT(IN) :: OPT_COND
        REAL(DP), INTENT(IN), OPTIONAL :: siga(:,:,:)

        INTEGER:: Ir_s 
        INTEGER:: L

        CALL ALLOCATE_SERIES_S2O(S2O_OP)

        ASSOCIATE(bkg=>S2O_OP%IE_OP%bkg, Domain=>S2O_OP%IE_OP%Domain,&
                Nterms=>S2O_OP%IE_OP%Nterms, mpi=>S2O_OP%IE_OP%mpi,&
                IE_OP=>S2O_OP%IE_OP, rad_op=>S2O_OP%IE_OP%rad_op, &
                SERIES=>S2O_OP%IE_OP%SERIES, GR_TABLE=>S2O_OP%IE_OP%GR_TABLE)

            IF (PRESENT(siga) .AND. OPT_COND) THEN
                CALL SET_OPTIMAL_CONDUCTIVITY(siga, S2O_OP%L_src, &
                    Domain%GLOBE,  mpi, BKG)
            ENDIF

            CALL SET_MODEL_RADIUS(bkg)

            CALL SET_FREQUENCY(freq, bkg)

            CALL VALIDATE_FOR_INTEGRATION(S2O_OP%L_src, bkg)

            CALL PREPARE_SPECTRAL_OPERATOR(IE_OP)

            IF (PRESENT(siga)) THEN
                CALL SET_ANOMALOUS_CONDUCTIVITY(siga, S2O_OP)
            ELSEIF (ALLOCATED(S2O_OP%siga)) THEN
                DEALLOCATE(S2O_OP%siga)
            ENDIF


            CALL  CHECK_MEM("SERIES CALCULATION FOR S2O HAS BEEN STARTED", S2O_OP%IE_OP%MPI)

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
            CALL DUMP_S2O_SCALARS(GR_TABLE, mpi)
            CALL  CHECK_MEM("SCALARS FOR S2O  HAS BEEN  OBTAINED", S2O_OP%IE_OP%MPI)
#ifdef dump_scalar
            CALL FINALIZE_GEMMIE()
            STOP "DUMP SCALARS"
#endif
            !CALL FINALIZE_DISTRIBUTED_MAPPER(IE_OP%GRID_LAT, IE_OP%GR_TABLE%QUADRATURE_SWITCHES, IE_OP%GR_TABLE%TABLE)
            
            CALL FINALIZE_DISTRIBUTED_MAPPER(IE_OP%GRID_LAT, IE_OP%GR_TABLE%Q_SWITCHES, IE_OP%GR_TABLE%TABLE)

            CALL SHOW_MAPPER_COUNTERS(IE_OP)

            CALL LOGGER("MAPPER FOR S2O HAS BEEN FINALIZED")

!            CALL ZERIFY_SCALAR(RC_E_LT,IE_OP)

            CALL INTEGRATE_S2O_COMPONENTS_LATERALLY(S2O_OP)
            CALL LOGGER("INTEGRATION FOR S2O HAS BEEN DONE")

        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_S2O(siga, S2O_OP )
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        INTEGER :: Ir

        IF (ALLOCATED(S2O_OP%siga))   DEALLOCATE(S2O_OP%siga)
        ASSOCIATE(Nr=>S2O_OP%IE_OP%Domain%Nr,&
                Nt=>S2O_OP%IE_OP%Domain%Ntheta, &
                Nphi_a=>S2O_OP%IE_OP%Domain%Nphi_loc,&
                w=>S2O_OP%IE_OP%BKG%w)
            ALLOCATE(S2O_OP%siga(Nr, Nt, &
                Nphi_a(1): Nphi_a(2)))

            S2O_OP%siga=siga-C_IONE*w*EPS0
            IF (S2O_OP%IE_OP%NO_ANOMALY_AT_POLES) THEN
                DO Ir=1, Nr
                    S2O_OP%siga(Ir, 1, :)=S2O_OP%IE_OP%rad_op%Layers(Ir)%Spherical_Layer%c_sigma
                    S2O_OP%siga(Ir, Nt, :)=S2O_OP%IE_OP%rad_op%Layers(Ir)%Spherical_Layer%c_sigma
                ENDDO
            ENDIF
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
        INTEGER ::  J , KK,  Ng,  I2, Ikind, K_chunk, L_chunk
        ASSOCIATE(Nr=>S2O_OP%Nr_src,  &
                Nphi_op=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc, &
                Ntheta=>S2O_OP%IE_OP%GRID_LAT%Ntheta,&
                Ntheta2=>S2O_OP%IE_OP%GRID_LAT%Ntheta2,&
                GRID=>S2O_OP%IE_OP%GRID_LAT,&
                GR_TABLE=>S2O_OP%IE_OP%GR_TABLE,&
                TABLE=>S2O_OP%IE_OP%GR_TABLE%TABLE,&
                mpi=>S2O_OP%IE_OP%mpi)
            
                ALLOCATE(S2O_OP%G_E(Nr, Ntheta, S2O_OP%Ntheta_obs, &
                        Nphi_op(1):Nphi_op(2), S2O_E_TT:S2O_E_RR))  
                ALLOCATE(S2O_OP%G_H(Nr, Ntheta, S2O_OP%Ntheta_obs, &
                        Nphi_op(1):Nphi_op(2), S2O_H_TT:S2O_H_RP)) 
            CALL  CHECK_MEM("LATERAL INTEGRATION FOR S2O HAS BEEN STARTED", S2O_OP%IE_OP%MPI)
            DO Ikind=1, SIZE(TABLE%L_MAP%counters)
                K_chunk=1
                IF (Ikind==1) THEN
                    Ng=S2O_OP%IE_OP%Ng_theta
                ELSE
                    Ng=GR_TABLE%Q_NNodes(Ikind)
                ENDIF
                CHUNKS_N: DO WHILE (K_chunk>0) 
                    CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi,&
                        [0, Ikind], K_chunk, cells, L_chunk, shifts)
                    IF (shifts(mpi%comm_size) <=0 ) EXIT CHUNKS_N
                    DO KK=1, L_chunk
                        CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                            Itheta_r, I2, J)
                        IF (J /= Ikind) THEN
                            PRINT*, " ???",  J, Ikind, K_chunk
                            STOP
                        ENDIF
                        tensor_elems(:, KK) = INTEGRATE_G_COMPONENTS_SINGLE(&
                            &NR, GR_TABLE%TF,TABLE,Iphi-1,GRID%dphi,&
                            &GRID%thetas(Itheta_s-1:Itheta_s),&
                            &GRID%thetas_obs(Itheta_r),&
                            &Ng, Ikind)
                        
                    ENDDO
                    CALL REPACK_OUTPUT_OF_SINGLE_INTEGRATION(GRID, TABLE, mpi, &
                        & [0, Ikind], K_chunk, tensor_elems, &
                        shifts, Nr,  S2O_OP%G_E, S2O_OP%G_H)
                ENDDO CHUNKS_N
            ENDDO
            S2O_OP%G_H=S2O_OP%G_H*S2O_OP%IE_OP%BKG%ProblemRadius
        ENDASSOCIATE
        CALL DEALLOCATE_SCALARS(S2O_OP)
        S2O_OP%IE_OP%IS_COMPUTED=.TRUE.
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_S2O(S2O_OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        INTEGER :: N, I
        N=S2O_OP%IE_OP%GRID_LAT%Ntheta2*S2O_OP%Nr_src

        ASSOCIATE(G_E=>S2O_OP%G_E, G_H=>S2O_OP%G_H, &
                IE_OP=>S2O_OP%IE_OP, FFT_calc=>S2O_OP%IE_OP%FFT_calc )
            IF (IE_OP%GRID_LAT%Nphi_loc(1) <= IE_OP%GRID_LAT%Nphi_loc(2)) THEN

                DO I=S2O_E_TT, S2O_E_RR
                    CALL CALC_FFT_FOR_LARGE_ARRAY( &
                        FFT_calc, FFT_FWD, S2O_E_SYMM(I), G_E(:,:,:,:, I)) 
                ENDDO

                DO I=S2O_H_TT, S2O_H_RP
                    CALL CALC_FFT_FOR_LARGE_ARRAY( &
                        FFT_calc, FFT_FWD, S2O_H_SYMM(I), G_H(:,:,:,:, I)) 
                ENDDO
            ELSE
                DO I=S2O_E_TT, S2O_E_RR
                    CALL CALC_FFT_FOR_LARGE_ARRAY(N, & 
                        FFT_calc, FFT_FWD, S2O_E_SYMM(I) ) 
                ENDDO

                DO I=S2O_H_TT, S2O_H_RP
                    CALL CALC_FFT_FOR_LARGE_ARRAY(N, & 
                        FFT_calc, FFT_FWD, S2O_H_SYMM(I) ) 
                ENDDO
            ENDIF
            IE_OP%FFT_IS_DONE=.TRUE.
        ENDASSOCIATE
            CALL LOGGER("FFT FOR S2O WAS DONE")
    ENDSUBROUTINE

    SUBROUTINE NO_FFT_CURRENTS_FORWARD(S2O_OP, j_in, j_out)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        COMPLEX(DP), INTENT(IN) :: j_in(S2O_OP%IE_OP%FFT_calc%Nt, S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP), INTENT(INOUT) :: j_out(S2O_OP%IE_OP%FFT_calc%Nt, 1:2,&
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )


        CALL CALC_FFT_REPACK(S2O_OP%IE_OP%GRID_LAT%Nphi,j_in,S2O_OP%IE_OP%FFT_calc,&
            FFT_FWD, j_out)

    ENDSUBROUTINE

    SUBROUTINE NO_FFT_FIELDS_BACKWARD(S2O_OP, EH_in, EH_out)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        COMPLEX(DP), INTENT(IN) :: EH_in(S2O_OP%FFT_calc_obs%Nt, 1:2,&
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: EH_out(S2O_OP%FFT_calc_obs%Nt,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2))
        LOGICAL ::  GET_FIRST_HALF

        CALL CALC_FFT_REPACK(S2O_OP%IE_OP%GRID_LAT%Nphi,EH_in, S2O_OP%FFT_calc_obs,&
            FFT_BWD, EH_out)

    ENDSUBROUTINE

    SUBROUTINE FFT_FIELDS_BACKWARD(S2O_OP, EH_in, EH_out)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        COMPLEX(DP), INTENT(IN) :: EH_in(S2O_OP%FFT_calc_obs%Nt, 1:2,&
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: EH_out(S2O_OP%FFT_calc_obs%Nt,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2))
        LOGICAL ::  GET_FIRST_HALF
        
        GET_FIRST_HALF = S2O_OP%IE_OP%Domain%PHI_TYPE /= PHI_GLOBE 
        CALL CALC_FFT_REPACK(S2O_OP%IE_OP%GRID_LAT%Nphi,EH_in, S2O_OP%FFT_calc_obs,&
            FFT_BWD, EH_out, GET_FIRST_HALF)

    ENDSUBROUTINE

    SUBROUTINE GATHER_TENSOR(S2O_OP)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        COMPLEX(DP) :: G_E1(0, 0, 0, 0, S2O_E_TT:S2O_E_RR)
        COMPLEX(DP) :: G_H1(0, 0, 0, 0, S2O_H_TT:S2O_E_RP)
        INTEGER ::  J
        IF (ALLOCATED(S2O_OP%G_E_tot)) DEALLOCATE(S2O_OP%G_E_tot)
        IF (ALLOCATED(S2O_OP%G_H_tot)) DEALLOCATE(S2O_OP%G_H_tot)
        IF (.NOT. S2O_OP%IE_OP%DUMP_TENSOR) RETURN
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

    SUBROUTINE DUMP_WHOLE_S2O_TENSOR(S2O_OP, tag, OUT_PRMS)
        TYPE (OPERATOR_D2O), INTENT(IN) :: S2O_OP
        CHARACTER(len=*), INTENT(IN):: tag
        TYPE (OUTPUT_PARAMS_TYPE),  INTENT(IN) :: OUT_PRMS

        IF (.NOT. S2O_OP%IE_OP%DUMP_TENSOR) RETURN

        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_TT,  "G_E_THETA_THETA"//tag//".bin", OUT_PRMS)
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_TP,  "G_E_THETA_PHI"//tag//".bin", OUT_PRMS)
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_PP,  "G_E_PHI_PHI"//tag//".bin", OUT_PRMS)
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_PT,  "G_E_PHI_THETA"//tag//".bin", OUT_PRMS)
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_PR,  "G_E_PHI_R"//tag//".bin", OUT_PRMS)
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_E, S2O_E_RP,  "G_E_R_PHI"//tag//".bin", OUT_PRMS)

        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_TT,  "G_H_THETA_THETA"//tag//".bin", OUT_PRMS)
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_TP,  "G_H_THETA_PHI"//tag//".bin", OUT_PRMS)
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_PP,  "G_H_PHI_PHI"//tag//".bin", OUT_PRMS)
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_PT,  "G_H_PHI_THETA"//tag//".bin", OUT_PRMS)
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_PR,  "G_H_PHI_R"//tag//".bin", OUT_PRMS)
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_RP,  "G_H_R_PHI"//tag//".bin", OUT_PRMS)
        CALL DUMP_TENSOR_COMPONENT(S2O_OP, DUMP_H, S2O_H_RT,  "G_H_R_THETA"//tag//".bin", OUT_PRMS)

    ENDSUBROUTINE

    SUBROUTINE DUMP_TENSOR_COMPONENT_S2O(S2O_OP, EH, I_cmp,  fname, O_PRMS )
        TYPE (OPERATOR_D2O), INTENT(IN) :: S2O_OP
        LOGICAL, INTENT(IN) :: EH
        INTEGER, INTENT(IN) :: I_cmp
        CHARACTER(len=*), INTENT(IN):: fname
        TYPE (OUTPUT_PARAMS_TYPE), OPTIONAl, INTENT(IN) :: O_PRMS
        INTEGER :: N_dims(5) 
        IF (.NOT. S2O_OP%IE_OP%DUMP_TENSOR) RETURN

        IF (S2O_OP%IE_OP%mpi%master) THEN 
            IF (.NOT. PRESENT (O_PRMS)) THEN
                IF (EH .EQV. DUMP_E ) THEN
                    N_dims=SHAPE(S2O_OP%G_E_tot)
                    CALL DUMP_ARRAY_COMPLEX(N_dims(1:4), S2O_OP%G_E_tot(:, :, :,:, I_cmp), fname)
                ELSE
                    N_dims=SHAPE(S2O_OP%G_H_tot)
                    CALL DUMP_ARRAY_COMPLEX(N_dims(1:4), S2O_OP%G_H_tot(:, :, :,:, I_cmp), fname)
                ENDIF
            ELSE
                IF (EH .EQV. DUMP_E ) THEN
                    N_dims=SHAPE(S2O_OP%G_E_tot)
                    CALL DUMP_ARRAY_COMPLEX(N_dims(1:4), S2O_OP%G_E_tot(:, :, :,:, I_cmp), &
                   trim(O_PRMS%out_path)//"/"//fname)
                ELSE
                    N_dims=SHAPE(S2O_OP%G_H_tot)
                    CALL DUMP_ARRAY_COMPLEX(N_dims(1:4), S2O_OP%G_H_tot(:, :, :,:, I_cmp), &
                        trim(O_PRMS%out_path)//"/"//fname)
                ENDIF
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE DUMP_TENSOR_COMPONENT_S2O_2(S2O_OP, EH, I_cmp,  fname, O_PRMS )
        TYPE (OPERATOR_D2O), INTENT(IN) :: S2O_OP
        LOGICAL, INTENT(IN) :: EH
        INTEGER, INTENT(IN) :: I_cmp
        CHARACTER(len=*), INTENT(IN):: fname
        TYPE (OUTPUT_PARAMS_TYPE), OPTIONAl, INTENT(IN) :: O_PRMS
        CHARACTER(len=:), ALLOCATABLE :: full_path 
        IF (.NOT. S2O_OP%IE_OP%DUMP_TENSOR) RETURN

        IF (.NOT. PRESENT (O_PRMS)) THEN
            full_path=fname
        ELSE
            full_path=trim(O_PRMS%out_path)//"/"//fname
        ENDIF
        IF (EH .EQV. DUMP_E ) THEN
            CALL DUMP_ARRAY_DISTRIBUTED( S2O_OP%G_E(:, :, :,:, I_cmp), &
                S2O_OP%IE_OP%mpi, full_path)
        ELSE
            CALL DUMP_ARRAY_DISTRIBUTED( S2O_OP%G_H(:, :, :,:, I_cmp), &
                S2O_OP%IE_OP%mpi, full_path)
        ENDIF
    ENDSUBROUTINE



    SUBROUTINE CALC_NORMAL_FIELD(S2O_OP,  Ns, Nr, c, I_m, I_n, fname_E, fname_H)
        TYPE(OPERATOR_D2O),INTENT(IN) :: S2O_OP
        INTEGER, INTENT(IN) ::  Ns, Nr, I_m, I_n
        COMPLEX(DP), INTENT(IN) :: c
        CHARACTER(len=*), INTENT(IN) :: fname_E
        CHARACTER(len=*), INTENT(IN) :: fname_H

        COMPLEX(DP) :: E(E_THETA:E_R, S2O_OP%Ntheta_obs ,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1): S2O_OP%IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP):: H(E_THETA:E_R, S2O_OP%Ntheta_obs ,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1): S2O_OP%IE_OP%Domain%Nphi_loc(2))
        REAL(DP) :: phi_s(S2O_OP%IE_OP%Domain%Nphi_loc(1): S2O_OP%IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP) :: e_coeffs(-I_n:I_n, I_n)

        COMPLEX(DP) :: E1(E_THETA:E_R, S2O_OP%Ntheta_obs , S2O_OP%IE_OP%Domain%Nphi)
        COMPLEX(DP):: H1(E_THETA:E_R, S2O_OP%Ntheta_obs ,   S2O_OP%IE_OP%Domain%Nphi)
        INTEGER::I

        e_coeffs=C_ZERO
        e_coeffs(I_m, I_n)=c
        e_coeffs(-I_m, I_n)=-c
!        e_coeffs(0, I_n)=1
        DO I=S2O_OP%IE_OP%Domain%Nphi_loc(1), S2O_OP%IE_OP%Domain%Nphi_loc(2)
            phi_s(I)=(I-0.5_DP)*S2O_OP%IE_OP%Domain%Dphi
        ENDDO
        
        CALL EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(S2O_OP%IE_OP%bkg, Ns, Nr, e_coeffs,&
            S2O_OP%theta_obs, phi_s, E, H)


        CALL GATHER_QUND_ARRAY_AT_MASTER(E, S2O_OP%IE_OP%mpi, E1)
        CALL GATHER_QUND_ARRAY_AT_MASTER(H, S2O_OP%IE_OP%mpi, H1)
        IF (S2O_OP%IE_OP%mpi%master) THEN
            CALL DUMP_ARRAY_COMPLEX(SHAPE(E1), E1, fname_E )
            CALL DUMP_ARRAY_COMPLEX(SHAPE(H1), H1, fname_H )
        ENDIF

    ENDSUBROUTINE
ENDMODULE 
