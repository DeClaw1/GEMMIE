
MODULE  S2O_OPERATOR_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE INTEGRAL_OPERATORS_MODULE
    USE SERIES_ASYMPTOTICS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE

    USE RADIAL_DATA_TYPES_MODULE
    USE Lateral_Integration_Utilities
    USE TABLE_FUNCTIONS
    USE MAPPERS_MODULE
    USE DOUBLE_LATERAL_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    USE IO_UTILITIES
    USE FFT_Module
    USE CTL_TYPES
    IMPLICIT NONE
    PRIVATE 

    INTEGER, PARAMETER ::    RC_E_LP_F(*)=[1, 2,  3]
    INTEGER, PARAMETER ::    RC_E_LT_F(*)=[1, 2,  3]
    INTEGER, PARAMETER ::    RC_E_LR_F(*)=[5, 6, -1]
    INTEGER, PARAMETER ::    RC_E_RL_F(*)=[5, 6, -1]
    INTEGER, PARAMETER ::    RC_E_RR_F(*)=[7, -1,-1]

    INTEGER, PARAMETER ::    RC_H_LT_F(*)=[1, 2,  3]
    INTEGER, PARAMETER ::    RC_H_LP_F(*)=[1, 2,  3]
    INTEGER, PARAMETER ::    RC_H_LR_F(*)=[5, 6, -1]
    INTEGER, PARAMETER ::    RC_H_RL_F(*)=[5, 6, -1]

    INTEGER, PARAMETER :: RC_F(3,RC_E_LP:RC_H_RL)=RESHAPE([&
        RC_E_LP_F, &
        RC_E_LT_F, &
        RC_E_LR_F, &
        RC_E_RL_F, &
        RC_E_RR_F, &
        RC_H_LT_F, &
        RC_H_LP_F, &
        RC_H_LR_F, &
        RC_H_RL_F &

        ],[3,9])

    INTERFACE SET_ANOMALOUS_CONDUCTIVITY
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_S2O
    ENDINTERFACE

    INTERFACE PREPARE_OPERATOR
        MODULE PROCEDURE PREPARE_OPERATOR_S2O
    ENDINTERFACE


    PUBLIC :: OPERATOR_D2O
    PUBLIC :: PREPARE_OPERATOR
    PUBLIC :: CALCULATE_S2O
    PUBLIC :: BARRIER 
    PUBLIC :: SET_ANOMALOUS_CONDUCTIVITY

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
        INTEGER :: NN, Nr
        INTEGER :: LEN_NR(N_S2O_SCALARS)

        S2O_OP%r_obs=r_obs

        CALL ADD_LAYER_TO_DOMAIN(r_obs, anomaly, bkg, tmp_domain, tmp_bkg)

        CALL PREPARE_OPERATOR(tmp_bkg, tmp_domain, cpt,  comm, S2O_OP%IE_OP, thetas_obs)

        S2O_OP%IE_OP%TENSOR_TYPE=RC_EH_KERNEL
        S2O_OP%L_obs=GET_OBS_LAYER_INDEX(r_obs, S2O_OP%IE_OP%bkg%R)
        anom_bnd(1)=anomaly%r(0)
        anom_bnd(2)=anomaly%r(anomaly%Nr)
        S2O_OP%L_src=GET_BACKGROUND_LAYER_INDEX(anom_bnd, S2O_OP%IE_OP%bkg%R)

        S2O_OP%Nr_src=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
        IF (ALLOCATED(S2O_OP%theta_r)) DEALLOCATE(S2O_OP%theta_r)
        ALLOCATE(S2O_OP%theta_r(SIZE(thetas_obs)))
        S2O_OP%theta_r=thetas_obs    
        S2O_OP%Ntheta_r=SIZE(thetas_obs)

        NN=S2O_OP%Ntheta_r*Anomaly%Ntheta
        Nr=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
        LEN_NR=Nr
        IF (ALLOCATED(S2O_OP%siga))   DEALLOCATE(S2O_OP%siga)


#ifndef dump_series

        CALL PREPARE_TABLES_FOR_GREENS_SCALARS(S2O_OP%IE_OP, N_S2O_SCALARS, LEN_NR)
        S2O_OP%IE_OP%GR_TABLE%TENSOR_TYPE=RC_EH_KERNEL
        ASSOCIATE(Nphi_op=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc, Ntheta=>S2O_OP%IE_OP%GRID_LAT%Ntheta)
            IF (Nphi_op(1) <= Nphi_op(2)) THEN
                ALLOCATE(S2O_OP%G_E(Nr, Ntheta, S2O_OP%Ntheta_r, S2O_E_TT:S2O_E_RR, &
                    Nphi_op(1):Nphi_op(2)))  
                ALLOCATE(S2O_OP%G_H(Nr, Ntheta, S2O_OP%Ntheta_r, S2O_H_TT:S2O_H_RP, &
                    Nphi_op(1):Nphi_op(2)))  
            ENDIF
        ENDASSOCIATE

#endif
    ENDSUBROUTINE

!#define dump_scalar
    !#define no_singl
    !#define use_funcs
    SUBROUTINE CALCULATE_S2O(freq, S2O_OP, siga)
        REAL(DP), INTENT(IN) :: freq
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        REAL(DP), INTENT(IN), OPTIONAL :: siga(:,:,:)

        INTEGER:: Ir_s !, Ir_r
        INTEGER::N_sc_loc(2) , L
        COMPLEX(DP):: SC_COEFFS(1:S2O_OP%IE_OP%Nterms, N_S2O_SCALARS)

        TYPE(ASYMP_CORRECTORS_TYPE) :: A_CORR(RC_E_LP:RC_H_RL) 
        ASSOCIATE(bkg=>S2O_OP%IE_OP%bkg, Domain=>S2O_OP%IE_OP%Domain,&
                Nterms=>S2O_OP%IE_OP%Nterms, mpi=>S2O_OP%IE_OP%mpi,&
                IE_OP=>S2O_OP%IE_OP)
            IF (PRESENT(siga)) THEN
                CALL SET_OPTIMAL_CONDUCTIVITY(siga, S2O_OP%L_src, &
                    Domain%GLOBE,  mpi, BKG)
            ENDIF

            CALL SET_FREQUENCY(freq, bkg)

            CALL VALIDATE_FOR_INTEGRATION(S2O_OP%L_src, bkg)

            IF (PRESENT(siga)) THEN
                CALL SET_ANOMALOUS_CONDUCTIVITY(siga, S2O_OP)
            ELSEIF (ALLOCATED(S2O_OP%siga)) THEN
                DEALLOCATE(S2O_OP%siga)
            ENDIF

            CALL PREPARE_SPECTRAL_OPERATOR(IE_OP)


            CALL LOGGER("SERIES CALCULATION STARTED")
            N_sc_loc=GET_SUB_ARRAY_INDEXES(Nterms, mpi)
            L=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
            DO Ir_s=1, L
                SC_COEFFS=INTEGRATE_RADIAL_D2O(bkg, S2O_OP%IE_OP%rad_op, Ir_s,&
                      S2O_OP%L_obs,  N_sc_loc, A_CORR)
                CALL FINALIZE_SERIES_S2O( mpi, SC_COEFFS)
#ifdef dump_series
                CALL DUMP_SERIES(SC_COEFFS, mpi)
#endif

                CALL LOGGER("SERIES ARE DONE")
                PRINT*, S2O_OP%IE_OP%TENSOR_TYPE , RC_EH_KERNEL
                CALL TRANSFORM_SERIES_S2O(S2O_OP, Ir_s, SC_COEFFS,  A_CORR)

                CALL FINALIZE_DISTRIBUTED_MAPPER(IE_OP%GRID_LAT, IE_OP%GR_TABLE%QUADRATURE_SWITCHES, IE_OP%GR_TABLE%TABLE)
                PRINT*, IE_OP%GR_TABLE%QUADRATURE_SWITCHES
                PRINT*, IE_OP%GR_TABLE%TABLE%L_MAP%counters
#ifdef dump_scalar
                CALL DUMP_S2O_SCALARS(IE_OP%GR_TABLE,mpi)
                CALL FINALIZE_GEMMIE()

                STOP
#endif
            ENDDO

            CALL LOGGER("SCALARS ARE OBTAINED")

            CALL INTEGRATE_TENSOR_COMPONENTS_LATERALLY_SINGLE(&
                IE_OP%GRID_LAT,&
                IE_OP%INT_GRID_LAT,&
                IE_OP%GR_TABLE%TABLE,&
                IE_OP%GR_TABLE%TF,IE_OP%mpi, &
                S2O_OP%G_E, S2O_OP%G_H&
                )
            CALL LOGGER("INTEGRATION IS DONE")
        !    CALL CALC_FFT_S2O(S2O_OP)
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

    SUBROUTINE FINALIZE_SERIES_S2O(mpi, SC_COEFFS)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT)  :: SC_COEFFS(1:,1:)
        INTEGER :: I

        DO I=1, N_S2O_SCALARS
            CALL GATHER_ARRAY(SC_COEFFS(:,I), mpi)
        ENDDO

    ENDSUBROUTINE

#ifdef dump_series
    SUBROUTINE DUMP_SERIES(SC_COEFFS, mpi)
        COMPLEX(DP), INTENT(IN) :: SC_COEFFS(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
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


        IF (mpi%me==0) THEN 
            DO I=RC_E_LP, RC_H_RL
                CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:, I), fnames(I))
            ENDDO
        ENDIF
        CALL FINALIZE_GEMMIE()
        STOP "DUMP SERIES"
    ENDSUBROUTINE
#endif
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
                CALL DUMP_SCALAR(GR_TABLE, I, fnames(I))
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE TRANSFORM_SERIES_S2O(S2O_OP, Ir, SC_COEFFS,  A_CORR)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        INTEGER, INTENT(IN) :: Ir
        COMPLEX(DP), INTENT(IN) :: SC_COEFFS(1: S2O_OP%IE_OP%Nterms, N_S2O_SCALARS)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR(RC_E_LP:RC_H_RL)
        INTEGER :: I
        ASSOCIATE(IE_OP=>S2O_OP%IE_OP)
            DO I=RC_E_LP, RC_H_RL
            !    CALL SERIES_TO_TABLE_FUNC(SC_COEFFS(:,I),&
            !        IE_OP%GR_TABLE, I, Ir, RC_F(:,I), IE_OP%mpi,  A_CORR(I))
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE



ENDMODULE 
