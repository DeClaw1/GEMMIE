
MODULE  S2O_OPERATOR_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE INTEGRAL_OPERATORS_MODULE

    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE

    USE RADIAL_DATA_TYPES_MODULE
    USE Lateral_Integration_Utilities
    USE TABLE_FUNCTIONS
    USE DOUBLE_LATERAL_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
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

        CALL PREPARE_OPERATOR(tmp_bkg, tmp_domain, cpt,  comm, S2O_OP%IE_OP)

        S2O_OP%L_obs=GET_BACKGROUND_LAYER_INDEX(r_obs, S2O_OP%IE_OP%bkg%R)
        anom_bnd(1)=anomaly%r(0)
        anom_bnd(2)=anomaly%r(anomaly%Nr)
        S2O_OP%L_src=GET_BACKGROUND_LAYER_INDEX(anom_bnd, S2O_OP%IE_OP%bkg%R)

        S2O_OP%Nr_src=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
        IF (ALLOCATED(S2O_OP%theta_r)) DEALLOCATE(S2O_OP%theta_r)
        ALLOCATE(S2O_OP%theta_r(SIZE(thetas_obs)))
        S2O_OP%theta_r=thetas_obs    
        S2O_OP%Ntheta_r=SIZE(thetas_obs)

        NN=S2O_OP%Ntheta_r*Anomaly%Ntheta
        Nr=S2O_OP%L_src(2)-S2O_OP%L_src(1)
        LEN_NR=Nr
        IF (ALLOCATED(S2O_OP%siga))   DEALLOCATE(S2O_OP%siga)


#ifndef dump_series

        CALL PREPARE_TABLES_FOR_GREENS_SCALARS(S2O_OP%IE_OP, N_S2O_SCALARS, LEN_NR)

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
        INTEGER::N_sc_loc(2)
        COMPLEX(DP):: SC_COEFFS(1:S2O_OP%IE_OP%Nterms, N_S2O_SCALARS)

        TYPE(ASSYMP_CORRECTORS_TYPE) :: A_CORR 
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
            DO Ir_s=S2O_OP%L_src(1), S2O_OP%L_src(2)
!                SC_COEFFS=INTEGRATE_RADIAL_D2O(bkg, S2O_OP%IE_OP%rad_op, Ir_s,&
!                      S2O_OP%L_obs,  N_sc_loc, Nterms, A_CORR)
                CALL FINALIZE_SERIES_S2O(N_sc_loc, mpi, SC_COEFFS)
#ifdef dump_series
                CALL DUMP_SERIES(SC_COEFFS, mpi)
#endif

                CALL LOGGER("SERIES ARE DONE")
                CALL TRANSFORM_SERIES_S2O(S2O_OP, Ir_s, SC_COEFFS,  A_CORR)

#ifdef dump_scalar

                IF (IE_OP%mpi%me==0) THEN 
                    CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LT,"GT.dat")
                    CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LR,"GLR.dat")
                    CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_LP,"GP.dat")
                    CALL DUMP_SCALAR(IE_OP%GR_TABLE,IE_RR,"GRR.dat")
                ENDIF
                CALL FINALIZE_GEMMIE()

                STOP
#endif
            ENDDO

            CALL LOGGER("SCALARS ARE OBTAINED")
#define test_fft

            CALL INTEGRATE_TENSOR_COMPONENTS_LATERALLY_SINGLE_MPI(IE_OP%Domain%Nr,&
                IE_OP%GRID_LAT,&
                IE_OP%INT_GRID_LAT,&
                IE_OP%GR_TABLE%TABLE,&
                IE_OP%GR_TABLE%TF,IE_OP%mpi, &
                S2O_OP%G_E, S2O_OP%G_H&
                )
            CALL LOGGER("INTEGRATION IS DONE")

#ifdef test_fft
#endif
            CALL CALC_FFT_S2O(S2O_OP)
            !CALL DUMP_BEFORE_AFTER_FFT(A2A_OP)

            !            CALL LOGGER("FFT IS DONE")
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

    SUBROUTINE FINALIZE_SERIES_S2O(N_sc_loc, mpi, SC_COEFFS)
        INTEGER, INTENT(IN) :: N_sc_loc(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT)  :: SC_COEFFS(:,:)
        INTEGER :: I
        FORALL (I=N_sc_loc(1) : N_sc_loc(2) )
            SC_COEFFS(I,IE_LP) = SC_COEFFS(I,IE_LP)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
            SC_COEFFS(I,IE_LT) = SC_COEFFS(I,IE_LT)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
            SC_COEFFS(I,IE_LR) = SC_COEFFS(I,IE_LR)*(C_TWO*I+C_ONE)/PI4
            SC_COEFFS(I,IE_RR) = SC_COEFFS(I,IE_RR)*(C_TWO*I+C_ONE)/PI4
        ENDFORALL

        DO I=IE_LP, IE_RR
            CALL GATHER_ARRAY(SC_COEFFS(:,I), mpi)
        ENDDO

    ENDSUBROUTINE

#ifdef dump_series
    SUBROUTINE DUMP_SERIES(SC_COEFFS, mpi)
        COMPLEX(DP), INTENT(IN) :: SC_COEFFS(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        IF (mpi%me==0) THEN 

            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_LT), "S_LT.dat")

            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_LP), "S_LP.dat")
            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_LR), "S_LR.dat")
            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_RR), "S_RR.dat")
        ENDIF
        CALL FINALIZE_GEMMIE()
        STOP "DUMP SERIES"
    ENDSUBROUTINE
#endif

    SUBROUTINE TRANSFORM_SERIES_S2O(S2O, Ir, SC_COEFFS,  A_CORR)
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O
        INTEGER, INTENT(IN) :: Ir
        COMPLEX(DP), INTENT(IN) :: SC_COEFFS(1: S2O%IE_OP%Nterms, N_S2O_SCALARS)
        TYPE(ASSYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        COMPLEX(DP) ::  G_A(IE_LP:IE_RR)
        INTEGER :: L1, L2


!            CALL SERIES_TO_TABLE_FUNC(SC_COEFFS(:,IE_LT),&
!                IE_OP%GR_TABLE, IE_LT, L1, IE_LT_LAT_F, IE_OP%mpi )

!            CALL SERIES_TO_TABLE_FUNC(SC_COEFFS(:,IE_LP),&
!                IE_OP%GR_TABLE, IE_LP, L1,  IE_LP_LAT_F, IE_OP%mpi,&
!                G_A(IE_LP))

!            CALL SERIES_TO_TABLE_FUNC(SC_COEFFS(:,IE_LR),&
!                IE_OP%GR_TABLE, IE_LR, L2, IE_LR_LAT_F, IE_OP%mpi,&
!                G_A(IE_LR))

!            CALL SERIES_TO_TABLE_FUNC(SC_COEFFS(:,IE_RR),&
!                IE_OP%GR_TABLE, IE_RR, L1,  IE_RR_F, IE_OP%mpi,&
!                G_A(IE_RR))
    ENDSUBROUTINE



ENDMODULE 
