MODULE  S2A_OPERATOR_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE TIMER_MODULE
    USE LOGGER_MODULE

    USE INTEGRAL_OPERATORS_MODULE

    USE SERIES_ASYMPTOTICS    
    USE MPI_UTILITIES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE Lateral_Integration_Utilities
    USE TABLE_FUNCTIONS
    USE MAPPERS_MODULE
    USE LATERAL_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    USE IO_UTILITIES
    USE FFT_Module
    USE CTL_TYPES_MODULE
    USE Distributed_IO_Module
    USE  CHECK_MEMORY
    IMPLICIT NONE
    PRIVATE 

    INTEGER, PARAMETER :: THETA_RECV_SCALE=4


    INTERFACE PREPARE_OPERATOR
        MODULE PROCEDURE PREPARE_OPERATOR_S2A
    ENDINTERFACE


    PUBLIC :: OPERATOR_D2D
    PUBLIC :: PREPARE_OPERATOR
    PUBLIC :: BARRIER 


CONTAINS
!#define dump_series

    SUBROUTINE PREPARE_OPERATOR_S2A(run_data, I_src,  mpi, store_op, S2A_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (OPERATOR_D2D), INTENT(OUT) :: S2A_OP
        LOGICAL, INTENT(IN) :: store_op
        TYPE(DOMAIN_SHAPE_TYPE) :: TMP_domain
        INTEGER :: N_src, N_recv,  Nt, N_theta_chunk

        CALL MERGE_TWO_DOMAINS(run_data%Anomaly, &
            run_data%Sources(I_src)%Currents_Data%Source_Domain,&
             run_data%work_bkg, TMP_domain)

        S2A_OP%Src=run_data%Sources(I_src)%Currents_Data%Source_Domain
        S2A_OP%Recv=run_data%Anomaly

        CALL PREPARE_OPERATOR(run_data, TMP_domain,&
            .TRUE., mpi, S2A_OP%IE_OP)

        CALL SET_BKG_INDEXES(S2A_OP%IE_OP%bkg, S2A_OP%Src)
        CALL SET_BKG_INDEXES(S2A_OP%IE_OP%bkg, S2A_OP%Recv)

        S2A_OP%IE_OP%TN_rr=9*S2A_OP%Src%Nr*S2A_OP%Recv%Nr

        N_src=S2A_OP%Src%Nr*S2A_OP%Src%Ntheta
        N_recv=S2A_OP%Recv%Nr*S2A_OP%Recv%Ntheta

        S2A_OP%USE_ONLY_LATERAL_PART=run_data%cpt%use_only_lat  

        N_theta_chunk=S2A_OP%Recv%Ntheta
        IF ( .NOT. store_op) THEN
            N_theta_chunk=MIN(N_theta_chunk,&
                (3*S2A_OP%Recv%Ntheta*S2A_OP%Recv%Nr+1)/S2A_OP%Src%Nr/6)
        ENDIF
        S2A_OP%N_theta_recv_max=N_theta_chunk
        S2A_OP%N_theta_recv_chunk=N_theta_chunk

        S2A_OP%FFT_calc_dom_src=CREATE_DISTRIBUTED_FFT_CALCULATOR(3*N_src,&
            S2A_OP%IE_OP%len_fft, mpi)

        S2A_OP%FFT_calc_dom_recv=CREATE_DISTRIBUTED_FFT_CALCULATOR(&
            3*S2A_OP%N_theta_recv_max*S2A_OP%Recv%Nr,&
            S2A_OP%IE_OP%len_fft, mpi)
    ENDSUBROUTINE

    SUBROUTINE FFT_CURRENTS_FORWARD_S2A(S2A_OP, j_in, j_out)
        TYPE(OPERATOR_D2D), INTENT(INOUT) :: S2A_OP 
        COMPLEX(DP), INTENT(IN) :: j_in(S2A_OP%FFT_calc_dom_src%Nt,&
            S2A_OP%IE_OP%Domain%Nphi_loc(1):S2A_OP%IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP), INTENT(INOUT) :: j_out(S2A_OP%FFT_calc_dom_src%Nt, 1:2,&
            S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        LOGICAL :: ADD_ZEROS

        ADD_ZEROS = S2A_OP%IE_OP%Domain%PHI_TYPE /= PHI_GLOBE 
        CALL CALC_FFT_REPACK(S2A_OP%IE_OP%GRID_LAT%Nphi,j_in, S2A_OP%FFT_calc_dom_src,&
            FFT_FWD, j_out, ADD_ZEROS)

    ENDSUBROUTINE

    SUBROUTINE FFT_FIELDS_BACKWARD_S2A(S2A_OP, EH_in, EH_out)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP
        COMPLEX(DP), INTENT(IN) :: EH_in(S2A_OP%N_theta_recv_chunk, E_THETA:E_R, &
            1:2,  S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(OUT)::EH_out(S2A_OP%N_theta_recv_chunk, E_THETA:E_R,&
               S2A_OP%IE_OP%Domain%Nphi_loc(1):S2A_OP%IE_OP%Domain%Nphi_loc(2) )
        
        COMPLEX(DP)  :: tmp_in(S2A_OP%N_theta_recv_max, E_THETA:E_R, &
            1:2,  S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP) ::tmp_out(S2A_OP%N_theta_recv_max, E_THETA:E_R,&
               S2A_OP%IE_OP%Domain%Nphi_loc(1):S2A_OP%IE_OP%Domain%Nphi_loc(2) )

        tmp_in(1:S2A_OP%N_theta_recv_chunk,:,:,:)=EH_in
        tmp_in(S2A_OP%N_theta_recv_chunk+1:,:,:,:)=C_ZERO
        CALL FFT_FIELDS_BACKWARD_MAX_SIZE(S2A_OP, tmp_in, tmp_out)
        EH_out=tmp_out(1:S2A_OP%N_theta_recv_chunk,:,:)
    ENDSUBROUTINE

    SUBROUTINE FFT_FIELDS_BACKWARD_MAX_SIZE(S2A_OP, EH_in, EH_out)
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP
        COMPLEX(DP), INTENT(IN) :: EH_in(S2A_OP%FFT_calc_dom_recv%Nt, 1:2,&
            S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: EH_out(S2A_OP%FFT_calc_dom_recv%Nt,&
            S2A_OP%IE_OP%Domain%Nphi_loc(1):S2A_OP%IE_OP%Domain%Nphi_loc(2))
        LOGICAL ::  GET_FIRST_HALF
        
        GET_FIRST_HALF = S2A_OP%IE_OP%Domain%PHI_TYPE /= PHI_GLOBE 
        CALL CALC_FFT_REPACK(S2A_OP%IE_OP%GRID_LAT%Nphi,EH_in, S2A_OP%FFT_calc_dom_recv,&
            FFT_BWD, EH_out, GET_FIRST_HALF)

    ENDSUBROUTINE

ENDMODULE 
