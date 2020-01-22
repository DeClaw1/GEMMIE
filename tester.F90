PROGRAM TEST
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOAD_INPUT_MODULE
    USE LAYERED_MEDIA_MODULE
    USE DEBUG_UTILITIES
    USE LATERAL_DATA_TYPES_MODULE   
    USE OPERATORS_MODULE
    USE LOGGER_MODULE
    USE IO_UTILITIES
    USE MPI_UTILITIES_MODULE
    USE SLAE_SOLVER
    USE CTL_TYPES
    IMPLICIT NONE


    REAL(DP), ALLOCATABLE:: r(:), sigma(:), freqs(:)
    TYPE(FSON_VALUE), POINTER:: input_data
    TYPE(BACKGROUND_TYPE):: BKG
    TYPE(DOMAIN_SHAPE_TYPE):: Anomaly_Shape


    TYPE (COMPUTATIONAL_PARAMETERS_TYPE), ALLOCATABLE:: cpt(:)
    TYPE (OPERATOR_A2A):: IE_OP
    CHARACTER(len = 4096):: input_file
    REAL(DP):: Earth_Radius
    INTEGER(MPI_CTL_KIND):: me
    TYPE(MPI_STATE_TYPE):: mpi
    REAL(DP), ALLOCATABLE:: siga(:,:,:)
    CALL INITIALIZE_MPI(me)


    CALL INITTIMER
#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, .FALSE., me)
#else 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG,.FALSE.)
#endif



    CALL PRINT_BUILD_DATA(__TIME__//" "//__DATE__, &
        &COMPILER_VERSION(), &
        COMPILER_OPTIONS(), &
        trim(__FILE__))

    CALL GET_COMMAND_ARGUMENT(1, input_file)
    input_data => fson_parse(trim(input_file))


    CALL LOGGER_ERROR(" SEQUENTIAL PART IS STARTED ") 
    cpt = READ_COMPUTATIONAL_PARAMS(input_data)
    CALL Load_Background(input_data, sigma, r, Earth_Radius)
    BKG=CREATE_BACKGROUND(r, sigma)

    CALL LOAD_FREQUENCIES_FROM_LIST(input_data, freqs)
    Anomaly_Shape = LOAD_ANOMALY_SHAPE(input_data)
    CALL ADD_TO_BKG(Anomaly_Shape, BKG)

    CALL INIT_MPI_STATE(mpi)
    !CALL LOAD_ANOMALOUS_CONDUCTIVITY(anomaly_shape, mpi, input_data, siga)
    !   CALL SET_OPTIMAL_CONDUCIVITY(siga, mpi, BKG, anomaly_shape%GLOBE)

    CALL SET_FREQUENCY(R_TWO*PI*freqs(1),  BKG)
    CALL LOGGER("PREPARE BKG")
    CALL SET_BKG_INDEXES(BKG, Anomaly_Shape, .TRUE.)
    CALL PRINT_CALC_NUMBER("NUMBER OF TERMS IN USE: ",cpt(1)%Nterms)
    !CALL PREPARE_MAPPER(GRID, INTERVALS, g, dd0, dd1, msin, CC, dist) 


    CALL PREPARE_OPERATOR_A2A(Anomaly_Shape, cpt(1)%Ns, cpt(1)%Nr, cpt(1)%Nterms, MPI_COMM_WORLD, IE_OP)
    CALL LOGGER("PREPARE A2A")

    CALL LOGGER_ERROR("TEST TIME")
    CALL LOGGER("START HYBRID INTEGRATION")
    CALL CALCULATE_A2A(bkg, IE_OP)
    CALL LOGGER_ERROR("END TEST TIME")
    CALL BARRIER(IE_OP)

    !        CALL Solve_IE(IE_OP, fgmres_ctl, E_bkg, E_sol, E0)
    !        PRINT*, IE_OP%G(1, 1, 1, 1, 1, 1)/Earth_Radius**2/GRID%dphi/R_TWO/SIN(GRID%dphi/R_TWO)**2
    !        PRINT*, IE_OP%G(1, 1, 90, 90, 1, 1)/Earth_Radius**2/GRID%dphi/GRID%dphi
    !        STOP
    PRINT*, "first_node", first_node
    CALL PRINT_IE_FOR_CMP(IE_OP)
    IF (IE_OP%anomaly%Globe) THEN
        IF (IE_OP%mpi%me == 0) THEN 
            CALL DUMP_ARRAY_COMPLEX([180, 180, 180], IE_OP%G(1, 1, :,:, E_TT, :), "G_THETA_THETA_T88.bin")
            CALL DUMP_ARRAY_COMPLEX([180, 180, 180], IE_OP%G(1, 1, :,:, E_PP, :), "G_PHI_PHI_T88.bin")
            CALL DUMP_ARRAY_COMPLEX([180, 180, 180], IE_OP%G(1, 1, :,:, E_TP, :), "G_THETA_PHI_T88.bin")
            CALL DUMP_ARRAY_COMPLEX([180, 180, 180], IE_OP%G(1, 1, :,:, E_TR, :), "G_THETA_R_T88.bin")
            CALL DUMP_ARRAY_COMPLEX([180, 180, 180], IE_OP%G(1, 1, :,:, E_PR, :), "G_PHI_R_T88.bin")
            CALL DUMP_ARRAY_COMPLEX([180, 180, 180], IE_OP%G(1, 1, :,:, E_RR, :), "G_R_R_T88.bin")
        ENDIF
    ENDIF


    CALL LOGGER("MAALI")    
    CALL FINALIZE_GEMMIE()
ENDPROGRAM
