PROGRAM TEST
    USE PRECISION_CONTROL_MODULE
    USE LOAD_INPUT_MODULE
    USE LAYERED_MEDIA_MODULE
    USE DEBUG_UTILITIES
    USE LATERAL_DATA_TYPES_MODULE   
    USE OPERATORS_MODULE
    USE LOGGER_MODULE
    USE IO_UTILITIES
    USE MPI_UTILITIES_MODULE
    IMPLICIT NONE


    REAL(DP),ALLOCATABLE::r(:),sigma(:),freqs(:)
    TYPE(FSON_VALUE), POINTER :: input_data
    INTEGER::I 
    TYPE(BACKGROUND_TYPE)::BKG
    TYPE(RADIAL_ANOMALY_TYPE)::Anomaly
    TYPE(ANOMALY_SHAPE_TYPE)::Anomaly_Shape


    TYPE (COMPUTATIONAL_PARAMETERS_TYPE),ALLOCATABLE :: cpt(:)
    COMPLEX(DP), ALLOCATABLE::A2A(:,:,:)
    TYPE (OPERATOR_A2A) ::IE_OP
    CHARACTER(len=4096)::input_file
    REAL(DP):: Earth_Radius
    INTEGER(MPI_CTL_KIND) ::me
    INTEGER :: A(10), loc_len, B(10)
    TYPE(MPI_POSITION_TYPE) :: mpi_pos
    CALL INITIALIZE_MPI(me)
    
    CALL INIT_MPI_POSITION(mpi_pos, MPI_COMM_WORLD)
    loc_len=mpi_pos%me+1
    A=1
    A(1:loc_len)=17
    B=[1,2,3,4,5,6,7,8,9,10]
    !PRINT*, mpi_pos%me, "#",  A
    CALL REDISTRIBUTE_TO_QUASI_UNIFORM(A, loc_len, mpi_pos, B)
!    PRINT*, mpi_pos%me, "#",  A
    PRINT*, mpi_pos%me, "#", B
    CALL FINALIZE_GEMMIE()
    STOP

    CALL INITTIMER
#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(.FALSE., me)
#else 
    CALL INITILIZE_LOGGER(.FALSE.)
#endif

    CALL PRINT_BUILD_DATA(__TIME__//" "//__DATE__,&
                        &COMPILER_VERSION(),&
                        COMPILER_OPTIONS(),&
                        trim(__FILE__))

    CALL GET_COMMAND_ARGUMENT(1,input_file)
    input_data => fson_parse(trim(input_file))


    CALL LOGGER_ERROR(" SEQUENTIAL PART IS STARTED ") 
    cpt=READ_COMPUATATIONAL_PARAMS(input_data)
    CALL Load_Background(input_data,sigma,r,Earth_Radius)

    CALL LOAD_FREQUENCIES_FROM_LIST(input_data,freqs)
    Anomaly_Shape=LOAD_ANOMALY_SHAPE(input_data)
    CALL PREPARE_BACKGROUND(r,sigma,BKG,Anomaly_Shape)

    CALL CALCULATE_BKG(R_TWO*PI*freqs(1), cpt(1)%Nterms, BKG)
    CALL LOGGER("PREPARE BKG")
    Anomaly=CREATE_RADIAL_ANOMALY(Anomaly_Shape,bkg)
    CALL LOGGER("PREPARE ANOMALY")
    CALL PRINT_CALC_NUMBER("NUMBER OF TERMS IN USE: ",cpt(1)%Nterms)
    !CALL PREPARE_MAPPER(GRID, INTERVALS, g, dd0, dd1, msin, CC ,dist) 

 
        CALL PREPARE_OPERATOR_A2A(Anomaly_Shape,cpt(1)%Ns,cpt(1)%Nr, cpt(1)%Nterms, MPI_COMM_WORLD, IE_OP)
        CALL LOGGER("PREPARE A2A")
        ALLOCATE(A2A(Anomaly_Shape%Ntheta, Anomaly_Shape%Ntheta, Anomaly_Shape%Nphi))
        A2A=C_ZERO
        
        CALL LOGGER_ERROR("TEST TIME")
        CALL LOGGER("START HYBRID INTEGRATION")
        CALL CALCULATE_A2A(anomaly,bkg,IE_OP)
        CALL LOGGER("INTEGRATION IS DONE")
        CALL LOGGER_ERROR("END TEST TIME")
!        PRINT*, IE_OP%G(1,1,1,1,1,1)/Earth_Radius**2/GRID%dphi/R_TWO/SIN(GRID%dphi/R_TWO)**2
!        PRINT*, IE_OP%G(1,1,90,90,1,1)/Earth_Radius**2/GRID%dphi/GRID%dphi
!        STOP
        CALL DUMP_ARRAY_COMPLEX([180,180,180], IE_OP%G(1,1,:,:,1,:), "G_THETA_THETA_T4.bin")
        CALL DUMP_ARRAY_COMPLEX([180,180,180], IE_OP%G(1,1,:,:,2,:), "G_PHI_PHI_T4.bin")
        CALL DUMP_ARRAY_COMPLEX([180,180,180], IE_OP%G(1,1,:,:,3,:), "G_THETA_PHI_T4.bin")
        CALL DUMP_ARRAY_COMPLEX([180,180,180], IE_OP%G(1,1,:,:,4,:), "G_THETA_R_T4.bin")
        CALL DUMP_ARRAY_COMPLEX([180,180,180], IE_OP%G(1,1,:,:,5,:), "G_PHI_R_T4.bin")
        CALL DUMP_ARRAY_COMPLEX([180,180,180], IE_OP%G(1,1,:,:,6,:), "G_R_R_T4.bin")
       !PRINT*, min_x
       !PRINT*, COUNTER2
       !PRINT*, timers
       !PRINT*, timers/COUNTER2
       !PRINT*, N_FUNC, timer(1:6)

       PRINT*, SUM(TC%T)
       DO I=1,180
           PRINT*, I, TC(I)%T/SUM(TC%T)
       ENDDO
     !   DO I=1,179
     !       PRINT , '(2ES20.10E3)', IE_OP%G(1,1,I,I,1,1)
     !   ENDDO

    CALL LOGGER("MAALI")    
ENDPROGRAM
