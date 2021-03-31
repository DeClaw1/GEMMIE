PROGRAM TEST_SMTH
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE HDF5_IO_UTILITIES_MODULE, DUMP_ARRAY=>WRITE_ARRAY
    USE Distributed_IO_Module
    IMPLICIT NONE



    CHARACTER(len = 4096):: br_file, theta_file, phi_file
    CHARACTER(len=1024) ::fout_name
    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: N, Ntheta, Nphi, Ntime, I, M,  K2, N1, N2
    INTEGER(HID_T) :: file_id
    COMPLEX(DP), ALLOCATABLE :: A(:,:,:)
    INTEGER :: IERROR
    CHARACTER(len=1024)::ERR_MSG


    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

    CALL INITIALIZE_MPI(mpi%me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)

    br_file="/home/kruglyakovms/Job/Modelling/Global_Tippers/Brazil/Globe/Sediments/Ha_0001_MT_10800_s_pol_1.bin"
#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log, mpi%me, fname="TESTER_for_"//PROG_NAME)
#else 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log,fname="TESTER_for_"//PROG_NAME)
#endif

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    ALLOCATE(A(3,900, 1800/mpi%comm_size))
    CALL LOAD_ARRAY(br_file,  mpi, A, IERROR, ERR_MSG)
    file_id=0
    IF (mpi%master) THEN
        CALL INIT_WORK()
        CALL INIT_WORK_WITH_FILE("test.h5", file_id)
    ENDIF
    CALL DUMP_ARRAY(A(1,:,:), mpi, "T",  file_id, SAVE_AS_REAL) 
    CALL DUMP_ARRAY(A(2,:,:), mpi, "P",  file_id) 
    CALL DUMP_ARRAY(A(3,:,:), mpi, "R",  file_id) 
!    CALL ADD_ARRAY(file_id, "T", A(1:1,:,:), mpi)
!    CALL ADD_ARRAY(file_id, "P", A(2:2,:,:), mpi)
!    CALL ADD_ARRAY(file_id, "R", A(3:3,:,:), mpi)
    IF (mpi%master) THEN
        CALL FINALIZE_WORK_WITH_FILE(file_id)
        CALL FINALIZE_WORK()
    ENDIF
    CALL LOGGER("MAALI")
    CALL FINALIZE_GEMMIE()
ENDPROGRAM
