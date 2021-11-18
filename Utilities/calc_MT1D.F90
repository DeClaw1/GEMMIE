PROGRAM MT_1D
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE IO_UTILITIES
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE CTL_TYPES_MODULE
    USE CARTESIAN_OPERATORS_MODULE
    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_input='--input'
    CHARACTER(len=*), PARAMETER :: flag_output='--output'

    CHARACTER(len=:), ALLOCATABLE :: fout_nm

    TYPE (RUN_INPUT) :: run_data

    LOGICAL ::  success
    COMPLEX(DP), ALLOCATABLE :: E(:,:,:), H(:,:,:)
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: I, N

    N=COMMAND_ARGUMENT_COUNT()
    IF (N==0) THEN
        PRINT*, "NO INPUT FILES"
        STOP 2
    ENDIF

    mpi%me=0
    mpi%comm_size=1
    CALL INITTIMER
    CALL INITILIZE_LOGGER("MT 1D ", .FALSE. )
    CALL LOGGER("COMPATIBLE WITH GEMMIE VERSION: "//GEMMIE_VERSION)

    CALL PARSE_ARGS(run_data%input_file, fout_nm)

    CALL PARSE_JSON(run_data%input_file, mpi, run_data%input_data)
    CALL LOAD_INPUT_MT_1D(run_data,  success)

    IF ( .NOT. success ) THEN
        CALL LOGGER_ERROR("Something wrong with input data in "//run_data%input_file)
        CALL FINALIZE_GEMMIE()
        STOP 1
    ENDIF

    CALL SOLVE_MT_1D(run_data, E, H)
    CALL WRITE_MT1D_RESULS_ASCII(run_data, fout_nm,   E, H)

    
CONTAINS

    SUBROUTINE PARSE_ARGS(fin, fout)
        CHARACTER(len=:), ALLOCATABLE, INTENT(OUT) :: fin
        CHARACTER(len=:), ALLOCATABLE, INTENT(OUT) :: fout
        INTEGER :: I,  Narg
        CHARACTER(len=1024) :: arg
        Narg=COMMAND_ARGUMENT_COUNT()
        I=1
        DO WHILE( I<=Narg)
            CALL GET_COMMAND_ARGUMENT(I, arg)
            arg=ADJUSTL(arg)
            SELECTCASE (TRIM(arg))
                CASE(flag_output)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: fout)
                    fout=TRIM(arg)
                 CASE(flag_input)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: fin)
                     fin=TRIM(arg)
                 CASE DEFAULT
                     CALL LOGGER("The unknown flag: "//TRIM(arg)//" will be ignored")
             ENDSELECT
             I=I+1
         ENDDO
         IF (.NOT. ALLOCATED(fin)) THEN
             CALL LOGGER("Input file is unknown. Can't proceed further")
             STOP 2
         ENDIF
         IF (.NOT. ALLOCATED(fout)) THEN
             CALL LOGGER("Output file is unknown. Can't proceed further")
             STOP 2
         ENDIF
    ENDSUBROUTINE

    SUBROUTINE SOLVE_MT_1D(run_data, E, H)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        COMPLEX(DP), ALLOCATABLE,  INTENT(OUT) :: E(:,:,:), H(:,:,:)
        COMPLEX(DP), ALLOCATABLE :: E1(:,:,:,:), H1(:,:,:,:)
        INTEGER :: I, Nsrc, Nr
        Nsrc=SIZE(run_data%Sources)
        Nr=SIZE(run_data%Cart_recvs%depths)
        ALLOCATE(E1(Nr,3,1,1), H1(Nr,3,1,1))
        ALLOCATE(E(Nr,3,Nsrc), H(Nr,3,Nsrc))
        DO I=1, Nsrc
            CALL CALCULATE_MT_NORMAL_FIELD(run_data, I,  E1, H1)
            E(:,:,I)=E1(:,:,1,1)
            H(:,:,I)=H1(:,:,1,1)
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE WRITE_MT1D_RESULS_ASCII(run_data, fout,   E, H)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        CHARACTER(len=*), INTENT(IN) :: fout
        COMPLEX(DP), INTENT(IN) :: E(:,:,:), H(:,:,:)
        INTEGER :: U
        INTEGER :: I, J, Nfreq
        U=OPEN_FOR_WRITE(fout)
        Nfreq=SIZE(run_data%Sources)/2
        WRITE(U, '(9A25)') '%Frequency', 'PX Re Ex', 'PX Im Ex', 'PX Re Hy', 'PX Im Hy',  & 
             'PY Re Ey', 'PY Im Ey' ,            'PY Re Hx', 'PY Im Hx'

        DO J=1, SIZE(E,1)
            WRITE(U, *) "% Depth= ", run_data%Cart_recvs%depths(J)
            DO I=1, Nfreq
                WRITE(U, '(9G25.12)') run_data%Sources(2*I-1)%freq, E(J,1, 2*I-1), H(J,2, 2*I-1), E(J,2, 2*I), H(J,1, 2*I)
            ENDDO
        ENDDO
        CLOSE (U)
    ENDSUBROUTINE
ENDPROGRAM
