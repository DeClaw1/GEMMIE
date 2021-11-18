PROGRAM RESPONSES2TXT
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE MODEL_DATA_MODULE
    USE RESPONSES_MODULE
    USE RESPONSES_IO
    USE CTL_TYPES_MODULE
    USE PROJECTIONS_MODULE
    USE MODIFIED_FUNCTIONS_MODULE
    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_input='--input'
    CHARACTER(len=*), PARAMETER :: flag_output='--output'

    CHARACTER(len = :), ALLOCATABLE:: fin_nm
    CHARACTER(len=:), ALLOCATABLE :: fout_nm
    INTEGER :: Rtp
    TYPE(MPI_STATE_TYPE):: mpi
    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INITILIZE_LOGGER("Convert responses from GEMMIE format to ASCII ", .FALSE.)
    CALL LOGGER("Compatible with GEMMIE VERSION: "//GEMMIE_VERSION)
    CALL PARSE_ARGS(fin_nm, fout_nm, Rtp)
    CALL INIT_WORK_WITH_HDF5()
    CALL PRINT_RESPONSES(fin_nm, fout_nm, Rtp)
    CALL FINALIZE_WORK_WITH_HDF5()
    CALL LOGGER("MAALI")

    CONTAINS 

    SUBROUTINE PRINT_RESPONSES(fin, fout, Rtp)
        CHARACTER(len=*),  INTENT(IN) :: fin
        CHARACTER(len=*),  INTENT(IN) :: fout
        INTEGER, INTENT(IN) :: Rtp
        REAL(DP), ALLOCATABLE :: coords(:,:)
        REAL(DP), ALLOCATABLE :: freqs(:)
        COMPLEX(DP), ALLOCATABLE ::vals(:,:,:)
        REAL(DP), ALLOCATABLE ::W(:,:,:)
        INTEGER :: U
        INTEGER :: I, L
        CHARACTER(len=128) :: out_fmt
        CALL  GET_RESPONSES_FOR_ALL_STATIONS_BY_KIND(fin, Rtp, coords, freqs, vals, W)
        L=4+SIZE(vals,1)*SIZE(vals,2)*2
        IF (ALLOCATED(W)) L=L+SIZE(W,1)*SIZE(W,2)
        WRITE(out_fmt, '(A I5 A)') '(', L, 'G20.11)'
        out_fmt=ADJUSTL(out_fmt)
        U=OPEN_FOR_WRITE(fout)
        WRITE(U, *) "%", "HEADER"
        IF (ALLOCATED(W)) THEN
            DO I=1, SIZE(freqs)
                WRITE(U, FMT=TRIM(out_fmt)) coords(:,I), freqs(I), TRANSPOSE(vals(:,:,I)), TRANSPOSE(W(:,:,I))
            ENDDO
        ELSE
            DO I=1, SIZE(freqs)
                WRITE(U, FMT=TRIM(out_fmt)) coords(:,I), freqs(I), TRANSPOSE(vals(:,:,I))
            ENDDO
        ENDIF
        CLOSE(U)
    ENDSUBROUTINE


    SUBROUTINE PARSE_ARGS(fin, fout, Rtp)
        CHARACTER(len=:), ALLOCATABLE, INTENT(OUT) :: fin
        CHARACTER(len=:), ALLOCATABLE, INTENT(OUT) :: fout
        INTEGER, INTENT(OUT) :: Rtp
        INTEGER :: I,  Narg
        CHARACTER(len=1024) :: arg
        Narg=COMMAND_ARGUMENT_COUNT()
        I=1
        Rtp=1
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
                     IF (arg(1:2)=="--") THEN
                            CALL GET_RESPONSE_KIND(arg(3:), Rtp )
                     ELSE
                         CALL LOGGER("The unknown flag: "//TRIM(arg)//" will be ignored")
                     ENDIF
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

ENDPROGRAM
