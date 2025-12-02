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
    CHARACTER(len=*), PARAMETER :: flag_coords='--coordinates-only'

    CHARACTER(len = :), ALLOCATABLE:: fin_nm
    CHARACTER(len=:), ALLOCATABLE :: fout_nm
    INTEGER :: Rtp
    TYPE(MPI_STATE_TYPE):: mpi
    LOGICAL :: c_only
    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INITILIZE_LOGGER("Convert responses from GEMMIE format to ASCII ", .FALSE.)
    CALL LOGGER("Compatible with GEMMIE VERSION: "//GEMMIE_VERSION)
    CALL PARSE_ARGS(fin_nm, fout_nm, Rtp, c_only)
    CALL INIT_WORK_WITH_HDF5()
    IF (c_only) THEN
        CALL PRINT_COORDS_ONLY(fin_nm, fout_nm)
    ELSE
        CALL PRINT_RESPONSES_MANY_FILES(fin_nm, fout_nm, Rtp)
    ENDIF
    CALL FINALIZE_WORK_WITH_HDF5()
    CALL LOGGER("MAALI")

    CONTAINS 

    SUBROUTINE PRINT_RESPONSES_MANY_FILES(fin, fout, Rtp)
        CHARACTER(len=*),  INTENT(IN) :: fin
        CHARACTER(len=*),  INTENT(IN) :: fout
        INTEGER, INTENT(IN) :: Rtp
        TYPE(STATION_TYPE), ALLOCATABLE :: Stations(:)
        INTEGER :: U
        INTEGER :: I, L, J, L2
        CHARACTER(len=128) :: out_fmt
        CHARACTER(len=256) ::resp_nm
        CALL LOAD_ALL_STATIONS_FROM_FILE(fin, Stations)
        L2=2
        CALL GET_RESPONSE_NAME(Rtp, resp_nm)
        IF (IS_REAL_VALUED(Rtp)) L2=1
        DO I=1, SIZE(Stations)
            U=OPEN_FILE_FOR_STATION_TXT(fout, Stations(I)%st_name, Stations(I)%N)
            WRITE(U, *) "% Station name: ", Stations(I)%st_name
            WRITE(U, *) "% Coordinates: ", Stations(I)%coords
            WRITE(U, *) "% Response: ", TRIM(resp_nm)

            IF (ALLOCATED(Stations(I)%D_E)) THEN
                WRITE(U, *) "% Distortion matrix for E: "
                WRITE(U, *) "%  " , Stations(I)%D_E(1,:)
                WRITE(U, *) "%  " , Stations(I)%D_E(2,:)
            ENDIF
            DO J=1, SIZE(Stations(I)%obs_data)
                IF (Stations(I)%obs_data(J)%resp_kind==Rtp) THEN
                    L=1+SIZE(Stations(I)%obs_data(J)%val)*L2
                    IF (ALLOCATED(Stations(I)%obs_data(J)%W)) THEN
                        L=L+SIZE(Stations(I)%obs_data(J)%W)
                        Stations(I)%obs_data(J)%W=R_ONE/SQRT(Stations(I)%obs_data(J)%W)
                        WRITE(out_fmt, '(A, I5, A)') '(', L, 'G20.11)'
                        out_fmt=ADJUSTL(out_fmt)
                        IF (L2==2) THEN
                            WRITE(U, FMT=TRIM(out_fmt)) Stations(I)%obs_data(J)%freq, &
                                TRANSPOSE(Stations(I)%obs_data(J)%val),&
                                TRANSPOSE(Stations(I)%obs_data(J)%W)
                        ELSE
                            WRITE(U, FMT=TRIM(out_fmt)) Stations(I)%obs_data(J)%freq, &
                                TRANSPOSE(REAL(Stations(I)%obs_data(J)%val, DP)),&
                                TRANSPOSE(Stations(I)%obs_data(J)%W)
                        ENDIF
                    ELSE
                        WRITE(out_fmt, '(A, I5, A)') '(', L, 'G20.11)'
                        out_fmt=ADJUSTL(out_fmt)
                        IF (L2==2) THEN
                            WRITE(U, FMT=TRIM(out_fmt)) Stations(I)%obs_data(J)%freq, &
                                TRANSPOSE(Stations(I)%obs_data(J)%val)
                        ELSE
                            WRITE(U, FMT=TRIM(out_fmt)) Stations(I)%obs_data(J)%freq, &
                                TRANSPOSE(REAL(Stations(I)%obs_data(J)%val, DP))
                        ENDIF
                    ENDIF
                ENDIF
            ENDDO
            CLOSE(U)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE PRINT_COORDS_ONLY(fin, fout)
        CHARACTER(len=*),  INTENT(IN) :: fin
        CHARACTER(len=*),  INTENT(IN) :: fout
        TYPE(STATION_TYPE), ALLOCATABLE :: Stations(:)
        INTEGER :: U
        INTEGER :: I, L, J, L2
        CHARACTER(len=128) :: out_fmt
        CHARACTER(len=256) ::resp_nm
        CALL LOAD_ALL_STATIONS_FROM_FILE(fin, Stations)
        U=OPEN_FOR_WRITE(TRIM(fout))
        DO I=1, SIZE(Stations)
            WRITE(U, FMT='(G20.11 G20.11 G20.11 A1 A)') &
                Stations(I)%coords, "%", Stations(I)%st_name
        ENDDO
        CLOSE(U)
    ENDSUBROUTINE

    FUNCTION  OPEN_FILE_FOR_STATION_TXT(fout, st_name, I) RESULT(U)
        CHARACTER(len=*),  INTENT(IN) :: fout
        CHARACTER(len=:), ALLOCATABLE,  INTENT(IN) :: st_name
        INTEGER, INTENT(IN) :: I
        INTEGER :: U
        CHARACTER(len=5) :: num
        CHARACTER(len=:), ALLOCATABLE :: str
        INTEGER :: K
        WRITE(num ,'(I5.5)') I
        IF (ALLOCATED(st_name)) THEN
            ALLOCATE(CHARACTER(len=LEN_TRIM(st_name))::str)
            str=TRIM(st_name)
            DO K=1, LEN_TRIM(str)
                IF (str(K:K)==" ") str(K:K)="-"
            ENDDO
        ENDIF
        U=OPEN_FOR_WRITE(TRIM(fout)//"_"//num//"_"//str)
    ENDFUNCTION

    SUBROUTINE PARSE_ARGS(fin, fout, Rtp, coords_only)
        CHARACTER(len=:), ALLOCATABLE, INTENT(OUT) :: fin
        CHARACTER(len=:), ALLOCATABLE, INTENT(OUT) :: fout
        INTEGER, INTENT(OUT) :: Rtp
        LOGICAL, INTENT(OUT) :: coords_only
        INTEGER :: I,  Narg
        CHARACTER(len=1024) :: arg
        Narg=COMMAND_ARGUMENT_COUNT()
        I=1
        Rtp=1
        coords_only=.FALSE.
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
                 CASE(flag_coords)
                     coords_only=.TRUE.
                 CASE DEFAULT
                     IF (arg(1:2)=="--") THEN
                            CALL GET_RESPONSE_KIND(TRIM(arg(3:)), Rtp )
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
