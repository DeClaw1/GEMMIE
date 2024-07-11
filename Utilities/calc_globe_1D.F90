PROGRAM CALC_GLOBAL_RESPONSES
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE LOGGER_MODULE
    USE IO_UTILITIES
    USE GLOBE_1D_MODULE
    USE LOAD_INPUT_MODULE
    USE PROCESS_JSON
    USE MPI_UTILITIES_MODULE
    USE RADIAL_DATA_TYPES_MODULE

    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_N='--n-max'

    CHARACTER(len=*), PARAMETER :: flag_input='--input'
    CHARACTER(len=*), PARAMETER :: flag_output='--output'
    CHARACTER(len=*), PARAMETER :: flag_Q='--Q'
    CHARACTER(len=*), PARAMETER :: flag_EM='--EM'

    CHARACTER(len=*), PARAMETER :: PREF(*)=["E_LT_", "H_LT_", "H_RL_"]
    TYPE(MPI_STATE_TYPE) :: mpi            

    CHARACTER(len=:), ALLOCATABLE :: fin_nm
    CHARACTER(len=:), ALLOCATABLE :: fout_nm
    INTEGER :: Nmax, I, J
    TYPE(BACKGROUND_TYPE) :: bkg
    REAL(DP), ALLOCATABLE :: freqs(:)
    COMPLEX(DP), ALLOCATABLE  :: Q(:,:)
    COMPLEX(DP), ALLOCATABLE  :: C(:,:,:,:)
    INTEGER :: U
    CHARACTER(len =15) ::  out_fmt
    LOGICAL :: Q_RESP=.TRUE.

    CALL INITTIMER

    CALL INITILIZE_LOGGER("1-D Global responses  calculator ", .FALSE.)
    CALL LOGGER("Compatible with GEMMIE VERSION: "//GEMMIE_VERSION)

    CALL PARSE_ARGS(fin_nm, fout_nm, Nmax, Q_RESP)
    CALL LOAD_INPUT(fin_nm, bkg, freqs)
    IF (Q_RESP ) THEN
        ALLOCATE(Q(Nmax, SIZE(freqs)))
        CALL CALCULATE_Q_RESPONSES_MANY_FREQ(bkg, freqs, Nmax, Q)
        CALL FIX_FOR_LARGE_PERIODS(freqs, Q)

        U=OPEN_FOR_WRITE(fout_nm)
        WRITE(out_fmt, '(I15)') 1+2*Nmax
        out_fmt="("//TRIM(ADJUSTL(out_fmt))//"G30.16E3)"
        DO I=1, SIZE(freqs)
            WRITE(U, out_fmt) freqs(I), Q(:, I)
        ENDDO
        CLOSE(U)
    ELSE
        CALL CALCULATE_1D_TOT_EM_COEFFS(bkg, freqs, Nmax, C)

        DO J=1,3
            U=OPEN_FOR_WRITE(PREF(J)//fout_nm)
            WRITE(out_fmt, '(I15)') 1+2*Nmax
            out_fmt="("//TRIM(ADJUSTL(out_fmt))//"G30.16E3)"
            DO I=1, SIZE(freqs)
                WRITE(U, out_fmt) freqs(I), C(:,:,J, I)
            ENDDO
            CLOSE(U)
        ENDDO
    ENDIF
CONTAINS

    SUBROUTINE LOAD_INPUT(fin, bkg, freqs)
      CHARACTER(len=*),  INTENT(IN) :: fin
      TYPE(BACKGROUND_TYPE), INTENT(OUT) :: bkg
      REAL(DP), ALLOCATABLE, INTENT(OUT) :: freqs(:)
      TYPE(FSON_VALUE), POINTER :: input
      CALL PARSE_JSON(fin, mpi, input)
      CALL LOAD_INPUT_Q_1D(input, bkg, freqs)
    ENDSUBROUTINE


    SUBROUTINE PARSE_ARGS(fin, fout, Nmax, Q_RESP)
      CHARACTER(len=:), ALLOCATABLE,  INTENT(OUT) :: fin
      CHARACTER(len=:), ALLOCATABLE,  INTENT(OUT) :: fout
      INTEGER, INTENT(OUT) :: Nmax
      LOGICAL, INTENT(INOUT) :: Q_RESP
      INTEGER :: I,  N
      CHARACTER(len=1024) :: arg
      N=COMMAND_ARGUMENT_COUNT()
      IF (N<4) THEN
          CALL LOGGER("You must specify the following input: "//&
              "--input <input-file> --output <output-file> --n-max Nmax")
          STOP
      ENDIF
      I=1
      Nmax=1
      DO WHILE( I<=N)
          CALL GET_COMMAND_ARGUMENT(I, arg)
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
              CASE (flag_N)
                  I=I+1
                  CALL GET_COMMAND_ARGUMENT(I, arg)
                  READ(arg, *) Nmax
              CASE(flag_Q)
                  Q_RESP=.TRUE.
              CASE(flag_EM)
                  Q_RESP=.FALSE.
              CASE DEFAULT
                  CALL LOGGER("The unknown flag: "//TRIM(arg)//" will be ignored")
          ENDSELECT
          I=I+1
      ENDDO
      IF (.NOT. ALLOCATED(fin)) THEN
          CALL LOGGER_ERROR("The input file was not specified")
          STOP
      ENDIF
      IF (.NOT. ALLOCATED(fin)) THEN
          CALL LOGGER_ERROR("The input file was not specified")
          STOP
      ENDIF
    ENDSUBROUTINE

    SUBROUTINE FIX_FOR_LARGE_PERIODS(freqs, Q)
        REAL(DP), INTENT(IN) :: freqs(:)
        COMPLEX(DP), INTENT(INOUT) :: Q(:,:)
        INTEGER :: I, J, Imin
        REAL(DP) :: a, b, c, freq
        REAL(DP), PARAMETER :: TH=1e-8_DP
        DO J=1, SIZE(Q,1)
            CALL GET_MIN_ABS_ABOVE_TH(REAL(Q(J,:), KIND=DP), TH, a, Imin)
            freq=freqs(Imin)
            DO I=1, SIZE(Q,2)
                b=REAL(Q(J,I), KIND=DP)
                IF (ABS(b)<TH) THEN
                    c=AIMAG(Q(J,I))
                    b=a*(freqs(I)/freq)**2
                    Q(J,I)=CMPLX(b,c, KIND=DP)
                ENDIF
            ENDDO
        ENDDO
    ENDSUBROUTINE
    SUBROUTINE GET_MIN_ABS_ABOVE_TH(A, TH, RES, Ipos) 
        REAL(DP), INTENT(IN) :: A(:)
        REAL(DP), INTENT(IN) :: TH
        REAL(DP), INTENT(OUT) :: RES
        INTEGER, INTENT(OUT) :: Ipos
        REAL(DP) :: TMP
        INTEGER :: I
        I=MAXLOC(ABS(A), 1)
        RES=A(I)
        TMP=ABS(RES)
        Ipos=I
        DO I=1, SIZE(A)
            IF (ABS(A(I)) >TH .AND. TMP> ABS(A(I)) ) THEN
                RES=A(I)
                TMP=ABS(RES)
                Ipos=I
            ENDIF
        ENDDO
    ENDSUBROUTINE
ENDPROGRAM
