PROGRAM SECS_utilities
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE LOGGER_MODULE
    USE IO_UTILITIES
    USE GLOBE_SOURCES
    USE LOAD_INPUT_MODULE
    USE PROCESS_JSON
    USE MPI_UTILITIES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE LEGENDRE_POLYNOMIALS

    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_N='--n-max'

    CHARACTER(len=*), PARAMETER :: flag_input='--input'
    CHARACTER(len=*), PARAMETER :: flag_1D='--model'
    CHARACTER(len=*), PARAMETER :: flag_s='--s'
    CHARACTER(len=*), PARAMETER :: flag_output='--output'

    TYPE(MPI_STATE_TYPE) :: mpi            

    TYPE INPUT_DATA_TYPE
        CHARACTER(len=:), ALLOCATABLE :: fin
        CHARACTER(len=:), ALLOCATABLE :: f_model
        CHARACTER(len=:), ALLOCATABLE :: fout_nm
        INTEGER :: Nmax=1000000
        INTEGER :: N_poles=-1
        REAL(DP) :: s=-R_ONE
    ENDTYPE

    INTEGER :: Nmax, I, J, Nf
    TYPE(BACKGROUND_TYPE) :: bkg
    REAL(DP), ALLOCATABLE :: freqs(:)
    COMPLEX(DP), ALLOCATABLE  :: C(:,:,:,:)
    CHARACTER(len =15) ::  out_fmt
    TYPE( INPUT_DATA_TYPE) :: input_prms
    REAL(DP), ALLOCATABLE :: theta_p(:), phi_p(:)
    COMPLEX(DP), ALLOCATABLE ::  S_p(:,:)
    COMPLEX(DP), ALLOCATABLE  :: G(:,:)
    INTEGER :: U

    CALL INITTIMER

    CALL INITILIZE_LOGGER("1-D Global responses  calculator ", .FALSE.)
    CALL LOGGER("Compatible with GEMMIE VERSION: "//GEMMIE_VERSION)

    CALL PARSE_ARGS(input_prms)
    IF (ALLOCATED(input_prms%f_model)) THEN
        CALL LOAD_INPUT(input_prms%f_model, bkg, freqs)
        Nf=SIZE(freqs)
        CALL CALCULATE_1D_TOT_EM_COEFFS(bkg, freqs, Nmax, C)
    ELSE
        Nf=0
        ALLOCATE(C(0:0, Nmax, 1, 1))
        DO I=1, Nmax
            C(:,I,:,:)=CMPLX((R_TWO*I+R_ONE)/I/(R_ONE+I), KIND=DP)
        ENDDO
    ENDIF
    CALL READ_POLE_DATA_SINGLE_FILE(input_prms%fin, theta_p, phi_p, Nf, S_p)
    ALLOCATE(G(SIZE(theta_p), SIZE(phi_p)))
    CALL COMPUTE_GRAMM_MATRIX(Nmax, theta_p, phi_p, input_prms%s, S_p, C, G)
    
    U=OPEN_FOR_WRITE(input_prms%fout_nm)
    IF (Nf==0) THEN
        WRITE(out_fmt, '(I15)') SIZE(theta_p)
        out_fmt="("//TRIM(ADJUSTL(out_fmt))//"G35.16)"
        DO I=1, SIZE(theta_p)
            WRITE(U, out_fmt)  REAL(G(:,I), DP)
        ENDDO
    ELSE
        WRITE(out_fmt, '(I15)') 2*SIZE(theta_p)
        out_fmt="("//TRIM(ADJUSTL(out_fmt))//"G35.16)"
        DO I=1, SIZE(theta_p)
            WRITE(U, out_fmt)  G(:,I)
        ENDDO
    ENDIF
    CLOSE(U)
CONTAINS

    SUBROUTINE LOAD_INPUT(fin, bkg, freqs)
        CHARACTER(len=*),  INTENT(IN) :: fin
        TYPE(BACKGROUND_TYPE), INTENT(OUT) :: bkg
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: freqs(:)
        TYPE(FSON_VALUE), POINTER :: input
        CALL PARSE_JSON(fin, mpi, input)
        CALL LOAD_INPUT_Q_1D(input, bkg, freqs)
    ENDSUBROUTINE

    SUBROUTINE COMPUTE_GRAMM_MATRIX(N, theta, phi, s, S_p, C, G)
        INTEGER, INTENT(IN) :: N
        REAL(DP), INTENT(IN) :: theta(:), phi(:)
        REAL(DP), INTENT(IN) :: s
        COMPLEX(DP), INTENT(IN) :: S_p(:,:)
        COMPLEX(DP), INTENT(IN) :: C(N, SIZE(S_p,1))
        COMPLEX(DP), INTENT(OUT) :: G(:,:)
        INTEGER  :: Ip, Jp, Jf
        COMPLEX(DP) :: tmp
        G=C_ZERO
        DO Ip=1, SIZE(theta)
            DO Jp=1, Ip
                DO Jf=1, SIZE(S_p,1)
                    tmp=DOT_PRODUCT_ALONG_SURFACE(N, &
                        theta(Ip), theta(Jp), phi(Ip), phi(Jp), s, C(:, Jf))
                    tmp=tmp*S_p(Jf, Jp)*CONJG(S_p(Jf, Ip))
                    G(Jp, Ip)=G(Jp, Ip)+tmp
                    G(Ip, Jp)=G(Ip, Jp)+CONJG(tmp)
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE



    FUNCTION DOT_PRODUCT_ALONG_SURFACE(N, theta1, theta2, phi1, phi2, s, C) RESULT(RES)
        INTEGER, INTENT(IN) :: N
        REAL(DP), INTENT(IN) :: theta1, theta2, phi1, phi2, s
        COMPLEX(DP), INTENT(IN) :: C(N)
        COMPLEX(DP) :: RES
        REAL(DP), ALLOCATABLE :: A(:)
        REAL(DP) :: x, s2
        INTEGER :: I
        ALLOCATE(A(0:N))
        A(0)=R_ZERO
        s2=s**2
        DO I=1, N
            A(I)=ABS(C(I))**2*s2/(R_TWO*I+R_ONE)*(I+R_ONE)*I
            s2=s2*s**2
        ENDDO
        x=COS(theta1)*COS(theta2)+SIN(theta1)*SIN(theta2)*COS(phi1-phi2)
        RES=COMPUTE_LEGENDRE_BASED_POLYNOMIAL(A,x)
        RES=RES*MU0**2/4.0_DP/PI
    ENDFUNCTION

    SUBROUTINE READ_POLE_DATA_SINGLE_FILE(fname, theta, phi, Nfreq, C)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: theta(:), phi(:)
        INTEGER, INTENT(IN) :: Nfreq
        COMPLEX(DP), ALLOCATABLE, INTENT(OUT) :: C(:,:)
        INTEGER :: U, stat
        INTEGER :: I, Np, Nf2
        REAL(DP) :: a
        REAL(DP), ALLOCATABLE :: tmp(:)
        U=OPEN_FOR_READ(fname)
        Np=1
        DO
            READ(U,FMT=*, IOSTAT=stat) a 
            IF (stat==IOSTAT_END) EXIT
            Np=Np+1
        ENDDO
        REWIND(U)
        ALLOCATE(theta(Np), phi(Np))
        Nf2=Nfreq
        IF (Nfreq>0) THEN
            ALLOCATE(tmp(2+2*Nfreq))
        ELSE
            ALLOCATE(tmp(3))
            Nf2=1
        ENDIF
        ALLOCATE(C(Nf2, Np))
        DO I=1, Np
            READ(U, *) tmp
            theta(I)=DEG2RAD(tmp(1))
            phi(I)=DEG2RAD(tmp(2))
            IF (Nfreq >0) THEN
                C(:,I)=CMPLX(tmp(3::2), tmp(4::2), DP)
            ELSE
                C(1,I)=CMPLX(tmp(3), KIND=DP)
            ENDIF
        ENDDO
        CLOSE(U)
    ENDSUBROUTINE

    ELEMENTAL FUNCTION DEG2RAD(x) RESULT(RES)
        REAL(DP), INTENT(IN) :: x
        REAL(DP) :: RES
        RES=x/180.0_DP*PI
    ENDFUNCTION


    SUBROUTINE PARSE_ARGS(input_prms)
        TYPE(INPUT_DATA_TYPE), INTENT(INOUT) :: input_prms
        INTEGER :: I,  N
        CHARACTER(len=4096) :: arg
        CHARACTER(len=:), ALLOCATABLE :: tmp(:)
        INTEGER :: L_max
        N=COMMAND_ARGUMENT_COUNT()
        I=1
        L_max=0
        DO I=1, N
            CALL GET_COMMAND_ARGUMENT(I, arg)
            L_max=MAX(LEN_TRIM(arg), L_max)
        ENDDO
        DO WHILE( I<=N)
            CALL GET_COMMAND_ARGUMENT(I, arg)
            SELECTCASE (TRIM(arg))
            CASE(flag_output)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input_prms%fout_nm)
                input_prms%fout_nm=TRIM(arg)
            CASE(flag_1D)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input_prms%f_model)
                input_prms%f_model=TRIM(arg)
            CASE (flag_N)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                READ(arg, *) Nmax
            CASE (flag_s)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                READ(arg, *) input_prms%s
            CASE (flag_input)
                I=I+1
                CALL GET_COMMAND_ARGUMENT(I, arg)
                ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input_prms%fin)
                input_prms%fin=TRIM(arg)
            CASE DEFAULT
                CALL LOGGER("The unknown flag: "//TRIM(arg)//" will be ignored")
            ENDSELECT
            I=I+1
        ENDDO
        IF (.NOT. ALLOCATED(input_prms%fout_nm)) THEN
            CALL LOGGER_ERROR("The output file was not specified")
            STOP
        ENDIF
        IF (.NOT. ALLOCATED(input_prms%f_model)) THEN
            CALL LOGGER("The model file was not specified")
            CALL LOGGER("The dot products will be computed for external currents")
            IF (input_prms%s<0) THEN
                CALL LOGGER_ERROR("Currents location was not specified")
                STOP
            ENDIF
        ELSE
            CALL LOGGER("The dot products will be computed for electric fields")
            IF (input_prms%s<0) THEN
                CALL LOGGER_ERROR("Electric fields location was not specified")
                STOP
            ENDIF
        ENDIF

    ENDSUBROUTINE
ENDPROGRAM
