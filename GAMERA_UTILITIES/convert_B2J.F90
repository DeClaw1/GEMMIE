PROGRAM CONVERT_GAMERA_OUTPUT
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE IO_UTILITIES
    USE Distributed_IO_Module
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE SPHERICAL_HARMONICS
    USE HDF5  
    USE HDF5_IO_UTILITIES_MODULE
    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: suffix_cf_Br='_eps_Br.h5'
    CHARACTER(len=*), PARAMETER :: suffix_cf_Bt='_eps_Bt.h5'

    CHARACTER(len=*), PARAMETER :: suffix_curr_Br='_curr_Br_'
    CHARACTER(len=*), PARAMETER :: suffix_curr_Bt='_curr_Bt_'

    CHARACTER(len=*), PARAMETER :: suffix_fields_Br='_restored_Br.h5'
    CHARACTER(len=*), PARAMETER :: suffix_fields_Bt='_restored_Bt.h5'

    CHARACTER(len=*), PARAMETER :: suffix_src='_source.json'
    CHARACTER(len=*), PARAMETER :: suffix_cnv='_converted.h5'

    CHARACTER(len=*), PARAMETER :: flag_input='--input'
    CHARACTER(len=*), PARAMETER :: flag_output='--output'

    CHARACTER(len=*), PARAMETER :: flag_all='--all'

    CHARACTER(len=*), PARAMETER :: flag_fft='--perform-FFT'

    CHARACTER(len=*), PARAMETER :: flag_cf_Br='--calc-coeffs-Br'
    CHARACTER(len=*), PARAMETER :: flag_cf_Bt='--calc-coeffs-Bt'

    CHARACTER(len=*), PARAMETER :: flag_curr_Br='--calc-currents-Br'
    CHARACTER(len=*), PARAMETER :: flag_curr_Bt='--calc-currents-Bt'


    CHARACTER(len=*), PARAMETER :: flag_fields_Br='--restore-fields-Br'
    CHARACTER(len=*), PARAMETER :: flag_fields_Bt='--restore-fields-Bt'

    CHARACTER(len=*), PARAMETER :: flag_cnv_input='--convert-B'
    CHARACTER(len=*), PARAMETER :: flag_gen_src='--gen-source-data'

    CHARACTER(len=*), PARAMETER :: flag_r_index='--input-radius'
    CHARACTER(len=*), PARAMETER :: flag_r_out='--output-height'

    CHARACTER(len=*), PARAMETER :: GAMERA_Br='dBr'
    CHARACTER(len=*), PARAMETER :: GAMERA_Btheta='dBt'
    CHARACTER(len=*), PARAMETER :: GAMERA_Bphi='dBp'
    


    TYPE RUN_PARAMS
        CHARACTER(len=:), ALLOCATABLE :: fn_out
        CHARACTER(len=:), ALLOCATABLE :: fn_in
        CHARACTER(len=:), ALLOCATABLE :: src_domain
        CHARACTER(len=:), ALLOCATABLE :: res_fname
        INTEGER  :: Ir=2
        REAL(DP) :: q=-HUGE(R_ONE)
        LOGICAL :: tr2freq=.FALSE.
        LOGICAL :: calc_coeff_Br=.FALSE.
        LOGICAL :: calc_coeff_Bt=.FALSE.
        LOGICAL :: calc_currents_Br=.FALSE.
        LOGICAL :: calc_currents_Bt=.FALSE.
        LOGICAL :: restore_fields_Br=.FALSE.
        LOGICAL :: restore_fields_Bt=.FALSE.
        LOGICAL :: cnv_input=.FALSE.
        LOGICAL :: gen_src=.FALSE.
    ENDTYPE



    REAL(DP), PARAMETER :: CNV=1e-9_DP/MU0
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: N, Ntheta, Nphi, Nfreq, Nr 
    COMPLEX(DP), ALLOCATABLE :: Br_in(:,:,:), Bt_in(:,:,:), Bp_in(:,:,:)
    COMPLEX(DP), ALLOCATABLE :: coeffs_rt(:,:,:)
    REAL(DP) :: dt, tmax, R_EARTH, R_out
    REAL(DP), ALLOCATABLE ::RR(:)
    TYPE( RUN_PARAMS) :: run_prms
    LOGICAL :: use_br, use_bt
    INTEGER(HID_T) :: cnv_id
    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER
    CALL INITILIZE_LOGGER("Process GAMERA output. Start at ", .FALSE.,fname="")
    CALL PARSE_INPUT(run_prms)
    use_br=run_prms%calc_coeff_Br .OR. &
        run_prms%calc_currents_Br .OR. run_prms%restore_fields_Br
    use_bt=run_prms%calc_coeff_Bt .OR. &
        run_prms%calc_currents_Bt .OR. run_prms%restore_fields_Bt


    CALL INIT_WORK_WITH_HDF5()

    IF (use_br .OR. use_bt .OR. run_prms%cnv_input) THEN
        CALL GET_RADII(TRIM(run_prms%fn_in), RR, R_EARTH)
        IF (run_prms%Ir>SIZE(RR)) THEN
            CALL FINALIZE_WORK_WITH_HDF5()
            CALL LOGGER("It looks like "//run_prms%fn_in)
            CALL PRINTF_LOG("does not contain data at index ", run_prms%Ir)
            STOP
        ENDIF
        IF (run_prms%q>-HUGE(R_ONE)/R_TWO) THEN
            run_prms%q=(run_prms%q+R_EARTH)/RR(run_prms%Ir)
        ELSE
            run_prms%q=R_ONE
        ENDIF
        R_out=RR(run_prms%Ir)*run_prms%q
        CALL PRINTF_LOG("Earth radius:       ", R_EARTH)
        CALL PRINTF_LOG("Input data height:  ", RR(run_prms%Ir)-R_EARTH)
        CALL PRINTF_LOG("Output data height: ", R_out-R_EARTH)
    ENDIF

    IF (use_br .OR. run_prms%cnv_input) THEN
        CALL PREPARE_B_CMP(run_prms, GAMERA_Br, Br_in, dt, tmax)
    ENDIF

    IF (run_prms%cnv_input) THEN
        CALL CREATE_EMPTY_FILE(TRIM(run_prms%fn_out//suffix_cnv))
        CALL OPEN_FILE_RW(TRIM(run_prms%fn_out//suffix_cnv), cnv_id)
        IF (run_prms%tr2freq) THEN
            CALL WRITE_ARRAY(Br_in, "Br", cnv_id)
        ELSE
            CALL WRITE_ARRAY(REAL(Br_in, DP), "Br", cnv_id)
        ENDIF
    ENDIF

    IF (use_br) THEN
        Ntheta = SIZE(Br_in,1)
        Nphi   = SIZE(Br_in,2)
        Nfreq  = SIZE(Br_in,3)
        N=Ntheta/2-1
        ALLOCATE(coeffs_rt(-N:N,1:N, Nfreq))
        coeffs_rt=C_ZERO
        !CALL GET_EPS_N_M_BY_BR(N, Br_in, FEJER_QUADRATURE, coeffs_rt)
        CALL LOGGER("Coefficients by Br    has been obtained")
        IF (run_prms%calc_coeff_Br) THEN
            CALL STORE_COEFFS(coeffs_rt,  run_prms%fn_out//suffix_cf_Br)
            CALL LOGGER("Coefficients by Br    has been stored to disk in "&
                //run_prms%fn_out//suffix_cf_Br)
        ENDIF
        
        IF (run_prms%restore_fields_Br) THEN
            CALL GET_FIELDS_FROM_COEFFS(Ntheta, Nphi, coeffs_rt, run_prms%q, &
               "Br",  run_prms%fn_out//suffix_fields_Br)
        ENDIF

        IF (run_prms%calc_currents_Br) THEN
        !    CALL GET_CURRENTS_FROM_COEFFS(Ntheta, Nphi, coeffs_rt, run_prms%q, &
         !     "Br",  run_prms%fn_out//suffix_curr_Br)
            CALL LOGGER("Currents  have been computed by Br")
        ENDIF
        DEALLOCATE(coeffs_rt)
    ENDIF

    IF (use_bt .OR.  run_prms%cnv_input) THEN
        CALL PREPARE_B_CMP(run_prms, GAMERA_Btheta,  Bt_in, dt, tmax)
        CALL PREPARE_B_CMP(run_prms, GAMERA_Bphi,  Bp_in, dt, tmax)
    ENDIF

    IF (run_prms%cnv_input) THEN
        IF (run_prms%tr2freq) THEN
            CALL WRITE_ARRAY(Bt_in, "Btheta", cnv_id)
            CALL WRITE_ARRAY(Bp_in, "Bphi", cnv_id)
        ELSE
            CALL WRITE_ARRAY(REAL(Bt_in, DP), "Btheta", cnv_id)
            CALL WRITE_ARRAY(REAL(Bp_in, DP), "Bphi", cnv_id)
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE (cnv_id)
    ENDIF

    IF (use_bt) THEN
        Ntheta = SIZE(Bt_in,1)
        Nphi   = SIZE(Bt_in,2)
        Nfreq  = SIZE(Bt_in,3)
        N=Ntheta/2-1
        ALLOCATE(coeffs_rt(-N:N,1:N, Nfreq))
        coeffs_rt=C_ZERO
        CALL GET_EPS_N_M_BY_Bt_Bp(N, Bt_in, Bp_in, FEJER_QUADRATURE, coeffs_rt)
        CALL LOGGER("Coefficients by Btheta, Bphi    has been obtained")
        IF (run_prms%calc_coeff_Bt) THEN
            CALL STORE_COEFFS(coeffs_rt,  run_prms%fn_out//suffix_cf_Bt)
            CALL LOGGER("Coefficients by Bt    has been stored to disk in "&
                //run_prms%fn_out//suffix_cf_Bt)
        ENDIF
        IF (run_prms%restore_fields_Bt) THEN
            CALL GET_FIELDS_FROM_COEFFS(Ntheta, Nphi, coeffs_rt, run_prms%q, &
            "Bt",    run_prms%fn_out//suffix_fields_Bt)
        ENDIF
        IF (run_prms%calc_currents_Bt) THEN
            CALL GET_CURRENTS_FROM_COEFFS(Ntheta, Nphi, coeffs_rt, run_prms%q, &
            "Bt",   run_prms%fn_out//suffix_curr_Bt)
            CALL LOGGER("Currents  have been computed by angular components")
        ENDIF
        DEALLOCATE(coeffs_rt)
    ENDIF

    CALL PRINT_SRC_DOMAIN(run_prms, Ntheta, Nphi, R_out)
    IF (run_prms%calc_currents_Br) THEN
        CALL PRINT_SOURCES(run_prms, tmax, suffix_curr_Br, Nfreq)
    ELSE
        CALL PRINT_SOURCES(run_prms, tmax, suffix_curr_Bt, Nfreq)
    ENDIF

    CALL FINALIZE_WORK_WITH_HDF5()

    CALL LOGGER("MAALI")

CONTAINS

    SUBROUTINE PARSE_INPUT(prms)
        TYPE(RUN_PARAMS), INTENT(INOUT) :: prms
        INTEGER :: I, N
        CHARACTER(len=1024) :: arg
        N=COMMAND_ARGUMENT_COUNT()
        IF (N==0) CALL PRINT_FLAGS()
        IF (N<5) THEN
            CALL LOGGER("You should give me input and output filenames and type of output")
            STOP
        ENDIF
        I=1
        DO WHILE( I<=N)
                CALL GET_COMMAND_ARGUMENT(I, arg)
                SELECTCASE (TRIM(arg))
                CASE( flag_input)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: prms%fn_in)
                    prms%fn_in=TRIM(arg)
                 CASE( flag_output)
                        I=I+1
                        CALL GET_COMMAND_ARGUMENT(I, arg)
                        ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: prms%fn_out)
                        prms%fn_out=TRIM(arg)
                 CASE (flag_gen_src)
                        I=I+1
                        CALL GET_COMMAND_ARGUMENT(I, arg)
                        ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: prms%src_domain)
                        prms%src_domain=TRIM(arg)
                        I=I+1
                        CALL GET_COMMAND_ARGUMENT(I, arg)
                        ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: prms%res_fname)
                        prms%res_fname=TRIM(arg)
                        prms%gen_src=.TRUE.
                 CASE( flag_fft)
                        prms%tr2freq=.TRUE.

                 CASE( flag_cf_Br)
                     prms%calc_coeff_Br=.TRUE.
                 CASE( flag_cf_Bt)
                     prms%calc_coeff_Bt=.TRUE.
                 CASE( flag_curr_Br)
                     prms%calc_currents_Br=.TRUE.
                 CASE( flag_curr_Bt)
                     prms%calc_currents_Bt=.TRUE.
                 CASE( flag_fields_Br)
                     prms%restore_fields_Br=.TRUE.
                 CASE( flag_fields_Bt)
                     prms%restore_fields_Bt=.TRUE.
                 CASE( flag_all) 
                     prms%calc_coeff_Br=.TRUE.
                     prms%calc_coeff_Bt=.TRUE.
                     prms%calc_currents_Br=.TRUE.
                     prms%calc_currents_Bt=.TRUE.
                     prms%restore_fields_Br=.TRUE.
                     prms%restore_fields_Bt=.TRUE.
                 CASE (flag_cnv_input)
                     prms%cnv_input=.TRUE.
                 CASE (flag_r_index)
                        I=I+1
                        CALL GET_COMMAND_ARGUMENT(I, arg)
                        READ(arg,*) prms%Ir
                 CASE (flag_r_out)
                        I=I+1
                        CALL GET_COMMAND_ARGUMENT(I, arg)
                        READ(arg,*) prms%q
                 CASE DEFAULT
                     CALL LOGGER("The unknown flag: "//TRIM(arg)//" will be ignored")
         ENDSELECT
            I=I+1
        ENDDO
        IF (.NOT. ALLOCATED(prms%fn_in)) THEN
            CALL LOGGER("You MUST set an input filename")
            STOP 
        ENDIF
        IF (.NOT. ALLOCATED(prms%fn_out)) THEN
            CALL LOGGER("You MUST set an output  filename")
            STOP 
        ENDIF
        CALL PRINT_PARAMS(prms)
    ENDSUBROUTINE

    SUBROUTINE PRINT_FLAGS()
        CALL LOGGER( "To set input file  use "//flag_input//" <INPUT-FILE>")
        CALL LOGGER( "To set output file prefix use "//flag_output//" <PREFIX>")
        CALL LOGGER( "To work in FREQUENCY domain use "//flag_fft)
        CALL LOGGER( "To get  the potential expansion coefficients by Br use "//flag_cf_Br)
        CALL LOGGER( "To get  the potential expansion coefficients by Bt use "//flag_cf_Bt)
        CALL LOGGER( "To get equivalent currents by using Br use "//flag_curr_Br)
        CALL LOGGER( "To get equivalent currents by using Bt use "//flag_curr_Br)
        CALL LOGGER( "To restore all components of B field by using Br use "//flag_fields_Br)
        CALL LOGGER( "To restore all components of B field by using Bt use "//flag_fields_Bt)
        CALL LOGGER("To set ALL of the flags above just use "//flag_all)
        CALL LOGGER("***********************************************")
        CALL LOGGER( "To generate file with sources data in GEMMIE format use "//flag_gen_src//" <SRC_DOMAIN> <RES_SUFFIX>")
        CALL LOGGER( "To convert from GAMERA format to simple datasets use "//flag_cnv_input)
    ENDSUBROUTINE

    SUBROUTINE PRINT_PARAMS(prms)
        TYPE(RUN_PARAMS), INTENT(IN) :: prms
        LOGICAL :: g_curr
        CALL LOGGER("Input file: "//prms%fn_in)
        CALL LOGGER("Output prefix: "//prms%fn_out)
        IF (prms%tr2freq) CALL LOGGER("Convertion to frequency domain will be performed")
        IF (prms%calc_coeff_Br) CALL LOGGER("Coefficients obtained by Br will be stored to file ")
        IF (prms%calc_coeff_Bt) CALL LOGGER("Coefficients obtained by Bt will be stored to file ")
        IF (prms%calc_currents_Br) CALL LOGGER("Currents obtained by Br will be stored to file" )
        IF (prms%calc_currents_Bt) CALL LOGGER("Currents obtained by Bt will be stored to file" )
        IF (prms%restore_fields_Br) CALL LOGGER("B field will be restored by Br only and stored to file")
        IF (prms%restore_fields_Bt) CALL LOGGER("B field will be restored by Bt only and stored to file")
        g_curr= prms%calc_currents_Br .OR. prms%calc_currents_Bt
        g_curr= g_curr .AND. prms%tr2freq
        IF (prms%gen_src) THEN
            IF (g_curr) THEN
                CALL LOGGER("File with source parameters for GEMMIE will be generated")
            ELSE
                CALL LOGGER("To genrate source parameters for GEMMIE you MUST "//&
                "at first calculate currents  in FREQUENCY domain")
            ENDIF
        ENDIF
        IF (prms%cnv_input) CALL LOGGER("The B data from "//prms%fn_in//&
            &" will be stored in the same format as restored fields")
    ENDSUBROUTINE


    SUBROUTINE  GET_FIELDS_FROM_COEFFS(Ntheta, Nphi, coeffs, q, ft, fout)
        COMPLEX(DP), INTENT(IN) :: coeffs(:,:,:)
        INTEGER, INTENT(IN) :: Ntheta, Nphi
        REAL(DP) :: q
        CHARACTER(len=*), INTENT(IN) :: ft
        CHARACTER(len=*), INTENT(IN) :: fout
        COMPLEX(DP), ALLOCATABLE :: Fr_out(:,:,:), Ft_out(:,:,:), Fp_out(:,:,:)
        REAL(DP), ALLOCATABLE :: theta(:), phi(:)
        INTEGER(HID_T) :: file_id
        CALL PREPARE_UNIFORM(Ntheta, PI, theta)
        CALL PREPARE_UNIFORM(Nphi, R_TWO*PI, phi)
        Nfreq=SIZE(coeffs,3)
        ALLOCATE(Fr_out(Ntheta, Nphi, Nfreq))
        ALLOCATE(Ft_out(Ntheta, Nphi, Nfreq))
        ALLOCATE(Fp_out(Ntheta, Nphi, Nfreq))
        CALL CALCULATE_ANGULAR_DERIVATIVES(N, coeffs, theta,&
            phi, q, Fp_out, Ft_out )
        CALL CALCULATE_BR(N,  coeffs, theta, phi, q, Fr_out)

        CALL LOGGER("Magnetic fields has been restored by coefficients obtained from "//ft)
        CALL CREATE_EMPTY_FILE(TRIM(fout))
        CALL OPEN_FILE_RW(TRIM(fout), file_id)
        CALL WRITE_ARRAY(Fp_out, "Bphi", file_id)
        CALL WRITE_ARRAY(Ft_out, "Btheta", file_id)
        CALL WRITE_ARRAY(Fr_out, "Br", file_id)
        CALL WRITE_ARRAY(theta, "Theta", file_id)
        CALL WRITE_ARRAY(phi, "Phi", file_id)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
        CALL LOGGER("Fields have been stored to disk in "//TRIM(fout))
        DEALLOCATE(Ft_out, Fp_out, Fr_out)
    ENDSUBROUTINE

    SUBROUTINE  GET_CURRENTS_FROM_COEFFS(Ntheta, Nphi, coeffs, q, ft, fout)
        COMPLEX(DP), INTENT(IN) :: coeffs(:,:,:)
        INTEGER, INTENT(IN) :: Ntheta, Nphi
        REAL(DP) :: q
        CHARACTER(len=*), INTENT(IN) :: ft
        CHARACTER(len=*), INTENT(IN) :: fout
        COMPLEX(DP), ALLOCATABLE :: Fr_out(:,:,:), Ft_out(:,:,:), Fp_out(:,:,:)
        COMPLEX(DP), ALLOCATABLE ::  Jphi(:,:,:), Jtheta(:,:,:), Jr(:,:,:)
        REAL(DP), ALLOCATABLE :: theta(:), phi(:)
        COMPLEX(DP), ALLOCATABLE :: coeffs2(:,:,:)
        INTEGER :: Nfreq, I
        CALL PREPARE_UNIFORM(Ntheta, PI, theta)
        CALL PREPARE_UNIFORM(Nphi, R_TWO*PI, phi)
        Nfreq=SIZE(coeffs,3)
        ALLOCATE(Ft_out(Ntheta, Nphi, Nfreq))
        ALLOCATE(Fp_out(Ntheta, Nphi, Nfreq))
        ALLOCATE(Jtheta(1, Ntheta, Nphi))
        ALLOCATE(Jphi(1, Ntheta, Nphi))
        ALLOCATE(Jr(1, Ntheta, Nphi))
        ALLOCATE(coeffs2(SIZE(coeffs,1), SIZE(coeffs,2), SIZE(coeffs,3)))
        DO I=1, SIZE(coeffs,2)
            coeffs2(:,I,:)=coeffs(:,I,:)*(R_TWO*I+R_ONE)/(I+R_ONE)
        ENDDO

        CALL CALCULATE_ANGULAR_DERIVATIVES(N, coeffs, theta,&
            phi, q, Ft_out, Fp_out )
        CALL LOGGER("Currents has been obtained by  "//ft)
        CALL LOGGER("Currents output is in a ROTATED coordinate system w.r.t GAMERA")
        Jr=C_ZERO

        DO I=1, Nfreq
            Jtheta(1,:,:)=CSHIFT(Ft_out(:,:,I), Nphi/2, 2)*CNV
            Jphi(1,:,:)=-CSHIFT(Fp_out(:,:,I), Nphi/2, 2)*CNV
            CALL WRITE_CURRENTS_TO_FILE(Jtheta, Jphi, Jr, mpi,&
                fout//INT_2_STR(I)//'.h5')
        ENDDO

        DEALLOCATE(Ft_out, Fp_out)
    ENDSUBROUTINE

    SUBROUTINE STORE_COEFFS(coeffs, fout)
        COMPLEX(DP), INTENT(IN) :: coeffs(:,:,:)
        CHARACTER(len=*), INTENT(IN) :: fout
        INTEGER(HID_T) :: file_id
        CALL CREATE_EMPTY_FILE(TRIM(fout))
        CALL OPEN_FILE_RW(TRIM(fout), file_id)
        CALL WRITE_ARRAY(coeffs, "Coefficients", file_id)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE 

    SUBROUTINE PRINT_SRC_DOMAIN(prms, Ntheta, Nphi, R)
        TYPE(RUN_PARAMS), INTENT(IN) :: prms
        INTEGER, INTENT(IN) :: Ntheta, Nphi
        REAL(DP), INTENT(IN) :: R
        INTEGER :: I, U
        LOGICAL :: gen_src
        gen_src= prms%calc_currents_Br .OR. prms%calc_currents_Bt
        gen_src= gen_src .AND. prms%tr2freq .AND. prms%gen_src
        IF (.NOT. gen_src) RETURN
        U= OPEN_FOR_WRITE(prms%src_domain)
        WRITE(U, *) "{"
        WRITE(U, *) '"Source Domain":{'
        WRITE(U, *) '"Radius of Source Domain":', R ,','
        WRITE(U, *)	'"Globe": true,   '
        WRITE(U, *) '"Nphi"      : ', Nphi, ','
        WRITE(U, *) '"Ntheta"      : ', Ntheta, ','
        WRITE(U, *) '"rdepths": [ 0  ,     1] '
        WRITE(U, *) '}'
        WRITE(U,*) "}"
        CLOSE(U)
    ENDSUBROUTINE

    SUBROUTINE PRINT_SOURCES(prms, Tmax, suff, Lfreq)
        TYPE(RUN_PARAMS), INTENT(IN) :: prms
        REAL(DP), INTENT(IN) ::Tmax
        CHARACTER(len=*), INTENT(IN) :: suff
        INTEGER, INTENT(IN) :: Lfreq
        REAL(DP) :: freq
        INTEGER :: I, U
        LOGICAL :: gen_src
        CHARACTER(len=:), ALLOCATABLE :: fsrc, out_name

        gen_src= prms%calc_currents_Br .OR. prms%calc_currents_Bt
        gen_src= gen_src .AND. prms%tr2freq .AND. prms%gen_src
        IF (.NOT. gen_src) RETURN
        U= OPEN_FOR_WRITE(prms%fn_out//suffix_src)
        DO I=1, Lfreq
            fsrc=run_prms%fn_out//suff//INT_2_STR(I)//'.h5'
            out_name=run_prms%res_fname//INT_2_STR(I)//'.h5'
            freq=I/Tmax
            WRITE(U,*) "{"
            WRITE(U,'(A, G15.8,3A)') '"Frequency": ', freq, ',',  '	"Source Type": "Distributed currents",'
            WRITE(U,*) '"Source Data": ', '"'//fsrc//'",'
            WRITE(U,*) '"Output suffix": ', '"'//out_name//'",'
            WRITE(U,*) '"Source Domain": ', '"'//prms%src_domain//'"'
            IF (I/=Lfreq) THEN
                WRITE(U, *) "},"
            ELSE
                WRITE(U, *) "}"
            ENDIF
        ENDDO
        WRITE(U, *) "]"
        CLOSE(U)
    ENDSUBROUTINE


    SUBROUTINE PREPARE_B_CMP(prms, cmp,  Bout, t_step, t_max )
        TYPE(RUN_PARAMS), INTENT(IN) :: prms
        CHARACTER(len=*), INTENT(IN) :: cmp
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: Bout(:,:,:)
        REAL(DP), INTENT(OUT) :: t_step, t_max
        REAL(DP), ALLOCATABLE :: A(:,:,:)
        INTEGER :: Nt
        CALL LOAD_B_CMP_FROM_GAMERA_OUTPUT(TRIM(prms%fn_in), prms%Ir, cmp,   A, t_step)
        IF (ALLOCATED(Bout)) DEALLOCATE(Bout)
        CALL LOGGER(cmp//" has been Loaded")
        

        IF (prms%tr2freq) THEN
            CALL DETREND(A)
            Nt=GET_Nfreq(SIZE(A,3))
            ALLOCATE(Bout(SIZE(A,1), SIZE(A,2), Nt))
            CALL CONVERT_FROM_TIME_TO_FREQ(A, Bout)
            CALL LOGGER(cmp//" has been Processed")
        ELSE
            ALLOCATE(Bout(SIZE(A,1), SIZE(A,2), SIZE(A,3)))
            Bout=A
        ENDIF
        t_max=t_step*SIZE(A,3)
    ENDSUBROUTINE

    SUBROUTINE LOAD_B_CMP_FROM_GAMERA_OUTPUT(fname, Nr, cmp,  Bcmp, dt)

        CHARACTER(LEN=*), INTENT(IN) :: fname
        INTEGER, INTENT(IN) :: Nr
        CHARACTER(LEN=*), INTENT(IN) :: cmp
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: Bcmp(:,:,:)
        REAL(DP), INTENT(OUT) :: dt

        REAL(DP), ALLOCATABLE :: TMP(:,:)
        INTEGER :: tp ! Type of the object
        INTEGER :: nmembers ! Number of group members
        INTEGER :: nm2 ! Number of group members
        CHARACTER(len=128) :: step_name
        INTEGER(HID_T) :: file_id        ! File identifier 
        INTEGER(HID_T) :: group_id, time_id      
        INTEGER(HID_T) :: B_set_id, dspace_id, memspace     

        INTEGER     ::  I, J

        INTEGER     ::   h5_error ! Error flag

        INTEGER (HSIZE_T):: chunk_size(3)
        INTEGER (HSIZE_T):: offset(3)


        INTEGER(HSIZE_T)  :: dims0(3), dims1(3)
        INTEGER(HSIZE_T) :: max_dims(3)
        REAL(DP), ALLOCATABLE :: time_steps(:)
        INTEGER :: I_ts, Max_ts, K_ts, Min_ts

        IF (ALLOCATED(Bcmp)) DEALLOCATE(Bcmp)

        CALL OPEN_FILE_RD(fname, file_id)

        CALL GET_GROUPS_NUMBER_BY_TEMPLATE(file_id, "Step#", Min_ts, Max_ts, K_ts )

        IF (K_ts/=Max_ts-Min_ts+1) THEN
            PRINT*, "There are gaps between time steps:", K_ts, Max_ts, Min_ts
            STOP 3
        ELSE
            !         PRINT*, "Number of time steps:", K_ts
        ENDIF

        offset=0
        offset(3)=Nr-1
        ALLOCATE(time_steps(K_ts))
        DO I=1, K_ts

            group_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, "/Step#", I-1)
            time_steps(I)=GET_TIME_STEP(group_id)
            CALL h5dopen_f(group_id, cmp, B_set_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

            CALL h5dget_space_f(B_set_id, dspace_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5sget_simple_extent_dims_f(dspace_id, dims1, max_dims, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            IF (I==1) THEN
                ALLOCATE(Bcmp(dims1(1), dims1(2), K_ts))
                ALLOCATE(TMP(dims1(1), dims1(2)))
                dims0=dims1
                chunk_size=dims1
                chunk_size(3)=1
            ELSEIF( ANY (dims0/=dims1) ) THEN
                PRINT*, "Inconsistency between groups:", dims0, dims1
                STOP 3
            ENDIF

            CALL h5screate_simple_f(2, chunk_size(1:2), memspace, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5sselect_hyperslab_f(dspace_id, H5S_SELECT_SET_F, offset, chunk_size , h5_error)   
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5dread_f(B_set_id, H5T_NATIVE_DOUBLE, TMP , chunk_size, h5_error,memspace, dspace_id)    
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            Bcmp(:,:,I)=TMP(dims1(1):1:-1,:)
            CALL h5dclose_f(B_set_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5gclose_f(group_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ENDDO

        CALL GET_CADENCE(time_steps, dt)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE GET_RADII(fin, R, R_E)
        CHARACTER(len=*), INTENT(IN) :: fin
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: R(:)
        REAL(DP), INTENT(OUT) :: R_E
        REAL(DP), ALLOCATABLE :: TMP(:,:,:)
        INTEGER, ALLOCATABLE :: dims(:)
        INTEGER (HID_T) :: file_id
        CALL OPEN_FILE_RD(fin, file_id)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, "Re", R_E)
        R_E=R_E*1000.0_DP
        CALL GET_DIMENSIONS(file_id, "Radcc", dims)
        ALLOCATE(TMP(dims(1), dims(2), dims(3)))
        CALL READ_ARRAY(file_id, "Radcc", TMP)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
        IF (ALLOCATED(R)) DEALLOCATE(R)
        ALLOCATE(R(dims(3)))
        R=SUM(SUM(TMP,1),1)*R_E/dims(1)/dims(2) 
    ENDSUBROUTINE

    FUNCTION GET_TIME_STEP(group_id) RESULT(RES)
        INTEGER(HID_T), INTENT(IN) :: group_id        ! File identifier 
        REAL(DP) :: RES
        CHARACTER(LEN=*), PARAMETER :: time_step_attr = "time" 
        CALL READ_ATTRIBUTE_IF_DEFINED(group_id, time_step_attr, RES)
    ENDFUNCTION

    SUBROUTINE GET_CADENCE(time_steps, dt)
        REAL(DP), INTENT(IN) :: time_steps(:)
        REAL(DP), INTENT(OUT) :: dt
        INTEGER :: I, N
        REAL(DP) :: dt0
        REAL(DP), PARAMETER :: DT_THRESHOLD=1e-8_DP
        N=SIZE(time_steps)
        dt=(time_steps(N)-time_steps(1))/(N-1)
        DO I=2, N
            dt0=time_steps(I)-time_steps(I-1)
            IF (ABS(dt0/dt-R_ONE)>DT_THRESHOLD) THEN
                PRINT*, "Inconsistent timesteps", dt, dt0, time_steps(I), time_steps(I-1) 
                STOP 4
            ENDIF
        ENDDO
    ENDSUBROUTINE

    PURE FUNCTION GET_Nfreq(L) RESULT(RES)
        INTEGER, INTENT(IN) :: L
        INTEGER :: RES
        RES=L/2
    ENDFUNCTION

    SUBROUTINE CONVERT_FROM_TIME_TO_FREQ(Bin, Bout)
        USE FFT_Module
        REAL(DP), INTENT(IN) :: Bin(:,:,:)
        COMPLEX(DP), INTENT(OUT) :: Bout(:,:,:)
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        INTEGER :: S(3)
        COMPLEX(DP) :: Btmp(SIZE(Bin,1)*SIZE(Bin,2), SIZE(Bin,3))
        S=SHAPE(Bin)
        Btmp=RESHAPE(Bin,[S(1)*S(2), S(3)])
        FFT_calc=CREATE_FFT_CALCULATOR(Btmp)
        CALL CALC_FFT(Btmp, FFT_calc, FFT_BWD)
        CALL DELETE_FFT_CALCULATOR(FFT_calc)
        Bout=RESHAPE(Btmp(:,2:SIZE(Bout,3)+1),[S(1), S(2), SIZE(Bout,3)]);
    ENDSUBROUTINE

    SUBROUTINE DETREND(B)
        REAL(DP), INTENT(INOUT) :: B(:,:,:)
        INTEGER :: L,  Nt
        L=SIZE(B,1)*SIZE(B,2)
        Nt=SIZE(B,3)
        CALL ZERO_DETREND(L, Nt, B)
    ENDSUBROUTINE

    SUBROUTINE ZERO_DETREND(L, Nt, U)
        INTEGER, INTENT(IN) :: L, Nt
        REAL(DP), INTENT(INOUT):: U(L, Nt)
        REAL(DP)  :: dlt, u0
        INTEGER :: I,  J

        CALL LOGGER("The detrend is performed by seting values at time interval ends to zero")
        DO I=1, L
            u0=U(I,1)
            dlt=U(I,Nt)-u0
            DO J=1, Nt
                U(I,J)=U(I,J)-u0-dlt*REAL((J-1),DP)/REAL((Nt-1),DP)
            ENDDO
        ENDDO
    ENDSUBROUTINE

    FUNCTION INT_2_STR(I) RESULT(RES)
        INTEGER, INTENT(IN) :: I
        CHARACTER(len=4) :: RES
        WRITE(RES,'(I4.4)') I
    ENDFUNCTION

    SUBROUTINE PREPARE_UNIFORM(Nx, Mval, x)
        INTEGER, INTENT(IN) :: Nx
        REAL(DP), INTENT(IN) :: Mval
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: x(:)
        REAL(DP) :: dx        
        INTEGER :: I
        IF (ALLOCATED(x)) DEALLOCATE(x)
        ALLOCATE(x(Nx))
        dx=Mval/Nx
        DO I=1, Nx
            x(I)=dx/R_TWO+(I-1)*dx
        ENDDO
    ENDSUBROUTINE
ENDPROGRAM
