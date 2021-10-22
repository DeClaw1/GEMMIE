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
!**********************************************************************************************************!
    CHARACTER(len=*), PARAMETER :: GAMERA_Br='dBr'
    CHARACTER(len=*), PARAMETER :: GAMERA_Btheta='dBt'
    CHARACTER(len=*), PARAMETER :: GAMERA_Bphi='dBp'
    CHARACTER(len=*), PARAMETER :: Step_template="Step#"
!**********************************************************************************************************!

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


    CALL INIT_WORK_WITH_HDF5()

    IF (run_prms%restore_fields_Br) THEN
        CALL LOGGER("Start B restoration by dBr  from "//run_prms%fn_in)
        CALL RESTORE_dB_STEP_BY_STEP(run_prms%fn_in, 'r', run_prms%fn_out//suffix_fields_Br)
        CALL LOGGER("All components of B has been restorted by using dBr from "//run_prms%fn_in)
    ENDIF

    IF (run_prms%restore_fields_Bt) THEN
        CALL LOGGER("Start B restoration by dBt, dBp  from "//run_prms%fn_in)
        CALL RESTORE_dB_STEP_BY_STEP(run_prms%fn_in, 't', run_prms%fn_out//suffix_fields_Bt)
        CALL LOGGER("All components of B has been restorted by using dBt, dBp from "//run_prms%fn_in)
    ENDIF

    use_br=run_prms%calc_coeff_Br .OR. &
        run_prms%calc_currents_Br 
    use_bt=run_prms%calc_coeff_Bt .OR. &
        run_prms%calc_currents_Bt 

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
            CALL WRITE_ARRAY(Br_in, "Br", cnv_id, &
                COMP_LEVEL=HDF5_MIN_COMPRESSION_LEVEL)
        ELSE
            CALL WRITE_ARRAY(REAL(Br_in, DP), "Br", cnv_id, &
                COMP_LEVEL=HDF5_MIN_COMPRESSION_LEVEL)
        ENDIF
    ENDIF

    IF (use_br) THEN
        Ntheta = SIZE(Br_in,1)
        Nphi   = SIZE(Br_in,2)
        Nfreq  = SIZE(Br_in,3)
        N=GET_Nsph(Ntheta)
        ALLOCATE(coeffs_rt(-N:N,1:N, Nfreq))
        coeffs_rt=C_ZERO
        CALL GET_EPS_N_M_BY_BR(N, Br_in, FEJER_QUADRATURE, coeffs_rt)
        CALL LOGGER("Coefficients by Br    has been obtained")
        IF (run_prms%calc_coeff_Br) THEN
            CALL STORE_COEFFS(coeffs_rt,  run_prms%fn_out//suffix_cf_Br)
            CALL LOGGER("Coefficients by Br    has been stored to disk in "&
                //run_prms%fn_out//suffix_cf_Br)
        ENDIF

        IF (run_prms%calc_currents_Br) THEN
            CALL GET_CURRENTS_FROM_COEFFS(Ntheta, Nphi, coeffs_rt, run_prms%q, &
              "Br",  run_prms%fn_out//suffix_curr_Br)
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
            CALL WRITE_ARRAY(Bt_in, "Btheta", cnv_id, &
                COMP_LEVEL=HDF5_MIN_COMPRESSION_LEVEL)
            CALL WRITE_ARRAY(Bp_in, "Bphi", cnv_id, &
                COMP_LEVEL=HDF5_MIN_COMPRESSION_LEVEL)
        ELSE
            CALL WRITE_ARRAY(REAL(Bt_in, DP), "Btheta", cnv_id, &
                COMP_LEVEL=HDF5_MIN_COMPRESSION_LEVEL)
            CALL WRITE_ARRAY(REAL(Bp_in, DP), "Bphi", cnv_id, &
                COMP_LEVEL=HDF5_MIN_COMPRESSION_LEVEL)
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE (cnv_id)
    ENDIF

    IF (use_bt) THEN
        Ntheta = SIZE(Bt_in,1)
        Nphi   = SIZE(Bt_in,2)
        Nfreq  = SIZE(Bt_in,3)
        N=GET_Nsph(Ntheta)
        ALLOCATE(coeffs_rt(-N:N,1:N, Nfreq))
        coeffs_rt=C_ZERO
        CALL GET_EPS_N_M_BY_Bt_Bp(N, Bt_in, Bp_in, FEJER_QUADRATURE, coeffs_rt)
        CALL LOGGER("Coefficients by Btheta, Bphi    has been obtained")
        IF (run_prms%calc_coeff_Bt) THEN
            CALL STORE_COEFFS(coeffs_rt,  run_prms%fn_out//suffix_cf_Bt)
            CALL LOGGER("Coefficients by Bt    has been stored to disk in "&
                //run_prms%fn_out//suffix_cf_Bt)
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
        CALL LOGGER(" ")
        CALL LOGGER("***********************************************")
        CALL LOGGER( "To restore all components of B field by using radial &
            &component Br only use "//flag_fields_Br)
        CALL LOGGER( "To restore all components of B field by using angular &
            & components Btheta, Bphi only use "//flag_fields_Bt)
        CALL LOGGER( "The restoration is ALWAYS performed in TIME domain")
        CALL LOGGER("***********************************************")

        CALL LOGGER(" ")
        CALL LOGGER( "To perfrom Fourier transform to FREQUENCY domain use "//flag_fft)
        CALL LOGGER( "To store the potential expansion coefficients obtained&
            & by  Br use "//flag_cf_Br)
        CALL LOGGER( "To store the potential expansion coefficients obtained&
            & by  Btheta, Bphi use "//flag_cf_Bt)
        CALL LOGGER(" ")
        CALL LOGGER("-----------------------------------------------")
        CALL LOGGER( "To calculate equivalent currents by using Br use "//flag_curr_Br)
        CALL LOGGER( "To calculate equivalent currents by using Btheta and Bphi use "//flag_curr_Bt)
        CALL LOGGER( "To generate file with sources data in GEMMIE format use "//flag_gen_src//" <SRC_DOMAIN> <RES_SUFFIX>")
        CALL LOGGER( "This option works ONLY together with "//flag_fft//" and one of "//flag_curr_Br//", "//flag_curr_Bt) 
        CALL LOGGER("-----------------------------------------------")

        CALL LOGGER(" ")
        CALL LOGGER( "To convert from GAMERA format to simple datasets use "//flag_cnv_input)
        CALL LOGGER( "To get external fields as simple datasetes in FREQUENCY domain use "&
            //flag_fft//" "//flag_cnv_input)

        CALL LOGGER("To set flags"//flag_cf_Br//", "//flag_curr_Br//", "//flag_fields_Br//&
            ", "//flag_cf_Bt//", "//flag_curr_Bt//", "//flag_fields_Bt//&
            " at the same time just use "//flag_all)
    ENDSUBROUTINE

    SUBROUTINE PRINT_PARAMS(prms)
        TYPE(RUN_PARAMS), INTENT(IN) :: prms
        LOGICAL :: g_curr
        CALL LOGGER("Input file: "//prms%fn_in)
        CALL LOGGER("Output prefix: "//prms%fn_out)
        IF (prms%tr2freq) CALL LOGGER("Conversion to frequency domain will be performed")

        IF (prms%calc_coeff_Br) CALL LOGGER("Coefficients obtained by Br will be stored to file " // &
            prms%fn_out//suffix_cf_Br)
        IF (prms%calc_coeff_Bt) CALL LOGGER("Coefficients obtained by Bt will be stored to file " // &
            prms%fn_out//suffix_cf_Bt)

        IF (prms%calc_currents_Br) CALL LOGGER("Currents obtained by Br will be stored to file " // &
            prms%fn_out//suffix_curr_Br//"<FREQUENCY-NUMBER>.h5 in the GEMMIE-compatible format")
        IF (prms%calc_currents_Bt) CALL LOGGER("Currents obtained by Bt will be stored to file " // &
            prms%fn_out//suffix_curr_Bt//"<FREQUENCY-NUMBER>.h5 in the GEMMIE-compatible format")

        IF (prms%calc_currents_Br .OR. prms%calc_currents_Bt) THEN 
            CALL LOGGER("The order of elements in Theta direction will be reversed!")
            CALL LOGGER("The order of elements in Phi direction will be started from antimeridian !")
            CALL LOGGER("These changes are necessary for the compatibility with GEMMIE")
        ENDIF

        IF (prms%restore_fields_Br) THEN
            CALL LOGGER("B field will be restored by Br only and stored to file "// &
                prms%fn_out//suffix_fields_Br//" in the GAMERA-compatible format")
            CALL LOGGER("The restoration is ALWAYS performed in TIME domain")
        ENDIF
        IF (prms%restore_fields_Bt) THEN
            CALL LOGGER("B field will be restored by Btheta, Bphi only and stored to file "// &
                prms%fn_out//suffix_fields_Bt//" in the GAMERA-compatible format")
            CALL LOGGER("The restoration is ALWAYS performed in TIME domain")
        ENDIF

        g_curr= prms%calc_currents_Br .OR. prms%calc_currents_Bt
        g_curr= g_curr .AND. prms%tr2freq
        IF (prms%gen_src) THEN
            IF (g_curr) THEN
                CALL LOGGER("File "//prms%fn_out//suffix_src//" with the sources' parameters for GEMMIE will be generated")
                CALL LOGGER("File "//prms%src_domain//" with the Source Domain for GEMMIE will be generated")
            ELSE
                CALL LOGGER("To generate source parameters for GEMMIE you MUST "//&
                    "at first CALCULATE currents  in FREQUENCY domain")
            ENDIF
        ENDIF
        IF (prms%cnv_input) THEN
            CALL LOGGER("The B data from "//prms%fn_in//&
                " will be converted to simple datasets in file "// &
                prms%fn_out//suffix_cnv)
            CALL LOGGER("The order of elements in Theta direction will be reversed!")
            CALL LOGGER("The order of elements in Phi direction will be started from 180 W !")
            CALL LOGGER("This is slow process. Be patient")
        ENDIF
    ENDSUBROUTINE

    PURE FUNCTION GET_Nsph(Ntheta) RESULT(RES)
        INTEGER, INTENT(IN) :: Ntheta
        INTEGER :: RES
        RES=Ntheta/2-1
    ENDFUNCTION

    SUBROUTINE  RESTORE_FIELDS_BY_COEFFS(coeffs, q, B_out, theta, phi)
        COMPLEX(DP), INTENT(IN) :: coeffs(:,:,:)
        REAL(DP) :: q
        COMPLEX(DP), INTENT(OUT) :: B_out(:,:,:,H_THETA:)
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: theta(:), phi(:)
        INTEGER(HID_T) :: file_id
        CALL PREPARE_UNIFORM(SIZE(B_out, 1), PI, theta)
        CALL PREPARE_UNIFORM(SIZE(B_out, 2), R_TWO*PI, phi)
        CALL CALCULATE_ANGULAR_DERIVATIVES( SIZE(coeffs,2), coeffs, theta,&
            phi, q, B_out(:,:,:, H_PHI),B_out(:,:,:, H_THETA) )
        CALL CALCULATE_BR(SIZE(coeffs,2),  coeffs, theta, phi, q, B_out(:,:,:, H_R))
    ENDSUBROUTINE

    SUBROUTINE  STORE_FIELDS_SIMPLE(theta, phi, B_out,  fout)
        REAL(DP), INTENT(IN) :: theta(:), phi(:)
        COMPLEX(DP), INTENT(IN) :: B_out(:,:,:,:)
        CHARACTER(len=*), INTENT(IN) :: fout
        INTEGER(HID_T) :: file_id

        CALL CREATE_EMPTY_FILE(TRIM(fout))
        CALL OPEN_FILE_RW(TRIM(fout), file_id)
        CALL WRITE_ARRAY(B_out(:,:,:, H_PHI), "Bphi", file_id, &
            COMP_LEVEL=HDF5_MIN_COMPRESSION_LEVEL)
        CALL WRITE_ARRAY(B_out(:,:,:, H_THETA), "Btheta", file_id, &
            COMP_LEVEL=HDF5_MIN_COMPRESSION_LEVEL)
        CALL WRITE_ARRAY(B_out(:,:,:, H_R), "Br", file_id, &
            COMP_LEVEL=HDF5_MIN_COMPRESSION_LEVEL)

        CALL WRITE_ARRAY(theta, "Theta", file_id)
        CALL WRITE_ARRAY(phi, "Phi", file_id)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
        CALL LOGGER("Fields have been stored to disk in "//TRIM(fout))
    ENDSUBROUTINE

    SUBROUTINE  GET_AND_STORE_FIELDS_FROM_COEFFS(Ntheta, Nphi, coeffs, q, ft, fout)
        COMPLEX(DP), INTENT(IN) :: coeffs(:,:,:)
        INTEGER, INTENT(IN) :: Ntheta, Nphi
        REAL(DP) :: q
        CHARACTER(len=*), INTENT(IN) :: ft
        CHARACTER(len=*), INTENT(IN) :: fout
        COMPLEX(DP), ALLOCATABLE :: B_out(:,:,:,:)
        REAL(DP), ALLOCATABLE :: theta(:), phi(:)
        ALLOCATE(B_out(Ntheta, Nphi, Nfreq, H_THETA:H_R))
        CALL RESTORE_FIELDS_BY_COEFFS(coeffs, q, B_out, theta, phi)
        CALL LOGGER("Magnetic fields has been restored by coefficients obtained from "//ft)
        CALL STORE_FIELDS_SIMPLE(theta, phi, B_out,  fout)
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
        Jr=C_ZERO

        DO I=1, Nfreq
            Jtheta(1,:,:)=Ft_out(:,:,I)*CNV
            Jphi(1,:,:)=-Fp_out(:,:,I)*CNV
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
            WRITE(U,'(A, G30.15, 3A)') '"Frequency": ', freq, ',',  '	"Source Type": "Distributed currents",'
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

        CALL GET_GROUPS_NUMBER_BY_TEMPLATE(file_id, Step_template, Min_ts, Max_ts, K_ts )

        IF (K_ts/=Max_ts-Min_ts+1) THEN
            PRINT*, "There are gaps between time steps:", K_ts, Max_ts, Min_ts
            STOP 3
        ELSE
            !         PRINT*, "Number of time steps:", K_ts
        ENDIF

        offset=0
        offset(3)=Nr-1
        ALLOCATE(time_steps(Min_ts:Max_ts))
        DO I=Min_ts, Max_ts

            group_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Step_template, I)
            time_steps(I)=GET_TIME_STEP(group_id)
            CALL h5dopen_f(group_id, cmp, B_set_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

            CALL h5dget_space_f(B_set_id, dspace_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5sget_simple_extent_dims_f(dspace_id, dims1, max_dims, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            IF (I==Min_ts) THEN
                ALLOCATE(Bcmp(dims1(1), dims1(2), Min_ts:Max_ts))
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
            ! APPLY DIFFERENCES IN ORIGIN AND ELEMENT ORDER!
            Bcmp(:,:,I)=CSHIFT(TMP(dims1(1):1:-1,:),dims1(2)/2,2)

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

    FUNCTION GET_MJD_TIME(group_id) RESULT(RES)
        INTEGER(HID_T), INTENT(IN) :: group_id        ! File identifier 
        REAL(DP) :: RES
        CHARACTER(LEN=*), PARAMETER :: MJD_step_attr = "MJD" 
        CALL READ_ATTRIBUTE_IF_DEFINED(group_id, MJD_step_attr, RES)
        RES=RES*24.0_DP*3600.0_DP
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
                PRINT*, "Inconsistent timesteps", I,  dt, dt0, time_steps(I), time_steps(I-1) 
                STOP 4
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE RESTORE_dB_STEP_BY_STEP(fin, cmp, fout)

        CHARACTER(LEN=*), INTENT(IN) :: fin, cmp,  fout
        INTEGER(HID_T) :: file_in_id, file_out_id
        INTEGER :: I_ts, Max_ts, K_ts, Min_ts
        REAL(DP) :: R_E
        CHARACTER(LEN=10) :: coord_sys
        CALL OPEN_FILE_RD(TRIM(fin), file_in_id)

        CALL GET_GROUPS_NUMBER_BY_TEMPLATE(file_in_id, Step_template, Min_ts, Max_ts, K_ts )

        IF (K_ts/=Max_ts-Min_ts+1) THEN
            PRINT*, "There are gaps between time steps:", K_ts, Max_ts, Min_ts
            STOP 3
        ELSE
            !         PRINT*, "Number of time steps:", K_ts
        ENDIF

        CALL CREATE_EMPTY_FILE(TRIM(fout))
        CALL OPEN_FILE_RW(TRIM(fout), file_out_id)
        CALL COPY_BY_TEMPLATE(file_in_id, Step_template, .FALSE., file_out_id)

        CALL READ_ATTRIBUTE_IF_DEFINED(file_in_id, "Re", R_E)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_in_id, "CoordinatesID", coord_sys)

        CALL ADD_ATTRIBUTE(file_out_id, "Re", R_E)
        CALL ADD_ATTRIBUTE(file_out_id, "CoordinatesID", TRIM(coord_sys))

        CALL LOGGER("IMPORTANT!")
        CALL LOGGER("Only Re and CoordinatesID attributes have been copied from / group of "// &
            TRIM(fin)//" to "//TRIM(fout))
        CALL LOGGER("If there are any other important attributes then you should copy them by yourself")

        DO I_ts=Min_ts, Max_ts
                CALL PROCESS_SINGLE_TIME_STEP(file_in_id, cmp, I_ts, file_out_id)
        ENDDO

        CALL FINALIZE_WORK_WITH_FILE(file_in_id)
        CALL FINALIZE_WORK_WITH_FILE(file_out_id)
    ENDSUBROUTINE
    
    SUBROUTINE PROCESS_SINGLE_TIME_STEP(file_in_id, cmp, It, file_out_id)
        INTEGER (HID_T), INTENT(IN) :: file_in_id
        CHARACTER(len=1), INTENT(IN) :: cmp
        INTEGER, INTENT(IN) :: It
        INTEGER (HID_T), INTENT(IN) :: file_out_id
        INTEGER (HID_T) :: step_id, step_id_out
        REAL(DP), ALLOCATABLE :: TMP(:,:,:), theta(:), phi(:)
        COMPLEX(DP), ALLOCATABLE :: Br_in(:,:,:), Bt_in(:,:,:), Bp_in(:,:,:)
        COMPLEX(DP), ALLOCATABLE :: coeffs(:,:,:)
        COMPLEX(DP), ALLOCATABLE :: B_out(:,:,:,:)
        INTEGER, ALLOCATABLE :: dims(:)
        INTEGER :: Nsph
        LOGICAL :: exists
        CHARACTER(len=20) :: num
        CHARACTER(len=20+LEN_TRIM(Step_template)) :: gr_name
        CHARACTER(len=128) ::msg
        INTEGER     ::   h5_error
        LOGICAL :: chk 

        step_id=GET_GROUP_ID_BY_TEMPLATE_N(file_in_id, Step_template, It, exists)
        IF (.NOT. exists) RETURN
        WRITE(msg, '(I4, A, A, G30.20, A, A, G15.9, A)') It, "|", &
            "MJD:", GET_MJD_TIME(step_id), 's ', &
          "time:",  GET_TIME_STEP(step_id), 's'
        CALL LOGGER(TRIM(msg))
        CALL GET_DIMENSIONS(step_id, GAMERA_Br, dims)
        ALLOCATE(TMP(dims(1), dims(2), dims(3)))
        N=GET_Nsph(dims(1))
        ALLOCATE(coeffs(-N:N,1:N, dims(3)))
        coeffs=C_ZERO
        IF (cmp=="r") THEN
            CALL READ_ARRAY(step_id, GAMERA_Br, TMP)
            ALLOCATE(Br_in(dims(1), dims(2), dims(3)))
            Br_in=TMP(dims(1):1:-1, :, :)
            CALL GET_EPS_N_M_BY_BR(N, Br_in, FEJER_QUADRATURE, coeffs)
            DEALLOCATE(Br_in)
        ELSE
            CALL READ_ARRAY(step_id, GAMERA_Btheta, TMP)
            ALLOCATE(Bt_in(dims(1), dims(2), dims(3)))
            Bt_in=TMP(dims(1):1:-1, :,  :)
            CALL READ_ARRAY(step_id, GAMERA_Bphi, TMP)
            ALLOCATE(Bp_in(dims(1), dims(2), dims(3)))
            Bp_in=TMP(dims(1):1:-1, :, :)
            CALL GET_EPS_N_M_BY_Bt_Bp(N, Bt_in, Bp_in, FEJER_QUADRATURE, coeffs)
            DEALLOCATE(Bt_in, Bp_in)
        ENDIF
        DEALLOCATE(TMP)
        ALLOCATE(B_out(dims(1), dims(2), dims(3), H_THETA:H_R))

        CALL RESTORE_FIELDS_BY_COEFFS(coeffs, R_ONE, B_out, theta, phi)
        DEALLOCATE(coeffs)

        WRITE(num, *)  It
        gr_name=TRIM(Step_template)//ADJUSTL(num)
        CALL COPY_GROUP(file_in_id, file_out_id, TRIM(gr_name))
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5gopen_f(file_out_id, trim(gr_name), step_id_out, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)


        CALL WRITE_ARRAY(REAL(B_out(dims(1):1:-1,:,:, H_THETA), DP), GAMERA_Btheta,&
            step_id_out, SAVE_AS_REAL)
        CALL WRITE_ARRAY(REAL(B_out(dims(1):1:-1,:,:, H_PHI), DP), GAMERA_Bphi,&
            step_id_out, SAVE_AS_REAL)
        CALL WRITE_ARRAY(REAL(B_out(dims(1):1:-1,:,:, H_R), DP), GAMERA_Br,&
            step_id_out, SAVE_AS_REAL)

        CALL CLOSE_GROUP(step_id)
        CALL CLOSE_GROUP(step_id_out)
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
