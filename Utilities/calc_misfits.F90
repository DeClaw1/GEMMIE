PROGRAM CALC_MISFITS
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE RESPONSES_MODULE
    USE RESPONSES_IO
    USE ARRAYS_UTILITIES
    USE LISTS_UTILITIES
    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_input='--input'
    CHARACTER(len=*), PARAMETER :: flag_output='--output'
    CHARACTER(len=*), PARAMETER :: flag_print_resp='--print-resp'

    CHARACTER(len = :), ALLOCATABLE:: fin_obs_nm
    CHARACTER(len = :), ALLOCATABLE:: fin_mod_nm
    CHARACTER(len=:), ALLOCATABLE :: fout_nm
    INTEGER :: Rtp
    LOGICAL :: print_resp

    CALL INITTIMER

    CALL INITILIZE_LOGGER("Misfits calculator for GEMMIE output ", .FALSE.)
    CALL LOGGER("Compatible with GEMMIE VERSION: "//GEMMIE_VERSION)
    CALL PARSE_ARGS(fin_obs_nm, fin_mod_nm, fout_nm, Rtp, print_resp)
    CALL INIT_WORK_WITH_HDF5()
   
    IF ( .NOT. print_resp) THEN 
        CALL PRINT_NRMS( fin_obs_nm, fin_mod_nm, Rtp,  fout_nm)
    ELSE
        CALL PRINT_RESPONSES( fin_obs_nm, fin_mod_nm, Rtp,  fout_nm)
    ENDIF

    CALL FINALIZE_WORK_WITH_HDF5()
    CALL LOGGER("MAALI")

CONTAINS 

    SUBROUTINE PRINT_NRMS( fin_obs, fin_mod, Rtp,  fout)
        CHARACTER(len=*),  INTENT(IN) :: fin_obs, fin_mod, fout
        INTEGER, INTENT(IN) :: Rtp
        REAL(DP), ALLOCATABLE :: rms_per_freq(:)
        REAL(DP), ALLOCATABLE :: freqs_un(:)
        REAL(DP), ALLOCATABLE :: rms_per_site(:)
        REAL(DP), ALLOCATABLE :: coords(:,:)
        REAL(DP) :: rms
        TYPE (VALS_LIST_STRING) :: st_names_obs
        TYPE (LIST_ELEM_STRING), POINTER :: p
        INTEGER :: U
        INTEGER :: I, N_resp
        CALL CALC_NRMS(fin_obs, fin_mod, Rtp, &
            rms_per_freq, freqs_un, rms_per_site, st_names_obs, coords, &
            rms, N_resp)
        CALL PRINTF_LOG('Total nRMS:', rms)
        CALL PRINTF_LOG('Number of responses:', N_resp)
        U=OPEN_FOR_WRITE('RMS_per_freq_'//TRIM(fout))
        DO I=1, SIZE(freqs_un)
            WRITE(U, FMT='(G25.15 G25.15)') freqs_un(I), rms_per_freq(I)
        ENDDO
        CLOSE(U)
        U=OPEN_FOR_WRITE('RMS_per_site_'//TRIM(fout))
        p=>st_names_obs%list
        DO I=1, SIZE(rms_per_site)
            WRITE(U, FMT='(4G25.15 A)') coords(:, I), rms_per_site(I), '% '//p%val
            p=>p%next
        ENDDO
        CLOSE(U)
    ENDSUBROUTINE
    

    SUBROUTINE CALC_NRMS(fin_obs, fin_mod, Rtp, rms_per_freq, freqs_un, &
            rms_per_site, st_names_obs, coords_obs, rms, N_resp)
        CHARACTER(len=*),  INTENT(IN) :: fin_obs, fin_mod
        INTEGER, INTENT(IN) :: Rtp
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: rms_per_freq(:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: freqs_un(:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: rms_per_site(:)
        TYPE (VALS_LIST_STRING), INTENT(OUT) :: st_names_obs
        REAL(DP), INTENT(OUT) :: rms
        INTEGER , INTENT(OUT) :: N_resp
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: coords_obs(:,:)
        REAL(DP), ALLOCATABLE     :: freqs_obs(:)
        REAL(DP), ALLOCATABLE     :: W_obs(:,:,:)
        COMPLEX(DP), ALLOCATABLE  :: vals_obs(:,:,:)
        INTEGER, ALLOCATABLE :: st_codes_obs(:)
        REAL(DP), ALLOCATABLE     :: coords_mod(:,:)
        REAL(DP), ALLOCATABLE     :: freqs_mod(:)
        REAL(DP), ALLOCATABLE     :: W_mod(:,:,:)
        COMPLEX(DP), ALLOCATABLE  :: vals_mod(:,:,:)
        INTEGER, ALLOCATABLE :: st_codes_mod(:)
        TYPE (VALS_LIST_STRING) :: st_names_mod
        INTEGER, ALLOCATABLE :: st_codes_un(:)
        REAL(DP) :: df
        INTEGER :: Nst_obs, Nst_mod, Nrp_obs, Nrp_mod, N
        CALL GET_RESPONSES_FOR_ALL_STATIONS_BY_KIND(fin_obs, Rtp, coords_obs, freqs_obs,&
            vals_obs, W_obs, st_codes_obs, st_names_obs)
        CALL GET_RESPONSES_FOR_ALL_STATIONS_BY_KIND(fin_mod, Rtp, coords_mod, freqs_mod,&
            vals_mod, W_mod, st_codes_mod, st_names_mod)

        Nst_obs=SIZE(coords_obs, 2)
        Nst_mod=SIZE(coords_mod, 2)
        IF ( Nst_obs /= Nst_mod ) THEN
            CALL LOGGER_ERROR('Inconsistent number of observation sites')
            CALL PRINTF_ERR(fin_obs//':', Nst_obs)
            CALL PRINTF_ERR(fin_mod//':', Nst_mod)
            CALL FINALIZE_WORK_WITH_HDF5()
            STOP 2
        ENDIF
        Nrp_obs=SIZE(freqs_obs)
        Nrp_mod=SIZE(freqs_mod)
        IF ( Nrp_obs /= Nrp_mod ) THEN
            CALL LOGGER_ERROR('Inconsistent number of responses')
            CALL PRINTF_ERR(fin_obs//':', Nrp_obs)
            CALL PRINTF_ERR(fin_mod//':', Nrp_mod)
            CALL FINALIZE_WORK_WITH_HDF5()
            STOP 2
        ENDIF
        df=MAXVAL(ABS(freqs_mod/freqs_obs-R_ONE))
        IF (df>1e-5_DP) THEN
            CALL LOGGER_ERROR('Inconsistent frequencies')
            N=MAXLOC(ABS(freqs_mod/freqs_obs-R_ONE),1)
            CALL PRINTF_ERR(fin_obs//':', freqs_obs(N))
            CALL PRINTF_ERR(fin_mod//':', freqs_mod(N))
            CALL FINALIZE_WORK_WITH_HDF5()
            STOP 2
        ENDIF
        CALL CALC_RMS_PER_FREQ(freqs_obs, vals_obs, w_obs, &
            vals_mod, rms_per_freq, freqs_un, rms)
        CALL CALC_RMS_PER_SITE(st_codes_obs, vals_obs, w_obs, &
            vals_mod, rms_per_site, st_codes_un)
        N_resp=SIZE(vals_obs)
    ENDSUBROUTINE
    
    SUBROUTINE PRINT_RESPONSES( fin_obs, fin_mod, Rtp,  fout)
        CHARACTER(len=*),  INTENT(IN) :: fin_obs, fin_mod, fout
        INTEGER, INTENT(IN) :: Rtp
        REAL(DP), ALLOCATABLE :: freqs(:)
        REAL(DP), ALLOCATABLE :: coords(:,:)
        REAL(DP), ALLOCATABLE    :: W_obs(:,:,:)
        COMPLEX(DP), ALLOCATABLE  :: vals_obs(:,:,:)
        COMPLEX(DP), ALLOCATABLE  :: vals_mod(:,:,:)
        TYPE (VALS_LIST_STRING) :: st_names_obs
        TYPE (LIST_ELEM_STRING), POINTER :: p
        INTEGER :: U
        INTEGER :: I,  I1, I2
        CALL GET_RESP_FOR_CMP(fin_obs, fin_mod, Rtp, st_names_obs, coords, freqs, vals_obs, vals_mod, W_obs )
        U=OPEN_FOR_WRITE(TRIM(fout))
        p=>st_names_obs%list
        DO I=1, SIZE(freqs)
            DO I2=1, SIZE(vals_obs, 2)
                DO I1=1, SIZE(vals_obs, 1)
                    WRITE(U, FMT='(9G25.15 A)') coords(:, I), freqs(I), vals_obs(I1, I2, I), &
                        vals_mod(I1, I2, I), W_obs(I1, I2, I), &
                        '% '//p%val
                ENDDO
            ENDDO
            p=>p%next
        ENDDO
        CLOSE(U)
    ENDSUBROUTINE

    SUBROUTINE GET_RESP_FOR_CMP(fin_obs, fin_mod, Rtp, st_names_obs, coords_obs, freqs_obs, vals_obs, vals_mod, W_obs )
        CHARACTER(len=*),  INTENT(IN) :: fin_obs, fin_mod
        INTEGER, INTENT(IN) :: Rtp
        TYPE (VALS_LIST_STRING), INTENT(OUT) :: st_names_obs
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: coords_obs(:,:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT)     :: freqs_obs(:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT)     :: W_obs(:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT)  :: vals_obs(:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT)  :: vals_mod(:,:,:)
        INTEGER, ALLOCATABLE :: st_codes_obs(:)
        REAL(DP), ALLOCATABLE     :: coords_mod(:,:)
        REAL(DP), ALLOCATABLE     :: freqs_mod(:)
        REAL(DP), ALLOCATABLE     :: W_mod(:,:,:)
        INTEGER, ALLOCATABLE :: st_codes_mod(:)
        TYPE (VALS_LIST_STRING) :: st_names_mod
        REAL(DP) :: df
        INTEGER :: Nst_obs, Nst_mod, Nrp_obs, Nrp_mod, N
        CALL GET_RESPONSES_FOR_ALL_STATIONS_BY_KIND(fin_obs, Rtp, coords_obs, freqs_obs,&
            vals_obs, W_obs, st_codes_obs, st_names_obs, .TRUE.)
        CALL GET_RESPONSES_FOR_ALL_STATIONS_BY_KIND(fin_mod, Rtp, coords_mod, freqs_mod,&
            vals_mod, W_mod, st_codes_mod, st_names_mod, .TRUE.)

        Nst_obs=SIZE(coords_obs, 2)
        Nst_mod=SIZE(coords_mod, 2)
        IF ( Nst_obs /= Nst_mod ) THEN
            CALL LOGGER_ERROR('Inconsistent number of observation sites')
            CALL PRINTF_ERR(fin_obs//':', Nst_obs)
            CALL PRINTF_ERR(fin_mod//':', Nst_mod)
            CALL FINALIZE_WORK_WITH_HDF5()
            STOP 2
        ENDIF
        Nrp_obs=SIZE(freqs_obs)
        Nrp_mod=SIZE(freqs_mod)
        IF ( Nrp_obs /= Nrp_mod ) THEN
            CALL LOGGER_ERROR('Inconsistent number of responses')
            CALL PRINTF_ERR(fin_obs//':', Nrp_obs)
            CALL PRINTF_ERR(fin_mod//':', Nrp_mod)
            CALL FINALIZE_WORK_WITH_HDF5()
            STOP 2
        ENDIF
        df=MAXVAL(ABS(freqs_mod/freqs_obs-R_ONE))
        IF (df>1e-5_DP) THEN
            CALL LOGGER_ERROR('Inconsistent frequencies')
            N=MAXLOC(ABS(freqs_mod/freqs_obs-R_ONE),1)
            CALL PRINTF_ERR(fin_obs//':', freqs_obs(N))
            CALL PRINTF_ERR(fin_mod//':', freqs_mod(N))
            CALL FINALIZE_WORK_WITH_HDF5()
            STOP 2
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE CALC_RMS_PER_FREQ(freqs, vals_obs, w_obs, vals_mod, rms_per_freq, freqs_un, rms)
        REAL(DP), INTENT(IN)     :: freqs(:)
        REAL(DP), INTENT(IN)     :: w_obs(:,:,:)
        COMPLEX(DP), INTENT(IN)  :: vals_obs(:,:,:)
        COMPLEX(DP), INTENT(IN)  :: vals_mod(:,:,:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: rms_per_freq(:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT)  :: freqs_un(:)
        REAL(DP), INTENT(OUT) :: rms
        REAL(DP), ALLOCATABLE     :: D(:, :)
        INTEGER :: Nrp
        INTEGER :: Irp,  N, Nfreq, Jfr
        INTEGER , ALLOCATABLE :: N_resp_per_freq(:)
        Nrp=SIZE(freqs)
        ALLOCATE(freqs_un(Nrp))
        freqs_un=SORT_UNIQ(freqs, Nfreq) 
        ALLOCATE(rms_per_freq(Nfreq))
        rms_per_freq=freqs_un(1:Nfreq)
        DEALLOCATE(freqs_un)
        ALLOCATE(freqs_un(Nfreq))
        freqs_un=rms_per_freq
        ALLOCATE(N_resp_per_freq(Nfreq))
        IF (Rtp==Impedance_Tensor) THEN
            ALLOCATE(D(2,2))
            N=4
        ELSEIF (Rtp==Tipper) THEN
            ALLOCATE(D(1,2))
            N=2
        ENDIF
        N_resp_per_freq=0
        rms_per_freq=R_ZERO
        DO Irp=1, Nrp
            Jfr=GET_FREQ_IND(freqs_un, freqs(Irp))
            D=ABS(vals_obs(:,:, Irp)-vals_mod(:,:, Irp))
            D=D/W_obs(:, :, Irp)
            N_resp_per_freq(Jfr)=N_resp_per_freq(Jfr)+N
            rms_per_freq(Jfr)=rms_per_freq(Jfr)+SUM(D**2)
        ENDDO
        rms=SUM(rms_per_freq)/SUM(N_resp_per_freq)
        rms=SQRT(rms)
        rms_per_freq=SQRT(rms_per_freq/N_resp_per_freq)
    ENDSUBROUTINE

    FUNCTION GET_FREQ_IND(freqs_un, f_obs) RESULT(Jfr)
        REAL(DP), INTENT(IN) :: freqs_un(:)
        REAL(DP), INTENT(IN) :: f_obs
        INTEGER :: Jfr
        INTEGER :: Ifr
        Jfr=-1
        DO Ifr=1, SIZE(freqs_un)
            IF (EQ_REALS(f_obs, freqs_un(Ifr))) THEN
                Jfr=Ifr
                RETURN
            ENDIF
        ENDDO
    ENDFUNCTION
    FUNCTION GET_SITE_IND(sites_un, st_obs) RESULT(Jst)
        INTEGER, INTENT(IN) :: sites_un(:)
        INTEGER, INTENT(IN) :: st_obs
        INTEGER :: Jst
        INTEGER :: Ist
        Jst=-1
        DO Ist=1, SIZE(sites_un)
            IF (st_obs==sites_un(Ist)) THEN
                Jst=Ist
                RETURN
            ENDIF
        ENDDO
    ENDFUNCTION

    SUBROUTINE CALC_RMS_PER_SITE(st_codes, vals_obs, w_obs, vals_mod, rms_per_site, st_codes_un)
        INTEGER, INTENT(IN)     :: st_codes(:)
        REAL(DP), INTENT(IN)     :: w_obs(:,:,:)
        COMPLEX(DP), INTENT(IN)  :: vals_obs(:,:,:)
        COMPLEX(DP), INTENT(IN)  :: vals_mod(:,:,:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: rms_per_site(:)
        INTEGER, ALLOCATABLE, INTENT(INOUT)  :: st_codes_un(:)
        REAL(DP), ALLOCATABLE     :: D(:, :)
        INTEGER :: Nrp
        INTEGER :: Irp,  N, Nst, Jst
        INTEGER , ALLOCATABLE :: N_resp_per_site(:)
        IF (ALLOCATED(st_codes_un)) DEALLOCATE(st_codes_un)
        Nrp=SIZE(st_codes)
        ALLOCATE(st_codes_un(Nrp))
        st_codes_un=SORT_UNIQ(st_codes, Nst) 
        ALLOCATE(rms_per_site(Nst))
        ALLOCATE(N_resp_per_site(Nst))
        N_resp_per_site=st_codes_un(1:Nst)
        DEALLOCATE(st_codes_un)
        ALLOCATE(st_codes_un(Nst))
        st_codes_un=N_resp_per_site
        IF (Rtp==Impedance_Tensor) THEN
            ALLOCATE(D(2,2))
            N=4
        ELSEIF (Rtp==Tipper) THEN
            ALLOCATE(D(1,2))
            N=2
        ENDIF
        N_resp_per_site=0
        rms_per_site=R_ZERO
        DO Irp=1, Nrp
            Jst=GET_SITE_IND(st_codes_un, st_codes(Irp))
            D=ABS(vals_obs(:,:, Irp)-vals_mod(:,:, Irp))
            D=D/W_obs(:, :, Irp)
            N_resp_per_site(Jst)=N_resp_per_site(Jst)+N
            rms_per_site(Jst)=rms_per_site(Jst)+SUM(D**2)
        ENDDO
        rms_per_site=SQRT(rms_per_site/N_resp_per_site)
    ENDSUBROUTINE
    
    SUBROUTINE CALC_RMS_PER_REP( vals_obs, w_obs, vals_mod, rms_per_rep)
        REAL(DP), INTENT(IN)     :: w_obs(:,:,:)
        COMPLEX(DP), INTENT(IN)  :: vals_obs(:,:,:)
        COMPLEX(DP), INTENT(IN)  :: vals_mod(:,:,:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: rms_per_rep(:)
        REAL(DP), ALLOCATABLE     :: D(:, :)
        INTEGER :: Nrp
        INTEGER :: Irp,  N
        Nrp=SIZE(w_obs, 3)
        IF (ALLOCATED(rms_per_rep)) DEALLOCATE(rms_per_rep)
        ALLOCATE(rms_per_rep(Nrp))
        IF (Rtp==Impedance_Tensor) THEN
            ALLOCATE(D(2,2))
            N=4
        ELSEIF (Rtp==Tipper) THEN
            ALLOCATE(D(1,2))
            N=2
        ENDIF
        DO Irp=1, Nrp
            D=ABS(vals_obs(:,:, Irp)-vals_mod(:,:, Irp))
            D=D/W_obs(:, :, Irp)
            rms_per_rep(Irp)=SQRT(SUM(D**2)/N)
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE PARSE_ARGS(fin_obs, fin_mod, fout, Rtp, print_resp)
        CHARACTER(len=:), ALLOCATABLE, INTENT(OUT) :: fin_obs, fin_mod
        CHARACTER(len=:), ALLOCATABLE, INTENT(OUT) :: fout
        INTEGER, INTENT(OUT) :: Rtp
        LOGICAL, INTENT(OUT) :: print_resp
        INTEGER :: I,  Narg
        CHARACTER(len=4096) :: arg
        Narg=COMMAND_ARGUMENT_COUNT()
        IF (Narg < 5 ) THEN
            CALL LOGGER('The correct input format is as follows:')
            CALL LOGGER('--input <file_observed> <file_modelled> ')
            CALL LOGGER('--output <file_output>')
            STOP 2
        ENDIF
        I=1
        Rtp=Impedance_Tensor
        print_resp=.FALSE.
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
                     ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: fin_obs)
                     fin_obs=TRIM(arg)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: fin_mod)
                     fin_mod=TRIM(arg)
                 CASE(flag_print_resp)
                     print_resp=.TRUE.
                 CASE DEFAULT
                     IF (arg(1:2)=="--") THEN
                            CALL GET_RESPONSE_KIND(TRIM(arg(3:)), Rtp )
                     ELSE
                         CALL LOGGER("The unknown flag: "//TRIM(arg)//" will be ignored")
                     ENDIF
             ENDSELECT
             I=I+1
         ENDDO
         IF (.NOT. ALLOCATED(fin_obs_nm)) THEN
             CALL LOGGER("Input file is unknown. Can't proceed further")
             STOP 2
         ENDIF
         IF (.NOT. ALLOCATED(fout)) THEN
             CALL LOGGER("Output file is unknown. Can't proceed further")
             STOP 2
         ENDIF
    ENDSUBROUTINE

ENDPROGRAM
