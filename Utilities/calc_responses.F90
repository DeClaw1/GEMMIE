PROGRAM PREPARE_RESPONSES
    USE ISO_FORTRAN_ENV
    USE IEEE_ARITHMETIC
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE ANGULAR_UTILITIES_MODULE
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
    USE LISTS_UTILITIES
    USE SPLINES_M
    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_add='--add'
    CHARACTER(len=*), PARAMETER :: flag_add_site='--add-site'
    CHARACTER(len=*), PARAMETER :: flag_add_site_coords='--add-sites-by-coordinates'
    CHARACTER(len=*), PARAMETER :: flag_extract_num='--extract-by-number'
    CHARACTER(len=*), PARAMETER :: flag_extract_coords='--extract-by-coordinates'
    CHARACTER(len=*), PARAMETER :: flag_remove_coords='--remove-by-coordinates'
    CHARACTER(len=*), PARAMETER :: flag_add_asc='--convert-from-asc'
    CHARACTER(len=*), PARAMETER :: flag_add_edi='--convert-from-edi'
    CHARACTER(len=*), PARAMETER :: flag_add_txt='--convert-from-txt'
    CHARACTER(len=*), PARAMETER :: flag_add_txt2='--convert-from-txt2'
    CHARACTER(len=*), PARAMETER :: flag_add_extr='--convert-from-extreme'
    CHARACTER(len=*), PARAMETER :: flag_add_tf_hdf5='--convert-from-TF-HDF5'
    CHARACTER(len=*), PARAMETER :: flag_resp_w='--weight'
    CHARACTER(len=*), PARAMETER :: flag_resp_nl='--noise'
    CHARACTER(len=*), PARAMETER :: flag_un_l='--uncertainty-level'
    CHARACTER(len=*), PARAMETER :: flag_x_bnd='--x-bnd'
    CHARACTER(len=*), PARAMETER :: flag_y_bnd='--y-bnd'

    CHARACTER(len=*), PARAMETER :: flag_input='--input'
    CHARACTER(len=*), PARAMETER :: flag_coords_file='--sites-locations'
    CHARACTER(len=*), PARAMETER :: flag_output='--output'
    CHARACTER(len=*), PARAMETER :: flag_proj='--proj'
    CHARACTER(len=*), PARAMETER :: flag_unit='--units'
    CHARACTER(len=*), PARAMETER :: flag_conj='--conjugate-input'
    CHARACTER(len=*), PARAMETER :: flag_neg='--change-impedance-sign'
    CHARACTER(len=*), PARAMETER :: flag_var='--variance-as-error'
    CHARACTER(len=*), PARAMETER :: flag_ign_rot='--ignore-rot'
    CHARACTER(len=*), PARAMETER :: flag_ign_err='--ignore-err-data'
    CHARACTER(len=*), PARAMETER :: flag_period_rng='--period-range'
    CHARACTER(len=*), PARAMETER :: flag_period_step='--period-step'
    CHARACTER(len=*), PARAMETER :: flag_err_max='--error-max'
    CHARACTER(len=*), PARAMETER :: flag_rot='--rotate-coordinates'
    CHARACTER(len=*), PARAMETER :: flag_shift='--shift-coordinates'
    CHARACTER(len=*), PARAMETER :: flag_freqs_out='--interpolate-along-freqs'
    CHARACTER(len=*), PARAMETER :: flag_extra='--extra-data'
    CHARACTER(len=*), PARAMETER :: flag_uncrt_remove='--max-uncrt'
    CHARACTER(len=*), PARAMETER :: flag_val_remove='--max-val'

    CHARACTER(len=*), PARAMETER :: units_si='SI'
    CHARACTER(len=*), PARAMETER :: units_field='field'
    REAL(DP), PARAMETER :: Field2SI=4.0_DP*PI*1e-4_DP


    CHARACTER(len=*), PARAMETER :: proj_tm='tm'
    CHARACTER(len=*), PARAMETER :: proj_lcc='lcc'

    CHARACTER(len=*), PARAMETER :: freq_nm='FREQ'
    CHARACTER(len=*), PARAMETER :: ROT_nm='ZROT'

    LOGICAL, PARAMETER :: REALATIVE_NOISE=.TRUE.
    LOGICAL, PARAMETER :: ABSOLUTE_NOISE=.NOT. REALATIVE_NOISE
    REAL(DP), PARAMETER :: default_noise=0.05_DP
    REAL(DP), PARAMETER :: DEFAULT_Z_UN=0.05_DP
    REAL(DP), PARAMETER :: DEFAULT_W_UN=0.025_DP

    INTERFACE ADD_GAUSSIAN_NOISE
         PROCEDURE ADD_GAUSSIAN_NOISE_COMPLEX_ARRAY
         PROCEDURE ADD_GAUSSIAN_NOISE_REAL_ARRAY
    ENDINTERFACE


    TYPE CONVERTATION_PARAMS_TYPE
        TYPE(PROJ_SUB) :: PROJ
        REAL(DP) :: sc=-R_ONE
        REAL(DP) :: weight=-R_ONE
        REAL(DP) :: un=-R_ONE
        REAL(DP) :: x_bnd(2) = [-HUGE(R_ONE), HUGE(R_ONE)]
        REAL(DP) :: y_bnd(2) = [-HUGE(R_ONE), HUGE(R_ONE)]
        LOGICAL :: conj=.FALSE.
        LOGICAL :: neg=.FALSE.
        LOGICAL :: var_as_err=.FALSE.
        LOGICAL :: ignore_rot=.FALSE.
        LOGICAL :: ignore_err_data=.FALSE.
        REAL(DP) :: freq_rng(2)=[-HUGE(R_ONE), HUGE(R_ONE)]
        INTEGER :: step_freq=1
        REAL(DP) :: error_max=HUGE(R_ONE)
        REAL(DP) :: coords_rot=R_ZERO
        REAL(DP) :: coords_shift(2)=R_ZERO
        REAL(DP), ALLOCATABLE :: freqs_out(:)
        REAL(DP), ALLOCATABLE :: extra(:)
        REAL(DP) :: max_err_th=1e100_DP
        REAL(DP) :: max_val_th=1e100_DP
    ENDTYPE
    

    CHARACTER(len = 4096), ALLOCATABLE:: fin_nm(:)
    CHARACTER(len = 4096), ALLOCATABLE:: fin_nm2(:,:)
    CHARACTER(len=:), ALLOCATABLE :: fout_nm
    REAL(DP), ALLOCATABLE :: coords(:,:)
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER::N ,   K_resp, N_site
    CHARACTER(len=128) ::arg, arg2
    REAL(DP) :: noise_level
    REAL(DP) :: B_coords(3)
    TYPE(CONVERTATION_PARAMS_TYPE) :: cnv_prms
    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INITILIZE_LOGGER("Responses calculator and converter ", .FALSE.)
    CALL LOGGER("Compatible with GEMMIE VERSION: "//GEMMIE_VERSION)

    N=COMMAND_ARGUMENT_COUNT()
    IF (N==0) THEN
        CALL LOGGER("Command is missing")
        CALL LOGGER("Supported commands are: "&
            //flag_add_site_coords//' '&
            //flag_extract_num//' '&
            //flag_extract_coords//' '&
            //flag_remove_coords//' '&
            //flag_add_edi)
        CALL FINALIZE_GEMMIE()
        STOP
    ENDIF

    CALL GET_COMMAND_ARGUMENT(1, arg)
    CALL INIT_WORK_WITH_HDF5()
    SELECTCASE (TRIM(arg))
        CASE (flag_add)
            ALLOCATE(fin_nm(2))
            CALL PARSE_ARGS_FOR_ADD(1, fin_nm, K_resp, &
                fout_nm, noise_level, B_coords)
            CALL ADD_RESPONSES_TO_FILE(fin_nm, fout_nm, K_resp, noise_level, B_coords)
        CASE (flag_add_site)
            CALL GET_COMMAND_ARGUMENT(2, arg2)
            READ(arg2, *) N_site
            ALLOCATE(fin_nm(2))
            CALL PARSE_ARGS_FOR_ADD(2, fin_nm, K_resp, &
                fout_nm, noise_level, B_coords)
            CALL ADD_RESPONSES_TO_FILE(fin_nm, fout_nm, K_resp, noise_level, B_coords, N_site)
        CASE (flag_add_site_coords)
            CALL PARSE_ARGS_FOR_ADD_BY_COORDS(2, K_resp,  fin_nm2, coords, &
                fout_nm,   noise_level)
            CALL ADD_RESPONSES_TO_FILE_FOR_COORDS(fin_nm2, fout_nm, K_resp, noise_level,coords)
        CASE (flag_extract_num)
            ALLOCATE(CHARACTER(len=1024)::fout_nm)
            CALL PARSE_ARGS_FOR_EXTRACT(1, fin_nm, fout_nm)
            CALL EXTRACT_STATIONS_BY_NUM(fin_nm(1), fin_nm(2), fout_nm)
        CASE (flag_extract_coords)
            ALLOCATE(CHARACTER(len=1024)::fout_nm)
            CALL PARSE_ARGS_FOR_EXTRACT(1, fin_nm, fout_nm)
            CALL EXTRACT_STATIONS_BY_FILE(fin_nm(1), fin_nm(2), fout_nm)
        CASE (flag_remove_coords)
            ALLOCATE(CHARACTER(len=1024)::fout_nm)
            CALL PARSE_ARGS_FOR_EXTRACT(1, fin_nm, fout_nm)
            CALL REMOVE_STATIONS_BY_FILE(fin_nm(1), fin_nm(2), fout_nm)
        CASE (flag_add_asc)
            ALLOCATE(CHARACTER(len=1024)::fout_nm)
            CALL PARSE_ARGS_FOR_EXTRACT(1, fin_nm, fout_nm)
            CALL ADD_RESPONSES_FROM_ASC_FILE(fin_nm, fout_nm, 1, -R_ONE)
        CASE (flag_add_txt)
            ALLOCATE(CHARACTER(len=1024)::fout_nm)
            CALL PARSE_ARGS_FOR_EXTRACT(1, fin_nm, fout_nm)
            CALL ADD_RESPONSES_FROM_TXT_FILE(fin_nm, fout_nm, 1)
        CASE (flag_add_tf_hdf5)
            ALLOCATE(CHARACTER(len=1024)::fout_nm)
            CALL PARSE_ARGS_FOR_CNV(1, K_resp, fin_nm, fout_nm, cnv_prms)
            CALL ADD_IMPEDANCES_FROM_HDF5_FILE(fin_nm(1), fout_nm, cnv_prms)
        CASE (flag_add_txt2)
            ALLOCATE(CHARACTER(len=1024)::fout_nm)
            CALL PARSE_ARGS_FOR_CNV(1, K_resp, fin_nm, fout_nm, cnv_prms)
            IF (K_resp==Tipper) THEN
                CALL ADD_TIPPERS_FROM_TXT_FILE(fin_nm, fout_nm,  cnv_prms)
            ELSE
                cnv_prms%extra(1)=90.0_DP-cnv_prms%extra(1)
                cnv_prms%extra(1:2)=DEG2RAD(cnv_prms%extra(1:2))
                CALL ADD_RESPONSES_FROM_TXT_FILE(fin_nm, fout_nm, 1, cnv_prms)
            ENDIF
        CASE (flag_add_edi)
            CALL PARSE_ARGS_FOR_CNV(1, K_resp, fin_nm, fout_nm, cnv_prms)
            CALL ADD_RESPONSES_FROM_EDI_FILE(fin_nm, fout_nm, K_resp, cnv_prms)
        CASE (flag_add_extr)
            ALLOCATE(CHARACTER(len=1024)::fout_nm)
            CALL PARSE_ARGS_FOR_CNV(1, K_resp, fin_nm, fout_nm, cnv_prms)
            CALL ADD_RESPONSES_4_FROM_EXTREMEMT_FILE(fin_nm, fout_nm, 1, cnv_prms)
        CASE DEFAULT
            CALL LOGGER("Unsupported command: "//TRIM(arg))
            CALL LOGGER("Supported commands are: "&
                //flag_add_site_coords//' '&
                //flag_extract_num//' '&
                //flag_extract_coords//' '&
                //flag_add_edi)
        ENDSELECT

    CALL FINALIZE_WORK_WITH_HDF5()
    CALL LOGGER("MAALI")

    CONTAINS 

        SUBROUTINE PARSE_ARGS_FOR_ADD(Nshift, fname, Rtp, fout, nl, B_coords)
            INTEGER, INTENT(IN) :: Nshift
            CHARACTER(len=*), INTENT(INOUT) :: fname(2)
            INTEGER, INTENT(OUT) :: Rtp
            CHARACTER(len=:), ALLOCATABLE, INTENT(INOUT) :: fout
            REAL(DP), INTENT(OUT) ::nl
            REAL(DP), INTENT(OUT) :: B_coords(3)
            CHARACTER(len=128) ::str
            CHARACTER(len=1024) ::tmp
            INTEGER :: M, L
            CALL GET_COMMAND_ARGUMENT(Nshift+1, fname(1))
            CALL GET_COMMAND_ARGUMENT(Nshift+2, fname(2))

            CALL GET_COMMAND_ARGUMENT(Nshift+3, str)
            READ(str, *) Rtp
            IF (IS_INTERSITE(Rtp)) THEN
                L=4
                CALL GET_COMMAND_ARGUMENT(Nshift+4, str)
                IF (TRIM(str)=="--base-site-coordinates") THEN
                    CALL GET_COMMAND_ARGUMENT(Nshift+5, str)
                    READ(str, *) B_coords(1)
                    CALL GET_COMMAND_ARGUMENT(Nshift+6, str)
                    READ(str, *) B_coords(2)
                    CALL GET_COMMAND_ARGUMENT(Nshift+7, str)
                    READ(str, *) B_coords(3)
                ELSE
                    CALL FINALIZE_GEMMIE()
                    STOP 34
                ENDIF
            ELSE
                L=0
            ENDIF

            CALL GET_COMMAND_ARGUMENT(Nshift+4+L, tmp)
            ALLOCATE(CHARACTER(len=LEN_TRIM(tmp)):: fout)
            fout=TRIM(tmp)

            M=COMMAND_ARGUMENT_COUNT()
            IF (M>Nshift+4+L) THEN
                CALL GET_COMMAND_ARGUMENT(Nshift+5+L, str)
                READ(str, *) nl
            ELSE 
                nl=-R_ONE
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE PARSE_ARGS_FOR_EXTRACT(Nshift, fname, fout)
            INTEGER, INTENT(IN) :: Nshift
            CHARACTER(len=*), ALLOCATABLE, INTENT(INOUT) :: fname(:)
            CHARACTER(len=*), INTENT(INOUT) :: fout
            INTEGER :: Narg, I
            Narg=COMMAND_ARGUMENT_COUNT()
            ALLOCATE(fname(Narg-Nshift-1))
            DO I=1, Narg-Nshift-1
                CALL GET_COMMAND_ARGUMENT(Nshift+I, fname(I))
            ENDDO
            CALL GET_COMMAND_ARGUMENT(Narg, fout)
        ENDSUBROUTINE

        SUBROUTINE ADD_RESPONSES_TO_FILE(fields_nm, fout_name, Rtp, nl, B_coords, M_site)
            CHARACTER(len=*), INTENT(IN) :: fields_nm(2), fout_name
            INTEGER, INTENT(IN) :: Rtp
            REAL(DP), INTENT(IN) ::nl
            REAL(DP), INTENT(IN) :: B_coords(3)
            INTEGER, INTENT(IN), OPTIONAL :: M_site
            CHARACTER(len=256) ::resp_name
            INTEGER(HID_T) :: file_id
            REAL(DP), ALLOCATABLE :: X(:), Y(:), Z(:)
            COMPLEX(DP), ALLOCATABLE :: Et_1(:,:), Ht_1(:,:)
            COMPLEX(DP), ALLOCATABLE :: Et_2(:,:), Ht_2(:,:)
            COMPLEX(DP) :: Eb(3,2), Hb(3,2)
            COMPLEX(DP) :: EE(3,2), HH(3,2)
            REAL(DP) :: freq(2), w,  mf2
            REAL(DP) :: r_tmp(2,2)
            TYPE (STATION_TYPE), ALLOCATABLE :: Stations(:)
            INTEGER::  L
            INTEGER, ALLOCATABLE :: L_dims(:)
            INTEGER :: I, Ib



            CALL GET_RESPONSE_NAME(Rtp, resp_name)
            CALL LOGGER(TRIM(resp_name)//" will be added to "//TRIM(fout_name))
            CALL OPEN_FILE_RD(TRIM(fields_nm(1)), file_id)
            CALL GET_DIMENSIONS(file_id, 'X', L_dims)
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'Frequency', freq(1))
            L=L_dims(1)
            ALLOCATE(X(L), Y(L), Z(L))

            CALL READ_ARRAY(file_id, 'X', X)
            CALL READ_ARRAY(file_id, 'Y', Y)
            CALL READ_ARRAY(file_id, 'Z', Z)

            ALLOCATE(Et_1(3, L), Ht_1(3,L))
            CALL LOAD_TOTAL_FIELD(file_id, 'E', Et_1)
            CALL LOAD_TOTAL_FIELD(file_id, 'H', Ht_1)
            CALL FINALIZE_WORK_WITH_FILE(file_id)


            CALL OPEN_FILE_RD(TRIM(fields_nm(2)), file_id)
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'Frequency', freq(2))
            ALLOCATE(Et_2(3, L), Ht_2(3,L))
            CALL LOAD_TOTAL_FIELD(file_id, 'E', Et_2)
            CALL LOAD_TOTAL_FIELD(file_id, 'H', Ht_2)
            CALL FINALIZE_WORK_WITH_FILE(file_id)
            IF (.NOT. EQ_REALS(freq(1), freq(2))) THEN
                CALL PRINTF_ERR("Different frequencies in the data files: ", freq)
                CALL FINALIZE_WORK_WITH_HDF5()
                CALL LOGGER("MAALI")
                CALL FINALIZE_GEMMIE()
                STOP
            ELSE
                CALL PRINTF_LOG("Frequency: ", freq(1))
            ENDIF
            w=R_TWO*PI*freq(1)

            IF (PRESENT(M_site)) THEN
                ALLOCATE(Stations(M_site:M_site))
            ELSE 
                ALLOCATE(Stations(L))
            ENDIF
            CALL OPEN_OR_CREATE_FILE_RW(TRIM(fout_name), file_id)
            mf2=R_ZERO
            IF (IS_INTERSITE(Rtp)) THEN
                Ib=GET_INDEX_BY_COORDS(X,Y,Z, B_coords)
                Eb(:,1)=Et_1(:,Ib)
                Eb(:,2)=Et_2(:,Ib)
                Hb(:,1)=Ht_1(:,Ib)
                Hb(:,2)=Ht_2(:,Ib)
            ELSE
                Ib=INSITE_RESP
            ENDIF

            DO I=LBOUND(Stations,1), UBOUND(Stations,1)
                Stations(I)%N=I
                Stations(I)%coords=[X(I), Y(I), Z(I)]
                ALLOCATE(Stations(I)%obs_data(1))
                Stations(I)%obs_data(1)%freq=freq(1) 
                Stations(I)%obs_data(1)%resp_kind=Rtp
                Stations(I)%obs_data(1)%I_base=Ib
                CALL ALLOCATE_OBSERVED_RESPONSE(Stations(I)%obs_data(1))

                EE(:,1)=Et_1(:,I)
                EE(:,2)=Et_2(:,I)
                HH(:,1)=Ht_1(:,I)
                HH(:,2)=Ht_2(:,I)

                IF (Ib==INSITE_RESP) THEN
                    CALL CALCULATE_RESPONSE_AND_DERIVATIVES(EE, HH, Stations(I)%obs_data(1), w)
                ELSE
                    CALL CALCULATE_RESPONSE_AND_DERIVATIVES(EE, HH, Eb, Hb, Stations(I)%obs_data(1))
                ENDIF

                SELECTCASE(Rtp)
                    CASE(Impedance_Tensor, C_response, Intersite_Impedance_Tensor)
                        CALL ADD_GAUSSIAN_NOISE(Stations(I)%obs_data(1)%val, nl, &
                            REALATIVE_NOISE, Stations(I)%obs_data(1)%W)
                    CASE(Horizontal_Electric_Tensor, Horizontal_Magnetic_Tensor, Tipper)
                        CALL ADD_GAUSSIAN_NOISE(Stations(I)%obs_data(1)%val, nl, &
                            ABSOLUTE_NOISE, Stations(I)%obs_data(1)%W)
                    CASE(Apparent_Resistivity)
                        r_tmp=REAL(Stations(I)%obs_data(1)%val, DP)
                        CALL ADD_GAUSSIAN_NOISE(r_tmp, nl, &
                            REALATIVE_NOISE, Stations(I)%obs_data(1)%W)
                        Stations(I)%obs_data(1)%val=r_tmp
                    CASE(Impedance_Phase)
                        CALL SET_UNCRT_FOR_PHASE(EE, HH, w, &
                            Stations(I)%obs_data(1), nl)
                    CASE DEFAULT
                        CALL PRINTF_ERR("UNSUPPORTED RESPONSE", Rtp)
                        CALL FINALIZE_WORK_WITH_FILE(file_id)
                        RETURN
                ENDSELECT

                CALL ADD_STATION_DATA(Stations(I), file_id)
            ENDDO

            CALL FINALIZE_WORK_WITH_FILE(file_id)
        ENDSUBROUTINE

        SUBROUTINE GET_TOTAL_FILEDS_FOR_ALL_SITES(fields_nm, X, Y, Z,  Et_1, Ht_1, Et_2, Ht_2, freq )
            CHARACTER(len=*), INTENT(IN) :: fields_nm(2)
            REAL(DP), ALLOCATABLE, INTENT(OUT) :: X(:), Y(:), Z(:)
            COMPLEX(DP), ALLOCATABLE, INTENT(OUT) :: Et_1(:,:), Ht_1(:,:)
            COMPLEX(DP), ALLOCATABLE, INTENT(OUT) :: Et_2(:,:), Ht_2(:,:)
            REAL(DP), INTENT(OUT) :: freq
            INTEGER(HID_T) :: file_id
            REAL(DP) :: freqs(2)
            INTEGER::  L
            INTEGER, ALLOCATABLE :: L_dims(:)

            PRINT*, TRIM(fields_nm(1)), " ",  TRIM(fields_nm(2))
            CALL OPEN_FILE_RD(TRIM(fields_nm(1)), file_id)
            CALL GET_DIMENSIONS(file_id, 'X', L_dims)
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'Frequency', freqs(1))
            L=L_dims(1)
            ALLOCATE(X(L), Y(L), Z(L))

            CALL READ_ARRAY(file_id, 'X', X)
            CALL READ_ARRAY(file_id, 'Y', Y)
            CALL READ_ARRAY(file_id, 'Z', Z)

            ALLOCATE(Et_1(3, L), Ht_1(3,L))
            CALL LOAD_TOTAL_FIELD(file_id, 'E', Et_1)
            CALL LOAD_TOTAL_FIELD(file_id, 'H', Ht_1)
            CALL FINALIZE_WORK_WITH_FILE(file_id)


            CALL OPEN_FILE_RD(TRIM(fields_nm(2)), file_id)
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'Frequency', freqs(2))
            ALLOCATE(Et_2(3, L), Ht_2(3,L))
            CALL LOAD_TOTAL_FIELD(file_id, 'E', Et_2)
            CALL LOAD_TOTAL_FIELD(file_id, 'H', Ht_2)
            CALL FINALIZE_WORK_WITH_FILE(file_id)
            IF (.NOT. EQ_REALS(freqs(1), freqs(2))) THEN
                CALL PRINTF_ERR("Different frequencies in the data files: ", freqs)
                CALL FINALIZE_WORK_WITH_HDF5()
                CALL LOGGER("MAALI")
                CALL FINALIZE_GEMMIE()
                STOP
            ELSE
                freq=freqs(1)
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE ADD_RESPONSES_TO_FILE_FOR_COORDS(fields_nm, fout_name, Rtp, nl, coords, B_coords)
            CHARACTER(len=*), INTENT(IN) :: fields_nm(:,:), fout_name
            INTEGER, INTENT(IN) :: Rtp
            REAL(DP), INTENT(IN) ::nl
            REAL(DP), INTENT(IN)  :: coords(:,:)
            REAL(DP), INTENT(IN), OPTIONAL ::B_coords(3)
            CHARACTER(len=256) ::resp_name
            INTEGER(HID_T) :: file_id
            REAL(DP), ALLOCATABLE :: X(:), Y(:), Z(:)
            COMPLEX(DP), ALLOCATABLE :: Et_1(:,:), Ht_1(:,:)
            COMPLEX(DP), ALLOCATABLE :: Et_2(:,:), Ht_2(:,:)
            COMPLEX(DP) :: Eb(3,2), Hb(3,2)
            COMPLEX(DP) :: EE(3,2), HH(3,2)
            REAL(DP) :: freq, w
            REAL(DP) ::  coords0(3)
            TYPE (STATION_TYPE)  :: Station
            INTEGER::   Ns
            INTEGER :: I, Ib, Ist, I_fin


            CALL OPEN_OR_CREATE_FILE_RW(TRIM(fout_name), file_id)
            CALL GET_RESPONSE_NAME(Rtp, resp_name)
            CALL LOGGER(TRIM(resp_name)//" will be added to "//TRIM(fout_name))
            
            Ns=SIZE(coords,2)
            ALLOCATE(Station%obs_data(1))

            DO I_fin=1, SIZE(fields_nm,2)
                CALL GET_TOTAL_FILEDS_FOR_ALL_SITES(fields_nm(:, I_fin), &
                    X, Y, Z,  Et_1, Ht_1, Et_2, Ht_2, freq )

                CALL PRINTF_LOG("Frequency: ", freq)
                w=R_TWO*PI*freq


                IF (IS_INTERSITE(Rtp)) THEN
                    Ib=GET_INDEX_BY_COORDS(X,Y,Z, B_coords)
                    Eb(:,1)=Et_1(:,Ib)
                    Eb(:,2)=Et_2(:,Ib)
                    Hb(:,1)=Ht_1(:,Ib)
                    Hb(:,2)=Ht_2(:,Ib)
                ELSE
                    Ib=INSITE_RESP
                ENDIF

                IF (SIZE(coords, 2)==0) Ns=SIZE(X)

                DO I=1, Ns
                    IF (SIZE(coords,2)>0) THEN
                        coords0=coords(:,I)
                        Ist=GET_INDEX_BY_COORDS(X,Y,Z, coords0)
                        IF (Ist < 0) CYCLE
                    ELSE
                        coords0(1)=X(I)
                        coords0(2)=Y(I)
                        coords0(3)=Z(I)
                        Ist=I
                    ENDIF

                    Station%N=I
                    Station%coords=coords0
                    Station%obs_data(1)%freq=freq 
                    Station%obs_data(1)%resp_kind=Rtp
                    Station%obs_data(1)%I_base=Ib
                    CALL ALLOCATE_OBSERVED_RESPONSE(Station%obs_data(1))

                    EE(:,1)=Et_1(:,Ist)
                    EE(:,2)=Et_2(:,Ist)
                    HH(:,1)=Ht_1(:,Ist)
                    HH(:,2)=Ht_2(:,Ist)

                    IF (Ib==INSITE_RESP) THEN
                        CALL CALCULATE_RESPONSE_AND_DERIVATIVES(EE, HH, Station%obs_data(1), w)
                    ELSE
                        CALL CALCULATE_RESPONSE_AND_DERIVATIVES(EE, HH, Eb, Hb, Station%obs_data(1))
                    ENDIF
                    CALL ADD_NOISE_TO_OBS_DATA(Rtp, nl, Station%obs_data(1), EE, HH, w)
                    CALL ADD_STATION_DATA(Station, file_id)
                ENDDO
            ENDDO
            CALL FINALIZE_WORK_WITH_FILE(file_id)
        ENDSUBROUTINE

        SUBROUTINE LOAD_COORDS(coords_file, coords)
            CHARACTER(len=*), INTENT(IN) :: coords_file
            REAL(DP), ALLOCATABLE, INTENT(OUT) :: coords(:,:)
            INTEGER :: U, stat
            TYPE(VALS_LIST_REAL1D) :: coords_list
            REAL(DP) :: coords0(3)
            IF (coords_file=="") THEN
                ALLOCATE(coords(3,0))
                RETURN
            ENDIF
            U=OPEN_FOR_READ(TRIM(coords_file))
            DO
                READ(U,FMT=*, IOSTAT=stat) coords0
               IF (stat==iostat_end) EXIT
                CALL ADD_TO_LIST(coords_list, coords0)
            ENDDO
            CLOSE(U)
            CALL LIST_TO_ARRAY(coords_list, 1, coords)
        ENDSUBROUTINE

        SUBROUTINE ADD_NOISE_TO_OBS_DATA(Rtp, nl, obs_data, EE, HH, w)
            INTEGER, INTENT(IN) :: Rtp
            TYPE(OBSERVED_RESPONSES), INTENT(INOUT) :: obs_data
            REAL(DP), INTENT(IN) :: nl
            COMPLEX(DP), INTENT(IN) :: EE(3,2), HH(3,2)
            REAL(DP), INTENT(IN) ::w
            REAL(DP) :: r_tmp(2,2)
                SELECTCASE(Rtp)
                    CASE(Impedance_Tensor, C_response, Intersite_Impedance_Tensor)
                        CALL ADD_GAUSSIAN_NOISE(obs_data%val, nl, &
                            REALATIVE_NOISE, obs_data%W)
                    CASE(Horizontal_Electric_Tensor, Horizontal_Magnetic_Tensor, Tipper)
                        CALL ADD_GAUSSIAN_NOISE(obs_data%val, nl, &
                            ABSOLUTE_NOISE, obs_data%W)
                    CASE(Apparent_Resistivity)
                        r_tmp=REAL(obs_data%val, DP)
                        CALL ADD_GAUSSIAN_NOISE(r_tmp, nl, &
                            REALATIVE_NOISE, obs_data%W)
                        obs_data%val=r_tmp
                    CASE(Impedance_Phase)
                        CALL SET_UNCRT_FOR_PHASE(EE, HH, w, &
                            obs_data, nl)
                    CASE DEFAULT
                        CALL PRINTF_ERR("UNSUPPORTED RESPONSE", Rtp)
                ENDSELECT
        ENDSUBROUTINE


        SUBROUTINE ADD_RESPONSES_FROM_ASC_FILE(fin_name, fout_name, Rtp, nl)
            CHARACTER(len=*), INTENT(IN) :: fin_name(:), fout_name
            INTEGER, INTENT(IN) :: Rtp
            REAL(DP), INTENT(IN) ::nl
            CHARACTER(len=256) ::resp_name
            INTEGER(HID_T) :: file_id
            REAL(DP) :: X, Y, Z
            REAL(DP) :: freq
            REAL(DP) :: inp_data(9)
            COMPLEX(DP) :: ZZ(4)
            TYPE (STATION_TYPE) :: Station
            INTEGER :: I, Ib, U, stat
            CHARACTER(len=1) :: C1(3)
            CHARACTER(len=10):: C2
            CHARACTER(len=3) :: C3
            CHARACTER(len=8) :: C4
            CHARACTER(len=9) :: C5
            Ib=INSITE_RESP
            CALL GET_RESPONSE_NAME(Rtp, resp_name)
            CALL OPEN_OR_CREATE_FILE_RW(TRIM(fout_name), file_id)
            DO I=1, SIZE(fin_name)
                CALL LOGGER(TRIM(resp_name)//" from "//TRIM(fin_name(I))//" will be added to "//TRIM(fout_name))
                U=OPEN_FOR_READ(fin_name(I))
                Z=R_ZERO
                READ(U,*) C1(1), C2, C3, C4, X, C1(2), C5, Y
                READ(U,*) C1(1)
                Station%N=I
                Station%coords=[X, Y, Z]
                Station%st_name=C3
                DO
                    READ(U,FMT=*, IOSTAT=stat) inp_data
                    IF (inp_data(1) <0) EXIT
                    freq=R_ONE/inp_data(1)
                    ZZ=CMPLX(inp_data(2::2), inp_data(3::2), DP)
                    ZZ=-CONJG(ZZ)
                    ALLOCATE(Station%obs_data(1))
                    Station%obs_data(1)%freq=freq 
                    Station%obs_data(1)%resp_kind=Rtp
                    Station%obs_data(1)%I_base=Ib
                    CALL ALLOCATE_OBSERVED_RESPONSE(Station%obs_data(1))

                    Station%obs_data(1)%val(1,1)=ZZ(4)
                    Station%obs_data(1)%val(1,2)=ZZ(3)
                    Station%obs_data(1)%val(2,1)=ZZ(2)
                    Station%obs_data(1)%val(2,2)=ZZ(1)

                    CALL ADD_GAUSSIAN_NOISE(Station%obs_data(1)%val, nl, &
                        REALATIVE_NOISE, Station%obs_data(1)%W)

                    CALL ADD_STATION_DATA(Station, file_id)
                    DEALLOCATE(Station%obs_data)
                    inp_data=-R_ONE
                    IF (stat==IOSTAT_END) EXIT
                ENDDO
                CLOSE(U)
            ENDDO

            CALL FINALIZE_WORK_WITH_FILE(file_id)
        ENDSUBROUTINE
        
        SUBROUTINE ADD_RESPONSES_FROM_TXT_FILE(fin_name, fout_name, Rtp, prms)
            CHARACTER(len=*), INTENT(IN) :: fin_name(:), fout_name
            INTEGER, INTENT(IN) :: Rtp
            TYPE(CONVERTATION_PARAMS_TYPE), INTENT(IN), OPTIONAL :: prms
            CHARACTER(len=256) ::resp_name
            INTEGER(HID_T) :: file_id
            REAL(DP) :: X, Y, Z, angle, err_lv
            REAL(DP) :: freq
            REAL(DP) :: Z_data(12), Wth(2,2), WW(4)
            COMPLEX(DP) :: ZZ(4)
            TYPE (STATION_TYPE) :: Station
            INTEGER :: I, Ib, U, stat, Jfreq

            REAL(DP) :: X_mm(2), Y_mm(2), F_mm(2)
            
            CHARACTER(len=1024) :: str
            Ib=INSITE_RESP
            CALL GET_RESPONSE_NAME(Rtp, resp_name)
            IF (PRESENT(prms)) THEN
                CALL PREPARE_OUTPUT_HDF_FILE( fout_name,  prms, file_id)
                ALLOCATE(CHARACTER(len=LEN_TRIM(prms%PROJ%proj_cmd))::Station%proj_cmd)
                Station%proj_cmd=prms%PROJ%proj_cmd
                CALL GET_STATION_NAME_BY_FILE_NAME(fin_name(1), Station%st_name)
            ELSE
                CALL CREATE_EMPTY_FILE(TRIM(fout_name))
                CALL OPEN_OR_CREATE_FILE_RW(TRIM(fout_name), file_id)
            ENDIF
            
            CALL LOGGER(TRIM(resp_name)//" from "//TRIM(fin_name(1))//" will be added to "//TRIM(fout_name))
            U=OPEN_FOR_READ(fin_name(1))
            Z=R_ZERO
            I=0
            Station%N=1 
            X_mm(1)=HUGE(R_ONE)
            Y_mm(1)=HUGE(R_ONE)
            F_mm(1)=HUGE(R_ONE)
            
            X_mm(2)=-HUGE(R_ONE)
            Y_mm(2)=-HUGE(R_ONE)
            F_mm(2)=-HUGE(R_ONE)
            angle=R_ZERO
            err_lv=HUGE(R_ONE)
            IF (PRESENT(prms)) THEN
                CALL prms%PROJ%SPH_TO_CART(prms%extra(1), prms%extra(2), X, Y, prms%PROJ%add_data)
                angle=RAD2DEG(prms%PROJ%GET_ANGLE_SPH(prms%extra(1), prms%extra(2), prms%PROJ%add_data))
                IF (SIZE(prms%extra)>2) THEN
                    angle=angle+prms%extra(3)
                ENDIF
                err_lv=prms%error_max
            ENDIF
            ALLOCATE(Station%obs_data(1))
            Station%obs_data(1)%resp_kind=Rtp
            Station%obs_data(1)%I_base=Ib
            Station%obs_data(1)%angle=angle
            CALL ALLOCATE_OBSERVED_RESPONSE(Station%obs_data(1))
            DO
                READ(U,FMT='(A)', IOSTAT=stat) str
                IF (str=='') EXIT
                IF (str(1:1)=='#') CYCLE
                IF ( .NOT. PRESENT(prms)) THEN
                    READ(str, FMT=*)  X, Y, freq,  Z_data
                    ZZ=CMPLX(Z_data(1::3), Z_data(2::3), DP)
                    ZZ=CONJG(ZZ)
                    freq=R_ONE/freq
                    WW=Z_data(3::3)
                ELSE
                    READ(str, FMT=*)  freq,  Z_data
                    freq=R_ONE/freq
                    IF (ALLOCATED(prms%freqs_out)) THEN
                        Jfreq=FREQ_IN_ARRAY(freq, prms%freqs_out)
                        IF (Jfreq<0) THEN
                            CYCLE
                        ELSE
                            freq=prms%freqs_out(Jfreq)
                        ENDIF
                    ENDIF
                    ZZ=CMPLX(Z_data(1::3), Z_data(2::3), DP)
                    WW=Z_data(3::3)

                    ZZ=ZZ*prms%sc
                    IF (prms%conj) ZZ=CONJG(ZZ)
                    IF (prms%neg) ZZ=-ZZ
                    IF (freq < prms%freq_rng(1)) CYCLE 
                    IF (freq > prms%freq_rng(2)) CYCLE
                    IF (prms%var_as_err) THEN
                        WW=WW*prms%sc
                    ELSE
                        WW=SQRT(WW)*prms%sc
                    ENDIF
                ENDIF

                Station%obs_data(1)%freq=freq 

                Station%obs_data(1)%val(1,1)=ZZ(1)
                Station%obs_data(1)%val(1,2)=ZZ(2)
                Station%obs_data(1)%val(2,1)=ZZ(3)
                Station%obs_data(1)%val(2,2)=ZZ(4)
                
                Station%obs_data(1)%W(1, 1)=WW(1)
                Station%obs_data(1)%W(1, 2)=WW(2)
                Station%obs_data(1)%W(2, 1)=WW(3)
                Station%obs_data(1)%W(2, 2)=WW(4)


                CALL SET_UNCRT_FOR_Z_OBS(Station%obs_data(1)%val,&
                    0.05_DP, Station%obs_data(1)%W)
                
                CALL SET_UNCRT_FOR_Z_OBS(Station%obs_data(1)%val, err_lv, &
                    Wth)

                IF (ANY(Wth < Station%obs_data(1)%W)) CYCLE

                Station%coords(1)=X
                Station%coords(2)=Y
                Station%coords(3)=Z

                X_mm(1)=MIN(X, X_mm(1))
                Y_mm(1)=MIN(Y, Y_mm(1))
                F_mm(1)=MIN(freq, F_mm(1))
                
                X_mm(2)=MAX(X, X_mm(2))
                Y_mm(2)=MAX(Y, Y_mm(2))
                F_mm(2)=MAX(freq, F_mm(2))

                CALL ADD_STATION_DATA(Station, file_id)
                str=''
                IF (stat==IOSTAT_END) EXIT
            ENDDO
            CLOSE(U)
            CALL PRINTF_LOG('X range: ', X_mm)
            CALL PRINTF_LOG('Y range: ', Y_mm)
            CALL PRINTF_LOG('Frequency range: ', F_mm)
            CALL FINALIZE_WORK_WITH_FILE(file_id)
        ENDSUBROUTINE
        
        SUBROUTINE ADD_IMPEDANCES_FROM_HDF5_FILE(fin_name, fout_name, prms)
            CHARACTER(len=*), INTENT(IN) :: fin_name, fout_name
            TYPE(CONVERTATION_PARAMS_TYPE), INTENT(IN) :: prms
            CHARACTER(len=256) ::resp_name
            INTEGER(HID_T) :: file_id, file_id_in
            REAL(DP) :: X, Y, Z, angle, err_lv
            REAL(DP) :: freq
            COMPLEX(DP) :: ZZ(2, 2)
            TYPE (STATION_TYPE) :: Station
            INTEGER :: I, Ib, Jfreq
            INTEGER, ALLOCATABLE :: Ndims(:)
            COMPLEX(DP), ALLOCATABLE :: Z_in(:, :, :, :)
            REAL(DP), ALLOCATABLE :: freqs(:), X0(:), Y0(:)

            REAL(DP) :: X_mm(2), Y_mm(2), F_mm(2)

            Ib=INSITE_RESP
            CALL GET_RESPONSE_NAME(Impedance_Tensor, resp_name)
            CALL OPEN_OR_CREATE_FILE_RW(TRIM(fout_name), file_id)

            CALL LOGGER(TRIM(resp_name)//" from "//TRIM(fin_name)&
                //" will be added to "//TRIM(fout_name))
            CALL OPEN_FILE_RD(TRIM(fin_name), file_id_in)
            CALL GET_DIMENSIONS(file_id_in, "Re_Z", Ndims)
            ALLOCATE(Z_in(Ndims(1), Ndims(2), Ndims(3), Ndims(4)))
            CALL READ_ARRAY(file_id_in, "Z", Z_in)
            ALLOCATE(freqs(Ndims(3)))
            CALL READ_ARRAY(file_id_in, "Frequency", freqs)
            ALLOCATE(X0(Ndims(4)), Y0(Ndims(4)))
            CALL READ_ARRAY(file_id_in, "X", X0)
            CALL READ_ARRAY(file_id_in, "Y", Y0)
            CALL FINALIZE_WORK_WITH_FILE(file_id_in)
            Z=R_ZERO
            I=0
            Station%N=1 
            X_mm(1)=HUGE(R_ONE)
            Y_mm(1)=HUGE(R_ONE)
            F_mm(1)=HUGE(R_ONE)

            X_mm(2)=-HUGE(R_ONE)
            Y_mm(2)=-HUGE(R_ONE)
            F_mm(2)=-HUGE(R_ONE)
            angle=R_ZERO
            err_lv=HUGE(R_ONE)
            ALLOCATE(Station%obs_data(1))
            Station%obs_data(1)%resp_kind=Impedance_Tensor
            Station%obs_data(1)%I_base=Ib
            Station%obs_data(1)%angle=angle
            CALL ALLOCATE_OBSERVED_RESPONSE(Station%obs_data(1))
            DO I=1, Ndims(4)
                X=X0(I)
                Y=Y0(I)
                Z=R_ZERO
                DO Jfreq=1, Ndims(3)
                    IF (freqs(Jfreq) < prms%freq_rng(1)) CYCLE 
                    IF (freqs(Jfreq) > prms%freq_rng(2)) CYCLE
                    ZZ=Z_in(:, :, Jfreq, I) 

                    Station%obs_data(1)%freq=freqs(Jfreq) 

                    Station%obs_data(1)%val=ZZ

                    Station%obs_data(1)%W=R_ZERO


                    CALL SET_UNCRT_FOR_Z_OBS(Station%obs_data(1)%val,&
                        0.05_DP, Station%obs_data(1)%W)


                    Station%coords(1)=X
                    Station%coords(2)=Y
                    Station%coords(3)=R_ZERO

                    X_mm(1)=MIN(X, X_mm(1))
                    Y_mm(1)=MIN(Y, Y_mm(1))
                    F_mm(1)=MIN(freq, F_mm(1))

                    X_mm(2)=MAX(X, X_mm(2))
                    Y_mm(2)=MAX(Y, Y_mm(2))
                    F_mm(2)=MAX(freq, F_mm(2))

                    CALL ADD_STATION_DATA(Station, file_id)
                ENDDO
            ENDDO
            CALL PRINTF_LOG('X range: ', X_mm)
            CALL PRINTF_LOG('Y range: ', Y_mm)
            CALL PRINTF_LOG('Frequency range: ', F_mm)
            CALL FINALIZE_WORK_WITH_FILE(file_id)
        ENDSUBROUTINE
        
        SUBROUTINE ADD_TIPPERS_FROM_TXT_FILE(fin_name, fout_name, prms)
            CHARACTER(len=*), INTENT(IN) :: fin_name(:), fout_name
            TYPE(CONVERTATION_PARAMS_TYPE), INTENT(IN) :: prms
            CHARACTER(len=256) ::resp_name
            INTEGER(HID_T) :: file_id
            REAL(DP) :: X, Y, Z, angle, err_lv
            REAL(DP) :: lat, lon
            REAL(DP) :: freq
            REAL(DP) :: W_data(4)
            COMPLEX(DP) :: W(2)
            TYPE (STATION_TYPE) :: Station
            INTEGER :: I, Ib, U, stat
            CHARACTER(len=16) :: st_nm

            REAL(DP) :: X_mm(2), Y_mm(2), F_mm(2)

            CHARACTER(len=1024) :: str
            Ib=INSITE_RESP
            CALL GET_RESPONSE_NAME(Tipper, resp_name)
            CALL PREPARE_OUTPUT_HDF_FILE( fout_name,  prms, file_id)
            ALLOCATE(CHARACTER(len=LEN_TRIM(prms%PROJ%proj_cmd))::Station%proj_cmd)
            Station%proj_cmd=prms%PROJ%proj_cmd

            CALL LOGGER(TRIM(resp_name)//" from "//TRIM(fin_name(1))//" will be added to "//TRIM(fout_name))
            U=OPEN_FOR_READ(fin_name(1))
            Z=R_ZERO
            I=0
            Station%N=1 
            X_mm(1)=HUGE(R_ONE)
            Y_mm(1)=HUGE(R_ONE)
            F_mm(1)=HUGE(R_ONE)

            X_mm(2)=-HUGE(R_ONE)
            Y_mm(2)=-HUGE(R_ONE)
            F_mm(2)=-HUGE(R_ONE)
            angle=R_ZERO
            err_lv=HUGE(R_ONE)
            err_lv=prms%error_max
            ALLOCATE(Station%obs_data(1))
            Station%obs_data(1)%resp_kind=Tipper
            Station%obs_data(1)%I_base=Ib
            CALL ALLOCATE_OBSERVED_RESPONSE(Station%obs_data(1))
            DO
                READ(U,FMT='(A)', IOSTAT=stat) str
                IF (str=='') EXIT
                IF (str(1:1)=='#') CYCLE
                READ(str, FMT=*)  lat, lon, freq,  W_data, st_nm
                W=CMPLX(W_data(1::2), W_data(2::2), DP)
                freq=R_ONE/freq
                lat=90-lat
                lat=DEG2RAD(lat)
                lon=DEG2RAD(lon)
                CALL prms%PROJ%SPH_TO_CART(lat, lon, X, Y, prms%PROJ%add_data)
                angle=RAD2DEG(prms%PROJ%GET_ANGLE_SPH(lat, lon, prms%PROJ%add_data))

                IF (prms%conj) W=CONJG(W)
                IF (prms%neg) W=-W
                IF (freq < prms%freq_rng(1)) CYCLE 
                IF (freq > prms%freq_rng(2)) CYCLE 
                
                CALL GET_STATION_NAME_BY_FILE_NAME(st_nm, Station%st_name)

                Station%obs_data(1)%freq=freq 

                Station%obs_data(1)%val(1,1)=W(1)
                Station%obs_data(1)%val(1,2)=W(2)

                Station%obs_data(1)%W(1, 1)=prms%extra(1)
                Station%obs_data(1)%W(1, 2)=prms%extra(1)

                Station%coords(1)=X
                Station%coords(2)=Y
                Station%coords(3)=Z
                Station%obs_data(1)%angle=angle

                X_mm(1)=MIN(X, X_mm(1))
                Y_mm(1)=MIN(Y, Y_mm(1))
                F_mm(1)=MIN(freq, F_mm(1))

                X_mm(2)=MAX(X, X_mm(2))
                Y_mm(2)=MAX(Y, Y_mm(2))
                F_mm(2)=MAX(freq, F_mm(2))

                CALL ADD_STATION_DATA(Station, file_id)
                str=''
                IF (stat==IOSTAT_END) EXIT
            ENDDO
            CLOSE(U)
            CALL PRINTF_LOG('X range: ', X_mm)
            CALL PRINTF_LOG('Y range: ', Y_mm)
            CALL PRINTF_LOG('Frequency range: ', F_mm)
            CALL FINALIZE_WORK_WITH_FILE(file_id)
        ENDSUBROUTINE
        
        SUBROUTINE ADD_RESPONSES_4_FROM_EXTREMEMT_FILE(fin_name, fout_name, Rtp, prms)
            CHARACTER(len=*), INTENT(IN) :: fin_name(:), fout_name
            INTEGER, INTENT(IN) :: Rtp
            TYPE(CONVERTATION_PARAMS_TYPE), INTENT(IN), OPTIONAL :: prms
            CHARACTER(len=256) ::resp_name
            INTEGER(HID_T) :: file_id
            REAL(DP) :: X, Y, Z, angle, err_lv
            REAL(DP) :: freq
            REAL(DP) :: Z_data(12), Wth(2,2), WW(4)
            COMPLEX(DP) :: ZZ(4)
            TYPE (STATION_TYPE) :: Station
            INTEGER :: I, Ib, U, stat, J

            REAL(DP) :: X_mm(2), Y_mm(2), F_mm(2)
            
            CHARACTER(len=1024) :: str
            Ib=INSITE_RESP
            CALL GET_RESPONSE_NAME(Rtp, resp_name)
            CALL CREATE_EMPTY_FILE(TRIM(fout_name))
            CALL OPEN_OR_CREATE_FILE_RW(TRIM(fout_name), file_id)
            
            Z=R_ZERO
            I=0
            Station%N=1 
            X_mm(1)=HUGE(R_ONE)
            Y_mm(1)=HUGE(R_ONE)
            F_mm(1)=HUGE(R_ONE)
            
            X_mm(2)=-HUGE(R_ONE)
            Y_mm(2)=-HUGE(R_ONE)
            F_mm(2)=-HUGE(R_ONE)
            angle=R_ZERO
            err_lv=HUGE(R_ONE)
            IF (PRESENT(prms)) THEN
                err_lv=prms%error_max
            ENDIF
            ALLOCATE(Station%obs_data(1))
            Station%obs_data(1)%resp_kind=Rtp
            Station%obs_data(1)%I_base=Ib
            Station%obs_data(1)%angle=angle
            CALL ALLOCATE_OBSERVED_RESPONSE(Station%obs_data(1))
            DO J=1, SIZE(fin_name)
                CALL LOGGER(TRIM(resp_name)//" from "//TRIM(fin_name(J))//" will be added to "//TRIM(fout_name))
                U=OPEN_FOR_READ(fin_name(J))
                DO
                    READ(U,FMT='(A)', IOSTAT=stat) str
                    IF (str=='') EXIT
                    IF (str(1:1)=='#') CYCLE
                    IF (str(1:1)=='%') CYCLE
                    READ(str, FMT=*)  X, Y, Z,  freq,  Z_data
                    ZZ=CMPLX(Z_data(1::3), Z_data(2::3), DP)
                    WW=Z_data(3::3)
                    WW=R_ONE/SQRT(WW)
                    IF (prms%conj) ZZ=CONJG(ZZ)
                    IF (prms%neg) ZZ=-ZZ
                    IF (freq < prms%freq_rng(1)) CYCLE 
                    IF (freq > prms%freq_rng(2)) CYCLE 

                    Station%obs_data(1)%freq=freq 

                    Station%obs_data(1)%val(1,1)=ZZ(1)
                    Station%obs_data(1)%val(1,2)=ZZ(2)
                    Station%obs_data(1)%val(2,1)=ZZ(3)
                    Station%obs_data(1)%val(2,2)=ZZ(4)

                    IF ( prms%ignore_err_data) THEN
                        Station%obs_data(1)%W(1, 1)=R_ZERO
                    ELSE
                        Station%obs_data(1)%W(1, 1)=WW(1)
                        Station%obs_data(1)%W(1, 2)=WW(2)
                        Station%obs_data(1)%W(2, 1)=WW(3)
                        Station%obs_data(1)%W(2, 2)=WW(4)
                    ENDIF
                    CALL SET_UNCRT_FOR_Z_OBS(Station%obs_data(1)%val,&
                        prms%un, Station%obs_data(1)%W)

                    CALL SET_UNCRT_FOR_Z_OBS(Station%obs_data(1)%val, err_lv, &
                        Wth)

                    IF (ANY(Wth < Station%obs_data(1)%W)) CYCLE

                    Station%coords(1)=X
                    Station%coords(2)=Y
                    Station%coords(3)=Z

                    X_mm(1)=MIN(X, X_mm(1))
                    Y_mm(1)=MIN(Y, Y_mm(1))
                    F_mm(1)=MIN(freq, F_mm(1))

                    X_mm(2)=MAX(X, X_mm(2))
                    Y_mm(2)=MAX(Y, Y_mm(2))
                    F_mm(2)=MAX(freq, F_mm(2))

                    CALL ADD_STATION_DATA(Station, file_id)
                    str=''
                    IF (stat==IOSTAT_END) EXIT
                ENDDO
                CLOSE(U)
            ENDDO
            CALL PRINTF_LOG('X range: ', X_mm)
            CALL PRINTF_LOG('Y range: ', Y_mm)
            CALL PRINTF_LOG('Frequency range: ', F_mm)
            CALL FINALIZE_WORK_WITH_FILE(file_id)
        ENDSUBROUTINE

        SUBROUTINE ADD_RESPONSES_FROM_EDI_FILE(fin_name, fout_name, Rtp, prms)
            CHARACTER(len=*), INTENT(IN) :: fin_name(:), fout_name
            INTEGER, INTENT(IN) :: Rtp
            TYPE(CONVERTATION_PARAMS_TYPE), INTENT(IN) :: prms
            CHARACTER(len=256) ::resp_name
            INTEGER(HID_T) :: file_id
            TYPE (STATION_TYPE) :: Station
            INTEGER :: I, Ib
            CHARACTER(len=:), ALLOCATABLE :: fstr
            INTEGER :: Nfreq, Ifreq, IERR, Jfreq
            REAL(DP), ALLOCATABLE :: freqs(:), angles(:)
            REAL(DP), ALLOCATABLE :: U_freqs(:)
            COMPLEX(DP), ALLOCATABLE :: resp_vals(:,:)
            REAL(DP), ALLOCATABLE :: resp_vars(:,:)
            REAL(DP) :: c, a
            REAL(DP) :: colat, lon
            REAL(DP) :: X, Y, Z
            REAL(DP) :: angle_proj
            REAL(DP) :: X_mean, Y_mean
            REAL(DP) :: X_max, Y_max
            REAL(DP) :: X_min, Y_min
            REAL(DP) :: max_v, max_u
            CHARACTER(len=128) :: st_nm_x(2)
            CHARACTER(len=128) :: st_nm_y(2)
            
            CHARACTER(len=256) :: st_max_u
            CHARACTER(len=256) :: st_max_v

            Ib=INSITE_RESP !The intersite responses are NOT supported right now
            Z=R_ZERO
            X_mean=R_ZERO
            X_max=-HUGE(R_ONE)
            X_min=HUGE(R_ONE)

            Y_mean=R_ZERO
            
            Y_max=-HUGE(R_ONE)
            Y_min=HUGE(R_ONE)
            max_v=R_ZERO
            max_u=R_ZERO

            c=prms%sc
            CALL PREPARE_OUTPUT_HDF_FILE( fout_name,  prms, file_id)

            IF (.NOT. ALLOCATED(prms%freqs_out)) THEN
                CALL GET_UNIQ_FREQS(fin_name, U_freqs)
                CALL GET_FREQS_IN_RNG(prms, U_freqs)

                CALL PRINTF_LOG("Total number of frequencies in output: ", SIZE(U_freqs) )
                CALL PRINTF_LOG("Frequencies in output: ", U_freqs )
            ELSE
                ALLOCATE(U_freqs(SIZE(prms%freqs_out)))
                U_freqs=prms%freqs_out
                CALL PRINTF_LOG("Response will be interpolated to following frequencies: ", U_freqs )
            ENDIF
            CALL GET_RESPONSE_NAME(Rtp, resp_name)
            
            FILES_LOOP: DO I=1, SIZE(fin_name)
                CALL LOGGER(TRIM(resp_name)//" from "//TRIM(fin_name(I))//" will be added to "//TRIM(fout_name))
                CALL READ_WHOLE_FILE_TO_STRING(fin_name(I), fstr)
                CALL GET_COLAT_LON(fstr, colat, lon)
                Station%N=1
                CALL prms%PROJ%SPH_TO_CART(colat, lon, X, Y, prms%PROJ%add_data)
                angle_proj=RAD2DEG(prms%PROJ%GET_ANGLE_SPH(colat, lon, prms%PROJ%add_data))
                Station%coords=[X, Y, Z]
                

                CALL ROTATE_COORDS(prms%coords_rot, Station%coords)
                Station%coords(1:2)=Station%coords(1:2)+prms%coords_shift
                X=Station%coords (1)
                Y=Station%coords (2)

                IF (X< prms%x_bnd(1)) THEN
                    CALL LOGGER_WRN('Site from file '//TRIM(fin_name(I))//' is out of the area')
                    CALL PRINTF_LOG('X_bnd_min > X_site:', [prms%x_bnd(1), X])
                    CYCLE FILES_LOOP
                ENDIF
                IF (X >  prms%x_bnd(2)) THEN
                    CALL LOGGER_WRN('Site from file '//TRIM(fin_name(I))//' is out of the area')
                    CALL PRINTF_LOG('X_bnd_max <  X_sita:', [prms%x_bnd(2), X])
                    CYCLE FILES_LOOP
                ENDIF
                
                IF (Y < prms%y_bnd(1)) THEN
                    CALL LOGGER_WRN('Site from file '//TRIM(fin_name(I))//' is out of the area')
                    CALL PRINTF_LOG('Y_bnd_min > Y_sita:', [prms%y_bnd(1), Y])
                    CYCLE FILES_LOOP
                ENDIF
                IF (Y > prms%y_bnd(2)) THEN
                    CALL LOGGER_WRN('Site from file '//TRIM(fin_name(I))//' is out of the area')
                    CALL PRINTF_LOG('Y_bnd_max <  Y_sita:', [prms%y_bnd(2), Y])
                    CYCLE FILES_LOOP
                ENDIF


                CALL GET_STATION_NAME_BY_FILE_NAME(fin_name(I), Station%st_name)
                
                CALL UPDATE_MIN_MAX(Station%coords(1), Station%st_name, &
                    X_mean, X_max, X_min, st_nm_x)
                
                CALL UPDATE_MIN_MAX(Station%coords(2), Station%st_name, &
                    Y_mean, Y_max, Y_min, st_nm_y)
                IF (ALLOCATED(Station%proj_cmd)) DEALLOCATE(Station%proj_cmd)
                ALLOCATE(CHARACTER(len=LEN_TRIM(prms%PROJ%proj_cmd))::Station%proj_cmd)
                Station%proj_cmd=prms%PROJ%proj_cmd


                Nfreq=GET_NFREQ_EDI(fstr)
                ALLOCATE(freqs(Nfreq))
                ALLOCATE(angles(Nfreq))

                CALL READ_VALUES_EDI(fstr, freq_nm, freqs)
                IF (prms%ignore_rot) THEN
                    angles=R_ZERO
                    IERR=0
                ELSE
                    CALL READ_VALUES_EDI(fstr, ROT_nm, angles, .TRUE., IERR)
                ENDIF
                IF (IERR/=0) THEN
                    CALL LOGGER_ERROR('Something wrong in '//TRIM(fin_name(I)))
                    CALL FINALIZE_GEMMIE()
                    STOP 2
                ENDIF

                IF (Rtp==Impedance_Tensor) THEN
                    ALLOCATE(resp_vals(Nfreq,4), resp_vars(Nfreq, 4))
                    CALL GET_IMPEDANCES_FROM_EDI_STR(fstr, resp_vals, resp_vars, IERR)
                    resp_vals=resp_vals*c
                    resp_vars=resp_vars*c*c
                    IF (prms%neg) THEN
                        resp_vals=-resp_vals
                    ENDIF
                ELSEIF(Rtp==Tipper) THEN
                    ALLOCATE(resp_vals(Nfreq,2), resp_vars(Nfreq, 2))
                    CALL GET_TIPPERS_FROM_EDI_STR(fstr, resp_vals, resp_vars, IERR)
                    c=R_ONE
                ENDIF

                IF (IERR/=0) THEN
                    CALL LOGGER_WRN('Something wrong with responses in '//TRIM(fin_name(I)))
                    CALL LOGGER_ERROR('Something wrong with responses in '//TRIM(fin_name(I)))
                    DEALLOCATE(freqs, resp_vals, resp_vars, angles)
                    CYCLE FILES_LOOP 
                ENDIF

                IF (prms%var_as_err) THEN
                    resp_vars=resp_vars/c
                ELSE
                    resp_vars=SQRT(resp_vars)
                ENDIF

                IF (prms%conj) THEN
                    resp_vals=CONJG(resp_vals)
                ENDIF
                IF ( ALLOCATED(prms%freqs_out)) THEN

                    CALL REMOVE_NODES_WITH_NOISE(prms, Rtp, freqs, resp_vals, resp_vars)
                    IF (.NOT. ALLOCATED (resp_vals)) THEN
                        CALL LOGGER_WRN('All responses in '//TRIM(fin_name(I))//' are too noisy to be used')
                        DEALLOCATE(angles)
                        CYCLE FILES_LOOP 
                    ENDIF
                    CALL INTERPOLATE_RESPONSES_ALONG_FREQ(Rtp, freqs, resp_vals, &
                        resp_vars, angles, U_freqs)
                    Nfreq=SIZE(U_freqs)
                ENDIF
                FREQS_LOOP: DO Ifreq=1, Nfreq
                    Jfreq=FREQ_IN_ARRAY(freqs(Ifreq), U_freqs)
                    IF ( Jfreq <1 ) CYCLE FREQS_LOOP
                    IF (ANY(ABS(resp_vals(Ifreq,:))>prms%max_val_th) ) CYCLE FREQS_LOOP
                    IF (ANY(ABS(resp_vars(Ifreq,:))>prms%max_err_th) ) CYCLE FREQS_LOOP
                    a=angle_proj+angles(Ifreq)
                    CALL SET_RESP_VALS_TO_STATION(prms, Rtp, &
                        resp_vals(Ifreq, :), &
                        resp_vars(Ifreq, :), &
                        U_freqs(Jfreq), a, Station)

                    IF (.NOT. ALLOCATED(Station%obs_data)) CYCLE FREQS_LOOP
            
                    CALL ADD_STATION_DATA(Station, file_id, prms%weight)
                    IF (max_v < MAXVAL(ABS(Station%obs_data(1)%val))) THEN
                        max_v=MAXVAL(ABS(Station%obs_data(1)%val))
                        st_max_v=TRIM(fin_name(I))
                    ENDIF
                    IF (max_u < MAXVAL(ABS(Station%obs_data(1)%W))) THEN
                        max_u=MAXVAL(ABS(Station%obs_data(1)%W))
                        st_max_u=TRIM(fin_name(I))
                    ENDIF

                    IF (MAXVAL(ABS(Station%obs_data(1)%W))>100.0_DP) THEN
                        CALL LOGGER_WRN('Suspiciously large uncertainty in file: '//TRIM(fin_name(I)))
                    ENDIF 
                    DEALLOCATE(Station%obs_data)
                ENDDO FREQS_LOOP
                DEALLOCATE(freqs, resp_vals, resp_vars, angles)
            ENDDO FILES_LOOP
            X_mean=X_mean/SIZE(fin_name)
            Y_mean=Y_mean/SIZE(fin_name)
            CALL PRINTF_LOG('Centre (mean value) of observations is at:', [X_mean, Y_mean])
            CALL PRINTF_LOG('Min and Max X:', [X_min, X_max])
            CALL LOGGER('Min X at '//TRIM(st_nm_x(1)))
            CALL LOGGER('Max X at '//TRIM(st_nm_x(2)))

            CALL PRINTF_LOG('Min and Max Y:', [Y_min, Y_max])
            CALL LOGGER('Min Y at '//TRIM(st_nm_y(1)))
            CALL LOGGER('Max Y at '//TRIM(st_nm_y(2)))
            CALL FINALIZE_WORK_WITH_FILE(file_id)
            CALL PRINTF_LOG('Max absolute value of responses '//TRIM(st_max_v)//': ', max_v)
            CALL PRINTF_LOG('Max absolute value of uncertainties '//TRIM(st_max_u)//': ', max_u)
        ENDSUBROUTINE
        
        SUBROUTINE SET_RESP_VALS_TO_STATION(prms, Rtp, resp_vals, resp_var, freq, angle, Station)
            INTEGER, INTENT(IN) :: Rtp
            TYPE(CONVERTATION_PARAMS_TYPE), INTENT(IN) :: prms
            TYPE (STATION_TYPE), INTENT(INOUT) :: Station
            REAL(DP), INTENT(IN) :: freq, angle
            COMPLEX(DP), INTENT(IN)  :: resp_vals(:)
            REAL(DP), INTENT(IN) :: resp_var(:)
            REAL(DP) :: Wth(2,2)
            INTEGER :: Ib
            Ib=INSITE_RESP

            IF (ALLOCATED(Station%obs_data)) DEALLOCATE(Station%obs_data)
            ALLOCATE(Station%obs_data(1))
            Station%obs_data(1)%freq=freq
            Station%obs_data(1)%resp_kind=Rtp
            Station%obs_data(1)%I_base=Ib
            Station%obs_data(1)%angle=angle
            CALL ALLOCATE_OBSERVED_RESPONSE(Station%obs_data(1))
            IF (Rtp==Impedance_Tensor) THEN

                Station%obs_data(1)%val(1,1)=resp_vals( 1)
                Station%obs_data(1)%val(1,2)=resp_vals( 2)
                Station%obs_data(1)%val(2,1)=resp_vals( 3)
                Station%obs_data(1)%val(2,2)=resp_vals( 4)

                Station%obs_data(1)%W(1,1)=resp_var( 1)
                Station%obs_data(1)%W(1,2)=resp_var( 2)
                Station%obs_data(1)%W(2,1)=resp_var( 3)
                Station%obs_data(1)%W(2,2)=resp_var( 4)

                CALL SET_UNCRT_FOR_Z_OBS(Station%obs_data(1)%val,&
                    prms%un, Station%obs_data(1)%W)
                Wth=R_ZERO
                CALL SET_UNCRT_FOR_Z_OBS(Station%obs_data(1)%val,&
                    prms%error_max, Wth)
                IF (ANY(Wth < Station%obs_data(1)%W)) THEN
                    DEALLOCATE(Station%obs_data)
                    RETURN
                ENDIF
                IF (ANY(Station%obs_data(1)%W <= R_ZERO )) THEN
                    DEALLOCATE(Station%obs_data)
                    RETURN
                ENDIF
            ELSEIF(Rtp==Tipper) THEN

                Station%obs_data(1)%val(1,1)=resp_vals( 1)
                Station%obs_data(1)%val(1,2)=resp_vals( 2)

                Station%obs_data(1)%W(1,1)=resp_var( 1)
                Station%obs_data(1)%W(1,2)=resp_var( 2)

                CALL SET_UNCRT_FOR_W_OBS(prms%un, &
                    Station%obs_data(1)%W)

                Wth=R_ZERO
                CALL SET_UNCRT_FOR_W_OBS(prms%error_max, Wth(1,:))
                IF (ANY(Wth(1,:) < Station%obs_data(1)%W(1,:))) THEN
                    DEALLOCATE(Station%obs_data)
                    RETURN
                ENDIF
            ENDIF
        ENDSUBROUTINE
        
        SUBROUTINE REMOVE_NODES_WITH_NOISE(prms, Rtp, freqs, resp_vals, resp_vars)
            TYPE(CONVERTATION_PARAMS_TYPE), INTENT(IN) :: prms
            INTEGER, INTENT(IN) :: Rtp
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: freqs(:)
            COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: resp_vals(:, :)
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: resp_vars( :, :)
            REAL(DP) :: Wth(4)
            INTEGER :: I, K
            REAL(DP), ALLOCATABLE :: tmp_freqs(:), tmp_vars(:, :)
            COMPLEX(DP), ALLOCATABLE :: tmp_vals(:, :)
            K=0
            IF (Rtp==Impedance_Tensor) THEN
                DO I=1, SIZE(freqs)
                    CALL SET_UNCRT_FOR_Z_OBS(resp_vals(I, :), prms%error_max, &
                       Wth)
                    IF (ANY(Wth < resp_vars(I, :))) THEN
                        freqs(I)=-R_ONE
                    ELSE
                        K=K+1
                    ENDIF
                ENDDO
            ELSEIF(Rtp==Tipper) THEN
                DO I=1, SIZE(freqs)
                    IF (ANY(prms%error_max < resp_vars(I, :))) THEN
                        freqs(I)=-R_ONE
                    ELSE
                        K=K+1
                    ENDIF
                ENDDO
            ENDIF
            IF (K==SIZE(freqs)) RETURN
            IF (K < 3) THEN
                DEALLOCATE(freqs, resp_vars, resp_vals)
                RETURN
            ENDIF
            ALLOCATE(tmp_freqs(K), tmp_vars(K, SIZE(resp_vars,2)), &
                tmp_vals(K, SIZE(resp_vals, 2)))
            K=0
            DO I=1, SIZE(freqs)
                IF (freqs(I) > 0) THEN
                    K=K+1
                    tmp_freqs(K)=freqs(I)
                    tmp_vars(K,:)=resp_vars(I, :)
                    tmp_vals(K, :)=resp_vals(I, :)
                ENDIF
            ENDDO
            DEALLOCATE(freqs, resp_vars, resp_vals)
            ALLOCATE(freqs(K), resp_vars(K, SIZE(tmp_vars,2)), &
                resp_vals(K, SIZE(tmp_vals, 2)))
            freqs=tmp_freqs
            resp_vars=tmp_vars
            resp_vals=tmp_vals
        ENDSUBROUTINE
                    
        SUBROUTINE INTERPOLATE_RESPONSES_ALONG_FREQ(Rtp, freqs, resp_vals, &
                resp_vars, angles, freqs_out)
            INTEGER, INTENT(IN) :: Rtp
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: freqs(:)
            COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: resp_vals(:, :)
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: resp_vars( :, :)
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: angles(:)
            REAL(DP),  INTENT(IN) :: freqs_out(:)
            REAL(DP) :: a, q_r, lf
            REAL(DP), ALLOCATABLE  :: M(:,:)

            COMPLEX(DP), ALLOCATABLE :: C_cmplx(:, :, :)
            REAL(DP), ALLOCATABLE :: C_real(:, :, :)
            INTEGER :: Nf_in, Nf_out, Ip, Nresp
            INTEGER :: I, J
            COMPLEX(DP) :: q_c
            Nf_in=SIZE(freqs)
            Nf_out=SIZE(freqs_out)
            Nresp=SIZE(resp_vals, 2)
            IF (freqs(1) > freqs(Nf_in)) THEN
                freqs=freqs(Nf_in:1:-1)
                resp_vars=resp_vars(Nf_in:1:-1,:)
                resp_vals=resp_vals(Nf_in:1:-1,:)
            ENDIF
            freqs=LOG(freqs)
            a=angles(1)
            DEALLOCATE(angles)
            IF (Rtp==Impedance_Tensor) THEN
                ALLOCATE(M(SIZE(freqs), 4))
                M=(ABS(resp_vals))
                resp_vals=resp_vals/M
                M=LOG(M)
                resp_vars=LOG(resp_vars)
            ENDIF
            ALLOCATE(C_cmplx(Nf_in-1, 0:3, Nresp))
            ALLOCATE(C_real(Nf_in-1, 0:3, Nresp))
            CALL GET_SPLINE_COEFFS(freqs, resp_vals, Nf_in-1, C_cmplx)
            CALL GET_SPLINE_COEFFS(freqs, resp_vars, Nf_in-1, C_real)
            
            DEALLOCATE(resp_vars, resp_vals)
            ALLOCATE(resp_vars(Nf_out, Nresp), resp_vals(Nf_out, Nresp))
            ALLOCATE(angles(Nf_out))
            angles=a

            DO I = 1, Nf_out
                lf=LOG(freqs_out(I))
                IF (lf < freqs(1) .OR. lf >freqs(Nf_in)) THEN
                    resp_vars(I, :)=HUGE(R_ONE)
                    resp_vals(I, :)=R_ZERO
                    CYCLE
                ENDIF
                Ip = BINARY_SEARCH(lf, freqs, 0)
                DO J=1, Nresp
                    q_c=POLY_3(lf, freqs(Ip:Ip+1), C_cmplx(Ip,:, J))
                    q_r=POLY_3(lf, freqs(Ip:Ip+1), C_real(Ip,:, J))
                    resp_vars(I, J)=q_r
                    resp_vals(I, J)=q_c
                ENDDO
            ENDDO
            IF (Rtp==Impedance_Tensor) THEN
                CALL GET_SPLINE_COEFFS(freqs, M, Nf_in-1, C_real)
                Ip = 0
                DO I = 1, Nf_out
                    lf=LOG(freqs_out(I))
                    IF (lf < freqs(1) .OR. lf >freqs(Nf_in)) THEN
                        resp_vars(I, :)=HUGE(R_ONE)
                        CYCLE
                    ELSE
                        resp_vars(I, :)=EXP(resp_vars(I, :))
                    ENDIF
                    Ip = BINARY_SEARCH(lf, freqs, 0)
                    DO J=1, Nresp
                        q_r=POLY_3(lf, freqs(Ip:Ip+1), C_real(Ip,:, J))
                        q_r=EXP(q_r)
                        resp_vals(I, J)=q_r*resp_vals(I, J)
                    ENDDO
                ENDDO
            ENDIF
            DEALLOCATE(freqs)
            ALLOCATE(freqs(Nf_out))
            freqs=freqs_out
        ENDSUBROUTINE

        SUBROUTINE UPDATE_MIN_MAX(x0, st_name, x_mean, x_max, x_min, st_name_mm)
            REAL(DP), INTENT(IN) :: x0
            CHARACTER(len=*), INTENT(IN) :: st_name
            REAL(DP), INTENT(INOUT) :: x_mean, x_max, x_min
            CHARACTER(len=*), INTENT(INout) :: st_name_mm(2)
            x_mean=x0+x_mean
            IF (x0>x_max) THEN
                x_max=x0
                st_name_mm(2)=st_name
            ENDIF
            IF (x0<x_min) THEN
                x_min=x0
                st_name_mm(1)=st_name
            ENDIF
        ENDSUBROUTINE


        SUBROUTINE ROTATE_COORDS(a, coords)
            REAL(DP), INTENT(IN) :: a
            REAL(DP), INTENT(INOUT) :: coords(3)
            REAL(DP) :: x, y
            x=coords(1)*COS(a)+coords(2)*SIN(a)
            y=-coords(1)*SIN(a)+coords(2)*COS(a)
            coords(1)=x
            coords(2)=y
        ENDSUBROUTINE

        
        SUBROUTINE GET_STATION_NAME_BY_FILE_NAME(fname, st_name)
            CHARACTER(len=*), INTENT(IN) :: fname
            CHARACTER(len=:), ALLOCATABLE, INTENT(INOUT) :: st_name
            INTEGER :: I1, I2
            I1=INDEX(fname, '/', .TRUE.)+1
            I2=INDEX(fname, '.', .TRUE.)-1
            IF (I2<0) I2=LEN_TRIM(fname)
            IF (ALLOCATED(st_name)) DEALLOCATE(st_name)
            ALLOCATE(CHARACTER(len=I2-I1+1)::st_name)
            st_name=fname(I1:I2)
        ENDSUBROUTINE
        

        SUBROUTINE PREPARE_OUTPUT_HDF_FILE( fout_name,  prms, file_id)
            CHARACTER(len=*), INTENT(IN) :: fout_name
            TYPE(CONVERTATION_PARAMS_TYPE), INTENT(IN) :: prms
            INTEGER(HID_T), INTENT(OUT) :: file_id
            LOGICAL :: crt
            CALL OPEN_OR_CREATE_FILE_RW(TRIM(fout_name), file_id, crt)
            IF (crt) THEN
                CALL ADD_ATTRIBUTE(file_id,  "Data origin", &
                    "This file is constructed by using set of EDI files")

                IF (prms%conj) THEN
                    CALL LOGGER("The input values will be CONJUGATED during conversion")
                    CALL ADD_ATTRIBUTE(file_id,  "Convention", &
                        "The input complex values are CONJUGATED during conversion")
                ELSE
                    CALL ADD_ATTRIBUTE(file_id,  "Convention", &
                        "The input complex values are not changed during conversion")
                ENDIF
                IF ( prms%var_as_err) THEN
                    CALL ADD_ATTRIBUTE(file_id,  Uncertainty_nm, &
                        "The VAR data are treated as "//Uncertainty_nm)
                ELSE
                    CALL ADD_ATTRIBUTE(file_id, Uncertainty_nm , &
                        "The VAR data are treated as square of "//Uncertainty_nm)
                ENDIF
            ENDIF
            IF (prms%weight>0) THEN
                CALL PRINTF_LOG("Responses weights will be multiplied by ", prms%weight)
            ENDIF
            IF ( prms%var_as_err) THEN
                CALL LOGGER("<VAL>VAR are treated as _ERRORS_")
            ENDIF

        ENDSUBROUTINE

        SUBROUTINE GET_UNIQ_FREQS(fin_name, U_freqs)
            CHARACTER(len=*), INTENT(IN) :: fin_name(:)
            REAL(DP), INTENT(OUT), ALLOCATABLE :: U_freqs(:)
            CHARACTER(len=:), ALLOCATABLE :: fstr
            INTEGER :: I, Nfreq, J, IERR
            REAL(DP), ALLOCATABLE :: freqs(:)
            TYPE (VALS_LIST_REAL) :: freq_list
            REAL(DP) :: colat, lon
            REAL(DP) :: mm_colat(2), mm_lon(2)
            mm_colat(1)=1000
            mm_colat(2)=-1000
            mm_lon(1)=1000
            mm_lon(2)=-1000
            DO I=1, SIZE(fin_name)
                CALL READ_WHOLE_FILE_TO_STRING(fin_name(I), fstr)
                Nfreq=GET_NFREQ_EDI(fstr)
                ALLOCATE(freqs(Nfreq))
                CALL READ_VALUES_EDI(fstr, freq_nm, freqs, err=IERR)
                IF (IERR/=0) THEN
                    CALL LOGGER('Something wrong with frequencies in '//TRIM(fin_name(I)))
                    CALL FINALIZE_WORK_WITH_HDF5()
                    CALL FINALIZE_LOGGER()
                    STOP 4
                ENDIF

                CALL GET_COLAT_LON(fstr, colat, lon)
                mm_colat(1)=MIN(mm_colat(1), colat)
                mm_colat(2)=MAX(mm_colat(2), colat)

                mm_lon(1)=MIN(mm_lon(1), lon)
                mm_lon(2)=MAX(mm_lon(2), lon)

                DO J=1, Nfreq
                    CALL ADD_FREQ_TO_SET(freq_list, freqs(J))
                ENDDO
                DEALLOCATE(freqs)
            ENDDO
            CALL LIST_TO_ARRAY(freq_list, U_freqs)
            CALL DELETE_LIST(freq_list)
            PRINT*,  90-RAD2DEG(mm_colat)
            PRINT*, RAD2DEG(mm_lon)
        ENDSUBROUTINE

        SUBROUTINE GET_FREQS_IN_RNG(prms, freqs)
            TYPE(CONVERTATION_PARAMS_TYPE), INTENT(IN) :: prms
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: freqs(:)
            REAL(DP), ALLOCATABLE :: TMP(:)
            INTEGER :: I,J, I1
            ALLOCATE(TMP(SIZE(freqs)))
            J=0
            I1=0
            DO I=1, SIZE(freqs), 1
                I1=I1+1
                IF (freqs(I)>=prms%freq_rng(1)) EXIT
            ENDDO
            DO I=I1, SIZE(freqs), prms%step_freq
                IF (freqs(I)>prms%freq_rng(2)) EXIT
                J=J+1
                TMP(J)=freqs(I)
            ENDDO
            DEALLOCATE(freqs)
            ALLOCATE(freqs(1:J))
            freqs=TMP(1:J)
        ENDSUBROUTINE
        
        FUNCTION FREQ_IN_ARRAY(freq, freqs) RESULT(RES)
            REAL(DP), INTENT(IN) :: freq
            REAL(DP), INTENT(IN) :: freqs(:)
            INTEGER :: RES
            INTEGER :: I
            RES=-1
            DO I=1, SIZE(freqs)
                IF (EQ_FREQS(freq, freqs(I))) THEN
                    RES=I
                    RETURN
                ENDIF
            ENDDO
        ENDFUNCTION


        FUNCTION GET_NFREQ_EDI(fstr) RESULT(RES)
            CHARACTER(len=*), INTENT(IN) :: fstr
            INTEGER :: RES
            CHARACTER(len=*), PARAMETER :: nfreq_str='NFREQ='
            INTEGER :: K
            K=INDEX(fstr, nfreq_str)
            READ(fstr(K+LEN_TRIM(nfreq_str):),*) RES
        ENDFUNCTION

        SUBROUTINE GET_IMPEDANCES_FROM_EDI_STR(fstr, Z, Z_var, IERR)
            CHARACTER(len=*), INTENT(IN) :: fstr
            COMPLEX(DP), INTENT(OUT) :: Z(:,:)
            REAL(DP), INTENT(OUT) :: Z_var(:,:)
            INTEGER, INTENT(OUT) :: IERR

            CHARACTER(len=*), PARAMETER :: z_nm(4)=['ZXX', 'ZXY', 'ZYX', 'ZYY']
            REAL(DP), ALLOCATABLE ::  TMP(:)
            INTEGER :: Nfreq
            INTEGER :: I
            Nfreq=SIZE(Z,1)
            ALLOCATE(TMP(Nfreq))
            IERR=0
            DO I=1, 4
                CALL READ_VALUES_EDI(fstr, z_nm(I)//'R', TMP, .FALSE., IERR)
                IF (IERR/=0) RETURN
                Z(:,I)=TMP
                CALL READ_VALUES_EDI(fstr, z_nm(I)//'I', TMP, .FALSE., IERR)
                IF (IERR/=0) RETURN
                Z(:,I)=Z(:,I)+C_IONE*TMP
                CALL READ_VALUES_EDI(fstr, z_nm(I)//'.VAR', &
                    Z_var(:,I), .FALSE., IERR)
                IF (IERR/=0) RETURN
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE GET_TIPPERS_FROM_EDI_STR(fstr, T, T_var, IERR)
            CHARACTER(len=*), INTENT(IN) :: fstr
            COMPLEX(DP), INTENT(OUT) :: T(:,:)
            REAL(DP), INTENT(OUT) :: T_var(:,:)
            INTEGER, INTENT(OUT) :: IERR

            CHARACTER(len=*), PARAMETER :: t_nm(2)=['TX', 'TY']
            REAL(DP), ALLOCATABLE ::  TMP(:)
            INTEGER :: Nfreq
            INTEGER :: I
            Nfreq=SIZE(T,1)
            ALLOCATE(TMP(Nfreq))
            IERR=0
            DO I=1, 2
                CALL READ_VALUES_EDI(fstr, t_nm(I)//'R.EXP', TMP, .FALSE., IERR)
                IF (IERR/=0) RETURN
                T(:,I)=TMP
                CALL READ_VALUES_EDI(fstr, t_nm(I)//'I.EXP', TMP, .FALSE., IERR)
                IF (IERR/=0) RETURN
                T(:,I)=T(:,I)+C_IONE*TMP
                CALL READ_VALUES_EDI(fstr, t_nm(I)//'VAR.EXP', T_var(:,I), .FALSE., IERR)
                IF (IERR/=0) RETURN
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE GET_COLAT_LON(fstr, colat, lon)
            CHARACTER(len=*), INTENT(IN) :: fstr
            REAL(DP), INTENT(OUT) :: colat, lon
            CHARACTER(len=*), PARAMETER :: lat_nm='LAT='
            CHARACTER(len=*), PARAMETER :: lon_nm='LONG='
            CALL GET_ANGULAR_DATA(fstr, lon_nm, lon)
            CALL GET_ANGULAR_DATA(fstr, lat_nm, colat)
            colat=PI/R_TWO-colat
        ENDSUBROUTINE

        SUBROUTINE GET_ANGULAR_DATA(fstr, val_name, val)
            CHARACTER(len=*), INTENT(IN) :: fstr, val_name
            REAL(DP), INTENT(OUT) :: val
            CHARACTER(len=1024)::tmp
            INTEGER :: Knm, Keol, I
            Knm=INDEX(fstr, val_name)+LEN_TRIM(val_name)
            Keol=Knm+INDEX(fstr(Knm:),NEW_LINE('A'))
            tmp=fstr(Knm:Keol-2)
            I=INDEX(tmp, ':')
            IF (I/=0) THEN
                CALL GET_ANGULAR_DATA_DEG_MIN_SEC(tmp,  val)
            ELSE
                CALL GET_ANGULAR_DATA_DECIMALS(tmp, val)
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE GET_ANGULAR_DATA_DEG_MIN_SEC(fstr,  val)
            CHARACTER(len=*), INTENT(INOUT) :: fstr
            REAL(DP), INTENT(OUT) :: val
            INTEGER ::  I, J
            INTEGER :: v(2), s, ind(2)
            REAL(DP) :: v3
            J=0
            DO I=1, LEN_TRIM(fstr)
                IF (fstr(I:I)==':') THEN
                    fstr(I:I)=' '
                    J=J+1
                    ind(J)=I
                ENDIF
            ENDDO
            READ(fstr, *) v, v3
            IF (v3 > 60.0_DP .OR. v3 < 0.0_DP) THEN
                CALL LOGGER_ERROR('Incorrect seconds in:'//fstr)
                STOP 3
            ENDIF
            IF (v(2) > 60 .OR. v(2) < 0) THEN
                CALL LOGGER_ERROR('Incorrect minutes in:'//fstr)
                STOP 3
            ENDIF
            s=1
            IF  (v(1)<0) THEN 
                s=-1
                v(1)=-v(1)
            ENDIF

            val=REAL(v(1),DP)+REAL(v(2),DP)/60.0_DP+v3/3600.0_DP
            val=val*s
            val=DEG2RAD(val)
        ENDSUBROUTINE

        SUBROUTINE GET_ANGULAR_DATA_DECIMALS(fstr,  val)
            CHARACTER(len=*), INTENT(INOUT) :: fstr
            REAL(DP), INTENT(OUT) :: val
            READ(fstr, *) val
            val=DEG2RAD(val)
        ENDSUBROUTINE



        SUBROUTINE READ_VALUES_EDI(fstr,val_name, val_arr, ignore, err)
            CHARACTER(len=*), INTENT(IN) :: fstr
            CHARACTER(len=*), INTENT(IN) :: val_name
            REAL(DP), INTENT(OUT) :: val_arr(:)
            LOGICAL, INTENT(IN), OPTIONAL :: ignore
            INTEGER, INTENT(OUT), OPTIONAl :: err
            INTEGER :: IERR
            CHARACTER(len=*), PARAMETER :: FC='>'
            INTEGER :: Knm, Keol 
            LOGICAL :: ign
            Knm=INDEX(fstr, FC//TRIM(val_name))
            ign=.FALSE.
            IF (PRESENT(ignore)) ign=ignore
            IF (PRESENT(err)) err=0
            IF (Knm==0) THEN
                CALL LOGGER("There are no values for "//TRIM(val_name))
                IF (.NOT. ign) THEN
                    IF (PRESENT(err)) THEN
                        err = 1
                        RETURN
                    ENDIF
                    CALL FINALIZE_GEMMIE()
                    STOP
                ELSE
                    val_arr=R_ZERO
                    RETURN
                ENDIF
            ENDIF
            Keol=Knm+INDEX(fstr(Knm:),NEW_LINE('A'))
            READ(fstr(Keol:), FMT=*, IOSTAT=IERR) val_arr
            IF (PRESENT(err)) THEN
                err=IERR
                IF (err/=0) THEN
                    CALL LOGGER_ERROR('Something wrong with reading values for '//TRIM(val_name))
                    CALL PRINTF_ERR(TRIM(val_name)//' size:', SIZE(val_arr))
                    CALL LOGGER_ERROR('Data string: '//fstr(Keol:))
                ENDIF
            ELSEIF (IERR/=0) THEN
                CALL LOGGER_ERROR('Something wrong with reading values for '//TRIM(val_name))
                CALL PRINTF_ERR(TRIM(val_name)//' size:', SIZE(val_arr))
                CALL LOGGER_ERROR('Data string: '//fstr(Keol:))
                CALL FINALIZE_GEMMIE()
                STOP 2
            ENDIF
        ENDSUBROUTINE

        FUNCTION GET_INDEX_BY_COORDS(X,Y,Z, B_coords) RESULT(L)
            REAL(DP), INTENT(IN) :: X(:), Y(:), Z(:)
            REAL(DP), INTENT(IN) :: B_coords(3)
            INTEGER :: L
            INTEGER :: I
            REAL(DP) :: coords(3)
            L=-1
            DO I=1, SIZE(X)
                coords=[X(I), Y(I), Z(I)]
                IF (ALL(EQ_REALS(coords, B_coords))) THEN
                    L=I
                    RETURN
                ENDIF
            ENDDO
        ENDFUNCTION


        SUBROUTINE SET_UNCRT_FOR_PHASE(EE, HH, w, obs_data, nl)
            COMPLEX(DP), INTENT(IN) :: EE(3,2), HH(3,2)
            REAL(DP), INTENT(IN) ::w
            TYPE(OBSERVED_RESPONSES), INTENT(INOUT) :: obs_data
            REAL(DP), INTENT(IN) :: nl
            REAL(DP) :: phase(2,2), WW(2,2)
            REAL(DP), PARAMETER :: TH=1e5_DP
            REAL(DP), PARAMETER :: U_max=SQRT(HUGE(R_ONE))*EPSILON(R_ONE)
            phase=REAL(obs_data%val, DP)
            CALL ADD_GAUSSIAN_NOISE(phase, nl, &
                ABSOLUTE_NOISE, WW)
            obs_data%resp_kind=Apparent_Resistivity
            CALL CALCULATE_RESPONSE_AND_DERIVATIVES(EE, HH, obs_data, w)
            IF (ABS(obs_data%val(1,1))<ABS(obs_data%val(1,2))/TH) THEN
                WW(1, 1)=U_max
            ENDIF
            IF (ABS(obs_data%val(2,2))<ABS(obs_data%val(2,1))/TH) THEN
                WW(2, 2)=U_max
            ENDIF
            obs_data%resp_kind=Impedance_Phase
            obs_data%val=CMPLX(phase, KIND=DP)
            obs_data%W=WW
        ENDSUBROUTINE


        SUBROUTINE EXTRACT_STATIONS_BY_NUM(Stations_fname, Stations_list, fout)
            CHARACTER(len=*), INTENT(IN) :: Stations_fname, Stations_list
            CHARACTER(len=*), INTENT(IN) :: fout
            INTEGER(HID_T) :: file_in_id
            INTEGER(HID_T) :: file_out_id
            INTEGER :: Ipos, Nst, Lst
            INTEGER :: U, stat
            CHARACTER(len=1) :: C
            CHARACTER(len=128) :: num
            LOGICAL :: in_num, num_done


            CALL OPEN_FILE_RD(TRIM(Stations_fname), file_in_id)
            CALL LOGGER("Responses will be extracted from "//TRIM(Stations_fname)&
                //" to "//TRIM(fout))
            CALL CREATE_EMPTY_FILE(TRIM(fout))
            CALL OPEN_FILE_RW(TRIM(fout), file_out_id)
            U=OPEN_FOR_READ(TRIM(Stations_list))
            Ipos=1
            in_num=.FALSE.
            num_done=.FALSE.
            Lst=0
            DO
                READ(U,FMT='(A1)', IOSTAT=stat, ADVANCE='NO') C
                IF (SCAN(C,"0123456789")==0) THEN
                    IF (in_num) THEN
                        in_num=.FALSE.
                        READ(num(1:Ipos-1),*) Nst
                        num_done=.TRUE.
                    ENDIF
                    Ipos=1
                ELSE
                    num_done=.FALSE.
                    in_num=.TRUE.
                    num(Ipos:Ipos)=C
                    Ipos=Ipos+1
                ENDIF
                IF (num_done) THEN
                    Lst=Lst+1
                    CALL COPY_STATION(file_in_id, file_out_id, Nst)
                    num_done=.FALSE.
                ENDIF
                IF (stat==iostat_end) EXIT
            ENDDO
            CLOSE(U)
            CALL PRINTF_LOG("Number of extracted stations: ", Lst)
            CALL FINALIZE_WORK_WITH_FILE(file_in_id)
            CALL FINALIZE_WORK_WITH_FILE(file_out_id)
        ENDSUBROUTINE


        SUBROUTINE EXTRACT_STATIONS_BY_FILE(Stations_fname, Stations_list, fout)
            CHARACTER(len=*), INTENT(IN) :: Stations_fname, Stations_list
            CHARACTER(len=*), INTENT(IN) :: fout
            INTEGER(HID_T) :: file_in_id
            INTEGER(HID_T) :: file_out_id
            INTEGER ::  Lst, I, J
            INTEGER :: U, stat
            REAL(DP), ALLOCATABLE :: st_coords(:,:)
            INTEGER, ALLOCATABLE :: Station_num(:)
            INTEGER, ALLOCATABLE :: Base_stations(:)
            REAL(DP) :: coords(3)
            CALL GET_COORDS_FOR_ALL_STATIONS(Stations_fname, st_coords, Station_num)
            CALL GET_BASE_STATIONS(Stations_fname, Base_stations)

            CALL OPEN_FILE_RD(TRIM(Stations_fname), file_in_id)
            CALL LOGGER("Responses will be extracted from "//TRIM(Stations_fname)&
                //" to "//TRIM(fout))
            CALL CREATE_EMPTY_FILE(TRIM(fout))
            CALL OPEN_FILE_RW(TRIM(fout), file_out_id)

            U=OPEN_FOR_READ(TRIM(Stations_list))
            Lst=0
            DO
                READ(U,FMT=*, IOSTAT=stat) coords
                COORDS_LOOP: DO I=1, SIZE(st_coords,2)
                    IF (ALL(EQ_REALS(coords, st_coords(:,I)))) THEN
                        CALL COPY_STATION(file_in_id, file_out_id, Station_num(I))
                        Lst=Lst+1
                        coords=HUGE(R_ONE)
                       EXIT COORDS_LOOP
                    ENDIF
                ENDDO COORDS_LOOP
               IF (stat==iostat_end) EXIT
            ENDDO
            CLOSE(U)
            CALL PRINTF_LOG("Number of extracted stations: ", Lst)

            IF (ALLOCATED(Base_stations)) THEN
                DO J=1, SIZE(Base_stations)
                   CALL ADD_STATION_ONLY_COORDS(file_out_id,&
                       Base_stations(J),&
                       st_coords(:, Base_stations(J)))
                ENDDO
            ENDIF
            

            CALL FINALIZE_WORK_WITH_FILE(file_in_id)
            CALL FINALIZE_WORK_WITH_FILE(file_out_id)
        ENDSUBROUTINE
        
        SUBROUTINE REMOVE_STATIONS_BY_FILE(Stations_fname, Stations_list, fout)
            CHARACTER(len=*), INTENT(IN) :: Stations_fname, Stations_list
            CHARACTER(len=*), INTENT(IN) :: fout
            INTEGER(HID_T) :: file_in_id
            INTEGER(HID_T) :: file_out_id
            INTEGER ::  Lst, I, J
            INTEGER :: U, stat
            REAL(DP), ALLOCATABLE :: st_coords(:,:)
            INTEGER, ALLOCATABLE :: Station_num(:)
            INTEGER, ALLOCATABLE :: Base_stations(:)
            LOGICAL, ALLOCATABLE :: keep_st(:)
            REAL(DP) :: coords(3), d
            REAL(DP), PARAMETER :: RM_TH=0.01_DP
            CALL GET_COORDS_FOR_ALL_STATIONS(Stations_fname, st_coords, Station_num)
            ALLOCATE(keep_st(SIZE(st_coords, 2)))
            keep_st=.TRUE.
            CALL GET_BASE_STATIONS(Stations_fname, Base_stations)
            CALL OPEN_FILE_RD(TRIM(Stations_fname), file_in_id)
            CALL LOGGER("Responses will be extracted from "//TRIM(Stations_fname)&
                //" to "//TRIM(fout))
            CALL CREATE_EMPTY_FILE(TRIM(fout))
            CALL OPEN_FILE_RW(TRIM(fout), file_out_id)

            U=OPEN_FOR_READ(TRIM(Stations_list))
            DO
                READ(U,FMT=*, IOSTAT=stat) coords
                COORDS_LOOP: DO I=1, SIZE(st_coords,2)
                    d=SQRT(SUM((coords-st_coords(:, I))**2))
                    IF (d < RM_TH) THEN
                        keep_st(I)=.FALSE.
                        coords=HUGE(R_ONE)
                       EXIT COORDS_LOOP
                    ENDIF
                ENDDO COORDS_LOOP
               IF (stat==iostat_end) EXIT
            ENDDO
            CLOSE(U)

            Lst=0
            DO I=1, SIZE(st_coords,2)
                IF (keep_st(I)) THEN
                    Lst=Lst+1
                    CALL COPY_STATION(file_in_id, file_out_id, Station_num(I))
                ENDIF
            ENDDO
            CALL PRINTF_LOG("Original number of  stations: ", &
                SIZE(st_coords,2))
            CALL PRINTF_LOG("Number of extracted stations: ", Lst)

            IF (ALLOCATED(Base_stations)) THEN
                DO J=1, SIZE(Base_stations)
                   CALL ADD_STATION_ONLY_COORDS(file_out_id,&
                       Base_stations(J),&
                       st_coords(:, Base_stations(J)))
                ENDDO
            ENDIF
            

            CALL FINALIZE_WORK_WITH_FILE(file_in_id)
            CALL FINALIZE_WORK_WITH_FILE(file_out_id)
        ENDSUBROUTINE

        SUBROUTINE LOAD_TOTAL_FIELD(file_id, cmp, F)
            INTEGER(HID_T), INTENT(IN) :: file_id
            CHARACTER(len=*), INTENT(IN) :: cmp
            COMPLEX(DP), INTENT(INOUT) :: F(:,:)
            COMPLEX(DP)  :: Fa(SIZE(F,2)), Fn(SIZE(F,2))
            CHARACTER(len=4) :: cmp_a, cmp_n
            CHARACTER(len=*), PARAMETER :: F_cmp(3)=['_x', '_y', '_z'];
            INTEGER :: I
            DO I=1, 3
                cmp_a=cmp(1:1)//'t'//F_cmp(I)
                IF (OBJECT_EXISTS(file_id, Re_prefix//cmp_a)) THEN
                    CALL READ_ARRAY(file_id, cmp_a, Fa)
                    F(I,:)=Fa
                ELSE
                    cmp_a=cmp(1:1)//'a'//F_cmp(I)
                    cmp_n=cmp(1:1)//'n'//F_cmp(I)
                    CALL READ_ARRAY(file_id, cmp_a, Fa)
                    CALL READ_ARRAY(file_id, cmp_n, Fn)
                    F(I,:)=Fa+Fn
                ENDIF
            ENDDO
        ENDSUBROUTINE 

        FUNCTION GET_FILE_TYPE (fname) RESULT(RES)
            CHARACTER(len=*), INTENT(IN) :: fname
            INTEGER :: RES
            INTEGER :: L
            RES=-1
            L=LEN_TRIM(fname)
            
            IF (fname(L-2:L)==".h5") THEN
                RES=1
            ELSEIF (fname(L-3:L)==".bin") THEN
                RES=2
            ELSEIF (fname(L-3:L)==".dat") THEN
                RES=3
            ELSE
                CALL LOGGER_ERROR("Unsupported suffix of file: "//TRIM(fname))
                CALL LOGGER_ERROR("Supported suffixes are: .h5, .bin, .dat")
            ENDIF
        ENDFUNCTION

        SUBROUTINE SET_UNCRT_FOR_Z_OBS(Z, level, W)
            COMPLEX(DP), INTENT(IN) :: Z(2,2)
            REAL(DP), INTENT(IN) :: level
            REAL(DP), INTENT(INOUT) :: W(2,2)
            INTEGER :: I, J
            REAL(DP) :: q
            DO I=1, 2
                DO J=1,2
                    q=ABS(Z(I,J))*level
                    W(I, J)=MAX(W(I,J), q)
                ENDDO
                W(I, :)=MAXVAL(W(I,:))
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE SET_UNCRT_FOR_W_OBS( level, W)
            REAL(DP), INTENT(IN) :: level
            REAL(DP), INTENT(INOUT) :: W(1,2)
            INTEGER :: I
            DO I=1, SIZE(W,2)
                W(1,I)=MAX(W(1,I), level)
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE GET_UNCRT_FOR_CMPLX_TENSOR(Z, level, ntp, U)
            COMPLEX(DP), INTENT(IN) :: Z(:,:)
            REAL(DP), INTENT(IN) :: level
            LOGICAL, INTENT(IN) :: ntp
            REAL(DP), INTENT(OUT) :: U(:,:)
            INTEGER :: I
            IF (ntp .eqv. REALATIVE_NOISE) THEN
                U=ABS(Z)*level
            ELSE
                U=R_ONE
                U=U*level
            ENDIF
            DO I=1, SIZE(U,1)
                U(I,:)=MAXVAL(U(I,:))
            ENDDO
        ENDSUBROUTINE


        SUBROUTINE GET_UNCRT_FOR_REAL_TENSOR(R, level, ntp, U)
            REAL(DP), INTENT(IN) :: R(:,:)
            REAL(DP), INTENT(IN) :: level
            LOGICAL, INTENT(IN) :: ntp
            REAL(DP), INTENT(OUT) :: U(:,:)
            INTEGER :: I
            IF (ntp .eqv. REALATIVE_NOISE) THEN
                U=ABS(R)*level
            ELSE
                U=R_ONE
                U=U*level
            ENDIF
            DO I=1, SIZE(U,1)
                U(I,:)=MAXVAL(U(I,:))
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE ADD_GAUSSIAN_NOISE_COMPLEX_ARRAY(Z, level, ntp, W)
            COMPLEX(DP), INTENT(INOUT) :: Z(:,:)
            REAL(DP), INTENT(IN) :: level
            COMPLEX(DP) :: Q
            LOGICAL, INTENT(IN) :: ntp
            REAL(DP), INTENT(INOUT) :: W(:,:)
            INTEGER :: I, J
            IF (level<0)  THEN
                CALL GET_UNCRT_FOR_CMPLX_TENSOR(Z, default_noise, ntp, W)
                RETURN
            ELSE
                CALL GET_UNCRT_FOR_CMPLX_TENSOR(Z, level, ntp, W)
            ENDIF

            IF (ntp .EQV.  REALATIVE_NOISE) THEN
                DO I=1, SIZE(Z,2)
                    DO J=1, SIZE(Z,1)
                        CALL GET_GAUSSIAN_NOISE_COMPLEX(Z(J,I), &
                            level, Q)
                        Z(J,I)=Z(J,I)+Q
                    ENDDO
                ENDDO
            ELSE
                DO I=1, SIZE(Z,2)
                    DO J=1, SIZE(Z,1)
                        CALL GET_GAUSSIAN_NOISE_COMPLEX(C_ONE, &
                            level, Q)
                        Z(J,I)=Z(J,I)+Q
                    ENDDO
                ENDDO
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE ADD_GAUSSIAN_NOISE_REAL_ARRAY(R, level, ntp, W)
            REAL(DP), INTENT(INOUT) :: R(:,:)
            REAL(DP), INTENT(IN) :: level
            LOGICAL, INTENT(IN) :: ntp
            REAL(DP), INTENT(INOUT) :: W(:,:)
            REAL(DP) :: Q
            INTEGER :: I, J
            IF (level<0)  THEN
                CALL GET_UNCRT_FOR_REAL_TENSOR(R, default_noise, ntp, W)
                RETURN
            ELSE
                CALL GET_UNCRT_FOR_REAL_TENSOR(R, level, ntp, W)
            ENDIF
            IF (level<0) RETURN
            IF (ntp .EQV.  REALATIVE_NOISE) THEN
                DO I=1, SIZE(R,2)
                    DO J=1, SIZE(R,1)
                        CALL GET_GAUSSIAN_NOISE_REAL(R(J,I), &
                            level, Q)
                        R(J,I)=R(J,I)+Q
                    ENDDO
                ENDDO
            ELSE
                DO I=1, SIZE(R,2)
                    DO J=1, SIZE(R,1)
                        CALL GET_GAUSSIAN_NOISE_REAL(R_ONE, &
                            level, Q)
                        R(J,I)=R(J,I)+Q
                    ENDDO
                ENDDO
            ENDIF
        ENDSUBROUTINE


        SUBROUTINE GET_GAUSSIAN_NOISE_COMPLEX(Z, level, Q)
            COMPLEX(DP), INTENT(IN) :: Z
            REAL(DP), INTENT(IN) :: level
            COMPLEX(DP), INTENT(OUT) :: Q
            REAL(DP) :: sigma, U1, U2, ZL
            Q=SQRT(HUGE(U1))
            ZL=ABS(Z)*level
            sigma=ZL/SQRT(R_TWO)!/R_THREE
            U1=sigma*R_THREE
            U2=sigma*R_THREE
            DO WHILE( ABS(Q)> ZL ) 
                CALL GET_BOX_MULLER_GAUSSIAN_NOISE(R_ZERO, sigma, U1, U2)
                Q=CMPLX(U1, U2, DP)
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE GET_GAUSSIAN_NOISE_REAL(X, level, Q)
            REAL(DP), INTENT(IN) :: X
            REAL(DP), INTENT(IN) :: level
            REAL(DP), INTENT(OUT) :: Q
            REAL(DP) :: sigma, U1, U2, ZL
            Q=SQRT(HUGE(U1))
            ZL=ABS(X)*level
            sigma=ZL/R_THREE
            DO WHILE( ABS(Q)> ZL ) 
                CALL GET_BOX_MULLER_GAUSSIAN_NOISE(R_ZERO, sigma, U1, U2)
                Q=U1
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE GET_BOX_MULLER_GAUSSIAN_NOISE(mu, sigma, V1, V2)
            REAL(DP), INTENT(IN) :: mu, sigma
            REAL(DP), INTENT(OUT) :: V1, V2
            REAL(DP) :: U1, U2, mag
            REAL(DP), PARAMETER :: PI2=R_TWO*PI
            CALL RANDOM_NUMBER(U1)
            CALL RANDOM_NUMBER(U2)
            DO WHILE (U1< TINY(U1))
                CALL RANDOM_NUMBER(U1)
                CALL RANDOM_NUMBER(U2)
            ENDDO

            mag=sigma*SQRT(-2.0_DP*LOG(U1))
            V1=mag*COS(PI2*U2)+mu
            V2=mag*SIN(PI2*U2)+mu
        ENDSUBROUTINE

    SUBROUTINE SET_UNCERTAINTY_TH(Rtp, prms)
        INTEGER, INTENT(IN) :: Rtp
        TYPE(CONVERTATION_PARAMS_TYPE), INTENT(INOUT) :: prms
        IF (prms%un >R_ZERO ) RETURN
        SELECTCASE (Rtp)
            CASE (Impedance_Tensor) 
                prms%un=DEFAULT_Z_UN
            CASE (Tipper)
                prms%un=DEFAULT_W_UN
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE PARSE_ARGS_FOR_CNV(Nshift, Rtp, edi_files, fout, prms)
        INTEGER , INTENT(IN) :: Nshift
        INTEGER, INTENT(OUT) :: Rtp
        CHARACTER(len=*), ALLOCATABLE, INTENT(OUT) :: edi_files(:)
        CHARACTER(len=:), ALLOCATABLE,  INTENT(OUT) :: fout
        TYPE(CONVERTATION_PARAMS_TYPE), INTENT(OUT) :: prms
        INTEGER :: I, J, N, Nin
        CHARACTER(len=1024) :: arg
        CHARACTER(len=1024), ALLOCATABLE :: tmp(:)
        N=COMMAND_ARGUMENT_COUNT()
        I=Nshift+1
        prms%sc=R_ONE
        Rtp=IMPEDANCE_TENSOR
        DO WHILE( I<=N)
                CALL GET_COMMAND_ARGUMENT(I, arg)
                SELECTCASE (TRIM(arg))
                CASE(flag_output)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: fout)
                    fout=TRIM(arg)
                 CASE(flag_input)
                     ALLOCATE(tmp(I+1:N))
                     Nin=0
                     READ_INPUT: DO J=I+1, N
                         CALL GET_COMMAND_ARGUMENT(J, arg)
                         IF (arg(1:2)=='--')EXIT READ_INPUT
                         tmp(J)=TRIM(arg)
                         Nin=Nin+1
                     ENDDO READ_INPUT
                     ALLOCATE(edi_files(Nin))
                     edi_files=tmp(I+1:I+Nin)
                     DEALLOCATE(tmp)
                     I=J-1
                 CASE (flag_proj)
                        I=I+1
                        CALL READ_PROJECTION(I, prms%PROJ)
                 CASE (flag_unit)
                        I=I+1
                         CALL GET_COMMAND_ARGUMENT(I, arg)
                         IF (arg==units_si) THEN
                             prms%sc=R_ONE
                         ELSEIF (arg==units_field) THEN
                             prms%sc=Field2SI
                             CALL LOGGER('Input will be treated as in "field" units')
                         ELSE
                             CALL LOGGER("Unknown units in the input")
                             CALL FINALIZE_GEMMIE()
                             STOP
                         ENDIF
                 CASE (flag_conj)
                     prms%conj=.TRUE.
                 CASE (flag_neg)
                     prms%neg=.TRUE.
                 CASE (flag_var)
                     prms%var_as_err=.TRUE.
                 CASE (flag_ign_rot)
                     prms%ignore_rot=.TRUE.
                 CASE (flag_ign_err)
                     prms%ignore_err_data=.TRUE.
                 CASE (flag_resp_w)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%weight
                 CASE (flag_un_l)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%un
                 CASE (flag_period_rng)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%freq_rng(2)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%freq_rng(1)
                     prms%freq_rng=R_ONE/prms%freq_rng
                 CASE (flag_period_step)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%step_freq
                 CASE (flag_rot)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%coords_rot
                     prms%coords_rot=prms%coords_rot*PI/180.0_DP
                 CASE (flag_shift)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%coords_shift(1)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%coords_shift(2)
                 CASE (flag_err_max)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%error_max
                 CASE (flag_uncrt_remove)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%max_err_th
                 CASE (flag_val_remove)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%max_val_th
                 CASE (flag_freqs_out)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     CALL READ_FREQUNCIES_FROM_TXT(arg, &
                        prms%freqs_out)
                 CASE (flag_x_bnd)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%x_bnd(1)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%x_bnd(2)
                 CASE (flag_y_bnd)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%y_bnd(1)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) prms%y_bnd(2)

                CASE (flag_extra)
                    I=I+1
                    CALL READ_DP_LIST_TO_ARR(I, prms%extra)
                 CASE ("--"//Impedance_tensor_nm)
                     Rtp=Impedance_Tensor
                 CASE ("--"//Tipper_nm)
                     Rtp=Tipper
                 CASE DEFAULT
                     CALL LOGGER("The unknown flag: "//TRIM(arg)//" will be ignored")
         ENDSELECT
            I=I+1
        ENDDO
        CALL SET_UNCERTAINTY_TH(Rtp, prms)
    ENDSUBROUTINE

    SUBROUTINE READ_PROJECTION(Nshift, PROJ)
        INTEGER, INTENT(INOUT) :: Nshift
        TYPE(PROJ_SUB), INTENT(OUT) :: PROJ
        CHARACTER(len=4096) :: pr_type
        REAL(DP) :: R, theta1, theta2, theta0, phi0, k0
        CALL GET_COMMAND_ARGUMENT(Nshift, pr_type)
        IF (TRIM(pr_type)==proj_lcc ) THEN 
            CALL READ_LCC_PARAMS(Nshift, R, theta1, theta2, theta0, phi0, PROJ%proj_cmd)
            CALL PREPARE_SUB_PROJ_LCC(R, theta1, theta2, theta0, phi0, PROJ)
        ELSEIF (TRIM(pr_type)==proj_tm) THEN
            CALL READ_TM_PARAMS(Nshift, R, theta0, phi0, k0, PROJ%proj_cmd)
            CALL PREPARE_SUB_PROJ_TM(R, theta0, phi0, k0, PROJ)
        ELSE
#ifdef USE_PROJ8
            CALL LOGGER(" USE PROJ with following input "//TRIM(pr_type))
            CALL PREPARE_SUB_PROJ_BY_PROJ8(TRIM(pr_type), PROJ )
#else
            CALL LOGGER(" Only Lambert Conform Conic and Transverse Mercator projections are supported right now")
            CALL FINALIZE_GEMMIE()
            STOP
#endif
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE READ_LCC_PARAMS(Nshift, R, theta1, theta2, theta0, phi0, proj_cmd)
        INTEGER, INTENT(INOUT) :: Nshift
        REAL(DP), INTENT(OUT) :: R, theta1, theta2, theta0, phi0
        CHARACTER(len=:), ALLOCATABLE, INTENT(INOUT) :: proj_cmd
        CHARACTER(len=1024) :: arg
        INTEGER :: L, I
        CHARACTER(len=*), PARAMETER:: Type_nm='"Type"'
        CHARACTER(len=*), PARAMETER:: Rad_nm='"Radius"'
        CHARACTER(len=*), PARAMETER:: Theta1_nm='"Theta1"'
        CHARACTER(len=*), PARAMETER:: Theta2_nm='"Theta2"'
        CHARACTER(len=*), PARAMETER:: Theta0_nm='"Theta0"'
        CHARACTER(len=*), PARAMETER:: Phi0_nm='"Phi0"'
        INTEGER, PARAMETER :: LL=LEN(Type_nm)+LEN(Rad_nm)+ &
           LEN(Theta0_nm)+LEN(Theta1_nm)+LEN(Theta2_nm)+ LEN(Phi0_nm)+20
        
        CALL GET_COMMAND_ARGUMENT(Nshift+1, arg)
        READ (arg, *) R
        CALL GET_COMMAND_ARGUMENT(Nshift+2, arg)
        READ (arg, *) theta1
        CALL GET_COMMAND_ARGUMENT(Nshift+3, arg)
        READ (arg, *) theta2

        CALL GET_COMMAND_ARGUMENT(Nshift+4, arg)
        READ (arg, *) theta0
        CALL GET_COMMAND_ARGUMENT(Nshift+5, arg)
        READ (arg, *) phi0
        L=LL
        DO I=Nshift, Nshift+4
            CALL GET_COMMAND_ARGUMENT(I, arg)
            L=L+LEN_TRIM(arg)+1
        ENDDO
        ALLOCATE(CHARACTER(len=L)::proj_cmd)

        proj_cmd="{ "//Type_nm//': "lcc",'
        CALL GET_COMMAND_ARGUMENT(Nshift+1, arg)
        proj_cmd=TRIM(proj_cmd)//' '//Rad_nm//": "//TRIM(arg)//","
        CALL GET_COMMAND_ARGUMENT(Nshift+2, arg)
        proj_cmd=TRIM(proj_cmd)//' '//Theta1_nm//": "//TRIM(arg)//","
        CALL GET_COMMAND_ARGUMENT(Nshift+3, arg)
        proj_cmd=TRIM(proj_cmd)//' '//Theta2_nm//": "//TRIM(arg)//","
        CALL GET_COMMAND_ARGUMENT(Nshift+4, arg)
        proj_cmd=TRIM(proj_cmd)//' '//Theta0_nm//": "//TRIM(arg)//","
        CALL GET_COMMAND_ARGUMENT(Nshift+5, arg)
        proj_cmd=TRIM(proj_cmd)//' '//Phi0_nm//": "//TRIM(arg)//" }"

        Nshift=Nshift+5
        theta0=DEG2RAD(theta0)
        theta1=DEG2RAD(theta1)
        theta2=DEG2RAD(theta2)
        phi0=DEG2RAD(phi0)
    ENDSUBROUTINE

    SUBROUTINE READ_TM_PARAMS(Nshift,R,  theta0, phi0, k0, proj_cmd)
        INTEGER, INTENT(INOUT) :: Nshift
        REAL(DP), INTENT(OUT) :: R, theta0, phi0, k0
        CHARACTER(len=:), ALLOCATABLE, INTENT(INOUT) :: proj_cmd
        CHARACTER(len=1024) :: arg

        CHARACTER(len=*), PARAMETER:: Type_nm='"Type"'
        CHARACTER(len=*), PARAMETER:: Rad_nm='"Radius"'
        CHARACTER(len=*), PARAMETER:: Theta0_nm='"Theta0"'
        CHARACTER(len=*), PARAMETER:: Phi0_nm='"Phi0"'
        CHARACTER(len=*), PARAMETER:: K0_nm=' "k0" :1'
        INTEGER, PARAMETER :: LL=LEN(Type_nm)+LEN(Rad_nm)+LEN(Theta0_nm)+ &
            LEN(Phi0_nm)+LEN(K0_nm)+20

        INTEGER :: L, I
        CALL GET_COMMAND_ARGUMENT(Nshift+1, arg)
        READ (arg, *) R
        CALL GET_COMMAND_ARGUMENT(Nshift+2, arg)
        READ (arg, *) theta0
        CALL GET_COMMAND_ARGUMENT(Nshift+3, arg)
        READ (arg, *) phi0
        k0=R_ONE
        theta0=DEG2RAD(theta0)
        phi0=DEG2RAD(phi0)
        L=LL
        DO I=Nshift, Nshift+3
            CALL GET_COMMAND_ARGUMENT(I, arg)
            L=L+LEN_TRIM(arg)+1
        ENDDO
        ALLOCATE(CHARACTER(len=L)::proj_cmd)
        proj_cmd="{ "//Type_nm//': "tm",'
        CALL GET_COMMAND_ARGUMENT(Nshift+1, arg)
        proj_cmd=TRIM(proj_cmd)//' '//Rad_nm//": "//TRIM(arg)//","
        CALL GET_COMMAND_ARGUMENT(Nshift+2, arg)
        proj_cmd=TRIM(proj_cmd)//' '//Theta0_nm//": "//TRIM(arg)//","
        CALL GET_COMMAND_ARGUMENT(Nshift+3, arg)
        proj_cmd=TRIM(proj_cmd)//' '//Phi0_nm//": "//TRIM(arg)//","
        proj_cmd=TRIM(proj_cmd)//K0_nm//" }"

        Nshift=Nshift+3
    ENDSUBROUTINE

    SUBROUTINE READ_FREQUNCIES_FROM_TXT(f_name, freqs)
        CHARACTER(len=*), INTENT(IN) :: f_name
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: freqs(:)
        INTEGER :: U, stat
        TYPE(VALS_LIST_REAL) :: f_list
        REAL(DP) :: f
        IF (ALLOCATED(freqs)) DEALLOCATE(freqs)
        U=OPEN_FOR_READ(TRIM(f_name))
        DO
            READ(U, FMT=*, IOSTAT=stat) f
            IF (stat==iostat_end) EXIT
            CALL ADD_TO_LIST(f_list, f)
        ENDDO
        CLOSE(U)
        CALL LIST_TO_ARRAY(f_list, freqs)
        CALL DELETE_LIST(f_list)
    ENDSUBROUTINE

        
    SUBROUTINE ADD_FREQ_TO_SET(f_list, val)
            TYPE(VALS_LIST_REAL), INTENT(INOUT) :: f_list
            REAL(DP), INTENT(IN) :: val
            TYPE(LIST_ELEM_REAL), POINTER  :: elem
            IF (f_list%N==0) THEN
                ALLOCATE(f_list%list)
                f_list%list%val=val
                f_list%list%next=>NULL()
                f_list%N=1
                RETURN
            ELSEIF (EQ_FREQS(f_list%list%val, val)) THEN
                RETURN
            ELSEIF (val < f_list%list%val) THEN
                ALLOCATE(elem)
                elem%next=>f_list%list
                elem%val=val
                f_list%list=>elem
                f_list%N=f_list%N+1
                RETURN
            ENDIF

            elem=>f_list%list
            DO WHILE (ASSOCIATED(elem))
                IF (EQ_FREQS(elem%val,  val)) RETURN
                IF (elem%val < val) THEN
                    IF (ASSOCIATED(elem%next)) THEN
                        IF (elem%next%val > val) THEN
                            CALL ADD_TO_LIST_NEXT(elem, val)
                            f_list%N=f_list%N+1
                            RETURN
                        ELSE
                            elem=>elem%next
                        ENDIF
                    ELSE
                        CALL ADD_TO_LIST_NEXT(elem, val)
                        f_list%N=f_list%N+1
                        RETURN
                    ENDIF
                ELSEIF (ASSOCIATED(elem%next)) THEN
                    elem=>elem%next
                ELSE
                    CALL ADD_TO_LIST_NEXT(elem, val)
                    f_list%N=f_list%N+1
                    RETURN
                ENDIF
            ENDDO
        ENDSUBROUTINE
   
        ELEMENTAL FUNCTION EQ_FREQS(f1, f2) RESULT(RES)
            REAL(DP),   INTENT(IN) ::f1, f2
            LOGICAL :: RES
            REAL(DP), PARAMETER :: FREQ_TH=1e-3_DP
            IF (ABS(f1) < TINY(f1) .AND. ABS(f2) <TINY(f2)) THEN
                RES=.TRUE.
            ELSEIF (ABS(f1/f2-1.0_C_DOUBLE)< FREQ_TH) THEN
                RES=.TRUE.
            ELSE
                RES=.FALSE.
            ENDIF
        ENDFUNCTION



    SUBROUTINE PARSE_ARGS_FOR_ADD_BY_COORDS(Nshift, Rtp, input_files, coords, fout, nl)
        INTEGER , INTENT(IN) :: Nshift
        INTEGER, INTENT(OUT) :: Rtp
        CHARACTER(len=*), ALLOCATABLE, INTENT(OUT) :: input_files(:,:)
        REAL(DP), ALLOCATABLE,  INTENT(OUT) :: coords(:,:)
        CHARACTER(len=:), ALLOCATABLE,  INTENT(OUT) :: fout
        REAL(DP), INTENT(OUT) :: nl
        INTEGER :: I, J, N, Nin
        CHARACTER(len=1024) :: arg
        CHARACTER(len=128), ALLOCATABLE :: tmp(:)
        N=COMMAND_ARGUMENT_COUNT()
        I=Nshift
        nl=-R_ONE
        Rtp=IMPEDANCE_TENSOR
        DO WHILE( I<=N)
            CALL GET_COMMAND_ARGUMENT(I, arg)
            SELECTCASE (TRIM(arg))
                CASE(flag_output)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: fout)
                    fout=TRIM(arg)
                 CASE(flag_input)
                     J=I
                     ALLOCATE(tmp(J+1:N))
                     Nin=0
                     READ_INPUT: DO
                         I=I+1 
                         IF (I>N) EXIT READ_INPUT 
                         CALL GET_COMMAND_ARGUMENT(I, arg)
                         IF (arg(1:2)=='--')EXIT READ_INPUT
                         tmp(I)=TRIM(arg)
                         I=I+1
                         CALL GET_COMMAND_ARGUMENT(I, arg)
                         IF (arg(1:2)=='--')EXIT READ_INPUT
                         tmp(I)=TRIM(arg)
                         Nin=Nin+1
                     ENDDO READ_INPUT

                     ALLOCATE(input_files(2, Nin))
                     input_files=RESHAPE(tmp(J+1:J+2*Nin),[2, Nin])
                     DEALLOCATE(tmp)
                     I=I-1
                 CASE (flag_coords_file)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    CALL LOAD_COORDS(TRIM(arg), coords)

                 CASE (flag_resp_nl)
                     I=I+1
                     CALL GET_COMMAND_ARGUMENT(I, arg)
                     READ(arg, *) nl
                 CASE ("--"//Impedance_tensor_nm)
                     Rtp=Impedance_Tensor
                 CASE ("--"//Tipper_nm)
                     Rtp=Tipper
                 CASE ("--"//Apparent_Resistivity_nm)
                     Rtp=Apparent_Resistivity
                 CASE ("--"//Impedance_Phase_nm)
                     Rtp=Impedance_Phase
                 CASE DEFAULT
                     CALL LOGGER("The unknown flag: "//TRIM(arg)//" will be ignored")
             ENDSELECT
            I=I+1
        ENDDO
        IF (.NOT. ALLOCATED(coords)) ALLOCATE(coords(3,0))
    ENDSUBROUTINE

    SUBROUTINE READ_DP_LIST_TO_ARR(Nstart, vals)
        INTEGER, INTENT(INOUT) :: Nstart
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: vals(:)
        CHARACTER(len=2) :: tmp
        CHARACTER(len=:), ALLOCATABLE :: str
        INTEGER :: L_a, N, Nargs, I, ML
        N=COMMAND_ARGUMENT_COUNT()
        Nargs=0
        ML=0
        DO I=Nstart, N 
            CALL GET_COMMAND_ARGUMENT(I, tmp, L_a)
            IF (tmp(1:2)== '--') EXIT
            Nargs=Nargs+1
            ML=MAX(L_a, ML)
        ENDDO
        IF (ALLOCATED(vals)) DEALLOCATE(vals)
        ALLOCATE(vals(Nargs))
        ALLOCATE(CHARACTER(len=ML) :: str)
        DO I=Nstart, Nstart+Nargs-1 
            CALL GET_COMMAND_ARGUMENT(I, str, L_a)
            READ(str(1:L_a), *) vals(I-Nstart+1)
        ENDDO
        Nstart=Nstart+Nargs-1
    ENDSUBROUTINE
    
ENDPROGRAM
