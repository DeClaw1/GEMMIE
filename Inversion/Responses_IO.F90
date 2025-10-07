MODULE RESPONSES_IO
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE CTL_TYPES_MODULE

    USE LOGGER_MODULE

    USE MPI_UTILITIES_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE RECEIVERS_UTILS_MODULE
    USE ARRAYS_UTILITIES
    USE ANGULAR_UTILITIES_MODULE
    USE RESPONSES_MODULE
    USE LISTS_UTILITIES
    USE LOAD_INPUT_MODULE
    USE SOURCES_MODULE
    IMPLICIT NONE
    PRIVATE


    CHARACTER(len=*), PARAMETER :: Station_nm="Site_"
    CHARACTER(len=*), PARAMETER :: Base_Station_nm="Base "//Station_nm(1:LEN(Station_nm)-1)
    CHARACTER(len=*), PARAMETER :: Station_name=Station_nm(1:LEN(Station_nm)-1)//" name"
    CHARACTER(len=*), PARAMETER :: Response_nm="Response_"
    CHARACTER(len=*), PARAMETER :: Response_kind_nm="Response_Type"
    CHARACTER(len=*), PARAMETER :: Value_nm="Value"
    CHARACTER(len=*), PARAMETER :: PROJ_nm="Projection"
    CHARACTER(len=*), PUBLIC,  PARAMETER :: Uncertainty_nm="Uncertainty"
    CHARACTER(len=*), PUBLIC,  PARAMETER :: Weight_nm="Weight"
    CHARACTER(len=*), PARAMETER :: Coordinates_nm="Coordinates"
    CHARACTER(len=*), PARAMETER :: Interp_coeffs_nm="Interpolation_Coefficients"
    CHARACTER(len=*), PARAMETER :: Frequency_nm="Frequency"
    CHARACTER(len=*), PARAMETER :: Angle_nm="Angle"
    CHARACTER(len=*), PUBLIC, PARAMETER :: D_E_nm="Distortion_Matix_E"


     CHARACTER(len=*), PUBLIC, PARAMETER :: Impedance_Tensor_nm="Impedance_Tensor"
     CHARACTER(len=*), PUBLIC, PARAMETER :: Intersite_Impedance_Tensor_nm="Intersite_Impedance_Tensor"
     CHARACTER(len=*), PUBLIC, PARAMETER :: Tipper_nm="Tipper"
     CHARACTER(len=*), PUBLIC, PARAMETER :: Horizontal_Electric_Tensor_nm="Horizontal_Electric_Tensor"
     CHARACTER(len=*), PUBLIC, PARAMETER :: Horizontal_Magnetic_Tensor_nm="Horizontal_Magnetic_Tensor"
     CHARACTER(len=*), PUBLIC, PARAMETER :: Generalized_Impedance_nm     ="Generalized_Impedance"
     CHARACTER(len=*), PUBLIC, PARAMETER :: Apparent_Resistivity_nm      ="Apparent_Resistivity"
     CHARACTER(len=*), PUBLIC, PARAMETER :: Impedance_Phase_nm           ="Impedance_Phase"
     CHARACTER(len=*), PUBLIC, PARAMETER :: Total_Electric_Field_nm      ="Total_Electric_Field"
     CHARACTER(len=*), PUBLIC, PARAMETER :: Total_Magnetic_Field_nm      ="Total_Magnetic_Field"
     CHARACTER(len=*), PUBLIC, PARAMETER :: C_response_nm                ="C_response"

     CHARACTER(len=*), PUBLIC, PARAMETER :: Mod_Electric_Field_nm      ="E_Field"
     CHARACTER(len=*), PUBLIC, PARAMETER :: Mod_Magnetic_Field_nm      ="H_Field"

    PUBLIC :: STORE_STATION_DATA, STORE_ALL_STATIONS
    PUBLIC :: ADD_STATION_DATA
    PUBLIC :: LOAD_ALL_STATIONS
    PUBLIC :: COPY_STATION
    PUBLIC :: GET_RESPONSE_NAME, GET_RESPONSE_KIND
    PUBLIC :: GET_COORDS_FOR_ALL_STATIONS, ADD_STATION_ONLY_COORDS
    PUBLIC :: GET_BASE_STATIONS
    PUBLIC :: GET_RESPONSES_FOR_ALL_STATIONS_BY_KIND, LOAD_ALL_STATIONS_FROM_FILE
    PUBLIC :: IS_REAL_VALUED
    CONTAINS

        SUBROUTINE STORE_ALL_STATIONS(Stations, mpi, fname)
            TYPE (STATION_TYPE), ALLOCATABLE, INTENT(IN) :: Stations(:)
            TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
            CHARACTER(len=*), INTENT(IN) :: fname
            INTEGER(HID_T) :: file_id
            INTEGER :: Ip, Ist
            CALL CREATE_EMPTY_FILE(fname, mpi)
            DO Ip=0, mpi%comm_size-1
                IF (mpi%me==Ip) THEN
                    IF (ALLOCATED(Stations)) THEN
                        CALL OPEN_FILE_RW(fname, file_id)
                        DO Ist=LBOUND(Stations,1), UBOUND(Stations,1)
                            CALL STORE_STATION_DATA(Stations(Ist), file_id )
                        ENDDO
                        CALL FINALIZE_WORK_WITH_FILE(file_id)
                    ENDIF
                ENDIF
                CALL BARRIER(mpi)
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE STORE_STATION_DATA(Station, file_id )
            TYPE (STATION_TYPE), INTENT(IN) :: Station
            INTEGER(HID_T), INTENT(IN) :: file_id        
            INTEGER(HID_T) :: st_id
            INTEGER :: I
            LOGICAL :: exst 
            st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, Station%N, exst)
            IF (.NOT. exst) THEN
                CALL CREATE_GROUP(file_id, Station_nm, Station%N, st_id)
                IF (.NOT. ALLOCATED(Station%st_name)) THEN
                    CALL ADD_ATTRIBUTE(st_id, Station_name , "Test_site")
                ELSE
                    CALL ADD_ATTRIBUTE(st_id, Station_name , Station%st_name)
                ENDIF
                CALL WRITE_ARRAY(Station%coords, Coordinates_nm, st_id)
                IF (ALLOCATED(Station%interp_coeffs)) THEN
                    CALL WRITE_ARRAY(Station%interp_coeffs, Interp_coeffs_nm, st_id)
                ENDIF
            ENDIF
            IF (ALLOCATED(Station%modelled_data)) THEN
                DO I=1, SIZE(Station%modelled_data)
                    CALL STORE_RESPONSES_DATA(st_id, I, &
                        Station%modelled_data(I))
                ENDDO
            ENDIF
            IF (ALLOCATED(Station%D_E)) THEN
                CALL WRITE_ARRAY(Station%D_E, D_E_nm, st_id)
            ENDIF
            CALL CLOSE_GROUP(st_id)
        ENDSUBROUTINE

        SUBROUTINE ADD_STATION_DATA(Station, file_id, W_balance )
            TYPE (STATION_TYPE), INTENT(IN) :: Station
            INTEGER(HID_T), INTENT(IN) :: file_id        
            REAL(DP), INTENT(IN), OPTIONAL :: W_balance
            INTEGER(HID_T) :: st_id
            REAL(DP) :: coords(3), W_b
            CHARACTER(len=LEN(Station_nm)+5) :: st_name
            INTEGER :: I
            LOGICAL :: exst 
            st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, Station%N, exst)
            IF (.NOT. exst) THEN
                CALL CREATE_GROUP(file_id, Station_nm, Station%N, st_id)
                IF (ALLOCATED(Station%st_name)) THEN
                    CALL ADD_ATTRIBUTE(st_id, Station_name , Station%st_name)
                ELSE
                    WRITE(st_name, '(I5)') Station%N
                    st_name=ADJUSTL(st_name)
                    st_name=Station_nm//st_name(1:5)
                    CALL ADD_ATTRIBUTE(st_id, Station_name , TRIM(st_name))
                ENDIF
                CALL WRITE_ARRAY(Station%coords, Coordinates_nm, st_id)
                IF (ALLOCATED(Station%proj_cmd)) THEN
                    CALL ADD_ATTRIBUTE(st_id, PROJ_nm , Station%proj_cmd)
                ELSE
                    CALL ADD_ATTRIBUTE(st_id, PROJ_nm , "UNKNOWN")
                ENDIF
            ELSE
                CALL READ_ARRAY(st_id, Coordinates_nm, coords)
                IF (.NOT. ALL(EQ_REALS(coords, Station%coords))) THEN
                    CALL GET_STATION_ID_BY_COORDS(Station, file_id, st_id)
                ENDIF
            ENDIF
            W_b=-R_ONE
            IF (PRESENT(W_balance)) W_b=W_balance
            IF (ALLOCATED(Station%obs_data)) THEN
                DO I=1, SIZE(Station%obs_data)
                    CALL ADD_RESPONSES_DATA_OBS(st_id, Station%obs_data(I), W_b)
                ENDDO
            ENDIF
            CALL CLOSE_GROUP(st_id)
        ENDSUBROUTINE

        SUBROUTINE GET_STATION_ID_BY_COORDS(Station, file_id, st_id)
            TYPE (STATION_TYPE), INTENT(IN) :: Station
            INTEGER(HID_T), INTENT(IN) :: file_id        
            INTEGER(HID_T), INTENT(OUT) :: st_id
            REAL(DP) :: st_coords(3)
            INTEGER :: min_st, max_st, st_num
            INTEGER :: Ist
            LOGICAL :: exst
            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(file_id, Station_nm, &
                min_st, max_st, st_num )
            DO Ist=min_st, max_st
                st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, Ist, exst)
                IF ( .NOT. exst ) CYCLE
                CALL READ_ARRAY(st_id, Coordinates_nm, st_coords)
                IF (ALL(EQ_REALS(st_coords, Station%coords))) THEN
                    RETURN
                ENDIF
            ENDDO
            CALL CREATE_GROUP(file_id, Station_nm, max_st+1, st_id)
            IF (ALLOCATED(Station%st_name)) THEN
                CALL ADD_ATTRIBUTE(st_id, Station_name , Station%st_name)
            ELSE
                CALL ADD_ATTRIBUTE(st_id, Station_name , "Test site")
            ENDIF
            IF (ALLOCATED(Station%proj_cmd)) THEN
                CALL ADD_ATTRIBUTE(st_id, PROJ_nm , Station%proj_cmd)
            ELSE
                CALL ADD_ATTRIBUTE(st_id, PROJ_nm , "UNKNOWN")
            ENDIF
            CALL WRITE_ARRAY(Station%coords, Coordinates_nm, st_id)
        ENDSUBROUTINE

        SUBROUTINE ADD_STATION_ONLY_COORDS(file_id, N, coords)
            INTEGER(HID_T), INTENT(IN) :: file_id        
            REAL(DP), INTENT(IN) :: coords(3)
            INTEGER, INTENT(IN) :: N
            INTEGER(HID_T) ::st_id
            REAL(DP) :: st_coords(3)
            LOGICAL :: exst
            st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, N, exst)
            IF (exst) THEN
                CALL READ_ARRAY(st_id, Coordinates_nm, st_coords)
                IF (ALL(EQ_REALS(st_coords, coords))) THEN
                    RETURN
                ELSE
                    CALL LOGGER_ERROR("Different coordinates for the same site")
                    CALL PRINTF_ERR("Site: ", N)
                    CALL PRINTF_ERR("Coordinates in caller: ", coords)
                    CALL PRINTF_ERR("Coordinates in file: ", st_coords)
                    CALL FINALIZE_LOGGER()
                    STOP 25
                ENDIF
            ELSE
                CALL CREATE_GROUP(file_id, Station_nm, N, st_id)
                CALL ADD_ATTRIBUTE(st_id, Station_name , "Test site")
                CALL WRITE_ARRAY(coords, Coordinates_nm, st_id)
                CALL CLOSE_GROUP(st_id)
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE COPY_STATION(fin_id, fout_id, N, M)
            INTEGER(HID_T), INTENT(IN) :: fin_id, fout_id
            INTEGER, INTENT(IN) :: N
            INTEGER, OPTIONAL, INTENT(IN) :: M
            CHARACTER(LEN=LEN(Station_nm)+128) :: st_name1
            CHARACTER(LEN=LEN(Station_nm)+128) :: st_name2
            CHARACTER(LEN=128) :: num
            WRITE(num, *)  N
            st_name1=Station_nm//ADJUSTL(num)
            IF (PRESENT(M)) THEN
                WRITE(num, *)  M
                st_name2=Station_nm//ADJUSTL(num)
                CALL COPY_GROUP(fin_id, fout_id, st_name1, st_name2)
            ELSE
                CALL COPY_GROUP(fin_id, fout_id, st_name1)
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE STORE_RESPONSES_DATA(st_id, Irp, resp)
            INTEGER(HID_T), INTENT(IN) :: st_id
            INTEGER, INTENT(IN) :: Irp       
            TYPE(RESPONSES_TYPE), INTENT(IN) :: resp
            INTEGER(HID_T) :: resp_id
            CHARACTER(len=128) :: resp_nm 
            INTEGER :: Nrp_min, Nrp_max, Nrp
            LOGICAL :: exst
            resp_id=GET_GROUP_ID_BY_TEMPLATE_N(st_id, Response_nm, Irp, exst)
            IF ( .NOT. exst) THEN
                CALL CREATE_GROUP(st_id, Response_nm, Irp, resp_id)
            ELSE
                CALL CLOSE_GROUP(resp_id)
                CALL GET_GROUPS_NUMBER_BY_TEMPLATE(st_id, Response_nm,&
                    Nrp_min, Nrp_max, Nrp )
                CALL CREATE_GROUP(st_id, Response_nm, Nrp_max+1, resp_id)
            ENDIF

            CALL ADD_ATTRIBUTE(resp_id, Frequency_nm, resp%freq)
            CALL GET_RESPONSE_NAME(resp%resp_kind, resp_nm)
            CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, TRIM(resp_nm))
            CALL WRITE_RESP_VAL(resp_id, resp%resp_kind, resp%val,resp%I_base)
            IF (ALLOCATED(resp%E_mod)) THEN
                CALL WRITE_ARRAY(resp%E_mod, Mod_Electric_Field_nm, resp_id)
            ENDIF
            IF (ALLOCATED(resp%H_mod)) THEN
                CALL WRITE_ARRAY(resp%H_mod, Mod_Magnetic_Field_nm, resp_id)
            ENDIF
            CALL CLOSE_GROUP(resp_id)
        ENDSUBROUTINE

        SUBROUTINE WRITE_RESP_VAL(resp_id, Rtp, val, I_base)
            INTEGER(HID_T), INTENT(IN) :: resp_id
            INTEGER, INTENT(IN) :: Rtp
            COMPLEX(DP), INTENT(IN) :: val(:,:)
            INTEGER, INTENT(IN) :: I_base

            SELECTCASE (Rtp)
                
                CASE(Impedance_Tensor, Generalized_Impedance)
                    CALL WRITE_ARRAY(val, Value_nm, resp_id)
                CASE(Tipper)
                    CALL WRITE_ARRAY(RESHAPE(val, [2]), Value_nm, resp_id)
                CASE(Intersite_Impedance_Tensor, Horizontal_Electric_Tensor, &
                        Horizontal_Magnetic_Tensor)
                    CALL ADD_BASE_STATION_ATTRIBUTE(resp_id, I_base)
                    CALL WRITE_ARRAY(val, Value_nm, resp_id)
                CASE (Total_Electric_Field, Total_Magnetic_Field)
                    CALL WRITE_ARRAY(RESHAPE(val, [3]), Value_nm, resp_id)
                CASE(Apparent_Resistivity, Impedance_Phase)
                    CALL WRITE_ARRAY(REAL(val, DP), Value_nm, resp_id)
                CASE(C_response)
                    CALL WRITE_ARRAY(RESHAPE(val, [1]), Value_nm, resp_id)
                CASE DEFAULT
                    CALL LOGGER_ERROR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__)
                STOP 25
            ENDSELECT
        ENDSUBROUTINE

        SUBROUTINE WRITE_UNCRT(resp_id, Rtp, W, nm)
            INTEGER(HID_T), INTENT(IN) :: resp_id
            INTEGER, INTENT(IN) :: Rtp
            REAL(DP), INTENT(IN) :: W(:,:)
            CHARACTER(len=*), INTENT(IN) :: nm

            SELECTCASE (Rtp)
                
                CASE(Impedance_Tensor, Generalized_Impedance)
                    CALL WRITE_ARRAY(W, nm, resp_id)
                CASE(Tipper)
                    CALL WRITE_ARRAY(RESHAPE(W,[2]), nm, resp_id)
                CASE(Intersite_Impedance_Tensor, Horizontal_Electric_Tensor, &
                        Horizontal_Magnetic_Tensor)
                    CALL WRITE_ARRAY(W, nm, resp_id)
                CASE (Total_Electric_Field, Total_Magnetic_Field)
                    CALL WRITE_ARRAY(RESHAPE(W,[3]), nm, resp_id)
                CASE(Apparent_Resistivity, Impedance_Phase)
                    CALL WRITE_ARRAY(W, nm, resp_id)
                CASE(C_response)
                    CALL WRITE_ARRAY(RESHAPE(W,[1]), nm, resp_id)
                CASE DEFAULT
                    CALL LOGGER_ERROR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__)
                STOP 25
            ENDSELECT
        ENDSUBROUTINE

        SUBROUTINE ADD_RESPONSES_DATA_OBS(st_id, resp, W_balance)
            INTEGER(HID_T), INTENT(IN) :: st_id
            TYPE(OBSERVED_RESPONSES), INTENT(IN) :: resp
            REAL(DP), INTENT(IN) :: W_balance
            INTEGER(HID_T) :: resp_id
            REAL(DP) :: W(SIZE(resp%W,1), SIZE(resp%W,2))
            INTEGER :: Nrp_min, Nrp_max, Nrp
            CHARACTER (len=128) :: resp_nm

            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(st_id, Response_nm,&
                Nrp_min, Nrp_max, Nrp )
            IF (Nrp==0) Nrp_max=0


            CALL CREATE_GROUP(st_id, Response_nm, Nrp_max+1, resp_id)

            CALL ADD_ATTRIBUTE(resp_id, Frequency_nm, resp%freq)
            CALL ADD_ATTRIBUTE(resp_id, Angle_nm, resp%angle)
            CALL GET_RESPONSE_NAME(resp%resp_kind, resp_nm)
            CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, TRIM(resp_nm))

            CALL WRITE_RESP_VAL(resp_id, resp%resp_kind, resp%val,resp%I_base)

            CALL WRITE_UNCRT(resp_id, resp%resp_kind, resp%W, Uncertainty_nm)
            IF (W_balance>=R_ZERO) THEN
                W=W_balance
                CALL WRITE_UNCRT(resp_id, resp%resp_kind, W, Weight_nm)
            ENDIF
            CALL CLOSE_GROUP(resp_id)
        ENDSUBROUTINE

        SUBROUTINE ADD_BASE_STATION_ATTRIBUTE(resp_id, N)
            INTEGER(HID_T), INTENT(IN) :: resp_id
            INTEGER, INTENT(IN) :: N
            CHARACTER(len=LEN(Station_nm)+20) :: str
            CHARACTER(len=20) :: num
            WRITE (num, *) N
            str=TRIM(Station_nm)//ADJUSTL(num)
            CALL ADD_ATTRIBUTE(resp_id, Base_Station_nm, TRIM(str))
        ENDSUBROUTINE
        
        SUBROUTINE LOAD_ALL_STATIONS(run_data, NIE_runs, mpi_inv, mpi_fwd,&
                Stations, Base_stations, Nrf, All_st_N)
            TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
            TYPE(NIE_RUN_DATA_TREE), POINTER, INTENT(INOUT) :: NIE_runs(:)
            TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi_inv, mpi_fwd
            TYPE (STATION_TYPE), ALLOCATABLE, INTENT(INOUT) :: Stations(:)
            INTEGER, ALLOCATABLE, INTENT(INOUT) ::  Base_stations(:)
            INTEGER, INTENT(OUT) :: Nrf
            INTEGER, ALLOCATABLE, INTENT(INOUT) :: ALL_st_N(:)

            TYPE (STATION_TYPE), ALLOCATABLE :: Stations0(:)
            TYPE(VALS_LIST_INTEGER32) :: loc_stations_lst
            INTEGER, ALLOCATABLE :: loc_stations_ind(:)
            TYPE(VALS_LIST_INTEGER32) :: all_stations_lst
            INTEGER, ALLOCATABLE ::  ubs(:)
            TYPE(VALS_LIST_REAL)  :: freqs_list
            TYPE(VALS_LIST_INTEGER32) :: bs_list
            INTEGER :: Ist

            
            CALL READ_ALL_NIE_RUN_INPUTS(run_data, mpi_inv, NIE_runs)

            CALL PREPARE_STATIONS_AT_SINGLE_PROCESS(run_data, NIE_runs, mpi_inv, Stations0, Nrf, &
                freqs_list, bs_list, loc_stations_lst, all_stations_lst)


            IF (mpi_fwd%comm_size>1) CALL GET_SUM(Nrf, mpi_fwd%comm)

            CALL PREPARE_SOURCES(freqs_list, mpi_fwd,  run_data)
            CALL PREPARE_BASE_STATIONS(bs_list, mpi_fwd,  Base_stations)

            IF (mpi_inv%master) THEN
                CALL LIST_TO_ARRAY(all_stations_lst, ALL_st_N)
                IF (ALLOCATED(Base_stations)) THEN
                    CALL CHECK_BASE_STATIONS_POSITIONS(All_st_N, &
                        Base_stations, ubs )
                    IF (ALLOCATED(ubs)) THEN
                        CALL PRINTF_ERR("The  positions are unknown for base sites: ", ubs)
                        CALL FINALIZE_LOGGER()
                        CALL FINALIZE_WORK_WITH_HDF5()
                        STOP 33
                    ENDIF
                ENDIF
                CALL DELETE_LIST(all_stations_lst)
            ENDIF

            IF (loc_stations_lst%N>0) THEN
                CALL LIST_TO_ARRAY(loc_stations_lst, loc_stations_ind)
                IF (ALLOCATED(Stations)) DEALLOCATE(Stations)
                ALLOCATE(Stations(1:loc_stations_lst%N))
                DO Ist=1, loc_stations_lst%N
                    Stations(Ist)=Stations0(loc_stations_ind(Ist))
                ENDDO
            ENDIF
            
            
            CALL DELETE_LIST(loc_stations_lst)
            CALL DELETE_LIST(freqs_list)
            CALL DELETE_LIST(bs_list)
        ENDSUBROUTINE


        SUBROUTINE PREPARE_STATIONS_AT_SINGLE_PROCESS(run_data, NIE_runs, mpi, Stations, Nrf, &
                freqs_list, bs_list, loc_stations_lst, all_stations_lst)
            TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
            TYPE(NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
            TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
            TYPE (STATION_TYPE), ALLOCATABLE, INTENT(INOUT) :: Stations(:)
            INTEGER, INTENT(OUT) :: Nrf
            TYPE(VALS_LIST_REAL), INTENT(INOUT)  :: freqs_list
            TYPE(VALS_LIST_INTEGER32), INTENT(INOUT) :: bs_list
            TYPE(VALS_LIST_INTEGER32), INTENT(INOUT) :: loc_stations_lst
            TYPE(VALS_LIST_INTEGER32), INTENT(INOUT) :: all_stations_lst

            INTEGER(kind=c_int8_t), POINTER :: ptr(:)
            INTEGER(HID_T) :: file_id, st_id
            INTEGER :: Nst, Nst_min, Nst_max, Ist, Jst
            LOGICAL :: exists, load_resp

            CALL OPEN_FILE_BY_IMAGE_RD_MPI(run_data%inv_input%obs_responses, mpi, file_id, ptr)
            Nrf=0
            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(file_id, Station_nm,&
                Nst_min, Nst_max, Nst )

            IF (Nst>0) THEN
                ALLOCATE(Stations(Nst))
                Jst=1
                DO Ist=Nst_min, Nst_max
                    st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, Ist, exists)
                    IF (exists) THEN
                        IF (mpi%master) THEN
                            CALL ADD_TO_LIST_SORTED(all_stations_lst, Ist)
                        ENDIF
                        CALL LOAD_STATION_POSITION(run_data, NIE_runs, st_id,  Ist, Stations(Jst), load_resp )
                        IF (load_resp) THEN
                            CALL ADD_TO_LIST_SORTED(loc_stations_lst, Jst)
                            CALL LOAD_STATION(st_id,  Stations(Jst), freqs_list, bs_list, Nrf)
                        ELSEIF(mpi%master) THEN
                            CALL LOAD_FREQ_AND_BS_DATA(st_id, freqs_list, bs_list)
                        ENDIF
                        Jst=Jst+1
                        CALL CLOSE_GROUP(st_id)
                    ENDIF
                ENDDO
            ELSEIF (ALLOCATED(Stations)) THEN
                DEALLOCATE(Stations)
            ENDIF
            CALL FINALIZE_WORK_WITH_FILE(file_id)
            DEALLOCATE(ptr)
        ENDSUBROUTINE

        SUBROUTINE LOAD_STATION_POSITION(run_data, NIE_runs, st_id,  Ist, Station, load_resp )
            TYPE(RUN_INPUT), INTENT(IN) :: run_data
            TYPE(NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
            INTEGER(HID_T), INTENT(IN) ::  st_id
            INTEGER, INTENT(IN) ::  Ist
            TYPE (STATION_TYPE),  INTENT(INOUT) :: Station
            LOGICAL, INTENT(OUT) ::  load_resp
            INTEGER :: Nshifts

            Station%N=Ist
            Nshifts=1
            IF (ALLOCATED(run_data%Cart_recvs))  Nshifts=SIZE(run_data%Cart_recvs%xshifts)
            CALL READ_ARRAY(st_id, Coordinates_nm, Station%coords)
            CALL GET_RECV_GRID_POSITION(run_data, Station%coords, &
                Station%grid_coords(:,1), load_resp)
            IF (run_data%inv_input%interp_recv) THEN
                ALLOCATE(Station%interp_coeffs(Nshifts, NESTED_DEPTH_MAX))
            ENDIF
            Station%at_proc(1)=load_resp
            IF (load_resp) THEN
                IF (run_data%inv_input%interp_recv) THEN
                    CALL GET_INV_RAD_INTERP_COEFFS(run_data, &
                        Station%coords, &
                        Station%grid_coords(:,1), & 
                        Station%interp_coeffs(:,1))
                ENDIF
            ENDIF
            CALL LOAD_NIE_PART(NIE_runs, 2, Station, load_resp)
        ENDSUBROUTINE

        RECURSIVE SUBROUTINE LOAD_NIE_PART(NIE_runs, Idepth, Station, load_resp)
            TYPE(NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
            INTEGER, INTENT(IN) :: Idepth
            TYPE (STATION_TYPE),  INTENT(INOUT) :: Station
            LOGICAL, INTENT(INOUT) :: load_resp

            INTEGER :: I_n
            LOGICAL :: at_proc

            IF ( Idepth>NESTED_DEPTH_MAX) RETURN
            IF ( .NOT. ASSOCIATED(NIE_runs)) RETURN
            Station%at_proc(Idepth)=.FALSE.
            Station%N_NIE=Idepth
            Station%ind_NIE(Idepth)=-1
            DO I_n=1, SIZE(NIE_runs)
                CALL LOAD_NIE_PART(NIE_runs(I_n)%NIE_runs, Idepth+1, Station, load_resp)
                CALL GET_RECV_GRID_POSITION(NIE_runs(I_n)%run_data, Station%coords, &
                    Station%grid_coords(:, Idepth), at_proc)
                IF (at_proc) THEN
                    Station%ind_NIE(Idepth)=I_n
                    CALL GET_INV_RAD_INTERP_COEFFS(NIE_runs(I_n)%run_data, &
                        Station%coords, &
                        Station%grid_coords(:, Idepth), & 
                        Station%interp_coeffs(:, Idepth))
                    load_resp=.TRUE.
                    Station%at_proc(Idepth)=.TRUE.
                    RETURN
                ELSEIF (load_resp) THEN
                    Station%ind_NIE(Idepth)=I_n
                    RETURN
                ENDIF
            ENDDO
        ENDSUBROUTINE


        SUBROUTINE CHECK_BASE_STATIONS_POSITIONS(st, bs, ubs ) 
            INTEGER, INTENT(IN) :: st(:)
            INTEGER, INTENT(IN) :: bs(:)
            INTEGER, ALLOCATABLE, INTENT(OUT) :: ubs(:)
            TYPE(VALS_LIST_INTEGER32) :: ubs_list
            
            INTEGER :: I, K
            IF (SIZE(bs)==0) RETURN

            BS_LOOP: DO I=1, SIZE(bs)
                DO K=1,SIZE(st)
                    IF (st(K)==bs(I)) THEN
                        CYCLE BS_LOOP
                    ENDIF
                ENDDO
                CALL ADD_TO_LIST_SORTED(ubs_list, bs(I))
            ENDDO BS_LOOP

            IF (ubs_list%N>0) THEN
                CALL LIST_TO_ARRAY(ubs_list, ubs)
            ENDIF
        ENDSUBROUTINE


        SUBROUTINE PREPARE_SOURCES(freqs_list, mpi,  run_data)
            TYPE(VALS_LIST_REAL)  :: freqs_list
            TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
            TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
            REAL(DP), ALLOCATABLE :: freqs(:)
            INTEGER :: Ns, Isrc, Jsrc, Nf
            INTEGER :: N_src_loc(2)
            Nf=0
            IF (mpi%master) THEN
                CALL LIST_TO_ARRAY(freqs_list, freqs)
                Nf=SIZE(freqs)
                CALL BROADCAST(Nf, mpi)
                CALL BROADCAST(freqs, mpi)
            ELSE
                CALL BROADCAST(Nf, mpi)
                ALLOCATE(freqs(Nf))
                CALL BROADCAST(freqs, mpi)
            ENDIF


            IF (run_data%solver%SPHERICAL) THEN
                CALL LOGGER_ERROR("Spherical inversion is not supported right now")
                STOP 25
            ELSE
                N_src_loc= GET_SUB_ARRAY_INDEXES(Nf, mpi%pr_grp_index-1, mpi%pr_grp_size) 
                Ns=2*(N_src_loc(2)-N_src_loc(1)+1)
                ALLOCATE(run_data%Sources(Ns))
                DO Isrc=1, Ns/2 
                    run_data%Sources(2*Isrc-1)%freq=freqs(Isrc-1+N_src_loc(1))
                    run_data%Sources(2*Isrc-1)%src_type=MT_PX_SOURCE

                    run_data%Sources(2*Isrc)%freq=freqs(Isrc-1+N_src_loc(1))
                    run_data%Sources(2*Isrc)%src_type=MT_PY_SOURCE
                ENDDO
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE PREPARE_BASE_STATIONS(bs_list, mpi,  Base_stations)
            TYPE(VALS_LIST_INTEGER32)  :: bs_list
            TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
            INTEGER, ALLOCATABLE, INTENT(INOUT) :: Base_stations(:)
            INTEGER, ALLOCATABLE :: bs(:)
            INTEGER ::  Nb
            Nb=0;
            IF (mpi%master) THEN
                CALL LIST_TO_ARRAY(bs_list, bs)
                IF (ALLOCATED(bs)) THEN
                    Nb=SIZE(bs)
                    CALL BROADCAST(Nb, mpi)
                    CALL BROADCAST(bs, mpi)
                ELSE
                    Nb=-1
                    CALL BROADCAST(Nb, mpi)
                ENDIF
            ELSE
                CALL BROADCAST(Nb, mpi)
                IF (Nb>0) THEN
                    ALLOCATE(bs(Nb))
                    CALL BROADCAST(bs, mpi)
                ENDIF
            ENDIF
            
            IF (ALLOCATED(Base_stations)) DEALLOCATE(Base_stations)

            IF (Nb>0) THEN
                IF (bs(1)==INSITE_RESP) THEN
                    IF (Nb>1) THEN
                        ALLOCATE(Base_stations(Nb-1))
                        Base_stations=bs(2:Nb)
                    ENDIF
                ELSE
                    ALLOCATE(Base_stations(Nb))
                    Base_stations=bs
                ENDIF
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE LOAD_STATION(st_id, Station, freqs, blist, Nrf)
            INTEGER(HID_T), INTENT(IN) :: st_id
            TYPE (STATION_TYPE), INTENT(INOUT) :: Station
            TYPE(VALS_LIST_REAL), INTENT(INOUT)  :: freqs
            TYPE(VALS_LIST_INTEGER32), INTENT(INOUT) :: blist
            INTEGER, INTENT(INOUT) :: Nrf
            INTEGER :: Nrsp_min, Nrsp_max, Nrsp, Irp, Jrp
            REAL(DP) :: freq
            INTEGER :: I_base
            INTEGER(HID_T) :: rp_id
            LOGICAL :: exists
            CHARACTER(len=1024) ::str
            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(st_id, Response_nm,&
                Nrsp_min, Nrsp_max, Nrsp)
            str=""
            CALL READ_ATTRIBUTE_IF_DEFINED(st_id, Station_name, str)
            IF (LEN_TRIM(str)>0) THEN
                ALLOCATE(CHARACTER(len=LEN_TRIM(str))::Station%st_name)
                Station%st_name=TRIM(str)
            ENDIF

            IF (OBJECT_EXISTS(st_id, D_E_nm)) THEN
                ALLOCATE(Station%D_E(2,2))
                CALL READ_ARRAY(st_id,D_E_nm, Station%D_E)
            ENDIF

            IF (Nrsp>0) THEN
                ALLOCATE(Station%obs_data(Nrsp))
                Jrp=1
                DO Irp=Nrsp_min, Nrsp_max
                    rp_id=GET_GROUP_ID_BY_TEMPLATE_N(st_id, Response_nm, Irp, exists)
                    IF (exists) THEN
                        CALL READ_ATTRIBUTE_IF_DEFINED(rp_id, Frequency_nm, freq)
                        CALL ADD_TO_LIST_SORTED(freqs, freq)
                        CALL LOAD_BASE_STATION_NUMBER(rp_id, I_base)
                        CALL ADD_TO_LIST_SORTED(blist, I_base)
                        Station%obs_data(Jrp)%freq=freq
                        Station%obs_data(Jrp)%I_base=I_base
                        CALL LOAD_RESPONSE(rp_id, .TRUE., Station%obs_data(Jrp))
                        CALL READ_ATTRIBUTE_IF_DEFINED(rp_id, Angle_nm, &
                            Station%obs_data(Jrp)%angle)
                        Station%obs_data(Jrp)%angle=DEG2RAD(Station%obs_data(Jrp)%angle)
                        Nrf=Nrf+SIZE(Station%obs_data(Jrp)%val)
                        Jrp=Jrp+1
                        CALL CLOSE_GROUP(rp_id)
                    ENDIF
                ENDDO
            ENDIF

        ENDSUBROUTINE

        SUBROUTINE LOAD_FREQ_AND_BS_DATA(st_id, freqs, blist)
            INTEGER(HID_T), INTENT(IN) :: st_id
            TYPE(VALS_LIST_REAL), INTENT(INOUT)  :: freqs
            TYPE(VALS_LIST_INTEGER32), INTENT(INOUT) :: blist
            INTEGER :: Nrsp_min, Nrsp_max, Nrsp, Irp, Jrp
            REAL(DP) :: freq
            INTEGER :: I_base
            INTEGER(HID_T) :: rp_id
            LOGICAL :: exists
            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(st_id, Response_nm,&
                Nrsp_min, Nrsp_max, Nrsp)
            IF (Nrsp>0) THEN
                Jrp=1
                DO Irp=Nrsp_min, Nrsp_max
                    rp_id=GET_GROUP_ID_BY_TEMPLATE_N(st_id, Response_nm, Irp, exists)
                    IF (exists) THEN
                        CALL READ_ATTRIBUTE_IF_DEFINED(rp_id, Frequency_nm, freq)
                        CALL ADD_TO_LIST_SORTED(freqs, freq)
                        CALL LOAD_BASE_STATION_NUMBER(rp_id, I_base)
                        IF (I_base/=INSITE_RESP) CALL ADD_TO_LIST_SORTED(blist, I_base)
                    ENDIF
                    CALL CLOSE_GROUP(rp_id)
                ENDDO
            ENDIF

        ENDSUBROUTINE

        SUBROUTINE LOAD_RESPONSE(rp_id, use_W, obs_data)
            INTEGER(HID_T), INTENT(IN) :: rp_id
            LOGICAL, INTENT(IN) :: use_W
            TYPE(OBSERVED_RESPONSES), INTENT(INOUT) :: obs_data
            CHARACTER(len=128) :: resp_nm
            COMPLEX(DP) :: tmp_cmplx(3,3)
            REAL(DP) :: tmp_real(3,3)
            REAL(DP) :: W(3,3)
            REAL(DP) :: W2(3,3)
            LOGICAL :: W_exists, U_exists, WU_exists
            
            resp_nm=""
            CALL READ_ATTRIBUTE_IF_DEFINED(rp_id, Response_kind_nm, resp_nm)
            IF (ALLOCATED(obs_data%val)) DEALLOCATE(obs_data%val)
            IF (ALLOCATED(obs_data%W)) DEALLOCATE(obs_data%W)
            CALL GET_RESPONSE_KIND(TRIM(resp_nm), obs_data%resp_kind)
            CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
            U_exists= OBJECT_EXISTS(rp_id, Uncertainty_nm)
            W_exists= use_W
            W_exists= W_exists .AND. OBJECT_EXISTS(rp_id, Weight_nm)
            WU_exists=U_exists .OR. W_exists
            IF (.NOT. WU_exists) DEALLOCATE(obs_data%W)
            SELECTCASE (obs_data%resp_kind)
                CASE(Impedance_Tensor, Intersite_Impedance_Tensor, &
                        Horizontal_Electric_Tensor, Horizontal_Magnetic_Tensor, &
                        Generalized_Impedance)
                    CALL READ_ARRAY(rp_id, Value_nm, obs_data%val)
                    IF (U_exists) CALL READ_ARRAY(rp_id, Uncertainty_nm, obs_data%W)
                    IF (W_exists) CALL READ_ARRAY(rp_id, Weight_nm, W2(1:2,1:2))
                CASE(Tipper)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1, 1:2))
                    IF (U_exists) CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1, 1:2))
                    IF (W_exists) CALL READ_ARRAY(rp_id, Weight_nm, W2(1,1:2))
                    obs_data%val=tmp_cmplx(1:1, 1:2)
                    IF (U_exists) obs_data%W=W(1:1, 1:2)
                CASE (Total_Electric_Field)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1:3, 1))
                    IF (U_exists)  CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:3, 1))
                    IF (W_exists) CALL READ_ARRAY(rp_id, Weight_nm, W2(1:3,1))
                    obs_data%val=tmp_cmplx(1:3, 1:1)
                    IF (U_exists)   obs_data%W=W(1:3, 1:1)
                CASE (Total_Magnetic_Field)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1:3, 1))
                    IF (U_exists)      CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:3, 1))
                    IF (W_exists) CALL READ_ARRAY(rp_id, Weight_nm, W2(1:3,1))
                    obs_data%val=tmp_cmplx(1:3, 1:1)
                    IF (U_exists)   obs_data%W=W(1:3, 1:1)
                CASE(Apparent_Resistivity, Impedance_Phase)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_real(1:2, 1:2))
                    IF (U_exists)   CALL READ_ARRAY(rp_id, Uncertainty_nm, obs_data%W)
                    IF (W_exists) CALL READ_ARRAY(rp_id, Weight_nm, W2(1:2,1:2))
                    obs_data%val=CMPLX(tmp_real(1:2, 1:2), KIND=DP)
                CASE(C_response)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1:1, 1))
                    IF (U_exists) CALL READ_ARRAY(rp_id, Uncertainty_nm, obs_data%W(1:1, 1))
                    IF (W_exists) CALL READ_ARRAY(rp_id, Weight_nm, W2(1:1,1))
                    obs_data%val=tmp_cmplx(1:1, 1:1)
                CASE DEFAULT
                    CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE: ", obs_data%resp_kind)
                    CALL PRINTF_ERR("IN "//__FILE__//" AT ",__LINE__)
                STOP 25
            ENDSELECT

            IF (U_exists) THEN 
                obs_data%W=R_ONE/obs_data%W**2
                IF (W_exists) THEN
                   obs_data%W=obs_data%W&
                       *W2(1:SIZE(obs_data%W,1), 1:SIZE(obs_data%W,2))
                ENDIF
            ELSEIF (W_exists) THEN
                   obs_data%W=W2(1:SIZE(obs_data%W,1), 1:SIZE(obs_data%W,2))
            ENDIF
            
        ENDSUBROUTINE


        SUBROUTINE LOAD_BASE_STATION_NUMBER(resp_id, N)
            INTEGER(HID_T), INTENT(IN) :: resp_id
            INTEGER, INTENT(OUT) :: N
            CHARACTER(len=LEN(Station_nm)+20) :: str
            CHARACTER(len=20) :: num
            str=""
            CALL READ_ATTRIBUTE_IF_DEFINED(resp_id, Base_Station_nm, str)
            IF (LEN_TRIM(str)>LEN(Station_nm)) THEN
                num=str(LEN(Station_nm)+1:)
                READ (num, *) N
            ELSE
                N=INSITE_RESP
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE GET_BASE_STATIONS(fname, Base_stations)
            CHARACTER(len=*), INTENT(IN) :: fname
            INTEGER, ALLOCATABLE, INTENT(INOUT) ::  Base_stations(:)

            INTEGER(HID_T) :: file_id, st_id
            INTEGER :: Nst, Nst_min, Nst_max, Ist
            LOGICAL :: exists
            TYPE(VALS_LIST_REAL)  :: freqs_list
            TYPE(VALS_LIST_INTEGER32) :: bs_list
            
            CALL OPEN_FILE_RD(TRIM(fname), file_id)
            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(file_id, Station_nm,&
                Nst_min, Nst_max, Nst )
            IF (Nst>0) THEN
                DO Ist=Nst_min, Nst_max
                    st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, Ist, exists)
                    IF (exists) THEN
                        CALL LOAD_FREQ_AND_BS_DATA(st_id, freqs_list, bs_list)
                        CALL CLOSE_GROUP(st_id)
                    ENDIF
                ENDDO
            ENDIF
            CALL FINALIZE_WORK_WITH_FILE(file_id)
            CALL LIST_TO_ARRAY(bs_list, Base_stations)
            CALL DELETE_LIST(freqs_list)
            CALL DELETE_LIST(bs_list)
        ENDSUBROUTINE

        SUBROUTINE GET_COORDS_FOR_ALL_STATIONS(fname, coords, Station_num)
            CHARACTER(len=*), INTENT(IN) :: fname
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: coords(:,:)
            INTEGER, OPTIONAL, ALLOCATABLE, INTENT(INOUT) :: Station_num(:)
            INTEGER(HID_T) :: file_id, st_id
            INTEGER ::   Nst_min, Nst_max, Nst
            INTEGER :: Jst, Ist
            LOGICAL :: exists 
            IF (ALLOCATED(coords)) DEALLOCATE(coords)
            IF (PRESENT(Station_num)) THEN
                IF (ALLOCATED(Station_num)) DEALLOCATE(Station_num)
            ENDIF
            CALL OPEN_FILE_RD(fname, file_id)
            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(file_id, Station_nm,&
                Nst_min, Nst_max, Nst )
            IF (Nst<1) RETURN
            ALLOCATE(coords(3,Nst))
            IF (PRESENT(Station_num)) THEN
                ALLOCATE(Station_num(Nst))
            ENDIF
            Jst=1
            DO Ist=Nst_min, Nst_max
                st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, Ist, exists)
                
                IF (exists) THEN
                    CALL READ_ARRAY(st_id, Coordinates_nm, coords(:, Jst))
                    IF (PRESENT(Station_num)) THEN
                        Station_num(Jst)=Ist
                    ENDIF
                    CALL CLOSE_GROUP(st_id)
                    Jst=Jst+1
                ENDIF
            ENDDO
            CALL FINALIZE_WORK_WITH_FILE(file_id)
        ENDSUBROUTINE
        
        SUBROUTINE GET_RESPONSES_FOR_ALL_STATIONS_BY_KIND(fname, Rtp, coords, freqs, &
                vals, W, st_codes, st_names, coords_per_rep)
            CHARACTER(len=*), INTENT(IN) :: fname
            INTEGER, INTENT(IN) :: Rtp
            REAL(DP), ALLOCATABLE, INTENT(OUT) :: coords(:,:)
            REAL(DP), ALLOCATABLE, INTENT(OUT) :: freqs(:)
            COMPLEX(DP), ALLOCATABLE, INTENT(OUT) ::vals(:,:,:)
            REAL(DP), ALLOCATABLE, INTENT(OUT) ::W(:,:,:)
            INTEGER, ALLOCATABLE, INTENT(OUT) :: st_codes(:)
            TYPE (VALS_LIST_STRING), INTENT(OUT) :: st_names
            LOGICAL, OPTIONAL, INTENT(IN) :: coords_per_rep
            INTEGER(HID_T) :: file_id, st_id, rp_id
            INTEGER ::   Nst_min, Nst_max, Nst
            INTEGER :: Nrp_min, Nrp_max, Nrp
            INTEGER ::  Ist, K(2), Irp, Rtp2
            LOGICAL :: exists, in_use, coords_per_rep2
            CHARACTER (len=128) :: resp_nm
            CHARACTER (len=1024) :: str
            REAL(DP) :: coords3(3), freq
            TYPE (VALS_LIST_REAL) :: freqs_list
            TYPE (VALS_LIST_COMPLEX2D) :: V_list
            TYPE (VALS_LIST_REAL1D) :: coords_list
            TYPE (VALS_LIST_REAL2D) :: W_list
            TYPE (VALS_LIST_INTEGER32) :: st_num_list
            TYPE (OBSERVED_RESPONSES) :: obs
            coords_per_rep2=.FALSE.
            IF (PRESENT(coords_per_rep)) coords_per_rep2=coords_per_rep

            CALL OPEN_FILE_RD(fname, file_id)
            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(file_id, Station_nm,&
                Nst_min, Nst_max, Nst )
            IF (Nst<1) RETURN
            DO Ist=Nst_min, Nst_max
                st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, Ist, exists)
                IF (exists) THEN
                    CALL GET_GROUPS_NUMBER_BY_TEMPLATE(st_id, Response_nm,&
                        Nrp_min, Nrp_max, Nrp )
                    in_use=.FALSE.
                    DO Irp= Nrp_min, Nrp_max
                        rp_id=GET_GROUP_ID_BY_TEMPLATE_N(st_id, Response_nm, Irp, exists)
                        IF (exists) THEN
                            resp_nm=""
                            CALL READ_ATTRIBUTE_IF_DEFINED(rp_id, Response_kind_nm, resp_nm)
                            CALL GET_RESPONSE_KIND(resp_nm, Rtp2)
                            IF (Rtp2==Rtp) THEN
                                CALL READ_ATTRIBUTE_IF_DEFINED(rp_id, Frequency_nm, freq)
                                CALL ADD_TO_LIST(freqs_list, freq)
                                CALL LOAD_RESPONSE(rp_id, .FALSE., obs)
                                CALL ADD_TO_LIST(V_list, obs%val)
                                IF (ALLOCATED(obs%W)) THEN
                                    CALL ADD_TO_LIST(W_list, R_ONE/SQRT(obs%W))
                                ENDIF
                                CALL ADD_TO_LIST(st_num_list, Ist)
                                in_use=.TRUE.
                                IF (coords_per_rep2) THEN
                                    CALL READ_ARRAY(st_id, Coordinates_nm, coords3)
                                    CALL ADD_TO_LIST(coords_list, coords3)
                                    str=""
                                    CALL READ_ATTRIBUTE_IF_DEFINED(st_id, Station_name, str)
                                    CALL ADD_TO_LIST(st_names, str)
                                ENDIF
                            ENDIF
                            CALL CLOSE_GROUP(rp_id)
                        ENDIF
                    ENDDO
                    IF (in_use .AND. .NOT. coords_per_rep2) THEN
                        CALL READ_ARRAY(st_id, Coordinates_nm, coords3)
                        CALL ADD_TO_LIST(coords_list, coords3)
                        str=""
                        CALL READ_ATTRIBUTE_IF_DEFINED(st_id, Station_name, str)
                        CALL ADD_TO_LIST(st_names, str)
                    ENDIF
                    CALL CLOSE_GROUP(st_id)
                ENDIF
            ENDDO
            CALL FINALIZE_WORK_WITH_FILE(file_id)
            CALL LIST_TO_ARRAY(coords_list, 1, coords)
            CALL LIST_TO_ARRAY(freqs_list, -1, freqs)
            CALL LIST_TO_ARRAY(V_list, -1, vals)
            CALL LIST_TO_ARRAY(W_list, -1, W)
            CALL LIST_TO_ARRAY(st_num_list, -1, st_codes)

            CALL DELETE_LIST(coords_list)
            CALL DELETE_LIST(freqs_list)
            CALL DELETE_LIST(V_list)
            CALL DELETE_LIST(W_list)
            CALL DELETE_LIST(st_num_list)
        ENDSUBROUTINE

        SUBROUTINE LOAD_ALL_STATIONS_FROM_FILE(fname, Stations)
            CHARACTER(len=*), INTENT(IN) :: fname
            TYPE(STATION_TYPE), ALLOCATABLE, INTENT(INOUT) :: Stations(:)
            INTEGER(HID_T) :: file_id, st_id
            INTEGER ::   Nst_min, Nst_max, Nst
            INTEGER ::  Ist, Jst
            LOGICAL :: exists
            TYPE (VALS_LIST_REAL) :: freqs_list
            TYPE(VALS_LIST_INTEGER32) :: blist
            INTEGER :: Nrf
            CALL OPEN_FILE_RD(fname, file_id)
            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(file_id, Station_nm,&
                Nst_min, Nst_max, Nst )
            IF (Nst<1) RETURN
            IF (ALLOCATED(Stations)) DEALLOCATE(Stations)
            ALLOCATE(Stations(Nst))
            Jst=0
            DO Ist=Nst_min, Nst_max
                st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, Ist, exists)
                IF (exists) THEN
                    Jst=Jst+1
                    Stations(Jst)%N=Jst
                    CALL READ_ARRAY(st_id, Coordinates_nm, Stations(Jst)%coords)
                    CALL LOAD_STATION(st_id, Stations(Jst), freqs_list, blist, Nrf)
                    CALL CLOSE_GROUP(st_id)
                ENDIF
            ENDDO
            CALL FINALIZE_WORK_WITH_FILE(file_id)
        ENDSUBROUTINE
        
        SUBROUTINE GET_RESPONSE_NAME(resp_kind, resp_name)
            INTEGER, INTENT(IN) :: resp_kind
            CHARACTER(len=*), INTENT(OUT) :: resp_name

            SELECTCASE (resp_kind)
                CASE(Impedance_Tensor)
                    resp_name=Impedance_Tensor_nm
                CASE(Intersite_Impedance_Tensor)
                    resp_name=Intersite_Impedance_Tensor_nm
                CASE(Tipper)
                    resp_name=Tipper_nm
                CASE(Horizontal_Electric_Tensor)
                    resp_name=Horizontal_Electric_Tensor_nm
                CASE(Horizontal_Magnetic_Tensor)
                    resp_name= Horizontal_Magnetic_Tensor_nm
                CASE(Generalized_Impedance)
                    resp_name=   Generalized_Impedance_nm
                CASE (Total_Electric_Field)
                    resp_name=  Total_Electric_Field_nm
                CASE (Total_Magnetic_Field)
                    resp_name=   Total_Magnetic_Field_nm
                CASE(Apparent_Resistivity)
                    resp_name=  Apparent_Resistivity_nm
                CASE(Impedance_Phase)
                    resp_name= Impedance_Phase_nm
                CASE(C_response)
                    resp_name=  C_response_nm
                CASE DEFAULT
                    CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE: ", resp_kind)
                    CALL PRINTF_ERR("IN "//__FILE__//" AT ",__LINE__)
                STOP 25
            ENDSELECT
        ENDSUBROUTINE
        SUBROUTINE GET_RESPONSE_KIND(resp_name, resp_kind )
            CHARACTER(len=*), INTENT(IN) :: resp_name
            INTEGER, INTENT(OUT) :: resp_kind
            SELECTCASE (TRIM(resp_name))
                CASE(Impedance_Tensor_nm)
                    resp_kind=Impedance_Tensor
                CASE(Intersite_Impedance_Tensor_nm)
                    resp_kind=Intersite_Impedance_Tensor
                CASE(Tipper_nm)
                    resp_kind=Tipper
                CASE(Horizontal_Electric_Tensor_nm)
                    resp_kind=Horizontal_Electric_Tensor
                CASE(Horizontal_Magnetic_Tensor_nm)
                    resp_kind= Horizontal_Magnetic_Tensor
                CASE(Generalized_Impedance_nm)
                    resp_kind=   Generalized_Impedance
                CASE (Total_Electric_Field_nm)
                    resp_kind=  Total_Electric_Field
                CASE (Total_Magnetic_Field_nm)
                    resp_kind=   Total_Magnetic_Field
                CASE(Apparent_Resistivity_nm)
                    resp_kind=  Apparent_Resistivity
                CASE(Impedance_Phase_nm)
                    resp_kind= Impedance_Phase
                CASE(C_response_nm)
                    resp_kind=  C_response
                CASE DEFAULT
                    CALL LOGGER_ERROR("UNSUPPORTED RESPONSE NAME: "//TRIM(resp_name))
                    CALL PRINTF_ERR("IN "//__FILE__//" AT ",__LINE__)
                    STOP 25
            ENDSELECT
        ENDSUBROUTINE

        FUNCTION IS_REAL_VALUED(resp_kind) RESULT(RES)
            INTEGER, INTENT(IN) :: resp_kind
            LOGICAL :: RES

            RES=.FALSE.
            SELECTCASE (resp_kind)
                CASE(Apparent_Resistivity)
                   RES=.TRUE. 
                CASE(Impedance_Phase)
                   RES=.TRUE. 
            ENDSELECT
        ENDFUNCTION

ENDMODULE
