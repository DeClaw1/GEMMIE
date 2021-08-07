MODULE RESPONSES_IO
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE CTL_TYPES_MODULE

    USE LOGGER_MODULE

    USE MPI_UTILITIES_MODULE
    USE CHECK_MEMORY
    USE HDF5_IO_UTILITIES_MODULE
    USE RECIEVERS_UTILS_MODULE
    USE ARRAYS_UTILITIES

    USE RESPONSES_MODULE

    IMPLICIT NONE
    PRIVATE


    TYPE LIST_ELEM_INTEGER
        INTEGER  :: val =-HUGE(1)
        TYPE (LIST_ELEM_INTEGER), POINTER :: next=>NULL()
    ENDTYPE

    TYPE VALS_LIST_INTEGER
        INTEGER :: N=0
        TYPE (LIST_ELEM_INTEGER), POINTER :: list=>NULL()
    ENDTYPE
    TYPE LIST_ELEM_REAL
        REAL(DP)  :: val =-HUGE(R_ONE)
        TYPE (LIST_ELEM_REAL), POINTER :: next=>NULL()
    ENDTYPE

    TYPE VALS_LIST_REAL
        INTEGER :: N=0
        TYPE (LIST_ELEM_REAL), POINTER :: list=>NULL()
    ENDTYPE
    
    INTERFACE ADD_TO_LIST
        MODULE PROCEDURE ADD_TO_LIST_REAL
        MODULE PROCEDURE ADD_TO_LIST_INTEGER
    ENDINTERFACE

    INTERFACE UNIQ_ADD_TO_LIST
        MODULE PROCEDURE UNIQ_ADD_TO_LIST_INTEGER
        MODULE PROCEDURE UNIQ_ADD_TO_LIST_REAL
    ENDINTERFACE

    INTERFACE LIST_TO_ARRAY
        MODULE PROCEDURE LIST_TO_ARRAY_REAL
        MODULE PROCEDURE LIST_TO_ARRAY_INTEGER
    ENDINTERFACE

    INTERFACE DELETE_LIST
        MODULE PROCEDURE DELETE_LIST_REAL
        MODULE PROCEDURE DELETE_LIST_INTEGER
    ENDINTERFACE

    CHARACTER(len=*), PARAMETER :: Station_nm="Site_"
    CHARACTER(len=*), PARAMETER :: Base_Station_nm="Base "//Station_nm(1:LEN(Station_nm)-1)
    CHARACTER(len=*), PARAMETER :: Station_name=Station_nm(1:LEN(Station_nm)-1)//" name"
    CHARACTER(len=*), PARAMETER :: Response_nm="Response_"
    CHARACTER(len=*), PARAMETER :: Response_kind_nm="Response Type"
    CHARACTER(len=*), PARAMETER :: Value_nm="Value"
    CHARACTER(len=*), PARAMETER :: Uncertainty_nm="Uncertainty"
    CHARACTER(len=*), PARAMETER :: Coordinates_nm="Coordinates"
    CHARACTER(len=*), PARAMETER :: Frequency_nm="Frequency"


     CHARACTER(len=*), PARAMETER :: Impedance_Tensor_nm="Impedance Tensor"
     CHARACTER(len=*), PARAMETER :: Intersite_Impedance_Tensor_nm="Intersite Impedance Tensor"
     CHARACTER(len=*), PARAMETER :: Tipper_nm="Tipper"
     CHARACTER(len=*), PARAMETER :: Horizontal_Electric_Tensor_nm="Horizontal Electric Tensor"
     CHARACTER(len=*), PARAMETER :: Horizontal_Magnetic_Tensor_nm="Horizontal Magnetic Tensor"
     CHARACTER(len=*), PARAMETER :: Generalized_Impedance_nm     ="Generalized Impedance"
     CHARACTER(len=*), PARAMETER :: Apparent_Resistivity_nm      ="Apparent Resistivity"
     CHARACTER(len=*), PARAMETER :: Impedance_Phase_nm           ="Impedance Phase"
     CHARACTER(len=*), PARAMETER :: Total_Electric_Field_nm      ="Total Electric_Field"
     CHARACTER(len=*), PARAMETER :: Total_Magnetic_Field_nm      ="Total Magnetic_Field"
     CHARACTER(len=*), PARAMETER :: C_response_nm                ="C response"

    PUBLIC :: STORE_STATION_DATA, STORE_ALL_STATIONS
    PUBLIC :: ADD_STATION_DATA
    PUBLIC ::LOAD_ALL_STATIONS
    PUBLIC :: COPY_STATION
    PUBLIC :: GET_RESPONSE_NAME
    PUBLIC :: GET_COORDS_FOR_ALL_STATIONS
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
                CALL ADD_ATTRIBUTE(st_id, Station_name , "Test site")
                CALL WRITE_ARRAY(Station%coords, Coordinates_nm, st_id)
            ENDIF
            IF (ALLOCATED(Station%obs_data)) THEN
                DO I=1, SIZE(Station%modelled_data)
                    CALL STORE_RESPONSES_DATA(st_id, I, &
                        Station%modelled_data(I))
                ENDDO
            ENDIF
            CALL CLOSE_GROUP(st_id)
        ENDSUBROUTINE

        SUBROUTINE ADD_STATION_DATA(Station, file_id, is_uncert )
            TYPE (STATION_TYPE), INTENT(IN) :: Station
            INTEGER(HID_T), INTENT(IN) :: file_id        
            LOGICAL, INTENT(IN) :: is_uncert
            INTEGER(HID_T) :: st_id
            REAL(DP) :: coords(3)
            INTEGER :: I
            LOGICAL :: exst 
            st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, Station%N, exst)
            IF (.NOT. exst) THEN
                CALL CREATE_GROUP(file_id, Station_nm, Station%N, st_id)
                CALL ADD_ATTRIBUTE(st_id, Station_name , "Test site")
                CALL WRITE_ARRAY(Station%coords, Coordinates_nm, st_id)
            ELSE
                CALL READ_ARRAY(st_id, Coordinates_nm, coords)
                IF (.NOT. ALL(EQ_REALS(coords, Station%coords))) THEN
                    CALL GET_STATION_BY_COORDS(file_id, coords, st_id)
                ENDIF
            ENDIF

            IF (ALLOCATED(Station%obs_data)) THEN
                DO I=1, SIZE(Station%obs_data)
                    CALL ADD_RESPONSES_DATA_OBS(st_id, Station%obs_data(I), is_uncert)
                ENDDO
            ENDIF
            CALL CLOSE_GROUP(st_id)
        ENDSUBROUTINE

        SUBROUTINE GET_STATION_BY_COORDS(file_id, coords, st_id)
            INTEGER(HID_T), INTENT(IN) :: file_id        
            REAL(DP), INTENT(IN) :: coords(3)
            INTEGER(HID_T), INTENT(OUT) :: st_id
            REAL(DP) :: st_coords(3)
            INTEGER :: min_st, max_st, st_num
            INTEGER :: Ist
            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(file_id, Station_nm, &
                min_st, max_st, st_num )
            DO Ist=min_st, max_st
                st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, Ist)
                CALL READ_ARRAY(st_id, Coordinates_nm, st_coords)
                IF (ALL(EQ_REALS(st_coords, coords))) THEN
                    RETURN
                ENDIF
            ENDDO
            CALL CREATE_GROUP(file_id, Station_nm, max_st+1, st_id)
            CALL ADD_ATTRIBUTE(st_id, Station_name , "Test site")
            CALL WRITE_ARRAY(coords, Coordinates_nm, st_id)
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
            COMPLEX(DP) :: val_cmpx33(3,3)
            COMPLEX(DP) :: val_cmpx22(2,2)
            COMPLEX(DP) :: val_cmpx12(2)
            COMPLEX(DP) :: val_cmpx1(1)
            COMPLEX(DP) :: val_cmpx3(3)
            REAL(DP) :: val_real22(2,2)
            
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

            SELECTCASE (resp%resp_kind)
                
                CASE(Impedance_Tensor)
                    val_cmpx22=resp%val
                    IF (resp%I_base==INSITE_RESP) THEN
                        CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Impedance_Tensor_nm)
                    ELSE
                        CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Intersite_Impedance_Tensor_nm)
                        CALL ADD_BASE_STATION_ATTRIBUTE(resp_id, resp%I_base)
                    ENDIF
                    CALL WRITE_ARRAY(val_cmpx22, Value_nm, resp_id)
                CASE(Tipper)
                    val_cmpx12=RESHAPE(resp%val, SHAPE(val_cmpx12))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Tipper_nm)
                    CALL WRITE_ARRAY(val_cmpx12, Value_nm, resp_id)
                CASE(Horizontal_Electric_Tensor)
                    val_cmpx22=resp%val
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Horizontal_Electric_Tensor_nm)
                    CALL ADD_BASE_STATION_ATTRIBUTE(resp_id, resp%I_base)
                    CALL WRITE_ARRAY(val_cmpx22, Value_nm, resp_id)
                CASE(Horizontal_Magnetic_Tensor)
                    val_cmpx22=resp%val
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Horizontal_Magnetic_Tensor_nm)
                    CALL ADD_BASE_STATION_ATTRIBUTE(resp_id, resp%I_base)
                    CALL WRITE_ARRAY(val_cmpx22, Value_nm, resp_id)
                CASE(Generalized_Impedance)
                    val_cmpx33=resp%val
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Generalized_Impedance_nm)
                    CALL WRITE_ARRAY(val_cmpx33, Value_nm, resp_id)
                CASE (Total_Electric_Field)
                    val_cmpx3=RESHAPE(resp%val, SHAPE(val_cmpx3))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Total_Electric_Field_nm)
                    CALL WRITE_ARRAY(val_cmpx3, Value_nm, resp_id)
                CASE (Total_Magnetic_Field)
                    val_cmpx3=RESHAPE(resp%val, SHAPE(val_cmpx3))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Total_Magnetic_Field_nm)
                    CALL WRITE_ARRAY(val_cmpx3, Value_nm, resp_id)
                CASE(Apparent_Resistivity)
                    val_real22=REAL(resp%val, DP)
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Apparent_Resistivity_nm)
                    CALL WRITE_ARRAY(val_real22, Value_nm, resp_id)
                CASE(Impedance_Phase)
                    val_real22=REAL(resp%val, DP)
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Impedance_Phase_nm)
                    CALL WRITE_ARRAY(val_real22, Value_nm, resp_id)
                CASE(C_response)
                    val_cmpx1=RESHAPE(resp%val, SHAPE(val_cmpx1))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, C_response_nm)
                    CALL WRITE_ARRAY(val_cmpx1, Value_nm, resp_id)
                CASE DEFAULT
                    CALL LOGGER_ERROR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__)
                STOP 25
            ENDSELECT
            CALL CLOSE_GROUP(resp_id)
        ENDSUBROUTINE

        SUBROUTINE ADD_RESPONSES_DATA_OBS(st_id, resp, is_uncert)
            INTEGER(HID_T), INTENT(IN) :: st_id
            TYPE(OBSERVED_RESPONSES), INTENT(IN) :: resp
            LOGICAL, INTENT(IN) :: is_uncert
            INTEGER(HID_T) :: resp_id
            COMPLEX(DP) :: val_cmpx33(3,3)
            COMPLEX(DP) :: val_cmpx22(2,2)
            COMPLEX(DP) :: val_cmpx12(2)
            COMPLEX(DP) :: val_cmpx1(1)
            COMPLEX(DP) :: val_cmpx3(3)
            REAL(DP) :: val_real22(2,2)
            REAL(DP) :: W(SIZE(resp%W,1), SIZE(resp%W,2))
            INTEGER :: Nrp_min, Nrp_max, Nrp

            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(st_id, Response_nm,&
                Nrp_min, Nrp_max, Nrp )
            IF (Nrp==0) Nrp_max=0
            CALL CREATE_GROUP(st_id, Response_nm, Nrp_max+1, resp_id)

            CALL ADD_ATTRIBUTE(resp_id, Frequency_nm, resp%freq)

            IF (is_uncert) THEN
                W=resp%W
            ELSE
                W=R_ONE/SQRT(resp%W)
            ENDIF

            SELECTCASE (resp%resp_kind)
                
                CASE(Impedance_Tensor)
                    val_cmpx22=resp%val
                    IF (resp%I_base==INSITE_RESP) THEN
                        CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Impedance_Tensor_nm)
                    ELSE
                        CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Intersite_Impedance_Tensor_nm)
                        CALL ADD_BASE_STATION_ATTRIBUTE(resp_id, resp%I_base)
                    ENDIF
                    CALL WRITE_ARRAY(val_cmpx22, Value_nm, resp_id)
                    CALL WRITE_ARRAY(W, Uncertainty_nm, resp_id)
                CASE(Tipper)
                    val_cmpx12=RESHAPE(resp%val, SHAPE(val_cmpx12))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Tipper_nm)
                    CALL WRITE_ARRAY(val_cmpx12, Value_nm, resp_id)
                    CALL WRITE_ARRAY(RESHAPE(W, SHAPE(val_cmpx12)), Uncertainty_nm, resp_id)
                CASE(Horizontal_Electric_Tensor)
                    val_cmpx22=resp%val
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Horizontal_Electric_Tensor_nm)
                    CALL ADD_BASE_STATION_ATTRIBUTE(resp_id, resp%I_base)
                    CALL WRITE_ARRAY(val_cmpx22, Value_nm, resp_id)
                    CALL WRITE_ARRAY(W, Uncertainty_nm, resp_id)
                CASE(Horizontal_Magnetic_Tensor)
                    val_cmpx22=resp%val
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Horizontal_Magnetic_Tensor_nm)
                    CALL ADD_BASE_STATION_ATTRIBUTE(resp_id, resp%I_base)
                    CALL WRITE_ARRAY(val_cmpx22, Value_nm, resp_id)
                    CALL WRITE_ARRAY(W, Uncertainty_nm, resp_id)
                CASE(Generalized_Impedance)
                    val_cmpx33=resp%val
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Generalized_Impedance_nm)
                    CALL WRITE_ARRAY(val_cmpx33, Value_nm, resp_id)
                    CALL WRITE_ARRAY(W, Uncertainty_nm, resp_id)
                CASE (Total_Electric_Field)
                    val_cmpx3=RESHAPE(resp%val, SHAPE(val_cmpx3))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Total_Electric_Field_nm)
                    CALL WRITE_ARRAY(val_cmpx3, Value_nm, resp_id)
                    CALL WRITE_ARRAY(RESHAPE(W, SHAPE(val_cmpx3)), Uncertainty_nm, resp_id)
                CASE (Total_Magnetic_Field)
                    val_cmpx3=RESHAPE(resp%val, SHAPE(val_cmpx3))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Total_Magnetic_Field_nm)
                    CALL WRITE_ARRAY(val_cmpx3, Value_nm, resp_id)
                    CALL WRITE_ARRAY(RESHAPE(W, SHAPE(val_cmpx3)), Uncertainty_nm, resp_id)
                CASE(Apparent_Resistivity)
                    val_real22=REAL(resp%val, DP)
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Apparent_Resistivity_nm)
                    CALL WRITE_ARRAY(val_real22, Value_nm, resp_id)
                    CALL WRITE_ARRAY(W, Uncertainty_nm, resp_id)
                CASE(Impedance_Phase)
                    val_real22=REAL(resp%val, DP)
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, Impedance_Phase_nm)
                    CALL WRITE_ARRAY(val_real22, Value_nm, resp_id)
                    CALL WRITE_ARRAY(W, Uncertainty_nm, resp_id)
                CASE(C_response)
                    val_cmpx1=RESHAPE(resp%val, SHAPE(val_cmpx1))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind_nm, C_response_nm)
                    CALL WRITE_ARRAY(val_cmpx1, Value_nm, resp_id)
                    CALL WRITE_ARRAY(RESHAPE(W, SHAPE(val_cmpx1)), Uncertainty_nm, resp_id)
                CASE DEFAULT
                    CALL LOGGER_ERROR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__)
                STOP 25
            ENDSELECT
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
        
        SUBROUTINE LOAD_ALL_STATIONS(run_data, mpi, Stations, Base_stations, Nrf)
            TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
            TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
            TYPE (STATION_TYPE), ALLOCATABLE, INTENT(INOUT) :: Stations(:)
            INTEGER, ALLOCATABLE, INTENT(INOUT) ::  Base_stations(:)
            INTEGER, INTENT(OUT) :: Nrf

            TYPE (STATION_TYPE), ALLOCATABLE :: Stations0(:)
            INTEGER(HID_T) :: file_id, st_id
            INTEGER :: Nst, Nst_min, Nst_max, Ist, Jst, I
            TYPE(VALS_LIST_INTEGER) :: loc_stations_lst
            INTEGER, ALLOCATABLE :: loc_stations_ind(:)
            LOGICAL :: exists, load_resp
            TYPE(VALS_LIST_REAL)  :: freqs_list
            TYPE(VALS_LIST_INTEGER) :: bs_list
            
            Nrf=0
#define step_by_step
#ifdef step_by_step
            DO I=0, mpi%comm_size-1
                IF (mpi%me==I) THEN
#endif
                    CALL OPEN_FILE_RD(run_data%inv_input%obs_responses, file_id)
                    CALL GET_GROUPS_NUMBER_BY_TEMPLATE(file_id, Station_nm,&
                        Nst_min, Nst_max, Nst )
                    IF (Nst>0) THEN
                        ALLOCATE(Stations0(Nst))
                        Jst=1
                        DO Ist=Nst_min, Nst_max
                            st_id=GET_GROUP_ID_BY_TEMPLATE_N(file_id, Station_nm, Ist, exists)
                            IF (exists) THEN
                                Stations0(Jst)%N=Ist
                                CALL READ_ARRAY(st_id, Coordinates_nm, Stations0(Jst)%coords)
                                CALL GET_RECV_GRID_POSITION(run_data, Stations0(Jst)%coords, &
                                    Stations0(Jst)%grid_coords, load_resp)
                                IF (load_resp) THEN
                                    CALL UNIQ_ADD_TO_LIST(loc_stations_lst, Jst)
                                    CALL LOAD_STATION(st_id,  Stations0(Jst), freqs_list, bs_list, Nrf)
                                ELSEIF(mpi%master) THEN
                                    CALL LOAD_FREQ_AND_BS_DATA(st_id, freqs_list, bs_list)
                                ENDIF
                                Jst=Jst+1
                                CALL CLOSE_GROUP(st_id)
                            ENDIF
                        ENDDO
                    ENDIF
                    CALL FINALIZE_WORK_WITH_FILE(file_id)
#ifdef step_by_step
                ENDIF
                CALL BARRIER(mpi)
            ENDDO
#endif

            CALL GET_SUM(Nrf, mpi%comm)
            CALL PREPARE_SOURCES(freqs_list, mpi,  run_data)
            CALL PREPARE_BASE_STATIONS(bs_list, mpi,  Base_stations)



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

        SUBROUTINE PREPARE_SOURCES(freqs_list, mpi,  run_data)
            TYPE(VALS_LIST_REAL)  :: freqs_list
            TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
            TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
            REAL(DP), ALLOCATABLE :: freqs(:)
            INTEGER :: Ns, Isrc, Jsrc, Nf
            INTEGER :: N_src_loc(2)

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
            TYPE(VALS_LIST_INTEGER)  :: bs_list
            TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
            INTEGER, ALLOCATABLE, INTENT(INOUT) :: Base_stations(:)
            INTEGER, ALLOCATABLE :: bs(:)
            INTEGER ::  Nb

            IF (mpi%master) THEN
                CALL LIST_TO_ARRAY(bs_list, bs)
                Nb=SIZE(bs)
                CALL BROADCAST(Nb, mpi)
                CALL BROADCAST(bs, mpi)
            ELSE
                CALL BROADCAST(Nb, mpi)
                ALLOCATE(bs(Nb))
                CALL BROADCAST(bs, mpi)
            ENDIF
            
            IF (ALLOCATED(Base_stations)) DEALLOCATE(Base_stations)

            IF (bs(1)==INSITE_RESP) THEN
                IF (Nb>1) THEN
                    ALLOCATE(Base_stations(Nb-1))
                    Base_stations=bs(2:Nb)
                ENDIF
            ELSE
                ALLOCATE(Base_stations(Nb))
                Base_stations=bs
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE LOAD_STATION(st_id, Station, freqs, blist, Nrf)
            INTEGER(HID_T), INTENT(IN) :: st_id
            TYPE (STATION_TYPE), INTENT(INOUT) :: Station
            TYPE(VALS_LIST_REAL), INTENT(INOUT)  :: freqs
            TYPE(VALS_LIST_INTEGER), INTENT(INOUT) :: blist
            INTEGER, INTENT(INOUT) :: Nrf
            INTEGER :: Nrsp_min, Nrsp_max, Nrsp, Irp, Jrp
            REAL(DP) :: freq
            INTEGER :: I_base
            INTEGER(HID_T) :: rp_id
            LOGICAL :: exists
            CALL GET_GROUPS_NUMBER_BY_TEMPLATE(st_id, Response_nm,&
                Nrsp_min, Nrsp_max, Nrsp)
            IF (Nrsp>0) THEN
                ALLOCATE(Station%obs_data(Nrsp))
                Jrp=1
                DO Irp=Nrsp_min, Nrsp_max
                    rp_id=GET_GROUP_ID_BY_TEMPLATE_N(st_id, Response_nm, Irp, exists)
                    IF (exists) THEN
                        CALL READ_ATTRIBUTE_IF_DEFINED(rp_id, Frequency_nm, freq)
                        CALL UNIQ_ADD_TO_LIST(freqs, freq)
                        CALL LOAD_BASE_STATION_NUMBER(rp_id, I_base)
                        CALL UNIQ_ADD_TO_LIST(blist, I_base)
                        Station%obs_data(Jrp)%freq=freq
                        Station%obs_data(Jrp)%I_base=I_base
                        CALL LOAD_RESPONSE(rp_id, Station%obs_data(Jrp))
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
            TYPE(VALS_LIST_INTEGER), INTENT(INOUT) :: blist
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
                        CALL UNIQ_ADD_TO_LIST(freqs, freq)
                        CALL LOAD_BASE_STATION_NUMBER(rp_id, I_base)
                        CALL UNIQ_ADD_TO_LIST(blist, I_base)
                    ENDIF
                    CALL CLOSE_GROUP(rp_id)
                ENDDO
            ENDIF

        ENDSUBROUTINE

        SUBROUTINE LOAD_RESPONSE(rp_id, obs_data)
            INTEGER(HID_T), INTENT(IN) :: rp_id
            TYPE(OBSERVED_RESPONSES), INTENT(INOUT) :: obs_data
            CHARACTER(len=128) :: resp_kind
            COMPLEX(DP) :: tmp_cmplx(3,3)
            REAL(DP) :: tmp_real(3,3)
            REAL(DP) :: W(3,3)
            resp_kind=""
            CALL READ_ATTRIBUTE_IF_DEFINED(rp_id, Response_kind_nm, resp_kind)
            IF (ALLOCATED(obs_data%val)) DEALLOCATE(obs_data%val)
            IF (ALLOCATED(obs_data%W)) DEALLOCATE(obs_data%W)
            SELECTCASE (TRIM(resp_kind))
                CASE(Impedance_Tensor_nm)
                    obs_data%resp_kind=Impedance_Tensor
                    CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1:2, 1:2))
                    CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:2, 1:2))
                    obs_data%val=tmp_cmplx(1:2, 1:2)
                    obs_data%W=W(1:2, 1:2)
                CASE(Intersite_Impedance_Tensor_nm)
                    obs_data%resp_kind=Impedance_Tensor
                    CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1:2, 1:2))
                    CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:2, 1:2))
                    obs_data%val=tmp_cmplx(1:2, 1:2)
                    obs_data%W=W(1:2, 1:2)
                CASE(Tipper_nm)
                    obs_data%resp_kind=Tipper
                    CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1, 1:2))
                    CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1, 1:2))
                    obs_data%val=tmp_cmplx(1:1, 1:2)
                    obs_data%W=W(1:1, 1:2)
                CASE(Horizontal_Electric_Tensor_nm)
                    obs_data%resp_kind=Horizontal_Electric_Tensor
                    CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1:2, 1:2))
                    CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:2, 1:2))
                    obs_data%val=tmp_cmplx(1:2, 1:2)
                    obs_data%W=W(1:2, 1:2)
                CASE(Horizontal_Magnetic_Tensor_nm)
                    obs_data%resp_kind=Horizontal_Magnetic_Tensor
                    CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1:2, 1:2))
                    CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:2, 1:2))
                    obs_data%val=tmp_cmplx(1:2, 1:2)
                    obs_data%W=W(1:2, 1:2)
                CASE(Generalized_Impedance_nm)
                    obs_data%resp_kind=Generalized_Impedance
                    CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1:3, 1:3))
                    CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:3, 1:3))
                    obs_data%val=tmp_cmplx(1:3, 1:3)
                    obs_data%W=W(1:3, 1:3)
                CASE (Total_Electric_Field_nm)
                    obs_data%resp_kind=Total_Electric_Field
                    CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1:3, 1))
                    CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:3, 1))
                    obs_data%val=tmp_cmplx(1:3, 1:1)
                    obs_data%W=W(1:3, 1:1)
                CASE (Total_Magnetic_Field_nm)
                    obs_data%resp_kind=Total_Magnetic_Field
                    CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1:3, 1))
                    CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:3, 1))
                    obs_data%val=tmp_cmplx(1:3, 1:1)
                    obs_data%W=W(1:3, 1:1)
                CASE(Apparent_Resistivity_nm)
                    obs_data%resp_kind=Apparent_Resistivity
                    CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_real(1:2, 1:2))
                    CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:2, 1:2))
                    obs_data%val=CMPLX(tmp_cmplx(1:2, 1:2), KIND=DP)
                    obs_data%W=W(1:2, 1:2)
                CASE(Impedance_Phase_nm)
                    obs_data%resp_kind=Impedance_Phase
                    CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_real(1:2, 1:2))
                    CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:2, 1:2))
                    obs_data%val=CMPLX(tmp_cmplx(1:2, 1:2), KIND=DP)
                    obs_data%W=W(1:2, 1:2)
                CASE(C_response_nm)
                    obs_data%resp_kind=C_response
                    CALL ALLOCATE_OBSERVED_RESPONSE(obs_data)
                    CALL READ_ARRAY(rp_id, Value_nm, tmp_cmplx(1:1, 1))
                    CALL READ_ARRAY(rp_id, Uncertainty_nm, W(1:1, 1))
                    obs_data%val=tmp_cmplx(1:1, 1:1)
                    obs_data%W=W(1:1, 1:1)
                CASE DEFAULT
                    CALL LOGGER_ERROR("UNSUPPORTED RESPONSE TYPE "//TRIM(resp_kind)//"IN "//__FILE__)
                STOP 25
            ENDSELECT
            obs_data%W=R_ONE/obs_data%W**2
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

        
        SUBROUTINE GET_RESPONSE_NAME(resp_kind, resp_name)
            INTEGER, INTENT(IN) :: resp_kind
            CHARACTER(len=*), INTENT(OUT) :: resp_name

            SELECTCASE (resp_kind)
                CASE(Impedance_Tensor)
                    resp_name=Impedance_Tensor_nm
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
                    CALL LOGGER_ERROR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__)
                STOP 25
            ENDSELECT
        ENDSUBROUTINE


        SUBROUTINE UNIQ_ADD_TO_LIST_INTEGER(v_list, val)
            TYPE(VALS_LIST_INTEGER), INTENT(INOUT) :: v_list
            INTEGER, INTENT(IN) :: val
            TYPE(LIST_ELEM_INTEGER), POINTER  :: elem
            IF (v_list%N==0) THEN
                ALLOCATE(v_list%list)
                v_list%list%val=val
                v_list%list%next=>NULL()
                v_list%N=1
                RETURN
            ELSEIF (v_list%list%val== val) THEN
                RETURN
            ELSEIF (val < v_list%list%val) THEN
                ALLOCATE(elem)
                elem%next=>v_list%list
                elem%val=val
                v_list%list=>elem
                v_list%N=v_list%N+1
                RETURN
            ENDIF

            elem=>v_list%list
            DO WHILE (ASSOCIATED(elem))
                IF (elem%val == val) RETURN
                IF (elem%val < val) THEN
                    IF (ASSOCIATED(elem%next)) THEN
                        IF (elem%next%val > val) THEN
                            CALL ADD_TO_LIST(elem, val)
                            v_list%N=v_list%N+1
                            RETURN
                        ELSE
                            elem=>elem%next
                        ENDIF
                    ELSE
                        CALL ADD_TO_LIST(elem, val)
                        v_list%N=v_list%N+1
                        RETURN
                    ENDIF
                ELSEIF (ASSOCIATED(elem%next)) THEN
                    elem=>elem%next
                ELSE
                    CALL ADD_TO_LIST(elem, val)
                    v_list%N=v_list%N+1
                    RETURN
                ENDIF
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE UNIQ_ADD_TO_LIST_REAL(v_list, val)
            TYPE(VALS_LIST_REAL), INTENT(INOUT) :: v_list
            REAL(DP), INTENT(IN) :: val
            TYPE(LIST_ELEM_REAL), POINTER  :: elem
            IF (v_list%N==0) THEN
                ALLOCATE(v_list%list)
                v_list%list%val=val
                v_list%list%next=>NULL()
                v_list%N=1
                RETURN
            ELSEIF (EQ_REALS(v_list%list%val, val)) THEN
                RETURN
            ELSEIF (val < v_list%list%val) THEN
                ALLOCATE(elem)
                elem%next=>v_list%list
                elem%val=val
                v_list%list=>elem
                v_list%N=v_list%N+1
                RETURN
            ENDIF

            elem=>v_list%list
            DO WHILE (ASSOCIATED(elem))
                IF (EQ_REALS(elem%val,  val)) RETURN
                IF (elem%val < val) THEN
                    IF (ASSOCIATED(elem%next)) THEN
                        IF (elem%next%val > val) THEN
                            CALL ADD_TO_LIST(elem, val)
                            v_list%N=v_list%N+1
                            RETURN
                        ELSE
                            elem=>elem%next
                        ENDIF
                    ELSE
                        CALL ADD_TO_LIST(elem, val)
                        v_list%N=v_list%N+1
                        RETURN
                    ENDIF
                ELSEIF (ASSOCIATED(elem%next)) THEN
                    elem=>elem%next
                ELSE
                    CALL ADD_TO_LIST(elem, val)
                    v_list%N=v_list%N+1
                    RETURN
                ENDIF
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_LIST_REAL(list_pos, val)
            TYPE(LIST_ELEM_REAL), INTENT(INOUT)  :: list_pos
            REAL(DP) :: val
            TYPE(LIST_ELEM_REAL), POINTER  ::  tmp
            ALLOCATE(tmp)
            tmp%next=>list_pos%next
            list_pos%next=>tmp
            tmp%val=val
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_LIST_INTEGER(list_pos, val)
            TYPE(LIST_ELEM_INTEGER), INTENT(INOUT)  :: list_pos
            INTEGER :: val
            TYPE(LIST_ELEM_INTEGER), POINTER  ::  tmp
            ALLOCATE(tmp)
            tmp%next=>list_pos%next
            list_pos%next=>tmp
            tmp%val=val
        ENDSUBROUTINE

        SUBROUTINE LIST_TO_ARRAY_INTEGER(v_list, A)
            TYPE(VALS_LIST_INTEGER), INTENT(IN) :: v_list
            INTEGER, ALLOCATABLE, INTENT(INOUT) :: A(:)
            TYPE(LIST_ELEM_INTEGER), POINTER  ::  tmp
            INTEGER :: I
            IF (ALLOCATED(A)) DEALLOCATE(A)
            IF (v_list%N<=0) RETURN
            ALLOCATE(A(v_list%N))
            I=1
            tmp=>v_list%list
            DO WHILE(ASSOCIATED(tmp))
                A(I)=tmp%val
                tmp=>tmp%next
                I=I+1
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE LIST_TO_ARRAY_REAL(v_list, A)
            TYPE(VALS_LIST_REAL), INTENT(IN) :: v_list
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: A(:)
            TYPE(LIST_ELEM_REAL), POINTER  ::  tmp
            INTEGER :: I
            IF (ALLOCATED(A)) DEALLOCATE(A)
            IF (v_list%N<=0) RETURN
            ALLOCATE(A(v_list%N))
            I=1
            tmp=>v_list%list
            DO WHILE(ASSOCIATED(tmp))
                A(I)=tmp%val
                tmp=>tmp%next
                I=I+1
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE DELETE_LIST_REAL(v_list)
            TYPE(VALS_LIST_REAL), INTENT(INOUT) :: v_list
            IF (ASSOCIATED(v_list%list)) THEN
                CALL DELETE_LIST_REC_REAL(v_list%list)
                DEALLOCATE(v_list%list)
                v_list%list=>NULL()
            ENDIF
            v_list%N=0
        ENDSUBROUTINE

        RECURSIVE SUBROUTINE DELETE_LIST_REC_REAL(elem)
            TYPE(LIST_ELEM_REAL), INTENT(INOUT)  :: elem
            IF (ASSOCIATED(elem%next)) THEN
                CALL DELETE_LIST_REC_REAL(elem%next)
                DEALLOCATE(elem%next)
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE DELETE_LIST_INTEGER(v_list)
            TYPE(VALS_LIST_INTEGER), INTENT(INOUT) :: v_list
            IF (ASSOCIATED(v_list%list)) THEN
                CALL DELETE_LIST_REC_INTEGER(v_list%list)
                DEALLOCATE(v_list%list)
                v_list%list=>NULL()
            ENDIF
            v_list%N=0
        ENDSUBROUTINE

        RECURSIVE SUBROUTINE DELETE_LIST_REC_INTEGER(elem)
            TYPE(LIST_ELEM_INTEGER), INTENT(INOUT)  :: elem
            IF (ASSOCIATED(elem%next)) THEN
                CALL DELETE_LIST_REC_INTEGER(elem%next)
                DEALLOCATE(elem%next)
            ENDIF
        ENDSUBROUTINE
        RECURSIVE SUBROUTINE PRINT_LIST_INT(elem)
            TYPE(LIST_ELEM_INTEGER), POINTER, INTENT(IN)  :: elem
            IF (ASSOCIATED(elem)) THEN
                PRINT*, elem%val
                CALL PRINT_LIST_INT(elem%next)
            ENDIF
        ENDSUBROUTINE
ENDMODULE
