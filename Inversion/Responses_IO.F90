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
    
    CHARACTER(len=*), PARAMETER :: Station_nm="Station_"
    CHARACTER(len=*), PARAMETER :: Response_nm="Response_"
    CHARACTER(len=*), PARAMETER :: Response_kind="Response Kind"

    PUBLIC :: STORE_STATION_DATA, STORE_ALL_STATIONS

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
            CALL CREATE_GROUP(file_id, Station_nm, Station%N, st_id)

            CALL ADD_ATTRIBUTE(st_id, "Station name", "Test station")
            CALL WRITE_ARRAY(Station%coords, "Coordinates", st_id)
            IF (ALLOCATED(Station%obs_data)) THEN
                DO I=1, SIZE(Station%modelled_data)
                    CALL STORE_RESPONSES_DATA(st_id, I, &
                        Station%modelled_data(I))
                ENDDO
            ENDIF
            CALL CLOSE_GROUP(st_id)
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
            REAL(DP) :: W1(3), W2(3,3) 

            W1=R_ONE
            W2=R_ONE
            CALL CREATE_GROUP(st_id, Response_nm, Irp, resp_id)

            CALL ADD_ATTRIBUTE(resp_id, "Frequency", resp%freq)

            SELECTCASE (resp%resp_kind)
                
                CASE(Impedance_Tensor)
                    val_cmpx22=resp%val
                    IF (resp%I_base==INSITE_RESP) THEN
                        CALL ADD_ATTRIBUTE(resp_id, Response_kind, "Impedance Tensor")
                    ELSE
                        CALL ADD_ATTRIBUTE(resp_id, Response_kind, "Intersite Impedance Tensor")
                        CALL ADD_ATTRIBUTE(resp_id, "Base station", resp%I_base)
                    ENDIF
                    CALL WRITE_ARRAY(val_cmpx22, "Value", resp_id)
                    CALL WRITE_ARRAY(W2(1:2,1:2), "Weights", resp_id)
                CASE(Tipper)
                    val_cmpx12=RESHAPE(resp%val, SHAPE(val_cmpx12))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind, "Tipper")
                    CALL WRITE_ARRAY(val_cmpx12, "Value", resp_id)
                    CALL WRITE_ARRAY(W1(1:2), "Weights", resp_id)
                CASE(Horizontal_Electric_Tenzor)
                    val_cmpx22=resp%val
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind, "Horizontal Electric Tensor")
                    CALL ADD_ATTRIBUTE(resp_id, "Base station", resp%I_base)
                    CALL WRITE_ARRAY(val_cmpx22, "Value", resp_id)
                    CALL WRITE_ARRAY(W2(1:2,1:2), "Weights", resp_id)
                CASE(Horizontal_Magnetic_Tenzor)
                    val_cmpx22=resp%val
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind, "Horizontal Magnetic Tensor")
                    CALL ADD_ATTRIBUTE(resp_id, "Base station", resp%I_base)
                    CALL WRITE_ARRAY(val_cmpx22, "Value", resp_id)
                    CALL WRITE_ARRAY(W2(1:2,1:2), "Weights", resp_id)
                CASE(Generalized_Impedance)
                    val_cmpx33=resp%val
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind, "Generalized Impedance Tensor")
                    CALL WRITE_ARRAY(val_cmpx33, "Value", resp_id)
                    CALL WRITE_ARRAY(W2(1:3,1:3), "Weights", resp_id)
                CASE (Total_Electric_Field)
                    val_cmpx3=RESHAPE(resp%val, SHAPE(val_cmpx3))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind, "Total Electric Field")
                    CALL WRITE_ARRAY(val_cmpx3, "Value", resp_id)
                    CALL WRITE_ARRAY(W1(1:3), "Weights", resp_id)
                CASE (Total_Magnetic_Field)
                    val_cmpx3=RESHAPE(resp%val, SHAPE(val_cmpx3))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind, "Total Magnetic Field")
                    CALL WRITE_ARRAY(val_cmpx3, "Value", resp_id)
                    CALL WRITE_ARRAY(W1(1:3), "Weights", resp_id)
                CASE(Apparent_Resistivity)
                    val_real22=REAL(resp%val, DP)
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind, "Apparent Resistivity")
                    CALL WRITE_ARRAY(val_real22, "Value", resp_id)
                    CALL WRITE_ARRAY(W2(1:2,1:2), "Weights", resp_id)
                CASE(Impedance_Phase)
                    val_real22=REAL(resp%val, DP)
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind, "Impedance Phase")
                    CALL WRITE_ARRAY(val_real22, "Value", resp_id)
                    CALL WRITE_ARRAY(W2(1:2,1:2), "Weights", resp_id)
                CASE(C_response)
                    val_cmpx1=RESHAPE(resp%val, SHAPE(val_cmpx1))
                    CALL ADD_ATTRIBUTE(resp_id, Response_kind, "C response")
                    CALL WRITE_ARRAY(val_cmpx1, "Value", resp_id)
                    CALL WRITE_ARRAY(W1(1:1), "Weights", resp_id)
                CASE DEFAULT
                    CALL LOGGER_ERROR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__)
                STOP 25
            ENDSELECT
            CALL CLOSE_GROUP(resp_id)
        ENDSUBROUTINE
ENDMODULE
