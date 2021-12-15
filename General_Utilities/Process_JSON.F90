MODULE PROCESS_JSON
    USE FSON
    USE FSON_VALUE_M, ONLY: FSON_VALUE_COUNT, FSON_VALUE_GET,&
        & CALL_ERROR_STOP, SET_ERROR_STOP_FUNC
    USE LOGGER_MODULE
    USE IO_UTILITIES
    USE MPI_UTILITIES_MODULE
    IMPLICIT NONE
    PRIVATE
    CHARACTER(len=:), ALLOCATABLE, PROTECTED :: json_fname
    PUBLIC :: PARSE_JSON, UNSET_JSON_FNAME
    PUBLIC :: FSON_VALUE,  FSON_VALUE_COUNT, FSON_VALUE_GET, FSON_GET, FSON_DESTROY
    PUBLIC :: IS_STRING_VALUE, IS_REAL_VALUE, IS_ARRAY_VALUE, IS_STRUCTURE
CONTAINS

    
    SUBROUTINE PARSE_JSON(fname, mpi, res) 
        CHARACTER(LEN=*),INTENT(IN)::fname
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FSON_VALUE), POINTER, INTENT(OUT):: res
        CHARACTER(len=:), ALLOCATABLE :: str_json
        IF (mpi%master) THEN
            CALL SET_JSON_FNAME(fname)
            CALL READ_WHOLE_FILE_TO_STRING(fname, str_json)
        ENDIF
        IF (mpi%comm_size/=1) CALL BROADCAST(str_json, mpi)
        res=>fson_parse(str=str_json)
    ENDSUBROUTINE

    SUBROUTINE ERR_STOP_IN_JSON(msg, U)
        CHARACTER(len=*), INTENT(IN) :: msg
        INTEGER, OPTIONAL, INTENT(IN) :: U
        INTEGER::ERR
        CHARACTER(LEN=1024)::fname
        IF (PRESENT(U)) THEN
            IF (U>0) THEN
                INQUIRE(UNIT=U, NAME=FNAME,IOSTAT=ERR)
                IF (ERR==0) THEN
                    CALL LOGGER_ERROR("In file "//trim(fname)//trim(msg))
                    CLOSE(U)
                ELSE
                    CALL LOGGER_ERROR("In FSON: "//trim(msg))
                    CALL LOGGER_ERROR( "FILE NAME AND UNIT ARE UNKNOWN")
                ENDIF
            ELSE
                CALL LOGGER_ERROR("ERROR in FSON "//trim(msg))
            ENDIF
        ELSEIF (allocated(json_fname)) THEN
            CALL LOGGER_ERROR("In file "//trim(json_fname)//" : "//trim(msg))
        ELSE
            CALL LOGGER_ERROR(msg)
        ENDIF
        CALL FINALIZE_GEMMIE()
        STOP  6
    ENDSUBROUTINE

    SUBROUTINE SET_JSON_FNAME(fname)
        CHARACTER(LEN=*),INTENT(IN)::fname
        IF (ALLOCATED(json_fname)) DEALLOCATE(json_fname)
        ALLOCATE(CHARACTER(LEN=LEN_TRIM(fname))::json_fname)
        json_fname=TRIM(fname)
        CALL SET_JSON_STOP_FUNC()
    ENDSUBROUTINE 

    SUBROUTINE SET_JSON_STOP_FUNC()
        PROCEDURE(call_error_stop), POINTER :: err_stop
        err_stop=>ERR_STOP_IN_JSON
        CALL SET_ERROR_STOP_FUNC(err_stop)
    ENDSUBROUTINE

    SUBROUTINE UNSET_JSON_FNAME()
        IF (ALLOCATED(json_fname)) DEALLOCATE(json_fname)
    ENDSUBROUTINE


    FUNCTION GET_VALUE_TYPE(p_json, path) RESULT(RES)
        TYPE(fson_value),POINTER, INTENT(IN) :: p_json
        CHARACTER(len=*), INTENT(IN) :: path
        INTEGER :: RES
        TYPE(fson_value),POINTER :: tmp
        CALL FSON_GET(p_json, path, tmp)
        RES=tmp%value_type
    ENDFUNCTION

    FUNCTION IS_STRING_VALUE(p_json, path) RESULT(RES)
        USE FSON_VALUE_M
        TYPE(fson_value),POINTER, INTENT(IN) :: p_json
        CHARACTER(len=*), INTENT(IN) :: path
        LOGICAL :: RES
        RES=GET_VALUE_TYPE(p_json, path)==TYPE_STRING
    ENDFUNCTION

    FUNCTION IS_STRUCTURE(p_json, path) RESULT(RES)
        USE FSON_VALUE_M
        TYPE(fson_value),POINTER, INTENT(IN) :: p_json
        CHARACTER(len=*), INTENT(IN) :: path
        LOGICAL :: RES
        RES=GET_VALUE_TYPE(p_json, path)==TYPE_OBJECT
    ENDFUNCTION

    FUNCTION IS_REAL_VALUE(p_json, path) RESULT(RES)
        USE FSON_VALUE_M
        TYPE(fson_value),POINTER, INTENT(IN) :: p_json
        CHARACTER(len=*), INTENT(IN) :: path
        LOGICAL :: RES
        RES=GET_VALUE_TYPE(p_json, path)==TYPE_REAL
        RES=RES .OR. GET_VALUE_TYPE(p_json, path)==TYPE_INTEGER
    ENDFUNCTION

    FUNCTION IS_ARRAY_VALUE(p_json, path) RESULT(RES)
        USE FSON_VALUE_M
        TYPE(fson_value),POINTER, INTENT(IN) :: p_json
        CHARACTER(len=*), INTENT(IN) :: path
        LOGICAL :: RES
        RES=GET_VALUE_TYPE(p_json, path)==TYPE_ARRAY
    ENDFUNCTION
ENDMODULE
