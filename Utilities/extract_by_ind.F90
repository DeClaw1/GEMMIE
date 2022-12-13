PROGRAM EXTRACT_BY_INDEX
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE LOGGER_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE HDF5
    IMPLICIT NONE


    CHARACTER(len=*), PARAMETER :: flag_input='--input'
    CHARACTER(len=*), PARAMETER :: flag_index_file='--filter'
    CHARACTER(len=*), PARAMETER :: flag_output='--output'

    CHARACTER(len=:), ALLOCATABLE :: fin_nm
    CHARACTER(len=:), ALLOCATABLE :: fout_nm
    CHARACTER(len=:), ALLOCATABLE :: find_nm

    CHARACTER(len=2048) :: elem_name
    INTEGER :: I, J
    INTEGER :: Nelem,  N_in, Max_ind, Km
    INTEGER :: tp, h5_error
    INTEGER(HID_T) :: file_in_id, file_out_id
    REAL(DP), ALLOCATABLE :: A(:), B(:)    
    INTEGER, ALLOCATABLE :: IND(:), dims(:)


    CALL INITTIMER

    CALL INITILIZE_LOGGER("Extract data from GEMMIE output file by indecies in arrays ", .FALSE.)

    CALL PARSE_ARGS(fin_nm, fout_nm, find_nm)

    CALL INIT_WORK_WITH_HDF5()

    CALL OPEN_FILE_RD(find_nm, file_in_id)
    CALL GET_DIMENSIONS(file_in_id, 'index_list', dims)
    Nelem=dims(1)
    ALLOCATE(IND(Nelem), B(Nelem))
    CALL READ_ARRAY(file_in_id, 'index_list', IND )
    CALL FINALIZE_WORK_WITH_FILE(file_in_id)
    Max_ind=MAXVAL(IND)
    CALL OPEN_FILE_RD(fin_nm, file_in_id)

    CALL h5gn_members_f(file_in_id, ".", Km, h5_error)
    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

    CALL CREATE_EMPTY_FILE(fout_nm)
    CALL OPEN_FILE_RW(fout_nm, file_out_id)

    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    DO I = 0, Km - 1
        IF (ALLOCATED(dims)) DEALLOCATE(dims)
        IF (ALLOCATED(A)) DEALLOCATE(A)
        CALL h5gget_obj_info_idx_f(file_in_id, ".", I, elem_name, tp, &
            h5_error)
        IF (tp/=H5G_DATASET_F) CYCLE

        CALL GET_DIMENSIONS(file_in_id, TRIM(elem_name), dims)
        IF (SIZE(dims)/=1) THEN
            CALL LOGGER("Dataset "//TRIM(elem_name)//" is not 1-D")
            CYCLE
        ENDIF

        N_in=dims(1)
        IF (N_in< Max_ind) THEN
            CALL LOGGER("Size of dataset "//TRIM(elem_name)//" is smaller then last index")
            CALL PRINTF_LOG("Size of dataset "//TRIM(elem_name), N_in)
            CALL PRINTF_LOG("Maximal index ", Max_ind)
            CALL LOGGER("Dataset "//TRIM(elem_name)//" will be ignored")
            CYCLE
        ENDIF

        ALLOCATE(A(N_in))
        CALL READ_ARRAY(file_in_id, TRIM(elem_name), A)
        DO J=1, Nelem
            B(J)=A(IND(J))
        ENDDO
        CALL WRITE_ARRAY(B, TRIM(elem_name),file_out_id )
    ENDDO

    CALL COPY_MAIN_ATTRIBUTES(file_in_id, file_out_id)

    CALL FINALIZE_WORK_WITH_FILE(file_in_id)
    CALL FINALIZE_WORK_WITH_FILE(file_out_id)
    CALL FINALIZE_WORK_WITH_HDF5()
    CALL LOGGER("Done")

    CONTAINS 

    SUBROUTINE PARSE_ARGS(fin, fout, find)
        CHARACTER(len=:), ALLOCATABLE,  INTENT(OUT) :: fin, fout, find
        INTEGER :: I, N
        CHARACTER(len=1024) :: arg
        N=COMMAND_ARGUMENT_COUNT()
        I=1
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
                 CASE(flag_index_file)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: find)
                    find=TRIM(arg)
                 CASE DEFAULT
                     CALL LOGGER("The unknown flag: "//TRIM(arg)//" will be ignored")
         ENDSELECT
            I=I+1
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE COPY_MAIN_ATTRIBUTES(file_in, file_out)
        INTEGER(HID_T) :: file_in, file_out
        REAL(DP) :: freq
        CHARACTER (len=1024) :: src_tp
        freq=-R_ONE
        CALL READ_ATTRIBUTE_IF_DEFINED(file_in, "Frequency", freq)
        IF (freq>0)  CALL ADD_ATTRIBUTE(file_out, "Frequency", freq)
        src_tp=''
        CALL READ_ATTRIBUTE_IF_DEFINED(file_in, "Source type", src_tp)
        IF (src_tp/='')  CALL ADD_ATTRIBUTE(file_out, "Source type", TRIM(src_tp))

    ENDSUBROUTINE

    
ENDPROGRAM
