MODULE HDF5_IO_UTILITIES_MODULE     
    USE PRECISION_CONTROL_MODULE
    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE
    USE HDF5 ! This module contains all necessary modules 
    IMPLICIT NONE
    PRIVATE 

    INTERFACE WRITE_ARRAY_AS_1D  ! Last 1 means that array in HDF5 format will be 1D!
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_11
        MODULE PROCEDURE ADD_REAL_DATA_SET_11
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_21
        MODULE PROCEDURE ADD_REAL_DATA_SET_21
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_31
        MODULE PROCEDURE ADD_REAL_DATA_SET_31
    ENDINTERFACE

    INTERFACE WRITE_ARRAY
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_DIST_4
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_DIST_3
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_DIST_2
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_DIST_6
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_DIST_7
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_1
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_2
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_3
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_6
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_7
        MODULE PROCEDURE ADD_REAL_DATA_SET_DIST_1
        MODULE PROCEDURE ADD_REAL_DATA_SET_DIST_2
        MODULE PROCEDURE ADD_REAL_DATA_SET_DIST_3
        MODULE PROCEDURE ADD_REAL_DATA_SET_DIST_6
        MODULE PROCEDURE ADD_REAL_DATA_SET_DIST_7
        MODULE PROCEDURE ADD_REAL_DATA_SET_1
        MODULE PROCEDURE ADD_REAL_DATA_SET_2
        MODULE PROCEDURE ADD_REAL_DATA_SET_3
        MODULE PROCEDURE ADD_REAL_DATA_SET_6
        MODULE PROCEDURE ADD_REAL_DATA_SET_7


        MODULE PROCEDURE ADD_INTEGER_DATA_SET_DIST_3
        MODULE PROCEDURE ADD_INTEGER_DATA_SET_3
        MODULE PROCEDURE ADD_INTEGER_DATA_SET_1
        MODULE PROCEDURE ADD_LOGICAL_DATA_SET_1
    ENDINTERFACE

    INTERFACE READ_ARRAY
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_DIST_1
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_DIST_3
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_DIST_4
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_DIST_2
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_DIST_6
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_DIST_7
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_1
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_3
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_4
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_2
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_6
        MODULE PROCEDURE GET_COMPLEX_DATA_SET_7
        MODULE PROCEDURE GET_REAL_DATA_SET_DIST_3
        MODULE PROCEDURE GET_REAL_DATA_SET_DIST_2
        MODULE PROCEDURE GET_REAL_DATA_SET_DIST_1
        MODULE PROCEDURE GET_REAL_DATA_SET_DIST_6
        MODULE PROCEDURE GET_REAL_DATA_SET_DIST_7
        MODULE PROCEDURE GET_REAL_DATA_SET_1
        MODULE PROCEDURE GET_REAL_DATA_SET_2
        MODULE PROCEDURE GET_REAL_DATA_SET_3
        MODULE PROCEDURE GET_REAL_DATA_SET_6
        MODULE PROCEDURE GET_REAL_DATA_SET_7

        MODULE PROCEDURE GET_INTEGER_DATA_SET_DIST_3
        MODULE PROCEDURE GET_INTEGER_DATA_SET_3
        MODULE PROCEDURE GET_INTEGER_DATA_SET_1
        MODULE PROCEDURE GET_LOGICAL_DATA_SET_1

    ENDINTERFACE

    INTERFACE ADD_ATTRIBUTE
        MODULE PROCEDURE ADD_STRING_ATTRIBUTE_BY_ID
        MODULE PROCEDURE ADD_REAL_ATTRIBUTE_BY_ID
        MODULE PROCEDURE ADD_INTEGER_ATTRIBUTE_BY_ID
        MODULE PROCEDURE ADD_STRING_ATTRIBUTE_BY_NAME
        MODULE PROCEDURE ADD_REAL_ATTRIBUTE_BY_NAME
    ENDINTERFACE

    INTERFACE READ_ATTRIBUTE_IF_DEFINED
        MODULE PROCEDURE READ_REAL_ATTRIBUTE_BY_NAME
        MODULE PROCEDURE READ_INTEGER_ATTRIBUTE_BY_NAME
        MODULE PROCEDURE READ_STRING_ATTRIBUTE_BY_NAME
    ENDINTERFACE

    INTERFACE CREATE_EMPTY_FILE
        MODULE PROCEDURE CREATE_EMPTY_FILE_SERIAL
        MODULE PROCEDURE CREATE_EMPTY_FILE_MPI
    ENDINTERFACE

    INTERFACE OPEN_FILE_RW
        MODULE PROCEDURE OPEN_FILE_RW_SERIAL
        MODULE PROCEDURE OPEN_FILE_RW_MPI
    ENDINTERFACE
    
    INTERFACE OPEN_OR_CREATE_FILE_RW
        MODULE PROCEDURE OPEN_OR_CREATE_FILE_SERIAL
        MODULE PROCEDURE OPEN_OR_CREATE_FILE_MPI
    ENDINTERFACE

    INTERFACE CREATE_GROUP
        MODULE PROCEDURE CREATE_GROUP_BY_TEMPLATE
        MODULE PROCEDURE CREATE_GROUP_BY_NAME
    ENDINTERFACE


    INTERFACE OPEN_FILE_RD
        MODULE PROCEDURE OPEN_FILE_RD_SERIAL
        MODULE PROCEDURE OPEN_FILE_RD_MPI
    ENDINTERFACE

    INTERFACE FINALIZE_WORK_WITH_FILE
        MODULE PROCEDURE FINALIZE_WORK_WITH_FILE_SERIAL
        MODULE PROCEDURE FINALIZE_WORK_WITH_FILE_MPI
    ENDINTERFACE
    
    INTERFACE READ_FIELD_FROM_FILE
        MODULE PROCEDURE READ_FIELD_FROM_FILE_FNAME
        MODULE PROCEDURE READ_FIELD_FROM_FILE_FID
    ENDINTERFACE



    INTEGER, PUBLIC, PARAMETER :: HDF5_NO_COMPRESSION_LEVEL=0
    INTEGER, PUBLIC, PARAMETER :: HDF5_MIN_COMPRESSION_LEVEL=3
    INTEGER, PUBLIC, PARAMETER :: HDF5_MAX_COMPRESSION_LEVEL=9
    INTEGER :: DEFAULT_COMPRESSION=HDF5_NO_COMPRESSION_LEVEL
    CHARACTER(len=*), PUBLIC, PARAMETER :: Re_prefix="Re_"
    CHARACTER(len=*), PUBLIC, PARAMETER :: Im_prefix="Im_"
    
    INTEGER, PARAMETER :: TRUE_INT=1 
    INTEGER, PARAMETER :: FALSE_INT=0 

    PUBLIC :: ADD_ATTRIBUTE
   
    PUBLIC :: CREATE_GROUP, CLOSE_GROUP, OBJECT_EXISTS
    PUBLIC :: GET_GROUPS_NUMBER_BY_TEMPLATE, GET_GROUP_ID_BY_TEMPLATE_N
    PUBLIC :: READ_ATTRIBUTE_IF_DEFINED
    PUBLIC :: WRITE_CURRENTS_TO_FILE, READ_FIELD_FROM_FILE
    PUBLIC :: WRITE_ARRAY, WRITE_ARRAY_AS_1D, READ_ARRAY
    PUBLIC :: ADD_STRING_ATTRIBUTE_TO_CMPLX_DSET
    PUBLIC :: INIT_WORK_WITH_HDF5, INIT_WORK_WITH_FILE, CREATE_EMPTY_FILE
    PUBLIC :: OPEN_FILE_RW, OPEN_FILE_RD, OPEN_OR_CREATE_FILE_RW
    PUBLIC :: FINALIZE_WORK_WITH_HDF5, FINALIZE_WORK_WITH_FILE
    PUBLIC :: HID_T, CHECK_STOP_HDF5

    PUBLIC :: COPY_GROUP, COPY_BY_TEMPLATE
    PUBLIC :: OPEN_FILE_BY_IMAGE_RD_MPI
    PUBLIC :: OPEN_FILE_IMAGE_RD, LOAD_FILE_TO_BUFFER
    PUBLIC :: GET_DIMENSIONS
    PUBLIC :: SET_DEFAULT_COMPRESSION
CONTAINS

    SUBROUTINE SET_DEFAULT_COMPRESSION(N)
        INTEGER, INTENT(IN) :: N
        DEFAULT_COMPRESSION=N   
    ENDSUBROUTINE

    SUBROUTINE GET_GROUPS_NUMBER_BY_TEMPLATE(file_id, template, min_num, max_num, gr_num )

        INTEGER(HID_T), INTENT(IN) :: file_id         
        CHARACTER(LEN=*), INTENT(IN) :: template
        INTEGER, INTENT(OUT) :: min_num, max_num, gr_num
        INTEGER :: tp 
        INTEGER :: nmembers 
        INTEGER     ::  I, K, Nt, I_grp
        INTEGER     ::   h5_error 
        CHARACTER(LEN=LEN(template)+128) :: group_name

        CALL h5gn_members_f(file_id, ".", nmembers, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        max_num=-HUGE(max_num)
        min_num=HUGE(min_num)
        Nt=LEN_TRIM(template)
        K=0
        DO I = 0, nmembers - 1
            CALL h5gget_obj_info_idx_f(file_id, ".", I, group_name, tp, &
                h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            IF (group_name(1:Nt )==template) THEN
                READ(group_name(Nt+1:), *) I_grp
                max_num=MAX(I_grp, max_num)
                min_num=MIN(I_grp, min_num)
                K=K+1
            ENDIF
        ENDDO
        gr_num=K
    ENDSUBROUTINE

    SUBROUTINE COPY_BY_TEMPLATE(file_id_in, template, as_template, file_id_out )
        INTEGER(HID_T), INTENT(IN) :: file_id_in         
        CHARACTER(LEN=*), INTENT(IN) :: template
        LOGICAL, INTENT(IN) :: as_template
        INTEGER(HID_T), INTENT(IN) :: file_id_out         
        INTEGER :: tp 
        INTEGER :: nmembers 
        INTEGER     ::  I,  Nt
        INTEGER     ::   h5_error 
        CHARACTER(LEN=LEN(template)+128) :: group_name

        CALL h5gn_members_f(file_id_in, ".", nmembers, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        Nt=LEN_TRIM(template)
        DO I = 0, nmembers - 1
            CALL h5gget_obj_info_idx_f(file_id_in, ".", I, group_name, tp, &
                h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            IF (group_name(1:Nt )==template .EQV. as_template ) THEN
                CALL COPY_GROUP(file_id_in, file_id_out, TRIM(group_name))
            ENDIF
        ENDDO
    ENDSUBROUTINE

    FUNCTION OBJECT_EXISTS(file_id, obj_name, mpi) RESULT(RES)
        INTEGER(HID_T), INTENT(IN) :: file_id 
        CHARACTER(len=*), INTENT(IN) :: obj_name
        TYPE(MPI_STATE_TYPE), INTENT(IN), OPTIONAL :: mpi
        LOGICAL :: RES       
        INTEGER ::   h5_error

        IF ( .NOT. PRESENT(mpi)) THEN
            CALL h5lexists_f(file_id, obj_name, RES, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            RETURN
        ENDIF

        IF (mpi%master) THEN
            CALL h5lexists_f(file_id, obj_name, RES, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ENDIF
        CALL BROADCAST(RES, mpi)
    ENDFUNCTION


    SUBROUTINE READ_REAL_ATTRIBUTE_BY_NAME(group_id, attr_name, val) 
        INTEGER(HID_T), INTENT(IN) :: group_id 
        CHARACTER(LEN=*), INTENT(IN) :: attr_name        
        REAL(DP), INTENT(INOUT) :: val        
        INTEGER(HID_T) :: attr_id
        INTEGER(HSIZE_T), DIMENSION(0) :: tmp_dims
        INTEGER     ::   h5_error 
        LOGICAL :: attr_exists 
        CALL h5aexists_f(group_id, attr_name, attr_exists, h5_error)
        IF (attr_exists) THEN
            CALL h5aopen_f(group_id, attr_name, attr_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5aread_f( attr_id, H5T_NATIVE_DOUBLE, val, tmp_dims, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5aclose_f(attr_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE READ_INTEGER_ATTRIBUTE_BY_NAME(group_id, attr_name, val) 
        INTEGER(HID_T), INTENT(IN) :: group_id 
        CHARACTER(LEN=*), INTENT(IN) :: attr_name        
        INTEGER, INTENT(INOUT) :: val        
        INTEGER(HID_T) :: attr_id
        INTEGER(HSIZE_T), DIMENSION(0) :: tmp_dims
        INTEGER     ::   h5_error
        LOGICAL :: attr_exists 
        CALL h5aexists_f(group_id, attr_name, attr_exists, h5_error)
        IF (attr_exists) THEN
            CALL h5aopen_f(group_id, attr_name, attr_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5aread_f( attr_id, H5T_NATIVE_INTEGER, val, tmp_dims, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5aclose_f(attr_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE READ_STRING_ATTRIBUTE_BY_NAME(group_id, attr_name, val) 
        INTEGER(HID_T), INTENT(IN) :: group_id 
        CHARACTER(LEN=*), INTENT(IN) :: attr_name        
        CHARACTER(LEN=*), INTENT(INOUT) :: val        
        INTEGER(HID_T) :: attr_id
        INTEGER(HSIZE_T), DIMENSION(0) :: tmp_dims
        INTEGER     ::   h5_error 
        LOGICAL :: attr_exists 
        INTEGER (HID_T) :: attr_type
        CALL h5aexists_f(group_id, attr_name, attr_exists, h5_error)
        IF (attr_exists) THEN
            CALL h5aopen_f(group_id, attr_name, attr_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL H5Aget_type_f(attr_id, attr_type, h5_error)

            CALL h5aread_f( attr_id, attr_type, val, tmp_dims, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5aclose_f(attr_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ENDIF
    ENDSUBROUTINE



    FUNCTION GET_GROUP_ID_BY_TEMPLATE_N(file_id, template, N, check) RESULT(RES)
        INTEGER(HID_T), INTENT(IN) :: file_id       
        CHARACTER(len=*), INTENT(IN):: template
        INTEGER, INTENT(IN) :: N
        LOGICAL, INTENT(OUT), OPTIONAL :: check
        INTEGER(HID_T) :: RES
        CHARACTER(len=20) :: num
        CHARACTER(len=20+LEN_TRIM(template)) :: gr_name
        INTEGER     ::   h5_error
        LOGICAL :: chk 
        WRITE(num, *)  N
        gr_name=TRIM(template)//ADJUSTL(num)
        chk=OBJECT_EXISTS(file_id, trim(gr_name))
        IF (PRESENT(check)) THEN
            check=chk
            IF (.NOT. check) RETURN 
        ENDIF
        IF (chk) THEN
            CALL h5gopen_f(file_id, trim(gr_name), RES, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ELSE
            CALL CREATE_GROUP_BY_NAME(file_id, trim(gr_name), RES)
        ENDIF
    ENDFUNCTION

    SUBROUTINE CREATE_GROUP_BY_TEMPLATE(file_id, template, N, gr_id)
        INTEGER(HID_T), INTENT(IN) :: file_id       
        CHARACTER(len=*), INTENT(IN):: template
        INTEGER, INTENT(IN) :: N
        INTEGER(HID_T), INTENT(OUT) :: gr_id       
        CHARACTER(len=20) :: num
        CHARACTER(len=20+LEN_TRIM(template)) :: gr_name
        WRITE(num, *)  N
        gr_name=TRIM(template)//ADJUSTL(num)
        CALL CREATE_GROUP_BY_NAME(file_id, TRIM(gr_name), gr_id)
    ENDSUBROUTINE

    SUBROUTINE CREATE_GROUP_BY_NAME(file_id, gr_name, gr_id)
        INTEGER(HID_T), INTENT(IN) :: file_id       
        CHARACTER(len=*), INTENT(IN):: gr_name
        INTEGER(HID_T), INTENT(OUT) :: gr_id       
        INTEGER :: h5_error
        CALL h5gcreate_f(file_id, trim(gr_name), gr_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE COPY_GROUP(file_in, file_out, gr_name, name_out)
        INTEGER(HID_T), INTENT(IN) :: file_in, file_out       
        CHARACTER(len=*), INTENT(IN):: gr_name
        CHARACTER(len=*), OPTIONAL, INTENT(IN):: name_out
        INTEGER :: h5_error
        IF (PRESENT(name_out)) THEN
            CALL h5ocopy_f(file_in, trim(gr_name), file_out, trim(name_out), h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ELSE
            CALL h5ocopy_f(file_in, trim(gr_name), file_out, trim(gr_name), h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CLOSE_GROUP(gr_id)
        INTEGER(HID_T), INTENT(IN) :: gr_id       
        INTEGER :: h5_error
        CALL h5gclose_f(gr_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE ADD_STRING_ATTRIBUTE_BY_ID(dset_id, attr_name, attr_val)
        INTEGER(HID_T) , INTENT(IN):: dset_id         
        CHARACTER(LEN=*), INTENT(IN) ::attr_name
        CHARACTER(LEN=*), INTENT(IN) ::attr_val
        INTEGER :: h5_error
        INTEGER(HSIZE_T) :: adims(1), str_len
        INTEGER(HID_T) :: attr_id       
        INTEGER(HID_T) :: aspace_id     
        INTEGER(HID_T) :: atype_id    
        LOGICAL :: attr_exists
        CALL h5aexists_f(dset_id, attr_name, attr_exists, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        IF (attr_exists) THEN
            CALL h5adelete_f(dset_id, attr_name, h5_error) 
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ENDIF
        adims=0
        CALL h5screate_simple_f(0, adims, aspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5tcopy_f(H5T_NATIVE_CHARACTER, atype_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        str_len=LEN(attr_val)
        CALL h5tset_size_f(atype_id, str_len , h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5acreate_f(dset_id, TRIM(ADJUSTL(attr_name)), &
            atype_id, aspace_id, attr_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5awrite_f(attr_id, atype_id, attr_val, adims, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5aclose_f(attr_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5sclose_f(aspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_ATTRIBUTE_BY_ID(dset_id, attr_name, attr_val)
        INTEGER(HID_T) , INTENT(IN):: dset_id         
        CHARACTER(LEN=*), INTENT(IN) ::attr_name
        REAL(DP), INTENT(IN) ::attr_val
        INTEGER :: h5_error
        INTEGER(HSIZE_T) :: adims(1)
        INTEGER(HID_T) :: attr_id       
        INTEGER(HID_T) :: aspace_id     
        INTEGER(HID_T) :: atype_id      
        adims=0
        CALL h5screate_simple_f(0, adims, aspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5tcopy_f(H5T_NATIVE_DOUBLE, atype_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5acreate_f(dset_id, TRIM(ADJUSTL(attr_name)), atype_id, aspace_id, attr_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5awrite_f(attr_id, atype_id, attr_val, adims, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5aclose_f(attr_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5sclose_f(aspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE ADD_INTEGER_ATTRIBUTE_BY_ID(dset_id, attr_name, attr_val)
        INTEGER(HID_T) , INTENT(IN):: dset_id         
        CHARACTER(LEN=*), INTENT(IN) ::attr_name
        INTEGER, INTENT(IN) ::attr_val
        INTEGER :: h5_error
        INTEGER(HSIZE_T) :: adims(1)
        INTEGER(HID_T) :: attr_id       
        INTEGER(HID_T) :: aspace_id     
        INTEGER(HID_T) :: atype_id      
        adims=0
        CALL h5screate_simple_f(0, adims, aspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5tcopy_f(H5T_NATIVE_INTEGER, atype_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5acreate_f(dset_id, TRIM(ADJUSTL(attr_name)), atype_id, aspace_id, attr_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5awrite_f(attr_id, atype_id, attr_val, adims, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5aclose_f(attr_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5sclose_f(aspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE ADD_STRING_ATTRIBUTE_BY_NAME(file_id, dset_name, attr_name, attr_val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(len=*), INTENT(IN) :: dset_name, attr_name
        CHARACTER(len=*), INTENT(IN) :: attr_val
        INTEGER(HID_T) :: dset_id       
        INTEGER :: h5_error 
        CALL h5dopen_f(file_id, TRIM(ADJUSTL(dset_name)), dset_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL ADD_ATTRIBUTE(dset_id, attr_name, attr_val)
        CALL h5dclose_f(dset_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_ATTRIBUTE_BY_NAME(file_id, dset_name, attr_name, attr_val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(len=*), INTENT(IN) :: dset_name, attr_name
        REAL(DP), INTENT(IN) :: attr_val
        INTEGER(HID_T) :: dset_id      
        INTEGER :: h5_error 
        CALL h5dopen_f(file_id, TRIM(ADJUSTL(dset_name)), dset_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL ADD_ATTRIBUTE(dset_id, attr_name, attr_val)
        CALL h5dclose_f(dset_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE ADD_STRING_ATTRIBUTE_TO_CMPLX_DSET(file_id, dset_name, attr_name, attr_val, mpi)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(len=*), INTENT(IN) :: dset_name, attr_name
        CHARACTER(len=*), INTENT(IN) :: attr_val
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        IF (mpi%master) THEN
            CALL ADD_ATTRIBUTE(file_id, Re_prefix//TRIM(dset_name), attr_name, attr_val)
            CALL ADD_ATTRIBUTE(file_id, Im_prefix//TRIM(dset_name), attr_name, attr_val)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_DIST_2(val, mpi, val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE GET_COMPLEX_DATA_SET_DIST_2(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(OUT) :: val(:,:)
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_DIST_3(val, mpi, val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_DIST_4(val, mpi, val_name, file_id, out_type, c_level)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER ,OPTIONAL, INTENT(IN) ::c_level
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        IF (PRESENT(c_level) ) THEN
            CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K, c_level)
        ELSE
            CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_COMPLEX_DATA_SET_DIST_1(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(OUT) :: val(:)
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE GET_COMPLEX_DATA_SET_DIST_3(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(OUT) :: val(:,:,:)
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE GET_COMPLEX_DATA_SET_DIST_4(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(OUT) :: val(:,:,:,:)
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_DIST_6(val, mpi, val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE GET_COMPLEX_DATA_SET_DIST_6(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(OUT) :: val(:,:,:,:,:,:)
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_DIST_7(val, mpi, val_name, file_id, out_type, c_level)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) :: out_type
        INTEGER ,OPTIONAL, INTENT(IN) :: c_level
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        IF (PRESENT(c_level) ) THEN
            CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K, c_level)
        ELSE
            CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_COMPLEX_DATA_SET_DIST_7(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(OUT) :: val(:,:,:,:,:,:,:)
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_1(val, val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:)
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        TYPE(MPI_STATE_TYPE) :: mpi
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_2(val, val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:)
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        TYPE(MPI_STATE_TYPE) :: mpi
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE GET_COMPLEX_DATA_SET_1(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(OUT) :: val(:)
        TYPE(MPI_STATE_TYPE) :: mpi
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE GET_COMPLEX_DATA_SET_2(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(OUT) :: val(:,:)
        TYPE(MPI_STATE_TYPE) :: mpi
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_3(val, val_name, file_id, out_type, comp_level)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:,:)
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER, OPTIONAL, INTENT(IN) :: comp_level
        TYPE(MPI_STATE_TYPE):: mpi
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        IF (PRESENT(comp_level)) THEN
            CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K, comp_level)
        ELSE
            CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE GET_COMPLEX_DATA_SET_3(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(OUT) :: val(:,:,:)
        TYPE(MPI_STATE_TYPE):: mpi
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE
    
    SUBROUTINE GET_COMPLEX_DATA_SET_4(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(OUT) :: val(:,:,:,:)
        TYPE(MPI_STATE_TYPE):: mpi
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_6(val, val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:,:,:,:,:)
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        TYPE(MPI_STATE_TYPE) :: mpi
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE GET_COMPLEX_DATA_SET_6(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(OUT) :: val(:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE) :: mpi
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_7(val,  val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:,:,:,:,:,:)
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        TYPE(MPI_STATE_TYPE) :: mpi
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE GET_COMPLEX_DATA_SET_7(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(OUT) :: val(:,:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE) :: mpi
        CALL GET_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE


    SUBROUTINE ADD_COMPLEX_DATA_SET_NN(file_id, val_name, v_dim, val, mpi, W_type, COMP_LEVEL)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(IN) :: v_dim(:)
        COMPLEX(DP), INTENT(IN) :: val(PRODUCT(v_dim))
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(IN) :: W_type
        INTEGER, INTENT(IN), OPTIONAL :: COMP_LEVEL
        INTEGER (KIND(H5T_NATIVE_DOUBLE)) ::WR_type
        INTEGER(HID_T) :: dset_id(2)       
        INTEGER(HID_T) :: dspace_id(2), memspace(2)     
        INTEGER(HID_T) :: plist_id(2)     
        INTEGER :: h5_error
        INTEGER(HSIZE_T), DIMENSION(SIZE(v_dim)) :: dims, comp_dims, chunk_dims, offset
        INTEGER ::Na, Ma, L, I, Ip, N_loc(0:mpi%comm_size-1)
        REAL(DP), ALLOCATABLE :: TMP(:)
        COMPLEX(DP), ALLOCATABLE :: chunk(:)

        Na=v_dim(SIZE(v_dim))
        CALL GATHER_AT_MASTER(Na, mpi, N_loc)
        IF (mpi%master) THEN
            Ma=MAXVAL(N_loc)
            Na=SUM(N_loc)

            L=PRODUCT(v_dim(1:SIZE(v_dim)-1))
            ALLOCATE(TMP(L*Ma))
            ALLOCATE(chunk(L*Ma))
            dims=v_dim
            dims(SIZE(v_dim))=Na
            comp_dims=dims
            comp_dims(SIZE(v_dim))=Ma
            offset=0

            IF (PRESENT(COMP_LEVEL)) THEN
                CALL PREPARE_FOR_WRITING(file_id, Re_prefix//TRIM(ADJUSTL(val_name)),&
                    W_type, dims, comp_dims, dset_id(1), &
                    dspace_id(1), memspace(1), plist_id(1), COMP_LEVEL )

                CALL PREPARE_FOR_WRITING(file_id, Im_prefix//TRIM(ADJUSTL(val_name)),&
                    W_type, dims, comp_dims, dset_id(2), &
                    dspace_id(2), memspace(2), plist_id(2), COMP_LEVEL )
            ELSE
                CALL PREPARE_FOR_WRITING(file_id, Re_prefix//TRIM(ADJUSTL(val_name)), W_type, dims, comp_dims, dset_id(1), &
                    dspace_id(1), memspace(1), plist_id(1) )

                CALL PREPARE_FOR_WRITING(file_id, Im_prefix//TRIM(ADJUSTL(val_name)), W_type, dims, comp_dims, dset_id(2), &
                    dspace_id(2), memspace(2), plist_id(2) )
            ENDIF
            chunk_dims=dims
            offset=0
            DO Ip=0, mpi%comm_size-1
                chunk_dims(SIZE(v_dim))=N_loc(Ip)
                DO I=1,2
                    CALL h5screate_simple_f(SIZE(chunk_dims), chunk_dims, memspace(I), h5_error)
                    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                    CALL h5sselect_hyperslab_f(dspace_id(I), H5S_SELECT_SET_F, offset, chunk_dims , h5_error)  
                    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                ENDDO 
                IF (Ip>0) THEN                
                    CALL RECIEVE_ARRAY(mpi, Ip, Ip+1, chunk(1:N_loc(Ip)*L))
                ELSE
                    chunk(1:N_loc(0)*L)=val
                ENDIF

                TMP(1:N_loc(Ip)*L)=REAL(chunk(1:N_loc(Ip)*L), DP)
                CALL h5dwrite_f(dset_id(1), H5T_NATIVE_DOUBLE, TMP(1:N_loc(Ip)*L), chunk_dims, h5_error, &
                    memspace(1), dspace_id(1))
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

                TMP(1:N_loc(Ip)*L)=AIMAG(chunk(1:N_loc(Ip)*L))
                CALL h5dwrite_f(dset_id(2), H5T_NATIVE_DOUBLE, TMP(1:N_loc(Ip)*L), chunk_dims, h5_error, &
                    memspace(2), dspace_id(2))
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

                DO I=1,2
                    CALL h5sclose_f(memspace(I), h5_error)
                    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                ENDDO

                offset(SIZE(offset))=offset(SIZE(offset))+chunk_dims(SIZE(chunk_dims))
            ENDDO
            DO I=1,2
                CALL h5sclose_f(dspace_id(I), h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                CALL h5pclose_f(plist_id(I), h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                CALL h5dclose_f(dset_id(I), h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            ENDDO
        ELSE
            CALL SEND_ARRAY(val, mpi, 0, mpi%me+1)
        ENDIF


    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_DIST_1(val, mpi, val_name, file_id, out_type, c_level)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) :: out_type
        INTEGER ,OPTIONAL, INTENT(IN) :: c_level
        INTEGER :: K, cmp_level
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        cmp_level=DEFAULT_COMPRESSION
        IF (PRESENT(c_level)) cmp_level=c_level
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K, cmp_level)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_DIST_2(val, mpi, val_name, file_id, out_type, c_level)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER ,OPTIONAL, INTENT(IN) :: c_level
        INTEGER :: K, cmp_level
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        cmp_level=DEFAULT_COMPRESSION
        IF (PRESENT(c_level)) cmp_level=c_level
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K, cmp_level)
    ENDSUBROUTINE

    SUBROUTINE GET_REAL_DATA_SET_DIST_1(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(OUT) :: val(:)
        CALL GET_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE GET_REAL_DATA_SET_DIST_2(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(OUT) :: val(:,:)
        CALL GET_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_DIST_3(val, mpi, val_name, file_id, out_type, comp_level)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER, OPTIONAL, INTENT(IN) :: comp_level
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        IF (PRESENT(comp_level)) THEN
            CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K, comp_level)
        ELSE
            CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_REAL_DATA_SET_DIST_3(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(OUT) :: val(:,:,:)
        CALL GET_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE


    SUBROUTINE ADD_REAL_DATA_SET_DIST_6(val, mpi, val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE GET_REAL_DATA_SET_DIST_6(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(OUT) :: val(:,:,:,:,:,:)
        CALL GET_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_DIST_7(val, mpi, val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:,:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE GET_REAL_DATA_SET_DIST_7(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(OUT) :: val(:,:,:,:,:,:,:)
        CALL GET_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_1(val, val_name, file_id, out_type, c_level)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:)
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER ,OPTIONAL, INTENT(IN) ::c_level
        TYPE(MPI_STATE_TYPE):: mpi
        INTEGER :: K
        INTEGER :: cmp_level
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        cmp_level=DEFAULT_COMPRESSION
        IF (PRESENT(c_level)) cmp_level=c_level
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K, cmp_level)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_2(val, val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:,:)
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        TYPE(MPI_STATE_TYPE) :: mpi
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE GET_REAL_DATA_SET_1(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(OUT) :: val(:)
        TYPE(MPI_STATE_TYPE) :: mpi
        CALL GET_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE GET_REAL_DATA_SET_2(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(OUT) :: val(:,:)
        TYPE(MPI_STATE_TYPE) :: mpi
        CALL GET_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_3(val, val_name, file_id, out_type, comp_level)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:,:,:)
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER ,OPTIONAL, INTENT(IN) ::comp_level
        TYPE(MPI_STATE_TYPE):: mpi
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        IF (PRESENT(comp_level)) THEN
            CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K, comp_level)
        ELSE
            CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_REAL_DATA_SET_3(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(OUT) :: val(:,:,:)
        TYPE(MPI_STATE_TYPE):: mpi
        CALL GET_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE


    SUBROUTINE ADD_REAL_DATA_SET_6(val, val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:,:,:,:,:,:)
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        TYPE(MPI_STATE_TYPE) :: mpi
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE GET_REAL_DATA_SET_6(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(OUT) :: val(:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE) :: mpi
        CALL GET_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_7(val,  val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:,:,:,:,:,:,:)
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        TYPE(MPI_STATE_TYPE) :: mpi
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE GET_REAL_DATA_SET_7(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(OUT) :: val(:,:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE) :: mpi
        CALL GET_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_NN(file_id, val_name, v_dim, val, mpi, W_type, COMP_LEVEL)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(IN) :: v_dim(:)
        REAL(DP), INTENT(IN) :: val(PRODUCT(v_dim))
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(IN) :: W_type
        INTEGER, OPTIONAL, INTENT(IN) :: COMP_LEVEL
        INTEGER (KIND(H5T_NATIVE_DOUBLE)) ::WR_type
        INTEGER(HID_T) :: dset_id       
        INTEGER(HID_T) :: dspace_id, memspace     
        INTEGER(HID_T) :: plist_id     
        INTEGER :: h5_error
        INTEGER(HSIZE_T), DIMENSION(SIZE(v_dim)) :: dims, comp_dims, chunk_dims, offset
        INTEGER ::Na, Ma, L, I, Ip, N_loc(0:mpi%comm_size-1)
        REAL(DP), ALLOCATABLE :: chunk(:)

        Na=v_dim(SIZE(v_dim))
        CALL GATHER_AT_MASTER(Na, mpi, N_loc)
        IF (mpi%master) THEN
            Ma=MAXVAL(N_loc)
            Na=SUM(N_loc)

            L=PRODUCT(v_dim(1:SIZE(v_dim)-1))
            ALLOCATE(chunk(L*Ma))
            dims=v_dim
            dims(SIZE(v_dim))=Na
            comp_dims=dims
            comp_dims(SIZE(v_dim))=Ma
            offset=0
            IF (PRESENT(COMP_LEVEL)) THEN
                CALL PREPARE_FOR_WRITING(file_id, val_name, W_type, dims, comp_dims, dset_id, &
                    dspace_id, memspace, plist_id, COMP_LEVEL)
            ELSE
                CALL PREPARE_FOR_WRITING(file_id, val_name, W_type, dims, comp_dims, dset_id, &
                    dspace_id, memspace, plist_id)
            ENDIF

            chunk_dims=dims
            offset=0
            DO Ip=0, mpi%comm_size-1
                chunk_dims(SIZE(v_dim))=N_loc(Ip)
                CALL h5screate_simple_f(SIZE(chunk_dims), chunk_dims, memspace, h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                CALL h5sselect_hyperslab_f(dspace_id, H5S_SELECT_SET_F, offset, chunk_dims , h5_error)  
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                IF (Ip>0) THEN                
                    CALL RECIEVE_ARRAY(mpi, Ip, Ip+1, chunk(1:N_loc(Ip)*L))
                ELSE
                    chunk(1:N_loc(0)*L)=val
                ENDIF

                CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, chunk(1:N_loc(Ip)*L), chunk_dims, h5_error, &
                    memspace, dspace_id)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

                CALL h5sclose_f(memspace, h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

                offset(SIZE(offset))=offset(SIZE(offset))+chunk_dims(SIZE(chunk_dims))
            ENDDO
            CALL h5sclose_f(dspace_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5pclose_f(plist_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5dclose_f(dset_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ELSE
            CALL SEND_ARRAY(val, mpi, 0, mpi%me+1)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE ADD_INTEGER_DATA_SET_DIST_3(val, mpi, val_name, file_id)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(IN) :: val(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        
        CALL ADD_INTEGER_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE GET_INTEGER_DATA_SET_DIST_3(file_id, val_name, mpi, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(OUT) :: val(:,:,:)
        CALL GET_INTEGER_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_INTEGER_DATA_SET_1(val, val_name, file_id)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(IN) :: val(:)
        TYPE(MPI_STATE_TYPE):: mpi
        INTEGER :: K
        CALL ADD_INTEGER_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_INTEGER_DATA_SET_3(val, val_name, file_id)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(IN) :: val(:,:,:)
        TYPE(MPI_STATE_TYPE):: mpi
        INTEGER :: K
        CALL ADD_INTEGER_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE GET_INTEGER_DATA_SET_3(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(OUT) :: val(:,:,:)
        TYPE(MPI_STATE_TYPE):: mpi
        CALL GET_INTEGER_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE GET_INTEGER_DATA_SET_1(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(OUT) :: val(:)
        TYPE(MPI_STATE_TYPE):: mpi
        CALL GET_INTEGER_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_INTEGER_DATA_SET_NN(file_id, val_name, v_dim, val, mpi)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(IN) :: v_dim(:)
        INTEGER, INTENT(IN) :: val(PRODUCT(v_dim))
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: dset_id       
        INTEGER(HID_T) :: dspace_id, memspace     
        INTEGER(HID_T) :: plist_id     
        INTEGER :: h5_error
        INTEGER(HSIZE_T), DIMENSION(SIZE(v_dim)) :: dims, comp_dims, chunk_dims, offset
        INTEGER ::Na, Ma, L, I, Ip, N_loc(0:mpi%comm_size-1)
        INTEGER, ALLOCATABLE :: chunk(:)

        Na=v_dim(SIZE(v_dim))
        CALL GATHER_AT_MASTER(Na, mpi, N_loc)
        IF (mpi%master) THEN
            Ma=MAXVAL(N_loc)
            Na=SUM(N_loc)

            L=PRODUCT(v_dim(1:SIZE(v_dim)-1))
            ALLOCATE(chunk(L*Ma))
            dims=v_dim
            dims(SIZE(v_dim))=Na
            comp_dims=dims
            comp_dims(SIZE(v_dim))=Ma
            offset=0
            CALL PREPARE_FOR_WRITING(file_id, val_name, SAVE_AS_NATIVE_INTEGER, dims, &
                comp_dims, dset_id,   dspace_id, memspace, plist_id)

            chunk_dims=dims
            offset=0
            DO Ip=0, mpi%comm_size-1
                chunk_dims(SIZE(v_dim))=N_loc(Ip)
                CALL h5screate_simple_f(SIZE(chunk_dims), chunk_dims, memspace, h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                CALL h5sselect_hyperslab_f(dspace_id, H5S_SELECT_SET_F, offset, chunk_dims , h5_error)  
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                IF (Ip>0) THEN                
                    CALL RECIEVE_ARRAY(mpi, Ip, Ip+1, chunk(1:N_loc(Ip)*L))
                ELSE
                    chunk(1:N_loc(0)*L)=val
                ENDIF

                CALL h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, chunk(1:N_loc(Ip)*L), chunk_dims, h5_error, &
                    memspace, dspace_id)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

                CALL h5sclose_f(memspace, h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

                offset(SIZE(offset))=offset(SIZE(offset))+chunk_dims(SIZE(chunk_dims))
            ENDDO
            CALL h5sclose_f(dspace_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5pclose_f(plist_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5dclose_f(dset_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ELSE
            CALL SEND_ARRAY(val, mpi, 0, mpi%me+1)
        ENDIF

    ENDSUBROUTINE


    SUBROUTINE ADD_LOGICAL_DATA_SET_1(val, val_name, file_id)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        LOGICAL, INTENT(IN) :: val(:)
        TYPE(MPI_STATE_TYPE):: mpi
        INTEGER, ALLOCATABLE :: TMP(:)
        ALLOCATE(TMP(SIZE(val)))
        TMP=FALSE_INT
        WHERE (val) TMP=TRUE_INT
        CALL ADD_INTEGER_DATA_SET_NN(file_id, val_name, SHAPE(TMP), TMP, mpi)
    ENDSUBROUTINE

    SUBROUTINE GET_LOGICAL_DATA_SET_1(file_id, val_name, val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        LOGICAL, INTENT(OUT) :: val(:)
        TYPE(MPI_STATE_TYPE):: mpi
        INTEGER, ALLOCATABLE :: TMP(:)
        ALLOCATE(TMP(SIZE(val)))
        CALL GET_INTEGER_DATA_SET_NN(file_id, val_name, SHAPE(val), TMP, mpi)
        val= TMP == TRUE_INT
    ENDSUBROUTINE


    SUBROUTINE ADD_REAL_DATA_SET_11(file_id, val_name, val, mpi, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, [SIZE(val)], val, mpi, K)

    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_11(file_id, val_name, val, mpi, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, [SIZE(val)], val, mpi, K)

    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_21(file_id, val_name, val, mpi, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, [SIZE(val)], val, mpi, K)

    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_21(file_id, val_name, val, mpi, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, [SIZE(val)], val, mpi, K)

    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_31(file_id, val_name, val, mpi, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        REAL(DP), INTENT(IN) :: val(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, [SIZE(val)], val, mpi, K)

    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_31(file_id, val_name, val, mpi, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, [SIZE(val)], val, mpi, K)

    ENDSUBROUTINE

    SUBROUTINE GET_COMPLEX_DATA_SET_NN(file_id, val_name, v_dim, val, mpi)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(IN) :: v_dim(:)
        COMPLEX(DP), INTENT(INOUT) :: val(PRODUCT(v_dim))
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: dset_id(2)       
        INTEGER(HID_T) :: dspace_id(2), memspace(2)
        INTEGER :: h5_error
        INTEGER(HSIZE_T), DIMENSION(SIZE(v_dim)) ::  chunk_dims, offset
        INTEGER ::Na, Ma, L, I, Ip, N_loc(0:mpi%comm_size-1), Nrank
        REAL(DP), ALLOCATABLE :: chunk(:)
        COMPLEX(DP), ALLOCATABLE :: tmp(:)

        Na=v_dim(SIZE(v_dim))
        CALL GATHER_AT_MASTER(Na, mpi, N_loc)
        IF (mpi%master) THEN
            Ma=MAXVAL(N_loc)
            Na=SUM(N_loc)
            L=PRODUCT(v_dim(1:SIZE(v_dim)-1))
            ALLOCATE(chunk(L*Ma))
            ALLOCATE(TMP(L*Ma))

            CALL PREPARE_FOR_READING(file_id, Re_prefix//TRIM(ADJUSTL(val_name)),  [v_dim(1:SIZE(v_dim)-1), Na], &
                dset_id(1), dspace_id(1))
            CALL PREPARE_FOR_READING(file_id, Im_prefix//TRIM(ADJUSTL(val_name)),  [v_dim(1:SIZE(v_dim)-1), Na], &
                dset_id(2), dspace_id(2))
            chunk_dims=v_dim
            offset=0
            DO Ip=0, mpi%comm_size-1
                chunk_dims(SIZE(v_dim))=N_loc(Ip)
                DO I=1,2
                    CALL h5screate_simple_f(SIZE(chunk_dims), chunk_dims, memspace(I), h5_error)
                    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                    CALL h5sselect_hyperslab_f(dspace_id(I), H5S_SELECT_SET_F, offset, chunk_dims , h5_error)  
                    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                ENDDO
                CALL h5dread_f(dset_id(1), H5T_NATIVE_DOUBLE, chunk(1:N_loc(Ip)*L), chunk_dims, h5_error,&
                    memspace(1), dspace_id(1))    
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                TMP(1:N_loc(Ip)*L)=chunk(1:N_loc(Ip)*L)

                CALL h5dread_f(dset_id(2), H5T_NATIVE_DOUBLE, chunk(1:N_loc(Ip)*L), chunk_dims, h5_error,&
                    memspace(2), dspace_id(2))    
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

                TMP(1:N_loc(Ip)*L)=TMP(1:N_loc(Ip)*L)+C_IONE*chunk(1:N_loc(Ip)*L)

                IF (Ip>0) THEN                
                    CALL SEND_ARRAY(TMP(1:N_loc(Ip)*L), mpi, Ip, Ip+1)
                ELSE
                    val=TMP(1:N_loc(0)*L)
                ENDIF
                DO I=1,2
                    CALL h5sclose_f(memspace(I), h5_error)
                    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                ENDDO
                offset(SIZE(offset))=offset(SIZE(offset))+chunk_dims(SIZE(chunk_dims))
            ENDDO
            DO I=1,2
                CALL h5sclose_f(dspace_id(I), h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                CALL h5dclose_f(dset_id(I), h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            ENDDO
        ELSE
            CALL RECIEVE_ARRAY(mpi, 0, mpi%me+1, val)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE GET_REAL_DATA_SET_NN(file_id, val_name, v_dim, val, mpi)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(IN) :: v_dim(:)
        REAL(DP), INTENT(INOUT) :: val(PRODUCT(v_dim))
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: dset_id, dtype_id, nt_type       
        INTEGER(HID_T) :: dspace_id, memspace     
        INTEGER :: h5_error
        INTEGER(HSIZE_T), DIMENSION(SIZE(v_dim)) ::  chunk_dims, offset
        INTEGER ::Na, Ma, L, I, Ip, N_loc(0:mpi%comm_size-1), Nrank
        REAL(DP), ALLOCATABLE :: chunk(:)
        REAL(SP), ALLOCATABLE :: chunk_sp(:)
        INTEGER(C_INT32_T), ALLOCATABLE ::chunk_int32(:)
        INTEGER(C_INT64_T), ALLOCATABLE ::chunk_int64(:)

        Na=v_dim(SIZE(v_dim))
        CALL GATHER_AT_MASTER(Na, mpi, N_loc)
        IF (mpi%master) THEN
            Ma=MAXVAL(N_loc)
            Na=SUM(N_loc)
            L=PRODUCT(v_dim(1:SIZE(v_dim)-1))
            ALLOCATE(chunk(L*Ma))
            CALL PREPARE_FOR_READING(file_id, TRIM(ADJUSTL(val_name)),  [v_dim(1:SIZE(v_dim)-1), Na], &
                dset_id, dspace_id)
            dtype_id=0
            CALL GET_DTYPE(dset_id, dtype_id, nt_type)
            chunk_dims=v_dim
            offset=0
            DO Ip=0, mpi%comm_size-1
                chunk_dims(SIZE(v_dim))=N_loc(Ip)

                CALL h5screate_simple_f(SIZE(chunk_dims), chunk_dims, memspace, h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                CALL h5sselect_hyperslab_f(dspace_id, H5S_SELECT_SET_F, offset, chunk_dims , h5_error)  
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

                IF (nt_type==H5T_NATIVE_DOUBLE) THEN
                    CALL h5dread_f(dset_id, dtype_id, chunk(1:N_loc(Ip)*L), chunk_dims, h5_error,&
                        memspace, dspace_id)   
                ELSEIF (nt_type==H5T_NATIVE_REAL) THEN
                    IF (.NOT. ALLOCATED(chunk_sp)) THEN
                        ALLOCATE(chunk_sp(L*Ma))
                    ENDIF
                    CALL h5dread_f(dset_id, dtype_id, chunk_sp(1:N_loc(Ip)*L), chunk_dims, h5_error,&
                        memspace, dspace_id)    
                    chunk=chunk_sp
                ELSEIF (nt_type==H5T_NATIVE_INTEGER) THEN
                    IF (.NOT. ALLOCATED(chunk_int32)) THEN
                        ALLOCATE(chunk_int32(L*Ma))
                    ENDIF
                    CALL h5dread_f(dset_id, dtype_id, chunk_int32(1:N_loc(Ip)*L), chunk_dims, h5_error,&
                        memspace, dspace_id)    
                    chunk=chunk_int32
                ENDIF

                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                IF (Ip>0) THEN                
                    CALL SEND_ARRAY(chunk(1:N_loc(Ip)*L), mpi, Ip, Ip+1)
                ELSE
                    val=chunk(1:N_loc(0)*L)
                ENDIF

                CALL h5sclose_f(memspace, h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                offset(SIZE(offset))=offset(SIZE(offset))+chunk_dims(SIZE(chunk_dims))
            ENDDO
            CALL h5tclose_f(dtype_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5sclose_f(dspace_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5dclose_f(dset_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ELSE
            CALL RECIEVE_ARRAY(mpi, 0, mpi%me+1, val)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE GET_DTYPE(dset_id, dtype_id, nt_type) 
        INTEGER(HID_T) , INTENT(IN):: dset_id         
        INTEGER(HID_T) , INTENT(OUT):: dtype_id
        INTEGER(HID_T) , INTENT(OUT):: nt_type
        INTEGER :: h5_error
        INTEGER(C_SIZE_T) :: nm
        LOGICAL :: is_eq
        CALL h5dget_type_f(dset_id, dtype_id, h5_error) 
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5tget_size_f(dtype_id, nm, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        
        nt_type=H5T_NATIVE_DOUBLE
        CALL h5tequal_f(dtype_id, nt_type , is_eq, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        IF (is_eq) RETURN

        nt_type=H5T_NATIVE_REAL
        CALL h5tequal_f(dtype_id, nt_type , is_eq, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        IF (is_eq) RETURN

        nt_type=H5T_NATIVE_INTEGER 
        CALL h5tequal_f(dtype_id, nt_type , is_eq, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        IF (is_eq) RETURN

        CALL LOGGER_ERROR("UNSUPPORTED DATA TYPE")
        STOP 23
    ENDSUBROUTINE

    SUBROUTINE GET_INTEGER_DATA_SET_NN(file_id, val_name, v_dim, val, mpi)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(IN) :: v_dim(:)
        INTEGER, INTENT(INOUT) :: val(PRODUCT(v_dim))
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: dset_id       
        INTEGER(HID_T) :: dspace_id, memspace     
        INTEGER :: h5_error
        INTEGER(HSIZE_T), DIMENSION(SIZE(v_dim)) ::  chunk_dims, offset
        INTEGER ::Na, Ma, L, I, Ip, N_loc(0:mpi%comm_size-1), Nrank
        INTEGER, ALLOCATABLE :: chunk(:)

        Na=v_dim(SIZE(v_dim))
        CALL GATHER_AT_MASTER(Na, mpi, N_loc)
        IF (mpi%master) THEN
            Ma=MAXVAL(N_loc)
            Na=SUM(N_loc)
            L=PRODUCT(v_dim(1:SIZE(v_dim)-1))
            ALLOCATE(chunk(L*Ma))

            CALL PREPARE_FOR_READING(file_id, TRIM(ADJUSTL(val_name)),  [v_dim(1:SIZE(v_dim)-1), Na], &
                dset_id, dspace_id)

            chunk_dims=v_dim
            offset=0
            DO Ip=0, mpi%comm_size-1
                chunk_dims(SIZE(v_dim))=N_loc(Ip)

                CALL h5screate_simple_f(SIZE(chunk_dims), chunk_dims, memspace, h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                CALL h5sselect_hyperslab_f(dspace_id, H5S_SELECT_SET_F, offset, chunk_dims , h5_error)  
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                CALL h5dread_f(dset_id, H5T_NATIVE_INTEGER, chunk(1:N_loc(Ip)*L), chunk_dims, h5_error,&
                    memspace, dspace_id)    
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

                IF (Ip>0) THEN                
                    CALL SEND_ARRAY(chunk(1:N_loc(Ip)*L), mpi, Ip, Ip+1)
                ELSE
                    val=chunk(1:N_loc(0)*L)
                ENDIF

                CALL h5sclose_f(memspace, h5_error)
                CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
                offset(SIZE(offset))=offset(SIZE(offset))+chunk_dims(SIZE(chunk_dims))
            ENDDO
            CALL h5sclose_f(dspace_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5dclose_f(dset_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ELSE
            CALL RECIEVE_ARRAY(mpi, 0, mpi%me+1, val)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE PREPARE_FOR_WRITING(file_id, val_name, out_type, dims, comp_dims, dset_id,&
            dspace_id, memspace, plist_id, COMP_LEVEL)
        INTEGER(HID_T) , INTENT(IN):: file_id      
        CHARACTER(len=*), INTENT(IN) :: val_name   
        INTEGER(HSIZE_T), INTENT(IN) :: dims(:), comp_dims(:)
        INTEGER, INTENT(IN) :: out_type
        INTEGER(HID_T), INTENT(OUT) :: dset_id       
        INTEGER(HID_T), INTENT(OUT):: dspace_id, memspace     
        INTEGER(HID_T), INTENT(OUT):: plist_id
        INTEGER, INTENT(IN), OPTIONAL :: COMP_LEVEL     
        INTEGER :: h5_error
        INTEGER(KIND(H5T_NATIVE_DOUBLE)) ::WR_type, dtype_id
        LOGICAL :: is_eq

        IF (out_type==SAVE_AS_DOUBLE) THEN
            WR_type=H5T_NATIVE_DOUBLE
        ELSEIF(out_type==SAVE_AS_REAL) THEN
            WR_type=H5T_NATIVE_REAL
        ELSEIF(out_type==SAVE_AS_NATIVE_INTEGER) THEN
            WR_type=H5T_NATIVE_INTEGER
        ELSE
            PRINT*, "Unsupported type for writing data: ", out_type
            STOP 24
        ENDIF


        CALL h5screate_simple_f(SIZE(dims), dims, dspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5pcreate_f(H5P_DATASET_CREATE_F, plist_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5pset_chunk_f(plist_id, SIZE(comp_dims), comp_dims, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        IF (PRESENT(COMP_LEVEL)) THEN
            CALL h5pset_deflate_f(plist_id, COMP_LEVEL, h5_error)
        ELSE
            CALL h5pset_deflate_f(plist_id, DEFAULT_COMPRESSION, h5_error)
        ENDIF

        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        IF (OBJECT_EXISTS(file_id, TRIM(ADJUSTL(val_name)))  )  THEN
            CALL PREPARE_FOR_READING(file_id, TRIM(ADJUSTL(val_name)),&
                INT(dims), dset_id, dspace_id)
            CALL h5dget_type_f(dset_id, dtype_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            CALL h5tequal_f(dtype_id, WR_type , is_eq, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            IF (.NOT. is_eq ) THEN
                PRINT*, "Inconsistent types in file and array: ", WR_type, dtype_id,&
                    "at", __LINE__
                STOP 25
            ENDIF
        ELSE
            CALL h5dcreate_f(file_id, TRIM(ADJUSTL(val_name)), WR_type , dspace_id, &
                dset_id, h5_error, dcpl_id=plist_id)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE PREPARE_FOR_READING(file_id, val_name, val_dims, dset_id, dspace_id)
        INTEGER(HID_T) , INTENT(IN):: file_id      
        CHARACTER(len=*), INTENT(IN) :: val_name   
        INTEGER, INTENT(IN) :: val_dims(:)
        INTEGER(HID_T), INTENT(OUT) :: dset_id       
        INTEGER(HID_T), INTENT(OUT):: dspace_id     
        INTEGER :: h5_error
        INTEGER :: Nrank
        INTEGER(HSIZE_T) :: dims(SIZE(val_dims)), max_dims(SIZE(val_dims))
        CALL h5dopen_f(file_id, val_name, dset_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5dget_space_f(dset_id, dspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5sget_simple_extent_ndims_f(dspace_id, Nrank, h5_error) 
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        IF (Nrank/=SIZE(val_dims)) THEN
            CALL LOGGER_ERROR("INCONSISTENT NUMBER OF DIMENSIONS FOR "//val_name//" !")
            CALL PRINTF_ERR("DIMENSIONS IN CALLER: ", SIZE(val_dims))
            CALL PRINTF_ERR("DIMENSIONS IN FILE: ", Nrank)
            STOP 3
        ENDIF

        CALL h5sget_simple_extent_dims_f(dspace_id, dims, max_dims, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        IF (ANY(dims/=val_dims) ) THEN
            CALL LOGGER_ERROR("INCONSISTENT ARRAY SHAPES for "//val_name//" !")
            CALL PRINTF_ERR("DIMENSIONS IN CALLER: ", val_dims)
            CALL PRINTF_ERR("DIMENSIONS IN FILE: ", dims)
            STOP 3
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE GET_DIMENSIONS(file_id, val_name, val_dims)
        INTEGER(HID_T) , INTENT(IN):: file_id      
        CHARACTER(len=*), INTENT(IN) :: val_name   
        INTEGER, ALLOCATABLE, INTENT(INOUT) :: val_dims(:)
        INTEGER(HID_T) :: dset_id       
        INTEGER(HID_T):: dspace_id     
        INTEGER :: h5_error
        INTEGER :: Nrank
        INTEGER(HSIZE_T), ALLOCATABLE :: dims(:), max_dims(:)
        CALL h5dopen_f(file_id, val_name, dset_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5dget_space_f(dset_id, dspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5sget_simple_extent_ndims_f(dspace_id, Nrank, h5_error) 
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ALLOCATE(dims(Nrank), max_dims(Nrank))

        CALL h5sget_simple_extent_dims_f(dspace_id, dims, max_dims, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5sclose_f(dspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5dclose_f(dset_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        IF (ALLOCATED(val_dims)) DEALLOCATE(val_dims)
        ALLOCATE(val_dims(Nrank))
        val_dims=INT(dims, KIND=KIND(val_dims))
    ENDSUBROUTINE


    SUBROUTINE WRITE_CURRENTS_TO_FILE(Jtheta, Jphi, Jr, mpi, fname)
        COMPLEX(DP), INTENT(IN) :: Jtheta(:,:,:), Jphi(:,:,:), Jr(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T) :: file_id
        INTEGER :: h5_error
        IF (mpi%master) THEN
            CALL h5fcreate_f (fname, H5F_ACC_TRUNC_F, file_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ENDIF

        CALL WRITE_ARRAY(Jtheta, mpi, "J_theta" , file_id)
        CALL WRITE_ARRAY(Jphi, mpi, "J_phi" , file_id)
        CALL WRITE_ARRAY(Jr, mpi, "J_r" , file_id)
        IF (mpi%master) THEN
            CALL h5fclose_f (file_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE READ_FIELD_FROM_FILE_FNAME(fname, EH, mpi, Ftheta, Fphi, Fr, geom_type)
        CHARACTER(len=*), INTENT(IN) :: fname
        CHARACTER(len=*), INTENT(IN) :: EH
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),  INTENT(OUT) :: Ftheta(:,:,:), Fphi(:,:,:), Fr(:,:,:)
        CHARACTER(len=*), OPTIONAL, INTENT(IN) :: geom_type
        INTEGER(HID_T) :: file_id
        CALL OPEN_FILE_RD(fname, file_id)
        IF (PRESENT(geom_type)) THEN
            CALL READ_FIELD_FROM_FILE_FID(file_id, EH, mpi, Ftheta, Fphi, Fr, geom_type)
        ELSE
            CALL READ_FIELD_FROM_FILE_FID(file_id, EH, mpi, Ftheta, Fphi, Fr, 'Spherical')
        ENDIF

        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE READ_FIELD_FROM_FILE_FID(file_id, EH, mpi, Ftheta, Fphi, Fr, geom_type)
        INTEGER(HID_T), INTENT(IN) :: file_id
        CHARACTER(len=*), INTENT(IN) :: EH
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),  INTENT(OUT) :: Ftheta(:,:,:), Fphi(:,:,:), Fr(:,:,:)
        CHARACTER(len=*),  INTENT(IN) :: geom_type
        CHARACTER(len=6), PARAMETER :: sph_names(3)=["_theta", "_phi  ", "_r    "]
        CHARACTER(len=2), PARAMETER :: cart_names(3)=["_x", "_y", "_z"]

        CHARACTER(len=6) :: nm_tails(3)
        CHARACTER(len=8) :: f_names(3)
        CHARACTER(len=2) :: fn
        COMPLEX(DP) :: TMP(SIZE(Ftheta))
        INTEGER :: I
        nm_tails=sph_names
        
        IF (TRIM(geom_type)=="Cartesian") THEN
            nm_tails=cart_names
        ENDIF


        IF (LEN_TRIM(EH)==2) THEN
            fn=TRIM(EH)
        ELSEIF (LEN_TRIM(EH)==1) THEN
            fn=TRIM(EH)//"n"
        ENDIF
        DO I=1,3
            f_names(I)=fn//TRIM(nm_tails(I))
        ENDDO

        Ftheta=C_ZERO
        Fphi=C_ZERO
        Fr=C_ZERO

        CALL READ_ADD_FIELD_CMP(file_id, TRIM(f_names(1)), mpi, Ftheta) 
        CALL READ_ADD_FIELD_CMP(file_id, TRIM(f_names(2)), mpi, Fphi) 
        CALL READ_ADD_FIELD_CMP(file_id, TRIM(f_names(3)), mpi, Fr) 


        IF (LEN_TRIM(EH)==1) THEN
            fn=TRIM(EH)//"a"
            DO I=1,3
                f_names(I)=fn//TRIM(nm_tails(I))
            ENDDO
            CALL READ_ADD_FIELD_CMP(file_id, TRIM(f_names(1)), mpi, Ftheta) 
            CALL READ_ADD_FIELD_CMP(file_id, TRIM(f_names(2)), mpi, Fphi) 
            CALL READ_ADD_FIELD_CMP(file_id, TRIM(f_names(3)), mpi, Fr) 
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE READ_ADD_FIELD_CMP(file_id, cmp_nm, mpi, F)
        INTEGER(HID_T), INTENT(IN) :: file_id
        CHARACTER(len=*), INTENT(IN) :: cmp_nm
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: F(:,:,:)
        COMPLEX(DP) :: TMP(SIZE(F))
        CALL READ_ARRAY(file_id, TRIM(cmp_nm), mpi, TMP) 
        F=F+RESHAPE(TMP, SHAPE(F))
    ENDSUBROUTINE


    SUBROUTINE INIT_WORK_WITH_HDF5()
        INTEGER     ::   h5_error 
        CALL h5open_f(h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE INIT_WORK_WITH_FILE(fname, file_id)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T), INTENT(OUT) :: file_id
        INTEGER     ::   h5_error 
        CALL h5fcreate_f (fname, H5F_ACC_TRUNC_F, file_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE CREATE_EMPTY_FILE_SERIAL(fname)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T) :: file_id
        INTEGER     ::   h5_error 
        CALL h5fcreate_f (fname, H5F_ACC_TRUNC_F, file_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5fclose_f (file_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE CREATE_EMPTY_FILE_MPI(fname, mpi)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: file_id
        INTEGER     ::   h5_error 
        IF (mpi%master) CALL CREATE_EMPTY_FILE(fname)
    ENDSUBROUTINE

    SUBROUTINE OPEN_OR_CREATE_FILE_MPI(fname, file_id,  mpi)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T), INTENT(OUT) :: file_id
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        IF (mpi%master) CALL OPEN_OR_CREATE_FILE_RW(fname, file_id)
    ENDSUBROUTINE

    SUBROUTINE OPEN_OR_CREATE_FILE_SERIAL(fname, file_id, crt)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T), INTENT(OUT) :: file_id
        LOGICAL, OPTIONAL, INTENT(OUT) :: crt
        INTEGER     ::   h5_error, h5_error2 
        CALL h5eset_auto_f(0, h5_error) 
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5fopen_f (fname, H5F_ACC_RDWR_F, file_id, h5_error)
        CALL h5eset_auto_f(1, h5_error2) 
        CALL CHECK_STOP_HDF5(h5_error2, __FILE__, __LINE__)
        IF (PRESENT(crt)) crt=.FALSE.
        IF (h5_error<0) THEN
            CALL h5fcreate_f (fname, H5F_ACC_TRUNC_F, file_id, h5_error)
            CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
            IF (PRESENT(crt)) crt=.TRUE.
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE OPEN_FILE_RW_SERIAL(fname, file_id)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T), INTENT(OUT) :: file_id
        INTEGER     ::   h5_error 
        CALL h5fopen_f (fname, H5F_ACC_RDWR_F, file_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE OPEN_FILE_RW_MPI(fname, file_id, mpi)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T), INTENT(OUT) :: file_id
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        IF (mpi%master) CALL OPEN_FILE_RW(fname, file_id)
    ENDSUBROUTINE

    SUBROUTINE OPEN_FILE_RD_SERIAL(fname, file_id)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T), INTENT(OUT) :: file_id
        INTEGER     ::   h5_error 
        CALL h5fopen_f (fname, H5F_ACC_RDONLY_F, file_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE
    SUBROUTINE OPEN_FILE_RD_MPI(fname, file_id, mpi)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T), INTENT(OUT) :: file_id
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        IF (mpi%master) CALL OPEN_FILE_RD(fname, file_id)
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_WORK_WITH_HDF5()
        INTEGER     ::   h5_error 
        CALL h5close_f(h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_WORK_WITH_FILE_SERIAL(file_id)
        INTEGER(HID_T), INTENT(IN) :: file_id
        INTEGER     ::   h5_error 
        CALL h5fclose_f (file_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_WORK_WITH_FILE_MPI(file_id, mpi)
        INTEGER(HID_T), INTENT(IN) :: file_id
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        IF (mpi%master) CALL FINALIZE_WORK_WITH_FILE(file_id)
        IF (mpi%comm_size>1) CALL BARRIER(mpi)
    ENDSUBROUTINE

    SUBROUTINE CHECK_STOP_HDF5(h5_error, fname, line)
        INTEGER, INTENT(IN) ::   h5_error 
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER, INTENT(IN) :: line
        IF (h5_error<0) THEN
            PRINT*, "ERROR in HDF5 in ", fname, " at ", line
            STOP 23
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE OPEN_FILE_IMAGE_RD(buff, file_id)
        INTEGER(kind=c_int8_t), TARGET, INTENT(IN) :: buff(:)
        INTEGER(hid_t), INTENT(OUT) :: file_id        
        TYPE(C_PTR) :: buf_ptr            
        INTEGER(hid_t) :: fapl_id          
        INTEGER ::   h5_error 
        INTEGER(size_t) :: buff_size   
       CHARACTER(len=*), PARAMETER ::NO_FNAME="no_file" 


        buf_ptr=C_LOC(buff)
        buff_size=SIZE(buff)

        CALL H5Pcreate_f(H5P_FILE_ACCESS_F, fapl_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL H5Pset_fapl_core_f(fapl_id, INT(1, KIND=C_SIZE_T), .FALSE., h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL H5Pset_file_image_f(fapl_id, buf_ptr, buff_size, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5fopen_f (NO_FNAME, H5F_ACC_RDONLY_F, file_id, h5_error, fapl_id)
        CALL H5Pclose_f(fapl_id, h5_error)

    ENDSUBROUTINE

    SUBROUTINE LOAD_FILE_TO_BUFFER(fname, buff )
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(kind=c_int8_t), POINTER, INTENT(INOUT) :: buff(:)
        INTEGER(hid_t) :: file_id        
        TYPE(C_PTR) :: buf_ptr            
        INTEGER ::   h5_error 
        INTEGER(size_t) :: buff_size   
        INTEGER(size_t) :: tmp 

        CALL OPEN_FILE_RD(fname, file_id)
        tmp=1
        buf_ptr=C_NULL_PTR
        CALL H5Fget_file_image_f(file_id, buf_ptr, tmp, h5_error, buff_size)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ALLOCATE(buff(buff_size))
 
        buf_ptr=C_LOC(buff)

        CALL H5Fget_file_image_f(file_id, buf_ptr, buff_size, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL FINALIZE_WORK_WITH_FILE(file_id)

    ENDSUBROUTINE

    SUBROUTINE OPEN_FILE_BY_IMAGE_RD_MPI(fname, mpi, file_id, ptr)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T), INTENT(OUT) :: file_id
        INTEGER(kind=c_int8_t), POINTER, INTENT(OUT) :: ptr(:)

        INTEGER(kind=c_int8_t), POINTER :: buff(:)
        INTEGER :: buff_size   
        ptr=>NULL()
        IF (mpi%master) THEN
            CALL LOAD_FILE_TO_BUFFER(fname, buff )
            buff_size=SIZE(buff)
            CALL BROADCAST(buff_size, mpi)
            CALL BROADCAST(buff, mpi)
        ELSE
            CALL BROADCAST(buff_size, mpi)
            ALLOCATE(buff(buff_size))
            CALL BROADCAST(buff, mpi)
        ENDIF
        CALL OPEN_FILE_IMAGE_RD(buff, file_id)
        ptr=>buff
    ENDSUBROUTINE
ENDMODULE 
