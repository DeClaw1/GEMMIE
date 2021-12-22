PROGRAM RESHAPE_DATASET
    USE ISO_FORTRAN_ENV
    USE HDF5 ! This module contains all necessary modules 
    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_fname="--file"
    CHARACTER(len=*), PARAMETER :: flag_dset="--dataset"
    CHARACTER(len=*), PARAMETER :: flag_shape="--shape"
    CHARACTER(len=*), PARAMETER :: flag_compress="--compress"
    
    INTEGER, PARAMETER :: HDF5_MAX_COMPRESSION_LEVEL=9
    CHARACTER(len=:), ALLOCATABLE :: fname
    CHARACTER(len=:), ALLOCATABLE :: dset_nm
    INTEGER(HSIZE_T), ALLOCATABLE   :: new_shape(:)
    INTEGER (HID_T) :: file_id
    INTEGER(HID_T) :: dset_id       
    INTEGER :: h5_error
    INTEGER(HSIZE_T), ALLOCATABLE  :: dims(:)
    INTEGER(HSIZE_T) :: datatype_id
    INTEGER(C_INT8_T), ALLOCATABLE :: buff(:) 
    INTEGER :: comp

    CALL PARSE_ARGS(fname, dset_nm, new_shape, comp)

    CALL h5open_f(h5_error)
    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

    CALL h5fopen_f (fname, H5F_ACC_RDWR_F, file_id, h5_error)

    CALL READ_DATA_SET(file_id, dset_nm, dims, datatype_id, buff )

    CALL h5ldelete_f(file_id, dset_nm, h5_error)
    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

    IF (.NOT. ALLOCATED(new_shape)) THEN
        ALLOCATE(new_shape(1))
        new_shape=PRODUCT(dims)
    ENDIF

    CALL WRITE_DATA_SET(file_id, dset_nm, datatype_id, new_shape, buff, comp )

    CALL h5fclose_f(file_id,h5_error)
    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

    CALL h5close_f(h5_error)
    CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
CONTAINS 

    SUBROUTINE PARSE_ARGS(fname, dset_nm, new_shape, comp)
        CHARACTER(len=:), ALLOCATABLE, INTENT(OUT) :: fname
        CHARACTER(len=:), ALLOCATABLE, INTENT(OUT) :: dset_nm
        INTEGER(HSIZE_T), ALLOCATABLE , INTENT(OUT) :: new_shape(:)
        INTEGER, INTENT(OUT) :: comp
        INTEGER :: I, J, N, Ns
        CHARACTER(len=1024) :: arg
        INTEGER(HSIZE_T),  ALLOCATABLE :: tmp(:)
        N=COMMAND_ARGUMENT_COUNT()
        I=1
        comp=HDF5_MAX_COMPRESSION_LEVEL
        DO WHILE( I<=N)
            CALL GET_COMMAND_ARGUMENT(I, arg)
            SELECTCASE (TRIM(arg))
                CASE(flag_fname)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: fname)
                    fname=TRIM(arg)
                CASE(flag_dset)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: dset_nm)
                    dset_nm=TRIM(arg)
                CASE(flag_compress)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) comp
                 CASE (flag_shape)
                    I=I+1
                    ALLOCATE(tmp(1:N-I+1))
                    Ns=0
                    SH_LOOP: DO J=I, N
                        CALL GET_COMMAND_ARGUMENT(J, arg)
                        IF (arg(1:2)=="--") THEN
                            EXIT SH_LOOP
                        ENDIF
                        Ns=Ns+1
                        READ(arg, *) TMP(Ns)
                    ENDDO SH_LOOP
                    I=I+Ns-1
                    ALLOCATE(new_shape(1:Ns))
                    new_shape=TMP(1:Ns)
                 CASE DEFAULT
                     PRINT*, "The unknown flag: "//TRIM(arg)//" will be ignored"
             ENDSELECT
            I=I+1
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE READ_DATA_SET(file_id, val_name, dims, datatype_id, buff)
        INTEGER(HID_T) , INTENT(IN):: file_id      
        CHARACTER(len=*), INTENT(IN) :: val_name   
        INTEGER(HSIZE_T), ALLOCATABLE, INTENT(OUT) :: dims(:)
        INTEGER(HID_T), INTENT(OUT) :: datatype_id       
        INTEGER(C_INT8_T), ALLOCATABLE ,INTENT(OUT) :: buff(:) 
        INTEGER(HID_T) :: dset_id       
        INTEGER(C_SIZE_T) :: type_size
        INTEGER(HID_T) :: dspace_id     
        INTEGER :: h5_error
        INTEGER :: Nrank
        INTEGER(HSIZE_T), ALLOCATABLE  :: max_dims(:)

        CALL h5dopen_f(file_id, val_name, dset_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5dget_space_f(dset_id, dspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5sget_simple_extent_ndims_f(dspace_id, Nrank, h5_error) 
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        ALLOCATE(dims(Nrank), max_dims(Nrank))
        CALL h5sget_simple_extent_dims_f(dspace_id, dims, max_dims, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5dget_type_f(dset_id, datatype_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5tget_size_f(datatype_id, type_size, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        ALLOCATE(buff(PRODUCT(dims)*type_size))
        CALL h5dread_f(dset_id, datatype_id, buff, dims, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5sclose_f(dspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5dclose_f(dset_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)



    ENDSUBROUTINE

    SUBROUTINE WRITE_DATA_SET(file_id, val_name, datatype_id, dims, buff, comp )
        INTEGER(HID_T) , INTENT(IN):: file_id      
        CHARACTER(len=*), INTENT(IN) :: val_name   
        INTEGER(HID_T), INTENT(IN) :: datatype_id
        INTEGER(HSIZE_T), INTENT(IN) :: dims(:)
        INTEGER(C_INT8_T), INTENT(IN) :: buff(:) 
        INTEGER :: comp
        INTEGER(HID_T) :: dset_id       
        INTEGER(HID_T) :: dspace_id, memspace     
        INTEGER(HID_T) :: plist_id
        INTEGER :: h5_error


        CALL h5screate_simple_f(SIZE(dims), dims, dspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5pcreate_f(H5P_DATASET_CREATE_F, plist_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5pset_chunk_f(plist_id, SIZE(dims), dims, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5pset_deflate_f(plist_id, comp, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5screate_simple_f(SIZE(dims), dims, memspace, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5dcreate_f(file_id, TRIM(ADJUSTL(val_name)), datatype_id , dspace_id, &
            dset_id, h5_error, dcpl_id=plist_id)

        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
        CALL h5dwrite_f(dset_id, datatype_id, buff, dims, h5_error, &
            memspace, dspace_id)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5sclose_f(memspace, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5sclose_f(dspace_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5pclose_f(plist_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)

        CALL h5dclose_f(dset_id, h5_error)
        CALL CHECK_STOP_HDF5(h5_error, __FILE__, __LINE__)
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
ENDPROGRAM
