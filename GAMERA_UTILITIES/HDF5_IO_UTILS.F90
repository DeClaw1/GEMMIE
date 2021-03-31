MODULE HDF5_IO_UTILITIES_MODULE     
    USE PRECISION_CONTROL_MODULE
    USE MPI_UTILITIES_MODULE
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
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_3
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_2
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_6
        MODULE PROCEDURE ADD_COMPLEX_DATA_SET_7
        MODULE PROCEDURE ADD_REAL_DATA_SET_3
        MODULE PROCEDURE ADD_REAL_DATA_SET_2
        MODULE PROCEDURE ADD_REAL_DATA_SET_6
        MODULE PROCEDURE ADD_REAL_DATA_SET_7
    ENDINTERFACE


    INTEGER, PARAMETER :: COMPRESSION_LEVEL=6

    PUBLIC ::  LOAD_B_CMP_FROM_GAMERA_OUTPUT
    PUBLIC :: ADD_STRING_ATTRIBUTE, ADD_DOUBLE_ATTRIBUTE, ADD_DOUBLE_DATA_SET_3

    PUBLIC :: WRITE_ARRAY, WRITE_ARRAY_AS_1D

    PUBLIC :: INIT_WORK, INIT_WORK_WITH_FILE
    PUBLIC :: FINALIZE_WORK, FINALIZE_WORK_WITH_FILE
    PUBLIC :: HID_T
CONTAINS


    SUBROUTINE LOAD_B_CMP_FROM_GAMERA_OUTPUT(fname, Nr, cmp,  Bcmp, dt)

        CHARACTER(LEN=*), INTENT(IN) :: fname
        INTEGER, INTENT(IN) :: Nr
        CHARACTER(LEN=*), INTENT(IN) :: cmp
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: Bcmp(:,:,:)
        REAL(DP), INTENT(OUT) :: dt

        REAL(DP), ALLOCATABLE :: TMP(:,:)
        INTEGER :: tp ! Type of the object
        INTEGER :: nmembers ! Number of group members
        INTEGER :: nm2 ! Number of group members
        CHARACTER(len=128) :: step_name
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

        CALL h5open_f(h5_error) 
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5fopen_f (fname, H5F_ACC_RDONLY_F, file_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)


        CALL h5gn_members_f(file_id, "/", nmembers, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        Max_ts=-HUGE(Max_ts)
        Min_ts=HUGE(Min_ts)
        K_ts=0

        DO I = 0, nmembers - 1
            CALL h5gget_obj_info_idx_f(file_id, "/", I, step_name, tp, &
                h5_error)
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            IF (step_name(1:5 )=="Step#") THEN
                READ(step_name(6:), *) I_ts
                Max_ts=MAX(I_ts, Max_ts)
                Min_ts=MIN(I_ts, Min_ts)
                K_ts=K_ts+1
            ENDIF
        END DO

        IF (K_ts/=Max_ts-Min_ts+1) THEN
            PRINT*, "There are gaps between time steps:", K_ts, Max_ts, Min_ts
            STOP 3
        ELSE
            !         PRINT*, "Number of time steps:", K_ts
        ENDIF

        offset=0
        offset(3)=Nr-1
        ALLOCATE(time_steps(K_ts))
        DO I=1, K_ts
            group_id=GET_GROUP_ID_FOR_STEP_N(file_id, I-1)
            time_steps(I)=GET_TIME_STEP(group_id)
            CALL h5dopen_f(group_id, cmp, B_set_id, h5_error)
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

            CALL h5dget_space_f(B_set_id, dspace_id, h5_error)
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            CALL h5sget_simple_extent_dims_f(dspace_id, dims1, max_dims, h5_error)
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            IF (I==1) THEN
                ALLOCATE(Bcmp(dims1(1), dims1(2), K_ts))
                ALLOCATE(TMP(dims1(1), dims1(2)))
                dims0=dims1
                chunk_size=dims1
                chunk_size(3)=1
            ELSEIF( ANY (dims0/=dims1) ) THEN
                PRINT*, "Inconsistency between groups:", dims0, dims1
                STOP 3
            ENDIF

            CALL h5screate_simple_f(2, chunk_size(1:2), memspace, h5_error)
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            CALL h5sselect_hyperslab_f(dspace_id, H5S_SELECT_SET_F, offset, chunk_size , h5_error)   
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            CALL h5dread_f(B_set_id, H5T_NATIVE_DOUBLE, TMP , chunk_size, h5_error,memspace, dspace_id)    
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            Bcmp(:,:,I)=TMP(dims1(1):1:-1,:)
            CALL h5dclose_f(B_set_id, h5_error)
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            CALL h5gclose_f(group_id, h5_error)
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        ENDDO
        CALL GET_CADENCE(time_steps, dt)

        CALL h5fclose_f(file_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5close_f(h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    FUNCTION GET_TIME_STEP(group_id) RESULT(RES)
        INTEGER(HID_T), INTENT(IN) :: group_id        ! File identifier 
        REAL(DP) :: RES
        CHARACTER(LEN=*), PARAMETER :: time_step_attr = "time" 
        INTEGER(HID_T) :: time_id
        INTEGER(HSIZE_T), DIMENSION(0) :: tmp_dims
        INTEGER     ::   h5_error 

        CALL h5aopen_f(group_id, time_step_attr, time_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5aread_f( time_id, H5T_NATIVE_DOUBLE, RES, tmp_dims, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5aclose_f(time_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
    ENDFUNCTION

    FUNCTION GET_GROUP_ID_FOR_STEP_N(file_id, N) RESULT(RES)
        INTEGER(HID_T), INTENT(IN) :: file_id       
        INTEGER, INTENT(IN) :: N
        INTEGER(HID_T) :: RES
        CHARACTER(len=20) :: num
        CHARACTER(len=20) :: gr_name
        INTEGER     ::   h5_error 
        CHARACTER(len=*), PARAMETER :: step_name="/Step#"
        WRITE(num, *)  N
        gr_name=step_name//ADJUSTL(num)
        CALL h5gopen_f(file_id, trim(gr_name), RES, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
    ENDFUNCTION

    SUBROUTINE ADD_STRING_ATTRIBUTE(dset_id, attr_name, attr_val)
        INTEGER(HID_T) , INTENT(IN):: dset_id         
        CHARACTER(LEN=*), INTENT(IN) ::attr_name
        CHARACTER(LEN=*), INTENT(IN) ::attr_val
        INTEGER :: h5_error
        INTEGER(HSIZE_T) :: adims(1), str_len
        INTEGER(HID_T) :: attr_id       
        INTEGER(HID_T) :: aspace_id     
        INTEGER(HID_T) :: atype_id      
        adims=0
        CALL h5screate_simple_f(0, adims, aspace_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5tcopy_f(H5T_NATIVE_CHARACTER, atype_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        str_len=LEN(attr_val)
        CALL h5tset_size_f(atype_id, str_len , h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5acreate_f(dset_id, attr_name, atype_id, aspace_id, attr_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5awrite_f(attr_id, atype_id, attr_val, adims, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5aclose_f(attr_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5sclose_f(aspace_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE ADD_DOUBLE_ATTRIBUTE(dset_id, attr_name, attr_val)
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
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5tcopy_f(H5T_NATIVE_DOUBLE, atype_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5acreate_f(dset_id, attr_name, atype_id, aspace_id, attr_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5awrite_f(attr_id, atype_id, attr_val, adims, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5aclose_f(attr_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5sclose_f(aspace_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE ADD_DOUBLE_DATA_SET_3(file_id, dset_name, dset_val)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::dset_name
        REAL(DP), INTENT(IN) ::dset_val(:,:,:)
        INTEGER(HID_T) :: dset_id       
        INTEGER(HID_T) :: dspace_id     
        INTEGER(HID_T) :: plist_id     
        INTEGER :: h5_error
        INTEGER(HSIZE_T) :: dims(3), cdims(3)
        dims=SHAPE(dset_val)
        cdims=dims
        CALL h5screate_simple_f(SIZE(dims), dims, dspace_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

        CALL h5pcreate_f(H5P_DATASET_CREATE_F, plist_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5pset_chunk_f(plist_id, SIZE(cdims), cdims, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

        CALL h5pset_deflate_f(plist_id, COMPRESSION_LEVEL, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

        CALL h5dcreate_f(file_id, dset_name, H5T_NATIVE_DOUBLE , dspace_id, &
            dset_id, h5_error, dcpl_id=plist_id)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, dset_val, dims, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

        CALL h5sclose_f(dspace_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5pclose_f(plist_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5dclose_f(dset_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_3_old(file_id, val_name, val, mpi)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: dset_id(2)       
        INTEGER(HID_T) :: dspace_id(2), memspace(2)     
        INTEGER(HID_T) :: plist_id(2)     
        INTEGER :: h5_error
        INTEGER(HSIZE_T) :: dims(3), comp_dims(3), chunk_dims(3), offset(3)
        INTEGER ::Na, Ma, I, Ip, N_loc(0:mpi%comm_size-1)
        REAL(DP), ALLOCATABLE :: TMP(:,:,:)
        COMPLEX(DP), ALLOCATABLE :: chunk(:,:,:)

        IF (mpi%comm_size==1) THEN
            CALL ADD_DOUBLE_DATA_SET_3(file_id, "Re_"//TRIM(val_name), REAL(val, DP))
            CALL ADD_DOUBLE_DATA_SET_3(file_id, "Im_"//TRIM(val_name), AIMAG(val))
            RETURN
        ENDIF

        Na=SIZE(val,3)
        CALL GATHER_AT_MASTER(Na, mpi, N_loc)
        Ma=MAXVAL(N_loc)
        Na=SUM(N_loc)

        IF (mpi%master) THEN
            ALLOCATE(TMP(SIZE(val,1), SIZE(val,2), Ma))
            ALLOCATE(chunk(SIZE(val,1), SIZE(val,2), Ma))
            dims=SHAPE(val)
            dims(3)=Na
            comp_dims=dims
            comp_dims(3)=Ma
            offset=0

            DO I=1,2
                CALL h5screate_simple_f(SIZE(dims), dims, dspace_id(I), h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                CALL h5pcreate_f(H5P_DATASET_CREATE_F, plist_id(I), h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                CALL h5pset_chunk_f(plist_id(I), SIZE(comp_dims), comp_dims, h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                CALL h5pset_deflate_f(plist_id(I), COMPRESSION_LEVEL, h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            ENDDO
            CALL h5dcreate_f(file_id, "Re_"//TRIM(val_name), H5T_NATIVE_DOUBLE , dspace_id(1), &
                dset_id(1), h5_error, dcpl_id=plist_id(1))
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

            CALL h5dcreate_f(file_id, "Im_"//TRIM(val_name), H5T_NATIVE_DOUBLE , dspace_id(2), &
                dset_id(2), h5_error, dcpl_id=plist_id(2))
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

            chunk_dims=dims
            offset=0
            DO Ip=0, mpi%comm_size-1
                chunk_dims(3)=N_loc(Ip)
                DO I=1,2
                    CALL h5screate_simple_f(3, chunk_dims, memspace(I), h5_error)
                    CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                    CALL h5sselect_hyperslab_f(dspace_id(I), H5S_SELECT_SET_F, offset, chunk_dims , h5_error)  
                    CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                ENDDO 
                IF (Ip>0) THEN                
                    CALL RECIEVE_ARRAY(mpi, Ip, Ip+1, chunk(:,:,1:N_loc(Ip)))
                ELSE
                    chunk(:,:,1:N_loc(0))=val
                ENDIF

                TMP(:,:,1:N_loc(Ip))=REAL(chunk(:,:,1:N_loc(Ip)), DP)
                CALL h5dwrite_f(dset_id(1), H5T_NATIVE_DOUBLE, TMP(:,:,1:N_loc(Ip)), chunk_dims, h5_error, &
                    memspace(1), dspace_id(1))
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

                TMP(:,:,1:N_loc(Ip))=AIMAG(chunk(:,:,1:N_loc(Ip)))
                CALL h5dwrite_f(dset_id(2), H5T_NATIVE_DOUBLE, TMP(:,:,1:N_loc(Ip)), chunk_dims, h5_error, &
                    memspace(2), dspace_id(2))
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

                DO I=1,2
                    CALL h5sclose_f(memspace(I), h5_error)
                    CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                ENDDO

                offset(3)=offset(3)+chunk_dims(3)
            ENDDO
            DO I=1,2
                CALL h5sclose_f(dspace_id(I), h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                CALL h5pclose_f(plist_id(I), h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                CALL h5dclose_f(dset_id(I), h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            ENDDO
        ELSE
            CALL SEND_ARRAY(val, mpi, 0, mpi%me+1)
        ENDIF


    ENDSUBROUTINE

    SUBROUTINE ADD_COMPLEX_DATA_SET_3(val, mpi, val_name, file_id, out_type)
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

    SUBROUTINE ADD_COMPLEX_DATA_SET_2(val, mpi, val_name, file_id, out_type)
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

    SUBROUTINE ADD_COMPLEX_DATA_SET_6(val, mpi, val_name, file_id, out_type)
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

    SUBROUTINE ADD_COMPLEX_DATA_SET_7(val, mpi, val_name, file_id, out_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        COMPLEX(DP), INTENT(IN) :: val(:,:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER ,OPTIONAL, INTENT(IN) ::out_type
        INTEGER :: K
        K=SAVE_AS_DEFAULT
        IF (PRESENT(out_type)) THEN
            K=out_type
        ENDIF
        CALL ADD_COMPLEX_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_3(val, mpi, val_name, file_id, out_type)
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
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_2(val, mpi, val_name, file_id, out_type)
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
        CALL ADD_REAL_DATA_SET_NN(file_id, val_name, SHAPE(val), val, mpi, K)
    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_6(val, mpi, val_name, file_id, out_type)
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

    SUBROUTINE ADD_REAL_DATA_SET_7(val, mpi, val_name, file_id, out_type)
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

    SUBROUTINE ADD_COMPLEX_DATA_SET_NN(file_id, val_name, v_dim, val, mpi, W_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(IN) :: v_dim(:)
        COMPLEX(DP), INTENT(IN) :: val(PRODUCT(v_dim))
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(IN) :: W_type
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

            CALL PREPARE_FOR_WRITE(file_id, "Re_"//TRIM(ADJUSTL(val_name)), W_type, dims, comp_dims, dset_id(1), &
                dspace_id(1), memspace(1), plist_id(1) )

            CALL PREPARE_FOR_WRITE(file_id, "Im_"//TRIM(ADJUSTL(val_name)), W_type, dims, comp_dims, dset_id(2), &
                dspace_id(2), memspace(2), plist_id(2) )

            chunk_dims=dims
            offset=0
            DO Ip=0, mpi%comm_size-1
                chunk_dims(SIZE(v_dim))=N_loc(Ip)
                DO I=1,2
                    CALL h5screate_simple_f(SIZE(chunk_dims), chunk_dims, memspace(I), h5_error)
                    CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                    CALL h5sselect_hyperslab_f(dspace_id(I), H5S_SELECT_SET_F, offset, chunk_dims , h5_error)  
                    CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                ENDDO 
                IF (Ip>0) THEN                
                    CALL RECIEVE_ARRAY(mpi, Ip, Ip+1, chunk(1:N_loc(Ip)*L))
                ELSE
                    chunk(1:N_loc(0)*L)=val
                ENDIF

                TMP(1:N_loc(Ip)*L)=REAL(chunk(1:N_loc(Ip)*L), DP)
                CALL h5dwrite_f(dset_id(1), H5T_NATIVE_DOUBLE, TMP(1:N_loc(Ip)*L), chunk_dims, h5_error, &
                    memspace(1), dspace_id(1))
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

                TMP(1:N_loc(Ip)*L)=AIMAG(chunk(1:N_loc(Ip)*L))
                CALL h5dwrite_f(dset_id(2), H5T_NATIVE_DOUBLE, TMP(1:N_loc(Ip)*L), chunk_dims, h5_error, &
                    memspace(2), dspace_id(2))
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

                DO I=1,2
                    CALL h5sclose_f(memspace(I), h5_error)
                    CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                ENDDO

                offset(SIZE(offset))=offset(SIZE(offset))+chunk_dims(SIZE(chunk_dims))
            ENDDO
            DO I=1,2
                CALL h5sclose_f(dspace_id(I), h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                CALL h5pclose_f(plist_id(I), h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                CALL h5dclose_f(dset_id(I), h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            ENDDO
        ELSE
            CALL SEND_ARRAY(val, mpi, 0, mpi%me+1)
        ENDIF


    ENDSUBROUTINE

    SUBROUTINE ADD_REAL_DATA_SET_NN(file_id, val_name, v_dim, val, mpi, W_type)
        INTEGER(HID_T) , INTENT(IN):: file_id         
        CHARACTER(LEN=*), INTENT(IN) ::val_name
        INTEGER, INTENT(IN) :: v_dim(:)
        REAL(DP), INTENT(IN) :: val(PRODUCT(v_dim))
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(IN) :: W_type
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
            CALL PREPARE_FOR_WRITE(file_id, val_name, W_type, dims, comp_dims, dset_id, &
                dspace_id, memspace, plist_id)

            chunk_dims=dims
            offset=0
            DO Ip=0, mpi%comm_size-1
                chunk_dims(SIZE(v_dim))=N_loc(Ip)
                CALL h5screate_simple_f(SIZE(chunk_dims), chunk_dims, memspace, h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                CALL h5sselect_hyperslab_f(dspace_id, H5S_SELECT_SET_F, offset, chunk_dims , h5_error)  
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
                IF (Ip>0) THEN                
                    CALL RECIEVE_ARRAY(mpi, Ip, Ip+1, chunk(1:N_loc(Ip)*L))
                ELSE
                    chunk(1:N_loc(0)*L)=val
                ENDIF

                CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, chunk(1:N_loc(Ip)*L), chunk_dims, h5_error, &
                    memspace, dspace_id)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

                CALL h5sclose_f(memspace, h5_error)
                CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

                offset(SIZE(offset))=offset(SIZE(offset))+chunk_dims(SIZE(chunk_dims))
            ENDDO
            CALL h5sclose_f(dspace_id, h5_error)
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            CALL h5pclose_f(plist_id, h5_error)
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
            CALL h5dclose_f(dset_id, h5_error)
            CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        ELSE
            CALL SEND_ARRAY(val, mpi, 0, mpi%me+1)
        ENDIF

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

    SUBROUTINE PREPARE_FOR_WRITE(file_id, val_name, out_type, dims, comp_dims, dset_id, dspace_id, memspace, plist_id)
        INTEGER(HID_T) , INTENT(IN):: file_id      
        CHARACTER(len=*), INTENT(IN) :: val_name   
        INTEGER(HSIZE_T), INTENT(IN) :: dims(:), comp_dims(:)
        INTEGER, INTENT(IN) :: out_type
        INTEGER(HID_T), INTENT(OUT) :: dset_id       
        INTEGER(HID_T), INTENT(OUT):: dspace_id, memspace     
        INTEGER(HID_T), INTENT(OUT):: plist_id     
        INTEGER :: h5_error
        INTEGER(KIND(H5T_NATIVE_DOUBLE)) ::WR_type

        IF (out_type==SAVE_AS_DOUBLE) THEN
            WR_type=H5T_NATIVE_DOUBLE
        ELSEIF(out_type==SAVE_AS_REAL) THEN
            WR_type=H5T_NATIVE_REAL
        ELSE
            PRINT*, "Incorrect type for floating point data: ", out_type
            STOP 24
        ENDIF


        CALL h5screate_simple_f(SIZE(dims), dims, dspace_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5pcreate_f(H5P_DATASET_CREATE_F, plist_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5pset_chunk_f(plist_id, SIZE(comp_dims), comp_dims, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
        CALL h5pset_deflate_f(plist_id, COMPRESSION_LEVEL, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)

        CALL h5dcreate_f(file_id, TRIM(ADJUSTL(val_name)), WR_type , dspace_id, &
            dset_id, h5_error, dcpl_id=plist_id)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE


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
                PRINT*, "Inconsistent timesteps", dt, dt0, time_steps(I), time_steps(I-1) 
                STOP 4
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE INIT_WORK()
        INTEGER     ::   h5_error 
        CALL h5open_f(h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE INIT_WORK_WITH_FILE(fname, file_id)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T), INTENT(OUT) :: file_id
        INTEGER     ::   h5_error 
        CALL h5fcreate_f (fname, H5F_ACC_TRUNC_F, file_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_WORK()
        INTEGER     ::   h5_error 
        CALL h5close_f(h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_WORK_WITH_FILE(file_id)
        INTEGER(HID_T), INTENT(IN) :: file_id
        INTEGER     ::   h5_error 
        CALL h5fclose_f (file_id, h5_error)
        CALL CHECK_STOP(h5_error, __FILE__, __LINE__)
    ENDSUBROUTINE


    SUBROUTINE CHECK_STOP(h5_error, fname, line)
        INTEGER, INTENT(IN) ::   h5_error 
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER, INTENT(IN) :: line
        IF (h5_error/=0) THEN
            PRINT*, "ERROR in HDF5 in ", fname, " at ", line
            STOP 23
        ENDIF
    ENDSUBROUTINE
ENDMODULE 
