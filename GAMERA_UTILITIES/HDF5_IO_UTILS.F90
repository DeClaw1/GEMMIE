MODULE HDF5_IO_UTILITIES_MODULE     
    USE PRECISION_CONTROL_MODULE
    USE HDF5 ! This module contains all necessary modules 
    IMPLICIT NONE
    PRIVATE 

    PUBLIC ::  LOAD_B_CMP_FROM_GAMERA_OUTPUT
    PUBLIC :: ADD_STRING_ATTRIBUTE, ADD_DOUBLE_ATTRIBUTE, ADD_DOUBLE_DATA_SET_3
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
        CALL h5fopen_f (fname, H5F_ACC_RDONLY_F, file_id, h5_error)
        IF (h5_error/=0) STOP 23
        

        CALL h5gn_members_f(file_id, "/", nmembers, h5_error)
        Max_ts=-HUGE(Max_ts)
        Min_ts=HUGE(Min_ts)
        K_ts=0

        DO I = 0, nmembers - 1
            CALL h5gget_obj_info_idx_f(file_id, "/", I, step_name, tp, &
                h5_error)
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

            CALL h5dget_space_f(B_set_id, dspace_id, h5_error)
            CALL h5sget_simple_extent_dims_f(dspace_id, dims1, max_dims, h5_error)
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
            CALL h5sselect_hyperslab_f(dspace_id, H5S_SELECT_SET_F, offset, chunk_size , h5_error)   
            CALL h5dread_f(B_set_id, H5T_NATIVE_DOUBLE, TMP , chunk_size, h5_error,memspace, dspace_id)    
            Bcmp(:,:,I)=TMP(dims1(1):1:-1,:)
            CALL h5dclose_f(B_set_id, h5_error)
            CALL h5gclose_f(group_id, h5_error)
        ENDDO
        CALL GET_CADENCE(time_steps, dt)

        CALL h5fclose_f(file_id, h5_error)
        CALL h5close_f(h5_error)
    ENDSUBROUTINE

    FUNCTION GET_TIME_STEP(group_id) RESULT(RES)
        INTEGER(HID_T), INTENT(IN) :: group_id        ! File identifier 
        REAL(DP) :: RES
        CHARACTER(LEN=*), PARAMETER :: time_step_attr = "time" 
        INTEGER(HID_T) :: time_id
        INTEGER(HSIZE_T), DIMENSION(0) :: tmp_dims
        INTEGER     ::   h5_error 

        CALL h5aopen_f(group_id, time_step_attr, time_id, h5_error)
        CALL h5aread_f( time_id, H5T_NATIVE_DOUBLE, RES, tmp_dims, h5_error)
        CALL h5aclose_f(time_id, h5_error)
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
        CALL h5tcopy_f(H5T_NATIVE_CHARACTER, atype_id, h5_error)
        str_len=LEN(attr_val)
        CALL h5tset_size_f(atype_id, str_len , h5_error)
        CALL h5acreate_f(dset_id, attr_name, atype_id, aspace_id, attr_id, h5_error)
        CALL h5awrite_f(attr_id, atype_id, attr_val, adims, h5_error)
        CALL h5aclose_f(attr_id, h5_error)
        CALL h5sclose_f(aspace_id, h5_error)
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
        CALL h5tcopy_f(H5T_NATIVE_DOUBLE, atype_id, h5_error)
        CALL h5acreate_f(dset_id, attr_name, atype_id, aspace_id, attr_id, h5_error)
        CALL h5awrite_f(attr_id, atype_id, attr_val, adims, h5_error)
        CALL h5aclose_f(attr_id, h5_error)
        CALL h5sclose_f(aspace_id, h5_error)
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
        CALL h5screate_simple_f(3, dims, dspace_id, h5_error)

        CALL h5pcreate_f(H5P_DATASET_CREATE_F, plist_id, h5_error)
        CALL h5pset_chunk_f(plist_id, 3, cdims, h5_error)

        CALL h5pset_deflate_f(plist_id, 6, h5_error)

        CALL h5dcreate_f(file_id, dset_name, H5T_NATIVE_DOUBLE , dspace_id, &
            dset_id, h5_error, dcpl_id=plist_id)
        CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, dset_val, dims, h5_error)

        CALL h5sclose_f(dspace_id, h5_error)
        CALL h5pclose_f(plist_id, h5_error)
        CALL h5dclose_f(dset_id, h5_error)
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
ENDMODULE 
