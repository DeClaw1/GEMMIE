MODULE HDF5_IO
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE MPI_UTILITIES_MODULE

#ifdef USE_HDF5_IO
    USE HDF5_IO_UTILITIES_MODULE
#endif
    USE RECIEVERS_UTILS_MODULE
    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE CONTAINERS_MODULE
    IMPLICIT NONE
    PRIVATE

    PUBLIC :: CREATE_FILES_FOR_SRCS
    PUBLIC :: WRITE_NORMAL_FIELDS_FOR_SRCS
    PUBLIC :: WRITE_E_BKG_FOR_SRCS
    PUBLIC :: WRITE_E_SOL_FOR_SRCS
    PUBLIC :: WRITE_ANOMALOUS_FIELD_FOR_SRCS
    PUBLIC :: LOAD_CONDUCTIVITY!, STORE_CONDUCTIVITY
    PUBLIC :: LOAD_CURRENTS_SPH
    PUBLIC :: LOAD_CURRENTS_CART
#ifdef USE_HDF5_IO
    PUBLIC :: STORE_FIELD_CMP
#endif
    CONTAINS

#ifndef USE_HDF5_IO
    SUBROUTINE CREATE_FILES_FOR_SRCS(run_data, SRC_HASH, mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
    ENDSUBROUTINE

    SUBROUTINE WRITE_NORMAL_FIELDS_FOR_SRCS(run_data, SRC_HASH, fields, mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi

    ENDSUBROUTINE
    SUBROUTINE WRITE_E_BKG_FOR_SRCS(run_data, SRC_HASH, fields,mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi

    ENDSUBROUTINE
    SUBROUTINE WRITE_E_SOL_FOR_SRCS(run_data, SRC_HASH, fields,mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi

    ENDSUBROUTINE
    SUBROUTINE WRITE_ANOMALOUS_FIELD_FOR_SRCS(run_data, SRC_HASH, fields,mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
    ENDSUBROUTINE
    SUBROUTINE LOAD_CONDUCTIVITY(fname, sig, mpi)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), INTENT(OUT):: sig(:,:,:)
        TYPE(MPI_STATE_TYPE) :: mpi
    ENDSUBROUTINE
    SUBROUTINE LOAD_CURRENTS_SPH(fname, mpi, J)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MPI_STATE_TYPE) :: mpi
        COMPLEX(DP), INTENT(OUT):: J(:,:,:,:)
    ENDSUBROUTINE
    SUBROUTINE LOAD_CURRENTS_CART(fname, mpi, J)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MPI_STATE_TYPE) :: mpi
        COMPLEX(DP), INTENT(OUT):: J(:,:,:,:,:,:,:)
    ENDSUBROUTINE
#else
    SUBROUTINE CREATE_FILES_FOR_SRCS(run_data, SRC_HASH, mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER :: Ns, I
        INTEGER (HID_T) :: file_id
        INTEGER :: dt(8)
        CHARACTER(LEN=40):: RUN_TIME

        IF (run_data%solver%IO_format/= HDF5_FORMAT) RETURN
        Ns=SIZE(run_data%Sources)

        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            CALL CREATE_EMPTY_FILE(GET_OUTPUT_NAME_HDF5(run_data, I), mpi)
            CALL OPEN_FILE_RW(GET_OUTPUT_NAME_HDF5(run_data, I), file_id, mpi)
            IF (mpi%master) THEN
                CALL DATE_AND_TIME(VALUES=dt)
                WRITE (RUN_TIME,'(I2.2," : ",I2.2," : ",I2.2,"  (",I2.2,".",I2.2,".",I4.4,")")') dt(5:7),dt(3),dt(2),dt(1)
                CALL ADD_ATTRIBUTE(file_id,  "Input file", run_data%input_file)
                CALL ADD_ATTRIBUTE(file_id,  "This file initiated at ", TRIM(ADJUSTL(RUN_TIME)))
                CALL ADD_ATTRIBUTE(file_id,  "Frequency", run_data%Sources(I)%freq)
                CALL ADD_ATTRIBUTE(file_id,  "Frequency unit",  "Hz")
                CALL ADD_ATTRIBUTE(file_id,  "Source type", run_data%Sources(I)%src_type_name)
            ENDIF
            CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
            CALL WRITE_STATIONS_POSITIONS(run_data, I,  mpi)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE WRITE_NORMAL_FIELDS_FOR_SRCS(run_data, SRC_HASH, fields, mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER :: Ns, I

        IF (run_data%solver%IO_format/= HDF5_FORMAT) RETURN
        Ns=SIZE(run_data%Sources)

        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            CALL STORE_AN_EM_FIELDS_HDF5(run_data, I, mpi, STORE_NORMAL_FIELD, fields)
        ENDDO

    ENDSUBROUTINE
    SUBROUTINE WRITE_E_BKG_FOR_SRCS(run_data, SRC_HASH, fields,mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi

    ENDSUBROUTINE
    SUBROUTINE WRITE_E_SOL_FOR_SRCS(run_data, SRC_HASH, fields,mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi


    ENDSUBROUTINE
    SUBROUTINE WRITE_ANOMALOUS_FIELD_FOR_SRCS(run_data, SRC_HASH, fields,mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: SRC_HASH
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER :: Ns, I

        IF (run_data%solver%IO_format/= HDF5_FORMAT) RETURN
        Ns=SIZE(run_data%Sources)

        DO I=1, Ns
            IF (SRC_HASH>0) THEN
                IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
            ENDIF
            CALL STORE_AN_EM_FIELDS_HDF5(run_data, I, mpi, STORE_ANOMALOUS_FIELD, fields)
            CALL STORE_NESTED_EM_FIELDS_HDF5(run_data, I, mpi, fields)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE STORE_AN_EM_FIELDS_HDF5(run_data, I, mpi, A_or_N, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        LOGICAL, INTENT(IN) :: A_or_N
        TYPE(FIELDS_CONTAINER),  INTENT(IN) :: fields(:)

        COMPLEX(DP), ALLOCATABLE :: EH_cmp(:,:,:)
        INTEGER(HID_T) :: file_id
        CHARACTER(len=6), PARAMETER :: names_sph(3)= ["_theta", "_phi  ", "_r    "]
        CHARACTER(len=6), PARAMETER :: names_cart(3)=["_x    ", "_y    ", "_z    "]
        CHARACTER(len=6) :: nm(3)
        INTEGER :: Icmp, Ik, I_bnd
        INTEGER :: S(4)
        IF (run_data%solver%SAVE_EM_FIELDS ) THEN

            CALL OPEN_FILE_RW(GET_OUTPUT_NAME_HDF5(run_data, I), file_id, mpi)
            IF (run_data%solver%SPHERICAL) THEN
                nm=names_sph
                I_bnd=1
            ELSE
                nm=names_cart
                I_bnd=2
            ENDIF
            IF (A_or_N .EQV. STORE_ANOMALOUS_FIELD) THEN
                IF (.NOT. ALLOCATED(fields(I)%E_a)) THEN
                    CALL LOGGER_ERROR("Something strange. Why do you want to save anomalous field if it hasn't been computed?")
                    RETURN
                ENDIF
                S=SHAPE(fields(I)%E_a)
                IF (run_data%solver%SPHERICAL) THEN
                    ALLOCATE(EH_cmp(S(3), S(2), S(4)))
                ELSE
                    ALLOCATE(EH_cmp(S(1), S(3), S(4)))
                ENDIF
                Ik=1
                DO Icmp=LBOUND(fields(I)%E_a, I_bnd), UBOUND(fields(I)%E_a, I_bnd)
                    IF (run_data%solver%SPHERICAL) THEN
                        EH_cmp=RESHAPE(fields(I)%E_a(Icmp,:,:,:), SHAPE(EH_cmp),ORDER=[2, 1, 3])
                    ELSE
                        EH_cmp=RESHAPE(fields(I)%E_a(:,Icmp,:,:), SHAPE(EH_cmp))
                    ENDIF

                    CALL STORE_FIELD_CMP(file_id, TRIM("Ea"//nm(Ik)), EH_cmp, mpi)
                    Ik=Ik+1
                ENDDO
                Ik=1
                DO Icmp=LBOUND(fields(I)%H_a, I_bnd), UBOUND(fields(I)%H_a, I_bnd)
                    IF (run_data%solver%SPHERICAL) THEN
                        EH_cmp=RESHAPE(fields(I)%H_a(Icmp,:,:,:), SHAPE(EH_cmp),ORDER=[2, 1, 3])
                    ELSE
                        EH_cmp=RESHAPE(fields(I)%H_a(:,Icmp,:,:), SHAPE(EH_cmp))
                    ENDIF
                    CALL STORE_FIELD_CMP(file_id, TRIM("Ha"//nm(Ik)), EH_cmp, mpi)
                    Ik=Ik+1
                ENDDO
            ELSE
                IF (.NOT. ALLOCATED(fields(I)%E_n)) THEN
                    CALL LOGGER_ERROR("Something strange. Why do you want to save normal field if it hasn't been computed?")
                    RETURN
                ENDIF
                S=SHAPE(fields(I)%E_n)
                IF (run_data%solver%SPHERICAL) THEN
                    ALLOCATE(EH_cmp(S(3), S(2), S(4)))
                ELSE
                    ALLOCATE(EH_cmp(S(1), S(3), S(4)))
                ENDIF
                Ik=1
                DO Icmp=LBOUND(fields(I)%E_n, I_bnd), UBOUND(fields(I)%E_n, I_bnd)
                    IF (run_data%solver%SPHERICAL) THEN
                        EH_cmp=RESHAPE(fields(I)%E_n(Icmp,:,:,:), SHAPE(EH_cmp),ORDER=[2, 1, 3])
                    ELSE
                        EH_cmp=RESHAPE(fields(I)%E_n(:,Icmp,:,:), SHAPE(EH_cmp))
                    ENDIF
                    CALL STORE_FIELD_CMP(file_id, TRIM("En"//nm(Ik)), EH_cmp, mpi)
                    Ik=Ik+1
                ENDDO
                Ik=1
                DO Icmp=LBOUND(fields(I)%H_n, I_bnd), UBOUND(fields(I)%H_n, I_bnd)
                    IF (run_data%solver%SPHERICAL) THEN
                        EH_cmp=RESHAPE(fields(I)%H_n(Icmp,:,:,:), SHAPE(EH_cmp),ORDER=[2, 1, 3])
                    ELSE
                        EH_cmp=RESHAPE(fields(I)%H_n(:,Icmp,:,:), SHAPE(EH_cmp))
                    ENDIF
                    CALL STORE_FIELD_CMP(file_id, TRIM("Hn"//nm(Ik)), EH_cmp, mpi)
                    Ik=Ik+1
                ENDDO
            ENDIF
            CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
        ENDIF
    ENDSUBROUTINE

     SUBROUTINE STORE_FIELD_CMP(file_id, cmp_nm, EH, mpi)
        INTEGER(HID_T), INTENT(IN) :: file_id
        CHARACTER(len=*),INTENT(IN) ::cmp_nm
        COMPLEX(DP), INTENT(IN) :: EH(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        CHARACTER (len=3) ::units_nm
        IF (cmp_nm(1:1)=="E") THEN
            units_nm="V/m"
        ELSE
            units_nm="A/m"
        ENDIF

        CALL WRITE_ARRAY_AS_1D(file_id, cmp_nm, EH, mpi)
        CALL ADD_STRING_ATTRIBUTE_TO_CMPLX_DSET(file_id, cmp_nm, &
            "units", units_nm, mpi)
     ENDSUBROUTINE


    SUBROUTINE STORE_NESTED_EM_FIELDS_HDF5(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER),  INTENT(IN) :: fields(:)

        COMPLEX(DP), ALLOCATABLE :: EH_cmp(:,:,:)
        INTEGER(HID_T) :: file_id
        CHARACTER(len=6), PARAMETER :: names_sph(3)= ["_theta", "_phi  ", "_r    "]
        CHARACTER(len=6), PARAMETER :: names_cart(3)=["_x    ", "_y    ", "_z    "]
        CHARACTER(len=6) :: nm(3), num
        CHARACTER(len=20) :: nm2
        INTEGER :: Icmp, Ik, I_nested, I_bnd
        INTEGER :: S(4)
        IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN
        IF (run_data%solver%SAVE_EM_FIELDS ) THEN

            CALL OPEN_FILE_RW(GET_OUTPUT_NAME_HDF5(run_data, I), file_id, mpi)
            IF (run_data%solver%SPHERICAL) THEN
                nm=names_sph
                I_bnd=1
            ELSE
                nm=names_cart
                I_bnd=2
            ENDIF
            S=SHAPE(fields(I)%nested(1)%E_a_out)
            ALLOCATE(EH_cmp(S(3), S(2), S(4)))
            DO I_nested=1, SIZE(run_data%NIE_DATA)
                Ik=1
                DO Icmp=LBOUND(fields(I)%nested(I_nested)%E_a_out,1), UBOUND(fields(I)%nested(I_nested)%E_a_out, 1)
                    EH_cmp=RESHAPE(fields(I)%nested(I_nested)%E_a_out(Icmp,:,:,:), SHAPE(EH_cmp), ORDER=[2, 1, 3])
                    WRITE(nm2, "(A, I4.4)") "Ea"//TRIM(nm(Ik))//"_nested_", I_nested
                    CALL WRITE_ARRAY_AS_1D(file_id, TRIM(nm2), EH_cmp, mpi)
                    CALL ADD_STRING_ATTRIBUTE_TO_CMPLX_DSET(file_id, TRIM(nm2), &
                        "units", "V/m", mpi)
                    Ik=Ik+1
                ENDDO
                Ik=1
                DO Icmp=LBOUND(fields(I)%nested(I_nested)%H_a_out,1), UBOUND(fields(I)%nested(I_nested)%H_a_out, 1)
                    EH_cmp=RESHAPE(fields(I)%nested(I_nested)%H_a_out(Icmp,:,:,:), SHAPE(EH_cmp), ORDER=[2, 1, 3])
                    WRITE(nm2, "(A, I4.4)") "Ha"//TRIM(nm(Ik))//"_nested_", I_nested
                    CALL WRITE_ARRAY_AS_1D(file_id, TRIM(nm2), EH_cmp, mpi)
                    CALL ADD_STRING_ATTRIBUTE_TO_CMPLX_DSET(file_id, TRIM(nm2), &
                        "units", "A/m", mpi)
                    Ik=Ik+1
                ENDDO
            ENDDO
            CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE WRITE_STATIONS_POSITIONS(run_data, I,  mpi)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        REAL(DP), ALLOCATABLE :: x_theta(:), y_phi(:), z_r(:)
        INTEGER(HID_T) :: file_id
        IF (run_data%solver%SAVE_EM_FIELDS ) THEN
            CALL OPEN_FILE_RW(GET_OUTPUT_NAME_HDF5(run_data, I), file_id, mpi)
            IF (run_data%solver%SPHERICAL) THEN
                CALL GET_OBS_COORDS_SPH(run_data, I, x_theta, y_phi, z_r)
                CALL WRITE_ARRAY_AS_1D(file_id, "Theta", x_theta, mpi)
                CALL WRITE_ARRAY_AS_1D(file_id, "Phi", y_phi, mpi)
                CALL WRITE_ARRAY_AS_1D(file_id, "Depth", z_r, mpi)

                IF (mpi%master) THEN
                    CALL ADD_ATTRIBUTE(file_id, "Theta", "units", "degrees")
                    CALL ADD_ATTRIBUTE(file_id, "Phi", "units", "degrees")
                    CALL ADD_ATTRIBUTE(file_id, "Depth", "units", "m")
                    CALL ADD_ATTRIBUTE(file_id, "Phi", "direction", "west-east")
                    CALL ADD_ATTRIBUTE(file_id, "Theta", "direction", "north-south")
                    CALL ADD_ATTRIBUTE(file_id, "Depth", "direction", "down")
                ENDIF
            ELSE
                CALL GET_OBS_COORDS_CART(run_data, I, x_theta, y_phi, z_r)
                CALL WRITE_ARRAY_AS_1D(file_id, "X", x_theta, mpi)
                CALL WRITE_ARRAY_AS_1D(file_id, "Y", y_phi, mpi)
                CALL WRITE_ARRAY_AS_1D(file_id, "Z", z_r, mpi)
                IF (mpi%master) THEN
                    CALL ADD_ATTRIBUTE(file_id, "X", "units", "m")
                    CALL ADD_ATTRIBUTE(file_id, "Y", "units", "m")
                    CALL ADD_ATTRIBUTE(file_id, "Z", "units", "m")
                    CALL ADD_ATTRIBUTE(file_id, "Z", "direction", "down")
                ENDIF
            ENDIF
            
            CALL FINALIZE_WORK_WITH_FILE(file_id,mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE LOAD_CONDUCTIVITY(fname, sig, mpi)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), INTENT(OUT):: sig(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: file_id
        CALL OPEN_FILE_RD(fname, file_id, mpi)
        CALL READ_ARRAY(file_id, HDF5_COND_NAME, mpi, sig)
        CALL FINALIZE_WORK_WITH_FILE(file_id,mpi)
    ENDSUBROUTINE

    SUBROUTINE STORE_CONDUCTIVITY(fname, siga, mpi)
        CHARACTER (LEN = *), INTENT(IN) :: fname
        REAL(DP),  INTENT(IN) :: siga(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(HID_T) :: file_id
        CALL CREATE_EMPTY_FILE(TRIM(fname), mpi)
        CALL OPEN_FILE_RW(TRIM(fname), file_id, mpi)
        CALL WRITE_ARRAY(siga, mpi, HDF5_COND_NAME,  file_id) 
        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
    ENDSUBROUTINE

    SUBROUTINE LOAD_CURRENTS_SPH(fname, mpi, J_ext_sph)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MPI_STATE_TYPE) :: mpi
        COMPLEX(DP), INTENT(OUT):: J_ext_sph(:,:,:,:)
        INTEGER(HID_T) :: file_id
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:)
        INTEGER :: S(4)
        S=SHAPE(J_ext_sph)
        ALLOCATE(TMP(S(1), S(2), S(4)))
        CALL OPEN_FILE_RD(fname, file_id, mpi)
        CALL READ_ARRAY(file_id, "J_theta", mpi, TMP)
        J_ext_sph(:, :, E_THETA, :)=TMP
        CALL READ_ARRAY(file_id, "J_phi", mpi, TMP)
        J_ext_sph(:, :, E_PHI, :)=TMP
        CALL READ_ARRAY(file_id, "J_r", mpi, TMP)
        J_ext_sph(:, :, E_R, :)=TMP
        CALL FINALIZE_WORK_WITH_FILE(file_id,mpi)
    ENDSUBROUTINE

    SUBROUTINE LOAD_CURRENTS_CART(fname, mpi, J_ext_cart)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE(MPI_STATE_TYPE) :: mpi
        COMPLEX(DP), INTENT(OUT):: J_ext_cart(:,:,:,:,:,:,:)
        INTEGER(HID_T) :: file_id
        COMPLEX(DP), ALLOCATABLE :: TMP(:, :, :, :, :, :)
        INTEGER :: S(7), S2(6)
        INTEGER, PARAMETER :: PERM(6)=[4, 1, 2, 3, 5, 6 ]
        S=SHAPE(J_ext_cart)
        S2=[S(1), S(3:)]


        ALLOCATE(TMP(S(3), S(4), S(5), S(1), S(6), S(7)))

        CALL OPEN_FILE_RD(fname, file_id, mpi)
        CALL READ_ARRAY(file_id, "J_x", mpi, TMP)
        J_ext_cart(:, E_X, :, :, :, :,:)=RESHAPE(TMP, S2, ORDER=PERM)

        CALL READ_ARRAY(file_id, "J_y", mpi, TMP)
        J_ext_cart(:, E_Y, :, :, :, :,:)=RESHAPE(TMP, S2, ORDER=PERM)

        CALL READ_ARRAY(file_id, "J_z", mpi, TMP)
        J_ext_cart(:, E_Z, :, :, :, :,:)=RESHAPE(TMP, S2, ORDER=PERM)

        CALL FINALIZE_WORK_WITH_FILE(file_id,mpi)
    ENDSUBROUTINE

#endif

    FUNCTION GET_OUTPUT_NAME_HDF5(run_data, I) RESULT(RES)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        CHARACTER( len=&
            LEN(run_data%solver%OUTPUT_DIR)+&
            LEN(run_data%Sources(I)%output_suffix)+4) :: RES
        IF (run_data%solver%OUTPUT_DIR=="") THEN
            RES=run_data%Sources(I)%output_suffix//".h5"
        ELSE
            RES=run_data%solver%OUTPUT_DIR//"/"//&
                run_data%Sources(I)%output_suffix//".h5"
        ENDIF
    ENDFUNCTION

ENDMODULE
