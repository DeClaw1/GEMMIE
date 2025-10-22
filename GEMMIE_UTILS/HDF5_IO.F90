MODULE HDF5_IO
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE MPI_UTILITIES_MODULE

#ifndef NO_HDF5
#ifndef USE_HDF5_IO
#define USE_HDF5_IO .TRUE.
#endif
#endif


#ifdef USE_HDF5_IO
    USE HDF5_IO_UTILITIES_MODULE
#endif
    USE RECEIVERS_UTILS_MODULE
    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE CONTAINERS_MODULE
    IMPLICIT NONE
    PRIVATE
    
#ifdef USE_HDF5_IO
    INTERFACE STORE_FIELD_CMP
        MODULE PROCEDURE STORE_FIELD_CMP_1D
        MODULE PROCEDURE STORE_FIELD_CMP_3D
    ENDINTERFACE
#endif
    
    CHARACTER(len=*), PUBLIC, PARAMETER :: IE_SOL_DEF='IE_SOL_'
    CHARACTER(len=*), PUBLIC, PARAMETER :: IE_BKG_DEF='IE_BKG_'
    CHARACTER(len=*), PUBLIC, PARAMETER :: dsrc='Source_'
    CHARACTER(len=*), PUBLIC, PARAMETER :: dfwd='FWD_'
    CHARACTER(len=*), PUBLIC, PARAMETER :: dadj='ADJ_'
    CHARACTER(len=*), PUBLIC, PARAMETER :: dbkg='BKG_'
    INTEGER, PARAMETER, PUBLIC :: dname_len=LEN_TRIM(dsrc)&
        +MAX(LEN_TRIM(dfwd), LEN_TRIM(dadj), LEN_TRIM(dbkg))+4

    PUBLIC :: CREATE_FILES_FOR_SRCS
    PUBLIC :: WRITE_NORMAL_FIELDS_FOR_SRCS
    PUBLIC :: STORE_E_SOL_HDF5
    PUBLIC :: STORE_E_BKG_HDF5
    PUBLIC :: WRITE_ANOMALOUS_FIELD_FOR_SRCS
    PUBLIC :: LOAD_CONDUCTIVITY!, STORE_CONDUCTIVITY
    PUBLIC :: LOAD_CURRENTS_SPH
    PUBLIC :: LOAD_CURRENTS_CART
    PUBLIC :: GET_OUTPUT_NAME_HDF5
#ifdef USE_HDF5_IO
    PUBLIC :: STORE_FIELD_CMP
    PUBLIC :: STORE_PROCESSED_EM_FIELDS_HDF5
    PUBLIC :: STORE_PROCESSED_EM_FIELDS_TO_HDF5_FILE
    PUBLIC :: LOAD_FIELDS
    PUBLIC :: WRITE_STATIONS_POSITIONS_TO_FILE
    PUBLIC :: STORE_SPH_FIELD, STORE_CART_FIELD
    PUBLIC :: SET_DEFAULT_COMPRESSION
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
    SUBROUTINE LOAD_CONDUCTIVITY(fname, sig, mpi, field_name)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), INTENT(OUT):: sig(:,:,:)
        TYPE(MPI_STATE_TYPE) :: mpi
        CHARACTER(len=*), OPTIONAL, INTENT(IN) :: field_name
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

        IF (run_data%solver%PROBLEM_TYPE/=PROBLEM_3D) THEN
            DO I=1, Ns
                IF (SRC_HASH>0) THEN
                    IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
                ENDIF
                CALL POST_PROCESS_OUTPUT_FILE(run_data, I, mpi)
            ENDDO
            CALL BARRIER(mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_E_BKG_HDF5(run_data, I, mpi, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields
        CHARACTER(len=:), ALLOCATABLE :: fname
        CHARACTER(len=dname_len) :: dname
        INTEGER(HID_T) :: file_id
        INTEGER :: L_nm
        IF (run_data%solver%IO_format/= HDF5_FORMAT) RETURN
        IF (run_data%solver%PROBLEM_TYPE/=PROBLEM_3D) RETURN
       
        L_nm=LEN_TRIM(run_data%Sources(I)%output_suffix)
        L_nm=L_nm+LEN(IE_BKG_DEF)

        ALLOCATE(CHARACTER(len=L_nm) :: fname)
        fname=IE_BKG_DEF//run_data%Sources(I)%output_suffix

        CALL ADD_DIR_TO_PATH(run_data%solver%OUTPUT_DIR,&
            fname )

        CALL OPEN_OR_CREATE_FILE_RW(fname, file_id, mpi)

        IF (fields%SPHERICAL) THEN
            WRITE(dname, "(A, A, I4.4)") dsrc, dbkg, I
            CALL WRITE_ARRAY(fields%E_bkg_sph, mpi, dname, &
                file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
        ELSE
            WRITE(dname, "(A, A, I4.4)") dsrc, dbkg, I
            CALL WRITE_ARRAY(fields%E_bkg_cart, mpi, dname, &
                file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
        ENDIF

        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)

    ENDSUBROUTINE
    
    SUBROUTINE STORE_E_SOL_HDF5(run_data, I, mpi,  fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields
        CHARACTER(len=:), ALLOCATABLE :: fname
        CHARACTER(len=dname_len) :: dname
        CHARACTER(len=MAX(LEN_TRIM(dfwd), LEN_TRIM(dadj))) :: d_nm
        INTEGER(HID_T) :: file_id
        INTEGER :: L_nm
        IF (run_data%solver%IO_format/= HDF5_FORMAT) RETURN
        IF (run_data%solver%PROBLEM_TYPE/=PROBLEM_3D) RETURN
        
        IF ( ALLOCATED(run_data%inv_input) ) THEN
            ALLOCATE(CHARACTER(len=LEN(run_data%inv_input%ie_sol_out)) :: fname)
            fname=run_data%inv_input%ie_sol_out
        ELSE
            L_nm=LEN_TRIM(run_data%Sources(I)%output_suffix)
            L_nm=L_nm+LEN(IE_BKG_DEF)
            ALLOCATE(CHARACTER(len=L_nm) :: fname)
            fname=IE_SOL_DEF//run_data%Sources(I)%output_suffix
        ENDIF 
        CALL ADD_DIR_TO_PATH(run_data%solver%OUTPUT_DIR,&
            fname )
        
        d_nm=dfwd
        IF (run_data%Adjoint_problem) d_nm=dadj

        CALL OPEN_OR_CREATE_FILE_RW(fname, file_id, mpi)
        IF (fields%SPHERICAL) THEN
            WRITE(dname, "(A, A, I4.4)") dsrc, d_nm, I
            CALL WRITE_ARRAY(fields%E_sol_sph, mpi, dname, &
                file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
        ELSE
            WRITE(dname, "(A, A, I4.4)") dsrc, d_nm, I
            CALL WRITE_ARRAY(fields%E_sol_cart, mpi, dname, &
                file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
        ENDIF

        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)

    ENDSUBROUTINE
    
    SUBROUTINE STORE_SPH_FIELD(fname, mpi, F)
        CHARACTER(len=*) :: fname
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(IN) :: F(:,:,:,:)
        INTEGER(HID_T) :: file_id
        CALL OPEN_OR_CREATE_FILE_RW(fname, file_id, mpi)

        CALL WRITE_ARRAY(F, mpi, "Field_SPH", &
            file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
    ENDSUBROUTINE
    
    SUBROUTINE STORE_CART_FIELD(fname, mpi, F)
        CHARACTER(len=*) :: fname
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(IN) :: F(:,:,:,:,:,:,:)
        INTEGER(HID_T) :: file_id
        CALL OPEN_OR_CREATE_FILE_RW(fname, file_id, mpi)

        CALL WRITE_ARRAY(F, mpi, "Field_CART", &
            file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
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

        IF (run_data%solver%PROBLEM_TYPE==PROBLEM_3D) THEN
            DO I=1, Ns
                IF (SRC_HASH>0) THEN
                    IF (GET_OP_HASH(run_data, I)/=SRC_HASH) CYCLE
                ENDIF
                CALL POST_PROCESS_OUTPUT_FILE(run_data, I, mpi)
            ENDDO
            CALL BARRIER(mpi)
        ENDIF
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
        INTEGER :: Icmp,  I_bnd
        INTEGER :: S(4)
        IF (.NOT. run_data%solver%out_prms%SAVE_EM_FIELDS) RETURN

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

            IF (run_data%solver%out_prms%SAVE_TOTAL_FIELDS ) THEN
                IF (run_data%solver%out_prms%SAVE_E_FIELDS ) THEN
                    DO Icmp=1, 3
                        IF (.NOT. run_data%solver%out_prms%SAVE_E_CMP(Icmp)) CYCLE
                        CALL REODRER_FIELD_CMP(Icmp, I_bnd, fields(I)%E_a+fields(I)%E_n, EH_cmp)
                        CALL STORE_FIELD_CMP(file_id, TRIM("Et"//nm(Icmp)), EH_cmp, mpi)

                    ENDDO
                ENDIF
                IF (run_data%solver%out_prms%SAVE_H_FIELDS ) THEN
                    DO Icmp=1, 3
                        IF (.NOT. run_data%solver%out_prms%SAVE_H_CMP(Icmp)) CYCLE
                        CALL REODRER_FIELD_CMP(Icmp, I_bnd, fields(I)%H_a+fields(I)%H_n, EH_cmp)
                        CALL STORE_FIELD_CMP(file_id, TRIM("Ht"//nm(Icmp)), EH_cmp, mpi)
                    ENDDO
                ENDIF
            ELSE
                IF (run_data%solver%out_prms%SAVE_E_FIELDS ) THEN
                    DO Icmp=1, 3
                        IF (.NOT. run_data%solver%out_prms%SAVE_E_CMP(Icmp)) CYCLE
                        CALL REODRER_FIELD_CMP(Icmp, I_bnd, fields(I)%E_a, EH_cmp)
                        CALL STORE_FIELD_CMP(file_id, TRIM("Ea"//nm(Icmp)), EH_cmp, mpi)

                    ENDDO
                ENDIF
                IF (run_data%solver%out_prms%SAVE_H_FIELDS ) THEN
                    DO Icmp=1, 3
                        IF (.NOT. run_data%solver%out_prms%SAVE_H_CMP(Icmp)) CYCLE
                        CALL REODRER_FIELD_CMP(Icmp, I_bnd, fields(I)%H_a, EH_cmp)
                        CALL STORE_FIELD_CMP(file_id, TRIM("Ha"//nm(Icmp)), EH_cmp, mpi)
                    ENDDO
                ENDIF
            ENDIF
        ELSE
            IF (.NOT. ALLOCATED(fields(I)%E_n)) THEN
                CALL LOGGER_ERROR("Something strange. Why do you want to save normal field if it hasn't been computed?")
                RETURN
            ENDIF
            IF (.NOT. run_data%solver%out_prms%SAVE_TOTAL_FIELDS ) THEN
                S=SHAPE(fields(I)%E_n)
                IF (run_data%solver%SPHERICAL) THEN
                    ALLOCATE(EH_cmp(S(3), S(2), S(4)))
                ELSE
                    ALLOCATE(EH_cmp(S(1), S(3), S(4)))
                ENDIF
                DO Icmp=1, 3
                    IF ( run_data%solver%out_prms%SAVE_E_CMP(Icmp)) THEN
                        CALL REODRER_FIELD_CMP(Icmp, I_bnd, fields(I)%E_n, EH_cmp)
                        CALL STORE_FIELD_CMP(file_id, TRIM("En"//nm(Icmp)), EH_cmp, mpi)
                    ENDIF

                    IF ( run_data%solver%out_prms%SAVE_H_CMP(Icmp)) THEN
                        CALL REODRER_FIELD_CMP(Icmp, I_bnd, fields(I)%H_n, EH_cmp)
                        CALL STORE_FIELD_CMP(file_id, TRIM("Hn"//nm(Icmp)), EH_cmp, mpi)
                    ENDIF
                ENDDO
            ENDIF
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
    ENDSUBROUTINE

     SUBROUTINE STORE_FIELD_CMP_3D(file_id, cmp_nm, EH, mpi)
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

     SUBROUTINE STORE_FIELD_CMP_1D(file_id, cmp_nm, EH, mpi)
        INTEGER(HID_T), INTENT(IN) :: file_id
        CHARACTER(len=*),INTENT(IN) ::cmp_nm
        COMPLEX(DP), INTENT(IN) :: EH(:)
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
         INTEGER :: Icmp,  I_nested, I_bnd
         INTEGER :: S(4)
         IF ( .NOT. ALLOCATED(run_data%NIE_DATA)) RETURN
         IF ( .NOT. run_data%solver%out_prms%SAVE_EM_FIELDS ) RETURN

         CALL OPEN_FILE_RW(GET_OUTPUT_NAME_HDF5(run_data, I), file_id, mpi)
         S=SHAPE(fields(I)%nested(1)%E_a_out)
         IF (run_data%solver%SPHERICAL) THEN
             nm=names_sph
             I_bnd=1
             ALLOCATE(EH_cmp(S(3), S(2), S(4)))
         ELSE
             nm=names_cart
             I_bnd=2
             ALLOCATE(EH_cmp(S(1), S(3), S(4)))
         ENDIF
         DO I_nested=1, SIZE(run_data%NIE_DATA)
             DO Icmp=1, SIZE(fields(I)%nested(I_nested)%E_a_out, I_bnd)
                 CALL REODRER_FIELD_CMP(Icmp, I_bnd, &
                     fields(I)%nested(I_nested)%E_a_out, EH_cmp)
                 WRITE(nm2, "(A, I4.4)") "Ea"//TRIM(nm(Icmp))//"_nested_", I_nested
                 CALL STORE_FIELD_CMP(file_id, TRIM(ADJUSTL(nm2)), EH_cmp, mpi)

                 CALL REODRER_FIELD_CMP(Icmp, I_bnd, &
                     fields(I)%nested(I_nested)%H_a_out, EH_cmp)
                 WRITE(nm2, "(A, I4.4)") "Ha"//TRIM(nm(Icmp))//"_nested_", I_nested
                 CALL STORE_FIELD_CMP(file_id, TRIM(ADJUSTL(nm2)), EH_cmp, mpi)
             ENDDO
         ENDDO
         CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
     ENDSUBROUTINE

    SUBROUTINE STORE_PROCESSED_EM_FIELDS_HDF5(run_data, I,  mpi, E, H, suff )
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(IN) :: E(:,:), H(:,:)
        CHARACTER(len=*), INTENT(IN) :: suff

        INTEGER(HID_T) :: file_id
        CHARACTER(len=6), PARAMETER :: names_sph(3)= ["_theta", "_phi  ", "_r    "]
        CHARACTER(len=6), PARAMETER :: names_cart(3)=["_x    ", "_y    ", "_z    "]
        CHARACTER(len=6) :: nm(3), num
        CHARACTER(len=20) :: nm2
        INTEGER :: Icmp,  I_nested, I_bnd
        IF (run_data%solver%out_prms%SAVE_EM_FIELDS ) THEN

            CALL STORE_PROCESSED_EM_FIELDS_TO_HDF5_FILE(&
                GET_OUTPUT_NAME_HDF5(run_data, I), &
                run_data%solver%SPHERICAL,  mpi, E, H, suff )
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_PROCESSED_EM_FIELDS_TO_HDF5_FILE(fname, SPH,  mpi, E, H, suff )
        CHARACTER(len=*), INTENT(IN) :: fname
        LOGICAL, INTENT(IN) :: SPH
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(IN) :: E(:,:), H(:,:)
        CHARACTER(len=*), INTENT(IN) :: suff

        INTEGER(HID_T) :: file_id
        CHARACTER(len=6), PARAMETER :: names_sph(3)= ["_theta", "_phi  ", "_r    "]
        CHARACTER(len=6), PARAMETER :: names_cart(3)=["_x    ", "_y    ", "_z    "]
        CHARACTER(len=6) :: nm(3)
        CHARACTER(len=20+LEN_TRIM(suff)) :: nm2
        INTEGER :: Icmp  
        CALL OPEN_FILE_RW(fname, file_id, mpi)
        IF (SPH) THEN
            nm=names_sph
        ELSE
            nm=names_cart
        ENDIF
        DO Icmp=1, 3
            nm2="Et"//TRIM(nm(Icmp))//TRIM(suff)
            IF (SIZE(E) > 0) THEN
                CALL STORE_FIELD_CMP(file_id, TRIM(ADJUSTL(nm2)), E(Icmp,:), mpi)
            ENDIF
            IF (SIZE(H) > 0) THEN
                nm2="Ht"//TRIM(nm(Icmp))//TRIM(suff)
                CALL STORE_FIELD_CMP(file_id, TRIM(ADJUSTL(nm2)), H(Icmp,:), mpi)
            ENDIF
        ENDDO
        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
    ENDSUBROUTINE



    SUBROUTINE REODRER_FIELD_CMP(I_cmp, I_bnd, E_in, E_out)
        INTEGER, INTENT(IN) :: I_cmp, I_bnd
        COMPLEX(DP), INTENT(IN) :: E_in(:,:,:,:)
        COMPLEX(DP), INTENT(OUT) :: E_out(:,:,:)
        IF (I_bnd==1) THEN
            E_out=RESHAPE(E_in(I_cmp,:,:,:), SHAPE(E_out), ORDER=[2, 1, 3])
        ELSEIF(I_bnd==2) THEN
            E_out=RESHAPE(E_in(:,I_cmp,:,:), SHAPE(E_out))
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE WRITE_STATIONS_POSITIONS(run_data, I,  mpi)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        REAL(DP), ALLOCATABLE :: x_theta(:), y_phi(:), z_r(:)
        
        IF (run_data%solver%out_prms%SAVE_EM_FIELDS ) THEN
            IF (run_data%solver%SPHERICAL) THEN
                CALL GET_OBS_COORDS_SPH(run_data, I, x_theta, y_phi, z_r)
            ELSE
                CALL GET_OBS_COORDS_CART(run_data, I, x_theta, y_phi, z_r)
            ENDIF
            CALL WRITE_STATIONS_POSITIONS_TO_FILE(GET_OUTPUT_NAME_HDF5(run_data, I), &
                run_data%solver%SPHERICAL, mpi,&
                x_theta, y_phi, z_r)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE WRITE_STATIONS_POSITIONS_TO_FILE(fname, SPH, mpi, X, Y, Z)
        CHARACTER(len=*), INTENT(IN) :: fname
        LOGICAL, INTENT(IN) :: SPH
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        REAL(DP), INTENT(IN) :: X(:), Y(:), Z(:)
        INTEGER(HID_T) :: file_id
        CALL OPEN_FILE_RW(fname, file_id, mpi)
        IF (SPH) THEN
            CALL WRITE_ARRAY_AS_1D(file_id, "Theta", X, mpi)
            CALL WRITE_ARRAY_AS_1D(file_id, "Phi", Y, mpi)
            CALL WRITE_ARRAY_AS_1D(file_id, "Depth",Z, mpi)
        ELSE
            CALL WRITE_ARRAY_AS_1D(file_id, "X", X, mpi)
            CALL WRITE_ARRAY_AS_1D(file_id, "Y", Y, mpi)
            CALL WRITE_ARRAY_AS_1D(file_id, "Z", Z, mpi)
        ENDIF
        CALL ADD_POSITIONS_ATTRIBUTES(file_id, SPH, mpi)

        CALL FINALIZE_WORK_WITH_FILE(file_id,mpi)
    ENDSUBROUTINE

    SUBROUTINE ADD_POSITIONS_ATTRIBUTES(file_id, SPH, mpi)
        INTEGER(HID_T), INTENT(IN) :: file_id
        LOGICAL, INTENT(IN) :: SPH
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        IF (SPH) THEN
            IF (mpi%master) THEN
                CALL ADD_ATTRIBUTE(file_id, "Theta", "units", "degrees")
                CALL ADD_ATTRIBUTE(file_id, "Phi", "units", "degrees")
                CALL ADD_ATTRIBUTE(file_id, "Depth", "units", "m")
                CALL ADD_ATTRIBUTE(file_id, "Phi", "direction", "west-east")
                CALL ADD_ATTRIBUTE(file_id, "Theta", "direction", "north-south")
                CALL ADD_ATTRIBUTE(file_id, "Depth", "direction", "down")
            ENDIF
        ELSE
            IF (mpi%master) THEN
                CALL ADD_ATTRIBUTE(file_id, "X", "units", "m")
                CALL ADD_ATTRIBUTE(file_id, "Y", "units", "m")
                CALL ADD_ATTRIBUTE(file_id, "Z", "units", "m")
                CALL ADD_ATTRIBUTE(file_id, "Z", "direction", "down")
            ENDIF
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE LOAD_CONDUCTIVITY(fname, sig, mpi, field_name)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), INTENT(OUT):: sig(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        CHARACTER(len=*), OPTIONAL, INTENT(IN) :: field_name
        INTEGER(HID_T) :: file_id
        CALL OPEN_FILE_RD(fname, file_id, mpi)
        IF (PRESENT(field_name)) THEN
            CALL READ_ARRAY(file_id, field_name, mpi, sig)
        ELSE
            CALL READ_ARRAY(file_id, HDF5_COND_NAME, mpi, sig)
        ENDIF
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
        TYPE(MPI_STATE_TYPE) , INTENT(IN):: mpi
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
        TYPE(MPI_STATE_TYPE) , INTENT(IN):: mpi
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

    SUBROUTINE LOAD_FIELDS(fname, SPH, an, suff,  mpi, E, H, X, Y, Z)
        CHARACTER(len=*), INTENT(IN) :: fname
        LOGICAL, INTENT(IN) :: SPH
        CHARACTER(len=*), INTENT(IN) :: an
        CHARACTER(len=*), INTENT(IN) :: suff
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), ALLOCATABLE, INTENT(OUT):: E(:,:), H(:,:)
        REAL(DP), ALLOCATABLE, OPTIONAL, INTENT(OUT) :: X(:), Y(:), Z(:)
        CHARACTER(len=6), PARAMETER :: names_sph(3)= ["_theta", "_phi  ", "_r    "]
        CHARACTER(len=6), PARAMETER :: names_cart(3)=["_x    ", "_y    ", "_z    "]
        CHARACTER(len=6) :: nm_cmp(3)
        CHARACTER(len=30) :: nm
        INTEGER(HID_T) :: file_id
        COMPLEX(DP), ALLOCATABLE :: TMP(:)
        INTEGER, ALLOCATABLE :: N(:)
        INTEGER :: I,J

        CALL OPEN_FILE_RD(fname, file_id, mpi)
        IF (SPH) THEN
            CALL GET_DIMENSIONS(file_id,'Theta', N)
            nm_cmp=names_sph
            IF (PRESENT(X)) THEN
                ALLOCATE(X(N(1)))
                CALL READ_ARRAY(file_id, 'Theta', mpi, X)
            ENDIF
            IF (PRESENT(Y)) THEN
                ALLOCATE(Y(N(1)))
                CALL READ_ARRAY(file_id, 'Phi', mpi, Y)
            ENDIF
            IF (PRESENT(Z)) THEN
                ALLOCATE(Z(N(1)))
                CALL READ_ARRAY(file_id, 'Depth', mpi, Z)
            ENDIF
        ELSE
            CALL GET_DIMENSIONS(file_id,'X', N)
            nm_cmp=names_cart
            IF (PRESENT(X)) THEN
                ALLOCATE(X(N(1)))
                CALL READ_ARRAY(file_id, 'X', mpi, X)
            ENDIF
            IF (PRESENT(Y)) THEN
                ALLOCATE(Y(N(1)))
                CALL READ_ARRAY(file_id, 'Y', mpi, Y)
            ENDIF
            IF (PRESENT(Z)) THEN
                ALLOCATE(Z(N(1)))
                CALL READ_ARRAY(file_id, 'Z', mpi, Z)
            ENDIF
        ENDIF
        ALLOCATE(TMP(N(1)))
        IF (ALLOCATED(E)) DEALLOCATE(E)
        IF (ALLOCATED(H)) DEALLOCATE(H)
        DO I=1,3
            DO J=1, LEN_TRIM(an)
                nm='E'//an(J:J)//TRIM(nm_cmp(I))//suff
                IF (CMPLX_ARR_EXISTS(file_id, nm)) THEN
                    CALL READ_ARRAY(file_id, TRIM(nm), mpi, TMP)
                    IF (.NOT. ALLOCATED(E)) THEN
                        ALLOCATE(E(3, N(1)))
                        E=C_ZERO
                    ENDIF
                    E(I,:)=E(I,:)+TMP
                ENDIF
                nm='H'//an(J:J)//TRIM(nm_cmp(I))//suff
                IF (CMPLX_ARR_EXISTS(file_id, nm)) THEN
                    IF (.NOT. ALLOCATED(H)) THEN
                        ALLOCATE(H(3, N(1)))
                        H=C_ZERO
                    ENDIF
                    CALL READ_ARRAY(file_id, TRIM(nm), mpi, TMP)
                    H(I,:)=H(I,:)+TMP
                ENDIF
            ENDDO
        ENDDO
        IF (an=='an' .AND. .NOT. ALLOCATED(E) .AND. .NOT. ALLOCATED(H)) THEN
            DO I=1,3
                nm='Et'//TRIM(nm_cmp(I))//suff
                IF (CMPLX_ARR_EXISTS(file_id, nm)) THEN
                    CALL READ_ARRAY(file_id, TRIM(nm), mpi, TMP)
                    IF (.NOT. ALLOCATED(E)) THEN
                        ALLOCATE(E(3, N(1)))
                        E=C_ZERO
                    ENDIF
                    E(I,:)=E(I,:)+TMP
                ENDIF
                nm='Ht'//TRIM(nm_cmp(I))//suff
                IF (CMPLX_ARR_EXISTS(file_id, nm)) THEN
                    IF (.NOT. ALLOCATED(H)) THEN
                        ALLOCATE(H(3, N(1)))
                        H=C_ZERO
                    ENDIF
                    CALL READ_ARRAY(file_id, TRIM(nm), mpi, TMP)
                    H(I,:)=H(I,:)+TMP
                ENDIF
            ENDDO
        ENDIF

        CALL FINALIZE_WORK_WITH_FILE(file_id,mpi)
    ENDSUBROUTINE

    FUNCTION CMPLX_ARR_EXISTS(file_id, nm) RESULT(RES)
        INTEGER(HID_T), INTENT(IN) :: file_id
        CHARACTER(len=*), INTENT(IN):: nm
        LOGICAL :: RES

        RES=OBJECT_EXISTS(file_id, "Re_"//nm)
        RES=RES .AND. OBJECT_EXISTS(file_id, "Im_"//nm)
    ENDFUNCTION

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

    SUBROUTINE POST_PROCESS_OUTPUT_FILE(run_data, Isrc, mpi)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: Isrc
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER :: Ip
        CHARACTER( len=&
            LEN(run_data%solver%OUTPUT_DIR)+&
            LEN(run_data%Sources(Isrc)%output_suffix)+4) :: fname
        IF (ALLOCATED(run_data%solver%out_prms%post_process)) THEN
            IF (run_data%solver%out_prms%post_process/="") THEN
                fname=GET_OUTPUT_NAME_HDF5(run_data, Isrc)
                Ip=MODULO(Isrc, mpi%comm_size)
                IF (mpi%me==Ip) THEN
                    CALL SYSTEM(run_data%solver%out_prms%post_process// &
                        " "//fname)
                ENDIF
            ENDIF
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE ADD_DIR_TO_PATH(dir, path) 
        CHARACTER(len=*), INTENT(IN) :: dir
        CHARACTER(len=:), ALLOCATABLE, INTENT(INOUT) :: path
        CHARACTER(len=LEN_TRIM(dir)+LEN_TRIM(path)+1) ::fname
        path=ADJUSTL(path)
        IF (dir /= "" .AND. path(1:1) /= "/") THEN
            fname=TRIM(ADJUSTL(dir))//"/"//TRIM(path)
            DEALLOCATE(path)
            ALLOCATE(CHARACTER(len=LEN_TRIM(fname))::path)
            path=TRIM(fname)
        ELSE
            fname=path
        ENDIF
    ENDSUBROUTINE
ENDMODULE
