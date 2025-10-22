!Copyright (c) 2016 Mikhail Kruglyakov 
!This file is part of GIEM2G.
!
!GIEM2G is free software: you can redistribute it and/or modify
!it under the terms of the GNU General Public License as published by
!the Free Software Foundation, either version 2 of the License.
!
!GIEM2G is distributed in the hope that it will be useful,
!but WITHOUT ANY WARRANTY; without even the implied warranty of
!MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!GNU General Public License for more details.
!
!You should have received a copy of the GNU General Public License
!along with GIEM2G.  If not, see <http://www.gnu.org/licenses/>.
!
!
!

MODULE LOAD_INPUT_MODULE
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE ANGULAR_UTILITIES_MODULE
    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE
    USE PROCESS_JSON
    USE RADIAL_DATA_TYPES_MODULE
    USE LAYERED_MEDIA_MODULE
    USE CTL_TYPES_MODULE
    USE CARTESIAN_DATA_TYPES

    USE FIELDS_PROJECTIONS_MODULE
    USE IO_UTILITIES
    USE Distributed_IO_Module
    USE HDF5_IO

    USE INTEGRATION_TRICKS, ONLY: SET_HIGH_LATTITUDES
    USE ARRAYS_UTILITIES
    USE NIE_UTILITIES
    USE INFORMATION_MODULE

    IMPLICIT NONE
    
    PRIVATE
    INTEGER, PARAMETER,PRIVATE :: Double_P = SELECTED_REAL_KIND(15)
    
    INTEGER, PARAMETER, PRIVATE :: MAX_STRING_LEN=2048


    INTEGER,PARAMETER,PRIVATE::NOT_IMPLEMENTED=SIZE(PROBLEM_NAMES)+1

    INTERFACE SET_IF_DEFINED
        MODULE PROCEDURE SET_IF_DEFINED_NOT_STR
        MODULE PROCEDURE SET_IF_DEFINED_STR
        MODULE PROCEDURE SET_IF_DEFINED_REAL_ARRAY
        MODULE PROCEDURE SET_IF_DEFINED_LOGICAL_ARRAY
        MODULE PROCEDURE SET_IF_DEFINED_INT_ARRAY
    ENDINTERFACE

    INTERFACE GET_SOURCE_FILE_NAME
        MODULE PROCEDURE GET_SOURCE_FILE_NAME1
        MODULE PROCEDURE GET_SOURCE_FILE_NAME2
    ENDINTERFACE

    INTERFACE STOP_IF_NOT_POSITIVE
        MODULE PROCEDURE STOP_IF_NOT_POSITIVE_REAL
        MODULE PROCEDURE STOP_IF_NOT_POSITIVE_INT
    ENDINTERFACE

    INTERFACE GET_OR_STOP_IF_NOT_POSITIVE
        MODULE PROCEDURE GET_OR_STOP_IF_NOT_POSITIVE_INT
        MODULE PROCEDURE GET_OR_STOP_IF_NOT_POSITIVE_INT_ARRAY
        MODULE PROCEDURE GET_OR_STOP_IF_NOT_POSITIVE_REAL
        MODULE PROCEDURE GET_OR_STOP_IF_NOT_POSITIVE_REAL_ARRAY
    ENDINTERFACE
    
    INTERFACE SET_OR_STOP_IF_NOT_POSITIVE
        MODULE PROCEDURE SET_OR_STOP_IF_NOT_POSITIVE_INT
        MODULE PROCEDURE SET_OR_STOP_IF_NOT_POSITIVE_REAL
    ENDINTERFACE

    INTERFACE EXTRACT_ANOMALY
        MODULE PROCEDURE LOAD_SPH_ANOMALY
        MODULE PROCEDURE LOAD_CART_ANOMALY
    ENDINTERFACE

    PUBLIC :: LOAD_RUN_INPUT, READ_RUN_DATA_FROM_JSON
    PUBLIC :: LOAD_RUN_INPUT_FOR_NESTED
    PUBLIC :: LOAD_INPUT_MT_1D, LOAD_INPUT_Q_1D
    PUBLIC :: SET_NEW_BACKGROUND
    PUBLIC :: SET_NEW_ANOMALOUS_CONDUCTIVITY
    PUBLIC :: CHECK_SRC_CONSISTENCY_FOR_NESTED_PROBLEM
    PUBLIC :: SET_OP_BY_FREQS
    PUBLIC :: GET_PROC_PER_SRC, RESHAPE_ANOMALY_BY_MPI, ADD_INPUT_DIR
    PUBLIC :: LOAD_PROJ_DATA, SET_SIGA_AS_BKG
    PUBLIC :: LOAD_CART_BKG_AND_ANOMALY, EXTRACT_ANOMALY, LOAD_BACKGROUND_DATA_SPH
    PUBLIC :: IS_SPHERICAL
    PUBLIC :: GET_SIGMA_BND, LOAD_REGULAR_GRID_CART
    PUBLIC :: READ_ALL_NIE_RUN_INPUTS
CONTAINS

    SUBROUTINE READ_RUN_DATA_FROM_JSON(fname, run_data, mpi, READ_FOR_NIE_STEP, main_dir)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        LOGICAL, INTENT(IN) :: READ_FOR_NIE_STEP
        CHARACTER(len=*),  INTENT(IN) :: main_dir
        LOGICAL :: success

        run_data%input_file=TRIM(fname)

        CALL PARSE_JSON(run_data%input_file, mpi, run_data%input_data)

        IF (READ_FOR_NIE_STEP) THEN
            CALL LOAD_RUN_INPUT(run_data, mpi, success, READ_FOR_NIE_STEP, main_dir)
        ELSE
            CALL LOAD_RUN_INPUT(run_data, mpi, success)
        ENDIF

        IF ( .NOT. success ) THEN
            CALL LOGGER("Something wrong with input data in "//run_data%input_file)
            CALL FINALIZE_GEMMIE()
            STOP 5
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE LOAD_RUN_INPUT_FOR_NESTED(run_data_prev, I_n, mpi, run_data)
        TYPE (RUN_INPUT), INTENT(IN) :: run_data_prev
        INTEGER, INTENT(IN) :: I_n
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        CALL CLEAN_RUN_DATA(run_data)
        run_data%bkg=run_data_prev%bkg    
        run_data%work_bkg=run_data_prev%work_bkg
        run_data%bkg_sph=>run_data_prev%bkg_sph   
        IF (ALL(SRC_NOT_DEPENDS_ON_GRID(run_data_prev%Sources(:)%src_type))) THEN
            ALLOCATE(run_data%Sources(SIZE(run_data_prev%Sources)))
            run_data%Sources=run_data_prev%Sources
        ENDIF
        CALL READ_RUN_DATA_FROM_JSON(&
            run_data_prev%NIE_DATA(I_n)%NIE_input_file,&
            run_data, mpi, .TRUE., run_data_prev%solver%OUTPUT_DIR)
        IF (run_data_prev%solver%SPHERICAL) THEN
            IF ( .NOT. run_data%solver%SPHERICAL) THEN
                CALL SPHERICAL_TO_CART_BKG(run_data_prev%bkg, &
                    run_data%bkg)
                CALL SPHERICAL_TO_CART_BKG(run_data_prev%work_bkg, &
                    run_data%work_bkg)
            ENDIF
        ENDIF

        CALL CHECK_SRC_CONSISTENCY_FOR_NESTED_PROBLEM(run_data_prev, run_data)

        IF (run_data%solver%SPHERICAL) THEN
            IF ( .NOT. ARE_CONSISTED_DOMAINS(run_data_prev%NIE_DATA(I_n), run_data%SPH_Anomaly) ) THEN
                CALL LOGGER_ERROR("Following domains are inconsistent:")
                CALL LOGGER_ERROR("Local domain from "//TRIM(run_data_prev%input_file))
                CALL LOGGER_ERROR("Main domain from "//TRIM(run_data%input_file))
                CALL FINALIZE_GEMMIE()
                STOP 111
            ENDIF
        ELSEIF(run_data_prev%solver%SPHERICAL) THEN
            CALL LOGGER_WRN("Domains consistency check for Spherical to &
                &Cartesian problem IS DISABLED")
        ELSE
            IF ( .NOT. ARE_CONSISTED_DOMAINS(run_data_prev%NIE_DATA(I_n), run_data%CART_Anomaly) ) THEN
                CALL LOGGER_ERROR("Following domains are inconsistent:")
                CALL LOGGER_ERROR("Local domain from "//TRIM(run_data_prev%input_file))
                CALL LOGGER_ERROR("Main domain from "//TRIM(run_data%input_file))
                CALL FINALIZE_GEMMIE()
                STOP 111
            ENDIF
        ENDIF
        CALL PRINT_NESTED_DATA(run_data_prev%NIE_DATA(I_n))
        CALL SHOW_GENERAL_INFO(run_data)
    ENDSUBROUTINE

    SUBROUTINE SPHERICAL_TO_CART_BKG(bkg_sph, bkg_cart)
        TYPE (BACKGROUND_TYPE), INTENT(IN) :: bkg_sph
        TYPE (BACKGROUND_TYPE), INTENT(INOUT) :: bkg_cart
        INTEGER :: I
        REAL(DP) :: d

        bkg_cart%Nl=bkg_sph%Nl
        bkg_cart%MainSphereRadius=bkg_sph%MainSphereRadius
        bkg_cart%normalized=bkg_sph%normalized
        bkg_cart%OUTSIDE_CONDUCTITY=bkg_sph%OUTSIDE_CONDUCTITY
        IF (ALLOCATED(bkg_cart%r)) DEALLOCATE(bkg_cart%r)
        IF (ALLOCATED(bkg_cart%sigma)) DEALLOCATE(bkg_cart%sigma)
        IF (ALLOCATED(bkg_cart%eps)) DEALLOCATE(bkg_cart%eps)

        ALLOCATE(bkg_cart%sigma(0:bkg_cart%Nl-1))
        bkg_cart%sigma=REVERSE_ARRAY(bkg_sph%sigma)
        
        ALLOCATE(bkg_cart%eps(0:bkg_cart%Nl-1))
        bkg_cart%eps=REVERSE_ARRAY(bkg_sph%eps)

        ALLOCATE(bkg_cart%r(bkg_cart%Nl-1))
        bkg_cart%r(1)=bkg_sph%r(bkg_sph%Nl)-bkg_sph%r(bkg_sph%Nl-1)
        DO I=2, bkg_cart%Nl-1
            d=bkg_sph%r(bkg_sph%Nl-I+1)-bkg_sph%r(bkg_sph%Nl-I)
            bkg_cart%r(I)=bkg_cart%r(I-1)+d
        ENDDO

    ENDSUBROUTINE
    RECURSIVE SUBROUTINE READ_ALL_NIE_RUN_INPUTS(run_data_prev, mpi, NIE_runs)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_prev
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(NIE_RUN_DATA_TREE), POINTER, INTENT(INOUT) :: NIE_runs(:)
        INTEGER :: I_n, Ns

        IF (.NOT. ALLOCATED(run_data_prev%NIE_DATA)) THEN
            IF (ASSOCIATED(NIE_runs)) DEALLOCATE(NIE_runs)
            NIE_runs=>NULL()
            RETURN
        ENDIF

        Ns=SIZE(run_data_prev%Sources)
        ALLOCATE(NIE_runs(SIZE(run_data_prev%NIE_DATA)))
        DO I_n=1, SIZE(run_data_prev%NIE_DATA)
            CALL CLEAN_RUN_DATA(NIE_runs(I_n)%run_data)
            NIE_runs(I_n)%run_data%bkg=run_data_prev%bkg
            NIE_runs(I_n)%run_data%work_bkg=run_data_prev%work_bkg
            IF (ALL(SRC_NOT_DEPENDS_ON_GRID(run_data_prev%Sources(:)%src_type))) THEN
                ALLOCATE(NIE_runs(I_n)%run_data%Sources(Ns))
                NIE_runs(I_n)%run_data%Sources=run_data_prev%Sources
            ENDIF
            CALL READ_RUN_DATA_FROM_JSON(&
                run_data_prev%NIE_DATA(I_n)%NIE_input_file,&
                NIE_runs(I_n)%run_data, mpi, .TRUE., run_data_prev%solver%OUTPUT_DIR)
            CALL CHECK_SRC_CONSISTENCY_FOR_NESTED_PROBLEM(run_data_prev,&
                NIE_runs(I_n)%run_data)
            IF (NIE_runs(I_n)%run_data%solver%SPHERICAL) THEN
                IF ( .NOT. ARE_CONSISTED_DOMAINS(run_data_prev%NIE_DATA(I_n),&
                    NIE_runs(I_n)%run_data%SPH_Anomaly) ) THEN
                    CALL LOGGER_ERROR("Following domains are inconsistent:")
                    CALL LOGGER_ERROR("Local domain from "&
                        //TRIM(run_data_prev%input_file))
                    CALL LOGGER_ERROR("Main domain from "&
                        //TRIM(NIE_runs(I_n)%run_data%input_file))
                    CALL FINALIZE_GEMMIE()
                    STOP 111
                ENDIF
            ELSEIF(run_data_prev%solver%SPHERICAL) THEN
                CALL LOGGER_WRN("Domains consistency check for Spherical to &
                   &Cartesian problem IS DISABLED")
            ELSE
                IF ( .NOT. ARE_CONSISTED_DOMAINS(run_data_prev%NIE_DATA(I_n),&
                    NIE_runs(I_n)%run_data%CART_Anomaly) ) THEN
                    CALL LOGGER_ERROR("Following domains are inconsistent:")
                    CALL LOGGER_ERROR("Local domain from "&
                        //TRIM(run_data_prev%input_file))
                    CALL LOGGER_ERROR("Main domain from "&
                        //TRIM(NIE_runs(I_n)%run_data%input_file))
                    CALL FINALIZE_GEMMIE()
                    STOP 111
                ENDIF
            ENDIF

            CALL SHOW_GENERAL_INFO(NIE_runs(I_n)%run_data)

            IF ( ALLOCATED(NIE_runs(I_n)%run_data%NIE_DATA)) THEN
                CALL READ_ALL_NIE_RUN_INPUTS(NIE_runs(I_n)%run_data, mpi,&
                    NIE_runs(I_n)%NIE_runs)
            ENDIF

        ENDDO
    ENDSUBROUTINE

    SUBROUTINE LOAD_RUN_INPUT(run_data, mpi, success, NIE_STEP, main_dir)
        TYPE (RUN_INPUT), TARGET, INTENT(INOUT) :: run_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        LOGICAL, INTENT(OUT) :: success
        LOGICAL, OPTIONAL, INTENT(IN) :: NIE_STEP
        CHARACTER(len=*), OPTIONAL, INTENT(IN) :: main_dir
        INTEGER :: IERROR

        LOGICAL :: LOAD_FOR_NIE_STEP

        LOAD_FOR_NIE_STEP=.FALSE.

        IF (PRESENT(NIE_STEP)) THEN
            LOAD_FOR_NIE_STEP=NIE_STEP
        ENDIF

        IF (LOAD_FOR_NIE_STEP) THEN
            run_data%solver=LOAD_SOLVER_CTL(run_data%input_data, success,&
                main_dir)
        ELSE
            run_data%solver=LOAD_SOLVER_CTL(run_data%input_data, success)
        ENDIF

        IF (.NOT. success) RETURN
        

        
        run_data%cpt=READ_COMPUTATIONAL_PARAMS(run_data%input_data)

        IF (.NOT. LOAD_FOR_NIE_STEP) THEN
            IF (run_data%solver%SPHERICAL) THEN
                CALL LOAD_BACKGROUND_DATA_SPH(run_data%input_data, run_data%bkg)
            ELSE
                CALL LOAD_BACKGROUND_DATA_CART(run_data%input_data, run_data%bkg)
                ALLOCATE(run_data%bkg_sph)
                CALL LOAD_BACKGROUND_DATA_SPH(run_data%input_data, run_data%bkg_sph)
            ENDIF
            run_data%work_bkg=run_data%bkg
            IF (.NOT. ASSOCIATED(run_data%bkg_sph)) run_data%bkg_sph=>run_data%work_bkg
        ELSE
            run_data%cpt%use_opt_cond=.FALSE.
        ENDIF
        
        IF (run_data%solver%COMPUTE_EM_FIELD) THEN
            IF (run_data%solver%SPHERICAL) THEN
                ALLOCATE(run_data%sph_recvs)
                run_data%sph_recvs=LOAD_Receivers(run_data%input_data, run_data%bkg%MainSphereRadius, mpi)
                IF (ALLOCATED(run_data%sph_recvs%phis)) THEN
                    run_data%sph_recvs%Nphi_loc=GET_SUB_ARRAY_INDEXES(SIZE(run_data%sph_recvs%phis),&
                        mpi%me, mpi%comm_size)
                ENDIF
            ELSE
                ALLOCATE(run_data%Cart_recvs)
                run_data%Cart_recvs=LOAD_Receivers_CART(run_data%input_data)
            ENDIF
        ENDIF


        CALL LOAD_INVERSION_INPUT(run_data)
        CALL LOAD_ANOMALY(run_data, mpi, IERROR)

        CALL GET_NESTED_DATA(run_data, mpi)

        IF (ierror/=0) THEN
            success=.FALSE.
            RETURN
        ENDIF

        IF (.NOT. ALLOCATED(run_data%inv_input)) THEN

            IF (.NOT. LOAD_FOR_NIE_STEP .OR. .NOT. ALLOCATED(run_data%Sources)) THEN
                CALL LOAD_SOURCES_PARAMS(run_data%solver%SPHERICAL, run_data%input_data, &
                    run_data%solver%INPUT_DIR, run_data%Sources, ierror)
                IF (ierror/=0) THEN 
                    success=.FALSE.
                    RETURN
                ENDIF

                CALL LOAD_SOURCES_DATA_VALUES(run_data%solver%SPHERICAL, &
                    run_data%bkg%MainSphereRadius, run_data%Sources,&
                    mpi, ierror)
                IF (ierror/=0) THEN
                    success=.FALSE.
                    RETURN
                ENDIF
            ENDIF

            CALL CHECK_FOR_SRC_RECV_INCOMPATIBILITY(run_data, success)
            IF (.NOT. success)  RETURN

            CALL  SET_OP_BY_FREQS(run_data)       
        ENDIF

        IF (run_data%solver%SOLVE_EQUATION) THEN
            CALL Load_FGMRES_Ctl(run_data)
        ENDIF

    ENDSUBROUTINE


    SUBROUTINE LOAD_INPUT_MT_1D(run_data,  success)
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        LOGICAL, INTENT(OUT) :: success
        REAL(DP), ALLOCATABLE :: freqs(:)
        INTEGER :: Isrc, Nf

        run_data%solver=LOAD_SOLVER_CTL(run_data%input_data, success)

        IF (.NOT. success) RETURN
        

        CALL LOAD_BACKGROUND_DATA_CART(run_data%input_data, run_data%bkg)
        run_data%work_bkg=run_data%bkg

        CALL GET_OR_STOP_IF_NOT_POSITIVE(run_data%input_data, "Frequencies", "Frequencies",  freqs)
        Nf=SIZE(freqs)
        ALLOCATE(run_data%Sources(2*Nf))
        DO Isrc=1, Nf
            run_data%Sources(2*Isrc-1)%freq=freqs(Isrc)
            run_data%Sources(2*Isrc-1)%src_type=MT_PX_SOURCE
            run_data%Sources(2*Isrc)%freq=freqs(Isrc)
            run_data%Sources(2*Isrc)%src_type=MT_PY_SOURCE
        ENDDO

        ALLOCATE(run_data%Cart_recvs)
        run_data%Cart_recvs=LOAD_Receivers_CART(run_data%input_data)
    ENDSUBROUTINE

    SUBROUTINE LOAD_INPUT_Q_1D(input_data, bkg, freqs)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE(BACKGROUND_TYPE), INTENT(OUT) :: bkg
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: freqs(:)
        TYPE(FSON_VALUE), POINTER :: tmp

        CALL FSON_GET(input_data, "Frequencies", tmp)
        IF (ASSOCIATED(tmp)) THEN
            CALL GET_OR_STOP_IF_NOT_POSITIVE(input_data, "Frequencies", &
                "Frequencies",  freqs, R_ZERO)
        ELSE
            CALL FSON_GET(input_data, "Periods", tmp)
            IF (ASSOCIATED(tmp)) THEN
                CALL GET_OR_STOP_IF_NOT_POSITIVE(input_data, "Periods", "Periods",  freqs)
                freqs=R_ONE/freqs
            ELSE
                CALL LOGGER_ERROR("There are no information about periods or frequencies in the input file")
                CALL FINALIZE_GEMMIE()
                STOP 19
            ENDIF
        ENDIF
        CALL LOAD_BACKGROUND_DATA_SPH(input_data, bkg)
    ENDSUBROUTINE

    SUBROUTINE LOAD_CART_BKG_AND_ANOMALY(input_data, mpi, bkg,  anomaly)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (BACKGROUND_TYPE ), INTENT(OUT) :: bkg
        TYPE(CART_DOMAIN_SHAPE_TYPE), OPTIONAL, INTENT(OUT)::anomaly
        CALL LOAD_BACKGROUND_DATA_CART(input_data, bkg)
        IF (PRESENT(anomaly)) THEN
            anomaly=LOAD_CARTESIAN_DOMAIN_SHAPE(input_data, "Anomaly", mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE LOAD_REGULAR_GRID_CART(input_data, domain_name, xc, yc) 
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER (len=*), INTENT(IN) :: domain_name
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: xc(:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: yc(:)
        
        TYPE(FSON_VALUE), POINTER :: ap
        TYPE(FSON_VALUE), POINTER :: check

        IF (ALLOCATED(xc)) DEALLOCATE(xc)
        IF (ALLOCATED(yc)) DEALLOCATE(yc)

        CALL FSON_GET(input_data, domain_name, ap)
        
        CALL FSON_GET(ap, "XC", check)
        IF (.NOT. ASSOCIATED(check)) RETURN

        CALL FSON_GET(ap, "XC", xc)
        CALL FSON_GET(ap, "YC", check)
        IF (.NOT. ASSOCIATED(check)) THEN
            DEALLOCATE(xc)
            RETURN
        ENDIF
        CALL FSON_GET(ap, "YC", yc)
    ENDSUBROUTINE


    SUBROUTINE LOAD_SPH_ANOMALY(input_data, mpi,  anomaly, siga)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(OUT)::anomaly
        REAL(DP), INTENT(OUT), ALLOCATABLE, OPTIONAL :: siga(:,:,:)
        TYPE (RUN_INPUT) :: run_data
        INTEGER :: IERROR
        CHARACTER (len=2048) :: ERR_MSG
        REAL(DP) :: Sphere_Radius

        Sphere_Radius=EARTH_MEAN_RADIUS

        CALL SET_OR_STOP_IF_NOT_POSITIVE(input_data, "Model Radius", &
            "Model Radius", Sphere_Radius)
        anomaly=LOAD_SPHERICAL_DOMAIN_SHAPE(input_data, "Anomaly",Sphere_Radius , mpi)
        IF (PRESENT(siga)) THEN
            ALLOCATE(run_data%SPH_Anomaly)
            run_data%SPH_Anomaly=anomaly
            run_data%input_data=>input_data

            run_data%solver%SPHERICAL=.TRUE.
            CALL LOAD_ANOMALOUS_CONDUCTIVITY(run_data, mpi, IERROR, ERR_MSG)
            CALL ALLOCATE_SAME_SHAPE(run_data%siga,siga)
            siga=run_data%siga
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE LOAD_CART_ANOMALY(input_data, mpi,  anomaly, siga)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(OUT)::anomaly
        REAL(DP), INTENT(OUT), ALLOCATABLE, OPTIONAL :: siga(:,:,:)
        TYPE (RUN_INPUT) :: run_data
        INTEGER :: IERROR
        CHARACTER (len=2048) :: ERR_MSG
        anomaly=LOAD_CARTESIAN_DOMAIN_SHAPE(input_data, "Anomaly", mpi)
        IF (PRESENT(siga)) THEN
            ALLOCATE(run_data%CART_Anomaly)
            run_data%CART_Anomaly=anomaly
            run_data%input_data=>input_data
            run_data%solver%SPHERICAL=.FALSE.
            CALL LOAD_ANOMALOUS_CONDUCTIVITY(run_data, mpi, IERROR, ERR_MSG)
            CALL ALLOCATE_SAME_SHAPE(run_data%siga,siga)
            siga=run_data%siga
        ENDIF
    ENDSUBROUTINE

    FUNCTION IS_SPHERICAL(input_data) RESULT(RES)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        LOGICAL :: RES
        CHARACTER(len=:), ALLOCATABLE :: problem 
        CALL SET_IF_DEFINED(input_data, "Problem type", &
            problem, PROBLEM_SPHERICAL_3D)
        SELECTCASE( problem)
            CASE(PROBLEM_SPHERICAL_3D)
                RES=.TRUE.
            CASE(PROBLEM_SPHERICAL_1D)
                RES=.TRUE.
            CASE( PROBLEM_CARTESIAN_3D)
                RES=.FALSE.
            CASE( PROBLEM_CARTESIAN_1D)
                RES=.FALSE.
        ENDSELECT
    ENDFUNCTION



    FUNCTION LOAD_SOLVER_CTL(input_data,implemented, main_dir) RESULT(solver_ctl)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (SOLVER_CTL_TYPE)::solver_ctl
        LOGICAL,INTENT(OUT),OPTIONAL::implemented
        CHARACTER(len=*), INTENT(IN), OPTIONAL :: main_dir
        CHARACTER(len=:), ALLOCATABLE :: IO_FMT
        INTEGER :: N 
        solver_ctl%SOLVE_EQUATION=.TRUE.
        solver_ctl%COMPUTE_EM_FIELD=.TRUE.

        CALL SET_IF_DEFINED(input_data, "Problem type", &
            solver_ctl%PROBLEM, PROBLEM_SPHERICAL_3D)
        N=0
        CALL SET_IF_DEFINED(input_data, "Compression Level", N)
        CALL SET_DEFAULT_COMPRESSION(N)
        IF (PRESENT(implemented))    THEN
            implemented=IS_IMPLEMENTED(trim(solver_ctl%PROBLEM))
            IF (.NOT. implemented) THEN
                CALL LOGGER_ERROR("Unsupported problem type: "//trim(solver_ctl%PROBLEM))
                RETURN
            ENDIF
        ENDIF
        
        IF (solver_ctl%PROBLEM==PROBLEM_SPHERICAL_TEST) THEN
            CALL DEFINE_GEOMETRY_BY_ANOMALY(input_data, solver_ctl)
        ENDIF

        CALL SET_IF_DEFINED(input_data, "Solve Equation", &
            solver_ctl%SOLVE_EQUATION)

        CALL SET_IF_DEFINED(input_data, "Save Solution", &
               solver_ctl%out_prms%SAVE_SOLUTION)

        CALL SET_IF_DEFINED(input_data, "Calculate EM fields", &
            solver_ctl%COMPUTE_EM_FIELD)
        CALL SET_IF_DEFINED(input_data, "Save EM fields", &
               solver_ctl%out_prms%SAVE_EM_FIELDS)

        CALL SET_IF_DEFINED(input_data, "Save Electric fields", &
               solver_ctl%out_prms%SAVE_E_CMP)
           solver_ctl%out_prms%SAVE_E_FIELDS=ANY ( solver_ctl%out_prms%SAVE_E_CMP )

        CALL SET_IF_DEFINED(input_data, "Save Magnetic fields", &
            solver_ctl%out_prms%SAVE_H_CMP)
        solver_ctl%out_prms%SAVE_H_FIELDS=ANY ( solver_ctl%out_prms%SAVE_H_CMP )

        solver_ctl%out_prms%SAVE_EM_FIELDS=&
            solver_ctl%out_prms%SAVE_E_FIELDS .OR. solver_ctl%out_prms%SAVE_H_FIELDS

        CALL SET_IF_DEFINED(input_data, "Save Total fields", &
               solver_ctl%out_prms%SAVE_TOTAL_FIELDS)

        CALL SET_IF_DEFINED(input_data, "Process Output", &
               solver_ctl%out_prms%post_process, "")

        CALL SET_IF_DEFINED(input_data, "Input directory", &
            solver_ctl%INPUT_DIR, "")

        CALL SET_IF_DEFINED(input_data, "Output directory", &
            solver_ctl%OUTPUT_DIR, "")

        IF (solver_ctl%out_prms%SAVE_SOLUTION .OR. solver_ctl%out_prms%SAVE_EM_FIELDS) THEN
            IF (PRESENT(main_dir)) THEN

                IF (solver_ctl%OUTPUT_DIR /= "") THEN
                    IF (solver_ctl%OUTPUT_DIR(1:1) /= "/" ) THEN
                        solver_ctl%OUTPUT_DIR=main_dir//"/"&
                            //solver_ctl%OUTPUT_DIR
                    ENDIF
                ELSEIF (main_dir /= "") THEN
                    solver_ctl%OUTPUT_DIR=main_dir
                ENDIF

                CALL MK_DIR(solver_ctl%OUTPUT_DIR)
            ELSE
                IF (solver_ctl%OUTPUT_DIR /= "") &
                    CALL MK_DIR(solver_ctl%OUTPUT_DIR)
            ENDIF
        ENDIF



        CALL SET_IF_DEFINED(input_data, "Reuse tensors", &
               solver_ctl%ALLOW_REUSE_TENSORS)

        CALL SET_IF_DEFINED(input_data, "Previous solution as guess", &
               solver_ctl%USE_PREVIOUS_SOL_AS_GUESS)

        CALL SET_IF_DEFINED(input_data, "Calculate tensors only", &
            solver_ctl%ONLY_CALC_TENSORS)

        SELECTCASE( solver_ctl%PROBLEM)
            CASE(PROBLEM_SPHERICAL_3D)
                solver_ctl%PROBLEM_TYPE=PROBLEM_3D
                solver_ctl%SPHERICAL=.TRUE.
            CASE(PROBLEM_SPHERICAL_1D)
                solver_ctl%PROBLEM_TYPE=PROBLEM_1D
                solver_ctl%SPHERICAL=.TRUE.
            CASE( PROBLEM_CARTESIAN_3D)
                solver_ctl%PROBLEM_TYPE=PROBLEM_3D
                solver_ctl%SPHERICAL=.FALSE.
            CASE( PROBLEM_CARTESIAN_1D)
                solver_ctl%PROBLEM_TYPE=PROBLEM_1D
                solver_ctl%SPHERICAL=.FALSE.
        ENDSELECT

        IF (solver_ctl%PROBLEM_TYPE==PROBLEM_1D) THEN
            solver_ctl%out_prms%SAVE_TOTAL_FIELDS=.FALSE.
        ENDIF

        CALL SET_IF_DEFINED(input_data, "IO FORMAT", &
#ifdef USE_HDF5_IO
            IO_FMT, "HDF5")
#else
            IO_FMT, "GEMMIE BIN")
#endif

        SELECTCASE (IO_FMT)
            CASE ("GEMMIE BIN")
                solver_ctl%IO_format=GEMMIE_BIN_FORMAT
            CASE ("HDF5")
#ifdef USE_HDF5_IO
            solver_ctl%IO_format=HDF5_FORMAT
#else
            CALL LOGGER_ERROR("HDF5 FORMAT IS UNSUPPORTED IN THE CURRENT BUILD")   
            CALL LOGGER_ERROR("GEMMIE HAVE TO HALT")
            CALL FINALIZE_LOGGER()
            CALL FINALIZE_GEMMIE()
            STOP 5
#endif

         CASE DEFAULT
             CALL LOGGER_ERROR("USUPPORTED INPUT-OUTPUT FORMAT: "//IO_FMT)   
             CALL LOGGER_ERROR("GEMMIE HAVE TO HALT")
             CALL FINALIZE_LOGGER()
             CALL FINALIZE_GEMMIE()
        ENDSELECT

    ENDFUNCTION
    SUBROUTINE DEFINE_GEOMETRY_BY_ANOMALY(input_data, solver)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (SOLVER_CTL_TYPE), INTENT(INOUT) :: solver
        TYPE(FSON_VALUE), POINTER :: ptr, ptr2

        CALL FSON_GET(input_data, "Anomaly", ptr)
        IF ( .NOT. ASSOCIATED (ptr)) RETURN
        CALL FSON_GET(ptr, "Globe", ptr2)
        IF (ASSOCIATED(ptr2)) THEN
                solver%SPHERICAL=.TRUE.
        ELSE
                solver%SPHERICAL=.FALSE.
        ENDIF
    ENDSUBROUTINE 

    SUBROUTINE LOAD_INVERSION_INPUT(run_data)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (fson_value), POINTER :: pinv, pinv2
        REAL(DP), ALLOCATABLE :: tmp(:)
        CALL FSON_GET(run_data%input_data, "Inversion", pinv)
        IF (.NOT. ASSOCIATED(pinv)) RETURN
        IF (ALLOCATED(run_data%inv_input)) DEALLOCATE(run_data%inv_input)
        ALLOCATE(run_data%inv_input)
        
        CALL FSON_GET(pinv, "Observations", run_data%inv_input%obs_responses)
        CALL ADD_INPUT_DIR(run_data%solver%INPUT_DIR, run_data%inv_input%obs_responses)
        CALL FSON_GET(pinv, "Final responses", run_data%inv_input%final_responses)
        CALL ADD_INPUT_DIR(run_data%solver%OUTPUT_DIR, run_data%inv_input%final_responses)

        CALL FSON_GET(pinv, "Initial model", run_data%inv_input%initial_model_file)
        CALL ADD_INPUT_DIR(run_data%solver%INPUT_DIR, run_data%inv_input%initial_model_file)

        CALL FSON_GET(pinv, "Final model", run_data%inv_input%final_model_file)
        CALL ADD_INPUT_DIR(run_data%solver%OUTPUT_DIR, run_data%inv_input%final_model_file)

        CALL FSON_GET(pinv, "Lambda", pinv2)
        IF ( IS_ARRAY_VALUE(pinv, "Lambda")) THEN
            CALL GET_OR_STOP_IF_NOT_POSITIVE(pinv, "Lambda", "Lambda", tmp )
            run_data%inv_input%lambda2=tmp(1:2)
            IF (SIZE(tmp)>2) THEN
                run_data%inv_input%lambda=tmp(3)
            ELSE
                run_data%inv_input%lambda=SQRT(PRODUCT(run_data%inv_input%lambda2))
            ENDIF
            IF (SIZE(tmp)>3) THEN
                run_data%inv_input%N_lambda=NINT(tmp(4))
            ELSE
                run_data%inv_input%N_lambda=DEFAULT_N_LAMBDA
            ENDIF
            IF (SIZE(tmp)>4) THEN
                run_data%inv_input%k_curv_stop=tmp(5)
            ENDIF
        ELSEIF (IS_STRUCTURE(pinv, "Lambda")) THEN
            CALL GET_OR_STOP_IF_NOT_POSITIVE(pinv2, "Min", "Lambda min", &
                run_data%inv_input%lambda2(1))
            CALL GET_OR_STOP_IF_NOT_POSITIVE(pinv2, "Max", "Lambda max", &
                run_data%inv_input%lambda2(2))

            run_data%inv_input%lambda=SQRT(PRODUCT(run_data%inv_input%lambda2))
            CALL SET_IF_DEFINED(pinv2, "Default", run_data%inv_input%lambda)
            run_data%inv_input%N_lambda=DEFAULT_N_LAMBDA
            CALL SET_IF_DEFINED(pinv2, "N", run_data%inv_input%N_lambda)

            CALL SET_IF_DEFINED(pinv2, "Method", run_data%inv_input%alg_type)
            CALL SET_IF_DEFINED(pinv2, "Threshold", run_data%inv_input%k_curv_stop)
        ELSE
            CALL GET_OR_STOP_IF_NOT_POSITIVE(pinv, "Lambda", "Lambda",  run_data%inv_input%lambda)
        ENDIF

        CALL GET_OR_STOP_IF_NOT_POSITIVE(pinv, "Total misfit threshold", "Total misfit threshold", &
            run_data%inv_input%misfit_tot_th)

        CALL GET_OR_STOP_IF_NOT_POSITIVE(pinv, "Maximal misfit threshold", "Maximal misfit threshold", &
            run_data%inv_input%misfit_max_th)

        CALL GET_OR_STOP_IF_NOT_POSITIVE(pinv, "Gradient threshold", "Gradient threshold", &
            run_data%inv_input%grad_threshold)
    
        CALL SET_IF_DEFINED(pinv, "Store tensors", run_data%inv_input%store_kernels)


        CALL SET_IF_DEFINED(pinv, "Bounded optimization", run_data%inv_input%use_sigma_bnd)

        CALL SET_IF_DEFINED(pinv, "Use distortion matrix",  run_data%inv_input%use_DM)
        CALL SET_IF_DEFINED(pinv, "Optimize distortion matrix",  run_data%inv_input%search_DM)
        CALL SET_IF_DEFINED(pinv, "Search for distortion matrix at start",  run_data%inv_input%opt_DM_at_start)

        CALL SET_IF_DEFINED(pinv, "Distortion matrix only",  run_data%inv_input%opt_DM_only)

        run_data%inv_input%store_kernels=        run_data%inv_input%store_kernels .AND. &
            .NOT. run_data%inv_input%opt_DM_only

        CALL SET_IF_DEFINED(pinv, "Distortion matrix max",  run_data%inv_input%d_lims)


        run_data%inv_input%opt_DM_at_start=run_data%inv_input%opt_DM_at_start .OR. &
            run_data%inv_input%opt_DM_only
        IF (run_data%inv_input%opt_DM_only) THEN
            CALL LOGGER("ONLY Distorion matrix will be find during optimization process!!")
        ENDIF
        run_data%inv_input%use_DM=run_data%inv_input%use_DM .OR. &
            run_data%inv_input%search_DM .OR. run_data%inv_input%opt_DM_at_start 

        CALL SET_IF_DEFINED(pinv, "Interpolate to Receivers", run_data%inv_input%interp_recv)
    
        CALL SET_IF_DEFINED(pinv, "Store fields for responses",  run_data%inv_input%store_fields)
        CALL SET_IF_DEFINED(pinv, "Store gradient",  run_data%inv_input%store_grad)

        CALL SET_IF_DEFINED(pinv, "Optimization solver" , run_data%inv_input%solver_type, "LBFGS")

        SELECTCASE(TRIM(run_data%inv_input%solver_type))
!            CASE ("BB", "DG", "CG")
!                CALL FSON_GET(pinv, "Solver parameters", run_data%inv_input%solver_prms)
            CASE ("LBFGS", "LBFGS2", "LBFGS3")
                CALL SET_IF_DEFINED(pinv, "LBFGS memory size", run_data%inv_input%LBFGS_MEM)
                CALL SET_IF_DEFINED(pinv, "Strong Wolfe conditions", run_data%inv_input%wolfe_strong)

                CALL SET_INITIAL_HESSIAN(run_data, pinv)

                CALL SET_IF_DEFINED(pinv, "Load LBFGS state", run_data%inv_input%lbfgs_state_in, '')
                CALL SET_IF_DEFINED(pinv, "Save LBFGS state", run_data%inv_input%lbfgs_state_out, '')
                CALL SET_IF_DEFINED(pinv, "Load IE guess", run_data%inv_input%ie_sol_in, '')
                CALL SET_IF_DEFINED(pinv, "Save IE solution", run_data%inv_input%ie_sol_out, '')
                CALL FSON_GET(pinv, "Solver parameters", pinv2)
                IF (ASSOCIATED(pinv2)) THEN
                    CALL FSON_GET(pinv, "Solver parameters", run_data%inv_input%solver_prms)
                ELSE
                    ALLOCATE(run_data%inv_input%solver_prms(1))
                    run_data%inv_input%solver_prms=-1
                ENDIF
            CASE DEFAULT
                CALL LOGGER_ERROR("UNSUPPORTED OPTIMIZATION SOLVER: "&
                    &//run_data%inv_input%solver_type)
                CALL FINALIZE_GEMMIE()
                STOP 27
        ENDSELECT


        CALL SET_IF_DEFINED(pinv, "Minimal conductivity", run_data%inv_input%min_sig)
        CALL SET_IF_DEFINED(pinv, "Maximal conductivity", run_data%inv_input%max_sig)
        
        CALL SET_IF_DEFINED(pinv, "Stabilizer type", run_data%inv_input%Stab_kind)
        IF (run_data%inv_input%Stab_kind==STAB_GRAD_INIT_NORM .OR. run_data%inv_input%Stab_kind==STAB_GRAD_NORM) THEN
            ALLOCATE(run_data%inv_input%stab_params(3))
            run_data%inv_input%stab_params=R_ONE
            CALL SET_IF_DEFINED(pinv, "Stabilizer parameters", run_data%inv_input%stab_params)
        ELSEIF (run_data%inv_input%Stab_kind==STAB_MIN_GRAD_SUPPORT) THEN
            ALLOCATE(run_data%inv_input%stab_params(1))
            run_data%inv_input%stab_params=0.01_DP
            CALL SET_IF_DEFINED(pinv, "Stabilizer parameters", run_data%inv_input%stab_params(1))
        ELSE
            ALLOCATE(run_data%inv_input%stab_params(3))
            run_data%inv_input%stab_params=R_ONE
        ENDIF

        SELECTCASE (run_data%inv_input%Stab_kind )
            CASE(STAB_M_DIFF_NORM)
                CALL LOGGER('Difference from apriori model is used for stabilization')
            CASE(STAB_GRAD_NORM)
                CALL LOGGER('Square of the gradient norm  is used for stabilization')
            CASE(STAB_LAP_NORM)
                CALL LOGGER('Square of the laplacian norm  is used for stabilization')
            CASE(STAB_GRAD_INIT_NORM)
                CALL LOGGER('Square of the  norm for gradient differences  is used for stabilization')
            CASE(STAB_LAP_INIT_NORM)
                CALL LOGGER('Square of the  norm for laplacian differences is used for stabilization')
            CASE DEFAULT
                CALL PRINTF_ERR("UNSUPPORTED or DISABLED STABILIZER: ", &
                    run_data%inv_input%Stab_kind)
                CALL FINALIZE_GEMMIE()
                STOP 27
        ENDSELECT

        CALL SET_IF_DEFINED(pinv, "Weight by gradient", run_data%inv_input%w_by_grad)
        CALL SET_IF_DEFINED(pinv, "Scale by depth", run_data%inv_input%w_by_depths)
        CALL SET_IF_DEFINED(pinv, "Stabilizer weights z power", run_data%inv_input%stab_w_by_depths)
        
        CALL SET_IF_DEFINED(pinv, "M parametrization", run_data%inv_input%sigma2m)
        SELECTCASE(run_data%inv_input%sigma2m) 
            CASE(M_AS_LOG_SIGMA)
                CALL LOGGER ('Parametrization: M = log (sigma)' )
            CASE(M_AS_LOG_RT_SIGMA)
                CALL LOGGER ('Parametrization: M = log ((sigma-sigma_min)/(sigma_max-sigma))' )
            CASE(M_AS_LOG_RT_LOG_SIGMA)
                CALL LOGGER ('Parametrization: M = log ((log(sigma)-log(sigma_min))/(log(sigma_max)-log(sigma)))' )
            CASE DEFAULT
                CALL PRINTF_ERR("Incorrect parametrization type: ", run_data%inv_input%sigma2m)
        ENDSELECT
        
        CALL SET_IF_DEFINED(pinv, "Test", run_data%inv_input%Test)
        
        CALL LOAD_AV_WINDOW_DATA(pinv, run_data)

        CALL FSON_GET(pinv, "FGMRES", pinv2)
        IF (ASSOCIATED(pinv2)) THEN
            IF ( IS_ARRAY_VALUE(pinv2, ".")) THEN
                CALL PROCESS_FGMRES_ARRAY(pinv2, run_data%inv_input%inv_fgmres_set)
                run_data%inv_input%inv_fgmres=>NULL()
            ELSE
                ALLOCATE(run_data%inv_input%inv_fgmres)
                run_data%inv_input%inv_fgmres_set=>NULL()
                CALL PROCESS_FGMRES_SECTION(pinv2, run_data%inv_input%inv_fgmres)
            ENDIF
        ELSE
            run_data%inv_input%inv_fgmres_set=>NULL()
            run_data%inv_input%inv_fgmres=>NULL()
        ENDIF
        
        CALL LOAD_FREQUENCIES(pinv, &
            run_data%inv_input%freqs)

    ENDSUBROUTINE

    SUBROUTINE SET_INITIAL_HESSIAN(run_data, pinv)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (fson_value), POINTER, INTENT(IN) :: pinv
        TYPE (fson_value), POINTER :: p_check
        CHARACTER (len=:), ALLOCATABLE :: H0
        
        run_data%inv_input%hess_type=HESSIAN_M_STAB
        run_data%inv_input%dm_hess_type=INIT_HESS_DM_OL_SEP
        run_data%inv_input%m_hess_type=INIT_HESS_M_STAB
        CALL FSON_GET(pinv, "Initial Hessian", p_check)
        IF (ASSOCIATED(p_check)) THEN
            CALL SET_IF_DEFINED(pinv, "Initial Hessian", H0, "TULIP")
            SELECTCASE ( H0)
                CASE ("TULIP")
                    run_data%inv_input%hess_type=HESSIAN_M_STAB
                    run_data%inv_input%dm_hess_type=INIT_HESS_DM_OL_SEP
                    run_data%inv_input%m_hess_type=INIT_HESS_M_STAB
                CASE ( "OL" )
                    run_data%inv_input%hess_type=HESSIAN_OL
                    run_data%inv_input%dm_hess_type=INIT_HESS_DM_OL_SEP
                    run_data%inv_input%m_hess_type=INIT_HESS_M_OL
                CASE ( "HS")
                    run_data%inv_input%hess_type=HESSIAN_FACTR
                    run_data%inv_input%dm_hess_type=INIT_HESS_DM_OL_SEP
                    run_data%inv_input%m_hess_type=INIT_HESS_M_OL
            ENDSELECT
        ELSE
            CALL SET_IF_DEFINED(pinv, "Hessian", run_data%inv_input%hess_type)
            CALL SET_IF_DEFINED(pinv, "DM_Hessian", run_data%inv_input%dm_hess_type)
            CALL SET_IF_DEFINED(pinv, "M_Hessian", run_data%inv_input%m_hess_type)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE LOAD_FREQUENCIES(pjson, freqs)
        TYPE (fson_value), POINTER :: pjson
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: freqs(:)
        TYPE (fson_value), POINTER :: p2
        IF (ALLOCATED(freqs)) DEALLOCATE(freqs)
        CALL FSON_GET(pjson, "Frequencies", p2)
        IF (ASSOCIATED(p2)) THEN
            CALL GET_OR_STOP_IF_NOT_POSITIVE(p2, &
                ".", &
                "Frequencies", &
                freqs, R_ZERO)
        ELSE
            CALL FSON_GET(pjson, "Periods", p2)
            IF (ASSOCIATED(p2)) THEN
                CALL GET_OR_STOP_IF_NOT_POSITIVE(p2, &
                    ".", &
                    "Periods", &
                    freqs)
                freqs=R_ONE/freqs
            ENDIF
        ENDIF
        IF (ALLOCATED(freqs)) THEN
            CALL SORT_ARRAY(freqs)
            freqs=freqs(SIZE(freqs):1:-1)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE LOAD_AV_WINDOW_DATA(pinv, run_data)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (fson_value), POINTER, INTENT(IN) :: pinv
        TYPE (fson_value), POINTER :: pinv2
        CALL FSON_GET(pinv, "Window", pinv2)
        IF (.NOT. ASSOCIATED(pinv2)) RETURN

        CALL SET_IF_DEFINED(pinv2, "Mxy",  run_data%inv_input%av_opts%Nxy)
        CALL SET_IF_DEFINED(pinv2, "Mz",  run_data%inv_input%av_opts%Nz)
        CALL SET_IF_DEFINED(pinv2, "a_x",  run_data%inv_input%av_opts%a_x)
        CALL SET_IF_DEFINED(pinv2, "a_x",  run_data%inv_input%av_opts%a_y)
        CALL SET_IF_DEFINED(pinv2, "a_z",  run_data%inv_input%av_opts%a_z)
        CALL SET_IF_DEFINED(pinv2, "Use for stab",  run_data%inv_input%av_opts%use_for_stab)
        CALL SET_IF_DEFINED(pinv2, "Use reference",  run_data%inv_input%av_opts%use_ref_in_op)
        
        run_data%inv_input%av_opts%Nxy=MAX(run_data%inv_input%av_opts%Nxy, 0)
        run_data%inv_input%av_opts%Nz=MAX(run_data%inv_input%av_opts%Nz, 0)
    ENDSUBROUTINE
    


    SUBROUTINE GET_SIGMA_BND(input_data, min_sg, max_sg)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        REAL(DP), INTENT(OUT) :: min_sg, max_sg
        TYPE (fson_value), POINTER :: pinv
        
        CALL FSON_GET(input_data, "Inversion", pinv)
        min_sg=1e-6_DP
        max_sg=1e1_DP
        CALL SET_IF_DEFINED(pinv, "Minimal conductivity", min_sg)
        CALL SET_IF_DEFINED(pinv, "Maximal conductivity", max_sg)
        
    ENDSUBROUTINE

    SUBROUTINE SET_NEW_BACKGROUND(sigma, r, run_data, mpi, SphereRadius) 
        REAL(DP), INTENT(IN) :: sigma(:)
        REAL(DP), INTENT(IN) :: r(:)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(IN), OPTIONAL :: SphereRadius
        REAL(DP) :: Rm
        INTEGER :: N

        IF (PRESENT(SphereRadius)) THEN
            Rm=SphereRadius
        ELSE
            Rm=run_data%bkg%r(UBOUND(run_data%bkg%r,1))
        ENDIF
        IF (ALLOCATED(run_data%bkg%sigma)) DEALLOCATE(run_data%bkg%sigma)
        IF (ALLOCATED(run_data%bkg%r)) DEALLOCATE(run_data%bkg%r)
        IF (ALLOCATED(run_data%bkg%Layers)) DEALLOCATE(run_data%bkg%Layers)

        IF (ALLOCATED(run_data%work_bkg%sigma)) DEALLOCATE(run_data%work_bkg%sigma)
        IF (ALLOCATED(run_data%work_bkg%r)) DEALLOCATE(run_data%work_bkg%r)
        IF (ALLOCATED(run_data%work_bkg%Layers)) DEALLOCATE(run_data%work_bkg%Layers)

        run_data%bkg%Nl=-1
        run_data%bkg%normalized=.FALSE.

        run_data%work_bkg%Nl=-1
        run_data%work_bkg%normalized=.FALSE.
        N=SIZE(sigma)

        ALLOCATE(run_data%bkg%sigma(0:N-1))
        run_data%bkg%sigma=sigma
        ALLOCATE(run_data%bkg%r(N))
        run_data%bkg%r(N)=Rm
        run_data%bkg%r(1:N-1)=r

        run_data%work_bkg=run_data%bkg

        CALL ADD_TO_BKG(run_data%SPH_Anomaly, run_data%work_bkg)
        CALL SET_BKG_INDEXES(run_data%work_bkg, run_data%SPH_Anomaly)

        IF (run_data%cpt%use_opt_cond) THEN
            CALL SET_OPTIMAL_CONDUCTIVITY(run_data%siga, run_data%SPH_Anomaly,&
                mpi, run_data%work_bkg)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_NEW_ANOMALOUS_CONDUCTIVITY(siga, run_data, mpi) 
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: N 
        IF (ALLOCATED(run_data%siga)) DEALLOCATE(run_data%siga)

        N=run_data%SPH_Anomaly%Nphi_loc(2)-run_data%SPH_Anomaly%Nphi_loc(1)

        ALLOCATE(run_data%siga(run_data%SPH_Anomaly%Nr,run_data%SPH_Anomaly%Ntheta, N))
        run_data%siga=siga
        IF (run_data%cpt%use_opt_cond) THEN
            CALL SET_OPTIMAL_CONDUCTIVITY(run_data%siga, run_data%SPH_Anomaly,&
                mpi, run_data%work_bkg)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_NESTED_DATA(run_data, mpi)
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        IF (run_data%solver%SPHERICAL) THEN
            CALL GET_NESTED_DATA_SPH(run_data, mpi)
        ELSE
            CALL GET_NESTED_DATA_CART(run_data, mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_NESTED_DATA_SPH(run_data, mpi)
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (fson_value), POINTER :: nested, tmp
        INTEGER :: Nn, I, Nphi
        INTEGER, ALLOCATABLE :: MM(:)
        REAL(DP), ALLOCATABLE :: BB(:)
        REAL(DP) :: RR(2), dR

        CALL FSON_GET(run_data%input_data, "Nested Domains", nested)

        IF (.NOT. ASSOCIATED(nested)) RETURN

        ASSOCIATE(Anomaly=>run_data%SPH_Anomaly)

            Nn=FSON_VALUE_COUNT(nested)
            ALLOCATE(run_data%NIE_DATA(Nn))
            DO I=1, Nn
                tmp=>fson_value_get(nested, I)
                ALLOCATE(run_data%NIE_DATA(I)%SPH_Main_Domain)
                ASSOCIATE(NIE_DATA=>run_data%NIE_DATA(I))
                    NIE_DATA%SPH_Main_domain=Anomaly
                    !------------------- R------------------------------------!
                    dR=run_data%bkg%MainSphereRadius-Anomaly%Domain_Radius
                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "Depths range", &
                        "Depths range", BB, -dR)

                    RR(1)=Anomaly%Domain_Radius-BB(2)
                    RR(2)=Anomaly%Domain_Radius-BB(1)
                    NIE_DATA%R_plus_bnd=RR

                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "Depths rim", &
                        "R rim", MM, 0)


                    NIE_DATA%Nr_rim(1)=MM(2)
                    NIE_DATA%Nr_rim(2)=MM(1)

                    NIE_DATA%Nr_loc_plus_dom=GET_CELL_INDEX(NIE_DATA%R_plus_bnd, Anomaly%r)

                    NIE_DATA%Nr_loc_dom(1)= NIE_DATA%Nr_loc_plus_dom(1)&
                        +NIE_DATA%Nr_rim(1)

                    NIE_DATA%Nr_loc_dom(2)= NIE_DATA%Nr_loc_plus_dom(2)&
                        -NIE_DATA%Nr_rim(2)


                    CALL PRINTF_LOG("R grid+ range: ",NIE_DATA%Nr_loc_plus_dom)
                    CALL PRINTF_LOG("R grid range: ",NIE_DATA%Nr_loc_dom)

                    !-------------------  Theta ------------------------------------!

                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "Theta range", &
                        "Theta range", BB, R_ZERO)

                    NIE_DATA%Theta_plus_bnd=DEG2RAD(BB)

                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "Theta rim", &
                        "Theta rim", MM, 0)

                    NIE_DATA%Ntheta_rim=MM

                    NIE_DATA%Ntheta_loc_plus_dom=&
                        GET_CELL_INDEX(NIE_DATA%Theta_plus_bnd, Anomaly%thetas)

                    NIE_DATA%Ntheta_loc_dom(1)= NIE_DATA%Ntheta_loc_plus_dom(1)&
                        +NIE_DATA%Ntheta_rim(1)

                    NIE_DATA%Ntheta_loc_dom(2)= NIE_DATA%Ntheta_loc_plus_dom(2)&
                        -NIE_DATA%Ntheta_rim(2)


                    CALL PRINTF_LOG("Theta grid+ range: ",NIE_DATA%Ntheta_loc_plus_dom)
                    CALL PRINTF_LOG("Theta grid range: ",NIE_DATA%Ntheta_loc_dom)

                    !-------------------  Phi ------------------------------------!

                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "Phi range", &
                        "Phi range", BB, R_ZERO)

                    run_data%NIE_DATA(I)%Phi_plus_bnd=DEG2RAD(BB)

                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "Phi rim", &
                        "Phi rim", MM, 0)

                    NIE_DATA%Nphi_rim=MM
                    NIE_DATA%Nphi_loc_plus_dom=&
                        GET_CELL_INDEX(NIE_DATA%Phi_plus_bnd, Anomaly%phis)

                    NIE_DATA%Nphi_loc_dom(1)= NIE_DATA%Nphi_loc_plus_dom(1)&
                        +NIE_DATA%Nphi_rim(1)

                    NIE_DATA%Nphi_loc_dom(2)= NIE_DATA%Nphi_loc_plus_dom(2)&
                        -NIE_DATA%Nphi_rim(2)

                    CALL PRINTF_LOG("Phi grid+ range: ",NIE_DATA%Nphi_loc_plus_dom)
                    CALL PRINTF_LOG("Phi grid range: ",NIE_DATA%Nphi_loc_dom)

                    CALL FSON_GET(tmp, "Nested problem", &
                        run_data%NIE_DATA(I)%NIE_input_file)

                    Nphi=NIE_DATA%Nphi_loc_dom(2)-NIE_DATA%Nphi_loc_dom(1)+1
                    NIE_DATA%Nphi_loc=GET_SUB_ARRAY_INDEXES(Nphi, mpi)

                    CALL SET_IF_DEFINED(tmp, "P interp", NIE_DATA%P_INTERP)
                    CALL SET_IF_DEFINED(tmp, "Interpolate", NIE_DATA%run_interp)
                    CALL SET_IF_DEFINED(tmp, "Project as E", NIE_DATA%project_as_E)
                    
                    CALL SET_IF_DEFINED(tmp, "Nz rim", NIE_DATA%Nz_rim)
                    CALL SET_IF_DEFINED(tmp, "Nx rim", NIE_DATA%Nx_rim)
                    CALL SET_IF_DEFINED(tmp, "Ny rim", NIE_DATA%Ny_rim)
                    IF (ANY(NIE_DATA%Nz_rim >=0)) CALL PRINTF_LOG("Nz rim", &
                        NIE_DATA%Nz_rim)
                    IF (ANY(NIE_DATA%Nx_rim >=0)) CALL PRINTF_LOG("Nx rim", &
                        NIE_DATA%Nx_rim)
                    IF (ANY(NIE_DATA%Nx_rim >=0)) CALL PRINTF_LOG("Ny rim", &
                        NIE_DATA%Ny_rim)
                END ASSOCIATE
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE GET_NESTED_DATA_CART(run_data, mpi)
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (fson_value), POINTER :: nested, tmp
        INTEGER :: Nn, I, Nphi
        INTEGER, ALLOCATABLE :: MM(:)
        REAL(DP), ALLOCATABLE :: BB(:)

        CALL FSON_GET(run_data%input_data, "Nested Domains", nested)

        IF (.NOT. ASSOCIATED(nested)) RETURN

        ASSOCIATE(Anomaly=>run_data%CART_Anomaly)

            Nn=FSON_VALUE_COUNT(nested)
            ALLOCATE(run_data%NIE_DATA(Nn))
            DO I=1, Nn
                tmp=>fson_value_get(nested, I)
                ALLOCATE(run_data%NIE_DATA(I)%Cart_Main_Domain)
                ASSOCIATE(NIE_DATA=>run_data%NIE_DATA(I))
                    NIE_DATA%CART_Main_domain=Anomaly
                    !------------------- Z------------------------------------!
                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "Depths range", &
                        "Depths range", BB, R_ZERO)

                    NIE_DATA%R_plus_bnd=BB

                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "Depths rim", &
                        "Z rim", MM, 0)

                    NIE_DATA%Nr_rim=MM

                    NIE_DATA%Nr_loc_plus_dom=GET_CELL_INDEX(NIE_DATA%R_plus_bnd, Anomaly%z)

                    NIE_DATA%Nr_loc_dom(1)= NIE_DATA%Nr_loc_plus_dom(1)&
                        +NIE_DATA%Nr_rim(1)

                    NIE_DATA%Nr_loc_dom(2)= NIE_DATA%Nr_loc_plus_dom(2)&
                        -NIE_DATA%Nr_rim(2)


                    CALL PRINTF_LOG("Z grid+ range: ",NIE_DATA%Nr_loc_plus_dom)
                    CALL PRINTF_LOG("Z grid range: ",NIE_DATA%Nr_loc_dom)

                    !-------------------  X ------------------------------------!

                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "X range", &
                        "X range", BB, -Anomaly%X_origin)

                    NIE_DATA%Theta_plus_bnd=BB

                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "X rim", &
                        "X rim", MM, 0)

                    NIE_DATA%Ntheta_rim=MM

                    NIE_DATA%Ntheta_loc_plus_dom=&
                        GET_CELL_INDEX(NIE_DATA%Theta_plus_bnd, Anomaly%dx, Anomaly%X_origin)

                    NIE_DATA%Ntheta_loc_dom(1)= NIE_DATA%Ntheta_loc_plus_dom(1)&
                        +NIE_DATA%Ntheta_rim(1)

                    NIE_DATA%Ntheta_loc_dom(2)= NIE_DATA%Ntheta_loc_plus_dom(2)&
                        -NIE_DATA%Ntheta_rim(2)


                    CALL PRINTF_LOG("X grid+ range: ",NIE_DATA%Ntheta_loc_plus_dom)
                    CALL PRINTF_LOG("X grid range: ",NIE_DATA%Ntheta_loc_dom)

                    !-------------------  Y ------------------------------------!

                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "Y range", &
                        "Y range", BB, -Anomaly%Y_origin)

                    run_data%NIE_DATA(I)%Phi_plus_bnd=BB

                    CALL GET_OR_STOP_IF_NOT_POSITIVE(tmp, "Y rim", &
                        "Y rim", MM, 0)

                    NIE_DATA%Nphi_rim=MM
                    NIE_DATA%Nphi_loc_plus_dom=GET_CELL_INDEX(NIE_DATA%Phi_plus_bnd, &
                        Anomaly%dy, Anomaly%Y_origin)

                    NIE_DATA%Nphi_loc_dom(1)= NIE_DATA%Nphi_loc_plus_dom(1)&
                        +NIE_DATA%Nphi_rim(1)

                    NIE_DATA%Nphi_loc_dom(2)= NIE_DATA%Nphi_loc_plus_dom(2)&
                        -NIE_DATA%Nphi_rim(2)

                    CALL PRINTF_LOG("Y grid+ range: ",NIE_DATA%Nphi_loc_plus_dom)
                    CALL PRINTF_LOG("Y grid range: ",NIE_DATA%Nphi_loc_dom)

                    CALL FSON_GET(tmp, "Nested problem", &
                        run_data%NIE_DATA(I)%NIE_input_file)

                    Nphi=NIE_DATA%Nphi_loc_dom(2)-NIE_DATA%Nphi_loc_dom(1)+1
                    NIE_DATA%Nphi_loc=GET_SUB_ARRAY_INDEXES(Nphi, mpi)

                    CALL SET_IF_DEFINED(tmp, "Project as E", NIE_DATA%project_as_E)
                    CALL SET_IF_DEFINED(tmp, "Interpolate", NIE_DATA%run_interp)
                END ASSOCIATE
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    


    SUBROUTINE LOAD_BACKGROUND_DATA_SPH(input_data, BKG)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (BACKGROUND_TYPE ), INTENT(INOUT) :: BKG

        REAL(DP) ::Sphere_Radius
        INTEGER::N,I

        REAL(Double_P),ALLOCATABLE::sg(:),t(:)
        Sphere_Radius=EARTH_MEAN_RADIUS

        CALL SET_OR_STOP_IF_NOT_POSITIVE(input_data, "Model Radius", &
            "Model Radius", Sphere_Radius)

        bkg%OUTSIDE_CONDUCTITY=OUTSIDE_CONDUCTITY
        CALL SET_IF_DEFINED(input_data, "Background.Space conductivity", bkg%OUTSIDE_CONDUCTITY )

        IF (IS_ABSOLUTE_INSULATOR) THEN
            CALL LOGGER("GEMMIE _ENFORCE_ ZERO conductivity and permittivity for the outspace!")
        ENDIF

        CALL GET_OR_STOP_IF_NOT_POSITIVE(input_data, "Background.Conductivity", &
            "Conductivity of background layers", sg)

        N=SIZE(sg);
        ALLOCATE(BKG%sigma(0:N-1))
        BKG%sigma=REVERSE_ARRAY(sg)

        sg=R_ONE

        CALL SET_IF_DEFINED(input_data, "Background.Permittivity", sg )
        ALLOCATE(BKG%eps(0:N-1))
        BKG%eps=REVERSE_ARRAY(sg)

        ALLOCATE(BKG%r(N))
        BKG%r(N)=Sphere_Radius
        IF (N>1) THEN
            CALL GET_OR_STOP_IF_NOT_POSITIVE(input_data, "Background.Thickness",&
               "Thickness of background layers", t)

            IF ( (N-SIZE(t))/=1 )    THEN
                CALL LOGGER("INCONSISTENT BACKGROUND!")
                STOP
            ENDIF

            DO I=N-1,1,-1
                BKG%r(I)=BKG%r(I+1)-t(N-I)
            ENDDO

            DEALLOCATE(t)
        ENDIF
        BKG%MainSphereRadius=BKG%r(N)
        BKG%Nl=N
    ENDSUBROUTINE

    SUBROUTINE LOAD_BACKGROUND_DATA_CART(input_data, BKG) 
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (BACKGROUND_TYPE ), INTENT(INOUT) :: BKG

        INTEGER::N,I

        REAL(Double_P), ALLOCATABLE :: sg(:), t(:)

        BKG%MainSphereRadius=EARTH_MEAN_RADIUS
        CALL SET_OR_STOP_IF_NOT_POSITIVE(input_data, "Model Radius", &
            "Model Radius", BKG%MainSphereRadius)

        bkg%OUTSIDE_CONDUCTITY=OUTSIDE_CONDUCTITY
        CALL SET_IF_DEFINED(input_data, "Background.Space conductivity", bkg%OUTSIDE_CONDUCTITY )

        CALL GET_OR_STOP_IF_NOT_POSITIVE(input_data, "Background.Conductivity", &
            "Conductivity of background layers", sg)

        N=SIZE(sg);
        BKG%Nl=N
        ALLOCATE(BKG%sigma(0:N-1))
        BKG%sigma=sg
        
        sg=R_ONE

        CALL SET_IF_DEFINED(input_data, "Background.Permittivity", sg )
        ALLOCATE(BKG%eps(0:N-1))
        BKG%eps=sg

        ALLOCATE(BKG%r(N-1))
        IF (N>1) THEN
            CALL GET_OR_STOP_IF_NOT_POSITIVE(input_data, "Background.Thickness",&
               "Thickness of background layers", t)

            IF ( (N-SIZE(t))/=1 )    THEN
                CALL LOGGER("INCONSISTENT BACKGROUND!")
                STOP
            ENDIF
            bkg%r(1)=t(1)
            DO I=2,N-1
                bkg%r(I)=bkg%r(I-1)+t(I)
            END DO

            DEALLOCATE(t)
        ENDIF
    ENDSUBROUTINE

    FUNCTION LOAD_CARTESIAN_DOMAIN_SHAPE(input_data, domain_name, mpi) RESULT(Domain)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER (len=*), INTENT(IN) :: domain_name
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(CART_DOMAIN_SHAPE_TYPE)::Domain
        
        TYPE(FSON_VALUE), POINTER :: ap
        REAL(DP) :: lx, ly
        REAL(DP), ALLOCATABLE:: z0(:)
        TYPE(FSON_VALUE), POINTER :: check


        CALL FSON_GET(input_data, domain_name, ap)
        

        CALL GET_OR_STOP_IF_NOT_POSITIVE(ap, "Nx",&
            "Number of cells in X direction in"//domain_name, Domain%Nx)

        CALL GET_OR_STOP_IF_NOT_POSITIVE(ap, "Ny",&
            "Number of cells in Y direction in"//domain_name, Domain%Ny)

        CALL GET_OR_STOP_IF_NOT_POSITIVE(ap, "Lx",&
            domain_name//" size in X direction", lx)

        CALL GET_OR_STOP_IF_NOT_POSITIVE(ap, "Ly",&
            domain_name//" size in Y direction", ly)

        Domain%dx=lx/Domain%Nx
        Domain%dy=ly/Domain%Ny

        CALL GET_OR_STOP_IF_NOT_POSITIVE(ap, "zborders", "Cells' boundaries", z0, 0d0)
        Domain%Nz=size(z0)-1;
        ALLOCATE(Domain%z(0:Domain%Nz))
        Domain%z=z0

        ALLOCATE(Domain%dz(1:Domain%Nz))
        Domain%dz=Domain%z(1:Domain%Nz)-Domain%z(0:Domain%Nz-1)

        Domain%Ny_loc=GET_SUB_ARRAY_INDEXES(Domain%Ny, mpi)

        CALL SET_IF_DEFINED(ap, "Origin.X", Domain%X_origin)
        CALL SET_IF_DEFINED(ap, "Origin.Y", Domain%Y_origin)

        CALL FSON_GET(input_data, "Polynomial orders", check)
        IF (ASSOCIATED(check)) THEN

            CALL GET_OR_STOP_IF_NOT_POSITIVE(check, "X",&
                "Polynomial order in X direction", Domain%Px, 0)

            CALL GET_OR_STOP_IF_NOT_POSITIVE(check, "Y",&
                "Polynomial order in Y direction", Domain%Py, 0)

            CALL GET_OR_STOP_IF_NOT_POSITIVE(check, "Z",&
                "Polynomial order in z direction", Domain%Pz, 0)
        ELSE
            Domain%Px=0
            Domain%Py=0
            Domain%Pz=0
        ENDIF
    ENDFUNCTION

    FUNCTION LOAD_SPHERICAL_DOMAIN_SHAPE(input_data, domain_name, RE, mpi) RESULT(Domain)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER (len=*), INTENT(IN) :: domain_name
        REAL(DP),  INTENT(IN) :: RE
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(SPH_DOMAIN_SHAPE_TYPE)::Domain

        TYPE(FSON_VALUE), POINTER :: ap
        INTEGER::I
        REAL(DP),ALLOCATABLE::thetas(:), d(:), theta_rng(:), phi_rng(:)
        REAL(DP)::Sphere_Radius, phi0, dR
        REAL(DP)::dtheta, dphi
        TYPE(FSON_VALUE), POINTER :: check

        Sphere_Radius=RE

        CALL FSON_GET(input_data, domain_name, ap)
        
        CALL SET_OR_STOP_IF_NOT_POSITIVE(ap, "Radius of "//domain_name, &
           "Radius of "//domain_name, Sphere_Radius)

       CALL STOP_IF_LARGE_RADIUS("The external radius of "//domain_name, &
            Sphere_Radius, RE)

        dR=RE-Sphere_Radius
        IF (ABS(dR) <=EPSILON(RE)*10.0_DP) dR=R_ZERO
        Domain%Globe=.TRUE.
        CALL SET_IF_DEFINED(ap, "Globe", Domain%Globe)

        CALL GET_OR_STOP_IF_NOT_POSITIVE(ap, "Nphi",&
            "Number of cells in Phi direction in"//domain_name, Domain%Nphi)

        Domain%Ntheta=-1
        CALL FSON_GET(ap, "Ntheta", check)

        IF (ASSOCIATED(check)) THEN
            CALL GET_OR_STOP_IF_NOT_POSITIVE(ap, "Ntheta", &
                "Number of cells in Theta direction in"//domain_name, Domain%Ntheta)
        ENDIF

        CALL FSON_GET(ap, "Thetas", check)

        IF (ASSOCIATED(check)) THEN
            CALL GET_OR_STOP_IF_NOT_POSITIVE(check, "", "Thetas", thetas, 0d0)
            thetas=DEG2RAD(thetas)
            IF ( Domain%Globe) THEN
                IF (thetas(1)>TINY(R_ONE) .OR. ABS(thetas(SIZE(thetas))/PI-R_ONE) >R_ACCURACY ) THEN
                    CALL LOGGER_ERROR("Thetas values are inconsinsten with GLOBAL model ")
                    CALL PRINTF_ERR("North theta boundary :", thetas(1))
                    CALL PRINTF_ERR("South theta boundary :", thetas(SIZE(thetas)))
                    CALL FINALIZE_GEMMIE()
                    STOP 18
                ELSE
                    thetas(1)=R_ZERO
                    thetas(SIZE(thetas))=PI
                ENDIF
            ENDIF
            Domain%Ntheta=SIZE(thetas)-1
            ALLOCATE(Domain%thetas(0:Domain%Ntheta))
            Domain%thetas=thetas
        ELSEIF (Domain%Ntheta>0) THEN
            IF (.NOT. Domain%Globe) THEN
                CALL GET_OR_STOP_IF_NOT_POSITIVE(ap, "Theta range",  "Theta range", theta_rng, 0d0)
                IF ( SIZE(theta_rng)/=2 ) THEN
                    CALL LOGGER_ERROR("There must be exactly TWO values in Theta range")
                    CALL PRINTF_ERR("Theta range :", theta_rng)
                    CALL FINALIZE_GEMMIE()
                    STOP 18
                ENDIF
                theta_rng=DEG2RAD(theta_rng)
            ELSE
                ALLOCATE(theta_rng(2))
                theta_rng(1)=R_ZERO
                theta_rng(2)=PI
            ENDIF
            dtheta=(theta_rng(2)-theta_rng(1))/Domain%Ntheta
            ALLOCATE(Domain%thetas(0:Domain%Ntheta))
            Domain%thetas=theta_rng(1)+[(dtheta*I, I=0, Domain%Ntheta)]
        ELSE
            CALL LOGGER_ERROR("You MUST set cells boundaries in theta direction or their numeber for uniform grid ")
            CALL FINALIZE_GEMMIE()
            STOP 18
        ENDIF

        IF (Domain%Globe) THEN
            Domain%PHI_TYPE=PHI_GLOBE
            ALLOCATE(phi_rng(2))
            phi_rng(1)=R_ZERO
            phi_rng(2)=R_TWO*PI
        ELSE
            Domain%PHI_TYPE=PHI_LOC_SYMM
            CALL GET_OR_STOP_IF_NOT_POSITIVE(ap, "Phi range",  "Phi range", phi_rng, -180d0)
            IF ( SIZE(theta_rng)/=2 ) THEN
                CALL LOGGER_ERROR("There must be exactly TWO values in Phi range")
                CALL PRINTF_ERR("Phi range :", phi_rng)
                CALL FINALIZE_GEMMIE()
                STOP 18
            ENDIF
            phi_rng=DEG2RAD(phi_rng)
        ENDIF

        Domain%phi0=phi_rng(1)
        Domain%dphi=(phi_rng(2)-phi_rng(1))/Domain%Nphi

        ALLOCATE(Domain%phis(0:Domain%Nphi))
        Domain%phis=Domain%phi0+[(Domain%dphi*I, I=0, Domain%Nphi)]

        IF (ALLOCATED(thetas)) DEALLOCATE(thetas)

        CALL GET_OR_STOP_IF_NOT_POSITIVE(ap, "rdepths",&
            "Depths of "//domain_name//" layers", d, -dR)

        Domain%Nr=SIZE(d)-1
        ALLOCATE(Domain%r(0:SIZE(d)-1))
        DO I=0,Domain%Nr
            Domain%r(I)=Sphere_Radius-d(Domain%Nr-I+1)
        ENDDO
        Domain%Domain_Radius=Sphere_Radius
        DEALLOCATE(d)
        Domain%Nphi_loc=GET_SUB_ARRAY_INDEXES(Domain%Nphi, mpi)
    ENDFUNCTION

    FUNCTION DOMAIN_SHAPE_FOR_TIPPERS( RE) RESULT(Domain)
        REAL(DP),  INTENT(IN) :: RE
        TYPE(SPH_DOMAIN_SHAPE_TYPE)::Domain
        REAL(DP), PARAMETER :: TIPPERS_THICK=R_ONE-1e-8_DP
        Domain%Globe=.TRUE.

        Domain%Ntheta=-1
        Domain%Nphi=-1
        Domain%PHI_TYPE=PHI_GLOBE

        Domain%phi0=R_ZERO
        Domain%dphi=R_ZERO
        Domain%Nr=1
        ALLOCATE(Domain%r(0:1))
        Domain%r(0)=RE*TIPPERS_THICK
        Domain%r(1)=RE
        Domain%Domain_Radius=RE
    ENDFUNCTION



    SUBROUTINE LOAD_SOURCES_PARAMS(SPH, input_data, input_dir, Sources, ierror)
        LOGICAL, INTENT(IN) :: SPH
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER(len=*), INTENT(IN) :: input_dir
        TYPE (SOURCE_DATA_TYPE), ALLOCATABLE, INTENT(INOUT) :: Sources(:)
        INTEGER, INTENT(INOUT) :: ierror
        TYPE(FSON_VALUE), POINTER :: src_path, p_src, check1

        REAL(DP)::f
        INTEGER:: Nsrc, I
        CHARACTER(len=:), ALLOCATABLE :: src_type_str
        ierror=0
        IF (ALLOCATED(Sources)) DEALLOCATE(Sources)
        
        CALL FSON_GET(input_data, "Sources", src_path)
        IF ( .NOT. ASSOCIATED(src_path)) THEN
            ierror=1
            RETURN
        ENDIF
        Nsrc=FSON_VALUE_COUNT(src_path)
        ALLOCATE(Sources(Nsrc))
        SOURCES_LOOP: DO I=1, Nsrc
            p_src=>FSON_VALUE_GET(src_path, I)
            CALL FSON_GET(p_src, "Frequency", check1)
            IF (ASSOCIATED(check1)) THEN
                CALL GET_OR_STOP_IF_NOT_POSITIVE(check1, "", "Frequency", f, R_ZERO)
                Sources(I)%freq=f
            ELSE
                CALL FSON_GET(p_src, "Period", check1)
                IF (ASSOCIATED(check1)) THEN
                    CALL GET_OR_STOP_IF_NOT_POSITIVE(check1, "", "Period", f)
                    Sources(I)%freq=R_ONE/f
                ELSE
                    CALL LOGGER_ERROR("Something wrong with frequencies")
                    CALL FINALIZE_GEMMIE()
                    STOP 21
                ENDIF
            ENDIF
            CALL FSON_GET(p_src, "Source Type", src_type_str)

            SELECT CASE (src_type_str)
            CASE(SHS_SOURCE_NAME)
                Sources(I)%src_type=SHS_SOURCE 
            CASE (RHS_SOURCE_NAME)
                Sources(I)%src_type=RHS_SOURCE 
            CASE (SECS_SOURCE_NAME)
                Sources(I)%src_type=SECS_SOURCE 
            CASE (INSIDE_ANOMALY_SOURCE_NAME)
                Sources(I)%src_type=INSIDE_ANOMALY_SOURCE 
            CASE (OUTSIDE_ANOMALY_SOURCE_NAME)
                Sources(I)%src_type=OUTSIDE_ANOMALY_SOURCE
            CASE (TIPPERS_SOURCE_NAME, SPHERICAL_MT_SOURCE_NAME)
                Sources(I)%src_type=SPHERICAL_MT_SOURCE
            CASE (MT_PX_SOURCE_NAME)
                Sources(I)%src_type=MT_PX_SOURCE
                IF ( SPH ) THEN
                    CALL LOGGER("Source type "//src_type_str//" is inconsistent with SPHERICAL problem")
                    ierror=I
                    EXIT SOURCES_LOOP
                ENDIF
            CASE (MT_PY_SOURCE_NAME)
                Sources(I)%src_type=MT_PY_SOURCE
                IF (SPH ) THEN
                    CALL LOGGER("Source type "//src_type_str//" is inconsistent with SPHERICAL problem")
                    ierror=I
                    EXIT SOURCES_LOOP
                ENDIF
            CASE DEFAULT
                CALL PRINTF_LOG("Unsupported source type: "//src_type_str//" in the source ", I)
                ierror=I
                EXIT SOURCES_LOOP
            ENDSELECT
            ALLOCATE(CHARACTER(len=LEN(src_type_str)):: Sources(I)%src_type_name)
            Sources(I)%src_type_name=src_type_str
            IF (Sources(I)%src_type>0) THEN
                CALL FSON_GET(p_src, "Source Data", Sources(I)%Source_Data_fn)
                CALL ADD_INPUT_DIR(input_dir, Sources(I)%Source_Data_fn)
            ENDIF

            IF (Sources(I)%src_type==OUTSIDE_ANOMALY_SOURCE) THEN
                ALLOCATE(Sources(I)%Currents_Data)
                CALL FSON_GET(p_src, "Source Domain", Sources(I)%Currents_Data%fname)
                CALL ADD_INPUT_DIR(input_dir, Sources(I)%Currents_Data%fname)
            ENDIF

            IF (Sources(I)%src_type==TIPPERS_SOURCE) THEN
                ALLOCATE(Sources(I)%Currents_Data)
                CALL GET_OR_STOP_IF_NOT_POSITIVE(p_src, "Pole Theta", "Pole Theta",&
                    Sources(I)%Currents_Data%pole_theta, R_ZERO)

                CALL GET_OR_STOP_IF_NOT_POSITIVE(p_src, "Pole Phi", "Pole Phi",&
                    Sources(I)%Currents_Data%pole_phi, R_ZERO)
            ENDIF

            CALL FSON_GET(p_src, "Output suffix", Sources(I)%output_suffix)
            
            CALL FSON_GET(p_src, "IE solution", check1)
            IF (ASSOCIATED(check1)) &
                CALL FSON_GET(check1, "", Sources(I)%guess_path)

            CALL SET_IF_DEFINED(p_src, "Dump tensors", Sources(I)%dump_tensors)

            CALL SET_IF_DEFINED(p_src, "Dump series", Sources(I)%dump_series)
            CALL SET_IF_DEFINED(p_src, "Dump scalars", Sources(I)%dump_scalars)

            Sources(I)%load_a2a_tensors=.FALSE.
            Sources(I)%tensors_before_fft=.TRUE.

            CALL FSON_GET(p_src, "A2A Tensor", check1)
            IF (ASSOCIATED(check1)) THEN
                Sources(I)%load_a2a_tensors=.TRUE.
                CALL SET_IF_DEFINED(check1, "Compute FFT", Sources(I)%tensors_before_fft)
                CALL FSON_GET(check1, "Path", Sources(I)%tensors_path)
                CALL SET_IF_DEFINED(check1, "Suffix", Sources(I)%tensors_tag, "")
            ELSE

            ENDIF
        ENDDO SOURCES_LOOP
        
    ENDSUBROUTINE

    SUBROUTINE RESHAPE_ANOMALY_BY_MPI(run_data, mpi)
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: IERROR
        IF (mpi%pr_grp_size<=1) RETURN
        CALL LOAD_ANOMALY(run_data, mpi, IERROR)
    ENDSUBROUTINE



    SUBROUTINE LOAD_ANOMALY(run_data, mpi, IERROR)
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(OUT) :: IERROR
        CHARACTER (len=2048) :: ERR_MSG
        TYPE (FSON_VALUE), POINTER :: pA
        IERROR=0

        CALL FSON_GET(run_data%input_data, "Anomaly", pA)
        IF (run_data%solver%PROBLEM_TYPE/=PROBLEM_1D .OR. ASSOCIATED(pA)) THEN
            IF (run_data%solver%SPHERICAL) THEN
                IF (ALLOCATED(run_data%SPH_Anomaly)) DEALLOCATE(run_data%SPH_Anomaly)
                ALLOCATE(run_data%SPH_Anomaly)
                run_data%SPH_Anomaly=LOAD_SPHERICAL_DOMAIN_SHAPE(run_data%input_data, "Anomaly",&
                    run_data%bkg%MainSphereRadius, mpi)
                CALL ADD_TO_BKG(run_data%SPH_Anomaly, run_data%work_bkg)
                CALL SET_BKG_INDEXES(run_data%work_bkg, run_data%SPH_Anomaly)
                IF (run_data%solver%PROBLEM_TYPE/=PROBLEM_1D ) THEN
                    CALL LOAD_ANOMALOUS_CONDUCTIVITY(run_data, mpi, IERROR, ERR_MSG)
                    IF (run_data%cpt%use_opt_cond .AND. IERROR==0) THEN
                        CALL SET_OPTIMAL_CONDUCTIVITY(run_data%siga, run_data%SPH_Anomaly,  mpi, run_data%work_bkg)
                    ENDIF
                ENDIF
            ELSE
                IF (ALLOCATED(run_data%CART_Anomaly)) DEALLOCATE(run_data%CART_Anomaly)
                ALLOCATE(run_data%CART_Anomaly)
                run_data%CART_Anomaly=LOAD_CARTESIAN_DOMAIN_SHAPE(run_data%input_data, "Anomaly", mpi)
                IF (run_data%solver%PROBLEM_TYPE/=PROBLEM_1D ) THEN
                    CALL LOAD_ANOMALOUS_CONDUCTIVITY(run_data, mpi, IERROR, ERR_MSG)
                ELSE
                    CALL LOGGER('Anomalous domain will be used to determine recievers')
                ENDIF
            ENDIF

            IF (IERROR/=0) THEN
                CALL LOGGER_ERROR("Error during loading anomalous conductivity:")
                CALL LOGGER_ERROR(TRIM(ERR_MSG))
            ENDIF
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE SET_IF_DEFINED_STR(input_data, key, res, def_value)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER(len=*), INTENT(IN) :: key
        CHARACTER(len=:), ALLOCATABLE, INTENT(INOUT) :: res
        CHARACTER(len=*), INTENT(IN) :: def_value
        TYPE(FSON_VALUE), POINTER :: check

        IF (ALLOCATED(res)) DEALLOCATE(res)
        CALL FSON_GET(input_data, key, check)
        IF (ASSOCIATED(check)) THEN
            CALL FSON_GET(check, "", res)
        ELSE
            ALLOCATE(CHARACTER(len=LEN_TRIM(def_value))::res)
            res=def_value
        ENDIF
    ENDSUBROUTINE
    SUBROUTINE LOAD_FGMRES_CTL(run_data)
        TYPE (RUN_INPUT), TARGET, INTENT(INOUT) :: run_data
        TYPE(FSON_VALUE), POINTER :: pfgmres
        IF (run_data%solver%PROBLEM_TYPE==PROBLEM_1D) RETURN
        CALL FSON_GET(run_data%input_data, "FGMRES",pfgmres)

        IF (.NOT. ASSOCIATED(pfgmres)) THEN
            CALL LOGGER_ERROR("THE FGMRES PARAMETERS ARE NOT SET !!")
            CALL FINALIZE_GEMMIE()
            STOP 33
            RETURN
        ENDIF
        IF ( IS_ARRAY_VALUE(pfgmres, ".")) THEN
            CALL PROCESS_FGMRES_ARRAY(pfgmres, run_data%fgmres_set)
            run_data%fgmres_data=>NULL()
        ELSE
            run_data%fgmres_set=>NULL()
            ALLOCATE(run_data%fgmres_data)
            CALL PROCESS_FGMRES_SECTION(pfgmres, run_data%fgmres_data)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE PROCESS_FGMRES_SECTION(pfgmres, fgmres_data)
        TYPE(FSON_VALUE), POINTER, INTENT(IN) :: pfgmres
        TYPE(FGMRES_CTL_TYPE), INTENT(INOUT) :: fgmres_data
        TYPE(FSON_VALUE), POINTER :: precond
        INTEGER :: buf_length,maxit,maxit_precond
        REAL(Double_P)::misfit
        
        CALL GET_OR_STOP_IF_NOT_POSITIVE(pfgmres, "OuterBufferSize", &
            "Size of outer buffer for FGMRES", buf_length)
        CALL GET_OR_STOP_IF_NOT_POSITIVE(pfgmres, "InnerBufferSize",&
            "Size of inner buffer for FGMRES", maxit_precond, -1)
        CALL GET_OR_STOP_IF_NOT_POSITIVE(pfgmres, "MaxRestart", &
            "Maximal number of FGMRES restarts", maxit)
        CALL GET_OR_STOP_IF_NOT_POSITIVE(pfgmres, "Tolerance", &
            "Tolerance for FGMRES", misfit)
        fgmres_data%misfit=misfit
        fgmres_data%fgmres_maxit=maxit
        fgmres_data%fgmres_buf=buf_length
        fgmres_data%gmres_buf=maxit_precond
        CALL FSON_GET(pfgmres, "Preconditioners", precond)
        IF ( ASSOCIATED(precond)) THEN
            CALL FSON_GET(precond, "Type", fgmres_data%PRECOND_TYPE)
            IF (fgmres_data%PRECOND_TYPE==PRECOND_UBLOCK) THEN
                CALL GET_OR_STOP_IF_NOT_POSITIVE(precond, "Nz",&
                    "Vertical size of 'Upper part' preconditioner", fgmres_data%Nz)
                CALL GET_OR_STOP_IF_NOT_POSITIVE(precond, "InnerBufferSize",&
                    "Size of inner buffer for FGMRES", fgmres_data%M)
                CALL GET_OR_STOP_IF_NOT_POSITIVE(precond, "MaxRestart", &
                    "Maximal number of FGMRES restarts", fgmres_data%N_max)
            ELSEIF (fgmres_data%PRECOND_TYPE==PRECOND_LOW_CONTRAST) THEN
                CALL SET_IF_DEFINED(precond, 'Max contrast', fgmres_data%max_c)
                ALLOCATE(fgmres_data%M(1))
                fgmres_data%M=maxit_precond
                CALL SET_IF_DEFINED(precond, "InnerBufferSize", fgmres_data%M)
            ENDIF
        ELSE
            fgmres_data%PRECOND_TYPE=PRECOND_NO
        ENDIF
        CALL SET_IF_DEFINED(pfgmres, 'Min Frequency', fgmres_data%Freq_min)
        CALL SET_IF_DEFINED(pfgmres, 'Max Frequency', fgmres_data%Freq_max)
    ENDSUBROUTINE
    
    SUBROUTINE PROCESS_FGMRES_ARRAY(pfgmres, fgmres_data)
        TYPE(FSON_VALUE), POINTER, INTENT(IN) :: pfgmres
        TYPE(FGMRES_CTL_TYPE), POINTER, INTENT(INOUT) :: fgmres_data(:)
        TYPE(FSON_VALUE), POINTER :: p_sec
        INTEGER :: N, I
        N=FSON_VALUE_COUNT(pfgmres)
        ALLOCATE(fgmres_data(N))
        DO I=1, N
            p_sec=>FSON_VALUE_GET(pfgmres, I)
            CALL PROCESS_FGMRES_SECTION(p_sec, fgmres_data(I))
        ENDDO
    ENDSUBROUTINE

    FUNCTION LOAD_Receivers(input_data, RE, mpi) RESULT(recvs)
        TYPE (FSON_VALUE), POINTER,INTENT(IN) :: input_data
        REAL(DP), INTENT(IN) :: RE
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi

        TYPE (SPH_Receivers_TYPE) :: recvs

        REAL(DP) :: Sphere_Radius, dR
        TYPE(FSON_VALUE), POINTER :: tmp
        TYPE(FSON_VALUE), POINTER :: pAnomaly
        TYPE(FSON_VALUE), POINTER :: pType
        TYPE(SPH_DOMAIN_SHAPE_TYPE)::Anomaly
        CHARACTER(len=:), ALLOCATABLE :: problem_type
        LOGICAL :: theta_unknown
        
        Sphere_Radius=RE

        CALL SET_OR_STOP_IF_NOT_POSITIVE(input_data, "Receivers.Radius of Receivers Domain",&
            "External radius of Receivers Domain", Sphere_Radius)
        CALL STOP_IF_LARGE_RADIUS("The external radius of Receivers Domain", &
            Sphere_Radius, RE)
        dR=RE-Sphere_Radius
        IF (ABS(dR) <=EPSILON(RE)*10) dR=R_ZERO

        CALL GET_OR_STOP_IF_NOT_POSITIVE(input_data, "Receivers.Depths", &
            "Reciever depth", recvs%depths, -dR)
       

        ALLOCATE(recvs%r(SIZE(recvs%depths)))

        recvs%r=Sphere_Radius-recvs%depths
        CALL FSON_GET(input_data, "Anomaly", pAnomaly)
        CALL FSON_GET(input_data, "Problem type", pType)

        IF (ASSOCIATED(pType)) & 
            CALL FSON_GET(input_data, "Problem type", problem_type)

        CALL FSON_GET(input_data, "Receivers.Phis", tmp)

        CALL SET_IF_DEFINED(input_data, "Receivers.Site wise", &
            recvs%site_wise)
        IF (mpi%comm_size>1) recvs%site_wise=.FALSE.
        IF( ASSOCIATED(pType)) THEN
            IF (problem_type==PROBLEM_SPHERICAL_1D) THEN
                IF (ASSOCIATED(tmp)) THEN
                    CALL FSON_GET(input_data, "Receivers.Phis", recvs%phis)
                    recvs%phis=DEG2RAD(recvs%phis)
                    NULLIFY(tmp)
                ENDIF

                IF (ASSOCIATED(pAnomaly)) NULLIFY(pAnomaly)

            ELSEIF (ASSOCIATED(pAnomaly)) THEN
                Anomaly=LOAD_SPHERICAL_DOMAIN_SHAPE(input_data, "Anomaly", RE, mpi)
                recvs%site_wise=.FALSE.
            ELSE
                recvs%site_wise=.FALSE.
            ENDIF
        ELSE
            IF (ASSOCIATED(pAnomaly)) THEN
                Anomaly=LOAD_SPHERICAL_DOMAIN_SHAPE(input_data, "Anomaly", RE, mpi)
            ENDIF
            IF (ASSOCIATED(tmp)) THEN
                CALL LOGGER_WRN("Values from Receivers.Phis are ignored for 3D problem!")
                CALL LOGGER_WRN("Phi coordinates of Receivers are set to the anomaly cells centres")
            ENDIF
            recvs%site_wise=.FALSE.
        ENDIF


        CALL FSON_GET(input_data, "Receivers.Thetas", tmp)
        theta_unknown=.FALSE.
        IF (ASSOCIATED(tmp)) THEN
            CALL GET_OR_STOP_IF_NOT_POSITIVE(input_data, "Receivers.Thetas",&
                "Theta coordinate of reciever", recvs%thetas)
            recvs%thetas=DEG2RAD(recvs%thetas)
        ELSEIF (ASSOCIATED(pAnomaly)) THEN
            ALLOCATE(recvs%thetas(Anomaly%Ntheta))
            recvs%thetas=GET_INTERVALS_CENTRES(Anomaly%thetas)
        ELSEIF (ASSOCIATED(pType)) THEN
            IF (problem_type==PROBLEM_SPHERICAL_1D) THEN
                CALL LOGGER_WRN("GEMMIE have to try to determine the Receivers positions by source domains later")
                CALL LOGGER_WRN("This may be correct, but are you sure in your setup?")
                recvs%thetas_by_source=.TRUE.
            ELSE
                theta_unknown=.TRUE.
            ENDIF
        ELSE
            theta_unknown=.TRUE.
        ENDIF

        IF (theta_unknown) THEN
            CALL LOGGER_ERROR("GEMMIE can not determine the positions of Receivers!")
            CALL LOGGER_ERROR("They are not set in Receivers section")
            CALL LOGGER_ERROR("There are no Anomaly section to use centers of cells")
            CALL LOGGER_ERROR("The problem type is not quasi 1D to use only source domain")
            CALL FINALIZE_GEMMIE()
            STOP 23
        ENDIF
        IF (recvs%site_wise) THEN
            CALL LOGGER('Fields will be computed sitewise !!!')
        ENDIF

    ENDFUNCTION

    FUNCTION LOAD_Receivers_CART(input_data) RESULT(recvs)
        TYPE (FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (CART_Receivers_TYPE) :: recvs
        TYPE (FSON_VALUE), POINTER :: pA, item
        INTEGER :: N, I

        CALL FSON_GET(input_data, "Receivers", pA)
        IF (.NOT. ASSOCIATED(pA)) THEN
            ALLOCATE(recvs%xshifts(1), recvs%yshifts(1), recvs%depths(1))
            recvs%depths=R_ZERO
            recvs%xshifts=R_ZERO
            recvs%yshifts=R_ZERO
            RETURN
        ENDIF

        CALL GET_OR_STOP_IF_NOT_POSITIVE(input_data, "Receivers.Depths", &
            "Reciever depth", recvs%depths, R_ZERO)

        CALL FSON_GET(input_data, "Receivers.Areas", pA)
        IF (ASSOCIATED(pA)) THEN
            N=FSON_VALUE_COUNT(pA)
            ALLOCATE(recvs%xshifts(N), recvs%yshifts(N))
            DO I=1, N
                item => FSON_VALUE_GET(pA, I)
                CALL FSON_GET(item, "X shift",recvs%xshifts(I) )
                CALL FSON_GET(item, "Y shift",recvs%yshifts(I) )
            ENDDO
        ELSE
            ALLOCATE(recvs%xshifts(1), recvs%yshifts(1))
            recvs%xshifts=R_ZERO
            recvs%yshifts=R_ZERO
        ENDIF

        CALL SET_IF_DEFINED(input_data, "Receivers.X boundaries", recvs%x_bnd)
        CALL SET_IF_DEFINED(input_data, "Receivers.Y boundaries", recvs%x_bnd)
    ENDFUNCTION

    FUNCTION GET_INTERVALS_CENTRES(A) RESULT(RES)
        REAL(DP), INTENT(IN) :: A(0:)
        REAL(DP)             :: RES(1:SIZE(A)-1)
        RES=(A(0:SIZE(A)-2)+A(1:SIZE(A)-1))/R_TWO
    ENDFUNCTION

    FUNCTION IS_IMPLEMENTED(problem) RESULT(RES)
        CHARACTER(len=*),INTENT(IN)::problem
        LOGICAL::RES
        INTEGER::I
        RES=.TRUE.
        DO I=1, NOT_IMPLEMENTED-1
            IF (TRIM(problem)==TRIM(PROBLEM_NAMES(I))) RETURN
        ENDDO
        RES=.FALSE.
    ENDFUNCTION

    FUNCTION READ_COMPUTATIONAL_PARAMS(input_data) RESULT(cpt)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (COMPUTATIONAL_PARAMETERS_TYPE) :: cpt
        TYPE(FSON_VALUE), POINTER :: cpt_ptr
        
        REAL(DP) :: T1, T2, HL
        CALL FSON_GET(input_data, "Computational Parameters", cpt_ptr)
        IF (.NOT. ASSOCIATED(cpt_ptr)) THEN
            CALL LOGGER("You didn't specify section Computational Parameters at all")
            CALL LOGGER("This is OK. The default values will be used")
            RETURN
        ENDIF

        CALL SET_OR_STOP_IF_NOT_POSITIVE(cpt_ptr, "N", "Number of terms for IE", cpt%Nterms_IE)

        CALL SET_OR_STOP_IF_NOT_POSITIVE(cpt_ptr, "N_RC", "Number of terms for RC",cpt%Nterms_RC)

        CALL SET_OR_STOP_IF_NOT_POSITIVE(cpt_ptr, "Ngauss_IE_phi", &
            "Order of Gauss quadratures along phi for IE",  cpt%Ng_IE_phi)

        CALL SET_OR_STOP_IF_NOT_POSITIVE(cpt_ptr,"Ngauss_IE_theta",&
            "Order of Gauss quadratures along theta for IE", cpt%Ng_IE_theta)

        CALL SET_OR_STOP_IF_NOT_POSITIVE(cpt_ptr,"Ngauss_RC_phi",&
            "Order of Gauss quadratures along phi for RC",cpt%Ng_RC_phi)

        CALL SET_OR_STOP_IF_NOT_POSITIVE(cpt_ptr,"Ngauss_RC_theta",&
            "Order of Gauss quadratures along phi for RC",cpt%Ng_RC_theta)

        CALL SET_OR_STOP_IF_NOT_POSITIVE(cpt_ptr, "Step pow", &
            "Step power parameter for intervals",cpt%STEP_POW)

        CALL SET_OR_STOP_IF_NOT_POSITIVE(cpt_ptr, "Q accuracy",&
           "Q accuracy parameter for adaptive quadratures", cpt%Q_THRESHOLD)

        CALL SET_IF_DEFINED(cpt_ptr, "Use optimal conductivity", cpt%use_opt_cond)
        CALL SET_IF_DEFINED(cpt_ptr, "Use only lateral components", cpt%use_only_lat)

        T1=SMALL_SN_THRESHOLD_SINGULARITY_DEFAULT
        T2=SMALL_SN_THRESHOLD_SMOOTH_DEFAULT

        CALL SET_OR_STOP_IF_NOT_POSITIVE(cpt_ptr, "T1","Threshold for switching from radial integration methods for IE", T1)
        CALL SET_OR_STOP_IF_NOT_POSITIVE(cpt_ptr, "T2","Threshold for switching from radial integration methods for RC", T2)

        CALL SET_SN_THRESHOLD(T1, T2)
        HL=HIGH_LATTITUDES_THRESHOLD_DEFAULT

        CALL SET_OR_STOP_IF_NOT_POSITIVE(cpt_ptr, "High lattitudes", "Threshold for high lattitidues correction", HL)
        CALL SET_HIGH_LATTITUDES(HL)


        CALL SET_IF_DEFINED(cpt_ptr, "Only scalars", cpt%only_scalars)
    ENDFUNCTION

    SUBROUTINE SET_IF_DEFINED_NOT_STR(input_data, key, val)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER(len=*), INTENT(IN) :: key
        CLASS(*), INTENT(INOUT) :: val
        TYPE(FSON_VALUE), POINTER :: check
        
        CALL FSON_GET(input_data, key, check)
        IF (ASSOCIATED(check)) THEN
            SELECTTYPE (val) 
                TYPE IS (LOGICAL)
                    CALL FSON_GET(input_data, key, val)
                TYPE IS (REAL(DP))
                    CALL FSON_GET(input_data, key, val)
                TYPE IS (INTEGER)
                    CALL FSON_GET(input_data, key, val)
            ENDSELECT
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_IF_DEFINED_REAL_ARRAY(input_data, key, val)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER(len=*), INTENT(IN) :: key
        REAL(DP), INTENT(INOUT) :: val(:)
        TYPE(FSON_VALUE), POINTER :: check
        REAL(DP), ALLOCATABLE :: tmp(:)
        REAL(DP) :: tmp2
        
        CALL FSON_GET(input_data, key, check)
        IF (ASSOCIATED(check)) THEN
            IF (IS_ARRAY_VALUE(input_data, key)) THEN
                CALL FSON_GET(input_data, key, tmp)
                IF (SIZE(tmp)==SIZE(val)) THEN
                    val=tmp
                ELSE
                    CALL PRINTF_ERR("The length of "//key//" is incorrect: ", SIZE(tmp))
                    CALL PRINTF_ERR("Correct length: ", SIZE(val))
                    CALL FINALIZE_GEMMIE()
                    STOP 19
                ENDIF
            ELSE
                CALL FSON_GET(input_data, key, tmp2)
                val=tmp2
            ENDIF
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE SET_IF_DEFINED_INT_ARRAY(input_data, key, val)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER(len=*), INTENT(IN) :: key
        INTEGER, INTENT(INOUT) :: val(:)
        TYPE(FSON_VALUE), POINTER :: check
        INTEGER, ALLOCATABLE :: tmp(:)
        INTEGER :: tmp2
        
        CALL FSON_GET(input_data, key, check)
        IF (ASSOCIATED(check)) THEN
            IF (IS_ARRAY_VALUE(input_data, key)) THEN
                CALL FSON_GET(input_data, key, tmp)
                IF (SIZE(tmp)==SIZE(val)) THEN
                    val=tmp
                ELSE
                    CALL PRINTF_ERR("The length of "//key//" is incorrect: ", SIZE(tmp))
                    CALL PRINTF_ERR("Correct length: ", SIZE(val))
                    CALL FINALIZE_GEMMIE()
                    STOP 19
                ENDIF
            ELSE
                CALL FSON_GET(input_data, key, tmp2)
                val=tmp2
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_IF_DEFINED_LOGICAL_ARRAY(input_data, key, val)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER(len=*), INTENT(IN) :: key
        LOGICAL, INTENT(INOUT) :: val(:)
        TYPE(FSON_VALUE), POINTER :: check
        LOGICAL, ALLOCATABLE :: tmp(:)
        LOGICAL :: tmp2
        
        CALL FSON_GET(input_data, key, check)
        IF (ASSOCIATED(check)) THEN
            IF (IS_ARRAY_VALUE(input_data, key)) THEN
                CALL FSON_GET(input_data, key, tmp)
                IF (SIZE(tmp)==SIZE(val)) THEN
                    val=tmp
                ELSE
                    CALL PRINTF_ERR("The length of "//key//" is incorrect: ", SIZE(tmp))
                    CALL PRINTF_ERR("Correct length: ", SIZE(val))
                    CALL FINALIZE_GEMMIE()
                    STOP 19
                ENDIF
            ELSE
                CALL FSON_GET(input_data, key, tmp2)
                val=tmp2
            ENDIF
        ENDIF
    ENDSUBROUTINE
   
    SUBROUTINE LOAD_ANOMALOUS_CONDUCTIVITY(run_data, mpi, IERROR, ERR_MSG)
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(OUT) :: IERROR
        CHARACTER(len=*), INTENT(OUT) :: ERR_MSG

        CHARACTER(len=:), ALLOCATABLE::anomaly_sig
        REAL(DP) :: uniform_sig
        TYPE(FSON_VALUE), POINTER  :: p_a

        IERROR=0

        IF (ALLOCATED(run_data%siga)) DEALLOCATE(run_data%siga)

        IF (run_data%solver%SPHERICAL) THEN
            ASSOCIATE(anomaly=>run_data%SPH_Anomaly)
                ALLOCATE(run_data%siga(anomaly%Nr,anomaly%Ntheta, anomaly%Nphi_loc(1):anomaly%Nphi_loc(2)))
            END ASSOCIATE
        ELSE
            ASSOCIATE(anomaly=>run_data%CART_Anomaly)
                ALLOCATE(run_data%siga(anomaly%Nz,anomaly%Nx, anomaly%Ny_loc(1):anomaly%Ny_loc(2)))
            END ASSOCIATE
        ENDIF

        IF (ALLOCATED(run_data%inv_input)) RETURN

        ASSOCIATE(siga=>run_data%siga, input_data=>run_data%input_data)
            IF ( IS_REAL_VALUE(input_data, "Anomaly.Conductivity")) THEN
                CALL FSON_GET(input_data, "Anomaly.Conductivity",uniform_sig)
                CALL PRINTF_LOG("Uniform anomaly with conductivity: ", uniform_sig)
                siga=uniform_sig
                CALL LOAD_ANOMALOUS_PERMITTIVITY(run_data, mpi, IERROR, ERR_MSG)
                RETURN
            ENDIF
            IF ( IS_STRUCTURE(input_data, "Anomaly.Conductivity")) THEN
                CALL FSON_GET(input_data, "Anomaly.Conductivity", p_a)
                CALL SET_SIGA_AS_BKG(run_data%cart_anomaly, &
                    run_data%work_bkg, siga)
                CALL LOAD_AND_PROJECT_CONDUCTIVITY(run_data%cart_anomaly, p_a, mpi, siga)

                RETURN
            ENDIF
            
            CALL FSON_GET(input_data, "Anomaly.Conductivity",anomaly_sig)
            CALL LOGGER('Loading sigma from '//trim(anomaly_sig))
            IF (run_data%solver%IO_format==GEMMIE_BIN_FORMAT) THEN
                CALL LOAD_ARRAY(trim(anomaly_sig), mpi, siga, IERROR, ERR_MSG)
            ELSEIF (run_data%solver%IO_format==HDF5_FORMAT) THEN
                CALL LOAD_CONDUCTIVITY(trim(anomaly_sig), siga, mpi)
            ELSE
                CALL LOGGER_ERROR("NOT IMPLEMENTED")
                CALL FINALIZE_LOGGER()
                CALL FINALIZE_GEMMIE()
                STOP 3
            ENDIF
            IF (run_data%solver%SPHERICAL .AND. IERROR==0) THEN
                CALL REVERSE_FIRST_DIM_INPLACE(siga)
            ENDIF
        END ASSOCIATE
        CALL LOAD_ANOMALOUS_PERMITTIVITY(run_data, mpi, IERROR, ERR_MSG)
    ENDSUBROUTINE

    SUBROUTINE LOAD_ANOMALOUS_PERMITTIVITY(run_data, mpi, IERROR, ERR_MSG)
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(OUT) :: IERROR
        CHARACTER(len=*), INTENT(OUT) :: ERR_MSG

        CHARACTER(len=:), ALLOCATABLE::anomaly_eps
        REAL(DP) :: uniform_eps
        TYPE(FSON_VALUE), POINTER  :: p_a

        IERROR=0

        IF (ALLOCATED(run_data%eps)) DEALLOCATE(run_data%eps)

        IF (run_data%solver%SPHERICAL) THEN
            ASSOCIATE(anomaly=>run_data%SPH_Anomaly)
                ALLOCATE(run_data%eps(anomaly%Nr,anomaly%Ntheta, anomaly%Nphi_loc(1):anomaly%Nphi_loc(2)))
            END ASSOCIATE
        ELSE
            ASSOCIATE(anomaly=>run_data%CART_Anomaly)
                ALLOCATE(run_data%eps(anomaly%Nz,anomaly%Nx, anomaly%Ny_loc(1):anomaly%Ny_loc(2)))
            END ASSOCIATE
        ENDIF

        run_data%eps=R_ONE
        IF (ALLOCATED(run_data%inv_input)) RETURN
        ASSOCIATE(eps=>run_data%eps, input_data=>run_data%input_data)
            CALL FSON_GET(input_data, "Anomaly.Permittivity", p_a)
            IF (.NOT. ASSOCIATED(p_a)) RETURN

            IF ( IS_REAL_VALUE(input_data, "Anomaly.Permittivity")) THEN
                CALL FSON_GET(input_data, "Anomaly.Permittivity",uniform_eps)
                CALL PRINTF_LOG("Uniform anomaly with conductivity: ", uniform_eps)
                eps=uniform_eps
                RETURN
            ENDIF
            
            CALL FSON_GET(input_data, "Anomaly.Permittivity",anomaly_eps)
            CALL LOGGER('Loading permittivity from '//trim(anomaly_eps))
            IF (run_data%solver%IO_format==GEMMIE_BIN_FORMAT) THEN
                CALL LOAD_ARRAY(trim(anomaly_eps), mpi, eps, IERROR, ERR_MSG)
            ELSEIF (run_data%solver%IO_format==HDF5_FORMAT) THEN
                CALL LOAD_CONDUCTIVITY(trim(anomaly_eps), eps, mpi, "Permittivity")
            ELSE
                CALL LOGGER_ERROR("NOT IMPLEMENTED")
                CALL FINALIZE_LOGGER()
                CALL FINALIZE_GEMMIE()
                STOP 3
            ENDIF
            IF (run_data%solver%SPHERICAL .AND. IERROR==0) THEN
                CALL REVERSE_FIRST_DIM_INPLACE(eps)
            ENDIF
        END ASSOCIATE

    ENDSUBROUTINE


    SUBROUTINE LOAD_AND_PROJECT_CONDUCTIVITY(cart_anomaly, cond_data, mpi, siga)
        USE PROJECTIONS_MODULE
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: cart_anomaly
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: cond_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(INOUT) :: siga(:,:,:)
        TYPE(MPI_STATE_TYPE) :: mpi0
        TYPE(PROJ_DATA_TYPE) :: pr_data
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: sph_anomaly
        CHARACTER(len=:), ALLOCATABLE :: sph_sig_path
        CHARACTER(len=:), ALLOCATABLE :: sph_problem
        REAL(DP), ALLOCATABLE :: sph_siga(:,:,:)
        REAL(DP), ALLOCATABLE :: cart_siga(:,:,:)
        TYPE(PROJ_SUB) :: PROJ
        TYPE(FSON_VALUE), POINTER :: sph_input

        IF (mpi%master) THEN
            CALL LOAD_PROJ_DATA(cond_data, pr_data)
            CALL READ_PROJECTION_DATA(pr_data, PROJ)

            IF ( IS_STRUCTURE(cond_data, "Anomaly")) THEN
                sph_input=>cond_data
            ELSE
                CALL FSON_GET(cond_data, "Anomaly", sph_problem)
                CALL PARSE_JSON(sph_problem, mpi0, sph_input)
            ENDIF

            sph_anomaly=LOAD_SPHERICAL_DOMAIN_SHAPE(cond_data, "Anomaly", pr_data%params(1), mpi0)
            CALL FSON_GET(cond_data, "Anomaly.Conductivity", sph_sig_path)
            CALL LOGGER('Loading sigma from '//trim(sph_sig_path))
            ALLOCATE(sph_siga(sph_anomaly%Nr, sph_anomaly%Ntheta, sph_anomaly%Nphi))
            CALL LOAD_CONDUCTIVITY(trim(sph_sig_path), sph_siga, mpi0)

            ALLOCATE(cart_siga(cart_anomaly%Nz, cart_anomaly%Nx, cart_anomaly%Ny))
            CALL LOGGER("Preparations complete")
            CALL PROJECT_CONDUCTIVITY_SPH_TO_CART(sph_anomaly, cart_anomaly, sph_siga, PROJ, cart_siga)
        ELSE
            ALLOCATE(cart_siga(cart_anomaly%Nz, cart_anomaly%Nx, 0))
        ENDIF

        CALL REBALANCE_ARRAY_SUBSECTION(cart_siga, [-1, -1], mpi, siga)
        IF (ALLOCATED(sph_problem)) CALL FSON_DESTROY(sph_input)
    ENDSUBROUTINE

    SUBROUTINE SET_SIGA_AS_BKG(cart_anomaly, bkg, siga)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: cart_anomaly
        TYPE (BACKGROUND_TYPE ), INTENT(IN) :: bkg
        REAL(DP), INTENT(INOUT) :: siga(:,:,:)
        INTEGER :: Iz, Ibkg, Jbkg
        REAL(DP) :: z0

        Ibkg=1
        Jbkg=1
        DO Iz=1, cart_anomaly%Nz
            z0=SUM(cart_anomaly%z(Iz-1:Iz))/R_TWO
            IF (z0<bkg%r(Ibkg)) THEN
                siga(Iz,:,:)=bkg%sigma(Ibkg-1)
            ELSEIF(z0>bkg%r(bkg%Nl-1)) THEN
                siga(Iz,:,:)=bkg%sigma(bkg%Nl-1)
            ELSE
                DO WHILE (z0>bkg%r(Ibkg))
                    Ibkg=Ibkg+1
                ENDDO
                siga(Iz,:,:)=bkg%sigma(Ibkg-1)
            ENDIF
        ENDDO
        
    ENDSUBROUTINE



    SUBROUTINE LOAD_SOURCES_DATA_VALUES(SPH, RE, Sources, mpi,  ierror)
        LOGICAL, INTENT(IN) :: SPH
        REAL(DP), INTENT(IN) :: RE
        TYPE (SOURCE_DATA_TYPE), INTENT(INOUT) :: Sources(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(OUT) :: ierror
        INTEGER :: I
        ierror=0
        SOURCES_LOOP: DO I=1, SIZE(Sources)
            SELECTCASE (Sources(I)%src_type)
                CASE(SHS_SOURCE) 
                    CALL LOAD_SHS_BASED_SRC(Sources(I), mpi)
                CASE (RHS_SOURCE, INSIDE_ANOMALY_SOURCE, MT_PX_SOURCE, MT_PY_SOURCE)
                CASE (SECS_SOURCE)
                CASE (TIPPERS_SOURCE)
                    ALLOCATE(Sources(I)%Currents_Data%SPH_Source_Domain)
                    Sources(I)%Currents_Data%SPH_Source_Domain=DOMAIN_SHAPE_FOR_TIPPERS(RE)
                CASE (OUTSIDE_ANOMALY_SOURCE)
                    IF (SPH) THEN
                        CALL LOAD_SOURCE_DOMAIN_DATA_SPH(Sources(I), mpi, RE)
                    ELSE
                        CALL LOAD_SOURCE_DOMAIN_DATA_CART(Sources(I), mpi)
                    ENDIF
                CASE DEFAULT
                    CALL PRINTF_LOG("Unsupported source type for source ", I)
                    ierror=I
                    EXIT SOURCES_LOOP
            ENDSELECT 
        ENDDO SOURCES_LOOP
    ENDSUBROUTINE


    SUBROUTINE LOAD_SHS_BASED_SRC(Source, mpi)
        TYPE (SOURCE_DATA_TYPE), INTENT(INOUT) :: Source
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: U
        INTEGER :: N, M
        INTEGER :: I, Nlines
        REAL(DP) :: x, y
        INTEGER :: ERR
        CHARACTER(len=2048)::ERR_MSG
        N=-1
        IF (mpi%master) THEN

            U=OPEN_FOR_READ(Source%Source_Data_fn)
            READ (UNIT=U, FMT=*) !Skip header
            Nlines=0
            DO
                READ(UNIT=U, FMT=*, IOSTAT=ERR, IOMSG=ERR_MSG) M
                IF (ERR == IOSTAT_END) EXIT
                IF (ERR /= 0 ) CALL ERROR_STOP("In file "//trim(Source%Source_Data_fn)//NEW_LINE('F')&
                    &//trim(ERR_MSG))
                N=MAX(N, M)
                Nlines=Nlines+1
            ENDDO
            IF (N<0) CALL ERROR_STOP("There are no SHS coefficients in file "//trim(Source%Source_Data_fn))

            ALLOCATE(Source%shs_coeffs(-N:N, N))
            Source%shs_coeffs=C_ZERO
            REWIND( UNIT=U, IOSTAT=ERR, IOMSG=ERR_MSG) 
            READ (UNIT=U, FMT=*) !Skip header
            DO I=1, Nlines
                READ(UNIT=U, FMT=*, IOSTAT=ERR, IOMSG=ERR_MSG) N, M, x, y
                IF (ERR /= 0 ) CALL ERROR_STOP("In file "//trim(Source%Source_Data_fn)&
                    //NEW_LINE('F')//trim(ERR_MSG))
                Source%shs_coeffs(M, N)= CMPLX(x,y, DP)*nT_to_Am
            ENDDO

            CLOSE(U)
            IF (mpi%comm_size/=1)   CALL BROADCAST(N, mpi)
        ELSE
            IF (mpi%comm_size/=1) CALL BROADCAST(N, mpi)
            ALLOCATE(Source%shs_coeffs(-N:N, N))
        ENDIF
        IF (mpi%comm_size/=1) CALL BROADCAST(Source%shs_coeffs, mpi)
    ENDSUBROUTINE


    SUBROUTINE LOAD_SOURCE_DOMAIN_DATA_SPH( Source, mpi, RE)
        TYPE (SOURCE_DATA_TYPE), INTENT(INOUT) :: Source
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(IN) :: RE
        TYPE(FSON_VALUE), POINTER :: source_data
        
        CALL PARSE_JSON(Source%Currents_Data%fname, mpi, source_data)

        IF (ALLOCATED(Source%Currents_Data%SPH_Source_Domain)) &
            DEALLOCATE(Source%Currents_Data%SPH_Source_Domain)

        IF (ALLOCATED(Source%Currents_Data%CART_Source_Domain)) &
            DEALLOCATE(Source%Currents_Data%CART_Source_Domain)

        ALLOCATE(Source%Currents_Data%SPH_Source_Domain)
        Source%Currents_Data%SPH_Source_Domain=&
            LOAD_SPHERICAL_DOMAIN_SHAPE(source_data, "Source Domain", RE, mpi)
        IF (ALLOCATED(Source%Currents_Data%J_ext_sph)) DEALLOCATE(Source%Currents_Data%J_ext_sph)
        CALL FSON_DESTROY(source_data)
    ENDSUBROUTINE

    SUBROUTINE LOAD_SOURCE_DOMAIN_DATA_CART( Source, mpi)
        TYPE (SOURCE_DATA_TYPE), INTENT(INOUT) :: Source
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FSON_VALUE), POINTER :: source_data

        CALL PARSE_JSON(Source%Currents_Data%fname, mpi, source_data)

        IF (ALLOCATED(Source%Currents_Data%SPH_Source_Domain)) &
            DEALLOCATE(Source%Currents_Data%SPH_Source_Domain)
        IF (ALLOCATED(Source%Currents_Data%CART_Source_Domain)) &
            DEALLOCATE(Source%Currents_Data%CART_Source_Domain)

        ALLOCATE(Source%Currents_Data%Cart_Source_Domain)
        Source%Currents_Data%CART_Source_Domain=&
            LOAD_CARTESIAN_DOMAIN_SHAPE(source_data, "Source Domain", mpi)

        IF (ALLOCATED(Source%Currents_Data%J_ext_cart))&
            DEALLOCATE(Source%Currents_Data%J_ext_cart)
        CALL FSON_DESTROY(source_data)
    ENDSUBROUTINE

    SUBROUTINE LOAD_PROJ_DATA(input_data, proj)
        TYPE(FSON_VALUE), POINTER, INTENT(IN) :: input_data
        TYPE(PROJ_DATA_TYPE), INTENT(OUT) :: proj
        TYPE(FSON_VALUE), POINTER :: proj_ptr
        REAL(DP), PARAMETER :: Phi_th=-180.0_DP

        CALL FSON_GET(input_data, "Projection", proj_ptr)
        IF (ASSOCIATED(proj_ptr)) THEN
            CALL FSON_GET(proj_ptr, "Type", proj%name)
            IF (proj%name=="lcc" ) THEN
                ALLOCATE(proj%params(5))
                CALL GET_OR_STOP_IF_NOT_POSITIVE(proj_ptr, "Radius",&
                    "Radius",  proj%params(1))
                CALL GET_OR_STOP_IF_NOT_POSITIVE(proj_ptr, "Theta1",&
                    "Theta 1",  proj%params(2))
                CALL GET_OR_STOP_IF_NOT_POSITIVE(proj_ptr, "Theta2",&
                    "Theta 2",  proj%params(3))
                CALL GET_OR_STOP_IF_NOT_POSITIVE(proj_ptr, "Theta0",&
                    "Theta 0",  proj%params(4))
                CALL GET_OR_STOP_IF_NOT_POSITIVE(proj_ptr, "Phi0",&
                    "Phi 0",  proj%params(5), Phi_th)
                proj%params(2:5)=DEG2RAD(proj%params(2:5))
            ELSEIF (proj%name=="tm" ) THEN 
                ALLOCATE(proj%params(4)) 
                CALL GET_OR_STOP_IF_NOT_POSITIVE(proj_ptr, "Radius",&
                    "Radius",  proj%params(1))
                CALL GET_OR_STOP_IF_NOT_POSITIVE(proj_ptr, "Theta0",&
                    "Theta 0",  proj%params(2))
                CALL GET_OR_STOP_IF_NOT_POSITIVE(proj_ptr, "Phi0",&
                    "Phi 0",  proj%params(3), Phi_th)
                proj%params(2:3)=DEG2RAD(proj%params(2:3))
                CALL GET_OR_STOP_IF_NOT_POSITIVE(proj_ptr, "k0",&
                    "k0",  proj%params(4))
            ELSE
                !TO AVOID DEPENDENCE OF USE_PROJ8
                !          CALL LOGGER(" Only Lambert Conform Conic and &
                !& Transverse Mercator projections are supported right now")
                !          CALL FINALIZE_GEMMIE()
                !         STOP
            ENDIF
        ENDIF
    ENDSUBROUTINE



    SUBROUTINE ADD_INPUT_DIR(input_dir, path) 
        CHARACTER(len=*), INTENT(IN) :: input_dir
        CHARACTER(len=:), ALLOCATABLE, INTENT(INOUT) :: path
        CHARACTER(len=LEN_TRIM(input_dir)+LEN_TRIM(path)+1) ::fname
        path=ADJUSTL(path)
        IF (input_dir /= "" .AND. path(1:1) /= "/") THEN
            fname=TRIM(ADJUSTL(input_dir))//"/"//TRIM(path)
            DEALLOCATE(path)
            ALLOCATE(CHARACTER(len=LEN_TRIM(fname))::path)
            path=TRIM(fname)
        ELSE
            fname=path
        ENDIF
    ENDSUBROUTINE

    FUNCTION GET_SOURCE_FILE_NAME1(input_dir, Source) RESULT(fname)
        CHARACTER(len=*), INTENT(IN) :: input_dir
        TYPE (SOURCE_DATA_TYPE), INTENT(IN) :: Source
        CHARACTER(len=LEN_TRIM(input_dir)+LEN_TRIM(Source%Source_Data_fn)+1) ::fname
        IF (input_dir /= "" .AND. Source%Source_Data_fn(1:1) /= "/") THEN
            fname=input_dir//"/"//Source%Source_Data_fn
        ELSE
            fname=Source%Source_Data_fn
        ENDIF
    ENDFUNCTION

    FUNCTION GET_SOURCE_FILE_NAME2(input_dir, path) RESULT(fname)
        CHARACTER(len=*), INTENT(IN) :: input_dir
        CHARACTER(len=*), INTENT(IN) :: path
        CHARACTER(len=LEN_TRIM(input_dir)+LEN_TRIM(path)+1) ::fname
        IF (input_dir /= "" .AND. path(1:1) /= "/") THEN
            fname=input_dir//"/"//path
        ELSE
            fname=path
        ENDIF
    ENDFUNCTION

    SUBROUTINE STOP_IF_NOT_POSITIVE_INT(val_name, val)
        CHARACTER(len=*), INTENT(IN) :: val_name
        INTEGER, INTENT(IN) :: val
        IF (val <=0 ) THEN
            CALL LOGGER_ERROR("The "//val_name//" MUST be POSITIVE!")
            CALL PRINTF_ERR(val_name//": ", val)
            CALL FINALIZE_GEMMIE()
            STOP 19
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STOP_IF_NOT_POSITIVE_REAL(val_name, val)
        CHARACTER(len=*), INTENT(IN) :: val_name
        REAL(DP), INTENT(IN) :: val

        IF (val <=R_ZERO ) THEN
            CALL LOGGER_ERROR("The "//val_name//" MUST be POSITIVE!")
            CALL PRINTF_ERR(val_name//": ", val)
            CALL FINALIZE_GEMMIE()
            STOP 19
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STOP_IF_SMALLER_THAN_REAL(val_name, val, T)
        CHARACTER(len=*), INTENT(IN) :: val_name
        REAL(DP), INTENT(IN) :: val
        REAL(DP), INTENT(IN) :: T
        CHARACTER(len=LEN(val_name)+100) :: msg
        WRITE(msg, *) "The "//trim(val_name)//" MUST be not smaller than", T
        msg=ADJUSTL(msg)
        IF (val < T ) THEN
            CALL LOGGER_ERROR(trim(msg))
            CALL PRINTF_ERR(val_name//": ", val)
            CALL PRINTF_ERR("Threshold: ", T)
            CALL FINALIZE_GEMMIE()
            STOP 19
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STOP_IF_SMALLER_THAN_INT(val_name, val, T)
        CHARACTER(len=*), INTENT(IN) :: val_name
        INTEGER, INTENT(IN) :: val
        INTEGER,  INTENT(IN) :: T
        CHARACTER(len=LEN(val_name)+100) :: msg
        WRITE(msg, *) "The "//trim(val_name)//" MUST be not smaller than", T
        msg=ADJUSTL(msg)
        IF (val < T ) THEN
            CALL LOGGER_ERROR(trim(msg))
            CALL PRINTF_ERR(val_name//": ", val)
            CALL PRINTF_ERR("Threshold: ", T)
            CALL FINALIZE_GEMMIE()
            STOP 19
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_OR_STOP_IF_NOT_POSITIVE_INT(p_data, field_name, text_name, val, T)
        TYPE(FSON_VALUE), POINTER :: p_data
        CHARACTER(len=*), INTENT(IN) :: field_name
        CHARACTER(len=*), INTENT(IN) :: text_name
        INTEGER, INTENT(INOUT) :: val
        INTEGER, INTENT(IN), OPTIONAL :: T
        CALL FSON_GET(p_data, field_name, val)
        IF (PRESENT(T)) THEN
            CALL STOP_IF_SMALLER_THAN_INT(text_name, val, T)
        ELSE
            CALL STOP_IF_NOT_POSITIVE(text_name, val)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_OR_STOP_IF_NOT_POSITIVE_REAL(p_data, field_name, text_name, val, T)
        TYPE(FSON_VALUE), POINTER :: p_data
        CHARACTER(len=*), INTENT(IN) :: field_name
        CHARACTER(len=*), INTENT(IN) :: text_name
        REAL(DP), INTENT(INOUT) :: val
        REAL(DP), INTENT(IN), OPTIONAL :: T
        CALL FSON_GET(p_data, field_name, val)
        IF (PRESENT(T)) THEN
            CALL STOP_IF_SMALLER_THAN_REAL(text_name, val, T)
        ELSE
            CALL STOP_IF_NOT_POSITIVE(text_name, val)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_OR_STOP_IF_NOT_POSITIVE_REAL_ARRAY(p_data, field_name, text_name, val, T)
        TYPE(FSON_VALUE), POINTER :: p_data
        CHARACTER(len=*), INTENT(IN) :: field_name
        CHARACTER(len=*), INTENT(IN) :: text_name
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: val(:)
        REAL(DP), INTENT(IN), OPTIONAL :: T
        INTEGER :: I
        CALL FSON_GET(p_data, field_name, val)
        IF (PRESENT(T)) THEN
            DO I=1, SIZE(val)
                CALL STOP_IF_SMALLER_THAN_REAL(text_name, val(I), T)
            ENDDO
        ELSE
            DO I=1, SIZE(val)
                CALL STOP_IF_NOT_POSITIVE(text_name, val(I))
            ENDDO
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE GET_OR_STOP_IF_NOT_POSITIVE_INT_ARRAY(p_data, field_name, text_name, val, T)
        TYPE(FSON_VALUE), POINTER :: p_data
        CHARACTER(len=*), INTENT(IN) :: field_name
        CHARACTER(len=*), INTENT(IN) :: text_name
        INTEGER, ALLOCATABLE, INTENT(INOUT) :: val(:)
        INTEGER, INTENT(IN), OPTIONAL :: T
        INTEGER :: I
        CALL FSON_GET(p_data, field_name, val)
        IF (PRESENT(T)) THEN
            DO I=1, SIZE(val)
                CALL STOP_IF_SMALLER_THAN_INT(text_name, val(I), T)
            ENDDO
        ELSE
            DO I=1, SIZE(val)
                CALL STOP_IF_NOT_POSITIVE(text_name, val(I))
            ENDDO
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE SET_OR_STOP_IF_NOT_POSITIVE_INT(p_data, field_name, text_name, val)
        TYPE(FSON_VALUE), POINTER :: p_data
        CHARACTER(len=*), INTENT(IN) :: field_name
        CHARACTER(len=*), INTENT(IN) :: text_name
        INTEGER, INTENT(INOUT) :: val
        CALL SET_IF_DEFINED(p_data, field_name, val)
        CALL STOP_IF_NOT_POSITIVE(text_name, val)
    ENDSUBROUTINE

    SUBROUTINE SET_OR_STOP_IF_NOT_POSITIVE_REAL(p_data, field_name, text_name, val)
        TYPE(FSON_VALUE), POINTER :: p_data
        CHARACTER(len=*), INTENT(IN) :: field_name
        CHARACTER(len=*), INTENT(IN) :: text_name
        REAL(DP), INTENT(INOUT) :: val
        CALL SET_IF_DEFINED(p_data, field_name, val)
        CALL STOP_IF_NOT_POSITIVE(text_name, val)
    ENDSUBROUTINE

    SUBROUTINE STOP_IF_LARGE_RADIUS(r_name, r_val, r_m)
        CHARACTER(len=*), INTENT(IN) :: r_name
        REAL(DP), INTENT(IN) :: r_val, r_m

        IF (r_val > r_m ) THEN
            CALL LOGGER_ERROR(r_name//" MUST be not larger than Model Radius!")
            CALL PRINTF_ERR(r_name//": ", r_val)
            CALL PRINTF_ERR("Model Radius: ", r_m)
            CALL FINALIZE_GEMMIE()
            STOP 18
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CHECK_FOR_SRC_RECV_INCOMPATIBILITY(run_data, success)
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        LOGICAL, INTENT(OUT) :: success
        INTEGER :: I
        REAL(DP) :: dphi1, dphi2
        INTEGER :: Nphi1, Nphi2

        success=.TRUE.

        IF (run_data%solver%PROBLEM==PROBLEM_SPHERICAL_1D)  THEN
            DO I=1, SIZE(run_data%Sources)
                IF (run_data%Sources(I)%src_type==RHS_SOURCE) THEN
                    CALL LOGGER_ERROR("Source of type "//RHS_SOURCE_NAME//" can be used only for 3D problem")
                    success=.FALSE.
                    RETURN
                ELSEIF (run_data%Sources(I)%src_type==INSIDE_ANOMALY_SOURCE) THEN
                    CALL LOGGER_ERROR("Source of type "//INSIDE_ANOMALY_SOURCE_NAME//&
                        " can be used only for 3D problem")
                    success=.FALSE.
                    RETURN
                ELSEIF(run_data%Sources(I)%src_type/=OUTSIDE_ANOMALY_SOURCE) THEN
                    IF (.NOT. ALLOCATED(run_data%sph_recvs%phis)) THEN
                        CALL LOGGER_ERROR("GEMMIE can not determine Receivers positions along Phi by source of type "//&
                            SOURCE_TYPES(run_data%Sources(I)%src_type))
                        success=.FALSE.
                        RETURN
                    ENDIF
                    IF (run_data%sph_recvs%thetas_by_source) THEN
                        CALL LOGGER_ERROR("GEMMIE can not determine Receivers positions along Theta by source of type "//&
                            SOURCE_TYPES(run_data%Sources(I)%src_type))
                        success=.FALSE.
                        RETURN
                    ENDIF
                ELSE
                    IF ( ALLOCATED(run_data%sph_recvs%phis)) THEN
                        CALL LOGGER_WRN("Values from Receivers.Phis are ignored for the source "//&
                            SOURCE_TYPES(run_data%Sources(I)%src_type))
                        CALL LOGGER_WRN("Phi coordinates of Receivers are set to the source cells centres")
                    ENDIF
                ENDIF
            ENDDO
        ELSE

            DO I=1, SIZE(run_data%Sources)
                IF (run_data%Sources(I)%src_type==OUTSIDE_ANOMALY_SOURCE) THEN
                    IF (run_data%solver%SPHERICAL) THEN
                        dphi1=run_data%Sources(I)%Currents_Data%SPH_Source_Domain%dphi
                        dphi2=run_data%SPH_Anomaly%dphi

                        Nphi1=run_data%Sources(I)%Currents_Data%SPH_Source_Domain%Nphi
                        Nphi2=run_data%SPH_Anomaly%Nphi

                        IF (ABS(dphi1/dphi2-R_ONE) >1.0e-10_DP)THEN
                            CALL PRINTF_ERR("For source: ", I)
                            CALL PRINTF_ERR("Inconsistent discretization along phi in source and anomaly:", [dphi1, dphi2])
                            success=.FALSE.
                            RETURN
                        ENDIF

                        IF (Nphi1<Nphi2) THEN
                            CALL PRINTF_ERR("For source: ", I)
                            CALL PRINTF_ERR("The source size in phi directions MUST be not smaller than anomaly:", [Nphi1, Nphi2])
                            success=.FALSE.
                            RETURN
                        ENDIF
                    ENDIF
                ENDIF
            ENDDO
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE SET_OP_BY_FREQS(run_data)
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        INTEGER :: N, I, J
        N=SIZE(run_data%Sources)
        IF ( ALLOCATED(run_data%ANOMALY_OP_HASH)) DEALLOCATE(run_data%ANOMALY_OP_HASH)
        IF ( ALLOCATED(run_data%SRC_OP_HASH)) DEALLOCATE(run_data%SRC_OP_HASH)

        ALLOCATE(run_data%ANOMALY_OP_HASH(N))
        ALLOCATE(run_data%SRC_OP_HASH(N))
        run_data%ANOMALY_OP_HASH=[(I, I=1, N)]
        run_data%SRC_OP_HASH=[(I, I=1, N)]
        IF (.NOT. run_data%solver%ALLOW_REUSE_TENSORS) THEN
            RETURN
        ENDIF
        DO I=1, N
            DO J=1, I
                IF (EQ_REALS(run_data%Sources(J)%freq, run_data%Sources(I)%freq)) THEN
                    run_data%ANOMALY_OP_HASH(I)=J
                    EXIT 
                ENDIF
            ENDDO
        ENDDO

        DO I=1, N
            DO J=1, I
                IF (run_data%ANOMALY_OP_HASH(I)==J) THEN
                    SELECT CASE (run_data%Sources(I)%src_type)
                    CASE (OUTSIDE_ANOMALY_SOURCE)
                        IF (TRIM(run_data%Sources(J)%Currents_Data%fname)&
                            &==TRIM(run_data%Sources(I)%Currents_Data%fname)) THEN
                            run_data%SRC_OP_HASH(I)=J
                            EXIT 
                        ENDIF
                    CASE (TIPPERS_SOURCE)
                        IF (TRIM(run_data%Sources(J)%Currents_Data%fname)&
                            &==TRIM(run_data%Sources(I)%Currents_Data%fname)) THEN
                            run_data%SRC_OP_HASH(I)=J
                            EXIT 
                        ENDIF
                    CASE DEFAULT
                        run_data%SRC_OP_HASH(I)=J
                    ENDSELECT
                ENDIF
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CHECK_SRC_CONSISTENCY_FOR_NESTED_PROBLEM(run_data, run_data_nie)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_nie
        INTEGER :: Ns1, Ns2, I
        Ns1=SIZE(run_data%Sources)
        Ns2=SIZE(run_data_nie%Sources)
        IF (Ns1/=Ns2) THEN
            CALL PRINTF_ERR("Inconsistent number of sources in main and nested problems:", [Ns1, Ns2])
            CALL FINALIZE_GEMMIE()
            STOP 81
        ENDIF
        DO I=1, Ns1
            IF ( run_data%Sources(I)%src_type/=run_data_nie%Sources(I)%src_type) THEN
                CALL PRINTF_ERR("Inconsistent source types in main and nested problems for source", I)
                CALL LOGGER_ERROR("Main problem is from file: "//TRIM(run_data%input_file))
                CALL LOGGER_ERROR("Source type in main problem: "//run_data%Sources(I)%src_type_name)
                CALL LOGGER_ERROR("Nested problem is from file: "//TRIM(run_data_nie%input_file))
                CALL LOGGER_ERROR("Source type in nested problem: "//run_data_nie%Sources(I)%src_type_name)
                CALL FINALIZE_GEMMIE()
                STOP 81
            ENDIF
            IF ( .NOT. EQ_REALS(run_data%Sources(I)%freq, run_data_nie%Sources(I)%freq) ) THEN
                CALL PRINTF_ERR("Inconsistent frequencies in main and nested problems for source ", I)
                CALL LOGGER_ERROR("Main problem is from file: "//TRIM(run_data%input_file))
                CALL PRINTF_ERR("Frequency in main problem: ", run_data%Sources(I)%freq)
                CALL LOGGER_ERROR("Nested problem is from file: "//TRIM(run_data_nie%input_file))
                CALL PRINTF_ERR("Frequency in nested problem: ", run_data_nie%Sources(I)%freq)
                CALL FINALIZE_GEMMIE()
                STOP 81
            ENDIF
        ENDDO
    ENDSUBROUTINE

    FUNCTION GET_PROC_PER_SRC(input_data) RESULT(RES)
        TYPE(FSON_VALUE), POINTER :: input_data
        INTEGER :: RES
        RES=-1
        CALL SET_IF_DEFINED(input_data, "Processes per source", RES)
    ENDFUNCTION 
END MODULE
