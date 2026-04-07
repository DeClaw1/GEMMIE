!Copyright (c) 2016--2025 Mikhail Kruglyakov 
!This file is part of GEMMIE.
!
!GEMMIE is free software: you can redistribute it and/or modify
!it under the terms of the GNU General Public License as published by
!the Free Software Foundation, either version 2 of the License.
!
!GEMMIE is distributed in the hope that it will be useful,
!but WITHOUT ANY WARRANTY; without even the implied warranty of
!MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!GNU General Public License for more details.
!
!You should have received a copy of the GNU General Public License
!along with GEMMIE.  If not, see <http://www.gnu.org/licenses/>.

PROGRAM GEMMIE
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE CTL_TYPES_MODULE
    USE SOLVERS
    USE RADIAL_DATA_TYPES_MODULE
    USE LAYERED_MEDIA_MODULE
    USE CARTESIAN_OPERATORS_MODULE
    USE CHECK_MEMORY
    USE INVERSE_SOLVER_MODULE
    USE TESTING_MODULE
use ieee_exceptions
!, only: ieee_divide_by_zero, ieee_invalid, ieee_overflow, ieee_set_halting_mode
#ifdef USE_HDF5_IO
    USE HDF5_IO_UTILITIES_MODULE, ONLY: INIT_WORK_WITH_HDF5, &
        FINALIZE_WORK_WITH_HDF5
#endif

#ifdef USE_OPENMP
    USE OMP_LIB
#ifdef USE_FFTW_OPENMP
    USE FFT_Module, ONLY:INIT_FFTW
#endif
#endif

#ifdef MERGE_PGIEM2G
    USE PGIEM2G_API_MODULE
#endif
    IMPLICIT NONE


    TYPE (RUN_INPUT) :: run_data

    CHARACTER(len = 4096):: input_file
    CHARACTER(len=10) ::log_flag
    LOGICAL :: use_log=.FALSE. , success
    INTEGER(MPI_CTL_KIND):: me
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: I, N   


    PROCEDURE(LOGGER_SUBROUTINE), POINTER:: TMP_LOGGER=>NULL()

    N=COMMAND_ARGUMENT_COUNT()
    IF (N==0) THEN
        PRINT*, "NO INPUT FILES"
        STOP 2
    ELSE
        CALL GET_COMMAND_ARGUMENT(N, log_flag)
        IF (TRIM(log_flag)=="-l" .OR. TRIM(log_flag)=="-L" ) THEN
            IF (N==1) THEN
                PRINT*, "Input file MUST have another name than "//TRIM(log_flag)
                CALL FINALIZE_GEMMIE()            
                STOP 3
            ELSE
                use_log=.TRUE.
                N=N-1
            ENDIF
        ENDIF
    ENDIF

!  call ieee_set_halting_mode(ieee_all, .false.)
    CALL INITIALIZE_MPI(me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)

!call ieee_set_halting_mode(ieee_divide_by_zero, .true.)
!call ieee_set_halting_mode(ieee_invalid, .false.)
!call ieee_set_halting_mode(ieee_overflow, .true.)

    CALL GET_COMMAND_ARGUMENT(1, input_file)

#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log, me, PROG_NAME//"_"//trim(input_file))
#else 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log, fname=PROG_NAME//"_"//trim(input_file))
#endif

    CALL LOGGER("GEMMIE VERSION:"//GEMMIE_VERSION)

#if defined(__GFORTRAN__) || defined(_CRAYFTN)
    CALL PRINT_BUILD_DATA(PROG_NAME, __TIME__//" "//__DATE__, &
        &COMPILER_VERSION(), &
        COMPILER_OPTIONS(), &
        trim(__FILE__))
#endif

#ifdef USE_MPI
    CALL PRINTF_LOG("NUMBER OF MPI PROCESSES: ", mpi%comm_size)
#endif
#ifndef USE_OPENMP 
#ifdef __GFORTRAN__
    CALL OPENBLAS_SET_NUM_THREADS(1)
#endif
#endif
#ifdef USE_OPENMP
    CALL PRINTF_LOG("NUMBER OF OPENMP THREADS: ", OMP_GET_MAX_THREADS())
#ifdef USE_FFTW_OPENMP
    CALL INIT_FFTW()
#endif
#endif

#ifdef TRUNCATED_SERIES
    CALL LOGGER_ERROR("SPECIAL CASE: NO TRICS TO DEAL WITH SERIES ASYMPTOTICS ARE USED")
#endif
#ifdef NO_SINGULARITY
    CALL LOGGER_ERROR("SPECIAL CASE: NO SINGULARITY IN KERNEL")
#endif

#ifdef UNIFORM_SPACE
    CALL LOGGER_ERROR("SPECIAL CASE: UNIFORM_SPACE")
#endif


    
#ifdef USE_HDF5_IO
    CALL INIT_WORK_WITH_HDF5()
#endif


    DO I=1, N   

        CALL GET_COMMAND_ARGUMENT(I, input_file)
        CALL LOGGER( trim(input_file)//" is used as input file")


        IF (ALLOCATED(run_data%input_file)) DEALLOCATE(run_data%input_file)
        ALLOCATE(CHARACTER (len=LEN_TRIM(input_file))::run_data%input_file)
        run_data%input_file=TRIM(input_file)

        CALL PARSE_JSON(run_data%input_file, mpi, run_data%input_data)
        CALL LOAD_RUN_INPUT(run_data, mpi, success)

        IF ( .NOT. success ) THEN
            CALL LOGGER("Something wrong with input data in "//run_data%input_file)
            CALL FINALIZE_GEMMIE()
            STOP 5
        ENDIF

        IF ( .NOT. ALLOCATED(run_data%inv_input)) THEN
            IF (run_data%Solver%PROBLEM/=PROBLEM_SPHERICAL_TEST) THEN
                IF ( .NOT. run_data%solver%SPHERICAL) THEN
                    CALL INIT_PGIEM2G(.TRUE.)
                ENDIF
                CALL SOLVE_PROBLEM_FOR_ALL_SOURCES(run_data, mpi)
            ELSE
                CALL RUN_TEST(run_data, mpi)
            ENDIF
        ELSE
            CALL INIT_PGIEM2G( .NOT. run_data%inv_input%store_kernels)
            CALL SOLVE_INVERSE_PROBLEM(run_data, mpi)
        ENDIF

        CALL CLEAN_RUN_DATA(run_data)
    ENDDO
    CALL LOGGER("MAALI")   
    CALL PRINT_PEAK_MEMORY(mpi) 
#ifdef USE_HDF5_IO
    CALL FINALIZE_WORK_WITH_HDF5()
#endif
    CALL FINALIZE_GEMMIE()
ENDPROGRAM
