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

MODULE CHECK_MEMORY
    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE
    USE IO_UTILITIES
    USE ALIGNED_MEMORY_MANAGER
    IMPLICIT NONE
    PRIVATE 
    REAL,PARAMETER::KB2GB=1.0/1024/1024
    INTEGER,PARAMETER::DEFAULT_UNIT=79
    REAL(DP), PROTECTED :: MAX_MEM(2)=0
    PUBLIC :: CHECK_MEM, MAX_MEM, CHECK_MEM2
    PUBLIC :: PRINT_PEAK_MEMORY
CONTAINS

    SUBROUTINE CHECK_MEM2(msg, me,master,comm)
        CHARACTER(len=*), INTENT(IN) :: msg
        INTEGER(MPI_CTL_KIND),INTENT(IN)::me, master, comm
        TYPE(MPI_STATE_TYPE):: mpi
        mpi%me=me
        mpi%comm=comm
        mpi%master_proc=master
        mpi%master= me==master
        CALL CHECK_MEM(msg,mpi)

    ENDSUBROUTINE
    SUBROUTINE CHECK_MEM(msg,mpi)
        CHARACTER(len=*), INTENT(IN) :: msg
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER ::  DATA_LOC=0
        REAL(DP):: MAX_USAGE,TOTAL_USAGE, MIN_USAGE
        CHARACTER(LEN=2048)::message 

#ifndef NO_MEMORY_CHECKING
        DATA_LOC=OBTAIN_PHYSICAL_MEMORY()
        MAX_USAGE=DATA_LOC*KB2GB
        CALL GET_MAX(MAX_USAGE, mpi%comm)

        MIN_USAGE=DATA_LOC*KB2GB
        CALL GET_MIN(MIN_USAGE, mpi%comm)

        TOTAL_USAGE=DATA_LOC*KB2GB

        CALL GET_SUM(TOTAL_USAGE, mpi%comm)
        MAX_MEM(1)=MAX(MAX_MEM(1), TOTAL_USAGE)
        MAX_MEM(2)=MAX(MAX_MEM(2), DATA_LOC*KB2GB)
        CALL LOGGER ("**************   "//trim(msg)//"  **********")
        WRITE (message,'(A, 1ES10.2E2, A)')  "Total physical memory usage:", TOTAL_USAGE, " GB"
        CALL LOGGER(TRIM(message)) 
        WRITE (message,'(A, 1ES10.2E2, A)')  "Maximum physical memory usage at one node:", MAX_USAGE, " GB"
        CALL LOGGER(TRIM(message)) 
        WRITE (message,'(A, 1ES10.2E2, A)')  "Minimum physical memory usage at one node:", MIN_USAGE, " GB"
        CALL LOGGER(TRIM(message)) 

        CALL CHECK_ALIGNED_MEM( mpi)


        CALL LOGGER ("*****************************")

#ifdef print_mem_at_node
        PRINT*, "MEM AT NODE: ", mpi%me, DATA_LOC*KB2GB
#endif

        CALL PRINT_TOTAL_PEAK_MEMORY(mpi)
#else
        CALL LOGGER (trim(msg))
#endif
    END SUBROUTINE

    SUBROUTINE CHECK_ALIGNED_MEM( mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        REAL(DP):: mem(2)
        CHARACTER(LEN=2048)::message 

#ifndef NO_MEMORY_CHECKING

        CALL GET_ALIGNED_MEM_INFO(mem(1), mem(2))
        CALL GET_ARRAY_SUM(mem, mpi%comm)
        WRITE (message,'(A, 1ES10.2E2, A)')  "Aligned memory allocated:", mem(1), " GB"
        CALL LOGGER(TRIM(message)) 
        WRITE (message,'(A, 1ES10.2E2, A)')  "Aligned memory in use:", mem(2), " GB"
        CALL LOGGER(TRIM(message)) 

#endif
    END SUBROUTINE

    FUNCTION OBTAIN_PHYSICAL_MEMORY() RESULT(MEM)!RESULT IS IN KB!!
        INTEGER::MEM
        CHARACTER(LEN=256)::line
        CHARACTER(LEN=*),PARAMETER::stat_file='/proc/self/status'
        INTEGER::IERR
        INTEGER::FD
        FD=GET_FREE_UNIT()
        OPEN(UNIT=FD,FILE=stat_file,FORM='FORMATTED',STATUS='OLD',ACTION='READ',IOSTAT=IERR)
        IF (IERR < 0) THEN
            WRITE(*,*)'PROBLEM READING /proc/self/status !!!'
        ENDIF
        DO
            READ(UNIT=FD,FMT='(A)') line
            IF (line(1:5)=="VmRSS") THEN
                READ(line(7:),*) MEM
                EXIT
            ENDIF
        ENDDO
        CLOSE(FD)
    ENDFUNCTION

    SUBROUTINE PRINT_PEAK_MEMORY(mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        REAL(DP) :: MEM
        REAL(DP) :: ALL_MEM(mpi%comm_size)
        INTEGER:: I, FD

        !    CALL PRINTF_LOG("TOTAL PEAK MEMORY", MAX_MEM(1))
        MEM=OBTAIN_PEAK_MEMORY()*KB2GB
        !        MEM=MAX_MEM(2)
        ALL_MEM=-1
        CALL GATHER_AT_MASTER(MEM, mpi, ALL_MEM)
        IF (mpi%master) THEN
            FD=OPEN_FOR_WRITE("GEMMIE_PEAK_MEM")
            DO I=0, mpi%comm_size-1
                WRITE(FD,*) "Process ", I, "consume", ALL_MEM(I+1), "at peak"
            ENDDO
            CLOSE(FD)
        ENDIF
    ENDSUBROUTINE
    SUBROUTINE PRINT_TOTAL_PEAK_MEMORY(mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        REAL(DP) :: MEM

        MEM=OBTAIN_PEAK_MEMORY()*KB2GB
        CALL GET_SUM(MEM, mpi%comm)

        CALL PRINTF_LOG("TOTAL PEAK MEMORY", MEM)
    ENDSUBROUTINE

    FUNCTION OBTAIN_PEAK_MEMORY() RESULT(MEM)!RESULT IS IN KB!!
        INTEGER::MEM
        CHARACTER(LEN=256)::line
        CHARACTER(LEN=*),PARAMETER::stat_file='/proc/self/status'
        INTEGER::IERR
        INTEGER::FD
        FD=GET_FREE_UNIT()
        OPEN(UNIT=FD,FILE=stat_file,FORM='FORMATTED',STATUS='OLD',ACTION='READ',IOSTAT=IERR)
        IF (IERR < 0) THEN
            WRITE(*,*)'PROBLEM READING /proc/self/status !!!'
        ENDIF
        DO
            READ(UNIT=FD,FMT='(A)') line
            IF (line(1:6)=="VmPeak") THEN
                READ(line(8:),*) MEM
                EXIT
            ENDIF
        ENDDO
        CLOSE(FD)
    ENDFUNCTION
ENDMODULE
