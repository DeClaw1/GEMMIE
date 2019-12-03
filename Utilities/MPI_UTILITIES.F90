
MODULE  MPI_UTILITIES_MODULE
    USE PRECISION_CONTROL_MODULE
    USE LOGGER_MODULE
#ifdef USE_MPI
#ifdef LEGACY_MPI
    INCLUDE 'mpif.h'
#else
    USE MPI
#endif
#endif
    IMPLICIT NONE
#ifdef USE_MPI
    INTEGER,PARAMETER::MPI_CTL_KIND=KIND(MPI_COMM_WORLD)
#else
    INTEGER,PARAMETER::MPI_CTL_KIND=KIND(1)
#endif
    PRIVATE
    TYPE MPI_POSITION_TYPE
        INTEGER(MPI_CTL_KIND)::me=0
        INTEGER(MPI_CTL_KIND)::comm_size=1
        LOGICAL::master=.TRUE.
        INTEGER(MPI_CTL_KIND)::comm=-1
        INTEGER(MPI_CTL_KIND)::real_comm=-1
        INTEGER(MPI_CTL_KIND)::partner=-1
        INTEGER(MPI_CTL_KIND)::master_proc=0
        LOGICAL::real_space=.TRUE.
    ENDTYPE
    
    INTERFACE GATHER_ARRAY
        MODULE PROCEDURE GATHER_REAL_ARRAY_1D
        MODULE PROCEDURE GATHER_REAL_ARRAY_2D
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_1D
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_2D
    ENDINTERFACE

    PUBLIC :: FINALIZE_GEMMIE
    PUBLIC :: GATHER_ARRAY
    PUBLIC :: MPI_CTL_KIND 
    PUBLIC :: MPI_POSITION_TYPE
    PUBLIC :: GET_SUB_ARRAY_INDEXES
    PUBLIC :: INITIALIZE_MPI, INIT_MPI_POSITION

    PUBLIC :: MPI_COMM_WORLD
CONTAINS

    SUBROUTINE INITIALIZE_MPI(me)
        INTEGER(MPI_CTL_KIND), INTENT(INOUT) ::me
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND):: IERROR, PROVIDED, wcomm
        CALL MPI_INIT_THREAD(MPI_THREAD_FUNNELED, PROVIDED, IERROR)
        wcomm=MPI_COMM_WORLD
        CALL MPI_ERRHANDLER_SET(wcomm, MPI_ERRORS_RETURN, IERROR)
        CALL MPI_COMM_RANK(wcomm, me, IERROR)
#endif
    ENDSUBROUTINE

    SUBROUTINE INIT_MPI_POSITION(mpi_pos, comm)
        TYPE(MPI_POSITION_TYPE), INTENT(INOUT):: mpi_pos
        INTEGER, OPTIONAL, INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND):: IERROR, wcomm
        wcomm=MPI_COMM_WORLD
        IF (PRESENT(comm)) wcomm=comm
        CALL MPI_COMM_RANK(wcomm, mpi_pos%me, IERROR)
        CALL MPI_COMM_SIZE(wcomm, mpi_pos%comm_size, IERROR)
        mpi_pos%comm=wcomm
#endif
    ENDSUBROUTINE

    FUNCTION GET_SUB_ARRAY_INDEXES(Na, Kp, Np) RESULT(RES)
        INTEGER, INTENT(IN) :: Na, Kp, Np
        INTEGER:: RES(2)
        INTEGER :: M, L, M1
        M=MODULO(Na, Np)
        M1=Np-M
        L=(Na-M)/Np
        IF (Kp <M1) THEN
            RES(1)=1+Kp*L
            RES(2)=L+Kp*L
        ELSE
            RES(1)=M1*L+(Kp-M1)*(L+1)+1
            RES(2)=M1*L+(Kp-M1)*(L+1)+1+L
        ENDIF
    ENDFUNCTION

    FUNCTION GET_PROCESS_BY_INDEX(Na, I, Np) RESULT(Kp)
        INTEGER, INTENT(IN) :: Na, I, Np
        INTEGER:: Kp
        INTEGER :: M, L, M1, J
        M=MODULO(Na, Np)
        M1=Np-M
        L=(Na-M)/Np
        IF (I <M1*L) THEN
            Kp=(I-1)/L
        ELSE
            J=I-M1*L
            Kp=J/(L+1)+M1-1
        ENDIF
    ENDFUNCTION

    FUNCTION GET_SUB_ARRAYS_LENGTHS(Na,  Np) RESULT(RES)
        INTEGER, INTENT(IN) :: Na,  Np
        INTEGER:: RES(Np)
        INTEGER :: M, L, M1
        M=MODULO(Na, Np)
        M1=Np-M
        L=(Na-M)/Np
        RES(1:M1)=L
        RES(M1+1:)=L+1
    ENDFUNCTION

    SUBROUTINE GATHER_COMPLEX_ARRAY_2D(A, mpi_pos)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP),INTENT(INOUT) ::A(1:, 1:)
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::send_count(0:mpi_pos%comm_size-1), displ(0:mpi_pos%comm_size-1)
        INTEGER :: I
#ifdef USE_MPI
        send_count=GET_SUB_ARRAYS_LENGTHS(SIZE(A,2), mpi_pos%comm_size)
        send_count=send_count*SIZE(A,1) 
        displ(0)=0
        DO I=1, mpi_pos%comm_size-1
            displ(I)=displ(I-1)+send_count(I-1)
        ENDDO
        CALL MPI_ALLGATHERV(MPI_IN_PLACE, send_count(mpi_pos%me), MPI_DOUBLE_COMPLEX, A, &
            send_count, displ , MPI_DOUBLE_COMPLEX, mpi_pos%comm, IERROR)
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_1D(A, mpi_pos)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP),INTENT(INOUT) ::A(1:)
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::send_count(0:mpi_pos%comm_size-1), displ(0:mpi_pos%comm_size-1)
        INTEGER :: I
#ifdef USE_MPI
        send_count=GET_SUB_ARRAYS_LENGTHS(SIZE(A), mpi_pos%comm_size)
        send_count=send_count 
        displ(0)=0
        DO I=1, mpi_pos%comm_size-1
            displ(I)=displ(I-1)+send_count(I-1)
        ENDDO
        CALL MPI_ALLGATHERV(MPI_IN_PLACE, send_count(mpi_pos%me), MPI_DOUBLE_COMPLEX, A, &
            send_count, displ , MPI_DOUBLE_COMPLEX, mpi_pos%comm, IERROR)
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_REAL_ARRAY_2D(A,K,N,N1,N2)
        INTEGER, INTENT(IN)::N,K, N1, N2
        REAL(DP),INTENT(INOUT) ::A(K,N)
#ifdef USE_MPI
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_REAL_ARRAY_1D(A,N,N1,N2)
        INTEGER, INTENT(IN)::N, N1, N2
        REAL(DP),INTENT(INOUT) ::A(N)
#ifdef USE_MPI
#endif
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_GEMMIE()
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND):: IERROR
        CALL MPI_FINALIZE(IERROR)
#endif
        CALL FINALIZE_LOGGER()
    ENDSUBROUTINE
END MODULE  MPI_UTILITIES_MODULE
