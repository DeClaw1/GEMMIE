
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
    INTEGER, PUBLIC, PROTECTED :: MPI_INTEGER_MAIN
    INTEGER, PUBLIC, PROTECTED :: MPI_REAL_DP
    INTEGER, PUBLIC, PROTECTED :: MPI_COMPLEX_DP
    INTEGER, PUBLIC, PROTECTED :: MPI_INTEGER_64
    INTEGER, PUBLIC, PROTECTED :: MPI_INTEGER_16
    INTEGER (MPI_CTL_KIND), PARAMETER:: MPI_ONE=1
#else
    INTEGER, PARAMETER::MPI_CTL_KIND=KIND(1)
    INTEGER, PARAMETER::MPI_COMM_WORLD=0
    INTEGER, PUBLIC, PARAMETER  :: MPI_INTEGER_MAIN=-1
    INTEGER, PUBLIC, PARAMETER  :: MPI_REAL_DP=-1
    INTEGER, PUBLIC, PARAMETER  :: MPI_COMPLEX_DP=-1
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
        MODULE PROCEDURE GATHER_INTEGER_ARRAY_2D

        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_N3
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_N4
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_N5
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_N6
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_N7
    ENDINTERFACE


    INTERFACE GET_ARRAY_SUM
        MODULE PROCEDURE GET_ARRAY_SUM_INTEGER
        MODULE PROCEDURE GET_ARRAY_SUM_DOUBLE
        MODULE PROCEDURE GET_ARRAY_SUM_COMPLEX
    ENDINTERFACE

    INTERFACE REDISTRIBUTE_TO_QUASI_UNIFORM
        MODULE PROCEDURE REDISTRIBUTE_TO_QUASI_UNIFORM_INT64
    ENDINTERFACE

    INTERFACE REDISTRIBUTE_FROM_QUASI_UNIFORM
        MODULE PROCEDURE REDISTRIBUTE_FROM_QUASI_UNIFORM_ARRAY_COMPLEX
    ENDINTERFACE

    INTERFACE BARRIER
        MODULE PROCEDURE GLOBAL_BARRIER
        MODULE PROCEDURE MPI_POS_BARRIER
    ENDINTERFACE


    PUBLIC :: FINALIZE_GEMMIE
    PUBLIC :: GATHER_ARRAY
    PUBLIC :: GET_MAX, GET_ARRAY_SUM, GET_MIN
    PUBLIC :: MPI_CTL_KIND 
    PUBLIC :: MPI_POSITION_TYPE
    PUBLIC :: GET_SUB_ARRAY_INDEXES
    PUBLIC :: INITIALIZE_MPI, INIT_MPI_POSITION

    PUBLIC :: REDISTRIBUTE_TO_QUASI_UNIFORM
    PUBLIC :: REDISTRIBUTE_FROM_QUASI_UNIFORM


    PUBLIC :: MPI_COMM_WORLD
    PUBLIC :: BARRIER
CONTAINS

    SUBROUTINE INITIALIZE_MPI(me)
        INTEGER(MPI_CTL_KIND), INTENT(INOUT) ::me
#ifdef USE_MPI
        INTEGER (MPI_CTL_KIND):: IERROR, PROVIDED, wcomm
        INTEGER (MPI_CTL_KIND) :: l 
        INTEGER :: TMP_INT
        REAL(DP) :: TMP_REAL
        COMPLEX(DP) :: TMP_COMPLEX
        INTEGER(C_INT16_T) :: TMP_INT_16
        INTEGER(C_INT64_T) :: TMP_INT_64
        CALL MPI_INIT_THREAD(MPI_THREAD_FUNNELED, PROVIDED, IERROR)
        wcomm=MPI_COMM_WORLD
        CALL MPI_ERRHANDLER_SET(wcomm, MPI_ERRORS_RETURN, IERROR)
        CALL MPI_COMM_RANK(wcomm, me, IERROR)

        CALL MPI_SIZEOF(TMP_INT,l,IERROR)
        CALL MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_INTEGER, l, MPI_INTEGER_MAIN, IERROR)
        
        CALL MPI_SIZEOF(TMP_INT_16,l,IERROR)
        CALL MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_INTEGER, l, MPI_INTEGER_16, IERROR)

        CALL MPI_SIZEOF(TMP_INT_64,l,IERROR)
        CALL MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_INTEGER, l, MPI_INTEGER_64, IERROR)

        CALL MPI_SIZEOF(TMP_REAL,l,IERROR)
        CALL MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_REAL, l, MPI_REAL_DP, IERROR)

        CALL MPI_SIZEOF(TMP_COMPLEX,l,IERROR)
        CALL MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_COMPLEX, l, MPI_COMPLEX_DP, IERROR)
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
#ifdef USE_MPI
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
#else
        RES(1)=1
        RES(2)=Na
#endif
    ENDFUNCTION

    FUNCTION GET_PROCESS_BY_INDEX(Na, I, Np) RESULT(Kp)
        INTEGER, INTENT(IN) :: Na, I, Np
        INTEGER:: Kp
        INTEGER :: M, L, M1, J
#ifdef USE_MPI
        M=MODULO(Na, Np)
        M1=Np-M
        L=(Na-M)/Np
        IF (I <=M1*L) THEN
            Kp=(I-1)/L
        ELSE
            J=I-M1*L
            Kp=(J-1)/(L+1)+M1
        ENDIF
#else
        Kp=1
#endif
    ENDFUNCTION

    FUNCTION GET_SUB_ARRAYS_LENGTHS(Na,  Np) RESULT(RES)
        INTEGER, INTENT(IN) :: Na,  Np
#ifdef USE_MPI
        INTEGER:: RES(Np)
        INTEGER :: M, L, M1
        M=MODULO(Na, Np)
        M1=Np-M
        L=(Na-M)/Np
        RES(1:M1)=L
        RES(M1+1:)=L+1
#else
        INTEGER:: RES(1)
        RES(1)=Na
#endif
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
        CALL MPI_ALLGATHERV(MPI_IN_PLACE, send_count(mpi_pos%me), MPI_COMPLEX_DP, A, &
            send_count, displ , MPI_COMPLEX_DP, mpi_pos%comm, IERROR)
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_NM(A, mpi_pos, N, M)
        INTEGER, INTENT(IN) :: N, M
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP),INTENT(INOUT) ::A(1:N, 1:M)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::send_count(0:mpi_pos%comm_size-1), displ(0:mpi_pos%comm_size-1)
        INTEGER :: I
        CALL GATHER_ARRAY(A, mpi_pos)
#endif
    ENDSUBROUTINE
    
    SUBROUTINE GATHER_COMPLEX_ARRAY_N3(A, mpi_pos)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP),INTENT(INOUT) ::A(:, :, :)
#ifdef USE_MPI
        CALL GATHER_COMPLEX_ARRAY_NM(A, mpi_pos, &
            PRODUCT(SHAPE(A))/SIZE(A,3), SIZE(A,3))
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_N4(A, mpi_pos)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP),INTENT(INOUT) ::A(:, :, :, :)
#ifdef USE_MPI
        CALL GATHER_COMPLEX_ARRAY_NM(A, mpi_pos, &
            PRODUCT(SHAPE(A))/SIZE(A, 4), SIZE(A, 4))
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_N5(A, mpi_pos)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP),INTENT(INOUT) ::A(:, :,  :, :, :)
#ifdef USE_MPI
        CALL GATHER_COMPLEX_ARRAY_NM(A, mpi_pos, &
            PRODUCT(SHAPE(A))/SIZE(A,5), SIZE(A,5))
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_N6(A, mpi_pos)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP),INTENT(INOUT) ::A(:, :, :,  :, :, :)
#ifdef USE_MPI
        CALL GATHER_COMPLEX_ARRAY_NM(A, mpi_pos, &
            PRODUCT(SHAPE(A))/SIZE(A,6), SIZE(A,6))
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_N7(A, mpi_pos)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP),INTENT(INOUT) ::A(:, :, :, :, :, :, :)
#ifdef USE_MPI
        CALL GATHER_COMPLEX_ARRAY_NM(A, mpi_pos, &
            PRODUCT(SHAPE(A))/SIZE(A,7), SIZE(A,7))
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_INTEGER_ARRAY_2D(A, mpi_pos)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        INTEGER, INTENT(INOUT) ::A(1:, 1:)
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
        CALL MPI_ALLGATHERV(MPI_IN_PLACE, send_count(mpi_pos%me), MPI_INTEGER_MAIN, A, &
            send_count, displ , MPI_INTEGER_MAIN, mpi_pos%comm, IERROR)
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_1D(A, mpi_pos)
        COMPLEX(DP),INTENT(INOUT) ::A(1:)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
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
        CALL MPI_ALLGATHERV(MPI_IN_PLACE, send_count(mpi_pos%me), MPI_COMPLEX_DP, A, &
            send_count, displ , MPI_COMPLEX_DP, mpi_pos%comm, IERROR)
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

    SUBROUTINE GET_MAX(v, comm)
        REAL(DP), INTENT(INOUT) :: v
        INTEGER(MPI_CTL_KIND) :: comm
#ifdef USE_MPI
        REAL(DP) :: TMP(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        TMP(1)=v
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, TMP, 1, MPI_REAL_DP, MPI_MAX, comm, IERROR)
        v=TMP(1)
#endif
    ENDSUBROUTINE
    SUBROUTINE GET_MIN(v, comm)
        REAL(DP), INTENT(INOUT) :: v
        INTEGER(MPI_CTL_KIND) :: comm
#ifdef USE_MPI
        REAL(DP) :: TMP(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        TMP(1)=v
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, TMP, 1, MPI_REAL_DP, MPI_MIN, comm, IERROR)
        v=TMP(1)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_ARRAY_SUM_INTEGER(A, comm)
        INTEGER, INTENT(INOUT) :: A(:)
        INTEGER(MPI_CTL_KIND) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), MPI_INTEGER_MAIN, MPI_SUM, comm, IERROR)
#endif
    ENDSUBROUTINE
    SUBROUTINE GET_ARRAY_SUM_DOUBLE(A, comm)
        REAL(DP), INTENT(INOUT) :: A(:)
        INTEGER(MPI_CTL_KIND) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), MPI_REAL_DP, MPI_SUM, comm, IERROR)
#endif
    ENDSUBROUTINE
    SUBROUTINE GET_ARRAY_SUM_COMPLEX(A, comm)
        COMPLEX(DP), INTENT(INOUT) :: A(:)
        INTEGER(MPI_CTL_KIND) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), MPI_COMPLEX_DP, MPI_SUM, comm, IERROR)
#endif
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_GEMMIE()
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND):: IERROR
        CALL MPI_FINALIZE(IERROR)
#endif
        CALL FINALIZE_LOGGER()
    ENDSUBROUTINE


    SUBROUTINE REDISTRIBUTE_TO_QUASI_UNIFORM_INT64(A, loc_len, mpi_pos, B, shifts)
        USE ARRAYS_UTILITIES
        INTEGER(C_INT64_T), INTENT(IN) :: A(0:)
        INTEGER, INTENT(IN) :: loc_len
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        INTEGER(C_INT64_T), INTENT(OUT), ALLOCATABLE :: B(:)
        INTEGER, INTENT(OUT), OPTIONAL ::shifts(0: mpi_pos%comm_size)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND), ALLOCATABLE :: REQUESTS_SENDER(:)
        INTEGER(MPI_CTL_KIND), ALLOCATABLE :: REQUESTS_RECIEVER(:)
        INTEGER(MPI_CTL_KIND), ALLOCATABLE :: TMP(:)
        INTEGER :: loc_lengths(0: mpi_pos%comm_size-1)
        INTEGER :: global_shifts(0: mpi_pos%comm_size)
        INTEGER :: I, tot_len 
        INTEGER :: II(2), II_b(2), II_a
        INTEGER (MPI_CTL_KIND) :: Isend(2), Irecv(2), Isend2(2)
        INTEGER ::  chunk, loc_shift
        INTEGER :: loc_len_b

        loc_lengths(mpi_pos%me)=loc_len

        CALL MPI_ALLGATHER(MPI_IN_PLACE, MPI_ONE, MPI_INTEGER_MAIN, loc_lengths, &
            MPI_ONE, MPI_INTEGER_MAIN, mpi_pos%comm, IERROR)

        global_shifts(0)=0
        DO I=1, mpi_pos%comm_size
            global_shifts(I)=global_shifts(I-1)+loc_lengths(I-1)
        ENDDO

        tot_len=global_shifts(mpi_pos%comm_size)



        II_b=GET_SUB_ARRAY_INDEXES(tot_len, mpi_pos%me, mpi_pos%comm_size)-1
        loc_len_b=II_b(2)-II_b(1)+1

       ! Isend2(1)=MINLOC(DIM(global_shifts, II_b(1)), 1, BACK=.TRUE. )-1
       ! Isend2(2)=MINLOC(DIM(global_shifts, II_b(2)), 1, BACK=.TRUE. )-1
    
        Isend=GET_PROCS2(global_shifts, II_b)

     !   IF (ANY(Isend /= Isend2 )) THEN
     !       PRINT*, Isend, Isend2, II_b 
     !       STOP
     !   ENDIF

        IF (ALLOCATED(B)) DEALLOCATE(B)
        ALLOCATE(B(0:loc_len_b-1))    
        ALLOCATE(REQUESTS_RECIEVER(Isend(1):Isend(2)))
        
        loc_shift=0
        
        DO I=Isend(1), Isend(2)
            chunk=MIN(global_shifts(I+1)-II_b(1), loc_len_b-loc_shift)
            CALL MPI_IRECV(B(loc_shift : loc_shift+chunk -1 ), chunk, MPI_INTEGER_64,&
                & I, mpi_pos%me, mpi_pos%comm, REQUESTS_RECIEVER(I), IERROR)
            loc_shift=loc_shift+chunk
            II_b(1)=global_shifts(I+1)
        ENDDO


        Irecv(1)=GET_PROCESS_BY_INDEX(tot_len, global_shifts(mpi_pos%me)+1, mpi_pos%comm_size)
        Irecv(2)=GET_PROCESS_BY_INDEX(tot_len, global_shifts(mpi_pos%me+1), mpi_pos%comm_size)

        loc_shift=0
        II_a=global_shifts(mpi_pos%me)

        ALLOCATE(REQUESTS_SENDER(Irecv(1):Irecv(2)))

        DO I=Irecv(1), Irecv(2)

            II=GET_SUB_ARRAY_INDEXES(tot_len, I, mpi_pos%comm_size)

            chunk=MIN(II(2)-II_a, loc_len-loc_shift)
            CALL MPI_ISEND(A(loc_shift : loc_shift+chunk-1), chunk, MPI_INTEGER_64,&
                & I, I, mpi_pos%comm, REQUESTS_SENDER(I), IERROR)
            loc_shift=loc_shift+chunk
            II_a=II_a+chunk

        ENDDO

        ALLOCATE(TMP(SIZE(REQUESTS_RECIEVER)+SIZE(REQUESTS_SENDER)))
        TMP=[REQUESTS_RECIEVER, REQUESTS_SENDER]

        CALL MPI_WAITALL(SIZE(TMP) ,&
            TMP, MPI_STATUSES_IGNORE, IERROR)
         
        IF (PRESENT(shifts)) shifts=global_shifts
#else
        IF (ALLOCATED(B)) DEALLOCATE(B)
        ALLOCATE(B(SIZE(A)))
        B=A
#endif
    ENDSUBROUTINE
    
    SUBROUTINE REDISTRIBUTE_FROM_QUASI_UNIFORM_ARRAY_COMPLEX( A, global_shifts, mpi_pos, B)
        COMPLEX(DP), INTENT(IN) :: A(:, 0:)
        INTEGER, INTENT(IN) :: global_shifts(0:)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP), INTENT(INOUT) :: B(:, 0:)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND), ALLOCATABLE :: REQUESTS_SENDER(:)
        INTEGER(MPI_CTL_KIND), ALLOCATABLE :: REQUESTS_RECIEVER(:)
        INTEGER(MPI_CTL_KIND), ALLOCATABLE :: TMP(:)
        INTEGER :: I, tot_len, loc_len 
        INTEGER :: II(2), II_b(2), II_a
        INTEGER(MPI_CTL_KIND) :: Isend(2), Irecv(2)
        INTEGER::  chunk, loc_shift
        INTEGER :: loc_len_b
        INTEGER :: N1


        N1=SIZE( A, 1)
        tot_len=global_shifts(mpi_pos%comm_size)
        loc_len=global_shifts(mpi_pos%me+1)-global_shifts(mpi_pos%me)
        Irecv(1)=GET_PROCESS_BY_INDEX(tot_len, global_shifts(mpi_pos%me)+1, mpi_pos%comm_size)
        Irecv(2)=GET_PROCESS_BY_INDEX(tot_len, global_shifts(mpi_pos%me+1), mpi_pos%comm_size)
        loc_shift=0
        II_a=global_shifts(mpi_pos%me)

        ALLOCATE(REQUESTS_SENDER(Irecv(1):Irecv(2)))


        DO I=Irecv(1), Irecv(2)

            II=GET_SUB_ARRAY_INDEXES(tot_len, I, mpi_pos%comm_size)

            chunk=MIN(II(2)-II_a, loc_len-loc_shift)
            CALL MPI_IRECV(B(:, loc_shift : loc_shift+chunk-1), chunk*N1, MPI_COMPLEX_DP,&
                & I, mpi_pos%me, mpi_pos%comm, REQUESTS_SENDER(I), IERROR)
            loc_shift=loc_shift+chunk
            II_a=II_a+chunk

        ENDDO



        II_b=GET_SUB_ARRAY_INDEXES(tot_len, mpi_pos%me, mpi_pos%comm_size)-1
        loc_len_b=II_b(2)-II_b(1)+1


        Isend=GET_PROCS2(global_shifts, II_b)

        
        ALLOCATE(REQUESTS_RECIEVER(Isend(1):Isend(2)))
        

        loc_shift=0
        
        DO I=Isend(1), Isend(2)
            chunk=MIN(global_shifts(I+1)-II_b(1), loc_len_b-loc_shift)
            CALL MPI_ISEND(A(:,loc_shift : loc_shift+chunk -1 ), chunk*N1, MPI_COMPLEX_DP,&
                & I, I, mpi_pos%comm, REQUESTS_RECIEVER(I), IERROR)
            loc_shift=loc_shift+chunk
            II_b(1)=global_shifts(I+1)
        ENDDO



        ALLOCATE(TMP(SIZE(REQUESTS_RECIEVER)+SIZE(REQUESTS_SENDER)))
        TMP=[REQUESTS_RECIEVER, REQUESTS_SENDER]

        CALL MPI_WAITALL(SIZE(TMP) ,&
            TMP, MPI_STATUSES_IGNORE, IERROR)
#else
        B=A
#endif
    ENDSUBROUTINE

    FUNCTION GET_PROCS2(borders, II) RESULT(RES)
        INTEGER, INTENT(IN):: borders(0:)
        INTEGER, INTENT(IN)::II(2)
        INTEGER::RES(2)
        RES(1)=MAXLOC(-DIM(II(1), borders - 1), 1) - 2
        RES(2)=MAXLOC(-DIM(II(2), borders - 1), 1) - 2
    ENDFUNCTION


    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX(N, M, Ain, mpi_pos, Aout)
        INTEGER, INTENT(IN) :: N, M
        COMPLEX(DP), INTENT(IN) :: Ain (:,:)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP), INTENT(INOUT) :: Aout(:,:)
#ifdef USE_MPI
        INTEGER :: N1, M1, N2, M2
        COMPLEX(DP) :: A_tmp1(SIZE(Ain,2), SIZE(Ain,1))
        COMPLEX(DP) :: A_tmp2(SIZE(Aout))
        INTEGER, DIMENSION (0: mpi_pos%comm_size-1):: loc_len_in, loc_len_out
        INTEGER, DIMENSION (0: mpi_pos%comm_size):: gl_shift_in, gl_shift_out
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER ::  I, J, K, KK

        N1=SIZE(Ain,1)
        M1=SIZE(Ain,2)

        N2=SIZE(Aout,1)
        M2=SIZE(Aout,2)

        A_tmp1=TRANSPOSE(Ain)

        loc_len_in = GET_SUB_ARRAYS_LENGTHS(N,  mpi_pos%comm_size)
        loc_len_out = GET_SUB_ARRAYS_LENGTHS(M,  mpi_pos%comm_size)
        gl_shift_in(0)=0
        gl_shift_out(0)=0
        DO I=1, mpi_pos%comm_size
            gl_shift_in(I)=gl_shift_in(I-1)+loc_len_in(I-1)
            gl_shift_out(I)=gl_shift_out(I-1)+loc_len_out(I-1)
        ENDDO

        CALL MPI_ALLTOALLV(Atmp1, loc_len_in*M1, gl_shift_in*M1, MPI_COMPLEX_DP, &
                Atmp2, loc_len_out*N2, gl_shift_out*N2, MPI_COMPLEX_DP, mpi_pos%comm, IERROR)
        KK=0
        DO J=1, mpi_pos%comm_size
            DO I=1, N2
                DO K=gl_shift_out(I-1), gl_shift_out(I)
                    KK=KK+1
                    Aout(I,K) = Atmp2(KK)
                ENDDO
            ENDDO
        ENDDO
#else
        Aout=TRANSPOSE(Ain)
#endif
    ENDSUBROUTINE

    SUBROUTINE GLOBAL_BARRIER()
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        CALL MPI_BARRIER(MPI_COMM_WORLD, IERROR)
#endif
    ENDSUBROUTINE

    SUBROUTINE MPI_POS_BARRIER(mpi_pos)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        CALL MPI_BARRIER(mpi_pos%comm, IERROR)
#endif
    ENDSUBROUTINE

#ifdef check
    SUBROUTINE VAL_GET_PROCS2(borders)
            INTEGER, INTENT(IN):: borders(0:)
            INTEGER :: I, I1, I2
            DO I=0, borders(SIZE(borders)-1)-1
                   I1=MINLOC(DIM(borders, I), 1, BACK=.TRUE. )-1
                   I2=MAXLOC(-DIM(I, borders - 1 ), 1) - 2 
                   IF (I1 /= I2) THEN
                       PRINT*, I1, I2, I, "#", borders - 1
                       STOP
                   ENDIF
            ENDDO 
    ENDSUBROUTINE
#endif
END MODULE  MPI_UTILITIES_MODULE
