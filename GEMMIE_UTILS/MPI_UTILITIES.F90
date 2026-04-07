
MODULE  MPI_UTILITIES_MODULE
    USE PRECISION_CONTROL_MODULE
    USE LOGGER_MODULE

#ifdef USE_MPI
#ifdef LEGACY_MPI
    IMPLICIT NONE
    INCLUDE 'mpif.h'
#else
    USE MPI
    IMPLICIT NONE
#endif
#else 
    IMPLICIT NONE
#endif

    PRIVATE

#ifdef USE_MPI
    INTEGER,PARAMETER::MPI_CTL_KIND=KIND(MPI_COMM_WORLD)

    INTEGER, PUBLIC, PROTECTED :: INTEGER_MAIN_MPI=MPI_INTEGER
    INTEGER, PUBLIC, PROTECTED :: REAL_DP_MPI=MPI_DOUBLE
    INTEGER, PUBLIC, PROTECTED :: COMPLEX_DP_MPI=MPI_DOUBLE_COMPLEX

    INTEGER, PUBLIC, PROTECTED :: INTEGER_64_MPI=MPI_INTEGER8
    INTEGER, PUBLIC, PROTECTED :: INTEGER_32_MPI=MPI_INTEGER4
    INTEGER, PUBLIC, PROTECTED :: INTEGER_16_MPI=MPI_INTEGER2
    INTEGER, PUBLIC, PROTECTED :: INTEGER_8_MPI=MPI_INTEGER1

    INTEGER (MPI_CTL_KIND), PARAMETER:: MPI_ONE=1

    INTEGER(MPI_CTL_KIND), PARAMETER :: CELLS_LIST=1
    INTEGER(MPI_CTL_KIND), PARAMETER :: CELLS_DATA=2
    INTEGER :: AG_K=0

    INTEGER(MPI_CTL_KIND) :: BSEND_BUFF_SIZE=0
    INTEGER, PARAMETER :: MIN_BUFF_SIZE=1024*1024
    INTEGER(C_INT8_T), ALLOCATABLE :: BSEND_BUFF(:)
#else
    INTEGER, PARAMETER::MPI_CTL_KIND=KIND(1)
    INTEGER, PARAMETER::MPI_COMM_WORLD=0
#endif

    LOGICAL :: MPI_IS_INITIALIZED=.FALSE.

    TYPE MPI_STATE_TYPE
        INTEGER(MPI_CTL_KIND)::me=0
        INTEGER(MPI_CTL_KIND)::comm_size=1
        LOGICAL::master=.TRUE.
#ifndef USE_MPI
        INTEGER(MPI_CTL_KIND)::comm=-1
#else
        INTEGER(MPI_CTL_KIND)::comm=MPI_COMM_SELF
#endif
        INTEGER(MPI_CTL_KIND)::master_proc=0
        INTEGER :: pr_grp_index=1
        INTEGER :: pr_grp_size=1
    ENDTYPE

    INTERFACE GET_SUM
        MODULE PROCEDURE GET_SUM_INT
        MODULE PROCEDURE GET_SUM_INT_1D
        MODULE PROCEDURE GET_SUM_REAL
        MODULE PROCEDURE GET_SUM_COMPLEX

        MODULE PROCEDURE GET_SUM_INT_COMM
        MODULE PROCEDURE GET_SUM_INT_1D_COMM
        MODULE PROCEDURE GET_SUM_REAL_COMM
        MODULE PROCEDURE GET_SUM_COMPLEX_COMM
    ENDINTERFACE

    INTERFACE GET_SUM_AT_MASTER
        MODULE PROCEDURE GET_SUM_REAL_ARRAY_AT_MASTER
        MODULE PROCEDURE GET_SUM_REAL_AT_MASTER
        MODULE PROCEDURE GET_SUM_REAL_ARRAY3_AT_MASTER
        MODULE PROCEDURE  GET_SUM_REAL_ARRAY2_AT_MASTER
    ENDINTERFACE

    INTERFACE GET_MAX
        MODULE PROCEDURE GET_MAX_INT
        MODULE PROCEDURE GET_MAX_REAL
        MODULE PROCEDURE GET_ARRAY_MAX_INTEGER
        MODULE PROCEDURE GET_ARRAY_MAX_REAL
    ENDINTERFACE

    INTERFACE GET_MIN
        MODULE PROCEDURE GET_MIN_INT
        MODULE PROCEDURE GET_MIN_REAL
        MODULE PROCEDURE GET_ARRAY_MIN_INTEGER
        MODULE PROCEDURE GET_ARRAY_MIN_REAL
    ENDINTERFACE

    INTERFACE GATHER_ARRAY
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_1D
        MODULE PROCEDURE GATHER_REAL_ARRAY_1D
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_2D
        MODULE PROCEDURE GATHER_INTEGER_ARRAY_2D

        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_N3
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_N4
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_N5
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_N6
        MODULE PROCEDURE GATHER_COMPLEX_ARRAY_N7
    ENDINTERFACE

    INTERFACE GATHER_QUND_ARRAY_AT_MASTER
        MODULE PROCEDURE GATHER_COMPLEX_QUN_ARRAY_N1_AT_MASTER
        MODULE PROCEDURE GATHER_COMPLEX_QUN_ARRAY_N2_AT_MASTER
        MODULE PROCEDURE GATHER_COMPLEX_QUN_ARRAY_N3_AT_MASTER
        MODULE PROCEDURE GATHER_COMPLEX_QUN_ARRAY_N4_AT_MASTER
        MODULE PROCEDURE GATHER_COMPLEX_QUN_ARRAY_N5_AT_MASTER
        MODULE PROCEDURE GATHER_COMPLEX_QUN_ARRAY_N6_AT_MASTER
        MODULE PROCEDURE GATHER_COMPLEX_QUN_ARRAY_N7_AT_MASTER
        
        MODULE PROCEDURE GATHER_REAL_QUN_ARRAY_N1_AT_MASTER
        MODULE PROCEDURE GATHER_REAL_QUN_ARRAY_N3_AT_MASTER
        
        MODULE PROCEDURE GATHER_INTEGER_QUN_ARRAY_N3_AT_MASTER
    ENDINTERFACE
    
    INTERFACE SCATTER_QUND_ARRAY_FROM_MASTER
        
        MODULE PROCEDURE SCATTER_REAL_QUN_ARRAY_N3_FROM_MASTER
        MODULE PROCEDURE SCATTER_REAL_QUN_ARRAY_N1_FROM_MASTER
        
        MODULE PROCEDURE SCATTER_INTEGER_QUN_ARRAY_N3_FROM_MASTER
    ENDINTERFACE

    INTERFACE BROADCAST
        MODULE PROCEDURE B_CAST_INTEGER_SCALAR
        MODULE PROCEDURE B_CAST_INTEGER_VECTOR
        MODULE PROCEDURE B_CAST_INTEGER_3
        MODULE PROCEDURE B_CAST_BYTE_VECTOR
        MODULE PROCEDURE B_CAST_REAL_SCALAR
        MODULE PROCEDURE B_CAST_REAL_VECTOR
        MODULE PROCEDURE B_CAST_REAL_ARRAY3
        MODULE PROCEDURE B_CAST_COMPLEX_SCALAR
        MODULE PROCEDURE B_CAST_COMPLEX_VECTOR
        MODULE PROCEDURE B_CAST_COMPLEX_ARRAY_2D
        MODULE PROCEDURE B_CAST_STRING_SCALAR
        MODULE PROCEDURE B_CAST_LOGICAL_SCALAR
    ENDINTERFACE
    
    INTERFACE GATHER_AT_MASTER
        MODULE PROCEDURE GATHER_AT_MASTER_REAL
        MODULE PROCEDURE GATHER_AT_MASTER_INT
    ENDINTERFACE


    INTERFACE GET_ARRAY_SUM
        MODULE PROCEDURE GET_ARRAY_SUM_INTEGER
        MODULE PROCEDURE GET_ARRAY_SUM_DOUBLE
        MODULE PROCEDURE GET_ARRAY_SUM_COMPLEX
        MODULE PROCEDURE GET_ARRAY_SUM_COMPLEX2
        MODULE PROCEDURE GET_ARRAY_SUM_COMPLEX3
        MODULE PROCEDURE GET_ARRAY_SUM_REAL1
        MODULE PROCEDURE GET_ARRAY_SUM_REAL3
        MODULE PROCEDURE GET_ARRAY_SUM_COMPLEX4
    ENDINTERFACE

    INTERFACE GET_ARRAY_SUM_ASYNC
        MODULE PROCEDURE GET_ARRAY_SUM_ASYNC_COMPLEX2
    ENDINTERFACE

    INTERFACE REDISTRIBUTE_TO_QUASI_UNIFORM
        MODULE PROCEDURE REDISTRIBUTE_TO_QUASI_UNIFORM_INT16_ARRAY
    ENDINTERFACE

    INTERFACE REDISTRIBUTE_FROM_QUASI_UNIFORM
        MODULE PROCEDURE REDISTRIBUTE_FROM_QUASI_UNIFORM_ARRAY_COMPLEX
    ENDINTERFACE

    INTERFACE BARRIER
        MODULE PROCEDURE GLOBAL_BARRIER
        MODULE PROCEDURE MPI_POS_BARRIER
    ENDINTERFACE

    INTERFACE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1
        MODULE PROCEDURE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_S
        MODULE PROCEDURE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_S_3
        MODULE PROCEDURE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_S_4_3
        MODULE PROCEDURE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_W
        MODULE PROCEDURE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN
        MODULE PROCEDURE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_NO_LOCAL_OUTPUT_3
    ENDINTERFACE

    INTERFACE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2
        MODULE PROCEDURE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_S
        MODULE PROCEDURE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_S_3
        MODULE PROCEDURE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_S_3_4
        MODULE PROCEDURE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_W
        MODULE PROCEDURE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN

    ENDINTERFACE

    INTERFACE GET_SUB_ARRAY_INDEXES
        MODULE PROCEDURE GET_SUB_ARRAY_INDEXES_EXPLICIT
        MODULE PROCEDURE GET_SUB_ARRAY_INDEXES_MPI
    ENDINTERFACE

    INTERFACE SEND_ARRAY

        MODULE PROCEDURE SEND_REAL_ARRAY_1
        MODULE PROCEDURE SEND_REAL_ARRAY_2
        MODULE PROCEDURE SEND_REAL_ARRAY_3
        MODULE PROCEDURE SEND_REAL_ARRAY_4

        MODULE PROCEDURE SEND_INTEGER_ARRAY_1
        MODULE PROCEDURE SEND_INTEGER_ARRAY_2
        MODULE PROCEDURE SEND_INTEGER_ARRAY_3
        MODULE PROCEDURE SEND_INTEGER_ARRAY_4

        MODULE PROCEDURE SEND_COMPLEX_ARRAY_1
        MODULE PROCEDURE SEND_COMPLEX_ARRAY_2
        MODULE PROCEDURE SEND_COMPLEX_ARRAY_3
        MODULE PROCEDURE SEND_COMPLEX_ARRAY_4
        MODULE PROCEDURE SEND_COMPLEX_ARRAY_7

        MODULE PROCEDURE SEND_REAL_ARRAY_N
        MODULE PROCEDURE SEND_INTEGER_ARRAY_N
        MODULE PROCEDURE SEND_COMPLEX_ARRAY_N
    ENDINTERFACE

    INTERFACE RECIEVE_ARRAY
        MODULE PROCEDURE RECV_REAL_ARRAY_1
        MODULE PROCEDURE RECV_REAL_ARRAY_2
        MODULE PROCEDURE RECV_REAL_ARRAY_3
        MODULE PROCEDURE RECV_REAL_ARRAY_4

        MODULE PROCEDURE RECV_INTEGER_ARRAY_1
        MODULE PROCEDURE RECV_INTEGER_ARRAY_2
        MODULE PROCEDURE RECV_INTEGER_ARRAY_3
        MODULE PROCEDURE RECV_INTEGER_ARRAY_4

        MODULE PROCEDURE RECV_COMPLEX_ARRAY_1
        MODULE PROCEDURE RECV_COMPLEX_ARRAY_2
        MODULE PROCEDURE RECV_COMPLEX_ARRAY_3
        MODULE PROCEDURE RECV_COMPLEX_ARRAY_4
        MODULE PROCEDURE RECV_COMPLEX_ARRAY_7

        MODULE PROCEDURE RECV_REAL_ARRAY_N
        MODULE PROCEDURE RECV_INTEGER_ARRAY_N
        MODULE PROCEDURE RECV_COMPLEX_ARRAY_N
    ENDINTERFACE

    INTERFACE SEND_RECV_ARRAY
        MODULE PROCEDURE SEND_RECV_INTEGER_ARRAY_2
        MODULE PROCEDURE SEND_RECV_REAL_ARRAY_2
    ENDINTERFACE


    INTERFACE REBALANCE_ARRAY_SUBSECTION
        MODULE PROCEDURE REBALANCE_ARRAY_SUBSECTION1
        MODULE PROCEDURE REBALANCE_ARRAY_SUBSECTION2
        MODULE PROCEDURE REBALANCE_ARRAY_SUBSECTION3
        MODULE PROCEDURE REBALANCE_ARRAY_SUBSECTION4
        MODULE PROCEDURE REBALANCE_ARRAY_SUBSECTION7
        MODULE PROCEDURE REBALANCE_ARRAY_SUBSECTION71

        MODULE PROCEDURE REBALANCE_ARRAY_SUBSECTION2_REAL
        MODULE PROCEDURE REBALANCE_ARRAY_SUBSECTION3_REAL
    ENDINTERFACE

    INTERFACE COPY_DISTRIBUTED_ARRAY
        MODULE PROCEDURE COPY_ARRAY_COMPLEX_2D
        MODULE PROCEDURE COPY_SUB_ARRAY_COMPLEX_2D
        MODULE PROCEDURE REDISTRIBUTE_ARRAY_SUB_SECTION_COMPLEX_2D_SAME_PROCS

        MODULE PROCEDURE COPY_ARRAY_COMPLEX_3D
        MODULE PROCEDURE COPY_SUB_ARRAY_COMPLEX_3D
        MODULE PROCEDURE REDISTRIBUTE_ARRAY_SUB_SECTION_COMPLEX_3D_SAME_PROCS

        MODULE PROCEDURE COPY_ARRAY_COMPLEX_4D
        MODULE PROCEDURE COPY_SUB_ARRAY_COMPLEX_4D
        MODULE PROCEDURE REDISTRIBUTE_ARRAY_SUB_SECTION_COMPLEX_4D_SAME_PROCS

        MODULE PROCEDURE COPY_ARRAY_COMPLEX_7D
        MODULE PROCEDURE COPY_SUB_ARRAY_COMPLEX_7D
        MODULE PROCEDURE REDISTRIBUTE_ARRAY_SUB_SECTION_COMPLEX_7D_SAME_PROCS

        MODULE PROCEDURE COPY_ARRAY_REAL_2D
        MODULE PROCEDURE COPY_SUB_ARRAY_REAL_2D
        MODULE PROCEDURE REDISTRIBUTE_ARRAY_SUB_SECTION_REAL_2D_SAME_PROCS

        MODULE PROCEDURE COPY_ARRAY_REAL_3D
        MODULE PROCEDURE COPY_SUB_ARRAY_REAL_3D
        MODULE PROCEDURE REDISTRIBUTE_ARRAY_SUB_SECTION_REAL_3D_SAME_PROCS
    ENDINTERFACE

    INTERFACE MOVE_ARRAY_TO_FIRST_HALF
        MODULE PROCEDURE MOVE_ARRAY_TO_FIRST_HALF2_REAL
        MODULE PROCEDURE MOVE_ARRAY_TO_FIRST_HALF3_REAL
!        MODULE PROCEDURE MOVE_ARRAY_TO_FIRST_HALF2_COMPLEX
        MODULE PROCEDURE MOVE_ARRAY_TO_FIRST_HALF2P_COMPLEX
        MODULE PROCEDURE MOVE_ARRAY_TO_FIRST_HALF4_COMPLEX
        MODULE PROCEDURE MOVE_ARRAY_TO_FIRST_HALF7_COMPLEX
        MODULE PROCEDURE MOVE_ARRAY_TO_FIRST_HALF17_COMPLEX
    ENDINTERFACE



    INTEGER, PARAMETER :: ONE=1


    PUBLIC :: FINALIZE_GEMMIE

    PUBLIC :: GATHER_ARRAY

    PUBLIC :: GATHER_QUND_ARRAY_AT_MASTER
    PUBLIC :: SCATTER_QUND_ARRAY_FROM_MASTER


    PUBLIC :: GET_MAX, GET_ARRAY_SUM, GET_MIN, GET_AND, GET_SUM
    PUBLIC :: GET_SUM_AT_MASTER
    PUBLIC :: MPI_CTL_KIND 
    PUBLIC :: MPI_STATE_TYPE
    PUBLIC :: GET_SUB_ARRAY_INDEXES, GET_SUB_ARRAYS_LENGTHS
    PUBLIC :: INITIALIZE_MPI, INIT_MPI_STATE
    PUBLIC :: CHECK_MPI_ERRORS
    PUBLIC :: REDISTRIBUTE_TO_QUASI_UNIFORM
    PUBLIC :: REDISTRIBUTE_FROM_QUASI_UNIFORM
    PUBLIC :: WAIT_SENDERS
    PUBLIC :: GET_ARRAY_SUM_ASYNC, WAIT_FOR_ASYNC

    PUBLIC :: DISTRIBUTED_TRANSPOSE_COMPLEX_2_1
    PUBLIC :: DISTRIBUTED_TRANSPOSE_COMPLEX_1_2

    PUBLIC :: DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN
    PUBLIC :: DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN

    PUBLIC :: DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_NO_LOCAL_INPUT
    PUBLIC :: DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_NO_LOCAL_INPUT

    PUBLIC :: DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_NO_LOCAL_OUTPUT
    PUBLIC :: DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_NO_LOCAL_OUTPUT

    PUBLIC :: BROADCAST
    PUBLIC :: GATHER_AT_MASTER
  !  PUBLIC :: MPI_COMM_WORLD
    PUBLIC :: BARRIER
    PUBLIC :: SEND_ARRAY
    PUBLIC :: RECIEVE_ARRAY
    PUBLIC :: SEND_RECV_ARRAY
    PUBLIC :: REBALANCE_ARRAY_SUBSECTION
    PUBLIC :: MOVE_ARRAY_TO_FIRST_HALF

    PUBLIC :: SPLIT_PROCS
    PUBLIC :: GET_MPI_BY_COLOR


    PUBLIC :: CHECK_AG_K
    PUBLIC :: DETACH_BUFF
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
        INTEGER(C_INT32_T) :: TMP_INT_32
        INTEGER(C_INT64_T) :: TMP_INT_64
        CALL MPI_INIT_THREAD(MPI_THREAD_FUNNELED, PROVIDED, IERROR)
        wcomm=MPI_COMM_WORLD
        CALL MPI_ERRHANDLER_SET(wcomm, MPI_ERRORS_RETURN, IERROR)
        CALL MPI_COMM_RANK(wcomm, me, IERROR)
#ifndef native_mpi_types
        CALL MPI_SIZEOF(TMP_INT,l,IERROR)
        CALL MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_INTEGER, l, INTEGER_MAIN_MPI, IERROR)

        CALL MPI_SIZEOF(TMP_INT_16,l,IERROR)
        CALL MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_INTEGER, l, INTEGER_16_MPI, IERROR)

        CALL MPI_SIZEOF(TMP_INT_32,l,IERROR)
        CALL MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_INTEGER, l, INTEGER_32_MPI, IERROR)

        CALL MPI_SIZEOF(TMP_INT_64,l,IERROR)
        CALL MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_INTEGER, l, INTEGER_64_MPI, IERROR)

        CALL MPI_SIZEOF(TMP_REAL,l,IERROR)
        CALL MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_REAL, l, REAL_DP_MPI, IERROR)

        CALL MPI_SIZEOF(TMP_COMPLEX,l,IERROR)
        CALL MPI_TYPE_MATCH_SIZE(MPI_TYPECLASS_COMPLEX, l, COMPLEX_DP_MPI, IERROR)
#endif
        MPI_IS_INITIALIZED=.TRUE.
#else
        me=0
#endif
    ENDSUBROUTINE

    SUBROUTINE INIT_MPI_STATE(mpi, comm)
        TYPE(MPI_STATE_TYPE), INTENT(INOUT):: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND):: IERROR, wcomm
        wcomm=MPI_COMM_WORLD
        IF (PRESENT(comm)) wcomm=comm
        CALL MPI_COMM_RANK(wcomm, mpi%me, IERROR)
        CALL MPI_COMM_SIZE(wcomm, mpi%comm_size, IERROR)
        mpi%comm=wcomm
        mpi%master= mpi%me==mpi%master_proc
#endif
    ENDSUBROUTINE

    SUBROUTINE SPLIT_PROCS(mpi, N_size, new_mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: N_size
        TYPE(MPI_STATE_TYPE), INTENT(INOUT):: new_mpi
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND):: IERROR, new_comm
        INTEGER :: Icolor, Ngrp
        IF (N_size<=1) THEN
            new_mpi=mpi
            RETURN
        ENDIF
        Ngrp=mpi%comm_size/N_size
        Icolor=mpi%me/N_size
        CALL MPI_COMM_SPLIT(mpi%comm, Icolor, mpi%me, new_comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        CALL INIT_MPI_STATE(new_mpi, new_comm)
        IF (new_mpi%comm_size/=N_size) THEN
                CALL LOGGER("Something wrong with communicator split")
                CALL FINALIZE_GEMMIE()
                STOP
        ENDIF
        new_mpi%pr_grp_index=Icolor+1
        new_mpi%pr_grp_size=Ngrp
#else
        new_mpi=mpi
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_MPI_BY_COLOR(mpi, Icolor, new_mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: Icolor
        TYPE(MPI_STATE_TYPE), INTENT(INOUT):: new_mpi
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND):: IERROR, new_comm
        CALL MPI_COMM_SPLIT(mpi%comm, Icolor, mpi%me, new_comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        CALL INIT_MPI_STATE(new_mpi, new_comm)
#else
        new_mpi=mpi
#endif
    ENDSUBROUTINE


    FUNCTION GET_SUB_ARRAY_INDEXES_MPI(Na, mpi) RESULT(RES)
        INTEGER, INTENT(IN) :: Na
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER:: RES(2)
        RES=GET_SUB_ARRAY_INDEXES_EXPLICIT(Na, mpi%me, mpi%comm_size)
    ENDFUNCTION

    FUNCTION GET_SUB_ARRAY_INDEXES_EXPLICIT(Na, Kp, Np) RESULT(RES)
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

        IF (I>Na) THEN
            Kp=-2
            RETURN
        ENDIF

#ifdef USE_MPI
        M=MODULO(Na, Np)
        M1=Np-M
        L=(Na-M)/Np
        IF (I<1) THEN
            Kp=-1
            RETURN
        ENDIF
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

    SUBROUTINE GATHER_COMPLEX_ARRAY_2D(A, mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(INOUT) ::A(1:, 1:)
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::send_count(0:mpi%comm_size-1), displ(0:mpi%comm_size-1)
        INTEGER :: I
        IF (mpi%comm_size==1) RETURN
#ifdef USE_MPI
        send_count=GET_SUB_ARRAYS_LENGTHS(SIZE(A,2), mpi%comm_size)
        send_count=send_count*SIZE(A,1) 
        displ(0)=0
        DO I=1, mpi%comm_size-1
            displ(I)=displ(I-1)+send_count(I-1)
        ENDDO
        CALL MPI_ALLGATHERV(MPI_IN_PLACE, send_count(mpi%me), COMPLEX_DP_MPI, A, &
            send_count, displ , COMPLEX_DP_MPI, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE


    SUBROUTINE GATHER_COMPLEX_ARRAY_NM(A, mpi, N, M)
        INTEGER, INTENT(IN) :: N, M
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(INOUT) ::A(1:N, 1:M)
#ifdef USE_MPI
        IF (mpi%comm_size==1) RETURN
        CALL GATHER_ARRAY(A, mpi)
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_N3(A, mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(INOUT) ::A(:, :, :)
#ifdef USE_MPI
        CALL GATHER_COMPLEX_ARRAY_NM(A, mpi, &
            PRODUCT(SHAPE(A))/SIZE(A,3), SIZE(A,3))
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_N4(A, mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(INOUT) ::A(:, :, :, :)
#ifdef USE_MPI
        CALL GATHER_COMPLEX_ARRAY_NM(A, mpi, &
            PRODUCT(SHAPE(A))/SIZE(A, 4), SIZE(A, 4))
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_N5(A, mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(INOUT) ::A(:, :,  :, :, :)
#ifdef USE_MPI
        CALL GATHER_COMPLEX_ARRAY_NM(A, mpi, &
            PRODUCT(SHAPE(A))/SIZE(A,5), SIZE(A,5))
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_N6(A, mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(INOUT) ::A(:, :, :,  :, :, :)
#ifdef USE_MPI
        CALL GATHER_COMPLEX_ARRAY_NM(A, mpi, &
            PRODUCT(SHAPE(A))/SIZE(A,6), SIZE(A,6))
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_N7(A, mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(INOUT) ::A(:, :, :, :, :, :, :)
#ifdef USE_MPI
        CALL GATHER_COMPLEX_ARRAY_NM(A, mpi, &
            PRODUCT(SHAPE(A))/SIZE(A,7), SIZE(A,7))
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_QUN_2D_ARRAY_AT_MASTER_NM(N_in, M_in, A_in, &
            M_out,  mpi, A_out)
        INTEGER, INTENT(IN) :: N_in, M_in
        COMPLEX(DP),INTENT(IN) ::A_in(N_in, M_in)
        INTEGER, INTENT(IN) ::  M_out
        COMPLEX(DP),INTENT(INOUT) ::A_out(N_in, M_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::recv_count(0:mpi%comm_size-1), displ(0:mpi%comm_size-1)
        INTEGER :: I
#ifdef USE_MPI
        IF (mpi%comm_size==1) THEN 
            A_out=A_in
            RETURN
        ENDIF
        IF (mpi%master) THEN
            recv_count=GET_SUB_ARRAYS_LENGTHS(M_out, mpi%comm_size)*N_in
            displ(0)=0
            DO I=1, mpi%comm_size-1
                displ(I)=displ(I-1)+recv_count(I-1)
            ENDDO
            CALL MPI_GATHERV(A_in, SIZE(A_in), COMPLEX_DP_MPI, A_out, &
                recv_count, displ , COMPLEX_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ELSE
            recv_count=-1
            displ=-1
            CALL MPI_GATHERV(A_in, SIZE(A_in), COMPLEX_DP_MPI, A_out, &
                recv_count, displ , COMPLEX_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ENDIF
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_REAL_QUN_2D_ARRAY_AT_MASTER_NM(N_in, M_in, A_in,  M_out,  mpi, A_out)
        INTEGER, INTENT(IN) :: N_in, M_in
        REAL(DP),INTENT(IN) ::A_in(N_in, M_in)
        INTEGER, INTENT(IN) ::  M_out
        REAL(DP),INTENT(INOUT) ::A_out(N_in, M_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::recv_count(0:mpi%comm_size-1), displ(0:mpi%comm_size-1)
        INTEGER :: I
#ifdef USE_MPI
        IF (mpi%comm_size==1) THEN 
            A_out=A_in
            RETURN
        ENDIF
        IF (mpi%master) THEN
            recv_count=GET_SUB_ARRAYS_LENGTHS(M_out, mpi%comm_size)*N_in
            displ(0)=0
            DO I=1, mpi%comm_size-1
                displ(I)=displ(I-1)+recv_count(I-1)
            ENDDO
            CALL MPI_GATHERV(A_in, SIZE(A_in), REAL_DP_MPI, A_out, &
                recv_count, displ , REAL_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ELSE
            recv_count=-1
            displ=-1
            CALL MPI_GATHERV(A_in, SIZE(A_in), REAL_DP_MPI, A_out, &
                recv_count, displ , REAL_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ENDIF
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_INTEGER_QUN_2D_ARRAY_AT_MASTER_NM(N_in, M_in, A_in,  M_out,  mpi, A_out)
        INTEGER, INTENT(IN) :: N_in, M_in
        INTEGER,INTENT(IN) ::A_in(N_in, M_in)
        INTEGER, INTENT(IN) ::  M_out
        INTEGER, INTENT(INOUT) ::A_out(N_in, M_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::recv_count(0:mpi%comm_size-1), displ(0:mpi%comm_size-1)
        INTEGER :: I
#ifdef USE_MPI
        IF (mpi%comm_size==1) THEN 
            A_out=A_in
            RETURN
        ENDIF
        IF (mpi%master) THEN
            recv_count=GET_SUB_ARRAYS_LENGTHS(M_out, mpi%comm_size)*N_in
            displ(0)=0
            DO I=1, mpi%comm_size-1
                displ(I)=displ(I-1)+recv_count(I-1)
            ENDDO
            CALL MPI_GATHERV(A_in, SIZE(A_in), INTEGER_MAIN_MPI, A_out, &
                recv_count, displ , INTEGER_MAIN_MPI, mpi%master_proc, mpi%comm, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ELSE
            recv_count=-1
            displ=-1
            CALL MPI_GATHERV(A_in, SIZE(A_in), INTEGER_MAIN_MPI, A_out, &
                recv_count, displ , INTEGER_MAIN_MPI, mpi%master_proc, mpi%comm, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ENDIF
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_QUN_ARRAY_N1_AT_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(IN) ::A_in(:)
        COMPLEX(DP),INTENT(INOUT) ::A_out( :)
        INTEGER :: N_in, M_in, M_out
#ifdef USE_MPI
        N_in=1
        M_in=SIZE(A_in,1)
        M_out=SIZE(A_out,1)
        IF (ANY(SHAPE(A_out)==0)) M_out=0
        CALL GATHER_COMPLEX_QUN_2D_ARRAY_AT_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_REAL_QUN_ARRAY_N1_AT_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP),INTENT(IN) ::A_in(:)
        REAL(DP),INTENT(INOUT) ::A_out( :)
        INTEGER :: N_in, M_in, M_out
#ifdef USE_MPI
        N_in=1
        M_in=SIZE(A_in,1)
        M_out=SIZE(A_out,1)
        IF (ANY(SHAPE(A_out)==0)) M_out=0
        CALL GATHER_REAL_QUN_2D_ARRAY_AT_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_QUN_ARRAY_N2_AT_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(IN) ::A_in(:,  :)
        COMPLEX(DP),INTENT(INOUT) ::A_out( :, :)
        INTEGER :: N_in, M_in, M_out
#ifdef USE_MPI
        N_in=SIZE(A_in,1)
        M_in=SIZE(A_in,2)
        M_out=SIZE(A_out,2)
        IF (ANY(SHAPE(A_out)==0)) M_out=0
        CALL GATHER_COMPLEX_QUN_2D_ARRAY_AT_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_QUN_ARRAY_N3_AT_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(IN) ::A_in(:, :,  :)
        COMPLEX(DP),INTENT(INOUT) ::A_out(:,  :, :)
        INTEGER :: N_in, M_in, M_out
        INTEGER :: IN_SHAPE(3)
#ifdef USE_MPI
        IN_SHAPE=SHAPE(A_in)
        N_in=PRODUCT(IN_SHAPE(1:2))

        M_in=SIZE(A_in,3)
        M_out=SIZE(A_out,3)
        IF (ANY(SHAPE(A_out)==0)) M_out=0
        CALL GATHER_COMPLEX_QUN_2D_ARRAY_AT_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_REAL_QUN_ARRAY_N3_AT_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP),INTENT(IN) ::A_in(:, :,  :)
        REAL(DP),INTENT(INOUT) ::A_out(:,  :, :)
        INTEGER :: N_in, M_in, M_out
        INTEGER :: IN_SHAPE(3)
#ifdef USE_MPI
        IN_SHAPE=SHAPE(A_in)
        N_in=PRODUCT(IN_SHAPE(1:2))

        M_in=SIZE(A_in,3)
        M_out=SIZE(A_out,3)
        IF (ANY(SHAPE(A_out)==0)) M_out=0
        CALL GATHER_REAL_QUN_2D_ARRAY_AT_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_INTEGER_QUN_ARRAY_N3_AT_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(IN) ::A_in(:, :,  :)
        INTEGER ,INTENT(INOUT) ::A_out(:,  :, :)
        INTEGER :: N_in, M_in, M_out
        INTEGER :: IN_SHAPE(3)
#ifdef USE_MPI
        IN_SHAPE=SHAPE(A_in)
        N_in=PRODUCT(IN_SHAPE(1:2))

        M_in=SIZE(A_in,3)
        M_out=SIZE(A_out,3)
        IF (ANY(SHAPE(A_out)==0)) M_out=0
        CALL GATHER_INTEGER_QUN_2D_ARRAY_AT_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE


    SUBROUTINE GATHER_COMPLEX_QUN_ARRAY_N4_AT_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(IN) ::A_in(:, :, :, :)
        COMPLEX(DP),INTENT(INOUT) ::A_out(:, :, :, :)
        INTEGER :: N_in, M_in, M_out
        INTEGER :: IN_SHAPE(4)
#ifdef USE_MPI
        IN_SHAPE=SHAPE(A_in)
        N_in=PRODUCT(IN_SHAPE(1:3))
        
        M_in=SIZE(A_in,4)
        M_out=SIZE(A_out,4)
        IF (ANY(SHAPE(A_out)==0)) M_out=0
        CALL GATHER_COMPLEX_QUN_2D_ARRAY_AT_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_QUN_ARRAY_N5_AT_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(IN) ::A_in(:, :, :, :, :)
        COMPLEX(DP),INTENT(OUT) ::A_out(:, :, :, :, :)
        INTEGER :: N_in, M_in, M_out
        INTEGER :: IN_SHAPE(5)
#ifdef USE_MPI
        IN_SHAPE=SHAPE(A_in)
        N_in=PRODUCT(IN_SHAPE(1:4))

        M_in=SIZE(A_in,5)
        M_out=SIZE(A_out,5)
        IF (ANY(SHAPE(A_out)==0)) M_out=0
        CALL GATHER_COMPLEX_QUN_2D_ARRAY_AT_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_QUN_ARRAY_N6_AT_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP),INTENT(IN) ::A_in(:, :, :, :, :, :)
        COMPLEX(DP),INTENT(OUT) ::A_out(:, :, :, :, :, :)
        INTEGER :: N_in, M_in, M_out
        INTEGER :: IN_SHAPE(6)
#ifdef USE_MPI
        IN_SHAPE=SHAPE(A_in)
        N_in=PRODUCT(IN_SHAPE(1:5))

        M_in=SIZE(A_in,6)
        M_out=SIZE(A_out,6)
        IF (ANY(SHAPE(A_out)==0)) M_out=0
        CALL GATHER_COMPLEX_QUN_2D_ARRAY_AT_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_QUN_ARRAY_N7_AT_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(IN) ::A_in(:, :, :, :, :, :, :)
        COMPLEX(DP), INTENT(OUT) ::A_out(:, :, :, :, :, :, :)
        INTEGER :: N_in, M_in, M_out
        INTEGER :: IN_SHAPE(7)
#ifdef USE_MPI

        IN_SHAPE=SHAPE(A_in)
        N_in=PRODUCT(IN_SHAPE(1:6))

        M_in=SIZE(A_in,7)
        M_out=SIZE(A_out,7)
        IF (ANY(SHAPE(A_out)==0)) M_out=0
        CALL GATHER_COMPLEX_QUN_2D_ARRAY_AT_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE
    
    SUBROUTINE SCATTER_REAL_QUN_ARRAY_N3_FROM_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(IN) ::A_in(:, :,  :)
        REAL(DP), INTENT(INOUT) ::A_out(:,  :, :)
        INTEGER :: N_in, M_in, M_out
        INTEGER :: IN_SHAPE(3)
#ifdef USE_MPI
        REAL(DP) :: A0(0,0)
        
        M_out=SIZE(A_out,3)
        IF (ANY(SHAPE(A_out)==0)) M_out=0

        IF (mpi%master) THEN
            IN_SHAPE=SHAPE(A_in)
            N_in=PRODUCT(IN_SHAPE(1:2))
            M_in=SIZE(A_in,3)
            CALL SCATTER_REAL_QUN_2D_ARRAY_FROM_MASTER_NM(&
                N_in, M_in, A_in,  M_out,  mpi, A_out)
        ELSE
            IN_SHAPE=SHAPE(A_out)
            N_in=PRODUCT(IN_SHAPE(1:2))
            M_in=0
            CALL SCATTER_REAL_QUN_2D_ARRAY_FROM_MASTER_NM(&
                N_in, M_in, A0,  M_out,  mpi, A_out)
        ENDIF

#else
        A_out=A_in
#endif
    ENDSUBROUTINE
    
    SUBROUTINE SCATTER_REAL_QUN_ARRAY_N1_FROM_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(IN) ::A_in(:)
        REAL(DP), INTENT(INOUT) ::A_out(:)
        INTEGER :: N_in, M_in, M_out
#ifdef USE_MPI
        N_in=1
        IF (mpi%master) THEN
            M_in=SIZE(A_in)
        ELSE
            M_in=0
        ENDIF

        M_out=SIZE(A_out)
        CALL SCATTER_REAL_QUN_2D_ARRAY_FROM_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE
    
    SUBROUTINE SCATTER_REAL_QUN_2D_ARRAY_FROM_MASTER_NM(N_in, M_in, A_in,  M_out,  mpi, A_out)
        INTEGER, INTENT(IN) :: N_in, M_in
        REAL(DP),INTENT(IN) ::A_in(N_in, M_in)
        INTEGER, INTENT(IN) ::  M_out
        REAL(DP),INTENT(INOUT) ::A_out(N_in, M_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::send_count(0:mpi%comm_size-1), displ(0:mpi%comm_size-1)
        INTEGER :: I
#ifdef USE_MPI
        IF (mpi%comm_size==1) THEN 
            A_out=A_in
            RETURN
        ENDIF
        IF (mpi%master) THEN
            send_count=GET_SUB_ARRAYS_LENGTHS(M_in, mpi%comm_size)*N_in
            displ(0)=0
            DO I=1, mpi%comm_size-1
                displ(I)=displ(I-1)+send_count(I-1)
            ENDDO
            CALL MPI_SCATTERV(A_in, send_count, displ, REAL_DP_MPI, A_out, &
                SIZE(A_out),  REAL_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ELSE
            send_count=-1
            displ=-1
            CALL MPI_SCATTERV(A_in, send_count, displ, REAL_DP_MPI, A_out, &
                SIZE(A_out), REAL_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ENDIF
#else
        A_out=A_in
#endif
    ENDSUBROUTINE
    
    SUBROUTINE SCATTER_INTEGER_QUN_ARRAY_N3_FROM_MASTER(A_in, mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(IN) ::A_in(:, :,  :)
        INTEGER, INTENT(INOUT) ::A_out(:,  :, :)
        INTEGER :: N_in, M_in, M_out
        INTEGER :: IN_SHAPE(3)
#ifdef USE_MPI
        IF (mpi%master) THEN
            IN_SHAPE=SHAPE(A_in)
            N_in=PRODUCT(IN_SHAPE(1:2))
            M_in=SIZE(A_in,3)
        ELSE
            IN_SHAPE=SHAPE(A_out)
            N_in=PRODUCT(IN_SHAPE(1:2))
            M_in=0
        ENDIF

        M_out=SIZE(A_out,3)
        IF (ANY(SHAPE(A_out)==0)) M_out=0
        CALL SCATTER_INTEGER_QUN_2D_ARRAY_FROM_MASTER_NM(&
            N_in, M_in, A_in,  M_out,  mpi, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE
    
    SUBROUTINE SCATTER_INTEGER_QUN_2D_ARRAY_FROM_MASTER_NM(N_in, M_in, A_in,  M_out,  mpi, A_out)
        INTEGER, INTENT(IN) :: N_in, M_in
        INTEGER, INTENT(IN) ::A_in(N_in, M_in)
        INTEGER, INTENT(IN) ::  M_out
        INTEGER, INTENT(INOUT) ::A_out(N_in, M_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::send_count(0:mpi%comm_size-1), displ(0:mpi%comm_size-1)
        INTEGER :: I
#ifdef USE_MPI
        IF (mpi%comm_size==1) THEN 
            A_out=A_in
            RETURN
        ENDIF
        IF (mpi%master) THEN
            send_count=GET_SUB_ARRAYS_LENGTHS(M_in, mpi%comm_size)*N_in
            displ(0)=0
            DO I=1, mpi%comm_size-1
                displ(I)=displ(I-1)+send_count(I-1)
            ENDDO
            CALL MPI_SCATTERV(A_in, send_count, displ, INTEGER_MAIN_MPI, A_out, &
                SIZE(A_out),  INTEGER_MAIN_MPI, mpi%master_proc, mpi%comm, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ELSE
            send_count=-1
            displ=-1
            CALL MPI_SCATTERV(A_in, send_count, displ, INTEGER_MAIN_MPI, A_out, &
                SIZE(A_out), INTEGER_MAIN_MPI, mpi%master_proc, mpi%comm, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ENDIF
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_INTEGER_ARRAY_2D(A, mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(INOUT) ::A(1:, 1:)
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::send_count(0:mpi%comm_size-1), displ(0:mpi%comm_size-1)
        INTEGER :: I
#ifdef USE_MPI
        IF (mpi%comm_size==1) RETURN
        send_count=GET_SUB_ARRAYS_LENGTHS(SIZE(A,2), mpi%comm_size)
        send_count=send_count*SIZE(A,1) 
        displ(0)=0
        DO I=1, mpi%comm_size-1
            displ(I)=displ(I-1)+send_count(I-1)
        ENDDO
        CALL MPI_ALLGATHERV(MPI_IN_PLACE, send_count(mpi%me), INTEGER_MAIN_MPI, A, &
            send_count, displ , INTEGER_MAIN_MPI, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_COMPLEX_ARRAY_1D(A, mpi)
        COMPLEX(DP),INTENT(INOUT) ::A(1:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::send_count(0:mpi%comm_size-1), displ(0:mpi%comm_size-1)
        INTEGER :: I
#ifdef USE_MPI
        IF (mpi%comm_size==1) RETURN
        send_count=GET_SUB_ARRAYS_LENGTHS(SIZE(A), mpi%comm_size)
        displ(0)=0
        DO I=1, mpi%comm_size-1
            displ(I)=displ(I-1)+send_count(I-1)
        ENDDO
        CALL MPI_ALLGATHERV(MPI_IN_PLACE, send_count(mpi%me), COMPLEX_DP_MPI, A, &
            send_count, displ , COMPLEX_DP_MPI, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_REAL_ARRAY_1D(A, mpi)
        REAL(DP),INTENT(INOUT) ::A(1:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER ::send_count(0:mpi%comm_size-1), displ(0:mpi%comm_size-1)
        INTEGER :: I
#ifdef USE_MPI
        IF (mpi%comm_size==1) RETURN
        send_count=GET_SUB_ARRAYS_LENGTHS(SIZE(A), mpi%comm_size)
        displ(0)=0
        DO I=1, mpi%comm_size-1
            displ(I)=displ(I-1)+send_count(I-1)
        ENDDO
        CALL MPI_ALLGATHERV(MPI_IN_PLACE, send_count(mpi%me), REAL_DP_MPI, A, &
            send_count, displ , REAL_DP_MPI, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GATHER_AT_MASTER_REAL(X, mpi, Y)
        REAL(DP), INTENT(INOUT) :: X
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifndef USE_MPI
        REAL(DP), INTENT(OUT) :: Y(1)
        Y=X
#else
        REAL(DP), INTENT(OUT) :: Y(mpi%comm_size)
        REAL(DP) :: X0(1)
        INTEGER(MPI_CTL_KIND) ::  IERROR
        IF (mpi%comm_size==1) THEN
            Y=X
            RETURN
        ENDIF
        X0=X
        CALL MPI_GATHER(X0, 1, REAL_DP_MPI, Y, 1, &
            REAL_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
#endif
    ENDSUBROUTINE


    SUBROUTINE GATHER_AT_MASTER_INT(X, mpi, Y)
        INTEGER, INTENT(INOUT) :: X
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifndef USE_MPI
        INTEGER, INTENT(OUT) :: Y(1)
        Y=X
#else
        INTEGER, INTENT(OUT) :: Y(mpi%comm_size)
        INTEGER :: X0(1)
        INTEGER(MPI_CTL_KIND) ::  IERROR
        IF (mpi%comm_size==1) THEN
            Y=X
            RETURN
        ENDIF
        X0=X
        CALL MPI_GATHER(X0, 1, INTEGER_MAIN_MPI, Y, 1, &
            INTEGER_MAIN_MPI, mpi%master_proc, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
#endif
    ENDSUBROUTINE


    SUBROUTINE GET_SUM_INT_COMM(v, comm)
        INTEGER, INTENT(INOUT) :: v
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER :: TMP(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        TMP(1)=v
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, TMP, 1, INTEGER_MAIN_MPI, MPI_SUM, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        v=TMP(1)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_SUM_INT_1D_COMM(v, comm)
        INTEGER, INTENT(INOUT) :: v(:)
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, v, SIZE(v), INTEGER_MAIN_MPI, MPI_SUM, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_SUM_REAL_COMM(v, comm)
        REAL(DP), INTENT(INOUT) :: v
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        REAL(DP) :: TMP(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        TMP(1)=v
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, TMP, 1, REAL_DP_MPI, MPI_SUM, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        v=TMP(1)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_SUM_COMPLEX_COMM(v, comm)
        COMPLEX(DP), INTENT(INOUT) :: v
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        COMPLEX(DP) :: TMP(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        TMP(1)=v
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, TMP, 1, COMPLEX_DP_MPI, MPI_SUM, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        v=TMP(1)
#endif
    ENDSUBROUTINE


    SUBROUTINE GET_SUM_INT(v, mpi)
        INTEGER, INTENT(INOUT) :: v
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        IF (mpi%comm_size==1) RETURN
        CALL GET_SUM_INT_COMM(v,mpi%comm)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_SUM_INT_1D(v, mpi)
        INTEGER, INTENT(INOUT) :: v(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        IF (mpi%comm_size==1) RETURN
        CALL GET_SUM_INT_1D_COMM(v,mpi%comm)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_SUM_REAL(v, mpi)
        REAL(DP), INTENT(INOUT) :: v
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        IF (mpi%comm_size==1) RETURN
        CALL GET_SUM_REAL_COMM(v,mpi%comm)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_SUM_COMPLEX(v, mpi)
        COMPLEX(DP), INTENT(INOUT) :: v
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        IF (mpi%comm_size==1) RETURN
        CALL GET_SUM_COMPLEX_COMM(v,mpi%comm)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_SUM_REAL_AT_MASTER(v, mpi)
        REAL(DP), INTENT(INOUT) :: v
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        REAL(DP) :: u(1), v1(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (mpi%comm_size==1) RETURN
        v1=v
        CALL MPI_REDUCE(v1, u, 1, REAL_DP_MPI, MPI_SUM, mpi%master_proc, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        IF (mpi%master) v=u(1)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_SUM_REAL_ARRAY_AT_MASTER(v, mpi)
        REAL(DP), INTENT(INOUT) :: v(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        REAL(DP) :: u(SIZE(v))
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (mpi%comm_size==1) RETURN
        CALL MPI_REDUCE(v, u, SIZE(v), REAL_DP_MPI, MPI_SUM, mpi%master_proc, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        IF (mpi%master) v=u
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_SUM_REAL_ARRAY3_AT_MASTER(v, mpi)
        REAL(DP), INTENT(INOUT) :: v(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        REAL(DP) :: u(SIZE(v,1), SIZE(v,2), SIZE(v,3))
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (mpi%comm_size==1) RETURN
        CALL MPI_REDUCE(v, u, SIZE(v), REAL_DP_MPI, MPI_SUM, mpi%master_proc, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        IF (mpi%master) v=u
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_SUM_REAL_ARRAY2_AT_MASTER(v, mpi)
        REAL(DP), INTENT(INOUT) :: v(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        REAL(DP) :: u(SIZE(v,1), SIZE(v,2))
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (mpi%comm_size==1) RETURN
        CALL MPI_REDUCE(v, u, SIZE(v), REAL_DP_MPI, MPI_SUM, mpi%master_proc, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        IF (mpi%master) v=u
#endif
    ENDSUBROUTINE



    SUBROUTINE GET_MAX_INT(v, comm)
        INTEGER, INTENT(INOUT) :: v
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER :: TMP(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        IF (comm==MPI_COMM_SELF) RETURN
        TMP(1)=v
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, TMP, 1, INTEGER_MAIN_MPI, MPI_MAX, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        v=TMP(1)
#endif
    ENDSUBROUTINE
    SUBROUTINE GET_MIN_INT(v, comm)
        INTEGER, INTENT(INOUT) :: v
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER :: TMP(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        IF (comm==MPI_COMM_SELF) RETURN
        TMP(1)=v
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, TMP, 1, INTEGER_MAIN_MPI, MPI_MIN, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        v=TMP(1)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_ARRAY_MIN_INTEGER(A, comm)
        INTEGER, INTENT(INOUT) :: A(:)
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        IF (comm==MPI_COMM_SELF) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), INTEGER_MAIN_MPI, MPI_MIN, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_ARRAY_MAX_INTEGER(A, comm)
        INTEGER, INTENT(INOUT) :: A(:)
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        IF (comm==MPI_COMM_SELF) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), INTEGER_MAIN_MPI, MPI_MAX, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

   SUBROUTINE GET_MAX_REAL(v, comm)
        REAL(DP), INTENT(INOUT) :: v
        INTEGER(MPI_CTL_KIND), INTENT(IN) :: comm
#ifdef USE_MPI
        REAL(DP) :: TMP(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        IF (comm==MPI_COMM_SELF) RETURN
        TMP(1)=v
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, TMP, 1, REAL_DP_MPI, MPI_MAX, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        v=TMP(1)
#endif
    ENDSUBROUTINE

   SUBROUTINE GET_MIN_REAL(v, comm)
        REAL(DP), INTENT(INOUT) :: v
        INTEGER(MPI_CTL_KIND), INTENT(IN) :: comm
#ifdef USE_MPI
        REAL(DP) :: TMP(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        IF (comm==MPI_COMM_SELF) RETURN
        TMP(1)=v
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, TMP, 1, REAL_DP_MPI, MPI_MIN, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        v=TMP(1)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_ARRAY_MIN_REAL(A, comm)
        REAL(DP), INTENT(INOUT) :: A(:)
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        IF (comm==MPI_COMM_SELF) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), REAL_DP_MPI, MPI_MIN, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_ARRAY_MAX_REAL(A, comm)
        REAL(DP), INTENT(INOUT) :: A(:)
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        IF (comm==MPI_COMM_SELF) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), REAL_DP_MPI, MPI_MAX, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_AND(v, comm)
        LOGICAL, INTENT(INOUT) :: v
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        LOGICAL :: TMP(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        TMP(1)=v
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, TMP, 1, MPI_LOGICAL, MPI_LAND, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        v=TMP(1)
#endif
    ENDSUBROUTINE
    SUBROUTINE GET_ARRAY_SUM_INTEGER(A, comm)
        INTEGER, INTENT(INOUT) :: A(:)
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), INTEGER_MAIN_MPI, MPI_SUM, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE
    SUBROUTINE GET_ARRAY_SUM_DOUBLE(A, comm)
        REAL(DP), INTENT(INOUT) :: A(:)
        INTEGER(MPI_CTL_KIND) , INTENT(IN) :: comm
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), REAL_DP_MPI, MPI_SUM, comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE
    SUBROUTINE GET_ARRAY_SUM_COMPLEX(A, mpi)
        COMPLEX(DP), INTENT(INOUT) :: A(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), COMPLEX_DP_MPI, MPI_SUM,mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_ARRAY_SUM_COMPLEX2(A, mpi)
        COMPLEX(DP), INTENT(INOUT) :: A(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), COMPLEX_DP_MPI, MPI_SUM, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_ARRAY_SUM_ASYNC_COMPLEX2(A, mpi, req)
        COMPLEX(DP), INTENT(INOUT) :: A(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(MPI_CTL_KIND), INTENT(OUT) :: req
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        CALL MPI_IALLREDUCE(MPI_IN_PLACE, A, SIZE(A), COMPLEX_DP_MPI, MPI_SUM, mpi%comm, req,  IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_ARRAY_SUM_COMPLEX3(A, mpi)
        COMPLEX(DP), INTENT(INOUT) :: A(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (mpi%comm_size==1) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), COMPLEX_DP_MPI, MPI_SUM, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_ARRAY_SUM_REAL1(A, mpi)
        REAL(DP), INTENT(INOUT) :: A(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (mpi%comm_size==1) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), REAL_DP_MPI, MPI_SUM, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_ARRAY_SUM_REAL3(A, mpi)
        REAL(DP), INTENT(INOUT) :: A(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (mpi%comm_size==1) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), REAL_DP_MPI, MPI_SUM, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE GET_ARRAY_SUM_COMPLEX4(A, mpi)
        COMPLEX(DP), INTENT(INOUT) :: A(:, :, :, :)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (mpi%comm_size==1) RETURN
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, A, SIZE(A), COMPLEX_DP_MPI, MPI_SUM, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE B_CAST_INTEGER_SCALAR(M, mpi, root)
        INTEGER, INTENT(INOUT) :: M
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER :: M1(1)
        IF (mpi%comm_size==1) RETURN
        M1=M
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(M1, 1, INTEGER_MAIN_MPI, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(M1, 1, INTEGER_MAIN_MPI, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        M=M1(1)
#endif
    ENDSUBROUTINE

    SUBROUTINE B_CAST_LOGICAL_SCALAR(M, mpi, root)
        LOGICAL, INTENT(INOUT) :: M
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        LOGICAL :: M1(1)
        IF (mpi%comm_size==1) RETURN
        M1=M
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(M1, 1, MPI_LOGICAL, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(M1, 1, MPI_LOGICAL, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        M=M1(1)
#endif
    ENDSUBROUTINE

    SUBROUTINE B_CAST_INTEGER_VECTOR(M, mpi, root)
        INTEGER, INTENT(INOUT) :: M(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        IF (mpi%comm_size==1) RETURN
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(M, SIZE(M), INTEGER_MAIN_MPI, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(M, SIZE(M), INTEGER_MAIN_MPI, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE
    
    SUBROUTINE B_CAST_INTEGER_3(M, mpi, root)
        INTEGER, INTENT(INOUT) :: M(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        IF (mpi%comm_size==1) RETURN
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(M, SIZE(M), INTEGER_MAIN_MPI, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(M, SIZE(M), INTEGER_MAIN_MPI, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE B_CAST_BYTE_VECTOR(M, mpi, root)
        INTEGER(KIND=c_int8_t), INTENT(INOUT) :: M(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        IF (mpi%comm_size==1) RETURN
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(M, SIZE(M), INTEGER_8_MPI, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(M, SIZE(M), INTEGER_8_MPI, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE B_CAST_COMPLEX_SCALAR(X, mpi, root)
        COMPLEX(DP), INTENT(INOUT) :: X
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        COMPLEX(DP) :: X1(1)
        IF (mpi%comm_size==1) RETURN
        X1=X
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(X1, 1, COMPLEX_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(X1, 1, COMPLEX_DP_MPI, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        X=X1(1)
#endif
    ENDSUBROUTINE

    SUBROUTINE B_CAST_COMPLEX_VECTOR(X, mpi, root)
        COMPLEX(DP), INTENT(INOUT) :: X(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        IF (mpi%comm_size==1) RETURN
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(X, SIZE(X), COMPLEX_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(X, SIZE(X), COMPLEX_DP_MPI, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE B_CAST_COMPLEX_ARRAY_2D(X, mpi, root)
        COMPLEX(DP), INTENT(INOUT) :: X(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        IF (mpi%comm_size==1) RETURN
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(X, SIZE(X), COMPLEX_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(X, SIZE(X), COMPLEX_DP_MPI, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE B_CAST_REAL_SCALAR(X, mpi, root)
        REAL(DP), INTENT(INOUT) :: X
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        REAL(DP) :: X1(1)
        IF (mpi%comm_size==1) RETURN
        X1=X
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(X1, 1, REAL_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(X1, 1, REAL_DP_MPI, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        X=X1(1)
#endif
    ENDSUBROUTINE

    SUBROUTINE B_CAST_REAL_VECTOR(X, mpi, root)
        REAL(DP), INTENT(INOUT) :: X(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        IF (mpi%comm_size==1) RETURN
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(X, SIZE(X), REAL_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(X, SIZE(X), REAL_DP_MPI, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE B_CAST_REAL_ARRAY3(X, mpi, root)
        REAL(DP), INTENT(INOUT) :: X(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        IF (mpi%comm_size==1) RETURN
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(X, SIZE(X), REAL_DP_MPI, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(X, SIZE(X), REAL_DP_MPI, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE B_CAST_STRING_SCALAR(STR, mpi, root)
        CHARACTER(len=:), ALLOCATABLE, INTENT(INOUT) :: STR
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, OPTIONAL, INTENT(IN) :: root
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        INTEGER :: N
        IF (mpi%comm_size==1) RETURN
        IF (mpi%master) N=LEN(STR)
        CALL BROADCAST(N, mpi)
        IF (.NOT. mpi%master) THEN
            IF (ALLOCATED(STR)) DEALLOCATE(STR)
            ALLOCATE(CHARACTER(len=N):: STR)
        ENDIF
        
        IF (.NOT. PRESENT(root)) THEN
            CALL MPI_BCAST(STR, N, MPI_CHARACTER, mpi%master_proc, mpi%comm, IERROR)
        ELSE
            CALL MPI_BCAST(STR, N, MPI_CHARACTER, root, mpi%comm, IERROR)
        ENDIF
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_GEMMIE()
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND):: IERROR
        IF (.NOT. MPI_IS_INITIALIZED) THEN
            CALL FINALIZE_LOGGER()
            RETURN
        ENDIF
        CALL BARRIER()
        CALL MPI_FINALIZE(IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#endif
        CALL FINALIZE_LOGGER()
    ENDSUBROUTINE


    SUBROUTINE CHECK_AG_K(mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        INTEGER :: min_ak, max_ak
        min_ak=AG_K
        max_ak=AG_K
        CALL GET_MIN(min_ak, mpi%comm)
        CALL GET_MAX(max_ak, mpi%comm)
        IF (min_ak/=max_ak) CALL PRINTF_LOG("AG_K", [min_ak, max_ak])
#endif
    ENDSUBROUTINE

    SUBROUTINE DETACH_BUFF()
#ifdef USE_MPI
        INTEGER :: BUF_LEN, BUF(1)
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (ALLOCATED(BSEND_BUFF)) THEN
            CALL MPI_BUFFER_DETACH(BUF, BUF_LEN, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            DEALLOCATE(BSEND_BUFF)
            BSEND_BUFF_SIZE=0
        ENDIF
#endif
    ENDSUBROUTINE

    SUBROUTINE PREPARE_BUF_1(loc_len, tot_len, global_shifts, Irecv, mpi, N, D_type)
        INTEGER, INTENT(IN) :: loc_len, tot_len
        INTEGER, INTENT(IN) :: global_shifts(0:)
        INTEGER, INTENT(IN) :: Irecv(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(IN) :: N
        INTEGER(MPI_CTL_KIND), INTENT(IN) :: D_type
#ifdef USE_MPI
        INTEGER :: loc_shift, II_a, II(2), I
        INTEGER :: chunk
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER :: msg_size, max_buff_size
        loc_shift=0
        II_a=global_shifts(mpi%me)
        max_buff_size=MIN_BUFF_SIZE
        IF (ALL(Irecv>=0)) THEN
            DO I=Irecv(1), Irecv(2)
                II=GET_SUB_ARRAY_INDEXES(tot_len, I, mpi%comm_size)
                chunk=MIN(II(2)-II_a, loc_len-loc_shift)
                IF (chunk > 0 ) THEN
                    CALL MPI_PACK_SIZE(chunk*N, D_type, mpi%comm, msg_size, IERROR)
                    CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
                    max_buff_size=max_buff_size+msg_size+MPI_BSEND_OVERHEAD
                ENDIF
                loc_shift=loc_shift+chunk
                II_a=II_a+chunk
            ENDDO
            IF (max_buff_size>BSEND_BUFF_SIZE) THEN
                CALL DETACH_BUFF()
                BSEND_BUFF_SIZE=max_buff_size
                ALLOCATE(BSEND_BUFF(max_buff_size))
                CALL MPI_BUFFER_ATTACH(BSEND_BUFF, BSEND_BUFF_SIZE, IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            ENDIF
        ENDIF
#endif
    ENDSUBROUTINE

    SUBROUTINE PREPARE_BUF_2(loc_len, tot_len, global_shifts, Irecv, mpi, N, D_type)
        INTEGER, INTENT(IN) :: loc_len, tot_len
        INTEGER, INTENT(IN) :: global_shifts(0:)
        INTEGER, INTENT(IN) :: Irecv(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(IN) :: N
        INTEGER(MPI_CTL_KIND), INTENT(IN) :: D_type
#ifdef USE_MPI
        INTEGER :: loc_shift, II_b(2),  I
        INTEGER :: chunk
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER :: msg_size, max_buff_size
        loc_shift=0
        II_b=GET_SUB_ARRAY_INDEXES(tot_len, mpi%me, mpi%comm_size)-1
        max_buff_size=MIN_BUFF_SIZE
        
       
        IF (ALL(Irecv>=0)) THEN
            DO I=Irecv(1), Irecv(2)
                chunk=MIN(global_shifts(I+1)-II_b(1), loc_len-loc_shift)
                IF (chunk > 0 ) THEN
                    CALL MPI_PACK_SIZE(chunk*N, D_type, mpi%comm, msg_size, IERROR)
                    CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
                    max_buff_size=max_buff_size+msg_size+MPI_BSEND_OVERHEAD
                ENDIF
                loc_shift=loc_shift+chunk
                II_b(1)=global_shifts(I+1)
            ENDDO
            IF (max_buff_size>BSEND_BUFF_SIZE) THEN
                CALL DETACH_BUFF()
                BSEND_BUFF_SIZE=max_buff_size
                ALLOCATE(BSEND_BUFF(max_buff_size))
                CALL MPI_BUFFER_ATTACH(BSEND_BUFF, BSEND_BUFF_SIZE, IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            ENDIF
        ENDIF
#endif
    ENDSUBROUTINE


    SUBROUTINE REDISTRIBUTE_TO_QUASI_UNIFORM_INT16_ARRAY(A, loc_len, mpi, global_shifts, B, loc_len_B, IS_EMPTY)
        USE ARRAYS_UTILITIES
        INTEGER(COORDS_KIND), INTENT(IN) :: A(:,0:)
        INTEGER, INTENT(IN) :: loc_len
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(OUT) :: global_shifts(0: mpi%comm_size)
        INTEGER(COORDS_KIND), INTENT(INOUT) :: B(:, 0:)
        INTEGER, INTENT(OUT) :: loc_len_B
        LOGICAL, INTENT(OUT) :: IS_EMPTY
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND)  :: REQUESTS_SENDER(mpi%comm_size)

        INTEGER :: I_req_send, I_req_recv
        INTEGER :: loc_lengths(0: mpi%comm_size-1)
        INTEGER :: I, tot_len 
        INTEGER :: II(2), II_b(2), II_a
        INTEGER (MPI_CTL_KIND) :: Isend(2), Irecv(2)
        INTEGER ::  chunk, loc_shift

        loc_lengths(mpi%me)=loc_len
#ifdef print_wait
        PRINT*, mpi%me, "||", "allgather  before", AG_K
#endif

        CALL MPI_ALLGATHER(MPI_IN_PLACE, MPI_ONE, INTEGER_MAIN_MPI, loc_lengths, &
            MPI_ONE, INTEGER_MAIN_MPI, mpi%comm, IERROR)

        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        AG_K=AG_K+1
#ifdef print_wait
        CALL PRINTF_LOG("ALLGATHER DONE", loc_lengths)
#endif

        global_shifts(0)=0
        DO I=1, mpi%comm_size
            global_shifts(I)=global_shifts(I-1)+loc_lengths(I-1)
        ENDDO


        tot_len=global_shifts(mpi%comm_size)
        IS_EMPTY= (tot_len==0)

        IF ( ALL(loc_lengths==loc_len) ) THEN
            loc_len_B=loc_len
            IF (loc_len >0 ) THEN
                B(:,0:loc_len-1)=A(:, 0:loc_len-1)
            ENDIF
            RETURN
        ENDIF

        I_req_send=0


        Irecv(1)=GET_PROCESS_BY_INDEX(tot_len, global_shifts(mpi%me)+1, mpi%comm_size)
        Irecv(2)=GET_PROCESS_BY_INDEX(tot_len, global_shifts(mpi%me+1), mpi%comm_size)
        
        CALL PREPARE_BUF_1(loc_len, tot_len, global_shifts, Irecv, mpi, 4, INTEGER_16_MPI)

        loc_shift=0
        II_a=global_shifts(mpi%me)
        IF (ALL(Irecv>=0)) THEN
            DO I=Irecv(1), Irecv(2)

                II=GET_SUB_ARRAY_INDEXES(tot_len, I, mpi%comm_size)
                chunk=MIN(II(2)-II_a, loc_len-loc_shift)
                IF (chunk > 0 ) THEN
                    I_req_send=I_req_send+1
#ifdef print_wait
        PRINT*, mpi%me, "||", "cells send to ", I, chunk
#endif
                    CALL MPI_IBSEND(A(:, loc_shift : loc_shift+chunk-1), 4*chunk, INTEGER_16_MPI,&
                        & I, CELLS_LIST, mpi%comm, REQUESTS_SENDER(I_req_send), IERROR)
                    CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__, mpi)
                ENDIF
                loc_shift=loc_shift+chunk
                II_a=II_a+chunk

            ENDDO
        ENDIF

        II_b=GET_SUB_ARRAY_INDEXES(tot_len, mpi%me, mpi%comm_size)-1
        loc_len_B=II_b(2)-II_b(1)+1
        Isend=GET_PROCS2(global_shifts, II_b)
        I_req_recv=0
        loc_shift=0
        DO I=Isend(1), Isend(2)
            chunk=MIN(global_shifts(I+1)-II_b(1), loc_len_B-loc_shift)
            IF (chunk > 0 ) THEN 
#ifdef print_wait
        PRINT*, mpi%me, "||", "cells reqvs from ", I, chunk
#endif
                CALL MPI_RECV(B(:,loc_shift : loc_shift+chunk -1 ), 4*chunk, INTEGER_16_MPI,&
                    & I, CELLS_LIST, mpi%comm, MPI_STATUS_IGNORE, IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            ENDIF
            loc_shift=loc_shift+chunk
            II_b(1)=global_shifts(I+1)
        ENDDO

        CALL WAIT_SENDERS(mpi,REQUESTS_SENDER, I_req_send)

#else
        IS_EMPTY= (loc_len==0)
        IF (.NOT. IS_EMPTY ) THEN
            B(:, 0:loc_len-1)=A(:, 0:loc_len-1)
        ENDIF
        loc_len_B=loc_len
        global_shifts=[0, loc_len]
#endif
    ENDSUBROUTINE

    SUBROUTINE REDISTRIBUTE_FROM_QUASI_UNIFORM_ARRAY_COMPLEX( A, global_shifts, mpi, B,&
           I_req_send, REQUESTS_SENDER )
        COMPLEX(DP), INTENT(IN) :: A(:, 0:)
        INTEGER, INTENT(IN) :: global_shifts(0:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: B(:, 0:)
        INTEGER(MPI_CTL_KIND), INTENT(OUT)  :: REQUESTS_SENDER(mpi%comm_size)
        INTEGER, INTENT(OUT) :: I_req_send
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER :: I_req_recv
        INTEGER :: I, tot_len, loc_len 
        INTEGER :: II(2), II_b(2), II_a
        INTEGER(MPI_CTL_KIND) :: Isend(2), Irecv(2)
        INTEGER::  chunk, loc_shift
        INTEGER :: loc_len_B
        INTEGER :: N1


        N1=SIZE( A, 1)
        tot_len=global_shifts(mpi%comm_size)
        loc_len=global_shifts(mpi%me+1)-global_shifts(mpi%me)
        
        IF ( ALL((global_shifts(1:mpi%comm_size)-global_shifts(0:mpi%comm_size-1))==loc_len) ) THEN
            IF (loc_len /=0 ) THEN
                B(1:SIZE(A,1),0:global_shifts(1)-1)=A(:,0:global_shifts(1)-1)
            ENDIF
            I_req_send=-1

            RETURN
        ENDIF

        II_b=GET_SUB_ARRAY_INDEXES(tot_len, mpi%me, mpi%comm_size)-1
        loc_len_B=II_b(2)-II_b(1)+1
        Isend=GET_PROCS2(global_shifts, II_b)

        CALL PREPARE_BUF_2(loc_len_B, tot_len, global_shifts, Isend, mpi, N1, COMPLEX_DP_MPI)

        loc_shift=0
        I_req_send=0
        IF (ALL(Isend>=0)) THEN
            DO I=Isend(1), Isend(2)
                chunk=MIN(global_shifts(I+1)-II_b(1), loc_len_B-loc_shift)
                IF (chunk>0) THEN
                    I_req_send=I_req_send+1
#ifdef print_wait
        PRINT*, mpi%me, "||", "data send to ", I, chunk
#endif
                    CALL MPI_IBSEND(A(:,loc_shift : loc_shift+chunk -1 ), chunk*N1, COMPLEX_DP_MPI,&
                        & I, CELLS_DATA, mpi%comm, REQUESTS_SENDER(I_req_send), IERROR)
                    CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
                ENDIF
                loc_shift=loc_shift+chunk
                II_b(1)=global_shifts(I+1)
            ENDDO
        ENDIF

        Irecv(1)=GET_PROCESS_BY_INDEX(tot_len, global_shifts(mpi%me)+1, mpi%comm_size)
        Irecv(2)=GET_PROCESS_BY_INDEX(tot_len, global_shifts(mpi%me+1), mpi%comm_size)
        loc_shift=0
        II_a=global_shifts(mpi%me)

        I_req_recv=0

        IF (ALL(Irecv>=0)) THEN
            DO I=Irecv(1), Irecv(2)

                II=GET_SUB_ARRAY_INDEXES(tot_len, I, mpi%comm_size)

                chunk=MIN(II(2)-II_a, loc_len-loc_shift)
                IF (chunk > 0)  THEN
#ifdef print_wait
        PRINT*, mpi%me, "||", "data recv from ", I, chunk
#endif
                    CALL MPI_RECV(B(:, loc_shift : loc_shift+chunk-1), chunk*N1, COMPLEX_DP_MPI,&
                        & I, CELLS_DATA, mpi%comm, MPI_STATUS_IGNORE, IERROR)
                    CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
                ENDIF
                loc_shift=loc_shift+chunk
                II_a=II_a+chunk

            ENDDO
        ENDIF

        CALL WAIT_SENDERS(mpi,REQUESTS_SENDER, I_req_send)
#else
        B(1:SIZE(A,1),0:global_shifts(1)-1)=A(:,0:global_shifts(1)-1)
#endif
    ENDSUBROUTINE

    SUBROUTINE WAIT_SENDERS(mpi, send_requests, N)
        INTEGER, INTENT(INOUT) :: N
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER(MPI_CTL_KIND)  :: send_requests(mpi%comm_size)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (N>0) THEN
#ifdef print_wait
        PRINT*, mpi%me, "||", "wait senders before"
#endif
            CALL MPI_WAITALL(N ,&
                send_requests(1:N), MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
#ifdef print_wait
        PRINT*, mpi%me, "||", "wait senders after"
#endif
        ENDIF
#endif
        N=-1
    ENDSUBROUTINE

    SUBROUTINE WAIT_FOR_ASYNC(N, reqs)
        INTEGER, INTENT(IN) :: N
        INTEGER(MPI_CTL_KIND)  :: reqs(N)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        IF (N>0) THEN
            CALL MPI_WAITALL(N , reqs, MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ENDIF
#endif
    ENDSUBROUTINE


    FUNCTION GET_PROCS2(borders, II) RESULT(RES)
        INTEGER, INTENT(IN):: borders(0:)
        INTEGER, INTENT(IN)::II(2)
        INTEGER::RES(2)
        RES(1)=MAXLOC(-DIM(II(1), borders - 1), 1) - 2
        RES(2)=MAXLOC(-DIM(II(2), borders - 1), 1) - 2
    ENDFUNCTION





    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_S(A_in, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A_in (:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI

        COMPLEX(DP) :: A_tmp(SIZE(A_in,2)*SIZE(A_in,1))
        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_W(A_in, mpi, A_tmp, A_out)        
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_S_3(A_in, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A_in (:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:)
#ifdef USE_MPI
        COMPLEX(DP) :: A_tmp(SIZE(A_in))
        INTEGER :: N_in, M_in, N_out, M_out, L


        L=SIZE(A_in,1)
        N_in=SIZE(A_in,2)
        M_in=SIZE(A_in,3)

        N_out=SIZE(A_out,2)
        M_out=SIZE(A_out,3)

        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(L, N_in, M_in, A_in,&
            mpi, A_tmp, N_out, M_out, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_S_4_3(A_in, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A_in (:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:)
#ifdef USE_MPI
        COMPLEX(DP) :: A_tmp(SIZE(A_in))
        INTEGER :: N_in, M_in, N_out, M_out, L


        L=SIZE(A_in,1)
        N_in=SIZE(A_in,2)*SIZE(A_in,3)
        M_in=SIZE(A_in,4)

        N_out=SIZE(A_out,2)
        M_out=SIZE(A_out,3)

        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(L, N_in, M_in, A_in,&
            mpi, A_tmp, N_out, M_out, A_out)
#else
        A_out=RESHAPE(A_in, SHAPE(A_out))
#endif
    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_NO_LOCAL_OUTPUT(N_in, M_in, A_in, mpi)
        INTEGER, INTENT(IN) :: N_in, M_in
        COMPLEX(DP), INTENT(IN) :: A_in (N_in, M_in)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        COMPLEX(DP) :: A_tmp(N_in*M_in)
        COMPLEX(DP) :: NO_OUTPUT(0,0)
        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_W(A_in, mpi, A_tmp, NO_OUTPUT)        
#endif
    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_NO_LOCAL_OUTPUT_3(A_in, mpi)
        COMPLEX(DP), INTENT(IN) :: A_in (:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        COMPLEX(DP) :: NO_OUTPUT(0, 0, 0)
        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_S_3(A_in, mpi, NO_OUTPUT)

#endif
    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_NO_LOCAL_INPUT(mpi, A_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        COMPLEX(DP) :: A_tmp(0)
        COMPLEX(DP) :: NO_INPUT(0,0)
        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_W(NO_INPUT, mpi, A_tmp, A_out)        
#endif
    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_W(Ain, mpi, A_tmp, Aout)
        COMPLEX(DP), INTENT(IN) :: Ain (:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A_tmp(SIZE(Ain,2)*SIZE(Ain,1))
        COMPLEX(DP), INTENT(INOUT) :: Aout(:,:)
#ifdef USE_MPI
        INTEGER :: N_in, M_in, N_out, M_out


        N_in=SIZE(Ain,1)
        M_in=SIZE(Ain,2)

        N_out=SIZE(Aout,1)
        M_out=SIZE(Aout,2)
        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(ONE, N_in, M_in, Ain,&
            mpi, A_tmp, N_out, M_out, Aout)

#else
        Aout=Ain
#endif
    ENDSUBROUTINE
    
    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(L, N_in, M_in, A_in,&
            mpi, A_tmp_in, N_out, M_out, A_out)
        INTEGER, INTENT(IN) :: L
        INTEGER, INTENT(IN) ::N_in, M_in, N_out, M_out
        COMPLEX(DP), INTENT(IN) :: A_in (L*N_in, M_in)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A_tmp_in(L*M_in*N_in)
        COMPLEX(DP), INTENT(INOUT) :: A_out(L*N_out, M_out)
#ifdef USE_MPI


        INTEGER, DIMENSION (0: mpi%comm_size-1):: loc_len_in, loc_len_out
        INTEGER, DIMENSION (0: mpi%comm_size):: gl_shift_in, gl_shift_out
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER ::  I, J, K, KK


        loc_len_in = GET_SUB_ARRAYS_LENGTHS(N_in,  mpi%comm_size)*L
        loc_len_out = GET_SUB_ARRAYS_LENGTHS(M_out,  mpi%comm_size)*L
        gl_shift_in(0)=0
        gl_shift_out(0)=0
        DO I=1, mpi%comm_size
            gl_shift_in(I)=gl_shift_in(I-1)+loc_len_in(I-1)
            gl_shift_out(I)=gl_shift_out(I-1)+loc_len_out(I-1)
        ENDDO

        KK=0
        DO J=1, mpi%comm_size
            DO I=1, M_in
                DO K=gl_shift_in(J-1)+1, gl_shift_in(J)
                    KK=KK+1
                    A_tmp_in(KK)= A_in(K, I)
                ENDDO
            ENDDO
        ENDDO
        
        CALL MPI_ALLTOALLV(A_tmp_in, loc_len_in*M_in, gl_shift_in(0: mpi%comm_size-1)*M_in, COMPLEX_DP_MPI, &
            A_out, loc_len_out*N_out, gl_shift_out(0: mpi%comm_size-1)*N_out, COMPLEX_DP_MPI, &
            mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)

#else
        A_out=A_in
#endif
    ENDSUBROUTINE


    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_S(A_in, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A_in (:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        COMPLEX(DP) :: A_tmp(SIZE(A_out,2)*SIZE(A_out,1))

        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_W(A_in, mpi, A_tmp, A_out)        
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_S_3(A_in, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A_in (:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:)
#ifdef USE_MPI
        COMPLEX(DP) :: A_tmp(SIZE(A_out))
        INTEGER :: N_in, M_in, N_out, M_out, L
        L=SIZE(A_in,1)
        N_in=SIZE(A_in,2)
        M_in=SIZE(A_in,3)

        N_out=SIZE(A_out,2)
        M_out=SIZE(A_out,3)


        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(L, N_in, M_in, A_in,&
            mpi, A_tmp, N_out, M_out, A_out)
#else
        A_out=A_in
#endif
    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_S_3_4(A_in, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A_in (:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:,:)
#ifdef USE_MPI
        COMPLEX(DP) :: A_tmp(SIZE(A_out))
        INTEGER :: N_in, M_in, N_out, M_out, L
        L=SIZE(A_in,1)
        N_in=SIZE(A_in,2)
        M_in=SIZE(A_in,3)

        N_out=SIZE(A_out,2)*SIZE(A_out,3)
        M_out=SIZE(A_out,4)


        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(L, N_in, M_in, A_in,&
            mpi, A_tmp, N_out, M_out, A_out)
#else
        A_out=RESHAPE(A_in,SHAPE(A_out))
#endif
    ENDSUBROUTINE
    
    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_NO_LOCAL_INPUT(N_out, M_out, mpi, A_out)
        INTEGER, INTENT(IN) :: N_out, M_out
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A_out( N_out, M_out)
#ifdef USE_MPI
        COMPLEX(DP) :: A_tmp(N_out*M_out)
        COMPLEX(DP) :: NO_INPUT(0,0)
        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_W(NO_INPUT, mpi, A_tmp, A_out)        
#endif
    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_NO_LOCAL_OUTPUT(N_in, M_in, A_in,  mpi)
        INTEGER, INTENT(IN) :: N_in, M_in
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(IN) :: A_in( N_in, M_in)
#ifdef USE_MPI
        COMPLEX(DP) :: A_tmp(0)
        COMPLEX(DP) :: NO_OUTPUT(0,0)
        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_W(A_in, mpi, A_tmp, NO_OUTPUT)        
#endif
    ENDSUBROUTINE


    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_W(Ain, mpi, A_tmp, Aout)
        COMPLEX(DP), INTENT(IN) :: Ain (:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: Aout(:,:)
        COMPLEX(DP), INTENT(INOUT) :: A_tmp(SIZE(Aout, 2)*SIZE(Aout, 1))
#ifdef USE_MPI
        INTEGER :: N_in, M_in, N_out, M_out


        N_in=SIZE(Ain,1)
        M_in=SIZE(Ain,2)

        N_out=SIZE(Aout,1)
        M_out=SIZE(Aout,2)

        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(ONE, N_in, M_in, Ain,&
            mpi, A_tmp, N_out, M_out, Aout)

#else
        Aout=Ain
#endif
    ENDSUBROUTINE


    SUBROUTINE DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(L,N_in, M_in, A_in,&
            mpi, A_tmp_out, N_out, M_out, A_out)
        INTEGER, INTENT(IN) :: L
        INTEGER, INTENT(IN) ::N_in, M_in, N_out, M_out
        COMPLEX(DP), INTENT(IN) :: A_in (L*N_in, M_in)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A_out(L*N_out, M_out)
        COMPLEX(DP), INTENT(INOUT) :: A_tmp_out(L*M_out*N_out)
#ifdef USE_MPI
        INTEGER, DIMENSION (0: mpi%comm_size-1):: loc_len_in, loc_len_out
        INTEGER, DIMENSION (0: mpi%comm_size):: gl_shift_in, gl_shift_out
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER ::  I, J, K, KK




        loc_len_in = GET_SUB_ARRAYS_LENGTHS(M_in,  mpi%comm_size)*L
        loc_len_out = GET_SUB_ARRAYS_LENGTHS(N_out,  mpi%comm_size)*L

        gl_shift_in(0)=0
        gl_shift_out(0)=0
        DO I=1, mpi%comm_size
            gl_shift_in(I)=gl_shift_in(I-1)+loc_len_in(I-1)
            gl_shift_out(I)=gl_shift_out(I-1)+loc_len_out(I-1)
        ENDDO

        CALL MPI_ALLTOALLV(A_in, loc_len_in*N_in, gl_shift_in(0: mpi%comm_size-1)*N_in, COMPLEX_DP_MPI, &
            A_tmp_out, loc_len_out*M_out, gl_shift_out(0: mpi%comm_size-1)*M_out, COMPLEX_DP_MPI, &
            mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)

        KK=0
        DO J = 1, mpi%comm_size
            DO I = 1, M_out
                DO K = gl_shift_out(J-1) + 1, gl_shift_out(J)
                    KK = KK + 1
                    A_out(K, I)=A_tmp_out(KK)
                ENDDO
            ENDDO
        ENDDO

#else
        A_out=A_in
#endif
    ENDSUBROUTINE


    SUBROUTINE GLOBAL_BARRIER()
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        CALL MPI_BARRIER(MPI_COMM_WORLD, IERROR)
#endif
    ENDSUBROUTINE

    SUBROUTINE MPI_POS_BARRIER(mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) ::  IERROR
        IF (mpi%comm_size==1) RETURN
        CALL MPI_BARRIER(mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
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

    SUBROUTINE SEND_REAL_ARRAY_1(Ain, mpi, Irecv, Stag)
        REAL(DP), INTENT(IN):: Ain(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_REAL_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_REAL_ARRAY_2(Ain, mpi, Irecv, Stag)
        REAL(DP), INTENT(IN):: Ain(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_REAL_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_REAL_ARRAY_3(Ain, mpi, Irecv, Stag)
        REAL(DP), INTENT(IN):: Ain(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_REAL_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_REAL_ARRAY_4(Ain, mpi, Irecv, Stag)
        REAL(DP), INTENT(IN):: Ain(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_REAL_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE
    
    SUBROUTINE RECV_REAL_ARRAY_1(mpi, Isend, Stag, Aout)
        REAL(DP), INTENT(INOUT):: Aout(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_REAL_ARRAY_N(SIZE(Aout),  mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE

    SUBROUTINE RECV_REAL_ARRAY_2(mpi, Isend, Stag, Aout)
        REAL(DP), INTENT(INOUT):: Aout(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_REAL_ARRAY_N(SIZE(Aout), mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE
    SUBROUTINE RECV_REAL_ARRAY_3(mpi, Isend, Stag, Aout)
        REAL(DP), INTENT(INOUT):: Aout(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_REAL_ARRAY_N(SIZE(Aout),  mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE

    SUBROUTINE RECV_REAL_ARRAY_4(mpi, Isend, Stag, Aout)
        REAL(DP), INTENT(INOUT):: Aout(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_REAL_ARRAY_N(SIZE(Aout),  mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE


    SUBROUTINE SEND_REAL_ARRAY_N(N, Ain, mpi, Irecv, Stag)
        INTEGER, INTENT(IN) :: N
        REAL(DP), INTENT(IN):: Ain(N)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        CALL MPI_SEND(Ain, N, REAL_DP_MPI, Irecv, Stag, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE RECV_REAL_ARRAY_N(N, mpi, Isend, Rtag,  Aout)
        INTEGER, INTENT(IN) :: N
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Rtag
        REAL(DP), INTENT(INOUT) :: Aout(N)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND) :: ST(MPI_STATUS_SIZE)
        CALL MPI_RECV(Aout, N, REAL_DP_MPI, Isend, Rtag, mpi%comm, ST, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_INTEGER_ARRAY_1(Ain, mpi, Irecv, Stag)
        INTEGER, INTENT(IN):: Ain(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_INTEGER_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_INTEGER_ARRAY_2(Ain, mpi, Irecv, Stag)
        INTEGER, INTENT(IN):: Ain(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_INTEGER_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_INTEGER_ARRAY_3(Ain, mpi, Irecv, Stag)
        INTEGER, INTENT(IN):: Ain(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_INTEGER_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_INTEGER_ARRAY_4(Ain, mpi, Irecv, Stag)
        INTEGER, INTENT(IN):: Ain(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_INTEGER_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE
    
    SUBROUTINE RECV_INTEGER_ARRAY_1(mpi, Isend, Stag, Aout)
        INTEGER, INTENT(INOUT):: Aout(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_INTEGER_ARRAY_N(SIZE(Aout),  mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE

    SUBROUTINE RECV_INTEGER_ARRAY_2(mpi, Isend, Stag, Aout)
        INTEGER, INTENT(INOUT):: Aout(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_INTEGER_ARRAY_N(SIZE(Aout), mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE
    SUBROUTINE RECV_INTEGER_ARRAY_3(mpi, Isend, Stag, Aout)
        INTEGER, INTENT(INOUT):: Aout(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_INTEGER_ARRAY_N(SIZE(Aout),  mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE

    SUBROUTINE RECV_INTEGER_ARRAY_4(mpi, Isend, Stag, Aout)
        INTEGER, INTENT(INOUT):: Aout(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_INTEGER_ARRAY_N(SIZE(Aout),  mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_INTEGER_ARRAY_N(N, Ain, mpi, Irecv, Stag)
        INTEGER, INTENT(IN) :: N
        INTEGER, INTENT(IN):: Ain(N)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        CALL MPI_SEND(Ain, N, INTEGER_MAIN_MPI, Irecv, Stag, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE RECV_INTEGER_ARRAY_N(N, mpi, Isend, Rtag,  Aout)
        INTEGER, INTENT(IN) :: N
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Rtag
        INTEGER, INTENT(INOUT) :: Aout(N)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND) :: ST(MPI_STATUS_SIZE)
        CALL MPI_RECV(Aout, N, INTEGER_MAIN_MPI, Isend, Rtag, mpi%comm, ST, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
#endif
    ENDSUBROUTINE
    
    SUBROUTINE SEND_COMPLEX_ARRAY_1(Ain, mpi, Irecv, Stag)
        COMPLEX(DP), INTENT(IN):: Ain(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_COMPLEX_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_COMPLEX_ARRAY_2(Ain, mpi, Irecv, Stag)
        COMPLEX(DP), INTENT(IN):: Ain(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_COMPLEX_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE
    SUBROUTINE SEND_COMPLEX_ARRAY_3(Ain, mpi, Irecv, Stag)
        COMPLEX(DP), INTENT(IN):: Ain(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_COMPLEX_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_COMPLEX_ARRAY_4(Ain, mpi, Irecv, Stag)
        COMPLEX(DP), INTENT(IN):: Ain(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_COMPLEX_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE
    
    SUBROUTINE SEND_COMPLEX_ARRAY_7(Ain, mpi, Irecv, Stag)
        COMPLEX(DP), INTENT(IN):: Ain(:,:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        CALL SEND_COMPLEX_ARRAY_N(SIZE(Ain), Ain, mpi, Irecv, Stag)

#endif
    ENDSUBROUTINE
    
    SUBROUTINE RECV_COMPLEX_ARRAY_1(mpi, Isend, Stag, Aout)
        COMPLEX(DP), INTENT(INOUT):: Aout(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_COMPLEX_ARRAY_N(SIZE(Aout),  mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE

    SUBROUTINE RECV_COMPLEX_ARRAY_2(mpi, Isend, Stag, Aout)
        COMPLEX(DP), INTENT(INOUT):: Aout(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_COMPLEX_ARRAY_N(SIZE(Aout), mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE
    SUBROUTINE RECV_COMPLEX_ARRAY_3(mpi, Isend, Stag, Aout)
        COMPLEX(DP), INTENT(INOUT):: Aout(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_COMPLEX_ARRAY_N(SIZE(Aout),  mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE

    SUBROUTINE RECV_COMPLEX_ARRAY_4(mpi, Isend, Stag, Aout)
        COMPLEX(DP), INTENT(INOUT):: Aout(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_COMPLEX_ARRAY_N(SIZE(Aout),  mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE
    
    SUBROUTINE RECV_COMPLEX_ARRAY_7(mpi, Isend, Stag, Aout)
        COMPLEX(DP), INTENT(INOUT):: Aout(:,:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Stag
#ifdef USE_MPI
        CALL RECV_COMPLEX_ARRAY_N(SIZE(Aout),  mpi, Isend, Stag, Aout)

#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_COMPLEX_ARRAY_N(N, Ain, mpi, Irecv, Stag)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN):: Ain(N)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Irecv, Stag
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        CALL MPI_SEND(Ain, N, COMPLEX_DP_MPI, Irecv, Stag, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE RECV_COMPLEX_ARRAY_N(N, mpi, Isend, Rtag,  Aout)
        INTEGER, INTENT(IN) :: N
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Rtag
        COMPLEX(DP), INTENT(INOUT) :: Aout(N)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND) :: ST(MPI_STATUS_SIZE)
        CALL MPI_RECV(Aout, N, COMPLEX_DP_MPI, Isend, Rtag, mpi%comm, ST, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
#endif
    ENDSUBROUTINE


    SUBROUTINE SEND_RECV_INTEGER_ARRAY_2(Ain, mpi,Isend,  Irecv, Stag, Aout)
        INTEGER, INTENT(IN):: Ain(:,:)
        INTEGER, INTENT(OUT):: Aout(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Irecv, Stag
#ifdef USE_MPI
        CALL SEND_RECV_INTEGER_ARRAY_N(SIZE(Ain), Ain, mpi, Isend,  Irecv, Stag, Aout)
#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_RECV_INTEGER_ARRAY_N(N, Ain, mpi,Isend,  Irecv, Stag, Aout)
        INTEGER, INTENT(IN) :: N
        INTEGER, INTENT(IN):: Ain(N)
        INTEGER, INTENT(OUT):: Aout(N)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Irecv, Stag
#ifdef USE_MPI
        INTEGER ::   STATUS(MPI_STATUS_SIZE), IERROR
        INTEGER :: Jrecv, Jsend
        Jrecv=Irecv
        Jsend=Isend

        IF (Jrecv>=mpi%comm_size .OR. Jrecv<0 ) Jrecv=MPI_PROC_NULL
        IF (Jsend>=mpi%comm_size .OR. Jsend<0) Jsend=MPI_PROC_NULL


        CALL MPI_SENDRECV(Ain, N, INTEGER_MAIN_MPI,  Jrecv, Stag, &
            Aout, N, INTEGER_MAIN_MPI, Jsend , Stag, mpi%COMM, & 
            STATUS, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_RECV_REAL_ARRAY_2(Ain, mpi,Isend,  Irecv, Stag, Aout)
        REAL(DP), INTENT(IN):: Ain(:,:)
        REAL(DP), INTENT(OUT):: Aout(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Irecv, Stag
#ifdef USE_MPI
        CALL SEND_RECV_REAL_ARRAY_N(SIZE(Ain), Ain, mpi, Isend,  Irecv, Stag, Aout)
#endif
    ENDSUBROUTINE

    SUBROUTINE SEND_RECV_REAL_ARRAY_N(N, Ain, mpi,Isend,  Irecv, Stag, Aout)
        INTEGER, INTENT(IN) :: N
        REAL(DP), INTENT(IN):: Ain(N)
        REAL(DP), INTENT(OUT):: Aout(N)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Isend, Irecv, Stag
#ifdef USE_MPI
        INTEGER ::   STATUS(MPI_STATUS_SIZE), IERROR
        INTEGER :: Jrecv, Jsend
        Jrecv=Irecv
        Jsend=Isend

        IF (Jrecv>=mpi%comm_size .OR. Jrecv<0 ) Jrecv=MPI_PROC_NULL
        IF (Jsend>=mpi%comm_size .OR. Jsend<0) Jsend=MPI_PROC_NULL


        CALL MPI_SENDRECV(Ain, N, REAL_DP_MPI,  Jrecv, Stag, &
            Aout, N, REAL_DP_MPI, Jsend , Stag, mpi%COMM, & 
            STATUS, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
#endif
    ENDSUBROUTINE
    
    SUBROUTINE REBALANCE_ARRAY_SUBSECTION1(A, M, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:)
        INTEGER, INTENT(IN) :: M(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(:)
        INTEGER ::  N1, N2, K1, K2, M1(2)
        N2=SIZE(A)
        N1=1

        K2=SIZE(A_out)
        K1=1
        IF (ALL(M>0)) THEN
            CALL REBALANCE_ARRAY_SUBSECTION_N(N1, N2, K1, K2, A, M, mpi, A_out)
        ELSE
            M1(1)=1
            M1(2)=N2
            CALL GET_SUM(M1(2), mpi%comm)
            CALL REBALANCE_ARRAY_SUBSECTION_N(N1, N2, K1, K2, A, M1, mpi, A_out)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE REBALANCE_ARRAY_SUBSECTION3(A, M, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:)
        INTEGER, INTENT(IN) :: M(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:)
        INTEGER :: NN(3),  N1, N2, K1, K2, M1(2)
        NN=SHAPE(A)
        N2=SIZE(A, SIZE(NN))
        N1=PRODUCT(NN(1:SIZE(NN)-1))

        NN=SHAPE(A_out)
        K2=SIZE(A_out, SIZE(NN))
        K1=PRODUCT(NN(1:SIZE(NN)-1))
        IF (ALL(M>0)) THEN
            CALL REBALANCE_ARRAY_SUBSECTION_N(N1, N2, K1, K2, A, M, mpi, A_out)
        ELSE
            M1(1)=1
            M1(2)=N2
            CALL GET_SUM(M1(2), mpi%comm)
            CALL REBALANCE_ARRAY_SUBSECTION_N(N1, N2, K1, K2, A, M1, mpi, A_out)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE REBALANCE_ARRAY_SUBSECTION3_REAL(A, M, mpi, A_out)
        REAL(DP), INTENT(IN) :: A(:,:,:)
        INTEGER, INTENT(IN) :: M(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        REAL(DP), INTENT(INOUT) :: A_out(:,:,:)
        INTEGER :: NN(3),  N1, N2, K1, K2, M1(2)
        NN=SHAPE(A)
        N2=SIZE(A, SIZE(NN))
        N1=PRODUCT(NN(1:SIZE(NN)-1))

        NN=SHAPE(A_out)
        K2=SIZE(A_out, SIZE(NN))
        K1=PRODUCT(NN(1:SIZE(NN)-1))
        IF (ALL(M>0)) THEN
            CALL REBALANCE_ARRAY_SUBSECTION_N_REAL(N1, N2, K1, K2, A, M, mpi, A_out)
        ELSE
            M1(1)=1
            M1(2)=N2
            CALL GET_SUM(M1(2), mpi%comm)
            CALL REBALANCE_ARRAY_SUBSECTION_N_REAL(N1, N2, K1, K2, A, M1, mpi, A_out)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE REBALANCE_ARRAY_SUBSECTION4(A, M, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:,:)
        INTEGER, INTENT(IN) :: M(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:,:)
        INTEGER :: NN(4),  N1, N2, K1, K2, M1(2)
        NN=SHAPE(A)
        N2=SIZE(A, SIZE(NN))
        N1=PRODUCT(NN(1:SIZE(NN)-1))

        NN=SHAPE(A_out)
        K2=SIZE(A_out, SIZE(NN))
        K1=PRODUCT(NN(1:SIZE(NN)-1))
        IF (ALL(M>0)) THEN
            CALL REBALANCE_ARRAY_SUBSECTION_N(N1, N2, K1, K2, A, M, mpi, A_out)
        ELSE
            M1(1)=1
            M1(2)=N2
            CALL GET_SUM(M1(2), mpi%comm)
            CALL REBALANCE_ARRAY_SUBSECTION_N(N1, N2, K1, K2, A, M1, mpi, A_out)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE REBALANCE_ARRAY_SUBSECTION7(A, M, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:,:,:,:,:)
        INTEGER, INTENT(IN) :: M(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:,:,:,:,:)
        INTEGER :: NN(7),  N1, N2, K1, K2, M1(2)
        NN=SHAPE(A)
        N2=SIZE(A, SIZE(NN))
        N1=PRODUCT(NN(1:SIZE(NN)-1))

        NN=SHAPE(A_out)
        K2=SIZE(A_out, SIZE(NN))
        K1=PRODUCT(NN(1:SIZE(NN)-1))
        IF (ALL(M>0)) THEN
            CALL REBALANCE_ARRAY_SUBSECTION_N(N1, N2, K1, K2, A, M, mpi, A_out)
        ELSE
            M1(1)=1
            M1(2)=N2
            CALL GET_SUM(M1(2), mpi%comm)
            CALL REBALANCE_ARRAY_SUBSECTION_N(N1, N2, K1, K2, A, M1, mpi, A_out)
        ENDIF

    ENDSUBROUTINE
    
    SUBROUTINE REBALANCE_ARRAY_SUBSECTION71(A, M, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:,:,:,:,:)
        INTEGER, INTENT(IN) :: M(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(:)
        INTEGER ::  N1, N2, K1, K2, M1(2)
        N1=1
        N2=SIZE(A)

        K1=1
        K2=SIZE(A_out)
        IF (ALL(M>0)) THEN
            CALL REBALANCE_ARRAY_SUBSECTION_N(N1, N2, K1, K2, A, M, mpi, A_out)
        ELSE
            M1(1)=1
            M1(2)=N2
            CALL GET_SUM(M1(2), mpi%comm)
            CALL REBALANCE_ARRAY_SUBSECTION_N(N1, N2, K1, K2, A, M1, mpi, A_out)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE REBALANCE_ARRAY_SUBSECTION_N(N1, N2, K1, K2, A, M, mpi, A_out)
        INTEGER, INTENT(IN) :: N1, N2, K1, K2
        COMPLEX(DP), INTENT(IN) :: A(N1, N2)
        INTEGER, INTENT(IN) :: M(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(K1, K2)

        CALL REBALANCE_ARRAY_SUBSECTION2(A, M, mpi, A_out)

    ENDSUBROUTINE

    SUBROUTINE REBALANCE_ARRAY_SUBSECTION_N_REAL(N1, N2, K1, K2, A, M, mpi, A_out)
        INTEGER, INTENT(IN) :: N1, N2, K1, K2
        REAL(DP), INTENT(IN) :: A(N1, N2)
        INTEGER, INTENT(IN) :: M(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        REAL(DP), INTENT(INOUT) :: A_out(K1, K2)

        CALL REBALANCE_ARRAY_SUBSECTION2_REAL(A, M, mpi, A_out)

    ENDSUBROUTINE

    SUBROUTINE REBALANCE_ARRAY_SUBSECTION2_REAL(A, M, mpi, A_out)
        REAL(DP), INTENT(IN) :: A(:,:)
        INTEGER, INTENT(IN) :: M(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        REAL(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND)  :: send_requests(SIZE(A, 2))
        INTEGER(MPI_CTL_KIND)  :: recv_requests(SIZE(A_out, 2))

        INTEGER :: I, N, L(1), M2(2), L2, I_precv, I_recv, Isr
        INTEGER :: Lengths(-1:mpi%comm_size-1)

        IF (mpi%comm_size==1) THEN
            A_out=A(:, M(1):M(2))
            RETURN
        ENDIF

        L=SIZE(A,2)

        Lengths(-1)=1
        CALL MPI_ALLGATHER(L, INT(1, MPI_CTL_KIND), INTEGER_MAIN_MPI, &
            Lengths(0:), INT(1, MPI_CTL_KIND),INTEGER_MAIN_MPI, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        
        N=SUM(Lengths(:mpi%me-1))

        L2=M(2)-M(1)+1
        M2=GET_SUB_ARRAY_INDEXES(L2, mpi)
        
        IF (SIZE(A_out,2)/=M2(2)-M2(1)+1) THEN
            PRINT*, "Inconsistent arrays' size in REBALANCE ARRAY SECTION:" 
            PRINT*, "At", mpi%me, " : ",  SIZE(A_out,2), M2(2)-M2(1)+1
            PRINT*, "In "//__FILE__, " at ", __LINE__
            STOP 112
        ENDIF


        DO I=1, SIZE(A_out,2)
            CALL MPI_IRECV(A_out(:,I), SIZE(A_out,1), COMPLEX_DP_MPI,&
                & MPI_ANY_SOURCE, M2(1)+I-1, mpi%comm,  recv_requests(I), IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ENDDO

        Isr=0

        DO I=1, SIZE(A, 2)
            IF (N+I-1>=M(1) .AND. N+I-1<=M(2)) THEN
                I_recv=N+I-M(1)
                I_precv=GET_PROCESS_BY_INDEX(L2, I_recv, mpi%comm_size) 
                Isr=Isr+1
                CALL MPI_ISEND(A(:, I), SIZE(A, 1), REAL_DP_MPI,&
                    & I_precv, I_recv, mpi%comm, send_requests(Isr), IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            ENDIF
        ENDDO
        
        IF (SIZE(A_out)>0) THEN
            CALL MPI_WAITALL(SIZE(A_out,2), recv_requests, &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

        IF (Isr>0 ) THEN
            CALL MPI_WAITALL(Isr, send_requests(1:Isr), &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

#else
        A_out=A(:, M(1):M(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE REBALANCE_ARRAY_SUBSECTION2(A, M, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:)
        INTEGER, INTENT(IN) :: M(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND)  :: send_requests(SIZE(A, 2))
        INTEGER(MPI_CTL_KIND)  :: recv_requests(SIZE(A_out, 2))

        INTEGER :: I, N, L(1), M2(2), L2, I_precv, I_recv, Isr
        INTEGER :: Lengths(-1:mpi%comm_size-1)

        IF (mpi%comm_size==1) THEN
            A_out=A(:, M(1):M(2))
            RETURN
        ENDIF
        L=SIZE(A,2)

        Lengths(-1)=1
        CALL MPI_ALLGATHER(L, INT(1, MPI_CTL_KIND), INTEGER_MAIN_MPI, &
            Lengths(0:), INT(1, MPI_CTL_KIND),INTEGER_MAIN_MPI, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        
        N=SUM(Lengths(:mpi%me-1))

        L2=M(2)-M(1)+1
        M2=GET_SUB_ARRAY_INDEXES(L2, mpi)
        
        IF (SIZE(A_out,2)/=M2(2)-M2(1)+1) THEN
            PRINT*, "Inconsistent arrays' size in REBALANCE ARRAY SECTION:" 
            PRINT*, "At", mpi%me, " : ",  SIZE(A_out,2), M2(2)-M2(1)+1
            PRINT*, "In "//__FILE__, " at ", __LINE__
            STOP 112
        ENDIF


        DO I=1, SIZE(A_out,2)
            CALL MPI_IRECV(A_out(:,I), SIZE(A_out,1), COMPLEX_DP_MPI,&
                & MPI_ANY_SOURCE, M2(1)+I-1, mpi%comm,  recv_requests(I), IERROR)
            CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ENDDO

        Isr=0

        DO I=1, SIZE(A, 2)
            IF (N+I-1>=M(1) .AND. N+I-1<=M(2)) THEN
                I_recv=N+I-M(1)
                I_precv=GET_PROCESS_BY_INDEX(L2, I_recv, mpi%comm_size) 
                Isr=Isr+1
                CALL MPI_ISEND(A(:, I), SIZE(A, 1), COMPLEX_DP_MPI,&
                    & I_precv, I_recv, mpi%comm, send_requests(Isr), IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            ENDIF
        ENDDO
        
        IF (SIZE(A_out)>0) THEN
            CALL MPI_WAITALL(SIZE(A_out,2), recv_requests, &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

        IF (Isr>0 ) THEN
            CALL MPI_WAITALL(Isr, send_requests(1:Isr), &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

#else
        A_out=A(:, M(1):M(2))
#endif
    ENDSUBROUTINE


    SUBROUTINE COPY_ARRAY_COMPLEX_2D(A, mpi, Proc_sec, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER :: M_sec(2)
        INTEGER :: N_in(2), N_out(2), NN(2)
        IF (mpi%comm_size==1) THEN
            A_out=A
            RETURN
        ENDIF
        M_sec(1)=1
        M_sec(2)=SIZE(A,SIZE(SHAPE(A)))
        CALL GET_SUM(M_sec(2), mpi%comm)

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec, mpi, Proc_sec, A_out)
#else
        A_out=A
#endif
    ENDSUBROUTINE

    SUBROUTINE COPY_SUB_ARRAY_COMPLEX_2D(A, M_sec, mpi, Proc_sec, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER :: M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(2)
        IF (mpi%comm_size==1) THEN
            A_out=A(:, M_sec(1):M_sec(2))
            RETURN
        ENDIF
        IF (ALL(M_sec<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ELSE
            M_sec2=M_sec
        ENDIF

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE REDISTRIBUTE_ARRAY_SUB_SECTION_COMPLEX_2D_SAME_PROCS(A, M_sec, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER :: Proc_sec(2), M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(2)
        Proc_sec(1)=0
        Proc_sec(2)=mpi%comm_size-1

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))

        M_sec2=M_sec
        IF (ALL(M_sec2<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ENDIF
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE COPY_ARRAY_COMPLEX_3D(A, mpi, Proc_sec, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:)
#ifdef USE_MPI
        INTEGER :: M_sec(2)
        INTEGER :: N_in(2), N_out(2), NN(3)
        IF (mpi%comm_size==1) THEN
            A_out=A
            RETURN
        ENDIF
        M_sec(1)=1
        M_sec(2)=SIZE(A,SIZE(SHAPE(A)))
        CALL GET_SUM(M_sec(2), mpi%comm)

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec, mpi, Proc_sec, A_out)
#else
        A_out=A
#endif
    ENDSUBROUTINE

    SUBROUTINE COPY_SUB_ARRAY_COMPLEX_3D(A, M_sec, mpi, Proc_sec, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:)
#ifdef USE_MPI
        INTEGER :: M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(3)
        IF (mpi%comm_size==1) THEN
            A_out=A(:,:, M_sec(1):M_sec(2))
            RETURN
        ENDIF
        IF (ALL(M_sec<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ELSE
            M_sec2=M_sec
        ENDIF

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:,:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE REDISTRIBUTE_ARRAY_SUB_SECTION_COMPLEX_3D_SAME_PROCS(A, M_sec, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:)
#ifdef USE_MPI
        INTEGER :: Proc_sec(2), M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(3)
        Proc_sec(1)=0
        Proc_sec(2)=mpi%comm_size-1

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))

        M_sec2=M_sec
        IF (ALL(M_sec2<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ENDIF
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:,:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE COPY_ARRAY_COMPLEX_4D(A, mpi, Proc_sec, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:,:)
#ifdef USE_MPI
        INTEGER :: M_sec(2)
        INTEGER :: N_in(2), N_out(2), NN(4)
        IF (mpi%comm_size==1) THEN
            A_out=A
            RETURN
        ENDIF
        M_sec(1)=1
        M_sec(2)=SIZE(A,SIZE(SHAPE(A)))
        CALL GET_SUM(M_sec(2), mpi%comm)

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec, mpi, Proc_sec, A_out)
#else
        A_out=A
#endif
    ENDSUBROUTINE

    SUBROUTINE COPY_SUB_ARRAY_COMPLEX_4D(A, M_sec, mpi, Proc_sec, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:,:)
#ifdef USE_MPI
        INTEGER :: M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(4)
        IF (mpi%comm_size==1) THEN
            A_out=A(:,:,:, M_sec(1):M_sec(2))
            RETURN
        ENDIF
        IF (ALL(M_sec<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ELSE
            M_sec2=M_sec
        ENDIF

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:,:,:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE REDISTRIBUTE_ARRAY_SUB_SECTION_COMPLEX_4D_SAME_PROCS(A, M_sec, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:,:)
#ifdef USE_MPI
        INTEGER :: Proc_sec(2), M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(4)
        IF (mpi%comm_size==1) THEN
            A_out=A(:,:,:, M_sec(1):M_sec(2))
            RETURN
        ENDIF
        Proc_sec(1)=0
        Proc_sec(2)=mpi%comm_size-1

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))

        M_sec2=M_sec
        IF (ALL(M_sec2<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ENDIF
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:,:,:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE COPY_ARRAY_COMPLEX_7D(A, mpi, Proc_sec, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:,:,:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:,:,:,:,:)
#ifdef USE_MPI
        INTEGER :: M_sec(2)
        INTEGER :: N_in(2), N_out(2), NN(7)
        IF (mpi%comm_size==1) THEN
            A_out=A
            RETURN
        ENDIF
        M_sec(1)=1
        M_sec(2)=SIZE(A,SIZE(SHAPE(A)))
        CALL GET_SUM(M_sec(2), mpi%comm)

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec, mpi, Proc_sec, A_out)
#else
        A_out=A
#endif
    ENDSUBROUTINE

    SUBROUTINE COPY_SUB_ARRAY_COMPLEX_7D(A, M_sec, mpi, Proc_sec, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:,:,:,:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:,:,:,:,:)
#ifdef USE_MPI
        INTEGER :: M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(7)
        IF (mpi%comm_size==1) THEN
            A_out=A(:,:,:,:,:,:, M_sec(1):M_sec(2))
            RETURN
        ENDIF
        IF (ALL(M_sec<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ELSE
            M_sec2=M_sec
        ENDIF

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:,:,:,:,:,:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE REDISTRIBUTE_ARRAY_SUB_SECTION_COMPLEX_7D_SAME_PROCS(A, M_sec, mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:,:,:,:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:,:,:,:,:,:)
#ifdef USE_MPI
        INTEGER :: Proc_sec(2), M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(7)
        IF (mpi%comm_size==1) THEN
            A_out=A(:,:,:,:,:,:, M_sec(1):M_sec(2))
            RETURN
        ENDIF
        Proc_sec(1)=0
        Proc_sec(2)=mpi%comm_size-1

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))

        M_sec2=M_sec
        IF (ALL(M_sec2<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ENDIF
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:,:,:,:,:,:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE
    SUBROUTINE REDISTRIBUTE_SUB_ARRAY_COMPLEX_N(N_in, N_out, A, M_sec, mpi, Proc_sec, A_out)
        INTEGER, INTENT(IN) :: N_in(2), N_out(2)
        COMPLEX(DP), INTENT(IN) :: A(N_in(1), N_in(2))
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        COMPLEX(DP), INTENT(INOUT) :: A_out(N_out(1), N_out(2))
        CALL REDISTRIBUTE_SUB_ARRAY_COMPLEX_GEN(A, M_sec, mpi, Proc_sec, A_out)
    ENDSUBROUTINE


    SUBROUTINE REDISTRIBUTE_SUB_ARRAY_COMPLEX_GEN(A, M_sec, mpi, Proc_sec, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        COMPLEX(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND)  :: send_requests(SIZE(A, 2))
        INTEGER(MPI_CTL_KIND)  :: recv_requests(SIZE(A_out, 2))

        INTEGER :: I, Na, Np,  M_out(2),  I_precv, I_recv, Isr
        INTEGER :: N_in_st
        LOGICAL :: me_in_out

        IF (mpi%comm_size==1) THEN
            A_out=A(:, M_sec(1):M_sec(2))
            RETURN
        ENDIF

        Na=M_sec(2)-M_sec(1)+1
        Np=Proc_sec(2)-Proc_sec(1)+1

        me_in_out= mpi%me>=Proc_sec(1) .AND. mpi%me<=Proc_sec(2)
        IF (me_in_out) THEN
            M_out=GET_SUB_ARRAY_INDEXES(Na, mpi%me-Proc_sec(1), Np)

            IF (SIZE(A_out,2)/=M_out(2)-M_out(1)+1) THEN
                PRINT*, "Inconsistent arrays' size in REDISTRIBUTE ARRAY SUBSECTION:" 
                PRINT*, "At", mpi%me, " : ",  SIZE(A_out,2), M_out(2)-M_out(1)+1
                PRINT*, "In "//__FILE__, " at ", __LINE__
                STOP 112
            ENDIF

            DO I=1, SIZE(A_out,2)
                I_recv=M_out(1)+I-1
                CALL MPI_IRECV(A_out(:,I), SIZE(A_out,1), COMPLEX_DP_MPI,&
                    & MPI_ANY_SOURCE, I_recv , mpi%comm,  recv_requests(I), IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            ENDDO
        ENDIF

        Isr=0

        N_in_st=GET_FIRST_ELEM_INDEX(SIZE(A,2), mpi)
        DO I=1, SIZE(A, 2)
            I_recv=N_in_st+I-1
            IF (I_recv>=M_sec(1) .AND. I_recv<=M_sec(2)) THEN
                I_recv=I_recv-M_sec(1)+1
                I_precv=GET_PROCESS_BY_INDEX(Na, I_recv, Np)
                I_precv=I_precv+Proc_sec(1) 
                Isr=Isr+1
                CALL MPI_ISEND(A(:, I), SIZE(A, 1), COMPLEX_DP_MPI,&
                    & I_precv, I_recv, mpi%comm, send_requests(Isr), IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            ENDIF
        ENDDO
        
        IF (SIZE(A_out)>0 .AND. me_in_out ) THEN
            CALL MPI_WAITALL(SIZE(A_out,2), recv_requests, &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

        IF (Isr>0 ) THEN
            CALL MPI_WAITALL(Isr, send_requests(1:Isr), &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

#else
        A_out=A(:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE COPY_ARRAY_REAL_2D(A, mpi, Proc_sec, A_out)
        REAL(DP), INTENT(IN) :: A(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        REAL(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER :: M_sec(2)
        INTEGER :: N_in(2), N_out(2), NN(2)
        M_sec(1)=1
        M_sec(2)=SIZE(A,SIZE(SHAPE(A)))
        CALL GET_SUM(M_sec(2), mpi%comm)

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_REAL_N(N_in, N_out, A, M_sec, mpi, Proc_sec, A_out)
#else
        A_out=A
#endif
    ENDSUBROUTINE

    SUBROUTINE COPY_SUB_ARRAY_REAL_2D(A, M_sec, mpi, Proc_sec, A_out)
        REAL(DP), INTENT(IN) :: A(:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        REAL(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER :: M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(2)
        IF (ALL(M_sec<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ELSE
            M_sec2=M_sec
        ENDIF

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_REAL_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE REDISTRIBUTE_ARRAY_SUB_SECTION_REAL_2D_SAME_PROCS(A, M_sec, mpi, A_out)
        REAL(DP), INTENT(IN) :: A(:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        REAL(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER :: Proc_sec(2), M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(2)
        Proc_sec(1)=0
        Proc_sec(2)=mpi%comm_size-1

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))

        M_sec2=M_sec
        IF (ALL(M_sec2<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ENDIF
        CALL REDISTRIBUTE_SUB_ARRAY_REAL_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE COPY_ARRAY_REAL_3D(A, mpi, Proc_sec, A_out)
        REAL(DP), INTENT(IN) :: A(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        REAL(DP), INTENT(INOUT) :: A_out(:,:,:)
#ifdef USE_MPI
        INTEGER :: M_sec(2)
        INTEGER :: N_in(2), N_out(2), NN(3)
        M_sec(1)=1
        M_sec(2)=SIZE(A,SIZE(SHAPE(A)))
        CALL GET_SUM(M_sec(2), mpi%comm)

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_REAL_N(N_in, N_out, A, M_sec, mpi, Proc_sec, A_out)
#else
        A_out=A
#endif
    ENDSUBROUTINE

    SUBROUTINE COPY_SUB_ARRAY_REAL_3D(A, M_sec, mpi, Proc_sec, A_out)
        REAL(DP), INTENT(IN) :: A(:,:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        REAL(DP), INTENT(INOUT) :: A_out(:,:,:)
#ifdef USE_MPI
        INTEGER :: M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(3)
        IF (ALL(M_sec<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ELSE
            M_sec2=M_sec
        ENDIF

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))
        CALL REDISTRIBUTE_SUB_ARRAY_REAL_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:,:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE REDISTRIBUTE_ARRAY_SUB_SECTION_REAL_3D_SAME_PROCS(A, M_sec, mpi, A_out)
        REAL(DP), INTENT(IN) :: A(:,:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        REAL(DP), INTENT(INOUT) :: A_out(:,:,:)
#ifdef USE_MPI
        INTEGER :: Proc_sec(2), M_sec2(2)
        INTEGER :: N_in(2), N_out(2), NN(3)
        Proc_sec(1)=0
        Proc_sec(2)=mpi%comm_size-1

        NN=SHAPE(A)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_in(2)=SIZE(A, SIZE(NN))

        NN=SHAPE(A_out)
        N_in(1)=PRODUCT(NN(1:SIZE(NN)-1))
        N_out(2)=SIZE(A_out, SIZE(NN))

        M_sec2=M_sec
        IF (ALL(M_sec2<0)) THEN
            M_sec2(1)=1
            M_sec2(2)=SIZE(A,SIZE(SHAPE(A)))
            CALL GET_SUM(M_sec2(2), mpi%comm)
        ENDIF
        CALL REDISTRIBUTE_SUB_ARRAY_REAL_N(N_in, N_out, A, M_sec2, mpi, Proc_sec, A_out)
#else
        A_out=A(:,:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    SUBROUTINE REDISTRIBUTE_SUB_ARRAY_REAL_N(N_in, N_out, A, M_sec, mpi, Proc_sec, A_out)
        INTEGER, INTENT(IN) :: N_in(2), N_out(2)
        REAL(DP), INTENT(IN) :: A(N_in(1), N_in(2))
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        REAL(DP), INTENT(INOUT) :: A_out(N_out(1), N_out(2))
        CALL REDISTRIBUTE_SUB_ARRAY_REAL_GEN(A, M_sec, mpi, Proc_sec, A_out)
    ENDSUBROUTINE


    SUBROUTINE REDISTRIBUTE_SUB_ARRAY_REAL_GEN(A, M_sec, mpi, Proc_sec, A_out)
        REAL(DP), INTENT(IN) :: A(:,:)
        INTEGER, INTENT(IN) :: M_sec(2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER, INTENT(IN) :: Proc_sec(2)
        REAL(DP), INTENT(INOUT) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND)  :: send_requests(SIZE(A, 2))
        INTEGER(MPI_CTL_KIND)  :: recv_requests(SIZE(A_out, 2))

        INTEGER :: I, Na, Np,   M_out(2),  I_precv, I_recv, Isr
        INTEGER :: N_in_st
        LOGICAL :: me_in_out

        IF (mpi%comm_size==1) THEN
            A_out=A(:, M_sec(1):M_sec(2))
            RETURN
        ENDIF

        Na=M_sec(2)-M_sec(1)+1
        Np=Proc_sec(2)-Proc_sec(1)+1

        me_in_out= mpi%me>=Proc_sec(1) .AND. mpi%me<=Proc_sec(2)
        IF (me_in_out) THEN
            M_out=GET_SUB_ARRAY_INDEXES(Na, mpi%me-Proc_sec(1), Np)

            IF (SIZE(A_out,2)/=M_out(2)-M_out(1)+1) THEN
                PRINT*, "Inconsistent arrays' size in REDISTRIBUTE ARRAY SUBSECTION:" 
                PRINT*, "At", mpi%me, " : ",  SIZE(A_out,2), M_out(2)-M_out(1)+1
                PRINT*, "In "//__FILE__, " at ", __LINE__
                STOP 112
            ENDIF

            DO I=1, SIZE(A_out,2)
                I_recv=M_out(1)+I-1
                CALL MPI_IRECV(A_out(:,I), SIZE(A_out,1), REAL_DP_MPI,&
                    & MPI_ANY_SOURCE, I_recv , mpi%comm,  recv_requests(I), IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            ENDDO
        ENDIF

        Isr=0

        N_in_st=GET_FIRST_ELEM_INDEX(SIZE(A,2), mpi)
        DO I=1, SIZE(A, 2)
            I_recv=N_in_st+I-1
            IF (I_recv>=M_sec(1) .AND. I_recv<=M_sec(2)) THEN
                I_recv=I_recv-M_sec(1)+1
                I_precv=GET_PROCESS_BY_INDEX(Na, I_recv, Np)
                I_precv=I_precv+Proc_sec(1) 
                Isr=Isr+1
                CALL MPI_ISEND(A(:, I), SIZE(A, 1), REAL_DP_MPI,&
                    & I_precv, I_recv, mpi%comm, send_requests(Isr), IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            ENDIF
        ENDDO
        
        IF (SIZE(A_out)>0 .AND. me_in_out ) THEN
            CALL MPI_WAITALL(SIZE(A_out,2), recv_requests, &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

        IF (Isr>0 ) THEN
            CALL MPI_WAITALL(Isr, send_requests(1:Isr), &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

#else
        A_out=A(:, M_sec(1):M_sec(2))
#endif
    ENDSUBROUTINE

    FUNCTION GET_FIRST_ELEM_INDEX(L, mpi) RESULT(N_st)
        INTEGER, INTENT(IN) :: L
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        INTEGER :: N_st
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER :: L1(1)
        INTEGER :: Lengths_in(0:mpi%comm_size-1) 
        L1=L
        CALL MPI_ALLGATHER(L, INT(1, MPI_CTL_KIND), INTEGER_MAIN_MPI, &
            Lengths_in(0:), INT(1, MPI_CTL_KIND),INTEGER_MAIN_MPI, mpi%comm, IERROR)
        CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        N_st=SUM(Lengths_in(:mpi%me-1))+1
#else
        N_st=1
#endif
        IF (N_st==1 .AND. L==0) N_st=0
    ENDFUNCTION

    SUBROUTINE MOVE_ARRAY_TO_FIRST_HALF3_REAL(A,  mpi, A_out)
        REAL(DP), INTENT(IN) :: A(:, :, :)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        REAL(DP), POINTER, INTENT(IN) :: A_out(:, :,:)
        REAL(DP) :: A0(0,0,0)
        INTEGER :: N1, N2, K1, K2
        N1=SIZE(A,1)*SIZE(A,2)
        N2=SIZE(A,3)
        IF (ASSOCIATED(A_out)) THEN
            K1=SIZE(A_out,1)*SIZE(A_out,2)
            K2=SIZE(A_out,3)
            CALL MOVE_ARRAY_TO_FIRST_HALF_N_REAL(N1, N2, K1, K2, A,  mpi, A_out)
        ELSE
            K1=0
            K2=0
            CALL MOVE_ARRAY_TO_FIRST_HALF_N_REAL(N1, N2, K1, K2, A,  mpi, A0)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE MOVE_ARRAY_TO_FIRST_HALF4_COMPLEX(A,  mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:, :, :, :)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), POINTER, INTENT(IN) :: A_out(:, :, :, :)
        COMPLEX(DP) :: A0(0,0,0,0)
        INTEGER :: N1, N2, K1, K2, AS(4)
        AS=SHAPE(A)
        N1=PRODUCT(AS(1:3))
        N2=SIZE(A,4)
        IF (ASSOCIATED(A_out)) THEN
            AS=SHAPE(A_out)
            K1=PRODUCT(AS(1:3))
            K2=SIZE(A_out,4)
            CALL MOVE_ARRAY_TO_FIRST_HALF_N_COMPLEX(N1, N2, K1, K2, A,  mpi, A_out)
        ELSE
            K1=0
            K2=0
            CALL MOVE_ARRAY_TO_FIRST_HALF_N_COMPLEX(N1, N2, K1, K2, A,  mpi, A0)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE MOVE_ARRAY_TO_FIRST_HALF2P_COMPLEX(A,  mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:, :)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), POINTER, INTENT(IN) :: A_out(:, :)
        COMPLEX(DP) :: A0(0,0)
        INTEGER :: N1, N2, K1, K2, AS(2)
        AS=SHAPE(A)
        N1=AS(1)
        N2=AS(2)
        IF (ASSOCIATED(A_out)) THEN
            AS=SHAPE(A_out)
            K1=AS(1)
            K2=AS(2)
            CALL MOVE_ARRAY_TO_FIRST_HALF_N_COMPLEX(N1, N2, K1, K2, A,  mpi, A_out)
        ELSE
            K1=0
            K2=0
            CALL MOVE_ARRAY_TO_FIRST_HALF_N_COMPLEX(N1, N2, K1, K2, A,  mpi, A0)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE MOVE_ARRAY_TO_FIRST_HALF7_COMPLEX(A,  mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:, :, :, :, :, :, :)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), POINTER, INTENT(IN) :: A_out(:, :, :, : ,:, :, :)
        COMPLEX(DP) :: A0(0,0,0,0,0,0,0)
        INTEGER :: N1, N2, K1, K2, AS(7)
        AS=SHAPE(A)
        N1=PRODUCT(AS(1:6))
        N2=SIZE(A,7)
        IF (ASSOCIATED(A_out)) THEN
            AS=SHAPE(A_out)
            K1=PRODUCT(AS(1:6))
            K2=SIZE(A_out,7)
            CALL MOVE_ARRAY_TO_FIRST_HALF_N_COMPLEX(N1, N2, K1, K2, A,  mpi, A_out)
        ELSE
            K1=0
            K2=0
            CALL MOVE_ARRAY_TO_FIRST_HALF_N_COMPLEX(N1, N2, K1, K2, A,  mpi, A0)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE MOVE_ARRAY_TO_FIRST_HALF17_COMPLEX(A,  mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), POINTER, INTENT(IN) :: A_out(:, :, :, : ,:, :, :)
        COMPLEX(DP) :: A0(0,0,0,0,0,0,0)
        INTEGER :: N1, N2, K1, K2, AS(7)
        N1=1
        N2=SIZE(A)
        IF (ASSOCIATED(A_out)) THEN
            AS=SHAPE(A_out)
            K1=PRODUCT(AS(1:6))
            K2=SIZE(A_out,7)
            CALL MOVE_ARRAY_TO_FIRST_HALF_N_COMPLEX(N1, N2, K1, K2, A,  mpi, A_out)
        ELSE
            K1=0
            K2=0
            CALL MOVE_ARRAY_TO_FIRST_HALF_N_COMPLEX(N1, N2, K1, K2, A,  mpi, A0)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE MOVE_ARRAY_TO_FIRST_HALF_N_REAL(N1, N2, K1, K2, A,  mpi, A_out)
        INTEGER, INTENT(IN) :: N1, N2, K1, K2
        REAL(DP), INTENT(IN) :: A(N1, N2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        REAL(DP), INTENT(INOUT) :: A_out(K1, K2)

        CALL MOVE_ARRAY_TO_FIRST_HALF2_REAL(A, mpi, A_out)
    ENDSUBROUTINE

    SUBROUTINE MOVE_ARRAY_TO_FIRST_HALF_N_COMPLEX(N1, N2, K1, K2, A,  mpi, A_out)
        INTEGER, INTENT(IN) :: N1, N2, K1, K2
        COMPLEX(DP), INTENT(IN) :: A(N1, N2)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP), INTENT(INOUT) :: A_out(K1, K2)

        CALL MOVE_ARRAY_TO_FIRST_HALF2_COMPLEX(A, mpi, A_out)
    ENDSUBROUTINE

    SUBROUTINE MOVE_ARRAY_TO_FIRST_HALF2_REAL(A,  mpi, A_out)
        REAL(DP), INTENT(IN) :: A(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        REAL(DP),  INTENT(IN) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND)  :: send_requests(SIZE(A, 2))
        INTEGER(MPI_CTL_KIND)  :: recv_requests(SIZE(A_out, 2))

        INTEGER :: I, M_in(2), M_out(2), L2, I_precv, I_recv, Isr

        L2=SIZE(A,2)
        CALL GET_SUM(L2, mpi%comm)

        IF (mpi%me<mpi%comm_size/2) THEN
            M_out=GET_SUB_ARRAY_INDEXES(L2, mpi%me, mpi%comm_size/2)
            DO I=1, SIZE(A_out,2)
                CALL MPI_IRECV(A_out(:,I), SIZE(A_out,1), REAL_DP_MPI,&
                    & MPI_ANY_SOURCE, I+M_out(1)-1, mpi%comm,  recv_requests(I), IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            ENDDO
        ENDIF

        Isr=0
        M_in=GET_SUB_ARRAY_INDEXES(L2,  mpi)
        DO I=1, SIZE(A, 2)
                I_recv=I+M_in(1)-1
                I_precv=GET_PROCESS_BY_INDEX(L2, I_recv, mpi%comm_size/2) 
                Isr=Isr+1
                CALL MPI_ISEND(A(:, I), SIZE(A, 1), REAL_DP_MPI,&
                    & I_precv, I_recv, mpi%comm, send_requests(Isr), IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ENDDO
        
        IF (mpi%me<mpi%comm_size/2) THEN
            CALL MPI_WAITALL(SIZE(A_out,2), recv_requests, &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

        IF (Isr>0 ) THEN
            CALL MPI_WAITALL(Isr, send_requests(1:Isr), &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

#endif
    ENDSUBROUTINE

    SUBROUTINE MOVE_ARRAY_TO_FIRST_HALF2_COMPLEX(A,  mpi, A_out)
        COMPLEX(DP), INTENT(IN) :: A(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi 
        COMPLEX(DP),  INTENT(IN) :: A_out(:,:)
#ifdef USE_MPI
        INTEGER(MPI_CTL_KIND) :: IERROR
        INTEGER(MPI_CTL_KIND)  :: send_requests(SIZE(A, 2))
        INTEGER(MPI_CTL_KIND)  :: recv_requests(SIZE(A_out, 2))

        INTEGER :: I,  M_in(2), M_out(2), L2, I_precv, I_recv, Isr

        L2=SIZE(A,2)
        CALL GET_SUM(L2, mpi%comm)

        IF (mpi%me<mpi%comm_size/2) THEN
            M_out=GET_SUB_ARRAY_INDEXES(L2, mpi%me, mpi%comm_size/2)
            DO I=1, SIZE(A_out,2)
                CALL MPI_IRECV(A_out(:,I), SIZE(A_out,1), COMPLEX_DP_MPI,&
                    & MPI_ANY_SOURCE, I+M_out(1)-1, mpi%comm,  recv_requests(I), IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
            ENDDO
        ENDIF

        Isr=0
        M_in=GET_SUB_ARRAY_INDEXES(L2,  mpi)
        DO I=1, SIZE(A, 2)
                I_recv=I+M_in(1)-1
                I_precv=GET_PROCESS_BY_INDEX(L2, I_recv, mpi%comm_size/2) 
                Isr=Isr+1
                CALL MPI_ISEND(A(:, I), SIZE(A, 1), COMPLEX_DP_MPI,&
                    & I_precv, I_recv, mpi%comm, send_requests(Isr), IERROR)
                CALL CHECK_MPI_ERRORS(IERROR,__FILE__, __LINE__)
        ENDDO
        
        IF (mpi%me<mpi%comm_size/2) THEN
            CALL MPI_WAITALL(SIZE(A_out,2), recv_requests, &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

        IF (Isr>0 ) THEN
            CALL MPI_WAITALL(Isr, send_requests(1:Isr), &
                MPI_STATUSES_IGNORE, IERROR)
            CALL CHECK_MPI_ERRORS(IERROR, __FILE__, __LINE__)
        ENDIF

#endif
    ENDSUBROUTINE

#define CHECK_ERRORS
    SUBROUTINE CHECK_MPI_ERRORS(IERROR, fname, ln, mpi)
        INTEGER(MPI_CTL_KIND), INTENT(IN) :: IERROR
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER, INTENT(IN) :: ln
        TYPE(MPI_STATE_TYPE), OPTIONAL, INTENT(IN):: mpi
#ifdef USE_MPI
#ifdef CHECK_ERRORS
        CHARACTER(len=MPI_MAX_ERROR_STRING) :: msg
        INTEGER :: msg_len
        INTEGER(MPI_CTL_KIND) :: IERROR2
        IF (IERROR /= MPI_SUCCESS) THEN
            CALL MPI_ERROR_STRING(IERROR, msg, msg_len, IERROR2)
            IF (PRESENT(mpi)) THEN
                    PRINT*, mpi%me, "||", trim(msg), " in ", fname, " at ", ln
            ELSE
                    PRINT*, trim(msg)
                    PRINT*, " in ", fname, " at ", ln
            ENDIF

            CALL MPI_ABORT(MPI_COMM_WORLD, 111, IERROR2)
            CALL MPI_FINALIZE(IERROR2)
            STOP 111 
        ENDIF
#endif
#endif
    ENDSUBROUTINE
END MODULE  MPI_UTILITIES_MODULE
