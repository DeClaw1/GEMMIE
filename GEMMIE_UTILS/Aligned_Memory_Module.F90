MODULE ALIGNED_MEMORY_MANAGER
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PRIVATE

    INCLUDE 'fftw3.f03'

    TYPE :: MEM_LIST_ELEM
        TYPE(C_PTR) :: ptr= C_NULL_PTR
        INTEGER(C_INTPTR_T) :: mem_len
        TYPE( MEM_LIST_ELEM), POINTER :: next=>NULL()
    ENDTYPE

    TYPE :: MEMORY_POOL_TYPE
        TYPE(MEM_LIST_ELEM), POINTER :: mem_in_use=>NULL()
        TYPE(MEM_LIST_ELEM), POINTER :: mem_free=>NULL()
    ENDTYPE

    TYPE (MEMORY_POOL_TYPE), SAVE :: MAIN_MEM_POOL

    INTEGER(C_INTPTR_T), SAVE :: ALLOC_LEN=0
    INTEGER(C_INTPTR_T), SAVE :: IN_USE_LEN=0
    INTEGER(C_INTPTR_T), PARAMETER :: TWO_INT64=2_C_INTPTR_T

    INTERFACE GET_ALIGNED_MEMORY
        MODULE PROCEDURE GET_ALIGNED_MEMORY_32
        MODULE PROCEDURE GET_ALIGNED_MEMORY_64
    ENDINTERFACE
    
    INTERFACE ALLOCATE_GEMMIE_BUFFER
        MODULE PROCEDURE ALLOC_COMPLEX_BUFFER_1
        MODULE PROCEDURE ALLOC_COMPLEX_BUFFER_2
        MODULE PROCEDURE ALLOC_REAL_BUFFER_1
        MODULE PROCEDURE ALLOC_REAL_BUFFER_2
        MODULE PROCEDURE ALLOC_COMPLEX_BUFFER_1_INT
        MODULE PROCEDURE ALLOC_COMPLEX_BUFFER_2_INT
        MODULE PROCEDURE ALLOC_REAL_BUFFER_1_INT
        MODULE PROCEDURE ALLOC_REAL_BUFFER_2_INT
    ENDINTERFACE
    
    INTERFACE FREE_GEMMIE_BUFFER
        MODULE PROCEDURE DEALLOC_COMPLEX_BUFFER_1
        MODULE PROCEDURE DEALLOC_COMPLEX_BUFFER_2
        MODULE PROCEDURE DEALLOC_COMPLEX_BUFFER_3
        MODULE PROCEDURE DEALLOC_COMPLEX_BUFFER_4
        MODULE PROCEDURE DEALLOC_COMPLEX_BUFFER_7
        MODULE PROCEDURE DEALLOC_REAL_BUFFER_1
        MODULE PROCEDURE DEALLOC_REAL_BUFFER_2
    ENDINTERFACE

    PUBLIC :: GET_ALIGNED_MEMORY
    PUBLIC :: FREE_ALIGNED_MEMORY
    PUBLIC :: DEALLOCATE_ALIGNED_MEMORY
    PUBLIC :: DESTROY_MEMORY_POOL 
    PUBLIC :: GET_ALIGNED_MEM_INFO

    PUBLIC :: GEMMIE_COMPLEX_ALLOCATOR, GEMMIE_COMPLEX_ALLOCATOR_ZERO_TOL
    PUBLIC :: GEMMIE_COMPLEX_DEALLOCATOR
    
    PUBLIC :: ALLOCATE_GEMMIE_BUFFER
    PUBLIC :: FREE_GEMMIE_BUFFER
CONTAINS

    FUNCTION GEMMIE_COMPLEX_ALLOCATOR(N) RESULT(ptr) BIND(C)
        INTEGER(C_INTPTR_T),VALUE::N
        TYPE(C_PTR)::ptr
        INTEGER :: th
#ifndef forced_dealloc
        th=HUGE(th)
#else
        th=0
#endif
        CALL GET_ALIGNED_MEMORY(N, th, ptr)
    ENDFUNCTION
    
    FUNCTION GEMMIE_COMPLEX_ALLOCATOR_ZERO_TOL(N) RESULT(ptr) BIND(C)
        INTEGER(C_INTPTR_T),VALUE::N
        TYPE(C_PTR)::ptr
        INTEGER :: th
        th=0
        CALL GET_ALIGNED_MEMORY(N, th, ptr)
    ENDFUNCTION

    SUBROUTINE GEMMIE_COMPLEX_DEALLOCATOR(ptr) BIND(C) 
        TYPE(C_PTR),VALUE::ptr
        INTEGER :: IERROR
        CALL FREE_ALIGNED_MEMORY(ptr, IERROR)
        IF (IERROR==1) THEN
            PRINT*, 'ERROR: ',  "UNKNOWN POINTER TO FREE ALIGNED MEMORY"
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE ALLOC_COMPLEX_BUFFER_1(N, p)
        INTEGER(C_INTPTR_T), INTENT(IN) ::N
        COMPLEX(DP), POINTER, INTENT(INOUT) :: p(:)
        TYPE(C_PTR)::ptr
        ptr=GEMMIE_COMPLEX_ALLOCATOR(N)
        CALL C_F_POINTER(ptr, p, [N])        
    ENDSUBROUTINE

    SUBROUTINE ALLOC_COMPLEX_BUFFER_2(N1, N2,  p)
        INTEGER(C_INTPTR_T), INTENT(IN) ::N1, N2
        COMPLEX(DP), POINTER, INTENT(INOUT) :: p(:, :)
        TYPE(C_PTR)::ptr
        ptr=GEMMIE_COMPLEX_ALLOCATOR(N1*N2)
        CALL C_F_POINTER(ptr, p, [N1, N2])        
    ENDSUBROUTINE
    
    SUBROUTINE ALLOC_REAL_BUFFER_1_INT(N, p)
        INTEGER, INTENT(IN) ::N
        REAL(DP), POINTER, INTENT(INOUT) :: p(:)
        INTEGER(C_INTPTR_T) :: M
        M=N
        CALL ALLOCATE_GEMMIE_BUFFER(M, p)
    ENDSUBROUTINE
    
    SUBROUTINE ALLOC_REAL_BUFFER_2_INT(N1, N2, p)
        INTEGER, INTENT(IN) ::N1, N2
        REAL(DP), POINTER, INTENT(INOUT) :: p(:,:)
        INTEGER(C_INTPTR_T) :: M1, M2
        M1=N1
        M2=N2
        CALL ALLOCATE_GEMMIE_BUFFER(M1, M2, p)
    ENDSUBROUTINE
    
    SUBROUTINE ALLOC_COMPLEX_BUFFER_1_INT(N, p)
        INTEGER, INTENT(IN) ::N
        COMPLEX(DP), POINTER, INTENT(INOUT) :: p(:)
        INTEGER(C_INTPTR_T) :: M
        M=N
        CALL ALLOCATE_GEMMIE_BUFFER(M, p)
    ENDSUBROUTINE
    
    SUBROUTINE ALLOC_COMPLEX_BUFFER_2_INT(N1, N2, p)
        INTEGER, INTENT(IN) ::N1, N2
        COMPLEX(DP), POINTER, INTENT(INOUT) :: p(:,:)
        INTEGER(C_INTPTR_T) :: M1, M2
        M1=N1
        M2=N2
        CALL ALLOCATE_GEMMIE_BUFFER(M1, M2, p)
    ENDSUBROUTINE
    
    SUBROUTINE ALLOC_REAL_BUFFER_1(N, p)
        INTEGER(C_INTPTR_T), INTENT(IN) ::N
        REAL(DP), POINTER, INTENT(INOUT) :: p(:)
        TYPE(C_PTR)::ptr
        INTEGER(C_INTPTR_T) :: M
        M=N/TWO_INT64 + MODULO(N,  TWO_INT64)
        ptr=GEMMIE_COMPLEX_ALLOCATOR(M)
        CALL C_F_POINTER(ptr, p, [N])
    ENDSUBROUTINE

    SUBROUTINE ALLOC_REAL_BUFFER_2(N1, N2,  p)
        INTEGER(C_INTPTR_T), INTENT(IN) ::N1, N2
        REAL(DP), POINTER, INTENT(INOUT) :: p(:, :)
        TYPE(C_PTR)::ptr
        INTEGER(C_INTPTR_T) :: M
        M=N1*N2
        M=M/TWO_INT64+MODULO(M, TWO_INT64)
        ptr=GEMMIE_COMPLEX_ALLOCATOR(M)
        CALL C_F_POINTER(ptr, p, [N1, N2])        
    ENDSUBROUTINE
    
    SUBROUTINE DEALLOC_COMPLEX_BUFFER_1(p)
        COMPLEX(DP), POINTER, INTENT(INOUT) :: p(:)
        TYPE(C_PTR)::ptr
        IF (.NOT. ASSOCIATED(p)) RETURN
        ptr=C_LOC(p)
        CALL GEMMIE_COMPLEX_DEALLOCATOR(ptr)
    ENDSUBROUTINE
    SUBROUTINE DEALLOC_COMPLEX_BUFFER_2(p)
        COMPLEX(DP), POINTER, INTENT(INOUT) :: p(:,:)
        TYPE(C_PTR)::ptr
        IF (.NOT. ASSOCIATED(p)) RETURN
        ptr=C_LOC(p)
        CALL GEMMIE_COMPLEX_DEALLOCATOR(ptr)
    ENDSUBROUTINE
    SUBROUTINE DEALLOC_COMPLEX_BUFFER_3(p)
        COMPLEX(DP), POINTER, INTENT(INOUT) :: p(:, : ,:)
        TYPE(C_PTR)::ptr
        IF (.NOT. ASSOCIATED(p)) RETURN
        ptr=C_LOC(p)
        CALL GEMMIE_COMPLEX_DEALLOCATOR(ptr)
    ENDSUBROUTINE
    SUBROUTINE DEALLOC_COMPLEX_BUFFER_4(p)
        COMPLEX(DP), POINTER, INTENT(INOUT) :: p(:,:,:,:)
        TYPE(C_PTR)::ptr
        IF (.NOT. ASSOCIATED(p)) RETURN
        ptr=C_LOC(p)
        CALL GEMMIE_COMPLEX_DEALLOCATOR(ptr)
    ENDSUBROUTINE
    SUBROUTINE DEALLOC_COMPLEX_BUFFER_7(p)
        COMPLEX(DP), POINTER, INTENT(INOUT) :: p(:,:,:,:,:,:,:)
        TYPE(C_PTR)::ptr
        IF (.NOT. ASSOCIATED(p)) RETURN
        ptr=C_LOC(p)
        CALL GEMMIE_COMPLEX_DEALLOCATOR(ptr)
    ENDSUBROUTINE
    
    SUBROUTINE DEALLOC_REAL_BUFFER_1(p)
        REAL(DP), POINTER, INTENT(INOUT) :: p(:)
        TYPE(C_PTR)::ptr
        IF (.NOT. ASSOCIATED(p)) RETURN
        ptr=C_LOC(p)
        CALL GEMMIE_COMPLEX_DEALLOCATOR(ptr)
    ENDSUBROUTINE
    SUBROUTINE DEALLOC_REAL_BUFFER_2(p)
        REAL(DP), POINTER, INTENT(INOUT) :: p(:,:)
        TYPE(C_PTR)::ptr
        IF (.NOT. ASSOCIATED(p)) RETURN
        ptr=C_LOC(p)
        CALL GEMMIE_COMPLEX_DEALLOCATOR(ptr)
    ENDSUBROUTINE

    SUBROUTINE GET_ALIGNED_MEMORY_32(length,  len_th, ptr)
        INTEGER(L_INT), INTENT(IN) :: length
        INTEGER(W_INT), INTENT(IN) :: len_th
        TYPE(C_PTR), INTENT(OUT) :: ptr
        INTEGER(C_INTPTR_T) :: th64, len64
        len64=INT(length, KIND=C_INTPTR_T)
        th64=INT(len_th, KIND=C_INTPTR_T)
        CALL GET_MEMORY_FROM_POOL(MAIN_MEM_POOL, len64, th64, ptr) 
    ENDSUBROUTINE

    SUBROUTINE GET_ALIGNED_MEMORY_64(length, len_th, ptr)
        INTEGER(C_INTPTR_T), INTENT(IN) :: length
        INTEGER, INTENT(IN) :: len_th
        TYPE(C_PTR), INTENT(OUT) :: ptr
        INTEGER(C_INTPTR_T) :: th64
        th64=INT(len_th, KIND=C_INTPTR_T)
        CALL GET_MEMORY_FROM_POOL(MAIN_MEM_POOL, length, th64, ptr) 
    ENDSUBROUTINE

    SUBROUTINE FREE_ALIGNED_MEMORY(ptr, IERROR)
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
#ifndef forced_dealloc
        CALL FREE_MEMORY_FROM_POOL(MAIN_MEM_POOL, ptr, IERROR)
#else
        CALL DEALLOCATE_MEMORY_FROM_POOL(MAIN_MEM_POOL, ptr, IERROR)
#endif
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_ALIGNED_MEMORY(ptr, IERROR)
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        CALL DEALLOCATE_MEMORY_FROM_POOL(MAIN_MEM_POOL, ptr, IERROR)
    ENDSUBROUTINE


    SUBROUTINE GET_MEMORY_FROM_POOL(mem_pull, length, len_th, ptr)
        TYPE(MEMORY_POOL_TYPE), INTENT(INOUT) :: mem_pull
        INTEGER(C_INTPTR_T), INTENT(IN) :: length, len_th
        TYPE(C_PTR), INTENT(OUT) :: ptr
        TYPE( MEM_LIST_ELEM), POINTER :: elem
        INTEGER(C_INTPTR_T)  :: dlen_min
        elem=>NULL()
        dlen_min=HUGE(dlen_min)
        CALL GET_MEMORY_FROM_LIST_REC(mem_pull%mem_free, length, &
            len_th, dlen_min, elem)

        IF (.NOT. ASSOCIATED(elem)) THEN
            CALL ALLOCATE_ELEM(length, elem)
        ELSE
            IN_USE_LEN=IN_USE_LEN+elem%mem_len
        ENDIF
        elem%next=>mem_pull%mem_in_use
        mem_pull%mem_in_use=>elem
        ptr=elem%ptr
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_ELEM(length, elem)
        INTEGER(C_INTPTR_T), INTENT(IN) :: length
        TYPE( MEM_LIST_ELEM), POINTER,  INTENT(INOUT) :: elem
        COMPLEX(DP), POINTER :: p(:)
        ALLOCATE(elem)
        elem%ptr=fftw_alloc_complex(length)
        CALL C_F_POINTER(elem%ptr, p, [length])
        p=C_ZERO
        elem%mem_len=length
        elem%next=>NULL()
        ALLOC_LEN=ALLOC_LEN+length
        IN_USE_LEN=IN_USE_LEN+length

    ENDSUBROUTINE

    RECURSIVE SUBROUTINE GET_MEMORY_FROM_LIST_REC(mem_list, length, dlen_th, dlen_min, elem_free)
        TYPE( MEM_LIST_ELEM), POINTER, INTENT(INOUT) :: mem_list
        INTEGER(C_INTPTR_T), INTENT(IN) :: length, dlen_th
        INTEGER(C_INTPTR_T), INTENT(INOUT) ::  dlen_min
        TYPE( MEM_LIST_ELEM), POINTER, INTENT(INOUT) :: elem_free
        INTEGER(C_INTPTR_T)  :: dlen
        IF (.NOT. ASSOCIATED(mem_list)) RETURN

        dlen=mem_list%mem_len-length
        IF (dlen==0) THEN
            elem_free=>mem_list
            mem_list=>mem_list%next 
            RETURN
        ELSEIF (dlen>0 .AND. dlen< dlen_min .AND. dlen <dlen_th ) THEN
            dlen_min=dlen
            elem_free=>mem_list
        ENDIF
        CALL GET_MEMORY_FROM_LIST_REC(mem_list%next, length, dlen_th, dlen_min, elem_free)
        IF (ASSOCIATED(elem_free, mem_list)) mem_list=>mem_list%next 
    ENDSUBROUTINE

    SUBROUTINE FREE_MEMORY_FROM_POOL(mem_pull, ptr, IERROR)
        TYPE(MEMORY_POOL_TYPE), INTENT(INOUT) :: mem_pull
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        TYPE( MEM_LIST_ELEM), POINTER :: elem_free
        CALL FREE_MEMORY_FROM_LIST_REC(mem_pull%mem_in_use, ptr, elem_free, IERROR)
        IF (IERROR/=0) RETURN
        IN_USE_LEN=IN_USE_LEN-elem_free%mem_len
        elem_free%next=>mem_pull%mem_free
        mem_pull%mem_free=>elem_free
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_MEMORY_FROM_POOL(mem_pull, ptr, IERROR)
        TYPE(MEMORY_POOL_TYPE), INTENT(INOUT) :: mem_pull
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        TYPE( MEM_LIST_ELEM), POINTER :: elem_free
        CALL FREE_MEMORY_FROM_LIST_REC(mem_pull%mem_in_use, ptr, elem_free, IERROR)
        IF (IERROR/=0) RETURN
        IN_USE_LEN=IN_USE_LEN-elem_free%mem_len
        ALLOC_LEN=ALLOC_LEN-elem_free%mem_len
        CALL fftw_free(elem_free%ptr)
    ENDSUBROUTINE

    RECURSIVE SUBROUTINE FREE_MEMORY_FROM_LIST_REC(mem_list, ptr, elem_free, IERROR)
        TYPE( MEM_LIST_ELEM), POINTER, INTENT(INOUT) :: mem_list
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        TYPE( MEM_LIST_ELEM), POINTER, INTENT(OUT) :: elem_free
        IF (.NOT. ASSOCIATED(mem_list)) THEN
            IERROR=1
            elem_free=>NULL()
            RETURN
        ENDIF
        IF (C_ASSOCIATED(ptr, mem_list%ptr)  ) THEN
            elem_free=>mem_list
            mem_list=>mem_list%next
            elem_free%next=>NULL()
            IERROR=0
            RETURN
        ENDIF
        IF (ASSOCIATED(mem_list%next)) THEN
            CALL FREE_MEMORY_FROM_LIST_REC(mem_list%next, ptr, elem_free, IERROR)
        ELSE
            IERROR=1
            elem_free=>NULL()
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE DESTROY_MEMORY_POOL(mem_pull)
        TYPE(MEMORY_POOL_TYPE), INTENT(INOUT) :: mem_pull
        CALL DESTROY_MEM_LIST(mem_pull%mem_in_use)
        CALL DESTROY_MEM_LIST(mem_pull%mem_free)
    ENDSUBROUTINE

    RECURSIVE SUBROUTINE DESTROY_MEM_LIST(mem_list)
        TYPE( MEM_LIST_ELEM), POINTER, INTENT(INOUT) :: mem_list
        IF (.NOT. ASSOCIATED(mem_list)) RETURN
        CALL fftw_free(mem_list%ptr)
        CALL DESTROY_MEM_LIST(mem_list%next)
        DEALLOCATE(mem_list)
        mem_list=>NULL()
    ENDSUBROUTINE

    SUBROUTINE GET_ALIGNED_MEM_INFO(len_alloc, len_in_use)
        REAL(DP), INTENT(OUT) :: len_alloc, len_in_use
        len_alloc=REAL(ALLOC_LEN, DP)*R_SIZE_GB*R_TWO
        len_in_use=REAL(IN_USE_LEN, DP)*R_SIZE_GB*R_TWO
    ENDSUBROUTINE    
ENDMODULE
