MODULE FFTW3_Memory
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PRIVATE

    INCLUDE 'fftw3.f03'
    
    TYPE :: FFTW3_MEM_LIST
        TYPE(C_PTR) :: ptr= C_NULL_PTR
        LOGICAL :: free=.TRUE.
        INTEGER(C_INTPTR_T) :: mem_len
        TYPE( FFTW3_MEM_LIST), POINTER :: next=>NULL()
    ENDTYPE

    TYPE :: MEMORY_PULL_TYPE
        TYPE(FFTW3_MEM_LIST), POINTER :: mem_in_use=>NULL()
        TYPE(FFTW3_MEM_LIST), POINTER :: mem_free=>NULL()
    ENDTYPE


    TYPE(FFTW3_MEM_LIST), POINTER :: FFTW3_MEM_PULL=>NULL()
    INTEGER(C_INTPTR_T), SAVE :: ALLOC_LEN=0
    INTEGER(C_INTPTR_T), SAVE :: IN_USE_LEN=0

    INTERFACE FFTW3_GET_MEMORY
        MODULE PROCEDURE FFTW3_GET_MEMORY_32
        MODULE PROCEDURE FFTW3_GET_MEMORY_64
    ENDINTERFACE

    PUBLIC :: FFTW3_GET_MEMORY
    PUBLIC :: FFTW3_FREE_MEMORY
    PUBLIC :: FFTW3_DEALLOCATE_MEMORY
    PUBLIC :: FFTW3_DESTROY_PULL 
    PUBLIC :: GET_MEM_INFO

CONTAINS

    SUBROUTINE FFTW3_GET_MEMORY_32(length,  len_th, ptr)
        INTEGER(L_INT), INTENT(IN) :: length
        INTEGER(W_INT), INTENT(IN) :: len_th
        TYPE(C_PTR), INTENT(OUT) :: ptr
        INTEGER(C_INTPTR_T) :: th64, len64
        len64=INT(length, KIND=C_INTPTR_T)
        th64=INT(len_th, KIND=C_INTPTR_T)
        CALL FFTW3_GET_MEMORY_FROM_LIST(len64, FFTW3_MEM_PULL, ptr, th64)
    ENDSUBROUTINE

    SUBROUTINE FFTW3_GET_MEMORY_64(length, len_th, ptr)
        INTEGER(C_INTPTR_T), INTENT(IN) :: length
        INTEGER, INTENT(IN) :: len_th
        TYPE(C_PTR), INTENT(OUT) :: ptr
        INTEGER(C_INTPTR_T) :: th64
        th64=INT(len_th, KIND=C_INTPTR_T)
        CALL FFTW3_GET_MEMORY_FROM_LIST(length, FFTW3_MEM_PULL, ptr, th64)
    ENDSUBROUTINE

    SUBROUTINE FFTW3_FREE_MEMORY(ptr, IERROR)
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        CALL FFTW3_FREE_MEMORY_FROM_LIST(FFTW3_MEM_PULL, ptr, IERROR)
    ENDSUBROUTINE

    SUBROUTINE FFTW3_DEALLOCATE_MEMORY(ptr, IERROR)
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        CALL FFTW3_DEALLOCATE_MEMORY_FROM_LIST(FFTW3_MEM_PULL, ptr, IERROR)
    ENDSUBROUTINE

    SUBROUTINE FFTW3_GET_MEMORY_FROM_LIST(length, mem_list, ptr, len_th)
        INTEGER(C_INTPTR_T), INTENT(IN) :: length
        TYPE( FFTW3_MEM_LIST), POINTER, INTENT(INOUT) :: mem_list
        TYPE(C_PTR), INTENT(OUT) :: ptr
        INTEGER(C_INTPTR_T), OPTIONAL, INTENT(IN) :: len_th

        TYPE( FFTW3_MEM_LIST), POINTER :: elem, elem_min
        INTEGER(C_INTPTR_T)  :: dlen, dlen_min, len_th_max


        elem=>mem_list
        elem_min=>NULL()
        dlen_min=HUGE(dlen_min)
        DO WHILE (ASSOCIATED(elem))
            IF (elem%free) THEN
                dlen=elem%mem_len-length
                IF (dlen==0) THEN
                    ptr=elem%ptr
                    elem%free=.FALSE.
                    IN_USE_LEN=IN_USE_LEN+length
                    RETURN
                ELSEIF (dlen>0 .AND. dlen< dlen_min ) THEN
                    dlen_min=dlen
                    elem_min=>elem
                ENDIF
            ENDIF
            elem=>elem%next
        ENDDO
        len_th_max=HUGE(len_th_max)
        IF (PRESENT(len_th)) len_th_max=len_th

        IF (ASSOCIATED(elem_min) .AND.  dlen_min<=len_th_max) THEN
            ptr=elem_min%ptr
            elem_min%free=.FALSE.
            IN_USE_LEN=IN_USE_LEN+length
            RETURN
        ENDIF
        
        ALLOCATE(elem)
        CALL ALLOCATE_ELEM(length, elem)
        ptr=elem%ptr
        IF (ASSOCIATED (mem_list)) THEN
            elem%next=>mem_list
        ENDIF
        mem_list=>elem
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_ELEM(length, elem)
        INTEGER(C_INTPTR_T), INTENT(IN) :: length
        TYPE( FFTW3_MEM_LIST),  INTENT(INOUT) :: elem
        elem%ptr=fftw_alloc_complex(length)
        elem%mem_len=length
        elem%free=.FALSE.
        elem%next=>NULL()
        ALLOC_LEN=ALLOC_LEN+length
        IN_USE_LEN=IN_USE_LEN+length

    ENDSUBROUTINE

    SUBROUTINE FFTW3_FREE_MEMORY_FROM_LIST(mem_list, ptr, IERROR)
        TYPE( FFTW3_MEM_LIST), POINTER, INTENT(IN) :: mem_list
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        TYPE( FFTW3_MEM_LIST), POINTER :: elem
        elem=>mem_list
        IERROR=0
        DO WHILE (ASSOCIATED(elem))
            IF (C_ASSOCIATED(ptr, elem%ptr)  ) THEN
                IF (elem%free) THEN
                    IERROR=1
                    RETURN
                ENDIF
                elem%free=.TRUE.
                IN_USE_LEN=IN_USE_LEN-elem%mem_len
                RETURN
            ENDIF
            elem=>elem%next
        ENDDO
        IERROR=2
    ENDSUBROUTINE

    SUBROUTINE GET_MEMORY_FROM_PUL(mem_pull, length, len_th, ptr)
        TYPE(MEMORY_PULL_TYPE), INTENT(INOUT) :: mem_pull
        INTEGER(C_INTPTR_T), INTENT(IN) :: length, len_th
        TYPE(C_PTR), INTENT(OUT) :: ptr
        TYPE( FFTW3_MEM_LIST), POINTER :: elem_free
    ENDSUBROUTINE

    SUBROUTINE FREE_MEMORY_FROM_PUL(mem_pull, ptr, IERROR)
        TYPE(MEMORY_PULL_TYPE), INTENT(INOUT) :: mem_pull
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        TYPE( FFTW3_MEM_LIST), POINTER :: elem_free
        CALL FFTW3_FREE_MEMORY_FROM_LIST_REC(mem_pull%mem_in_use, ptr, elem_free, IERROR)
        IF (IERROR/=0) RETURN
        IN_USE_LEN=IN_USE_LEN-elem_free%mem_len
        elem_free%next=>mem_pull%mem_free
        mem_pull%mem_free=>elem_free
    ENDSUBROUTINE

    RECURSIVE SUBROUTINE FFTW3_FREE_MEMORY_FROM_LIST_REC(mem_list, ptr, elem_free, IERROR)
        TYPE( FFTW3_MEM_LIST), POINTER, INTENT(INOUT) :: mem_list
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        TYPE( FFTW3_MEM_LIST), POINTER, INTENT(OUT) :: elem_free
        TYPE( FFTW3_MEM_LIST), POINTER :: elem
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
            CALL FFTW3_FREE_MEMORY_FROM_LIST_REC(mem_list%next, ptr, elem_free, IERROR)
        ELSE
            IERROR=1
            elem_free=>NULL()
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE FFTW3_DEALLOCATE_MEMORY_FROM_LIST(mem_list, ptr, IERROR)
        TYPE( FFTW3_MEM_LIST), POINTER, INTENT(INOUT) :: mem_list
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        TYPE( FFTW3_MEM_LIST), POINTER :: elem

        IF (.NOT. ASSOCIATED(mem_list)) THEN
            IERROR=3
            RETURN
        ENDIF

        IF (C_ASSOCIATED(ptr, mem_list%ptr)  ) THEN
            CALL DEALLOCATE_ELEM(mem_list, IERROR)
            RETURN
        ENDIF

        elem=>mem_list
        
        DO WHILE ( ASSOCIATED(elem%next))
            IF (C_ASSOCIATED(ptr, elem%next%ptr)  ) THEN
                CALL DEALLOCATE_ELEM(elem%next, IERROR)
                RETURN
            ENDIF
            elem=>elem%next
        ENDDO
        IERROR=2
    ENDSUBROUTINE

    SUBROUTINE DEALLOCATE_ELEM(elem, IERROR)
        TYPE( FFTW3_MEM_LIST),  INTENT(INOUT), POINTER :: elem
        INTEGER, INTENT(OUT) :: IERROR
        TYPE( FFTW3_MEM_LIST),   POINTER :: tmp
        tmp=>elem
        elem=>elem%next
        IERROR=0
        IF (tmp%free) THEN
            IERROR=1
            RETURN
        ENDIF

        ALLOC_LEN=ALLOC_LEN-tmp%mem_len
        IN_USE_LEN=IN_USE_LEN-tmp%mem_len
        CALL fftw_free(tmp%ptr)
        DEALLOCATE(tmp)
    ENDSUBROUTINE

    SUBROUTINE FFTW3_DESTROY_PULL()
        CALL FFTW3_DESTROY_MEM_LIST(FFTW3_MEM_PULL)
        ALLOC_LEN=0
        IN_USE_LEN=0
    ENDSUBROUTINE

    RECURSIVE SUBROUTINE FFTW3_DESTROY_MEM_LIST(mem_list)
        TYPE( FFTW3_MEM_LIST), POINTER, INTENT(INOUT) :: mem_list
        IF (.NOT. ASSOCIATED(mem_list)) RETURN
        CALL fftw_free(mem_list%ptr)
        CALL FFTW3_DESTROY_MEM_LIST(mem_list%next)
        DEALLOCATE(mem_list)
        mem_list=>NULL()
    ENDSUBROUTINE

    SUBROUTINE GET_MEM_INFO(len_alloc, len_in_use)
        REAL(DP), INTENT(OUT) :: len_alloc, len_in_use
        len_alloc=REAL(ALLOC_LEN, DP)*R_SIZE_GB*R_TWO
        len_in_use=REAL(IN_USE_LEN, DP)*R_SIZE_GB*R_TWO
    ENDSUBROUTINE    
ENDMODULE
