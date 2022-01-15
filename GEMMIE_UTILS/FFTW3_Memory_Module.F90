MODULE FFTW3_Memory
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PRIVATE

    INCLUDE 'fftw3.f03'
    
    TYPE :: FFTW_MEM_LIST
        TYPE(C_PTR) :: ptr= C_NULL_PTR
        LOGICAL :: free=.TRUE.
        INTEGER(C_INTPTR_T) :: mem_len
        TYPE( FFTW_MEM_LIST), POINTER :: next=>NULL()
    ENDTYPE

    TYPE(FFTW_MEM_LIST), POINTER :: FFTW_MEM_PULL=>NULL()

    INTERFACE FFTW_GET_MEMORY
        MODULE PROCEDURE FFTW_GET_MEMORY_32
        MODULE PROCEDURE FFTW_GET_MEMORY_64
    ENDINTERFACE

    PUBLIC :: FFTW_GET_MEMORY
    PUBLIC :: FFTW_FREE_MEMORY
    PUBLIC :: FFTW_DESTROY_PULL 


CONTAINS

    SUBROUTINE FFTW_GET_MEMORY_32(length, ptr, len_th)
        INTEGER(L_INT), INTENT(IN) :: length
        TYPE(C_PTR), INTENT(OUT) :: ptr
        INTEGER(W_INT), INTENT(IN) :: len_th
        INTEGER(C_INTPTR_T) :: th64, len64
        len64=INT(length, KIND=C_INTPTR_T)
        th64=INT(len_th, KIND=C_INTPTR_T)
        CALL FFTW_GET_MEMORY_FROM_LIST(len64, FFTW_MEM_PULL, ptr, th64)
    ENDSUBROUTINE

    SUBROUTINE FFTW_GET_MEMORY_64(length, ptr, len_th)
        INTEGER(C_INTPTR_T), INTENT(IN) :: length
        TYPE(C_PTR), INTENT(OUT) :: ptr
        INTEGER, INTENT(IN) :: len_th
        INTEGER(C_INTPTR_T) :: th64
        th64=INT(len_th, KIND=C_INTPTR_T)
        CALL FFTW_GET_MEMORY_FROM_LIST(length, FFTW_MEM_PULL, ptr, th64)
    ENDSUBROUTINE

    SUBROUTINE FFTW_FREE_MEMORY(ptr, IERROR)
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        CALL FFTW_FREE_MEMORY_FROM_LIST(FFTW_MEM_PULL, ptr, IERROR)
    ENDSUBROUTINE

    SUBROUTINE FFTW_GET_MEMORY_FROM_LIST(length, mem_list, ptr, len_th)
        INTEGER(C_INTPTR_T), INTENT(IN) :: length
        TYPE( FFTW_MEM_LIST), POINTER, INTENT(INOUT) :: mem_list
        TYPE(C_PTR), INTENT(OUT) :: ptr
        INTEGER(C_INTPTR_T), OPTIONAL, INTENT(IN) :: len_th

        TYPE( FFTW_MEM_LIST), POINTER :: elem, elem_min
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
            RETURN
        ENDIF

        ALLOCATE(mem_list)
        CALL ALLOCATE_ELEM(length, mem_list)
        ptr=mem_list%ptr
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_ELEM(length, elem)
        INTEGER(C_INTPTR_T), INTENT(IN) :: length
        TYPE( FFTW_MEM_LIST),  INTENT(INOUT) :: elem
        elem%ptr=fftw_alloc_complex(length)
        elem%mem_len=length
        elem%free=.FALSE.
        elem%next=>NULL()
    ENDSUBROUTINE

    SUBROUTINE FFTW_FREE_MEMORY_FROM_LIST(mem_list, ptr, IERROR)
        TYPE( FFTW_MEM_LIST), POINTER, INTENT(IN) :: mem_list
        TYPE(C_PTR), INTENT(IN) :: ptr
        INTEGER, INTENT(OUT) :: IERROR
        TYPE( FFTW_MEM_LIST), POINTER :: elem
        elem=>mem_list
        IERROR=0
        DO WHILE (ASSOCIATED(elem))
            IF (C_ASSOCIATED(ptr, elem%ptr)  ) THEN
                IF (elem%free) THEN
                    IERROR=1
                    RETURN
                ENDIF
                elem%free=.TRUE.
                RETURN
            ENDIF
            elem=>elem%next
        ENDDO
        IERROR=2
    ENDSUBROUTINE


    SUBROUTINE FFTW_DESTROY_PULL()
        CALL FFTW_DESTROY_MEM_LIST(FFTW_MEM_PULL)
    ENDSUBROUTINE

    RECURSIVE SUBROUTINE FFTW_DESTROY_MEM_LIST(mem_list)
        TYPE( FFTW_MEM_LIST), POINTER, INTENT(INOUT) :: mem_list
        IF (.NOT. ASSOCIATED(mem_list)) RETURN
        CALL fftw3_free(mem_list%ptr)
        CALL FFTW_DESTROY_MEM_LIST(mem_list%next)
        DEALLOCATE(mem_list)
        mem_list=>NULL()
    ENDSUBROUTINE
        
ENDMODULE
