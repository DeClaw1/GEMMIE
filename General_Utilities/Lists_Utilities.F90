MODULE  LISTS_UTILITIES
    USE ISO_C_BINDING
    USE ARRAYS_UTILITIES
    IMPLICIT NONE
    PRIVATE

    INTEGER, PARAMETER :: KIND32=C_INT32_T
    INTEGER, PARAMETER :: KIND64=C_INT64_T
    INTEGER, PARAMETER :: DP=C_DOUBLE


    TYPE LIST_ELEM_INTEGER64
        INTEGER(KIND64)  :: val =-HUGE(1)
        TYPE (LIST_ELEM_INTEGER64), POINTER :: next=>NULL()
    ENDTYPE

    TYPE VALS_LIST_INTEGER64
        INTEGER :: N=0
        TYPE (LIST_ELEM_INTEGER64), POINTER :: list=>NULL()
    ENDTYPE

    TYPE LIST_ELEM_INTEGER32
        INTEGER(KIND32)  :: val =-HUGE(1)
        TYPE (LIST_ELEM_INTEGER32), POINTER :: next=>NULL()
    ENDTYPE

    TYPE VALS_LIST_INTEGER32
        INTEGER :: N=0
        TYPE (LIST_ELEM_INTEGER32), POINTER :: list=>NULL()
    ENDTYPE

    TYPE LIST_ELEM_REAL
        REAL(DP)  :: val =-HUGE(1.0_DP)
        TYPE (LIST_ELEM_REAL), POINTER :: next=>NULL()
    ENDTYPE

    TYPE LIST_ELEM_REAL1D
        REAL(DP), ALLOCATABLE  :: val(:)
        TYPE (LIST_ELEM_REAL1D), POINTER :: next=>NULL()
    ENDTYPE

    TYPE LIST_ELEM_REAL2D
        REAL(DP), ALLOCATABLE  :: val(:,:)
        TYPE (LIST_ELEM_REAL2D), POINTER :: next=>NULL()
    ENDTYPE
    
    TYPE LIST_ELEM_COMPLEX1D
        COMPLEX(DP), ALLOCATABLE  :: val(:)
        TYPE (LIST_ELEM_COMPLEX1D), POINTER :: next=>NULL()
    ENDTYPE

    TYPE LIST_ELEM_COMPLEX2D
        COMPLEX(DP), ALLOCATABLE  :: val(:,:)
        TYPE (LIST_ELEM_COMPLEX2D), POINTER :: next=>NULL()
    ENDTYPE
    
    TYPE LIST_ELEM_STRING
        CHARACTER(len=:), ALLOCATABLE  :: val
        TYPE (LIST_ELEM_STRING), POINTER :: next=>NULL()
    ENDTYPE

    TYPE VALS_LIST_REAL
        INTEGER :: N=0
        TYPE (LIST_ELEM_REAL), POINTER :: list=>NULL()
    ENDTYPE
    TYPE VALS_LIST_REAL1D
        INTEGER :: N=0
        TYPE (LIST_ELEM_REAL1D), POINTER :: list=>NULL()
    ENDTYPE

    TYPE VALS_LIST_COMPLEX1D
        INTEGER :: N=0
        TYPE (LIST_ELEM_COMPLEX1D), POINTER :: list=>NULL()
    ENDTYPE

    TYPE VALS_LIST_REAL2D
        INTEGER :: N=0
        TYPE (LIST_ELEM_REAL2D), POINTER :: list=>NULL()
    ENDTYPE

    TYPE VALS_LIST_COMPLEX2D
        INTEGER :: N=0
        TYPE (LIST_ELEM_COMPLEX2D), POINTER :: list=>NULL()
    ENDTYPE

    TYPE VALS_LIST_INT
        INTEGER :: N=0
        TYPE (LIST_ELEM_INTEGER32), POINTER :: list=>NULL()
    ENDTYPE

    TYPE VALS_LIST_INT64
        INTEGER :: N=0
        TYPE (LIST_ELEM_INTEGER64), POINTER :: list=>NULL()
    ENDTYPE
    
    TYPE VALS_LIST_STRING
        INTEGER :: N=0
        TYPE (LIST_ELEM_STRING), POINTER :: list=>NULL()
    ENDTYPE
    
    INTERFACE ADD_TO_LIST
        MODULE PROCEDURE ADD_TO_LIST_REAL
        MODULE PROCEDURE ADD_TO_LIST_REAL1D
        MODULE PROCEDURE ADD_TO_LIST_COMPLEX1D
        MODULE PROCEDURE ADD_TO_LIST_REAL2D
        MODULE PROCEDURE ADD_TO_LIST_COMPLEX2D
        MODULE PROCEDURE ADD_TO_LIST_INTEGER32
        MODULE PROCEDURE ADD_TO_LIST_INTEGER64
        MODULE PROCEDURE ADD_TO_LIST_STRING



        MODULE PROCEDURE ADD_TO_VLIST_REAL
        MODULE PROCEDURE ADD_TO_VLIST_REAL1D
        MODULE PROCEDURE ADD_TO_VLIST_COMPLEX1D
        MODULE PROCEDURE ADD_TO_VLIST_REAL2D
        MODULE PROCEDURE ADD_TO_VLIST_COMPLEX2D
        MODULE PROCEDURE ADD_TO_VLIST_STRING
        MODULE PROCEDURE ADD_TO_VLIST_INTEGER32
    ENDINTERFACE

    INTERFACE ADD_TO_LIST_NEXT
        MODULE PROCEDURE ADD_TO_LIST_REAL_NEXT
        MODULE PROCEDURE ADD_TO_LIST_INTEGER32_NEXT
    ENDINTERFACE

    INTERFACE ADD_TO_LIST_SORTED
        MODULE PROCEDURE SORTED_ADD_TO_LIST_INTEGER32
        MODULE PROCEDURE SORTED_ADD_TO_LIST_REAL
    ENDINTERFACE

    INTERFACE LIST_TO_ARRAY
        MODULE PROCEDURE LIST_TO_ARRAY_REAL
        MODULE PROCEDURE LIST_TO_ARRAY_REAL_DIR
        MODULE PROCEDURE LIST_TO_ARRAY_INTEGER32
        MODULE PROCEDURE LIST_TO_ARRAY_INTEGER32_DIR
        MODULE PROCEDURE LIST_TO_ARRAY_INTEGER64
        MODULE PROCEDURE LIST_TO_ARRAY_INTEGER64_DIR
        MODULE PROCEDURE LIST_TO_ARRAY_REAL1D_DIR
        MODULE PROCEDURE LIST_TO_ARRAY_REAL2D_DIR
        MODULE PROCEDURE LIST_TO_ARRAY_COMPLEX1D_DIR
        MODULE PROCEDURE LIST_TO_ARRAY_COMPLEX2D_DIR
    ENDINTERFACE

    INTERFACE DELETE_LIST
        MODULE PROCEDURE DELETE_LIST_REAL
        MODULE PROCEDURE DELETE_LIST_REAL2D
        MODULE PROCEDURE DELETE_LIST_REAL1D
        MODULE PROCEDURE DELETE_LIST_COMPLEX2D
        MODULE PROCEDURE DELETE_LIST_INTEGER32
        MODULE PROCEDURE DELETE_LIST_INTEGER64
        MODULE PROCEDURE DELETE_LIST_REC_INTEGER32
        MODULE PROCEDURE DELETE_LIST_REC_INTEGER64
        MODULE PROCEDURE DELETE_LIST_REC_REAL
        MODULE PROCEDURE DELETE_LIST_REC_REAL2D
        MODULE PROCEDURE DELETE_LIST_REC_COMPLEX2D
        MODULE PROCEDURE DELETE_LIST_REC_REAL1D
        MODULE PROCEDURE DELETE_LIST_REC_COMPLEX1D
    ENDINTERFACE

    PUBLIC :: ADD_TO_LIST, ADD_TO_LIST_SORTED
    PUBLIC :: LIST_TO_ARRAY
    PUBLIC :: DELETE_LIST
    PUBLIC ::ADD_TO_LIST_NEXT
 

    PUBLIC ::  LIST_ELEM_INTEGER64
    PUBLIC ::  VALS_LIST_INTEGER64
    PUBLIC ::  LIST_ELEM_INTEGER32
    PUBLIC ::  VALS_LIST_INTEGER32
    PUBLIC ::  LIST_ELEM_REAL
    PUBLIC ::  LIST_ELEM_REAL1D
    PUBLIC ::  LIST_ELEM_COMPLEX1D
    PUBLIC ::  LIST_ELEM_REAL2D
    PUBLIC ::  LIST_ELEM_COMPLEX2D
    PUBLIC ::  LIST_ELEM_STRING
    PUBLIC ::  VALS_LIST_REAL
    PUBLIC ::  VALS_LIST_REAL1D
    PUBLIC ::  VALS_LIST_COMPLEX1D
    PUBLIC ::  VALS_LIST_REAL2D
    PUBLIC ::  VALS_LIST_COMPLEX2D
    PUBLIC ::  VALS_LIST_INT
    PUBLIC ::  VALS_LIST_INT64
    PUBLIC ::  VALS_LIST_STRING

    CONTAINS

        SUBROUTINE ADD_TO_LIST_INTEGER32(list_pos, val)
            TYPE(LIST_ELEM_INTEGER32), POINTER, INTENT(INOUT)  :: list_pos
            INTEGER(KIND32), INTENT(IN) :: val
            TYPE(LIST_ELEM_INTEGER32), POINTER  ::  tmp
            ALLOCATE(tmp)
            tmp%val=val
            tmp%next=>list_pos
            list_pos=>tmp
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_LIST_INTEGER64(list_pos, val)
            TYPE(LIST_ELEM_INTEGER64), POINTER, INTENT(INOUT)  :: list_pos
            INTEGER(KIND64), INTENT(IN) :: val
            TYPE(LIST_ELEM_INTEGER64), POINTER  ::  tmp
            ALLOCATE(tmp)
            tmp%val=val
            tmp%next=>list_pos
            list_pos=>tmp
        ENDSUBROUTINE


        SUBROUTINE ADD_TO_LIST_REAL(list_pos, val)
            TYPE(LIST_ELEM_REAL), POINTER, INTENT(INOUT)  :: list_pos
            REAL(DP), INTENT(IN) :: val
            TYPE(LIST_ELEM_REAL), POINTER  ::  tmp
            ALLOCATE(tmp)
            tmp%val=val
            tmp%next=>list_pos
            list_pos=>tmp
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_LIST_REAL1D(list_pos, val)
            TYPE(LIST_ELEM_REAL1D), POINTER, INTENT(INOUT)  :: list_pos
            REAL(DP), INTENT(IN) :: val(:)
            TYPE(LIST_ELEM_REAL1D), POINTER  ::  tmp
            ALLOCATE(tmp)
            ALLOCATE(tmp%val(SIZE(val,1)))
            tmp%val=val
            tmp%next=>list_pos
            list_pos=>tmp
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_LIST_COMPLEX1D(list_pos, val)
            TYPE(LIST_ELEM_COMPLEX1D), POINTER, INTENT(INOUT)  :: list_pos
            COMPLEX(DP), INTENT(IN) :: val(:)
            TYPE(LIST_ELEM_COMPLEX1D), POINTER  ::  tmp
            ALLOCATE(tmp)
            ALLOCATE(tmp%val(SIZE(val,1)))
            tmp%val=val
            tmp%next=>list_pos
            list_pos=>tmp
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_LIST_REAL2D(list_pos, val)
            TYPE(LIST_ELEM_REAL2D), POINTER, INTENT(INOUT)  :: list_pos
            REAL(DP), INTENT(IN) :: val(:,:)
            TYPE(LIST_ELEM_REAL2D), POINTER  ::  tmp
            ALLOCATE(tmp)
            ALLOCATE(tmp%val(SIZE(val,1), SIZE(val,2)))
            tmp%val=val
            tmp%next=>list_pos
            list_pos=>tmp
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_LIST_COMPLEX2D(list_pos, val)
            TYPE(LIST_ELEM_COMPLEX2D), POINTER, INTENT(INOUT)  :: list_pos
            COMPLEX(DP), INTENT(IN) :: val(:,:)
            TYPE(LIST_ELEM_COMPLEX2D), POINTER  ::  tmp
            ALLOCATE(tmp)
            ALLOCATE(tmp%val(SIZE(val,1), SIZE(val,2)))
            tmp%val=val
            tmp%next=>list_pos
            list_pos=>tmp
        ENDSUBROUTINE
        
        SUBROUTINE ADD_TO_LIST_STRING(list_pos, val)
            TYPE(LIST_ELEM_STRING), POINTER, INTENT(INOUT)  :: list_pos
            CHARACTER(len=*), INTENT(IN) :: val
            TYPE(LIST_ELEM_STRING), POINTER  ::  tmp
            ALLOCATE(tmp)
            ALLOCATE(CHARACTER(len=LEN_TRIM(val))::tmp%val)
            tmp%val=TRIM(val)
            tmp%next=>list_pos
            list_pos=>tmp
        ENDSUBROUTINE
        
        SUBROUTINE ADD_TO_VLIST_INTEGER32(v_list, val)
            TYPE(VALS_LIST_INTEGER32), INTENT(INOUT) :: v_list
            INTEGER, INTENT(IN) :: val
            CALL ADD_TO_LIST(v_list%list, val)
            v_list%N=v_list%N+1
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_VLIST_REAL(v_list, val)
            TYPE(VALS_LIST_REAL), INTENT(INOUT) :: v_list
            REAL(DP), INTENT(IN) :: val
            CALL ADD_TO_LIST(v_list%list, val)
            v_list%N=v_list%N+1
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_VLIST_REAL1D(v_list, val)
            TYPE(VALS_LIST_REAL1D), INTENT(INOUT) :: v_list
            REAL(DP), INTENT(IN) :: val(:)
            CALL ADD_TO_LIST(v_list%list, val)
            v_list%N=v_list%N+1
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_VLIST_COMPLEX1D(v_list, val)
            TYPE(VALS_LIST_COMPLEX1D), INTENT(INOUT) :: v_list
            COMPLEX(DP), INTENT(IN) :: val(:)
            CALL ADD_TO_LIST(v_list%list, val)
            v_list%N=v_list%N+1
        ENDSUBROUTINE


        SUBROUTINE ADD_TO_VLIST_REAL2D(v_list, val)
            TYPE(VALS_LIST_REAL2D), INTENT(INOUT) :: v_list
            REAL(DP), INTENT(IN) :: val(:,:)
            CALL ADD_TO_LIST(v_list%list, val)
            v_list%N=v_list%N+1
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_VLIST_COMPLEX2D(v_list, val)
            TYPE(VALS_LIST_COMPLEX2D), INTENT(INOUT) :: v_list
            COMPLEX(DP), INTENT(IN) :: val(:,:)
            CALL ADD_TO_LIST(v_list%list, val)
            v_list%N=v_list%N+1
        ENDSUBROUTINE
        
        SUBROUTINE ADD_TO_VLIST_STRING(v_list, val)
            TYPE(VALS_LIST_STRING), INTENT(INOUT) :: v_list
            CHARACTER(len=*), INTENT(IN) :: val
            CALL ADD_TO_LIST(v_list%list, val)
            v_list%N=v_list%N+1
        ENDSUBROUTINE

        SUBROUTINE SORTED_ADD_TO_LIST_INTEGER32(v_list, val)
            TYPE(VALS_LIST_INTEGER32), INTENT(INOUT) :: v_list
            INTEGER(KIND32), INTENT(IN) :: val
            TYPE(LIST_ELEM_INTEGER32), POINTER  :: elem
            IF (v_list%N==0) THEN
                ALLOCATE(v_list%list)
                v_list%list%val=val
                v_list%list%next=>NULL()
                v_list%N=1
                RETURN
            ELSEIF (v_list%list%val== val) THEN
                RETURN
            ELSEIF (val < v_list%list%val) THEN
                ALLOCATE(elem)
                elem%next=>v_list%list
                elem%val=val
                v_list%list=>elem
                v_list%N=v_list%N+1
                RETURN
            ENDIF

            elem=>v_list%list
            DO WHILE (ASSOCIATED(elem))
                IF (elem%val == val) RETURN
                IF (elem%val < val) THEN
                    IF (ASSOCIATED(elem%next)) THEN
                        IF (elem%next%val > val) THEN
                            CALL ADD_TO_LIST_NEXT(elem, val)
                            v_list%N=v_list%N+1
                            RETURN
                        ELSE
                            elem=>elem%next
                        ENDIF
                    ELSE
                        CALL ADD_TO_LIST_NEXT(elem, val)
                        v_list%N=v_list%N+1
                        RETURN
                    ENDIF
                ELSEIF (ASSOCIATED(elem%next)) THEN
                    elem=>elem%next
                ELSE
                    CALL ADD_TO_LIST_NEXT(elem, val)
                    v_list%N=v_list%N+1
                    RETURN
                ENDIF
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE SORTED_ADD_TO_LIST_REAL(v_list, val)
            TYPE(VALS_LIST_REAL), INTENT(INOUT) :: v_list
            REAL(DP), INTENT(IN) :: val
            TYPE(LIST_ELEM_REAL), POINTER  :: elem
            IF (v_list%N==0) THEN
                ALLOCATE(v_list%list)
                v_list%list%val=val
                v_list%list%next=>NULL()
                v_list%N=1
                RETURN
            ELSEIF (EQ_REALS(v_list%list%val, val)) THEN
                RETURN
            ELSEIF (val < v_list%list%val) THEN
                ALLOCATE(elem)
                elem%next=>v_list%list
                elem%val=val
                v_list%list=>elem
                v_list%N=v_list%N+1
                RETURN
            ENDIF

            elem=>v_list%list
            DO WHILE (ASSOCIATED(elem))
                IF (EQ_REALS(elem%val,  val)) RETURN
                IF (elem%val < val) THEN
                    IF (ASSOCIATED(elem%next)) THEN
                        IF (elem%next%val > val) THEN
                            CALL ADD_TO_LIST_NEXT(elem, val)
                            v_list%N=v_list%N+1
                            RETURN
                        ELSE
                            elem=>elem%next
                        ENDIF
                    ELSE
                        CALL ADD_TO_LIST_NEXT(elem, val)
                        v_list%N=v_list%N+1
                        RETURN
                    ENDIF
                ELSEIF (ASSOCIATED(elem%next)) THEN
                    elem=>elem%next
                ELSE
                    CALL ADD_TO_LIST_NEXT(elem, val)
                    v_list%N=v_list%N+1
                    RETURN
                ENDIF
            ENDDO
        ENDSUBROUTINE


        SUBROUTINE ADD_TO_LIST_REAL_NEXT(list_pos, val)
            TYPE(LIST_ELEM_REAL), INTENT(INOUT)  :: list_pos
            REAL(DP) :: val
            TYPE(LIST_ELEM_REAL), POINTER  ::  tmp
            ALLOCATE(tmp)
            tmp%next=>list_pos%next
            list_pos%next=>tmp
            tmp%val=val
        ENDSUBROUTINE

        SUBROUTINE ADD_TO_LIST_INTEGER32_NEXT(list_pos, val)
            TYPE(LIST_ELEM_INTEGER32), INTENT(INOUT)  :: list_pos
            INTEGER(KIND32) :: val
            TYPE(LIST_ELEM_INTEGER32), POINTER  ::  tmp
            ALLOCATE(tmp)
            tmp%next=>list_pos%next
            list_pos%next=>tmp
            tmp%val=val
        ENDSUBROUTINE



        SUBROUTINE LIST_TO_ARRAY_INTEGER32(v_list, A)
            TYPE(VALS_LIST_INTEGER32), INTENT(IN) :: v_list
            INTEGER(KIND32), ALLOCATABLE, INTENT(INOUT) :: A(:)
            CALL LIST_TO_ARRAY(v_list, 1, A)
        ENDSUBROUTINE

        SUBROUTINE LIST_TO_ARRAY_INTEGER64(v_list, A)
            TYPE(VALS_LIST_INTEGER64), INTENT(IN) :: v_list
            INTEGER(KIND64), ALLOCATABLE, INTENT(INOUT) :: A(:)
            CALL LIST_TO_ARRAY(v_list, 1, A)
        ENDSUBROUTINE


        SUBROUTINE LIST_TO_ARRAY_REAL(v_list, A)
            TYPE(VALS_LIST_REAL), INTENT(IN) :: v_list
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: A(:)
            CALL LIST_TO_ARRAY(v_list, 1, A)
        ENDSUBROUTINE


        SUBROUTINE LIST_TO_ARRAY_INTEGER32_DIR(v_list, dir, A)
            TYPE(VALS_LIST_INTEGER32), INTENT(IN) :: v_list
            INTEGER, INTENT(IN) :: dir
            INTEGER(KIND32), ALLOCATABLE, INTENT(INOUT) :: A(:)
            TYPE(LIST_ELEM_INTEGER32), POINTER  ::  tmp
            INTEGER :: I
            IF (ALLOCATED(A)) DEALLOCATE(A)
            IF (v_list%N<=0) RETURN
            ALLOCATE(A(v_list%N))
            IF (dir==1) THEN
                I=1
            ELSEIF (dir==-1) THEN
                I=v_list%N
            ELSE
                DEALLOCATE(A)
                RETURN
            ENDIF
            tmp=>v_list%list
            DO WHILE(ASSOCIATED(tmp))
                A(I)=tmp%val
                tmp=>tmp%next
                I=I+dir
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE LIST_TO_ARRAY_INTEGER64_DIR(v_list, dir, A)
            TYPE(VALS_LIST_INTEGER64), INTENT(IN) :: v_list
            INTEGER, INTENT(IN) :: dir
            INTEGER(KIND64), ALLOCATABLE, INTENT(INOUT) :: A(:)
            TYPE(LIST_ELEM_INTEGER64), POINTER  ::  tmp
            INTEGER :: I
            IF (ALLOCATED(A)) DEALLOCATE(A)
            IF (v_list%N<=0) RETURN
            ALLOCATE(A(v_list%N))
            IF (dir==1) THEN
                I=1
            ELSEIF (dir==-1) THEN
                I=v_list%N
            ELSE
                DEALLOCATE(A)
                RETURN
            ENDIF
            tmp=>v_list%list
            DO WHILE(ASSOCIATED(tmp))
                A(I)=tmp%val
                tmp=>tmp%next
                I=I+dir
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE LIST_TO_ARRAY_REAL_DIR(v_list, dir, A)
            TYPE(VALS_LIST_REAL), INTENT(IN) :: v_list
            INTEGER, INTENT(IN) :: dir
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: A(:)
            TYPE(LIST_ELEM_REAL), POINTER  ::  tmp
            INTEGER :: I
            IF (ALLOCATED(A)) DEALLOCATE(A)
            IF (v_list%N<=0) RETURN
            ALLOCATE(A(v_list%N))
            IF (dir==1) THEN
                I=1
            ELSEIF (dir==-1) THEN
                I=v_list%N
            ELSE
                DEALLOCATE(A)
                RETURN
            ENDIF
            tmp=>v_list%list
            DO WHILE(ASSOCIATED(tmp))
                A(I)=tmp%val
                tmp=>tmp%next
                I=I+dir
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE LIST_TO_ARRAY_REAL1D_DIR(v_list, dir, A)
            TYPE(VALS_LIST_REAL1D), INTENT(IN) :: v_list
            INTEGER, INTENT(IN) :: dir
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: A(:,:)
            TYPE(LIST_ELEM_REAL1D), POINTER  ::  tmp
            INTEGER :: I, S(1)

            IF (ALLOCATED(A)) DEALLOCATE(A)
            IF (v_list%N<=0) RETURN
            S=SHAPE(v_list%list%val)
            ALLOCATE(A(S(1),v_list%N))
            IF (dir==1) THEN
                I=1
            ELSEIF (dir==-1) THEN
                I=v_list%N
            ELSE
                DEALLOCATE(A)
                RETURN
            ENDIF
            tmp=>v_list%list
            DO WHILE(ASSOCIATED(tmp))
                A(:,I)=tmp%val
                tmp=>tmp%next
                I=I+dir
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE LIST_TO_ARRAY_COMPLEX1D_DIR(v_list, dir, A)
            TYPE(VALS_LIST_COMPLEX1D), INTENT(IN) :: v_list
            INTEGER, INTENT(IN) :: dir
            COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: A(:,:)
            TYPE(LIST_ELEM_COMPLEX1D), POINTER  ::  tmp
            INTEGER :: I, S(1)

            IF (ALLOCATED(A)) DEALLOCATE(A)
            IF (v_list%N<=0) RETURN
            S=SHAPE(v_list%list%val)
            ALLOCATE(A(S(1),v_list%N))
            IF (dir==1) THEN
                I=1
            ELSEIF (dir==-1) THEN
                I=v_list%N
            ELSE
                DEALLOCATE(A)
                RETURN
            ENDIF
            tmp=>v_list%list
            DO WHILE(ASSOCIATED(tmp))
                A(:,I)=tmp%val
                tmp=>tmp%next
                I=I+dir
            ENDDO
        ENDSUBROUTINE


        SUBROUTINE LIST_TO_ARRAY_REAL2D_DIR(v_list, dir, A)
            TYPE(VALS_LIST_REAL2D), INTENT(IN) :: v_list
            INTEGER, INTENT(IN) :: dir
            REAL(DP), ALLOCATABLE, INTENT(INOUT) :: A(:,:,:)
            TYPE(LIST_ELEM_REAL2D), POINTER  ::  tmp
            INTEGER :: I, S(2)

            IF (ALLOCATED(A)) DEALLOCATE(A)
            IF (v_list%N<=0) RETURN
            S=SHAPE(v_list%list%val)
            ALLOCATE(A(S(1), S(2),v_list%N))
            IF (dir==1) THEN
                I=1
            ELSEIF (dir==-1) THEN
                I=v_list%N
            ELSE
                DEALLOCATE(A)
                RETURN
            ENDIF
            tmp=>v_list%list
            DO WHILE(ASSOCIATED(tmp))
                A(:,:,I)=tmp%val
                tmp=>tmp%next
                I=I+dir
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE LIST_TO_ARRAY_COMPLEX2D_DIR(v_list, dir, A)
            TYPE(VALS_LIST_COMPLEX2D), INTENT(IN) :: v_list
            INTEGER, INTENT(IN) :: dir
            COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: A(:,:,:)
            TYPE(LIST_ELEM_COMPLEX2D), POINTER  ::  tmp
            INTEGER :: I, S(2)

            IF (ALLOCATED(A)) DEALLOCATE(A)
            IF (v_list%N<=0) RETURN
            S=SHAPE(v_list%list%val)
            ALLOCATE(A(S(1), S(2),v_list%N))
            IF (dir==1) THEN
                I=1
            ELSEIF (dir==-1) THEN
                I=v_list%N
            ELSE
                DEALLOCATE(A)
                RETURN
            ENDIF
            tmp=>v_list%list
            DO WHILE(ASSOCIATED(tmp))
                A(:,:,I)=tmp%val
                tmp=>tmp%next
                I=I+dir
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE DELETE_LIST_INTEGER32(v_list)
            TYPE(VALS_LIST_INTEGER32), INTENT(INOUT) :: v_list
            IF (ASSOCIATED(v_list%list)) THEN
                CALL DELETE_LIST(v_list%list)
                DEALLOCATE(v_list%list)
                v_list%list=>NULL()
            ENDIF
            v_list%N=0
        ENDSUBROUTINE

        RECURSIVE SUBROUTINE DELETE_LIST_REC_INTEGER32(elem)
            TYPE(LIST_ELEM_INTEGER32), INTENT(INOUT)  :: elem
            IF (ASSOCIATED(elem%next)) THEN
                CALL DELETE_LIST(elem%next)
                DEALLOCATE(elem%next)
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE DELETE_LIST_INTEGER64(v_list)
            TYPE(VALS_LIST_INTEGER64), INTENT(INOUT) :: v_list
            IF (ASSOCIATED(v_list%list)) THEN
                CALL DELETE_LIST(v_list%list)
                DEALLOCATE(v_list%list)
                v_list%list=>NULL()
            ENDIF
            v_list%N=0
        ENDSUBROUTINE

        RECURSIVE SUBROUTINE DELETE_LIST_REC_INTEGER64(elem)
            TYPE(LIST_ELEM_INTEGER64), INTENT(INOUT)  :: elem
            IF (ASSOCIATED(elem%next)) THEN
                CALL DELETE_LIST(elem%next)
                DEALLOCATE(elem%next)
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE DELETE_LIST_REAL(v_list)
            TYPE(VALS_LIST_REAL), INTENT(INOUT) :: v_list
            IF (ASSOCIATED(v_list%list)) THEN
                CALL DELETE_LIST(v_list%list)
                DEALLOCATE(v_list%list)
                v_list%list=>NULL()
            ENDIF
            v_list%N=0
        ENDSUBROUTINE

        RECURSIVE SUBROUTINE DELETE_LIST_REC_REAL(elem)
            TYPE(LIST_ELEM_REAL), INTENT(INOUT)  :: elem
            IF (ASSOCIATED(elem%next)) THEN
                CALL DELETE_LIST(elem%next)
                DEALLOCATE(elem%next)
            ENDIF
        ENDSUBROUTINE
        
        SUBROUTINE DELETE_LIST_REAL1D(v_list)
            TYPE(VALS_LIST_REAL1D), INTENT(INOUT) :: v_list
            IF (ASSOCIATED(v_list%list)) THEN
                CALL DELETE_LIST(v_list%list)
                DEALLOCATE(v_list%list)
                v_list%list=>NULL()
            ENDIF
            v_list%N=0
        ENDSUBROUTINE


        SUBROUTINE DELETE_LIST_REAL2D(v_list)
            TYPE(VALS_LIST_REAL2D), INTENT(INOUT) :: v_list
            IF (ASSOCIATED(v_list%list)) THEN
                CALL DELETE_LIST(v_list%list)
                DEALLOCATE(v_list%list)
                v_list%list=>NULL()
            ENDIF
            v_list%N=0
        ENDSUBROUTINE
        
        RECURSIVE SUBROUTINE DELETE_LIST_REC_REAL1D(elem)
            TYPE(LIST_ELEM_REAL1D), INTENT(INOUT)  :: elem
            IF (ASSOCIATED(elem%next)) THEN
                CALL DELETE_LIST(elem%next)
                DEALLOCATE(elem%next)
            ENDIF
        ENDSUBROUTINE

        RECURSIVE SUBROUTINE DELETE_LIST_REC_REAL2D(elem)
            TYPE(LIST_ELEM_REAL2D), INTENT(INOUT)  :: elem
            IF (ASSOCIATED(elem%next)) THEN
                CALL DELETE_LIST(elem%next)
                DEALLOCATE(elem%next)
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE DELETE_LIST_COMPLEX2D(v_list)
            TYPE(VALS_LIST_COMPLEX2D), INTENT(INOUT) :: v_list
            IF (ASSOCIATED(v_list%list)) THEN
                CALL DELETE_LIST(v_list%list)
                DEALLOCATE(v_list%list)
                v_list%list=>NULL()
            ENDIF
            v_list%N=0
        ENDSUBROUTINE

        RECURSIVE SUBROUTINE DELETE_LIST_REC_COMPLEX2D(elem)
            TYPE(LIST_ELEM_COMPLEX2D), INTENT(INOUT)  :: elem
            IF (ASSOCIATED(elem%next)) THEN
                CALL DELETE_LIST(elem%next)
                DEALLOCATE(elem%next)
            ENDIF
        ENDSUBROUTINE


        SUBROUTINE DELETE_LIST_COMPLEX1D(v_list)
            TYPE(VALS_LIST_COMPLEX1D), INTENT(INOUT) :: v_list
            IF (ASSOCIATED(v_list%list)) THEN
                CALL DELETE_LIST(v_list%list)
                DEALLOCATE(v_list%list)
                v_list%list=>NULL()
            ENDIF
            v_list%N=0
        ENDSUBROUTINE

        RECURSIVE SUBROUTINE DELETE_LIST_REC_COMPLEX1D(elem)
            TYPE(LIST_ELEM_COMPLEX1D), INTENT(INOUT)  :: elem
            IF (ASSOCIATED(elem%next)) THEN
                CALL DELETE_LIST(elem%next)
                DEALLOCATE(elem%next)
            ENDIF
        ENDSUBROUTINE
ENDMODULE
