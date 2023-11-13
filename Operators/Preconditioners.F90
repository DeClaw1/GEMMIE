MODULE PRECONDITIONERS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE A2A_OPERATOR_MODULE
    USE APPLY_OPERATOR_A2A_MODULE
    USE MPI_UTILITIES_MODULE
    USE ALIGNED_MEMORY_MANAGER
    USE ARRAYS_UTILITIES
    IMPLICIT NONE
    PRIVATE
    

    TYPE UBLOCK_PRECOND_DATA
        TYPE(FGMRES_DATA_CMPLX), POINTER :: solver=>NULL()
        CLASS(*), POINTER :: Main_OP=>NULL()
    ENDTYPE

    TYPE DIAG_PRECOND_DATA
        COMPLEX(DP), POINTER :: D(:, :)
        COMPLEX(DP), POINTER :: sig_gamma(:, :, :)
        INTEGER :: LOC_SHAPE(3)
    ENDTYPE

    PUBLIC :: UBLOCK_PRECOND_DATA, DIAG_PRECOND_DATA
    PUBLIC :: APPLY_UPPER_BLOCK_PRECONDITIONER
    PUBLIC :: APPLY_DIAG_PRECONDITIONER

CONTAINS


    

    SUBROUTINE APPLY_DIAG_PRECONDITIONER (P, v_in, v_out)
        TYPE (DIAG_PRECOND_DATA), INTENT(INOUT) :: P
        COMPLEX(DP), TARGET, INTENT(IN)::v_in(:)
        COMPLEX(DP), TARGET, INTENT(INOUT)::v_out(:)
        COMPLEX(DP), POINTER :: v_in3(:, :, :)
        COMPLEX(DP), POINTER :: v_out3(:, :, :)
        INTEGER :: I1, Ixy, Iz

        v_in3(1:P%LOC_SHAPE(1), 1:P%LOC_SHAPE(2), 1:P%LOC_SHAPE(3))=>v_in
        v_out3(1:P%LOC_SHAPE(1), 1:P%LOC_SHAPE(2), 1:P%LOC_SHAPE(3))=>v_out
        DO Iz=1, P%LOC_SHAPE(3)
            DO Ixy=1, P%LOC_SHAPE(2)
                DO I1=1, P%LOC_SHAPE(1)
                    v_out3(I1, Ixy, Iz)=v_in3(I1, Ixy, Iz)/(R_ONE-P%D(I1, Iz)*P%sig_gamma(I1, Ixy, Iz))
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE APPLY_UPPER_BLOCK_PRECONDITIONER (P, v_in, v_out)
        TYPE (UBLOCK_PRECOND_DATA), INTENT(INOUT) :: P
        COMPLEX(DP), TARGET, INTENT(IN)::v_in(:)
        COMPLEX(DP), TARGET, INTENT(INOUT)::v_out(:)
        COMPLEX(DP), POINTER :: v_in2(:)
        COMPLEX(DP) :: tmp(0:0)
        TYPE(RESULT_INFO) :: info
        v_in2=>NULL()
        IF (SIZE(v_in)>0) THEN
            CALL ALLOCATE_GEMMIE_BUFFER(SIZE(v_in), v_in2)
            v_in2=C_ZERO!v_in
            CALL GMRES_SOLVE(P%solver, v_out, v_in2, v_in, info)
        ELSE
            CALL GMRES_SOLVE(P%solver, v_out, tmp, v_in, info)
        ENDIF
        IF (SIZE(v_in)==P%solver%Nloc) THEN
            CALL FREE_GEMMIE_BUFFER(v_in2)
            RETURN
        ENDIF
        CALL FREE_GEMMIE_BUFFER(v_in2)
    ENDSUBROUTINE

ENDMODULE  
