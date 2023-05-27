MODULE GURU_INTERFACE_MODULE
    USE CONST_MODULE
	USE PGIEM2G_LOGGER_MODULE
        USE FSON
!==============================================================================!
#ifdef GURU_INTERFACE_ENABLE
        USE HANKEL_TRANSFORM_UTILITIES,ONLY:  LM0_THRESHOLD,Q0_THRESHOLD
        USE HANKEL_TRANSFORM_UTILITIES,ONLY:  SWITCH_TAU_D,SWITCH_TAU_S
#ifndef OLD_CONVOLUTION
        USE VOLUME_HANKEL_TRANSFORMS_POLYNOMIAL,ONLY: SHIFT_INPUT
        USE VOLUME_HANKEL_TRANSFORMS_POLYNOMIAL,ONLY:GET_FILTER_BOUNDS,SET_FILTER_BOUNDS
#endif
#endif
      IMPLICIT NONE
CONTAINS
        SUBROUTINE SET_FILTER_PARAMS(input_data)
                TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
#ifdef GURU_INTERFACE_ENABLE
                REAL(REALPARM)::LM0,Q0,S
                INTEGER::BND(2)
                TYPE(FSON_VALUE), POINTER :: test_item
                CALL FSON_GET(input_data,"GURU_INTERFACE",test_item)
                IF (.NOT. ASSOCIATED(test_item)) THEN
                        CALL PRINT_FILTER_PARAMS
                        RETURN
                ENDIF
                LM0=LM0_THRESHOLD
                Q0=Q0_THRESHOLD
                S=SWITCH_TAU_S
                CALL FSON_GET(input_data,"GURU_INTERFACE.LM0",test_item)
                IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,"",LM0)
                CALL FSON_GET(input_data,"GURU_INTERFACE.Q0",test_item)
                IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,"",Q0)
 !               CALL FSON_GET(input_data,"GURU_INTERFACE.SWITCH_TAU_D",test_item)
 !               IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,"",SWITCH_TAU_D)
                CALL FSON_GET(input_data,"GURU_INTERFACE.SWITCH_TAU_S",test_item)
                IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,"",S)
!                LM0_THRESHOLD=LM0
!                Q0_THRESHOLD=Q0
!                SWITCH_TAU_S=S
#ifndef OLD_CONVOLUTION
                CALL FSON_GET(input_data,"GURU_INTERFACE.SHIFT_INPUT",test_item)
                IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,"",SHIFT_INPUT)
                CALL GET_FILTER_BOUNDS(BND)
                CALL FSON_GET(input_data,"GURU_INTERFACE.FILTER_BEGIN",test_item)
                IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,"",BND(1))
                CALL FSON_GET(input_data,"GURU_INTERFACE.FILTER_END",test_item)
                IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,"",BND(2))
                CALL SET_FILTER_BOUNDS(BND)
#endif
                CALL PRINT_FILTER_PARAMS
#endif
        ENDSUBROUTINE
        SUBROUTINE PRINT_FILTER_PARAMS
                INTEGER::bnd(2)
                REAL(REALPARM)::LM0,Q0,S,D
#ifdef GURU_INTERFACE_ENABLE
                LM0=LM0_THRESHOLD
                Q0=Q0_THRESHOLD
                S=SWITCH_TAU_S
                D=SWITCH_TAU_D
                CALL PRINT_CALC_NUMBER("Lambda threshold:",LM0)
                CALL PRINT_CALC_NUMBER("Q      threshold:",Q0)
                CALL PRINT_CALC_NUMBER("SWITCH TAU D    :",D)
                CALL PRINT_CALC_NUMBER("SWITCH TAU S    :",S)
#ifndef OLD_CONVOLUTION
                CALL PRINT_CALC_NUMBER("SHIFT INPUT     :",SHIFT_INPUT)
                CALL GET_FILTER_BOUNDS(bnd)
                CALL PRINT_CALC_NUMBER("FILTER BEGINS   :",BND(1))
                CALL PRINT_CALC_NUMBER("FILTER ENDS     :",BND(2))
#endif
#endif
        ENDSUBROUTINE
ENDMODULE
