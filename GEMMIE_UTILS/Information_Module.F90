MODULE INFORMATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE CTL_TYPES
    PUBLIC
    CONTAINS
        SUBROUTINE SHOW_CTL_PARAMS(cpt)
            TYPE (COMPUTATIONAL_PARAMETERS_TYPE), INTENT(IN) :: cpt

            CALL PRINT_CALC_NUMBER("NUMBER OF SERIES TERMS USED FOR IE KERNEL: ",cpt%Nterms_IE )
            CALL PRINT_CALC_NUMBER("NUMBER OF SERIES TERMS USED FOR RC KERNEL: ",cpt%Nterms_RC )

            CALL PRINT_CALC_NUMBER("NUMBER OF INTEGRATION NODES FOR SHORT DISTANCES ALONG PHI FOR IE KERNEL: ",cpt%Ng_IE_phi )
            CALL PRINT_CALC_NUMBER("NUMBER OF INTEGRATION NODES FOR SHORT DISTANCES ALONG THETA FOR IE KERNEL: ",cpt%Ng_IE_theta )

            CALL PRINT_CALC_NUMBER("NUMBER OF INTEGRATION NODES FOR SHORT DISTANCES ALONG PHI FOR RC KERNEL: ",cpt%Ng_RC_phi )
            CALL PRINT_CALC_NUMBER("NUMBER OF INTEGRATION NODES FOR SHORT DISTANCES ALONG THETA FOR RC KERNEL: ",cpt%Ng_RC_theta )

            IF (cpt%use_opt_cond) THEN 
                CALL LOGGER("Optimal conductivity will be used for background")
            ELSE
                CALL LOGGER("The explicit conductivity values will be used for background")
            ENDIF
            IF (cpt%use_only_lat) THEN
                CALL LOGGER("Only lateral components of Green's tensor will be used!")
            ENDIF
            IF (cpt%dump_tensors) THEN
                CALL LOGGER("Tensors will be dumped to disk!")
            ENDIF
            IF (cpt%load_a2a_tensors) THEN
                CALL LOGGER("Tensors will be loaded from to disk!")
                CALL LOGGER(" THIS IS DEBUG ONLY OPTION!!")
            ENDIF
        ENDSUBROUTINE
ENDMODULE 
