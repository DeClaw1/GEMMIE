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

        SUBROUTINE SHOW_OUTPUT_INFO(OUT_PRMS)
            TYPE (OUTPUT_PARAMS_TYPE), INTENT(IN) :: OUT_PRMS(:)
            CALL LOGGER("Output directory: "//OUT_PRMS(1)%out_path)
        ENDSUBROUTINE

        SUBROUTINE SHOW_IO_INFO_FOR_SINGLE_SOURCE(I, SRC_PRMS, OUT_PRMS)
            INTEGER, INTENT(IN) :: I
            TYPE (SOURCE_PARAMS_TYPE), INTENT(IN) :: SRC_PRMS(:)
            TYPE (OUTPUT_PARAMS_TYPE), INTENT(IN) :: OUT_PRMS(:)
            CHARACTER (len=1024) :: msg
            WRITE(msg, '(A, I4, A, I4 )') "Source ", I, " from ", SIZE(SRC_PRMS)
            CALL LOGGER(msg)
            CALL SHOW_FREQ_PERIOD(SRC_PRMS(I)%freq)
            CALL LOGGER("Source type:      "//trim(SRC_PRMS(I)%src_type))
            CALL LOGGER("Source directory: "//trim(SRC_PRMS(I)%src_path))
            CALL LOGGER("Source file:      "//trim(SRC_PRMS(I)%src_fname))
            IF (ALLOCATED(SRC_PRMS(I)%guess_path)) THEN
                CALL LOGGER("Initial guess for IE solution will be loaded from"//trim(SRC_PRMS(I)%guess_path))
            ENDIF

            CALL LOGGER("Solution will be stored to directory: "//trim(OUT_PRMS(I)%out_path))
            CALL LOGGER("in files with suffixes: "//trim(OUT_PRMS(I)%fn_template))
            IF (OUT_PRMS(I)%binary) THEN
                CALL LOGGER("Solution will be stored in binary format")
            ELSE
                CALL LOGGER("Solution will be stored in ASCII format")
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE SHOW_FREQ_PERIOD(freq)
            REAL(DP), INTENT(IN) :: freq
            CHARACTER (len=1024) :: msg
            REAL(DP), PARAMETER  :: ONE_HOUR=3600.0_DP
            REAL(DP), PARAMETER  :: ONE_DAY=ONE_HOUR*24.0_DP
            REAL(DP), PARAMETER  :: ONE_YEAR=ONE_DAY*365.0_DP
            REAL(DP), PARAMETER  :: FREQ_ONE_HOUR=R_ONE/ONE_HOUR
            REAL(DP), PARAMETER  :: FREQ_ONE_DAY=R_ONE/ONE_DAY
            REAL(DP), PARAMETER  :: FREQ_ONE_YEAR=R_ONE/ONE_YEAR
            REAL(DP) :: T
            IF (freq< R_ZERO) THEN
                PRINT*, "Something is wrong. Negative frequency: ", freq
                STOP
            ELSEIF (freq <TINY(freq)) THEN
                CALL LOGGER ("DIRECT CURRENT EMULATION. Frequency is set to ZERO!")
                RETURN
            ELSEIF (freq <=FREQ_ONE_YEAR) THEN
                T=R_ONE/freq/ONE_YEAR
                WRITE(msg, '(A, F10.3, A)') "Period: ", T, " years"
                CALL LOGGER(msg)
            ELSEIF (freq <=FREQ_ONE_DAY) THEN
                T=R_ONE/freq/ONE_DAY
                WRITE(msg, '(A, F7.3, A)') "Period: ", T, " days"
                CALL LOGGER(msg)
            ELSEIF (freq <=FREQ_ONE_HOUR) THEN
                T=R_ONE/freq/ONE_HOUR
                WRITE(msg, '(A, F6.3, A)') "Period: ", T, " hours"
                CALL LOGGER(msg)
            ELSE
                WRITE(msg, '(A, 1ES10.2E2, A)') "Frequency: ", freq, " Hz"
                CALL LOGGER(msg)
            ENDIF
        ENDSUBROUTINE
ENDMODULE 
