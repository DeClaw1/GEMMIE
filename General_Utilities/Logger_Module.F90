!Copyright (c) 2016 Mikhail Kruglyakov 
!This file is part of GIEM2G.
!
!GIEM2G is free software: you can redistribute it and/or modify
!it under the terms of the GNU General Public License as published by
!the Free Software Foundation, either version 2 of the License.
!
!GIEM2G is distributed in the hope that it will be useful,
!but WITHOUT ANY WARRANTY; without even the implied warranty of
!MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!GNU General Public License for more details.
!
!You should have received a copy of the GNU General Public License
!along with GIEM2G.  If not, see <http://www.gnu.org/licenses/>.
!
!
!

MODULE LOGGER_MODULE
    USE PRECISION_CONTROL_MODULE
    USE IO_UTILITIES
    USE TIMER_MODULE
    USE, INTRINSIC :: ISO_FORTRAN_ENV 
    IMPLICIT NONE
    PRIVATE 
#ifdef __PGI
#define NO_QP
#endif
    INTEGER, PARAMETER ::PREC_SINGLE = SELECTED_REAL_KIND(5)
    INTEGER, PARAMETER ::PREC_DOUBLE = SELECTED_REAL_KIND(15)
#ifndef NO_QP
    INTEGER, PARAMETER ::PREC_QUAD = SELECTED_REAL_KIND(30)
#endif

    CHARACTER(LEN=*),PARAMETER  :: CALC_TIME_FMT='(A, 1ES12.2E3, A3)'
    CHARACTER(LEN=*),PARAMETER  :: CALC_TIME_RNG_FMT='(A, 1ES10.2E2, A, ES10.2E2 ,A)'
    CHARACTER(LEN=*),PARAMETER  :: CALC_NUM_FMT='(A, I10)'
    CHARACTER(LEN=*),PARAMETER  :: CALC_REAL_FMT='(A, G15.8)'
    CHARACTER(LEN=*),PARAMETER  :: CALC_REAL_FMT_SC='(A, G15.8)'
    CHARACTER(LEN=*),PARAMETER  :: CALC_COMPLEX_FMT=CALC_TIME_RNG_FMT
    CHARACTER(LEN=*),PARAMETER  :: FFT_INFO_FMT = '(A36, ES10.2E3, A3, F10.3, A3)'
    
    CHARACTER(LEN=*),PARAMETER  :: LOG_PREFIX='>>'
    CHARACTER(LEN=*),PARAMETER  :: LOG_FMT='(A, F12.3, A, A)'
    CHARACTER(LEN=*),PARAMETER  :: LOG_ERR_PREFIX='ERR: '
    CHARACTER(LEN=*),PARAMETER  :: ERROR_HEADER="=========     ERROR    ==========="
    CHARACTER(LEN=*),PARAMETER  :: ERROR_TAIL=  "=================================="

    !--------------------------CALC IE TENSOR--------------------!
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_FULL_TIME =  "Full time:   "
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_WEIGHTS   =  "Weights:     " 
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_LINEAR    =  "Linear part: "
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_SQ        =  "Square part: "
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_FILL_TENSOR= "Fill Tensor: "
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_OTHER     =  "Other:       "
    !-------------------------- FFT --------------------!
    !-------------------------- IE SOLVER --------------------!

    PROCEDURE(LOGGER_SUBROUTINE), POINTER:: p_LOGGER=>NULL()
    PROCEDURE(LOGGER_SUBROUTINE), POINTER:: p_C_LOGGER=>NULL()
    PROCEDURE(LOGGER_SUBROUTINE), POINTER:: p_LOGGER_ERROR=>NULL()

    INTEGER,PARAMETER::LOGGER_MASTER=0
    INTEGER :: LOGGER_ME=0


    CHARACTER(LEN=*),PARAMETER  :: LOG_DIR     =  "logs"
    CHARACTER(LEN=:), ALLOCATABLE:: LOG_FILE
    CHARACTER(LEN=19):: START_TIME

    INTERFACE 
        SUBROUTINE LOGGER_SUBROUTINE(MESSAGE) 
            USE, INTRINSIC :: iso_c_binding
            CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN):: MESSAGE
        END SUBROUTINE
    END INTERFACE

    INTERFACE PRINT_CALC_NUMBER
        MODULE PROCEDURE PRINT_CALC_NUMBER_INT32,PRINT_CALC_NUMBER_INT64,&
                &PRINT_CALC_NUMBER_REAL,&
                &PRINT_CALC_LOGICAL
        MODULE PROCEDURE PRINT_T_FLOAT_T
        MODULE PROCEDURE PRINT_T_INT_T
    END INTERFACE

    INTERFACE  
        SUBROUTINE PRINT_KERNEL_CALC_TIME(message,time_all,time_max,time_min,other)
            IMPORT TIME_P
            CHARACTER(LEN=*),INTENT(IN)::message
            REAL(TIME_P),INTENT(IN)::time_all,time_min(4),time_max(4),other
        ENDSUBROUTINE
    ENDINTERFACE

    INTERFACE PRINTF_LOG
        MODULE PROCEDURE PRINTF_LOG_SCALAR, PRINTF_LOG_ARRAY
    ENDINTERFACE

    INTERFACE PRINTF_ERR
        MODULE PROCEDURE PRINTF_ERR_SCALAR, PRINTF_ERR_ARRAY
    ENDINTERFACE

    INTERFACE LOGGER
        MODULE PROCEDURE LOGGER_1
        MODULE PROCEDURE LOGGER_N
        MODULE PROCEDURE LOGGER_E
        MODULE PROCEDURE FILE_LOGGER_U
    ENDINTERFACE
    
    INTERFACE FILE_LOGGER
        MODULE PROCEDURE FILE_LOGGER_DEFAULT
        MODULE PROCEDURE FILE_LOGGER_U
    ENDINTERFACE


    INTERFACE LOGGER_ERROR
        MODULE PROCEDURE LOGGER_ERROR_1
        MODULE PROCEDURE LOGGER_ERROR_N
    ENDINTERFACE

    INTEGER :: LOGGER_UNIT=OUTPUT_UNIT
    INTEGER :: LOGGER_FILE_UNIT=OUTPUT_UNIT
    INTEGER :: LOGGER_ERROR_UNIT=ERROR_UNIT

    PUBLIC :: INITTIMER
    PUBLIC :: LOGGER_SUBROUTINE, LOGGER,  LOGGER_ERROR
    PUBLIC :: INITILIZE_LOGGER, FINALIZE_LOGGER, SET_LOGGER
    PUBLIC :: PRINT_CALC_NUMBER, PRINT_LOCAL_STORAGE_SIZE
    PUBLIC :: PRINT_BUILD_DATA

    PUBLIC :: PRINT_CALC_TIME
    PUBLIC :: PRINT_CALC_TIME_RANGE, PRINT_BORDER
    PUBLIC :: PRINT_CALC_RANGE

    PUBLIC :: PRINTF_LOG, PRINTF_ERR, LOGGER_WRN
CONTAINS

    SUBROUTINE LOGGER_1(msg)
        CHARACTER(len=*, KIND=C_CHAR), INTENT(IN) :: msg
        IF (ASSOCIATED(p_LOGGER)) CALL p_LOGGER(msg)
    ENDSUBROUTINE

    SUBROUTINE LOGGER_E(msg, p_log)
        CHARACTER(len=*, KIND=C_CHAR), INTENT(IN) :: msg
        PROCEDURE(LOGGER_SUBROUTINE), POINTER :: p_log
        IF (ASSOCIATED(p_log)) CALL p_log(msg)
    ENDSUBROUTINE

    SUBROUTINE LOGGER_N(msgs)
        CHARACTER(len=*, KIND=C_CHAR), INTENT(INOUT) :: msgs(:)
        INTEGER :: I, N
        DO I=SIZE(msgs),1,-1
            IF (LEN_TRIM(msgs(I))>0) THEN
                N=I
                EXIT
            ENDIF
        ENDDO
        DO I=1, N
            CALL LOGGER(msgs(I))
        ENDDO
        msgs=""
    ENDSUBROUTINE

    SUBROUTINE LOGGER_ERROR_1(msg)
        CHARACTER(len=*, KIND=C_CHAR), INTENT(IN) :: msg
        IF (ASSOCIATED(p_LOGGER_ERROR)) CALL p_LOGGER_ERROR(msg)
    ENDSUBROUTINE

    SUBROUTINE LOGGER_ERROR_N(msgs)
        CHARACTER(len=*, KIND=C_CHAR), INTENT(INOUT) :: msgs(:)
        INTEGER :: I, N
        DO I=SIZE(msgs),1,-1
            IF (LEN_TRIM(msgs(I))>0) THEN
                N=I
                EXIT
            ENDIF
        ENDDO
        DO I=1, N
            CALL LOGGER_ERROR(msgs(I))
        ENDDO
        msgs=""
    ENDSUBROUTINE

    SUBROUTINE LOGGER_WRN(msg)
        CHARACTER(len=*, KIND=C_CHAR), INTENT(IN) :: msg
        IF (ASSOCIATED(p_LOGGER)) CALL p_LOGGER("WARNING: "//msg)
    ENDSUBROUTINE

    SUBROUTINE SET_LOGGER(EXT_LOGGER)
        PROCEDURE(LOGGER_SUBROUTINE), POINTER, INTENT(IN) :: EXT_LOGGER
        p_LOGGER=>EXT_LOGGER
        p_LOGGER_ERROR=>EXT_LOGGER
    ENDSUBROUTINE

    SUBROUTINE INITILIZE_LOGGER(start_msg, file_log, me,fname)
        CHARACTER(len=*), INTENT(IN) :: start_msg
        LOGICAL, INTENT(IN)::file_log
        INTEGER, INTENT(IN), OPTIONAL ::me
        CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN),OPTIONAL:: fname
        INTEGER,DIMENSION(8) :: dt
        CHARACTER(LEN=2048,KIND=C_CHAR)::message
        INTEGER :: me0
        IF (file_log) THEN
            p_LOGGER=>DOUBLE_LOGGER
        ELSE
            p_LOGGER=>NATIVE_LOGGER
        ENDIF
        p_LOGGER_ERROR=>ERROR_LOGGER
        me0=0
        IF (PRESENT(me)) me0=me
        LOGGER_ME=me0
        IF (me0==LOGGER_MASTER) THEN
            CALL DATE_AND_TIME(VALUES=dt)
            WRITE (START_TIME,'(I2.2,"_",I2.2,"_",I2.2,"_",I2.2,"_",I2.2,"_",I4.4)') dt(5:7),dt(3),dt(2),dt(1)
            IF (file_log) THEN 
                CALL MK_DIR(LOG_DIR)
                IF (PRESENT(fname)) THEN
                    LOG_FILE=LOG_DIR//"/"//fname//"_"//trim(START_TIME)//'.log'
                    LOGGER_FILE_UNIT=OPEN_FOR_WRITE(".",LOG_FILE)
                ELSE
                    LOG_FILE=LOG_DIR//"/"//'GEMMIE_'//trim(START_TIME)//'.log'
                    LOGGER_FILE_UNIT=OPEN_FOR_WRITE(".",LOG_FILE)
                ENDIF
        !        LOGGER_ERROR_UNIT=OPEN_FOR_WRITE(".",LOG_FILE//'.err')
            ENDIF
            WRITE (message,'(I2.2," : ",I2.2," : ",I2.2,"  (",I2.2,".",I2.2,".",I4.4,")")') dt(5:7),dt(3),dt(2),dt(1)
            CALL LOGGER(start_msg//trim(message))
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE DOUBLE_LOGGER(MESSAGE)
        CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN):: MESSAGE
        CALL NATIVE_LOGGER(message)
        CALL FILE_LOGGER(message)
    END SUBROUTINE

    SUBROUTINE NATIVE_LOGGER(MESSAGE)
        CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN):: MESSAGE
        REAL(TIME_P)::t1
        t1=GetTime()
        IF (LOGGER_ME==LOGGER_MASTER)THEN
            WRITE (LOGGER_UNIT, LOG_FMT) &
                &LOG_PREFIX, t1, " s: ",TRIM(MESSAGE)
            FLUSH(LOGGER_UNIT)
        ENDIF
    END SUBROUTINE

    SUBROUTINE ERROR_LOGGER(MESSAGE)
        CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN):: MESSAGE
        REAL(TIME_P)::t1
        t1=GetTime()
        IF (LOGGER_ME==LOGGER_MASTER)THEN
            !                WRITE (UNIT=LOGGER_ERROR_UNIT, FMT='(A)') ERROR_HEADER

            WRITE (UNIT=LOGGER_ERROR_UNIT, FMT=LOG_FMT) &
                &LOG_PREFIX,t1, " s: "//LOG_ERR_PREFIX, TRIM(MESSAGE)
            !                WRITE (UNIT=LOGGER_ERROR_UNIT, FMT='(A)') ERROR_TAIL

            FLUSH(LOGGER_ERROR_UNIT)
            IF (ALLOCATED(LOG_FILE)) THEN
                WRITE (UNIT=LOGGER_FILE_UNIT, FMT=LOG_FMT) &
                    &LOG_PREFIX,t1, " s: "//LOG_ERR_PREFIX, TRIM(MESSAGE)
                FLUSH(LOGGER_FILE_UNIT)
            ENDIF
        ENDIF
    END SUBROUTINE

    SUBROUTINE FILE_LOGGER_DEFAULT(MESSAGE)
        CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN):: MESSAGE
        REAL(TIME_P)::t1
        t1=GetTime()
        IF (LOGGER_ME==LOGGER_MASTER)THEN
            WRITE(UNIT=LOGGER_FILE_UNIT, FMT=LOG_FMT) &
                LOG_PREFIX, t1, " s: ",TRIM(MESSAGE)
            FLUSH(LOGGER_FILE_UNIT)
        ENDIF
    END SUBROUTINE

    SUBROUTINE FILE_LOGGER_U(MESSAGE, U)
        CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN):: MESSAGE
        INTEGER, INTENT(IN) :: U
        REAL(TIME_P)::t1
        t1=GetTime()
        IF (LOGGER_ME==LOGGER_MASTER)THEN
            WRITE(UNIT=U, FMT=LOG_FMT) &
                LOG_PREFIX, t1, " s: ",TRIM(MESSAGE)
            FLUSH(U)
        ENDIF
        CALL LOGGER(MESSAGE)
    END SUBROUTINE

    SUBROUTINE FINALIZE_LOGGER()
        FLUSH(LOGGER_ERROR_UNIT)
        FLUSH(LOGGER_UNIT)
        IF (ALLOCATED(LOG_FILE)) THEN
            CLOSE(LOGGER_FILE_UNIT)
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE PRINT_CALC_TIME(text,time)
        CHARACTER(LEN=*),INTENT(IN):: text
        REAL(TIME_P),INTENT(IN)::time
        CHARACTER(LEN=2048,KIND=C_CHAR)::message 
        WRITE (message,CALC_TIME_FMT) ADJUSTL(text), time," s"
        CALL LOGGER(TRIM(message)) 
    END SUBROUTINE

    SUBROUTINE PRINT_CALC_TIME_RANGE(text,time1,time2)
        CHARACTER(LEN=*),INTENT(IN):: text
        REAL(TIME_P),INTENT(IN)::time1,time2
        CHARACTER(LEN=2048,KIND=C_CHAR)::message 
        WRITE (message,CALC_TIME_RNG_FMT) text, time1," to ", time2," s"
        CALL LOGGER(TRIM(message)) 
    END SUBROUTINE

    SUBROUTINE PRINT_STORAGE_SIZE(text,s)
        CHARACTER(LEN=*),INTENT(IN):: text
        REAL(TIME_P),INTENT(IN)::s
        CHARACTER(LEN=2048,KIND=C_CHAR)::message 
        WRITE (message,'(A, 1ES10.2E2, A)')  ADJUSTL(text) , s, " GB per   process"
        CALL LOGGER(TRIM(message)) 
    END SUBROUTINE

    SUBROUTINE PRINT_LOCAL_STORAGE_SIZE(text,s)
        CHARACTER(LEN=*),INTENT(IN):: text
        REAL(DP), INTENT(IN)::s
        REAL(DP) ::s1
        CHARACTER(LEN=2048,KIND=C_CHAR)::message 
        IF (s>1d-1) THEN
            WRITE (message,'(A, 1ES10.2E2, A)')  TRIM(text) , s, " GB "
        ELSEIF (s>1d-4 ) THEN
            s1=s/1024.0_DP
            WRITE (message,'(A, 1ES10.2E2, A)')  TRIM(text) , s1, " MB "
        ELSEIF (s>1d-7) THEN
            s1=s/1024.0_DP/1024.0_DP
            WRITE (message,'(A, 1ES10.2E2, A)')  TRIM(text) , s1, " KB "
        ELSE
            s1=s/1024.0_DP/1024.0_DP/1024.0_DP
            WRITE (message,'(A, 1ES10.2E2, A)')  TRIM(text) , s1, " B "
        ENDIF

        CALL LOGGER(TRIM(message)) 
    END SUBROUTINE
    SUBROUTINE PRINT_CALC_RANGE(text,time1,time2,text2)
        CHARACTER(LEN=*),INTENT(IN):: text,text2
        REAL(TIME_P),INTENT(IN)::time1,time2
        CHARACTER(LEN=2048,KIND=C_CHAR)::message 
        WRITE (message,CALC_TIME_RNG_FMT) text, time1," to ",   time2,text2
        CALL LOGGER(TRIM(message)) 
    END SUBROUTINE

    SUBROUTINE PRINT_CALC_NUMBER_INT32(text, n, err_log)
        CHARACTER(LEN=*),INTENT(IN):: text
        INTEGER(C_INT32_T),INTENT(IN)::n
        LOGICAL, OPTIONAL, INTENT(IN) :: err_log
        CHARACTER(LEN=2048,KIND=C_CHAR)::message 
        WRITE (message,CALC_NUM_FMT) text, n

        IF (PRESENT(err_log)) THEN
            IF (err_log) THEN
                CALL LOGGER_ERROR(TRIM(message))
            ELSE
                CALL LOGGER(TRIM(message)) 
            ENDIF
        ELSE
            CALL LOGGER(TRIM(message)) 
        ENDIF
    END SUBROUTINE

    SUBROUTINE PRINT_CALC_NUMBER_INT64(text,n)
        CHARACTER(LEN=*),INTENT(IN):: text
        INTEGER(C_INT64_T),INTENT(IN)::n
        CHARACTER(LEN=2048,KIND=C_CHAR)::message 
        WRITE (message,CALC_NUM_FMT) text, n
        CALL LOGGER(TRIM(message)) 
    END SUBROUTINE

    SUBROUTINE PRINT_CALC_NUMBER_REAL(text,a)
        CHARACTER(LEN=*),INTENT(IN):: text
        REAL(DP),INTENT(IN)::a
        CHARACTER(LEN=2048,KIND=C_CHAR)::message 
        WRITE (message,CALC_REAL_FMT) text, a
        CALL LOGGER(TRIM(message)) 
    END SUBROUTINE
    SUBROUTINE PRINT_CALC_LOGICAL(text,a)
        CHARACTER(LEN=*),INTENT(IN):: text
        LOGICAL,INTENT(IN)::a
        IF (a) THEN
            CALL LOGGER(TRIM(text//" YES")) 
        ELSE
            CALL LOGGER(TRIM(text//" NO")) 
        ENDIF
    END SUBROUTINE

    SUBROUTINE PRINTF_LOG_SCALAR(msg, val)
        CHARACTER(len=*), INTENT(IN) :: msg
    CLASS(*), INTENT(IN) :: val
        CALL PRINT_TEXT_VAL_SCALAR(msg, val)
    ENDSUBROUTINE

    SUBROUTINE PRINTF_ERR_SCALAR(msg, val)
        CHARACTER(len=*), INTENT(IN) :: msg
    CLASS(*), INTENT(IN) :: val
        CALL PRINT_TEXT_VAL_SCALAR(msg, val, .TRUE.)
    ENDSUBROUTINE

        SUBROUTINE PRINT_TEXT_VAL_SCALAR(msg, val, err_log)
            CHARACTER(len=*), INTENT(IN) :: msg
            CLASS(*), INTENT(IN) :: val
            LOGICAL, OPTIONAL, INTENT(IN) :: err_log
            CHARACTER(LEN=2048,KIND=C_CHAR)::message 
            
            SELECTTYPE (val) 
                TYPE IS (INTEGER(C_INT16_T))
                    WRITE (message,CALC_NUM_FMT) msg, val
                TYPE IS (INTEGER(C_INT32_T))
                    WRITE (message,CALC_NUM_FMT) msg, val
                TYPE IS (INTEGER(C_INT64_T))
                    WRITE (message,CALC_NUM_FMT) msg, val
                TYPE IS (REAL(PREC_SINGLE))
                        WRITE (message, CALC_REAL_FMT) msg, val
                TYPE IS (REAL(PREC_DOUBLE))
                        WRITE (message, CALC_REAL_FMT) msg, val
#ifndef NO_QP
                TYPE IS (REAL(PREC_QUAD))
                        WRITE (message, CALC_REAL_FMT) msg, val
#endif
                TYPE IS (COMPLEX(DP))
                    WRITE (message, CALC_COMPLEX_FMT) msg//" (", REAL(val, KIND=DP), "," , AIMAG(val), ")"
                TYPE IS (LOGICAL)
                    IF (val) THEN
                        message=msg//" TRUE"
                    ELSE
                        message=msg//" FALSE"
                    ENDIF
               CLASS DEFAULT
                   CALL LOGGER("UNSUPPORTED VALUE FOR TEXT: "//msg)
                RETURN
            ENDSELECT

            IF (PRESENT(err_log)) THEN
                IF (err_log) THEN
                    CALL LOGGER_ERROR(TRIM(message))
                ELSE
                    CALL LOGGER(TRIM(message)) 
                ENDIF
            ELSE
                CALL LOGGER(TRIM(message)) 
            ENDIF
    ENDSUBROUTINE

        SUBROUTINE PRINTF_LOG_ARRAY(msg, val)
            CHARACTER(len=*), INTENT(IN) :: msg
            CLASS(*), INTENT(IN) :: val(:)
            CALL PRINT_TEXT_VAL_ARRAY(msg, val)
        ENDSUBROUTINE

        SUBROUTINE PRINTF_ERR_ARRAY(msg, val)
            CHARACTER(len=*), INTENT(IN) :: msg
            CLASS(*), INTENT(IN) :: val(:)
            CALL PRINT_TEXT_VAL_ARRAY(msg, val, .TRUE.)
        ENDSUBROUTINE
    
        SUBROUTINE PRINT_TEXT_VAL_ARRAY(msg, val, err_log)
            CHARACTER(len=*), INTENT(IN) :: msg
            CLASS(*), INTENT(IN) :: val(:)
            LOGICAL, OPTIONAL, INTENT(IN) :: err_log
            CHARACTER(LEN=:,KIND=C_CHAR), ALLOCATABLE::message 
            CHARACTER(len=4) :: val_size
            INTEGER :: N
            N=SIZE(val)
            WRITE(val_size, '(I4)') N
            val_size=ADJUSTL(val_size)
            ALLOCATE(CHARACTER(len=MAX(20*N,1024))::message)
            SELECTTYPE (val) 
                TYPE IS (INTEGER(C_INT16_T))
                    WRITE (message, CALC_NUM_FMT(1:4)//trim(val_size)//CALC_NUM_FMT(5:)) msg, val
                TYPE IS (INTEGER(C_INT32_T))
                    WRITE (message, CALC_NUM_FMT(1:4)//trim(val_size)//CALC_NUM_FMT(5:)) msg, val
                TYPE IS (INTEGER(C_INT64_T))
                    WRITE (message, CALC_NUM_FMT(1:4)//trim(val_size)//CALC_NUM_FMT(5:)) msg, val
                TYPE IS (REAL(PREC_SINGLE))
                    WRITE (message, CALC_REAL_FMT_SC(1:4)//trim(val_size)//CALC_REAL_FMT_SC(5:)) msg, val
                TYPE IS (REAL(PREC_DOUBLE))
                    WRITE (message, CALC_REAL_FMT_SC(1:4)//trim(val_size)//CALC_REAL_FMT_SC(5:)) msg, val
#ifndef NO_QP
                TYPE IS (REAL(PREC_QUAD))
                    WRITE (message, CALC_REAL_FMT_SC(1:4)//trim(val_size)//CALC_REAL_FMT_SC(5:)) msg, val
#endif
                TYPE IS (COMPLEX(DP))
                    WRITE (message, *) msg, val 
                TYPE IS (LOGICAL)
                    WRITE (message, *) msg, val
               CLASS DEFAULT
                   CALL LOGGER("UNSUPPORTED VALUE FOR TEXT: "//msg)
                RETURN
            ENDSELECT

            IF (PRESENT(err_log)) THEN
                IF (err_log) THEN
                    CALL LOGGER_ERROR(TRIM(message))
                ELSE
                    CALL LOGGER(TRIM(message)) 
                ENDIF
            ELSE
                CALL LOGGER(TRIM(message)) 
            ENDIF
    ENDSUBROUTINE


        SUBROUTINE PRINT_BORDER
            CHARACTER(LEN=*),PARAMETER  :: BORDER_STR ='******************************&
                    &******************************************************************'
            CHARACTER(LEN=*),PARAMETER  :: BORDER_FMT ='(A80)'
            CHARACTER(LEN=80,KIND=C_CHAR)::message 
            WRITE (message,BORDER_FMT) BORDER_STR
            CALL LOGGER(TRIM(message)) 
        END SUBROUTINE

        SUBROUTINE PRINT_T_FLOAT_T(text1,s,text2)
            CHARACTER(LEN=*),INTENT(IN):: text1, text2
            REAL(DP),INTENT(IN):: s
            CHARACTER(LEN=2048,KIND=C_CHAR)::message 
            WRITE (message,'(A, F10.7, A)') trim(text1), s , trim(text2)
            CALL LOGGER(TRIM(message)) 
        ENDSUBROUTINE

        SUBROUTINE PRINT_T_INT_T(text1, N, text2)
            CHARACTER(LEN=*),INTENT(IN):: text1, text2
            INTEGER,INTENT(IN):: N
            CHARACTER(LEN=2048,KIND=C_CHAR)::message 
            WRITE (message,'(A, I10, A)') trim(text1), N , trim(text2)
            CALL LOGGER(TRIM(message)) 
        ENDSUBROUTINE

        SUBROUTINE PRINT_BUILD_DATA(prog, build_time, fc, fopt,fname)
            CHARACTER(len=*), INTENT(IN) :: prog
            CHARACTER(len=*), INTENT(IN) :: build_time
            CHARACTER(len=*), INTENT(IN) :: fc
            CHARACTER(len=*), INTENT(IN) :: fopt
            CHARACTER(len=*), INTENT(IN) :: fname
            CALL LOGGER(prog//" WAS BUILT AT:  "//build_time)
            CALL LOGGER("COMPILER: "//fc)
            CALL LOGGER("COMPILER OPTIONS: "//trim(RM_FNAME(fopt,fname)))
            CONTAINS 
                FUNCTION RM_FNAME(fopt,fname) RESULT(RES)
                    CHARACTER(len=*), INTENT(IN)::fopt, fname
                    CHARACTER(len=LEN_TRIM(fopt))::RES
                    CHARACTER(len=LEN_TRIM(fname))::tmp
                    INTEGER::I,N
                    tmp=fname
                    N=LEN_TRIM(fname)
                    tmp(N-2:N)="o"
                    I=INDEX(fopt,tmp(1:N-2))
                    IF (I>0) THEN 
                            RES(1:I-1)=fopt(1:I-1)
                            RES(I:)=trim(fopt(I+N-1:))
                    ELSE
                        RES=TRIM(fopt)
                    ENDIF
                ENDFUNCTION
        ENDSUBROUTINE

END MODULE
