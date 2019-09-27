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

#ifdef USE_MPI	
    USE MPI_MODULE
#endif
    USE TIMER_MODULE
    USE, INTRINSIC :: ISO_FORTRAN_ENV 
    IMPLICIT NONE
    CHARACTER(LEN=*),PARAMETER  :: CALC_TIME_FMT='(A, 1ES12.2E3, A3)'
    CHARACTER(LEN=*),PARAMETER  :: CALC_TIME_RNG_FMT='(A, 1ES10.2E2, A, ES10.2E2 ,A)'
    CHARACTER(LEN=*),PARAMETER  :: CALC_NUM_FMT='(A, I10)'
    CHARACTER(LEN=*),PARAMETER  :: CALC_REAL_FMT='(A, F10.7)'
    CHARACTER(LEN=*),PARAMETER  :: FFT_INFO_FMT = '(A36, ES10.2E3, A3, F10.3, A3)'
    !CHARACTER(LEN=*),PARAMETER  :: LOGGER_STARTED_MSG="SFÄÄRINEN  RATKAISIJA HAVE BEEN STARTED AT "
    CHARACTER(LEN=*),PARAMETER  :: LOGGER_STARTED_MSG="GEMMIE HAVE BEEN STARTED AT "

    !--------------------------CALC IE TENSOR--------------------!
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_FULL_TIME =  "Full time:   "
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_WEIGHTS   =  "Weights:     "	
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_LINEAR    =  "Linear part: "
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_SQ        =  "Square part: "
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_FILL_TENSOR= "Fill Tensor: "
    CHARACTER(LEN=*),PARAMETER  :: CALC_IE_OTHER     =  "Other:       "
    !-------------------------- FFT --------------------!
    !-------------------------- IE SOLVER --------------------!

    PROCEDURE(LOGGER_SUBROUTINE),POINTER::LOGGER
    PROCEDURE(LOGGER_SUBROUTINE),POINTER::C_LOGGER

    INTEGER,PARAMETER::LOGGER_MASTER=0
    INTEGER::LOGGER_ME=0

    CHARACTER(LEN=1024):: LOG_FILE=""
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



    INTEGER,PARAMETER::LOGGER_UNIT=MAX(INPUT_UNIT,OUTPUT_UNIT,ERROR_UNIT)+20
    PRIVATE:: LOGGER_UNIT,LOG_FILE,START_TIME,LOGGER_MASTER
CONTAINS


#ifdef USE_MPI	
    SUBROUTINE INITILIZE_LOGGER(file_log,me,fname)
        INTEGER,INTENT(IN)::me
#else
        SUBROUTINE INITILIZE_LOGGER(file_log,fname)
#endif
            LOGICAL,INTENT(IN)::file_log
            CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN),OPTIONAL:: fname
#ifndef USE_MPI
            INTEGER,PARAMETER::me=0
#endif
            INTEGER,DIMENSION(8) :: dt
            CHARACTER(LEN=2048,KIND=C_CHAR)::message
            IF (file_log) THEN
                LOGGER=>DOUBLE_LOGGER
            ELSE
                LOGGER=>NATIVE_LOGGER
            ENDIF
            LOGGER_ME=me
            IF (me==LOGGER_MASTER) THEN
                CALL DATE_AND_TIME(VALUES=dt)
                WRITE (START_TIME,'(I2.2,"_",I2.2,"_",I2.2,"_",I2.2,"_",I2.2,"_",I4.4)') dt(5:7),dt(3),dt(2),dt(1)
                IF (PRESENT(fname)) THEN
                    LOG_FILE=fname//trim(START_TIME)//'.log'
                ELSE
                    CALL SYSTEM("mkdir -p logs")
                    LOG_FILE='logs/PGIEM2G_'//trim(START_TIME)//'.log'
                ENDIF 
                WRITE (message,'(I2.2," : ",I2.2," : ",I2.2,"  (",I2.2,".",I2.2,".",I4.4,")")') dt(5:7),dt(3),dt(2),dt(1)
                !                        WRITE (message,'(I2.2," : ",I2.2," : ",I2.2,"  ",I2.2,".",I2.2,".",I4.4)') dt(5:7),dt(3),dt(2),dt(1)
                CALL LOGGER(LOGGER_STARTED_MSG//trim(message))
            ENDIF
        ENDSUBROUTINE

        SUBROUTINE DOUBLE_LOGGER(MESSAGE)
            CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN):: MESSAGE
            REAL(TIME_P)::t1,t2
            CALL NATIVE_LOGGER(message)
            CALL FILE_LOGGER(message)
        END SUBROUTINE

        SUBROUTINE NATIVE_LOGGER(MESSAGE)
            CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN):: MESSAGE
            REAL(TIME_P)::t1,t2
            t1=GetTime()
            IF (LOGGER_ME==LOGGER_MASTER)THEN
                PRINT '(A, F12.5, A, A)',"% ",t1, " s: ",TRIM(MESSAGE)
                FLUSH(OUTPUT_UNIT)
            ENDIF
        END SUBROUTINE

        SUBROUTINE FILE_LOGGER(MESSAGE)
            CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN):: MESSAGE
            REAL(TIME_P)::t1,t2
            INTEGER::fd=LOGGER_UNIT+1
            t1=GetTime()
            IF (LOG_FILE/="") THEN
                IF (LOGGER_ME==LOGGER_MASTER)THEN
                    OPEN(UNIT =FD,STATUS='unknown',action='write',FILE=trim(LOG_FILE),position="append")
                    WRITE(UNIT=fd, FMT='(F12.5, A, A)') t1, " s: ",TRIM(MESSAGE)
                    CLOSE(FD)
                ENDIF
            ENDIF
        END SUBROUTINE
        SUBROUTINE EXTREME_LOGGER(MESSAGE)
            CHARACTER(LEN=*,KIND=C_CHAR),INTENT(IN):: MESSAGE
            CALL C_LOGGER(TRIM(message)//C_NULL_CHAR)
        END SUBROUTINE

        SUBROUTINE PRINT_CALC_TIME(text,time)
            CHARACTER(LEN=*),INTENT(IN):: text
            REAL(TIME_P),INTENT(IN)::time
            CHARACTER(LEN=2048,KIND=C_CHAR)::message 
            WRITE (message,CALC_TIME_FMT) trim(text), time," s"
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
            WRITE (message,'(A, 1ES10.2E2, A)')  TRIM(text) , s, " GB per	process"
            CALL LOGGER(TRIM(message)) 
        END SUBROUTINE

        SUBROUTINE PRINT_CALC_RANGE(text,time1,time2,text2)
            CHARACTER(LEN=*),INTENT(IN):: text,text2
            REAL(TIME_P),INTENT(IN)::time1,time2
            CHARACTER(LEN=2048,KIND=C_CHAR)::message 
            WRITE (message,CALC_TIME_RNG_FMT) text, time1," to ",	time2,text2
            CALL LOGGER(TRIM(message)) 
        END SUBROUTINE
        SUBROUTINE PRINT_CALC_NUMBER_INT32(text,n)
            CHARACTER(LEN=*),INTENT(IN):: text
            INTEGER(C_INT32_T),INTENT(IN)::n
            CHARACTER(LEN=2048,KIND=C_CHAR)::message 
            WRITE (message,CALC_NUM_FMT) text, n
            CALL LOGGER(TRIM(message)) 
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
    END MODULE
