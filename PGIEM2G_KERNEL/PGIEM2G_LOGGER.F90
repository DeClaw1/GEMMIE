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
#define USE_MPI
MODULE PGIEM2G_LOGGER_MODULE
    USE ISO_C_BINDING
    USE LOGGER_MODULE
    USE TIMER_MODULE
    IMPLICIT NONE
    PUBLIC 

    CHARACTER(LEN=*),PUBLIC, PARAMETER  :: FFT_INFO_FMT = '(A36, ES10.2E3, A3, F10.3, A3)'

    !--------------------------CALC IE TENSOR--------------------!
    CHARACTER(LEN=*),PUBLIC, PARAMETER  :: CALC_IE_FULL_TIME =  "Full time:   "
    CHARACTER(LEN=*),PUBLIC, PARAMETER  :: CALC_IE_WEIGHTS   =  "Weights:     " 
    CHARACTER(LEN=*),PUBLIC, PARAMETER  :: CALC_IE_LINEAR    =  "Linear part: "
    CHARACTER(LEN=*),PUBLIC, PARAMETER  :: CALC_IE_SQ        =  "Square part: "
    CHARACTER(LEN=*),PUBLIC, PARAMETER  :: CALC_IE_FILL_TENSOR= "Fill Tensor: "
    CHARACTER(LEN=*),PUBLIC, PARAMETER  :: CALC_IE_OTHER     =  "Other:       "
    !-------------------------- FFT --------------------!
    !-------------------------- IE SOLVER --------------------!



    INTERFACE  
        SUBROUTINE PRINT_KERNEL_CALC_TIME(message,time_all,time_max,time_min,other)
            IMPORT TIME_P
            CHARACTER(LEN=*),INTENT(IN)::message
            REAL(TIME_P),INTENT(IN)::time_all,time_min(4),time_max(4),other
        ENDSUBROUTINE
    ENDINTERFACE



CONTAINS





    SUBROUTINE PRINT_STORAGE_SIZE(text,s)
        CHARACTER(LEN=*),INTENT(IN):: text
        REAL(TIME_P),INTENT(IN)::s
        CHARACTER(LEN=2048,KIND=C_CHAR)::message 
        WRITE (message,'(A, 1ES10.2E2, A)')  TRIM(text) , s, " GB per   process"
        CALL LOGGER(TRIM(message)) 
    END SUBROUTINE


END MODULE
