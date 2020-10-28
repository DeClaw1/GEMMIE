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

MODULE TIMER_MODULE
    USE PRECISION_CONTROL_MODULE, ONLY: MAIN_P=>DP 	
    IMPLICIT NONE
    PRIVATE
    INTEGER, PARAMETER ::TIME_P = SELECTED_REAL_KIND(15)
    INTEGER,PARAMETER::KIND8=SELECTED_INT_KIND(15)
    REAL(TIME_P)::StartTime
    INTEGER(KIND8)::StartCount
    INTEGER(KIND8)::CountRate

    TYPE :: TIMER_COUNTER
        INTEGER :: N=0
        REAL(MAIN_P) :: T=0
        REAL(TIME_P) :: last_time=-1
    ENDTYPE

    PUBLIC:: InitTimer, GetTime
    PUBLIC::TIME_P

    PUBLIC :: TIMER_COUNTER
    PUBLIC :: START_TIMER, STOP_TIMER
CONTAINS
#ifndef MPI_TIMER
    SUBROUTINE InitTimer
        REAL(TIME_P)::t1,t2
        CALL SYSTEM_CLOCK(StartCount, CountRate)
        t1=StartCount
        t2=CountRate
        StartTime=t1/t2
    ENDSUBROUTINE
#else
    SUBROUTINE InitTimer
        USE MPI_MODULE
        StartTime=MPI_Wtime()
    ENDSUBROUTINE
#endif
#ifndef MPI_TIMER
    FUNCTION GetTime() RESULT(t)
        INTEGER(KIND8)::Ticks
        REAL(TIME_P)::t1
        REAL(MAIN_P)::t
        CALL SYSTEM_CLOCK(Ticks)
        t1=(Ticks-StartCount)
        t=t1/CountRate
    ENDFUNCTION
#else
     FUNCTION GetTime() RESULT(t)
        USE MPI_MODULE
        REAL(MAIN_P)::t
        t=MPI_Wtime()
    ENDFUNCTION
#endif

   SUBROUTINE START_TIMER(TC)
        TYPE(TIMER_COUNTER), INTENT(INOUT) :: TC
        !$OMP MASTER
        TC%N=TC%N+1
        TC%last_time=GetTime()
        !$OMP ENDMASTER
    ENDSUBROUTINE

    SUBROUTINE STOP_TIMER(TC)
        TYPE(TIMER_COUNTER), INTENT(INOUT) :: TC
        !$OMP MASTER
        TC%T=TC%T+GetTime()-TC%last_time
        TC%last_time=0
        !$OMP ENDMASTER
    ENDSUBROUTINE
END MODULE 
