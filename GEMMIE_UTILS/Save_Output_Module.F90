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

MODULE SAVE_OUTPUT_MODULE
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE MODIFIED_FUNCTIONS_MODULE, ONLY: DEG2RAD
    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE
    USE PROCESS_JSON
    USE RADIAL_DATA_TYPES_MODULE
    USE CTL_TYPES
    USE IO_UTILITIES
    IMPLICIT NONE
    PRIVATE 

    INTERFACE SAVE_COMPLEX_ARRAY
        MODULE PROCEDURE SAVE_COMPLEX_ARRAY_3
        MODULE PROCEDURE SAVE_COMPLEX_ARRAY_4
    ENDINTERFACE

    PUBLIC :: SAVE_COMPLEX_ARRAY
    PUBLIC :: GET_FULL_NAME
CONTAINS


    SUBROUTINE SAVE_COMPLEX_ARRAY_3(A, O_PRM, fn, mpi)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:)
        TYPE( OUTPUT_PARAMS_TYPE), INTENT(IN) :: O_PRM
        CHARACTER(len=*), INTENT(IN)::fn
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: S(3)
        IF (O_PRM%binary) THEN 
            S=SHAPE(A)
            CALL SAVE_COMPLEX_ARRAY_BIN_E(S(1:2), S(3), A, O_PRM, fn, mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SAVE_COMPLEX_ARRAY_4(A, O_PRM, fn, mpi)
        COMPLEX(DP), INTENT(IN) :: A(:,:,:,:)
        TYPE( OUTPUT_PARAMS_TYPE), INTENT(IN) :: O_PRM
        CHARACTER(len=*), INTENT(IN)::fn
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: S(4)
        IF (O_PRM%binary) THEN 
            S=SHAPE(A)
            CALL SAVE_COMPLEX_ARRAY_BIN_E(S(1:3), S(4), A, O_PRM, fn, mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SAVE_COMPLEX_ARRAY_BIN_E(Ndims, N, A, O_PRM, fn, mpi)
        INTEGER, INTENT(IN) :: Ndims(:), N
        COMPLEX(DP), INTENT(IN) :: A(PRODUCT(Ndims), N)
        TYPE( OUTPUT_PARAMS_TYPE), INTENT(IN) :: O_PRM
        CHARACTER(len=*), INTENT(IN)::fn
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), ALLOCATABLE :: A_tmp(:,:)
        INTEGER :: Ndims2(SIZE(Ndims)+1)
        INTEGER :: K
        K=N
        CALL GET_SUM(K, mpi%comm)
        Ndims2=[Ndims,K]        
        IF (mpi%master) THEN
            ALLOCATE(A_tmp(PRODUCT(Ndims), K))
        ELSE
            ALLOCATE(A_tmp(0, 0))
        ENDIF
        CALL GATHER_QUND_ARRAY_AT_MASTER(A, mpi, A_tmp)
        IF (mpi%master) THEN
            CALL DUMP_ARRAY_COMPLEX(Ndims2, A_tmp,&
               GET_FULL_NAME(O_PRM,fn)  )
        ENDIF
    ENDSUBROUTINE

    FUNCTION GET_FULL_NAME(O_PRM,fn) RESULT(RES)
        TYPE( OUTPUT_PARAMS_TYPE), INTENT(IN) :: O_PRM
        CHARACTER(len=*), INTENT(IN)::fn
        CHARACTER( len=LEN_TRIM(fn)+&
            LEN(O_PRM%out_path)+LEN(O_PRM%fn_template)+5) :: RES
        RES=O_PRM%out_path//"/"//trim(fn)//O_PRM%fn_template//".bin"
    ENDFUNCTION

            

END MODULE
