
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

MODULE VERTICAL_MATCH_MODULE
	USE Const_module
	USE DATA_TYPES_MODULE
        USE LEGENDRE_VERTICAL_OPTIONS_MODULE
        USE SUBROUTINES_FOR_VERTICAL_MATCH_SINGLE_INTEGRATION_NP_10
	IMPLICIT NONE
	PRIVATE

        INTERFACE
                SUBROUTINE VERTICAL_MATCH_DOUBLE(p,q,etah,e,RES)
                       IMPORT REALPARM
                        COMPLEX(REALPARM), INTENT(IN)   :: p(2),q(2),etah 
                        COMPLEX(REALPARM), INTENT(IN)   :: e(2) 
                        COMPLEX(REALPARM), INTENT(INOUT):: RES(7) 
                ENDSUBROUTINE

                SUBROUTINE VERTICAL_MATCH_SINGLE(p,q,etah,e,x,RES)
                       IMPORT REALPARM
                        COMPLEX(REALPARM), INTENT(IN)   :: p(2),q(2),etah 
                        COMPLEX(REALPARM), INTENT(IN)   :: e(5) 
                        REAL(REALPARM), INTENT(IN)   :: x 
                        COMPLEX(REALPARM), INTENT(INOUT):: RES(8) 
                ENDSUBROUTINE
        ENDINTERFACE
       TYPE PROCEDURE_ARRAY_DOUBLE 
               PROCEDURE(VERTICAL_MATCH_DOUBLE),NOPASS,POINTER::P
       ENDTYPE
       TYPE (PROCEDURE_ARRAY_DOUBLE),ALLOCATABLE:: CALC_VERTICAL_MATCH_DOUBLE(:)

       TYPE PROCEDURE_ARRAY_SINGLE 
               PROCEDURE(VERTICAL_MATCH_SINGLE),NOPASS,POINTER::P
       ENDTYPE
       TYPE (PROCEDURE_ARRAY_SINGLE),ALLOCATABLE:: CALC_VERTICAL_MATCH_SINGLE(:)


        PUBLIC ::INITIALIZE_VERTICAL_INTEGRATION_SINGLE
        PUBLIC :: OBTAIN_MATCH_CELL_SINGLE
	CONTAINS

        SUBROUTINE INITIALIZE_VERTICAL_INTEGRATION_SINGLE(Np)
                        INTEGER,INTENT(IN)::Np
			IF (ALLOCATED(CALC_VERTICAL_MATCH_SINGLE)) DEALLOCATE(CALC_VERTICAL_MATCH_SINGLE)
                        ALLOCATE(CALC_VERTICAL_MATCH_SINGLE(0:Np))

#include "vertical_pointers_single.F90"
        ENDSUBROUTINE 

        SUBROUTINE OBTAIN_MATCH_CELL_SINGLE(Np,p,q,A,etah,eta2,x,h,e,rho_r,iwm,GII)
                INTEGER,INTENT(IN)::Np
                COMPLEX(REALPARM),INTENT(IN)::p(2),q(2),A(2)
                COMPLEX(REALPARM),INTENT(IN)::etah,eta2,e(5)
                REAL(REALPARM),INTENT(IN)::x,h
                COMPLEX(REALPARM),INTENT(IN)::rho_r,iwm
                COMPLEX(REALPARM),INTENT(INOUT)::GII(1:8,0:Np)
                COMPLEX(REALPARM)::GA(1:8),S
                INTEGER::Jn,Jm,N0
                N0=0
		DO Jn=0,Np
                        CALL CALC_VERTICAL_MATCH_SINGLE(Jn)%P(p,q,etah,e,x,GA)
                        GII(RC_G1,Jn)=A(1)*GA(RC_MG1)*h
                        S=GA(RC_MG1DZDZ)-GA(RC_MG1)*eta2*h*h
                        GII(RC_G3DZ,Jn)=-(A(2)*GA(RC_MG2DZDZ0)+A(1)*S)/h*rho_r
                        GII(RC_G2DZ,Jn)=A(2)*GA(RC_MG2DZ)*rho_r
                        GII(RC_G2DZ0,Jn)=A(2)*GA(RC_MG2DZ0)*rho_r
                        GII(RC_G2DZDZ,Jn)=A(2)*(GA(RC_MG2DZDZ)/h*rho_r+GA(RC_MG2)*h*iwm)
                        GII(RC_G3,Jn)=-(A(2)*GA(RC_MG2DZ0)/rho_r)+A(1)*GA(RC_MG1DZ)/h
                        GII(RC_G1DZ,Jn)=A(1)*GA(RC_MG1DZ)
                        GII(RC_G2,Jn)=A(2)*GA(RC_MG2)*h
		ENDDO
        ENDSUBROUTINE
ENDMODULE
