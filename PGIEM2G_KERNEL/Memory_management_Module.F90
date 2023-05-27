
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

MODULE  MEMORY_MANAGER_MODULE
USE CONST_MODULE
USE FFTW3
USE, INTRINSIC :: ISO_FORTRAN_ENV 
IMPLICIT NONE
PROCEDURE(COMPLEX_ALLOCATOR),POINTER::ALLOCATE_COMPLEX!=>fftw_alloc_complex
PROCEDURE(COMPLEX_DEALLOCATOR),POINTER::DEALLOCATE_COMPLEX!=>fftw_free

TYPE OPERATOR_C_PTR
                TYPE(C_PTR)::kernel
                TYPE(C_PTR)::input_fft_in
                TYPE(C_PTR)::input_fft_out
                TYPE(C_PTR)::output_fft_in
                TYPE(C_PTR)::output_fft_out
                INTEGER(C_INTPTR_T)::kernel_length
                INTEGER(C_INTPTR_T)::input_fft_length
                INTEGER(C_INTPTR_T)::output_fft_length
ENDTYPE

INTERFACE 
    FUNCTION COMPLEX_ALLOCATOR(N) RESULT(ptr) BIND(C) 
                USE, INTRINSIC :: iso_c_binding
                INTEGER(C_INTPTR_T),VALUE::N
                TYPE(C_PTR)::ptr
    END FUNCTION
    SUBROUTINE COMPLEX_DEALLOCATOR(ptr)  BIND(C)
                USE, INTRINSIC :: iso_c_binding
                TYPE(C_PTR),VALUE::ptr
    END SUBROUTINE
END INTERFACE


CONTAINS
SUBROUTINE SET_DEFAULT_MEMORY_MANAGER
        ALLOCATE_COMPLEX=>fftw_alloc_complex
        DEALLOCATE_COMPLEX=>fftw_free
END SUBROUTINE

SUBROUTINE SET_ALLOCATOR(alloc_ptr,free_ptr)
        PROCEDURE(COMPLEX_ALLOCATOR),POINTER,INTENT(IN)::alloc_ptr
        PROCEDURE(COMPLEX_DEALLOCATOR),POINTER,INTENT(IN)::free_ptr
        ALLOCATE_COMPLEX=>alloc_ptr
        DEALLOCATE_COMPLEX=>free_ptr
END SUBROUTINE

ENDMODULE
