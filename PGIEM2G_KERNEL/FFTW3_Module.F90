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

MODULE FFTW3
	USE, INTRINSIC :: iso_c_binding
#ifndef no_FFTW_MPI
#ifdef SX_ACE
	INCLUDE 'fftw3-mpi.F90'
#else
	INCLUDE 'fftw3-mpi.f03'
#endif
#else
        INCLUDE  'fftw3.f03'
#endif
!	INCLUDE  'fftw3.f03'
END MODULE

