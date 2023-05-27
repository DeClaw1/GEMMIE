!Copyright (c) 2017 Mikhail Kruglyakov 
!This file is part of PGIEM2G.
!
!PGIEM2G is free software: you can redistribute it and/or modify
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

MODULE	APPLY_PROJECTORS_MODULE 
	USE CONST_MODULE
	USE PROJECTION_FUNCTIONS_MODULE
      CONTAINS
	SUBROUTINE APPLY_PROJECTION(Ein,Tx,Ty,Tz,Eout)
			COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
			REAL(REALPARM),INTENT(IN)::Tx(0:,0:,0:),Ty(0:,0:,0:),Tz(0:,0:,0:)
			COMPLEX(REALPARM),INTENT(OUT)::Eout(1:,0:,0:,0:,1:,1:,1:)
			COMPLEX(REALPARM)::Etmp(3,SIZE(Ein,2),SIZE(Eout,3),SIZE(Eout,4),&
					&SIZE(Eout,5),SIZE(Eout,6),SIZE(Ein,7))
			CALL APPLY_PROJECTION_ALONG_LATERAL(Ein,Tx,Ty,Etmp)
			CALL APPLY_PROJECTION_ALONG_Z(Etmp,Tz,Eout)
	ENDSUBROUTINE
	SUBROUTINE APPLY_PROJECTION_ALONG_LATERAL(Ein,Tx,Ty,Eout)
			COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
			REAL(REALPARM),INTENT(IN)::Tx(0:,0:,0:),Ty(0:,0:,0:)
			COMPLEX(REALPARM),INTENT(OUT)::Eout(1:,0:,0:,0:,1:,1:,1:)
			COMPLEX(REALPARM)::Etmp(3,SIZE(Ein,2),SIZE(Eout,3),SIZE(Ein,4),&
					&SIZE(Eout,5),SIZE(Ein,6),SIZE(Ein,7))
			CALL APPLY_PROJECTION_ALONG_X(Ein,Tx,Etmp)
			CALL APPLY_PROJECTION_ALONG_Y(Etmp,Ty,Eout)
	ENDSUBROUTINE

	SUBROUTINE APPLY_PROJECTION_ALONG_X(Ein,Tx,Eout)
			COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
			REAL(REALPARM),INTENT(IN)::Tx(0:,0:,0:)
			COMPLEX(REALPARM),INTENT(OUT)::Eout(1:,0:,0:,0:,1:,1:,1:)
			INTEGER::Lin,Lout
			Lin=SIZE(Ein,5)
			Lout=SIZE(Eout,5)
			IF (Lin<Lout) THEN
				CALL APPLY_PROJECTION_ALONG_X_SPLIT(Ein,Tx,Eout)
			ELSE
				CALL APPLY_PROJECTION_ALONG_X_MERGE(Ein,Tx,Eout)
			ENDIF

	ENDSUBROUTINE

	SUBROUTINE APPLY_PROJECTION_ALONG_Y(Ein,Ty,Eout)
			COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
			REAL(REALPARM),INTENT(IN)::Ty(0:,0:,0:)
			COMPLEX(REALPARM),INTENT(OUT)::Eout(1:,0:,0:,0:,1:,1:,1:)
			INTEGER::Lin,Lout
			Lin=SIZE(Ein,6)
			Lout=SIZE(Eout,6)
			IF (Lin<Lout) THEN
				CALL APPLY_PROJECTION_ALONG_Y_SPLIT(Ein,Ty,Eout)
			ELSE
				CALL APPLY_PROJECTION_ALONG_Y_MERGE(Ein,Ty,Eout)
			ENDIF

	ENDSUBROUTINE

	SUBROUTINE APPLY_PROJECTION_ALONG_Z(Ein,Tz,Eout)
			COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
			REAL(REALPARM),INTENT(IN)::Tz(0:,0:,0:)
			COMPLEX(REALPARM),INTENT(OUT)::Eout(1:,0:,0:,0:,1:,1:,1:)
			INTEGER::Lin,Lout
			Lin=SIZE(Ein,7)
			Lout=SIZE(Eout,7)
			IF (Lin<Lout) THEN
				CALL APPLY_PROJECTION_ALONG_Z_SPLIT(Ein,Tz,Eout)
			ELSE
				CALL APPLY_PROJECTION_ALONG_Z_MERGE(Ein,Tz,Eout)
			ENDIF

	ENDSUBROUTINE

!--------------------------------------------------------------------------------------------------------------!
	SUBROUTINE APPLY_PROJECTION_ALONG_X_MERGE(Ein,Tx,Eout)
			COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
			REAL(REALPARM),INTENT(IN)::Tx(0:,0:,0:)
			COMPLEX(REALPARM),INTENT(OUT)::Eout(1:,0:,0:,0:,1:,1:,1:)
			COMPLEX(REALPARM)::S(3,SIZE(Eout,2),SIZE(Eout,4),SIZE(Eout,6),SIZE(Eout,7))
			INTEGER::Px1
			INTEGER::Px2,Lx
			INTEGER::Ipx1,Ipx2
			INTEGER::Ix1,Ix2,Ix3
			Px1=SIZE(Tx,1)-1
			Px2=SIZE(Tx,2)-1
			Lx=SIZE(Tx,3)
			S=C_ZERO
			DO Ix1=1,SIZE(Eout,5)
				DO Ipx1=0,Px1
					S=C_ZERO
					DO Ix2=0,Lx-1
						Ix3=Ix2+(Ix1-1)*Lx+1
						DO Ipx2=0,Px2
							S=S+Ein(:,:,Ipx2,:,Ix3,:,:)*Tx(Ipx1,Ipx2,Ix2)
						ENDDO
					ENDDO
					Eout(:,:,Ipx1,:,Ix1,:,:)=S
				ENDDO
			 ENDDO
	ENDSUBROUTINE


	SUBROUTINE APPLY_PROJECTION_ALONG_X_SPLIT(Ein,Tx,Eout)
			COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
			REAL(REALPARM),INTENT(IN)::Tx(0:,0:,0:)
			COMPLEX(REALPARM),INTENT(OUT)::Eout(1:,0:,0:,0:,1:,1:,1:)
			COMPLEX(REALPARM)::S(3,SIZE(Eout,2),SIZE(Eout,4),SIZE(Eout,6),SIZE(Eout,7))
			INTEGER::Px1
			INTEGER::Px2,Lx
			INTEGER::Ipx1,Ipx2
			INTEGER::Ix1,Ix2,Ix3
			REAL(REALPARM)::c
			Px1=SIZE(Tx,1)-1
			Px2=SIZE(Tx,2)-1
			Lx=SIZE(Tx,3)
			DO Ix1=1,SIZE(Ein,5)
				DO Ix2=0,Lx-1
					Ix3=Ix2+(Ix1-1)*Lx+1
					DO Ipx1=0,Px1
						S=C_ZERO
						DO Ipx2=0,Px2
							S=S+Ein(:,:,Ipx2,:,Ix1,:,:)*Tx(Ipx1,Ipx2,Ix2)
						ENDDO
						Eout(:,:,Ipx1,:,Ix3,:,:)=S
					ENDDO
				ENDDO
			 ENDDO
	ENDSUBROUTINE

!--------------------------------------------------------------------------------------------------------------!
	SUBROUTINE APPLY_PROJECTION_ALONG_Y_MERGE(Ein,Ty,Eout)
			COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
			REAL(REALPARM),INTENT(IN)::Ty(0:,0:,0:)
			COMPLEX(REALPARM),INTENT(OUT)::Eout(1:,0:,0:,0:,1:,1:,1:)
			COMPLEX(REALPARM)::S(3,SIZE(Eout,2),SIZE(Eout,3),SIZE(Eout,5),SIZE(Eout,7))
			INTEGER::Py1
			INTEGER::Py2,Ly
			INTEGER::Ipy1,Ipy2
			INTEGER::Iy1,Iy2,Iy3
			Py1=SIZE(Ty,1)-1
			Py2=SIZE(Ty,2)-1
			Ly=SIZE(Ty,3)
			S=C_ZERO
			DO Iy1=1,SIZE(Eout,6)
				DO Ipy1=0,Py1
					S=C_ZERO
					DO Iy2=0,Ly-1
						Iy3=Iy2+(Iy1-1)*Ly+1
						DO Ipy2=0,Py2
							S=S+Ein(:,:,:,Ipy2,:,Iy3,:)*Ty(Ipy1,Ipy2,Iy2)
						ENDDO
					ENDDO
					Eout(:,:,:,Ipy1,:,Iy1,:)=S
				ENDDO
			 ENDDO
	ENDSUBROUTINE


	SUBROUTINE APPLY_PROJECTION_ALONG_Y_SPLIT(Ein,Ty,Eout)
			COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
			REAL(REALPARM),INTENT(IN)::Ty(0:,0:,0:)
			COMPLEX(REALPARM),INTENT(OUT)::Eout(1:,0:,0:,0:,1:,1:,1:)
			COMPLEX(REALPARM)::S(3,SIZE(Eout,2),SIZE(Eout,3),SIZE(Eout,5),SIZE(Eout,7))
			INTEGER::Nx,Ny,Nz
			INTEGER::Py1
			INTEGER::Py2,Ly
			INTEGER::Ipy1,Ipy2
			INTEGER::Iy1,Iy2,Iy3
			Py1=SIZE(Ty,1)-1
			Py2=SIZE(Ty,2)-1
			Ly=SIZE(Ty,3)
			DO Iy1=1,SIZE(Ein,6)
				DO Iy2=0,Ly-1
					Iy3=Iy2+(Iy1-1)*Ly+1
					DO Ipy1=0,Py1
						S=C_ZERO
						DO Ipy2=0,Py2
							S=S+Ein(:,:,:,Ipy2,:,Iy1,:)*Ty(Ipy1,Ipy2,Iy2)
						ENDDO
						Eout(:,:,:,Ipy1,:,Iy3,:)=S
					ENDDO
				ENDDO
			 ENDDO
	ENDSUBROUTINE
!--------------------------------------------------------------------------------------------------------------!
	SUBROUTINE APPLY_PROJECTION_ALONG_Z_MERGE(Ein,Tz,Eout)
			COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
			REAL(REALPARM),INTENT(IN)::Tz(0:,0:,0:)
			COMPLEX(REALPARM),INTENT(OUT)::Eout(1:,0:,0:,0:,1:,1:,1:)
			COMPLEX(REALPARM)::S(3,SIZE(Eout,3),SIZE(Eout,4),SIZE(Eout,5),SIZE(Eout,6))
			INTEGER::Pz1
			INTEGER::Pz2,Lz
			INTEGER::Ipz1,Ipz2
			INTEGER::Iz1,Iz2,Iz3
			Pz1=SIZE(Tz,1)-1
			Pz2=SIZE(Tz,2)-1
			Lz=SIZE(Tz,3)
			S=C_ZERO
			DO Iz1=1,SIZE(Eout,7)
				DO Ipz1=0,Pz1
					S=C_ZERO
					DO Iz2=0,Lz-1
						Iz3=Iz2+(Iz1-1)*Lz+1
						DO Ipz2=0,Pz2
							S=S+Ein(:,Ipz2,:,:,:,:,Iz3)*Tz(Ipz1,Ipz2,Iz2)
						ENDDO
					ENDDO
					Eout(:,Ipz1,:,:,:,:,Iz1)=S
				ENDDO
			 ENDDO
	ENDSUBROUTINE

	SUBROUTINE APPLY_PROJECTION_ALONG_Z_SPLIT(Ein,Tz,Eout)
			COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
			REAL(REALPARM),INTENT(IN)::Tz(0:,0:,0:)
			COMPLEX(REALPARM),INTENT(OUT)::Eout(1:,0:,0:,0:,1:,1:,1:)
			COMPLEX(REALPARM)::S(3,SIZE(Eout,3),SIZE(Eout,4),SIZE(Eout,5),SIZE(Eout,6))
			INTEGER::Pz1
			INTEGER::Pz2,Lz
			INTEGER::Ipz1,Ipz2
			INTEGER::Iz1,Iz2,Iz3
			Pz1=SIZE(Tz,1)-1
			Pz2=SIZE(Tz,2)-1
			Lz=SIZE(Tz,3)

			DO Iz1=1,SIZE(Ein,7)
				DO Iz2=0,Lz-1
					Iz3=Iz2+(Iz1-1)*Lz+1
					DO Ipz1=0,Pz1
						S=C_ZERO
						DO Ipz2=0,Pz2
							S=S+Ein(:,Ipz2,:,:,:,:,Iz1)*Tz(Ipz1,Ipz2,Iz2)
						ENDDO
						Eout(:,Ipz1,:,:,:,:,Iz3)=S
					ENDDO
				ENDDO
			 ENDDO
	ENDSUBROUTINE

!--------------------------------------------------------------------------------------------------------------!

	SUBROUTINE NESTED_PROJECTION_COEFFICIENTS_MERGE(Pfrom,Pto,N,T)
		INTEGER,INTENT(IN)::Pfrom,Pto,N
		REAL(REALPARM),INTENT(OUT)::T(0:Pto,0:Pfrom,1:N)
		INTEGER::I,Ip1,Ip2
		REAL(REALPARM)::p,s,w
		p=R_ONE/N
		DO I=0,N-1
			s=I
			DO Ip1=0,PFrom
				DO Ip2=0,PTo
					T(Ip2,Ip1,I+1)=ProjectionCoeff(Ip1,Ip2)%P(p,s)				   
				ENDDO
			ENDDO
		ENDDO
	ENDSUBROUTINE

	SUBROUTINE NESTED_PROJECTION_COEFFICIENTS_SPLIT(Pfrom,Pto,N,T)
		INTEGER,INTENT(IN)::Pfrom,Pto,N
		REAL(REALPARM),INTENT(OUT)::T(0:Pto,0:Pfrom,1:N)
		INTEGER::I,Ip1,Ip2
		REAL(REALPARM)::p,s,w
		p=R_ONE/N
		DO I=0,N-1
			s=I
			DO Ip1=0,PFrom
				DO Ip2=0,PTo
					w=(R_TWO*Ip2+R_ONE)/(R_TWO*Ip1+R_ONE)/p
					T(Ip2,Ip1,I+1)=w*ProjectionCoeff(Ip2,Ip1)%P(p,s)			    
				ENDDO
			ENDDO
		ENDDO
	ENDSUBROUTINE
ENDMODULE
