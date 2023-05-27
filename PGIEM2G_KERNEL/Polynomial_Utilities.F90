
MODULE POLYNOMIAL_UTILITIES_MODULE
	USE CONST_MODULE
        IMPLICIT NONE
        PRIVATE

        PUBLIC:: POL_ORDER_TYPE,MAX_LATERAL_ORDER
        PUBLIC:: GET_SIGN_NAIVE, GET_REPACK_INDEX
        PUBLIC:: CREATE_POL_DATA,CALC_FULL_LENGTH,CALC_DIFF_SIGN_LENGTH,CALC_SAME_SIGN_LENGTH
        PUBLIC:: CALC_SQR_NORM
        PUBLIC:: FIELD_AT_TOP_BORDER, FIELD_AT_TOP_BORDER_MIDDLE 
        PUBLIC:: POLYNOMIALS_INITIALIZATION
        TYPE POL_ORDER_TYPE
                INTEGER::Nx,Ny,Nz
                INTEGER::Lx,Ly,Lxy
        ENDTYPE
#ifdef MAX_HOR_ORDER
        INTEGER,PARAMETER::MAX_LATERAL_ORDER=MIN(MAX_HOR_ORDER,15)
#else
        INTEGER,PARAMETER::MAX_LATERAL_ORDER=10
#endif
        INTEGER,PARAMETER::MAX_LATERAL_LENGTH=((MAX_LATERAL_ORDER+1)*(MAX_LATERAL_ORDER+2))/2

        COMPLEX(REALPARM):: NAIVE_PACK_SIGN(MAX_LATERAL_LENGTH,0:MAX_LATERAL_ORDER)

        REAL(REALPARM)::LEGENDRE_AT_ZERO(0:MAX_LATERAL_ORDER)!=(/1d0,0d0,-0.5d0,0d0,0.375d0,0d0/);


        INTEGER:: SAME_SIGN_LENGTH(0:MAX_LATERAL_ORDER,0:MAX_LATERAL_ORDER)

        INTEGER:: REPACKED_INDEXES(0:MAX_LATERAL_LENGTH-1,0:MAX_LATERAL_ORDER)

        INTERFACE GET_SIGN_NAIVE
                MODULE PROCEDURE GET_SIGN_NAIVE1,GET_SIGN_NAIVE2
        ENDINTERFACE

        INTERFACE GET_REPACK_INDEX
                MODULE PROCEDURE GET_REPACK_INDEX1,GET_REPACK_INDEX2
        ENDINTERFACE

        INTERFACE CALC_FULL_LENGTH
                MODULE PROCEDURE CALC_FULL_LENGTH1, CALC_FULL_LENGTH2
        ENDINTERFACE

        INTERFACE CALC_SAME_SIGN_LENGTH
                MODULE PROCEDURE CALC_SAME_SIGN_LENGTH1,  CALC_SAME_SIGN_LENGTH2
        ENDINTERFACE

        INTERFACE CALC_DIFF_SIGN_LENGTH
                MODULE PROCEDURE CALC_DIFF_SIGN_LENGTH1,  CALC_DIFF_SIGN_LENGTH2
        ENDINTERFACE
        CONTAINS
                FUNCTION CREATE_POL_DATA(Nx,Ny,Nz) RESULT(POL)
                        INTEGER,INTENT(IN)::Nx,Ny,Nz
                        TYPE (POL_ORDER_TYPE)::POL
                        POL%Nx=Nx
                        POL%Ny=Ny
                        POL%Nz=Nz
                        POL%Lx=CALC_FULL_LENGTH(Nx)
                        POL%Ly=CALC_FULL_LENGTH(Ny)
                        POL%Lxy=POL%Lx*POL%Ly
                ENDFUNCTION



                FUNCTION CALC_FULL_LENGTH1(N) RESULT (L)
                        INTEGER,INTENT(IN)::N
                        INTEGER::L
                        L=((N+1)*(N+2))/2
                ENDFUNCTION

                FUNCTION CALC_FULL_LENGTH2(N,M) RESULT (L)
                        INTEGER,INTENT(IN)::N,M
                        INTEGER::L
                        INTEGER::N1,M1
                        N1=MIN(N,M)
                        M1=MAX(N,M)
                        L=((N1+1)*(N1+2))/2+(N1+1)*(M1-N1)
                ENDFUNCTION
                
                FUNCTION GET_SIGN_NAIVE1(N) RESULT(S)
                        INTEGER,INTENT(IN)::N
                        COMPLEX(REALPARM)::S
                        S=NAIVE_PACK_SIGN(N,MAX_LATERAL_ORDER)
                ENDFUNCTION

                FUNCTION GET_SIGN_NAIVE2(N,M) RESULT(S)
                        INTEGER,INTENT(IN)::N,M
                        COMPLEX(REALPARM)::S
                        S=NAIVE_PACK_SIGN(N,M)
                ENDFUNCTION

                FUNCTION GET_REPACK_INDEX1(N) RESULT(K)
                        INTEGER,INTENT(IN)::N
                        INTEGER::K
                        K=REPACKED_INDEXES(N,MAX_LATERAL_ORDER)
                ENDFUNCTION

                FUNCTION GET_REPACK_INDEX2(N,M) RESULT(K)
                        INTEGER,INTENT(IN)::N,M
                        INTEGER::K
                        K=REPACKED_INDEXES(N,M)
                ENDFUNCTION

                FUNCTION CALC_SAME_SIGN_LENGTH1(N) RESULT (L)
                        INTEGER,INTENT(IN)::N
                        INTEGER::L
                        L=SAME_SIGN_LENGTH(N,N)
                ENDFUNCTION

                FUNCTION CALC_SAME_SIGN_LENGTH2(N,M) RESULT (L)
                        INTEGER,INTENT(IN)::N,M
                        INTEGER::L
                        INTEGER::N1,M1
                        N1=MIN(N,M)
                        M1=MAX(N,M)
                        L=SAME_SIGN_LENGTH(N1,M1)
                ENDFUNCTION

                FUNCTION CALC_DIFF_SIGN_LENGTH1(N) RESULT (L)
                        INTEGER,INTENT(IN)::N
                        INTEGER::L
                        L=CALC_FULL_LENGTH(N)-CALC_SAME_SIGN_LENGTH(N)
                ENDFUNCTION

                FUNCTION CALC_DIFF_SIGN_LENGTH2(N,M) RESULT (L)
                        INTEGER,INTENT(IN)::N,M
                        INTEGER::L
                        L=CALC_FULL_LENGTH(N,M)-CALC_SAME_SIGN_LENGTH(N,M)
                ENDFUNCTION
                FUNCTION CALC_SQR_NORM(Ipx,Ipy,Ipz) RESULT(R)
                        INTEGER,INTENT(IN)::Ipx,Ipy,Ipz
                        REAL(REALPARM)::R
                        R=SQRT((R_TWO*Ipz+1)*(R_TWO*Ipy+1)*(R_TWO*Ipx+1))
                ENDFUNCTION

	SUBROUTINE FIELD_AT_TOP_BORDER(Ein,Et)
		COMPLEX(REALPARM),INTENT(IN)::Ein(EX:,0:,0:,0:,1:,1:,1:)
		COMPLEX(REALPARM),INTENT(INOUT)::Et(EX:,1:,1:)
		INTEGER::Ix,Iy,Ipx,Ipy,Ipz,Ic
		INTEGER::Px,Py,Pz
		COMPLEX(REALPARM)::s
		Pz=SIZE(Ein,2)-1
		Px=SIZE(Ein,3)-1
		Py=SIZE(Ein,4)-1
		DO Iy=1,SIZE(Et,3)
		    DO Ix=1,SIZE(Et,2)
			DO Ic=EX,EZ
			    s=C_ONE
			    Et(Ic,Ix,Iy)=C_ZERO
			    DO Ipz=0,Pz
				Et(Ic,Ix,Iy)=Et(Ic,Ix,Iy)+s*Ein(Ic,Ipz,0,0,Ix,Iy,1)
				s=-s
			    ENDDO
			ENDDO
		    ENDDO
		ENDDO
	ENDSUBROUTINE
	SUBROUTINE FIELD_AT_TOP_BORDER_MIDDLE(Ein,Et)
		COMPLEX(REALPARM),INTENT(IN)::Ein(1:,0:,0:,0:,1:,1:,1:)
		COMPLEX(REALPARM),INTENT(INOUT)::Et(1:,1:,1:)
		INTEGER::Ix,Iy,Ipx,Ipy,Ipz,Ic
		INTEGER::Px,Py,Pz
		COMPLEX(REALPARM)::s
		Pz=SIZE(Ein,2)-1
		Px=SIZE(Ein,3)-1
		Py=SIZE(Ein,4)-1
		DO Iy=1,SIZE(Ein,6)
		    DO Ix=1,SIZE(Ein,5)
			    Et(:,Ix,Iy)=C_ZERO
                            DO Ipy=0,Py
                                    DO Ipx=0,Px
			                    s=C_ONE
                			    DO Ipz=0,Pz
		                		Et(:,Ix,Iy)=Et(:,Ix,Iy)+s*Ein(:,Ipz,Ipx,Ipy,Ix,Iy,1)*&
                                                        &LEGENDRE_AT_ZERO(Ipx)*LEGENDRE_AT_ZERO(Ipy)
                				s=-s
		                	    ENDDO
                                    ENDDO
                            ENDDO
		    ENDDO
		ENDDO
	ENDSUBROUTINE

        SUBROUTINE POLYNOMIALS_INITIALIZATION
                INTEGER::I,J,K,Kp,Kn,L
                REPACKED_INDEXES=-ONE
                NAIVE_PACK_SIGN=ZERO
                SAME_SIGN_LENGTH=-ONE
                DO L=0,MAX_LATERAL_ORDER
                        K=0;
                        Kp=1;
                        Kn=1;
                        DO I=0,MAX_LATERAL_ORDER
                                DO J=0,MIN(I,L)
                                        IF (MODULO(I+J,2)==0) THEN    
                                               REPACKED_INDEXES(K,L)=Kp
                                               NAIVE_PACK_SIGN(K+1,L)=C_ONE
                                               Kp=Kp+1
                                        ELSE
                                               REPACKED_INDEXES(K,L)=Kn
                                               NAIVE_PACK_SIGN(K+1,L)=-C_ONE
                                               Kn=Kn+1
                                        ENDIF
                                        K=K+1
                                ENDDO
                                IF (I>=L) THEN
                                        SAME_SIGN_LENGTH(I,L)=Kp-1;
                                ENDIF
                        ENDDO
                ENDDO
        ENDSUBROUTINE

ENDMODULE
