MODULE VERTICAL_MATCH_MODULE_V3
      USE PSI_MODULE
      USE EXPONENT_ABS_EXPANSION_MODULE
      USE CONST_MODULE
        USE LEGENDRE_VERTICAL_OPTIONS_MODULE

	USE SHIFTED_EXPONENT_MODULE 
      IMPLICIT NONE
      PRIVATE
      PUBLIC ::OBTAIN_MATCH_CELL_DOUBLE
      CONTAINS
        SUBROUTINE OBTAIN_MATCH_CELL_DOUBLE(Np,p,q,A,etah,eta2,h,e,Psi,csigma,iwm,GII)
                INTEGER,INTENT(IN)::Np
                COMPLEX(REALPARM),INTENT(IN)::p(2),q(2),A(2)
                COMPLEX(REALPARM),INTENT(IN)::etah,eta2,e(2),Psi(0:Np)
                REAL(REALPARM),INTENT(IN)::h
                COMPLEX(REALPARM),INTENT(IN)::csigma,iwm
                COMPLEX(REALPARM),INTENT(INOUT)::GII(0:Np,0:Np,4)
                COMPLEX(REALPARM)::ABC_ABS(0:Np,0:Np,3)
                COMPLEX(REALPARM)::SMOOTH_PART(0:Np,0:Np,7)
                COMPLEX(REALPARM)::EXP1,EXP2
                INTEGER::Jn,Jm,N0
#ifndef NO_SINGULARITY
                CALL CALCULATE_ABC_MN(Np,etah/2.0_DP,e(1),ABC_ABS)

                ABC_ABS(:,:,1)=ABC_ABS(:,:,1)/etah/4.0_DP*h
                ABC_ABS(:,:,2)=ABC_ABS(:,:,2)/etah/2.0_DP*h
                ABC_ABS(:,:,3)=ABC_ABS(:,:,3)/etah*h
#else   
                ABC_ABS=C_ZERO
#endif
    
#ifndef UNIFORM_SPACE
                CALL OBTAIN_SMOOTH_PART(Np,p,q,etah,e(1),eta2,Psi,SMOOTH_PART)
#else
                SMOOTH_PART=C_ZERO
#endif
		DO Jn=0,Np
			DO Jm=0,Jn
				GII(Jm,Jn,1)=h*h*(A(1)*SMOOTH_PART(Jm,Jn,IE_MG1)+ABC_ABS(Jm,Jn,1))
				GII(Jm,Jn,2)=h*(A(2)*SMOOTH_PART(Jm,Jn,IE_MG2DZ)+ABC_ABS(Jm,Jn,2))

				GII(Jn,Jm,2)=h*(A(2)*SMOOTH_PART(Jm,Jn,IE_MG2DZ0)+ABC_ABS(Jn,Jm,2))


				GII(Jm,Jn,3)=A(2)*(SMOOTH_PART(Jm,Jn,IE_MG2DZDZ)/csigma+&
                                              &SMOOTH_PART(Jm,Jn,IE_MG2)*iwm*h*h) 
                                GII(Jm,Jn,3)=GII(Jm,Jn,3)+ABC_ABS(Jm,Jn,3)/csigma+&
                                        &ABC_ABS(Jm,Jn,1)*iwm*h*h

				GII(Jm,Jn,4)=-A(2)*SMOOTH_PART(Jm,Jn,IE_MG2DZDZ0)-&
                                                &A(1)*SMOOTH_PART(Jm,Jn,IE_MG1DZDZ)
			ENDDO
		ENDDO
        ENDSUBROUTINE
        SUBROUTINE OBTAIN_SMOOTH_PART(Np,p,q,etah,e,eta2,Psi,SMOOTH_PART)
                INTEGER,INTENT(IN)::Np
                COMPLEX(REALPARM),INTENT(IN)::p(2),q(2)
                COMPLEX(REALPARM),INTENT(IN)::etah,eta2,e,Psi(0:Np)
                COMPLEX(REALPARM),INTENT(INOUT)::SMOOTH_PART(0:Np,0:Np,7)
                COMPLEX(REALPARM)::EXP1,EXP2
                COMPLEX(REALPARM),PARAMETER::C_TWO=(2d0,0d0)
                INTEGER::Jn,Jm
                SMOOTH_PART=C_ZERO
                EXP1=CALCULATE_EXP1(etah,e)
                EXP2=CALCULATE_EXP2(etah,e)

                SMOOTH_PART(0,0,IE_MG1)=((C_TWO*p(1)+C_ONE)*q(1)+&
                         &p(1))*EXP1**2-C_TWO*p(1)*q(1)*EXP1**3*etah

                SMOOTH_PART(0,0,IE_MG2)=((C_TWO*p(2)+C_ONE)*q(2)+&
                         &p(2))*EXP1**2-C_TWO*p(2)*q(2)*EXP1**3*etah

                SMOOTH_PART(0,0,IE_MG2DZ)=(q(2)-p(2))*EXP1**2*etah
                SMOOTH_PART(0,0,IE_MG2DZ0)=SMOOTH_PART(0,0,IE_MG2DZ)

                SMOOTH_PART(0,0,IE_MG1DZDZ)=SMOOTH_PART(0,0,IE_MG1)*etah**2
                SMOOTH_PART(0,0,IE_MG2DZDZ)=SMOOTH_PART(0,0,IE_MG2)*etah**2

                SMOOTH_PART(0,0,IE_MG2DZDZ0)=C_TWO*p(2)*q(2)*EXP1**3&
                                &*etah**3+C_ONE*((C_ONE-C_TWO*p(2))&
                                &*q(2)+p(2))*EXP1**2*etah**2
                IF (Np==0) RETURN
                SMOOTH_PART(1,0,IE_MG1)=(p(1)-q(1))*EXP1*EXP2
                SMOOTH_PART(1,0,IE_MG2)=(p(2)-q(2))*EXP1*EXP2
                                            
                SMOOTH_PART(1,0,IE_MG2DZ)=EXP1*EXP2*etah*&
                                        &(C_TWO*p(2)*q(2)*EXP1*etah-&
                                        &C_TWO*p(2)*q(2)-q(2)-p(2))
                                            
                SMOOTH_PART(1,0,IE_MG2DZ0)=-EXP1*EXP2*etah*&
                                        &(C_TWO*p(2)*q(2)*EXP1*etah-&
                                        &C_TWO*p(2)*q(2)+q(2)+p(2))

                SMOOTH_PART(1,0,IE_MG1DZDZ)=SMOOTH_PART(1,0,IE_MG1)*etah**2
                SMOOTH_PART(1,0,IE_MG2DZDZ)=SMOOTH_PART(1,0,IE_MG2)*etah**2

                SMOOTH_PART(1,0,IE_MG2DZDZ0)=SMOOTH_PART(1,0,IE_MG2DZDZ)
                                            
                SMOOTH_PART(0,1,IE_MG1)=SMOOTH_PART(1,0,IE_MG1)
                SMOOTH_PART(0,1,IE_MG2)=SMOOTH_PART(1,0,IE_MG2)
                                            
                SMOOTH_PART(0,1,IE_MG2DZ)=SMOOTH_PART(1,0,IE_MG2DZ0)
                SMOOTH_PART(0,1,IE_MG2DZ0)=SMOOTH_PART(1,0,IE_MG2DZ)

                SMOOTH_PART(0,1,IE_MG1DZDZ)=SMOOTH_PART(1,0,IE_MG1DZDZ)
                SMOOTH_PART(0,1,IE_MG2DZDZ)=SMOOTH_PART(1,0,IE_MG2DZDZ)
                SMOOTH_PART(0,1,IE_MG2DZDZ0)=SMOOTH_PART(1,0,IE_MG2DZDZ)


                SMOOTH_PART(1,1,IE_MG1)=EXP2**2*(C_TWO*p(1)*q(1)*EXP1&
                        &*etah-C_TWO*p(1)*q(1)+q(1)+p(1))

                SMOOTH_PART(1,1,IE_MG2)=EXP2**2*(C_TWO*p(2)*q(2)*EXP1&
                        &*etah-C_TWO*p(2)*q(2)+q(2)+p(2))

                                            
                SMOOTH_PART(1,1,IE_MG2DZ)=(q(2)-p(2))*EXP2**2*etah
                SMOOTH_PART(1,1,IE_MG2DZ0)=SMOOTH_PART(1,1,IE_MG2DZ)
                                             
                SMOOTH_PART(1,1,IE_MG1DZDZ)=SMOOTH_PART(1,1,IE_MG1)*etah**2
                SMOOTH_PART(1,1,IE_MG2DZDZ)=SMOOTH_PART(1,1,IE_MG2)*etah**2

                SMOOTH_PART(1,1,IE_MG2DZDZ0)=-EXP2**2*etah**2*&
                                &(C_TWO*p(2)*q(2)*EXP1*etah-&
                                &C_TWO*p(2)*q(2)-q(2)-p(2))
                DO Jn=2,Np
                        SMOOTH_PART(Jn,0,:)=SMOOTH_PART(Jn-2,0,:)*Psi(Jn)
                        SMOOTH_PART(Jn,1,:)=SMOOTH_PART(Jn-2,1,:)*Psi(Jn)
                ENDDO
                DO Jm=2,Np
                        SMOOTH_PART(:,Jm,:)=SMOOTH_PART(:,Jm-2,:)*Psi(Jm)
                ENDDO
        ENDSUBROUTINE
        FUNCTION CALCULATE_EXP1(x,e) RESULT(RES)
                COMPLEX(REALPARM),INTENT(IN)::x,e
                COMPLEX(REALPARM)::RES
                INTEGER,PARAMETER::DP=REALPARM
                RES=SHIFTED_EXP(-x,e,0)
        ENDFUNCTION

        FUNCTION CALCULATE_EXP2(x,e) RESULT(RES)
                COMPLEX(REALPARM),INTENT(IN)::x,e
                COMPLEX(REALPARM)::RES
                INTEGER,PARAMETER::DP=REALPARM
                IF (ABS(x)<1) THEN
                        RES=(x*(x+C_TWO))/6.0_DP*SHIFTED_EXP(-x,e,2)-x/C_TWO
                ELSE
                        RES=((-x*e)-2.0_DP*e-x+2.0_DP)/x/x
                ENDIF
        ENDFUNCTION
ENDMODULE


