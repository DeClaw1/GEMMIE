MODULE EXPONENT_ABS_EXPANSION_MODULE
    USE CALCULATE_EXP_ABS_MAX_ORDERS_MODULE
    USE CALCULATE_EXP_ABS_DIRECT_MODULE 
    IMPLICIT NONE
    PRIVATE
    INTEGER, PARAMETER ::DP = SELECTED_REAL_KIND(15)
    COMPLEX(DP),PARAMETER::C_ONE=1
    COMPLEX(DP),PARAMETER::C_ZERO=0
    REAL(DP),PARAMETER::INV_THRESHOLD=10 
    REAL(DP),PARAMETER::INV_THRESHOLD2=3 
    TYPE RECCURENT_COEFFICIENTS_ABS
        COMPLEX(DP)::Chi(2:NP_HARD_LIMIT+1)
        COMPLEX(DP)::ChiPrime(2:NP_HARD_LIMIT+1)
        COMPLEX(DP)::ChiDelta(1:NP_HARD_LIMIT+1)
        COMPLEX(DP)::A1(0:NP_HARD_LIMIT-1)
        COMPLEX(DP)::A2(0:NP_HARD_LIMIT-1)
        COMPLEX(DP)::B1(0:NP_HARD_LIMIT-1)
        COMPLEX(DP)::B2(0:NP_HARD_LIMIT-1)
        COMPLEX(DP)::C2(0:NP_HARD_LIMIT-1)
    ENDTYPE
    PUBLIC:: CALCULATE_ABC_MN
CONTAINS

    SUBROUTINE CALCULATE_ABC_MN(Np,x,e,ABC)
        INTEGER,INTENT(IN)::Np
        COMPLEX(DP),INTENT(IN)::x,e
        COMPLEX(DP),INTENT(INOUT)::ABC(0:Np,0:Np,3)
        TYPE(RECCURENT_COEFFICIENTS_ABS)::COEFFS
        COMPLEX(DP)::ABCNN(0:Np,3)
        INTEGER::I,J,Nm
        Nm=GET_NPMAX(Np)
        CALL CALCULATE_REC_COEFFS_ABS(Nm,x,COEFFS)
        CALL CALCULATE_ABC_NN(COEFFS,x,e,Np,ABCNN)
        ABC=C_ZERO

        DO I=0,Np-1
            ABC(I,I,1)=ABCNN(I,1)
            ABC(I+1,I,2)=ABCNN(I,2)
            ABC(I,I+1,2)=-ABCNN(I,2)
            ABC(I,I,3)=ABCNN(I,3)
        ENDDO
        ABC(Np,Np,1)=ABCNN(Np,1)
        ABC(Np,Np,3)=ABCNN(Np,3)
        IF (Np==0) RETURN
        ASSOCIATE(CHI=>COEFFS%Chi,CHIPRIME=>COEFFS%ChiPrime,&
                &CHIDELTA=>COEFFS%ChiDelta)
            DO I=Np,2,-1
                ABC(I-2,I,3)=ABCNN(I,3)*Chi(I)
                ABC(I,I-2,3)=ABC(I-2,I,3)
                DO J=I-4,0,-1
                    ABC(J,I,3)=ABC(J+2,I,3)*Chi(J+2)
                    ABC(I,J,3)=ABC(J,I,3)
                ENDDO
            ENDDO
            IF (ABS(x)<=INV_THRESHOLD2) THEN                
                DO I=Np,2,-1
                    ABC(I-2,I,1)=ABCNN(I,1)*Chi(I)-&
                        &4.0_DP/(2.0_DP*I+1.0_DP)*ChiPrime(I)
                    ABC(I,I-2,1)=ABC(I-2,I,1)
                    DO J=I-4,0,-1
                        ABC(J,I,1)=ABC(J+2,I,1)*Chi(J+2)
                        ABC(I,J,1)=ABC(J,I,1)
                    ENDDO
                ENDDO
            ELSE
                DO I=Np,2,-1
                    DO J=I-2,0,-1
                        ABC(J,I,1)=ABC(J,I,3)/x/x
                        ABC(I,J,1)=ABC(J,I,1)
                    ENDDO
                ENDDO
            ENDIF
            DO I=Np,2,-1
                DO J=I-3,0,-1
                    ABC(J,I,2)=ABC(J+2,I,2)*Chi(J+2)
                    ABC(I,J,2)=-ABC(J,I,2)
                ENDDO
            ENDDO

        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_ABC_NN_OLD(COEFFS,x,e,Np,ABC)
        TYPE(RECCURENT_COEFFICIENTS_ABS),INTENT(IN)::COEFFS
        COMPLEX(DP),INTENT(IN)::x,e
        INTEGER,INTENT(IN)::Np
        COMPLEX(DP),INTENT(INOUT)::ABC(0:Np,3)
        COMPLEX(DP)::RA(0:1),RB(0:1),RC(0:1)
        COMPLEX(DP)::RA1(0:1),RB1(0:1),RC1(0:1)
        INTEGER::I,J,I1,Nm
 !       RA=CALCULATE_ANN_NMAX(x,Np)
 !       RB=CALCULATE_BNN_NMAX(x,Np)
 !       RC=CALCULATE_CNN_NMAX(x,Np)

        !CALL CALCULATE_ABC_NMAX2(8,x,e,RA1,RB1,RC1,Nm)   

        RA=CALCULATE_ANN_NMAX(x,90)
        RB=CALCULATE_BNN_NMAX(x,90)
        RC=CALCULATE_CNN_NMAX(x,90)

        DO I=NP_MAX_OLD-1,Np,-1
            J=MOD(I,2)
            RA(J)=RA(J)*COEFFS%A1(I)+COEFFS%A2(I)
            RB(J)=RB(J)*COEFFS%B1(I)+COEFFS%B2(I)
            RC(J)=RC(J)*COEFFS%A1(I)+COEFFS%C2(I)
            IF (I==8) THEN
                PRINT*,REAL( x) ,ABS(RA(0)/RA1(0)-1), RA1(0),RA(0) !RB(0)/RB1(0), RC(0)/RC1(0)
                PRINT*,REAL(x),ABS(RB(0)/RB1(0)-1), RB1(0),RB(0) !RB(0)/RB1(0), RC(0)/RC1(0)
                PRINT*,REAL(x),ABS(RC(0)/RC1(0)-1), RC1(0),RC(0) !RB(0)/RB1(0), RC(0)/RC1(0)
            ENDIF
        ENDDO
        J=MOD(Np,2)
        ABC(Np,1)=RA(J)
        ABC(Np,2)=RB(J)
        ABC(Np,3)=RC(J)
        IF (Np==0) RETURN
        ABC(Np-1,1)=RA(1-J)*COEFFS%A1(Np-1)+COEFFS%A2(Np-1)
        ABC(Np-1,2)=RB(1-J)*COEFFS%B1(Np-1)+COEFFS%B2(Np-1)
        ABC(Np-1,3)=RC(1-J)*COEFFS%A1(Np-1)+COEFFS%C2(Np-1)
        DO I=Np-2,0,-1
            ABC(I,1)=ABC(I+2,1)*COEFFS%A1(I)+COEFFS%A2(I)
            ABC(I,2)=ABC(I+2,2)*COEFFS%B1(I)+COEFFS%B2(I)
            ABC(I,3)=ABC(I+2,3)*COEFFS%A1(I)+COEFFS%C2(I)
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_ABC_NN(COEFFS,x,e,Np,ABC)
        TYPE(RECCURENT_COEFFICIENTS_ABS),INTENT(IN)::COEFFS
        COMPLEX(DP),INTENT(IN)::x,e
        INTEGER,INTENT(IN)::Np
        COMPLEX(DP),INTENT(INOUT)::ABC(0:Np,3)
        COMPLEX(DP)::RA(0:1),RB(0:1),RC(0:1)
        INTEGER::I,J,I1,Nm

        CALL CALCULATE_ABC_NMAX(Np,x,e,RA,RB,RC,Nm)   

        DO I=Nm-2,Np-1,-1
            J=MOD(I,2)
            RA(J)=RA(J)*COEFFS%A1(I)+COEFFS%A2(I)
            RB(J)=RB(J)*COEFFS%B1(I)+COEFFS%B2(I)
            RC(J)=RC(J)*COEFFS%A1(I)+COEFFS%C2(I)
        ENDDO
        
        J=MOD(Np,2)

        ABC(Np,1)=RA(J)
        ABC(Np,2)=RB(J)
        ABC(Np,3)=RC(J)
        IF (Np==0) RETURN
        ABC(Np-1,1)=RA(1-J)!*COEFFS%A1(Np-1)+COEFFS%A2(Np-1)
        ABC(Np-1,2)=RB(1-J)!*COEFFS%B1(Np-1)+COEFFS%B2(Np-1)
        ABC(Np-1,3)=RC(1-J)!*COEFFS%A1(Np-1)+COEFFS%C2(Np-1)
        DO I=Np-2,0,-1
            ABC(I,1)=ABC(I+2,1)*COEFFS%A1(I)+COEFFS%A2(I)
            ABC(I,2)=ABC(I+2,2)*COEFFS%B1(I)+COEFFS%B2(I)
            ABC(I,3)=ABC(I+2,3)*COEFFS%A1(I)+COEFFS%C2(I)
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_REC_COEFFS_ABS(Nm,x,COEFFS)
        INTEGER,INTENT(IN)::Nm
        COMPLEX(DP),INTENT(IN)::x
        TYPE(RECCURENT_COEFFICIENTS_ABS),INTENT(INOUT)::COEFFS
        INTEGER::I
        COMPLEX(DP)::y
        IF (Nm>1) CALL CALCULATE_CHI(Nm,x,COEFFS%Chi)
        IF (Nm>1) CALL CALCULATE_CHIPRIME(Nm,x,COEFFS%ChiPrime)
        IF (Nm>0) CALL CALCULATE_CHIDELTA(Nm,x,COEFFS%ChiDelta)
        IF ( ABS(x) <=INV_THRESHOLD ) THEN
            CALL CALCULATE_REC_COEFFS_0_X(COEFFS,x)
            CALL CALCULATE_REC_COEFFS_1_X(COEFFS,x)
            CALL CALCULATE_REC_COEFFS_N_X(Nm,x,COEFFS)
        ELSE
            y=C_ONE/x
            CALL CALCULATE_REC_COEFFS_0_Y(COEFFS,y)
            CALL CALCULATE_REC_COEFFS_1_y(COEFFS,y)
            CALL CALCULATE_REC_COEFFS_N_Y(Nm,y,COEFFS)
        ENDIF
    ENDSUBROUTINE   

    SUBROUTINE CALCULATE_CHI(Nm,x,CHI)
        INTEGER,INTENT(IN)::Nm
        COMPLEX(DP),INTENT(IN)::x
        COMPLEX(DP),INTENT(INOUT)::CHI(2:NP_HARD_LIMIT+1)
        COMPLEX(DP)::y
        INTEGER::I
        IF ( ABS(x) <=INV_THRESHOLD ) THEN
            CHI(2) = x**2/(x*(x+3.E+0_DP)+3.E+0_DP)
            CHI(3) = (x**2*(x+1.E+0_DP))/&
                &(x*(x*(x+6.E+0_DP)+1.5E+1_DP)+1.5E+1_DP)

            DO I=4,Nm+1
                CHI(I)=(x**2/((2.0_DP*I-3.0_DP)*(2.0_DP*I-1.0_DP)-&
                    &x*x*(2.0_DP*I-1.0_DP)/(2.0_DP*I-5.0_DP)*CHI(I-2)+&
                    &x*x*(4.0_DP*I-6.0_DP)/(2.0_DP*I-5.0_DP)))
            ENDDO
        ELSE
            y=C_ONE/x
            CHI(2) = C_ONE/(y*(3.E+0_DP*y+3.E+0_DP)+1.E+0_DP)
            CHI(3) = ((y+1.E+0_DP))/&
                &(y*(y*(1.5E+1_DP*y+1.5E+1_DP)+6.E+0_DP)+1.E+0_DP)

            DO I=4,Nm+1
                CHI(I)=C_ONE/((2.0_DP*I-3.0_DP)*(2.0_DP*I-1.0_DP)*y*y-&
                    &(2.0_DP*I-1.0_DP)/(2.0_DP*I-5.0_DP)*CHI(I-2)+&
                    &(4.0_DP*I-6.0_DP)/(2.0_DP*I-5.0_DP))
            ENDDO
        ENDIF

    ENDSUBROUTINE         

    SUBROUTINE CALCULATE_CHIPRIME(Nm,x,CHIPRIME)
        INTEGER,INTENT(IN)::Nm
        COMPLEX(DP),INTENT(IN)::x
        COMPLEX(DP),INTENT(INOUT)::CHIPRIME(2:NP_HARD_LIMIT+1)
        COMPLEX(DP)::y
        INTEGER::I
        IF (ABS(x)>=INV_THRESHOLD2)  RETURN
        IF ( ABS(x) <=INV_THRESHOLD ) THEN
            CHIPRIME(2) = x/(x*(x+3.E+0_DP)+3.E+0_DP)
            CHIPRIME(3) = (x*(x+1.E+0_DP))/&
                &(x*(x*(x+6.E+0_DP)+1.5E+1_DP)+1.5E+1_DP)

            DO I=4,Nm+1
                CHIPRIME(I)=(x/((2.0_DP*I-3.0_DP)*(2.0_DP*I-1.0_DP)-&
                    &x*x*x*(2.0_DP*I-1.0_DP)/(2.0_DP*I-5.0_DP)*CHIPRIME(I-2)+&
                    &x*x*(4.0_DP*I-6.0_DP)/(2.0_DP*I-5.0_DP)))
            ENDDO
        ELSE
            y=C_ONE/x
            CHIPRIME(2) = y/(y*(3.E+0_DP*y+3.E+0_DP)+1.E+0_DP)
            CHIPRIME(3) = y*(y+1.E+0_DP)/&
                &(y*(y*(1.5E+1_DP*y+1.5E+1_DP)+6.E+0_DP)+1.E+0_DP)

            DO I=4,NP_MAX+1
                CHIPRIME(I)=y*y/((2.0_DP*I-3.0_DP)*(2.0_DP*I-1.0_DP)*y**3-&
                    &(2.0_DP*I-1.0_DP)/(2.0_DP*I-5.0_DP)*CHIPRIME(I-2)+&
                    &y*(4.0_DP*I-6.0_DP)/(2.0_DP*I-5.0_DP))
            ENDDO
        ENDIF

    ENDSUBROUTINE         
    SUBROUTINE CALCULATE_CHIDELTA(Nm,x,CHIDELTA)
        INTEGER,INTENT(IN)::Nm
        COMPLEX(DP),INTENT(IN)::x
        COMPLEX(DP),INTENT(INOUT)::CHIDELTA(1:NP_HARD_LIMIT+1)
        COMPLEX(DP)::y
        INTEGER::I
        IF ( ABS(x) <=INV_THRESHOLD ) THEN
            CHIDELTA(1) = (x**2)/(x+1.E+0_DP)
            CHIDELTA(2) = (x**2*(3.E+0_DP*x+3.E+0_DP))/&
                &(x*(x+3.E+0_DP)+3.E+0)
            CHIDELTA(3) = (x**2*(x*(5.E+0_DP*x+1.5E+1_DP)+1.5E+1_DP))/&
                &(x*(x*(x+6.E+0_DP)+1.5E+1_DP)+1.5E+1_DP)

            DO I=4,Nm+1
                CHIDELTA(I) = ((I*(I*(8.E+0_DP*I-3.6E+1_DP)+2.E+0_DP*CHIDELTA(I-2)+&
                    &4.6E+1_DP)-CHIDELTA(I-2)-1.5E+1_DP)*x**2)/&
                    &((2.E+0_DP*I-5.E+0_DP)*x**2+I*(I*(8.E+0_DP*I-3.6E+1_DP)+&
                    &2.E+0_DP*CHIDELTA(I-2)+4.6E+1_DP)-CHIDELTA(I-2)-1.5E+1_DP)

            ENDDO
        ELSE
            y=C_ONE/x
            CHIDELTA(1) = C_ONE/(y*(y+C_ONE))
            CHIDELTA(2) = (3.E+0_DP*y+3.E+0_DP)/&
                &(y*(y*(3.E+0_DP*y+3.E+0_DP)+1.E+0_DP))
            CHIDELTA(3) =((y*(1.5E+1_DP*y+1.5E+1_DP)+5.E+0_DP))/&
                &(y*(y*(y*(1.5E+1_DP*y+1.5E+1_DP)+6.E+0_DP)+1.E+0_DP))

            DO I=4,Nm+1
                CHIDELTA(I) = (I*(I*(8.E+0_DP*I-3.6E+1_DP)+2.E+0_DP*CHIDELTA(I-2)+&
                    &4.6E+1_DP)-CHIDELTA(I-2)-1.5E+1_DP)/&
                    &((I*(I*(8.E+0_DP*I-3.6E+1_DP)+2.E+0_DP*CHIDELTA(I-2)+&
                    &4.6E+1_DP)-CHIDELTA(I-2)-1.5E+1_DP)*y**2+2.E+0_DP*I-5.E+0_DP)
            ENDDO
        ENDIF

    ENDSUBROUTINE         
    SUBROUTINE CALCULATE_REC_COEFFS_0_X(COEFFS,x)
        TYPE(RECCURENT_COEFFICIENTS_ABS),INTENT(INOUT)::COEFFS
        COMPLEX(DP),INTENT(IN)::x
        COMPLEX(DP)::y

        COEFFS%A1(0) = (x**4)/(x*(x*(1.E+0_DP*x*(x+6.E+0_DP)+1.5E+1_DP)+1.8E+1_DP)+9.E+0_DP)

        COEFFS%A2(0) = ((x*(x*(1.6E+1_DP*x+1.2E+2_DP)+2.4E+2_DP)+1.8E+2_DP))/&
            &(x*(x*(x*(5.E+0_DP*x+3.E+1_DP)+7.5E+1_DP)+9.E+1_DP)+4.5E+1_DP)

        COEFFS%B1(0) = (x**4*(x+1.E+0_DP))/&
            &(x*(x*(x*(x*(x+9.E+0_DP)+3.6E+1_DP)+7.8E+1_DP)+9.E+1_DP)+4.5E+1_DP)

        COEFFS%B2(0) = -(2.E+1_DP*x)/(x*(x*(x+6.E+0_DP)+1.5E+1_DP)+1.5E+1_DP)

        COEFFS%C2(0) = -(1.2E+1_DP*x)/(x*(x+3.E+0_DP)+3.E+0_DP)

    ENDSUBROUTINE   

    SUBROUTINE CALCULATE_REC_COEFFS_0_Y(COEFFS,y)
        TYPE(RECCURENT_COEFFICIENTS_ABS),INTENT(INOUT)::COEFFS
        COMPLEX(DP),INTENT(IN)::y

        COEFFS%A1(0) = C_ONE/(y*(y*(y*(9.E+0_DP*y+1.8E+1_DP)+1.5E+1_DP)+6.E+0_DP)+1.E+0_DP)

        COEFFS%A2(0) = y*(y*(y*(1.8E+2_DP*y+2.4E+2_DP)+1.2E+2_DP)+1.6E+1_DP)/&
            &(y*(y*(y*(4.5E+1_DP*y+9.E+1_DP)+7.5E+1_DP)+3.E+1_DP)+5.E+0_DP)

        COEFFS%B1(0) = (y+1.E+0_DP)/(y*(y*(y*(y*(4.5E+1_DP*y+9.E+1_DP)+7.8E+1_DP)+3.6E+1_DP)+9.E+0_DP)+1.E+0_DP)

        COEFFS%B2(0) = -(2.E+1_DP*y**2)/(y*(y*(1.5E+1_DP*y+1.5E+1_DP)+6.E+0_DP)+1.E+0_DP)

        COEFFS%C2(0) = -(1.2E+1_DP*y)/(y*(3.E+0_DP*y+3.E+0_DP)+1.E+0_DP)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_REC_COEFFS_1_X(COEFFS,x)
        TYPE(RECCURENT_COEFFICIENTS_ABS),INTENT(INOUT)::COEFFS
        COMPLEX(DP),INTENT(IN)::x

        COEFFS%A1(1) = (x**4*(x*(x+2.E+0_DP)+1.E+0_DP))/(x*(x*(x*(x*(1.E+0_DP&
            &*x*(x+1.2E+1_DP)+6.6E+1_DP)+2.1E+2_DP)+4.05E+2_DP)+4.5E+2_DP)+2.25E+2_DP)

        COEFFS%A2(1) = (x*(x*(x*(x*(1.6E+1_DP*x+3.12E+2_DP)+1.416E+3_DP)+2.94E+3_DP)&
            &+2.52E+3_DP))/(x*(x*(x*(x*(x*(2.1E+1_DP*x+2.52E+2_DP)+1.386E+3_DP)&
            &+4.41E+3_DP)+8.505E+3_DP)+9.45E+3_DP)+4.725E+3_DP)

        COEFFS%B1(1) = (x**4*(x*(x*(x+4.E+0_DP)+6.E+0_DP)+3.E+0_DP))/&
            &(x*(x*(x*(x*(x*(x*(x+1.6E+1_DP)+1.2E+2_DP)+&
            &5.4E+2_DP)+1.56E+3_DP)+2.88E+3_DP)+3.15E+3_DP)+1.575E+3_DP)

        COEFFS%B2(1) = (x*((-2.8E+1_DP*x)-2.8E+1_DP))/&
            &(x*(x*(x*(x+1.E+1_DP)+4.5E+1_DP)+1.05E+2_DP)+1.05E+2_DP)

        COEFFS%C2(1) = (x*((-2.E+1_DP*x)-2.E+1_DP))/&
            &(x*(x*(x+6.E+0_DP)+1.5E+1_DP)+1.5E+1_DP)

    ENDSUBROUTINE   

    SUBROUTINE CALCULATE_REC_COEFFS_1_Y(COEFFS,y)
        TYPE(RECCURENT_COEFFICIENTS_ABS),INTENT(INOUT)::COEFFS
        COMPLEX(DP),INTENT(IN)::y
        COEFFS%A1(1) = ((y*(y+2.E+0_DP)+1.E+0_DP))/&
            &(y*(y*(y*(y*(y*(2.25E+2_DP*y+4.5E+2_DP)+4.05E+2_DP)+&
            &2.1E+2_DP)+6.6E+1_DP)+1.2E+1_DP)+1.E+0_DP)

        COEFFS%A2(1) = (y*(y*(y*(y*(2.52E+3_DP*y+2.94E+3_DP)+1.416E+3_DP)&
            &+3.12E+2_DP)+1.6E+1_DP))/&
            &(y*(y*(y*(y*(y*(4.725E+3_DP*y+9.45E+3_DP)+8.505E+3_DP)+&
            &4.41E+3_DP)+1.386E+3_DP)+2.52E+2_DP)+2.1E+1_DP)

        COEFFS%B1(1) = ((y*(y*(3.E+0_DP*y+6.E+0_DP)+4.E+0_DP)+1.E+0_DP))/&
            &(y*(y*(y*(y*(y*(y*(1.575E+3_DP*y+3.15E+3_DP)+2.88E+3_DP)+&
            &1.56E+3_DP)+5.4E+2_DP)+1.2E+2_DP)+1.6E+1_DP)+1.E+0_DP)

        COEFFS%B2(1) = (y**2*((-2.8E+1_DP*y)-2.8E+1_DP))/&
            &(y*(y*(y*(1.05E+2_DP*y+1.05E+2_DP)+4.5E+1_DP)+1.E+1_DP)+1.E+0_DP)

        COEFFS%C2(1) = (y*((-2.E+1_DP*y)-2.E+1_DP))/&
            &(y*(y*(1.5E+1_DP*y+1.5E+1_DP)+6.E+0_DP)+1.E+0_DP)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_REC_COEFFS_N_X(Nm,x,COEFFS)
        INTEGER,INTENT(IN)::Nm
        COMPLEX(DP),INTENT(IN)::x
        TYPE(RECCURENT_COEFFICIENTS_ABS),INTENT(INOUT)::COEFFS
        INTEGER::I
        ASSOCIATE(Chi=>COEFFS%Chi,ChiDelta=>COEFFS%ChiDelta)
            DO I=2,Nm-1
                COEFFS%A1(I) = ((1.E+0_DP-2.E+0_DP*I)*Chi(I+2)*x**2)/&
                    &(((2.E+0_DP*I+3.E+0_DP)*Chi(I)-&
                    &4.E+0_DP*I-2.E+0_DP)*x**2+I*(I*((-8.E+0_DP*I)-&
                    &1.2E+1_DP)+2.E+0_DP)+3.E+0_DP)

                COEFFS%A2(I) = (((1.6E+1_DP*I**2-4.E+0_DP)*&
                    &Chi(I+2)+(I*(1.6E+1_DP*I+6.4E+1_DP)+6.E+1_DP)*Chi(I)+1.E+0_DP*I*&
                    &((-3.2E+1_DP*I)-9.6E+1_DP)-4.E+1_DP)*x)/&
                    &(((I*(I*(8.E+0_DP*I+3.6E+1_DP)+4.6E+1_DP)+1.5E+1_DP)*Chi(I)+&
                    &I*(I*((-1.6E+1_DP*I)-5.6E+1_DP)-4.4E+1_DP)-1.E+1_DP)*x**2+&
                    &I*(I*(I*(I*((-3.2E+1_DP*I)-1.44E+2_DP)-1.76E+2_DP)-2.4E+1_DP)+&
                    &4.6E+1_DP)+1.5E+1_DP)

                COEFFS%B1(I) =((2.E+0_DP*I+1.E+0_DP)*ChiDelta(I+1)*x**2)/&
                    &(((2.E+0_DP*I+1.E+0_DP)*ChiDelta(I+1)+I*(I*(8.E+0_DP*I+2.E+1_DP)+&
                    &1.4E+1_DP)+3.E+0_DP)*x**2+ChiDelta(I+1)*((2.E+0_DP*I+5.E+0_DP)*&
                    &ChiDelta(I+1)+I*(I*(1.6E+1_DP*I+7.2E+1_DP)+9.2E+1_DP)+3.E+1_DP&
                    &)+I*(I*(I*(I*(3.2E+1_DP*I+2.08E+2_DP)+4.96E+2_DP)+5.36E+2_DP)+&
                    &2.58E+2_DP)+4.5E+1_DP)

                COEFFS%B2(I) =(((-8.E+0_DP*I)-2.E+1_DP)*ChiDelta(I+1))/&
                    &(x*((2.E+0_DP*I+1.E+0_DP)*x**2+(2.E+0_DP*I+5.E+0_DP)*&
                    &ChiDelta(I+1)+I*(I*(8.E+0_DP*I+3.6E+1_DP)+4.6E+1_DP)+1.5E+1_DP))

                COEFFS%C2(I) =((I*(1.6E+1_DP*I+1.6E+1_DP)-1.2E+1_DP)*x)/&
                    &(((2.E+0_DP*I+3.E+0_DP)*Chi(I)-4.E+0_DP*I-2.E+0_DP)*x**2+&
                    &I*(I*((-8.E+0_DP*I)-1.2E+1_DP)+2.E+0_DP)+3.E+0_DP)
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE
    SUBROUTINE CALCULATE_REC_COEFFS_N_Y(Nm,y,COEFFS)
        INTEGER,INTENT(IN)::Nm
        COMPLEX(DP),INTENT(IN)::y
        TYPE(RECCURENT_COEFFICIENTS_ABS),INTENT(INOUT)::COEFFS
        INTEGER::I
        ASSOCIATE(Chi=>COEFFS%Chi,ChiDelta=>COEFFS%ChiDelta)
            DO I=2,Nm-1
                COEFFS%A1(I) = ((2.E+0_DP*I-1.E+0_DP)*Chi(I+2))/&
                    &((I*(I*(8.E+0_DP*I+1.2E+1_DP)-2.E+0_DP)-3.E+0_DP)*y**2+&
                    &((-2.E+0_DP*I)-3.E+0_DP)*Chi(I)+4.E+0_DP*I+2.E+0_DP)

                COEFFS%A2(I) = (((4.E+0_DP-1.6E+1_DP*I**2)*Chi(I+2)+&
                    &(I*((-1.6E+1_DP*I)-6.4E+1_DP)-6.E+1_DP)*Chi(I)+&
                    &1.E+0_DP*I*(3.2E+1_DP*I+9.6E+1_DP)+4.E+1_DP)*y)/&
                    &((I*(I*(I*(1.E+0_DP*I*(3.2E+1_DP*I+1.44E+2_DP)+1.76E+2_DP)+&
                    &2.4E+1_DP)-4.6E+1_DP)-1.5E+1_DP)*y**2+&
                    &(I*(I*((-8.E+0_DP*I)-3.6E+1_DP)-4.6E+1_DP)-1.5E+1_DP)*Chi(I)+&
                    &I*(I*(1.6E+1_DP*I+5.6E+1_DP)+4.4E+1_DP)+1.E+1_DP)

                COEFFS%B1(I) = ((2.E+0_DP*I+1.E+0_DP)*ChiDelta(I+1))/&
                    &((ChiDelta(I+1)*((2.E+0_DP*I+5.E+0_DP)*ChiDelta(I+1)+&
                    &I*(I*(1.6E+1_DP*I+7.2E+1_DP)+9.2E+1_DP)+3.E+1_DP)+&
                    &I*(I*(I*(I*(3.2E+1_DP*I+2.08E+2_DP)+4.96E+2_DP)+5.36E+2_DP)+&
                    &2.58E+2_DP)+4.5E+1_DP)*y**2+&
                    &(2.E+0_DP*I+1.E+0_DP)*ChiDelta(I+1)+&
                    &I*(I*(8.E+0_DP*I+2.E+1_DP)+1.4E+1_DP)+3.E+0_DP)

                COEFFS%B2(I) = (((-8.E+0_DP*I)-2.E+1_DP)*ChiDelta(I+1)*y**3)/&
                    &(((2.E+0_DP*I+5.E+0_DP)*ChiDelta(I+1)+I*(I*(8.E+0_DP*I+3.6E+1_DP)+&
                    &4.6E+1_DP)+1.5E+1_DP)*y**2+2.E+0_DP*I+1.E+0_DP)

                COEFFS%C2(I) =((I*((-1.6E+1_DP*I)-1.6E+1_DP)+1.2E+1_DP)*y)/&
                    &((I*(I*(8.E+0_DP*I+1.2E+1_DP)-2.E+0_DP)-3.E+0_DP)*y**2+&
                    &((-2.E+0_DP*I)-3.E+0_DP)*Chi(I)+4.E+0_DP*I+2.E+0_DP)
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE
ENDMODULE
