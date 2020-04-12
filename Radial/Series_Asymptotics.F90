MODULE SERIES_ASYMPTOTICS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE HORNER_SCHEME_MODULE
    USE RADIAL_DATA_TYPES_MODULE

    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE

    IMPLICIT NONE

    PRIVATE
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_P1=-1 ! n^(+1)
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_0=0   ! n^0
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_1=1   ! n^(-1)
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_2=2   ! n^(-2)
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_3=3   ! n^(-3)
    
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_MIN=ASYMP_TYPE_P1  
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_MAX=ASYMP_TYPE_3  

    INTEGER, PARAMETER, PUBLIC :: ASYMP_NO_ASYMP=ASYMP_TYPE_MAX+1


    INTEGER, PARAMETER :: ASYMP_MATCH_N_TERM=3

    INTEGER, PARAMETER, PUBLIC :: IE_LP_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: IE_LT_ASYMP=ASYMP_TYPE_3
    INTEGER, PARAMETER, PUBLIC :: IE_LR_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: IE_RR_ASYMP=ASYMP_TYPE_0
#ifdef ff

    INTEGER, PARAMETER, PUBLIC :: RC_E_LP_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: RC_E_LT_ASYMP=ASYMP_TYPE_3
    INTEGER, PARAMETER, PUBLIC :: RC_E_LR_ASYMP=ASYMP_TYPE_3
    INTEGER, PARAMETER, PUBLIC :: RC_E_RL_ASYMP=ASYMP_TYPE_2
    INTEGER, PARAMETER, PUBLIC :: RC_E_RR_ASYMP=ASYMP_TYPE_3

    INTEGER, PARAMETER, PUBLIC :: RC_H_LP_ASYMP=ASYMP_TYPE_0
    INTEGER, PARAMETER, PUBLIC :: RC_H_LT_ASYMP=ASYMP_TYPE_0
    INTEGER, PARAMETER, PUBLIC :: RC_H_LR_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: RC_H_RL_ASYMP=ASYMP_TYPE_1
#endif
    LOGICAL, PARAMETER :: FIX_ONLY_FIRST=.FALSE.
    LOGICAL, PARAMETER :: FIX_ALL=.TRUE.


    INTEGER, PARAMETER, PUBLIC :: MAX_ORDER_S=3


    TYPE :: ASYMP_CORRECTORS_TYPE
        INTEGER :: ASYMP_TYPE=ASYMP_NO_ASYMP
        COMPLEX(DP) :: A=C_ZERO 
        COMPLEX(DP) :: A0=C_ZERO
        COMPLEX(DP) :: CORR(0 : MAX_ORDER_S, ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)=C_ZERO
        COMPLEX(DP) :: CORR_SMALL(0 : MAX_ORDER_S, ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)=C_ZERO
        COMPLEX(DP), ALLOCATABLE :: TERMS_HEAD(:,:)!TERMS_HEAD(:,ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        COMPLEX(DP), ALLOCATABLE :: TERMS(:,:)!TERMS_HEAD(:,ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        REAL(DP), ALLOCATABLE:: alpha(:)
        REAL(DP) :: s =-R_ONE
        INTEGER  :: K_max=-1
    ENDTYPE


    PUBLIC :: ASYMP_CORRECTORS_TYPE, REMOVE_ASYMPTOTICS_FROM_SERIES
    PUBLIC :: ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH
    PUBLIC :: ASYMPTOTTICS_FX2


    PUBLIC :: CALCULATE_ALL_ASYMPS
    PUBLIC :: CALCULATE_ALL_ASYMPS_DIFFS1
    PUBLIC :: CALCULATE_ALL_ASYMPS_DIFFS2
CONTAINS

    SUBROUTINE REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR,  N_loc , SC_SERIES)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(INOUT) :: A_CORR
        INTEGER, INTENT(IN) :: N_loc(2)
        COMPLEX(DP), INTENT(INOUT) :: SC_SERIES(N_loc(1): N_loc(2))
        INTEGER:: I
        IF (A_CORR%K_max>= N_loc(1) ) THEN
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_ALL(A_CORR, N_loc, FIX_ONLY_FIRST , SC_SERIES)
        ENDIF
        CALL REMOVE_ASYMPTOTICS_FROM_SERIES_ALL(A_CORR,  N_loc , FIX_ALL  ,SC_SERIES)
        A_CORR%CORR=A_CORR%CORR+A_CORR%CORR_SMALL

       
        A_CORR%TERMS(:,I)=A_CORR%CORR(:,I)
        A_CORR%TERMS=A_CORR%TERMS+A_CORR%TERMS_HEAD

    ENDSUBROUTINE

    SUBROUTINE REMOVE_ASYMPTOTICS_FROM_SERIES_ALL(A_CORR,  N_loc, FIX_TYPE , SC_SERIES)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        INTEGER, INTENT(IN) :: N_loc(2)
        LOGICAL, INTENT(IN) :: FIX_TYPE
        COMPLEX(DP), INTENT(INOUT) :: SC_SERIES(N_loc(1):N_loc(2) )
        INTEGER :: A_type 

        DO A_type=A_CORR%ASYMP_TYPE, ASYMP_TYPE_MAX
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_SINGLE_TYPE(A_CORR, A_type,    N_loc, FIX_TYPE , SC_SERIES)
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE REMOVE_ASYMPTOTICS_FROM_SERIES_SINGLE_TYPE(A_CORR, A_type ,  N_loc, FIX_TYPE , SC_SERIES)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        INTEGER, INTENT(IN) ::A_type, N_loc(2)
        LOGICAL, INTENT(IN) :: FIX_TYPE
        COMPLEX(DP), INTENT(INOUT) :: SC_SERIES(N_loc(1): N_loc(2))
        REAL(DP) :: s1, sn
        INTEGER :: I, K, I1
        COMPLEX(DP) :: A
        COMPLEX(DP) :: C(0:MAX_ORDER_S, ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        IF (FIX_TYPE .EQV. FIX_ONLY_FIRST) THEN 
            K=MIN(N_loc(2), A_CORR%K_max)
            C=A_CORR%CORR_SMALL
        ELSE
            K=N_loc(2)
            C=A_CORR%CORR
        ENDIF

        ASSOCIATE( s=>A_CORR%s)
            SELECT CASE (A_type)
            CASE (ASYMP_NO_ASYMP)
                RETURN
            CASE(ASYMP_TYPE_0:ASYMP_TYPE_MAX)
                s1=R_ONE-s
                sn=s1**N_loc(1)
                DO I=N_loc(1),K
                    A=(C_TWO+C_ONE/I)
                    DO I1=1, A_type
                        A=A/(I+I1)
                    ENDDO
                    SC_SERIES(I)=SC_SERIES(I)-A*FIXED_HORNER(sn, C(:, A_type))
                    sn=MULT_OR_ZERO(sn, s1)
                ENDDO

            CASE(ASYMP_TYPE_P1)
                s1=R_ONE-s
                sn=s1**N_loc(1)
                DO I=N_loc(1), K
                    SC_SERIES(I)=SC_SERIES(I)-(C_TWO*I+C_ONE)*&
                        FIXED_HORNER(sn, C(:, A_type))
                    sn=MULT_OR_ZERO(sn, s1)
                ENDDO
            CASE DEFAULT
                PRINT*, A_type
                CALL LOGGER_ERROR("WRONG TYPE FOR ASYMPTOTICS")
                CALL FINALIZE_GEMMIE()
                STOP 6 
            ENDSELECT
        ENDASSOCIATE
    ENDSUBROUTINE

    FUNCTION FIXED_HORNER(sn, C) RESULT(RES)
        REAL(DP), INTENT(IN) :: sn
        COMPLEX(DP), INTENT(IN) :: C(0:)
        COMPLEX(DP) :: RES
        INTEGER :: I, N
        N=SIZE(C)-1
        RES=C(N)
        DO I=N-1, 0, -1
            RES=MULT_OR_ZERO(sn, RES)+C(I)
        ENDDO
    ENDFUNCTION


    FUNCTION ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH(bkg, Layer) RESULT(A_CORR)
        USE RADIAL_DOUBLE_INT_INCLUDES
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(IE_LP:IE_RR)
        COMPLEX(DP) :: TMP_LR, TMP_RR(0:1), sigma3(3)
        COMPLEX(DP) :: a, b
        COMPLEX(DP) :: v_end(0:2), q(3)
        REAL(DP) :: r3, r5, s2, s3
        REAL(DP) :: V(1,ASYMP_TYPE_MIN:ASYMP_TYPE_MAX,0:3,0:2)
        INTEGER :: I, J, Ic
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                s=>Layer%Spherical_Layer%s,&
                sn=>Layer%sn,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                r=>Layer%Spherical_Layer%r2&
            )

            r3=r**3
            r5=r**5
            sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma
            A_CORR(:)%K_max=MAX(MIN_N_THRESHOLD, INT(ABS(z/SMALL_KRN_THRESHOLD)))

            s2=-(s - R_TWO)*s
            s3=s*(s**2-3.0_DP*s+3.0_DP)

            CALL ZERIFY_CORRS(A_CORR, ASYMP_MATCH_N_TERM)
            DO I=IE_LP,  IE_RR
                A_CORR(I)%alpha=[R_ZERO,s,s2,s3]
            ENDDO
            INCLUDE "include/Radial/Double/SINGULARITIES_ASYMP_COEFFICIENTS.F90"

            A_CORR(IE_LP)%CORR_SMALL=  -A_CORR(IE_LP)%CORR_SMALL/PI4/sigma

            A_CORR(IE_LT)%CORR_SMALL=  -A_CORR(IE_LT)%CORR_SMALL/PI4*iwm
            A_CORR(IE_LR)%CORR_SMALL=   A_CORR(IE_LR)%CORR_SMALL/PI4/sigma
            A_CORR(IE_RR)%CORR_SMALL=  -A_CORR(IE_RR)%CORR_SMALL/PI4/sigma


            A_CORR(IE_LP)%A=A_CORR(IE_LP)%CORR_SMALL(0, ASYMP_TYPE_1)

            A_CORR(IE_RR)%A0=-(INTEGRATION_FOR_SMALL_SN_G_IE_RR_HERMIT(Layer, 0))/&
                &Layer%Spherical_Layer%c_sigma/PI4    
            A_CORR(IE_RR)%A=C_ZERO

            CALL GET_POLOIDAL_AB(sigma3, a ,b)
            INCLUDE "include/Radial/Double/ASYMP_DOUBLE_INT_MATCH_SMOOTH_INC.F90"

            A_CORR(IE_LP)%CORR=  -A_CORR(IE_LP)%CORR/PI4/sigma
            A_CORR(IE_LT)%CORR=  -A_CORR(IE_LT)%CORR/PI4*iwm
            A_CORR(IE_LR)%CORR=   A_CORR(IE_LR)%CORR/PI4/sigma
            A_CORR(IE_RR)%CORR=  -A_CORR(IE_RR)%CORR/PI4/sigma

            A_CORR(IE_RR)%CORR(:, ASYMP_TYPE_3:)=C_ZERO



            V(:,:,0,0)=CALCULATE_ALL_ASYMPS([R_TWO],R_ZERO)
            V(:,:,0,1)=CALCULATE_ALL_ASYMPS_DIFFS1([R_TWO],R_ZERO)
            V(:,:,0,2)=CALCULATE_ALL_ASYMPS_DIFFS2([R_TWO],R_ZERO)

            V(:,:,1,0)=CALCULATE_ALL_ASYMPS([R_TWO], s)
            V(:,:,1,1)=CALCULATE_ALL_ASYMPS_DIFFS1([R_TWO], s)
            V(:,:,1,2)=CALCULATE_ALL_ASYMPS_DIFFS2([R_TWO], s)

            V(:,:,2,0)=CALCULATE_ALL_ASYMPS([R_TWO], s2)
            V(:,:,2,1)=CALCULATE_ALL_ASYMPS_DIFFS1([R_TWO], s2)
            V(:,:,2,2)=CALCULATE_ALL_ASYMPS_DIFFS2([R_TWO], s2)

            V(:,:,3,0)=CALCULATE_ALL_ASYMPS([R_TWO], s3)
            V(:,:,3,1)=CALCULATE_ALL_ASYMPS_DIFFS1([R_TWO], s3)
            V(:,:,3,2)=CALCULATE_ALL_ASYMPS_DIFFS2([R_TWO], s3)


            DO Ic=IE_RR, IE_RR
                v_end=C_ZERO
                IF (Ic==IE_RR) v_end(0)=A_CORR(IE_RR)%A0
                DO I=ASYMP_TYPE_0, ASYMP_TYPE_3
                    DO J=0,3
                        v_end=v_end+A_CORR(Ic)%CORR_SMALL(J, I)*V(1,I,J,:)
                        v_end=v_end+A_CORR(Ic)%CORR(J, I)*V(1,I,J,:)
                    ENDDO
                ENDDO

                q=GET_ASYMP_CORRECTORS(V,v_end)
                A_CORR(Ic)%CORR(0:1, ASYMP_TYPE_3)=A_CORR(Ic)%CORR(0:1, ASYMP_TYPE_3)-q(1:2)

            ENDDO
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION GET_ASYMP_CORRECTORS(V,s_end) RESULT(RES)
        REAL(DP), INTENT(IN) :: V(1,ASYMP_TYPE_MIN:ASYMP_TYPE_MAX,0:3,0:2)
        COMPLEX(DP), INTENT(IN) :: s_end(0:)
        COMPLEX(DP) :: RES(0:SIZE(s_end)-1)
        ASSOCIATE( a00=>V(1,ASYMP_TYPE_3, 0, 0), a01=>V(1,ASYMP_TYPE_3, 1, 0), &
                   a10=>V(1,ASYMP_TYPE_3, 0, 1), a11=>V(1,ASYMP_TYPE_3, 1, 1), &
                   a20=>V(1,ASYMP_TYPE_3, 0, 2), a21=>V(1,ASYMP_TYPE_3, 1, 2), &
                   b0=>s_end(0), b1=>s_end(1), b2=>s_end(2)&
                )

            RES(0)= -(a01*b1-a11*b0)/(a00*a11-a01*a10)
            RES(1) = (a00*b1-a10*b0)/(a00*a11-a01*a10)
            RES(2:)=C_ZERO
        ENDASSOCIATE
    ENDFUNCTION
    
    FUNCTION GET_ASYMP_CORRECTORS2(V,s_end) RESULT(RES)
        REAL(DP), INTENT(IN) :: V(1,ASYMP_TYPE_MIN:ASYMP_TYPE_MAX,0:3,0:2)
        COMPLEX(DP), INTENT(IN) :: s_end(0:2)
        COMPLEX(DP) :: RES(0:2)
        ASSOCIATE( a00=>V(1,ASYMP_TYPE_3, 0, 0), a01=>V(1,ASYMP_TYPE_3, 1, 0), a02=>V(1,ASYMP_TYPE_2, 1, 0), &
                   a10=>V(1,ASYMP_TYPE_3, 0, 1), a11=>V(1,ASYMP_TYPE_3, 1, 1), a12=>V(1,ASYMP_TYPE_2, 1, 1), &
                   a20=>V(1,ASYMP_TYPE_3, 0, 2), a21=>V(1,ASYMP_TYPE_3, 1, 2), a22=>V(1,ASYMP_TYPE_2, 1, 2), &
                b0=>s_end(0), b1=>s_end(1), b2=>s_end(2)&
                )
            RES(0) = (a01*a12*b2-a02*a11*b2-a01*a22*b1+a02*a21*b1+a11*a22*b0-a1&
                &2*a21*b0)/(a00*a11*a22-a01*a10*a22-a00*a12*a21+a02*a10*a21+a01*a1&
                &2*a20-a02*a11*a20)
            RES(1) = -(a00*a12*b2-a02*a10*b2-a00*a22*b1+a02*a20*b1+a10*a22*b0-a&
                &12*a20*b0)/(a00*a11*a22-a01*a10*a22-a00*a12*a21+a02*a10*a21+a01*a&
                &12*a20-a02*a11*a20)
            RES(2) = (a00*a11*b2-a01*a10*b2-a00*a21*b1+a01*a20*b1+a10*a21*b0-a1&
                &1*a20*b0)/(a00*a11*a22-a01*a10*a22-a00*a12*a21+a02*a10*a21+a01*a1&
                &2*a20-a02*a11*a20)
        ENDASSOCIATE
    ENDFUNCTION

    SUBROUTINE ZERIFY_CORRS(A_CORR, N)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(INOUT):: A_CORR(:)
        INTEGER, OPTIONAL, INTENT(IN) :: N

        INTEGER:: I
        DO I=1, SIZE(A_CORR)
            A_CORR(I)%ASYMP_TYPE=ASYMP_NO_ASYMP
            A_CORR(I)%A=C_ZERO
            A_CORR(I)%A0=C_ZERO
            A_CORR(I)%CORR=C_ZERO
            A_CORR(I)%CORR_SMALL=C_ZERO
            A_CORR(I)%s=-R_ONE
            IF (PRESENT(N)) THEN

                ALLOCATE(A_CORR(I)%TERMS_HEAD(0:N, ASYMP_TYPE_MIN:ASYMP_TYPE_MAX))
                ALLOCATE(A_CORR(I)%TERMS(0:N, ASYMP_TYPE_MIN:ASYMP_TYPE_MAX))
                ALLOCATE(A_CORR(I)%alpha(0:N))

                A_CORR(I)%alpha=R_ZERO
                A_CORR(I)%TERMS=C_ZERO
                A_CORR(I)%TERMS_HEAD=C_ZERO

            ENDIF
        ENDDO

    ENDSUBROUTINE

    FUNCTION ASYMPTOTTICS_FX2(bkg, Layer) RESULT(A_CORR)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: a, b
        COMPLEX(DP) :: Kt, Kp, sigma3(3)
        INTEGER :: I
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                s=>Layer%Spherical_Layer%s,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                r=>Layer%Spherical_Layer%r2&
                )

            sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma
            CALL GET_POLOIDAL_AB(sigma3, a ,b)

            
            CALL ZERIFY_CORRS(A_CORR)

            INCLUDE "include/Radial/Single/ASYMP_F_X2_INC.F90"
            Kt=iwm
            Kp=C_ONE/sigma

            A_CORR(RC_E_LP)%CORR=-A_CORR(RC_E_LP)%CORR*Kp/PI4
            A_CORR(RC_E_LT)%CORR=A_CORR(RC_E_LT)%CORR*Kt/PI4
            A_CORR(RC_E_LR)%CORR=-A_CORR(RC_E_LR)%CORR*Kp/PI4
            A_CORR(RC_E_RL)%CORR=-A_CORR(RC_E_RL)%CORR*Kp/PI4
            A_CORR(RC_E_RR)%CORR=-A_CORR(RC_E_RR)%CORR*Kp/PI4


            A_CORR(RC_H_LP)%CORR=-A_CORR(RC_H_LP)%CORR*Kp/PI4
            A_CORR(RC_H_LT)%CORR=A_CORR(RC_H_LT)%CORR*Kt/PI4
            A_CORR(RC_H_LR)%CORR=-A_CORR(RC_H_LR)%CORR*Kp/PI4
            A_CORR(RC_H_RL)%CORR=-A_CORR(RC_H_RL)%CORR/PI4

            A_CORR(RC_E_LP)%A=-A_CORR(RC_E_LP)%A*Kp/PI4
            A_CORR(RC_E_LR)%A=-A_CORR(RC_E_LR)%A*Kp/PI4
            A_CORR(RC_E_RL)%A=-A_CORR(RC_E_RL)%A*Kp/PI4
            A_CORR(RC_E_RR)%A=-A_CORR(RC_E_RR)%A*Kp/PI4


            A_CORR(RC_H_LR)%A=-A_CORR(RC_H_LR)%A*Kp/PI4
            A_CORR(RC_H_RL)%A=A_CORR(RC_H_RL)%A/PI4

        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION G_IE_LP_ASYMPTOTIC(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES
        RES=-s*(s**2-C_THREE*s+C_THREE)*r**3/C_THREE/sigma/PI4
    ENDFUNCTION

    FUNCTION G_IE_RR_SINGULAR_ASYMPTOTIC(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES
        RES=(((s-C_TWO)*(s**2-s+C_ONE)*r**3))/sigma/PI4
    ENDFUNCTION

    FUNCTION G_IE_RR_SINGULAR_ASYMPTOTIC_TYPE_1(r,z, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::z, sigma
        COMPLEX(DP)::RES(2)


        RES(1)=(s*((6.0_DP-2.0_DP*s)*s-6.0_DP))/3.0_DP+&
            z**2*(s*(s*(s*((5.0_DP-s)*s-10.0_DP)+10.0_DP)-5.0_DP))/5.0_DP

        RES(2)=((s-C_TWO)*(s-C_ONE)**2*s)/4.0_DP*z**2

        RES=-RES*r**3/sigma/PI4
    ENDFUNCTION



    FUNCTION G_IE_RR_SINGULAR_ASYMPTOTIC_MULT_TYPE_0(r, s,  sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES(0:1)
        RES(0)=G_IE_RR_SINGULAR_ASYMPTOTIC(r, s, sigma)
        RES(1)=(R_TWO*(s-R_ONE)**2)/((s-R_TWO)*(s**2-s+R_ONE))
        RES(1)=RES(0)*RES(1)
    ENDFUNCTION

    SUBROUTINE GET_POLOIDAL_AB(sigma, a, b)
        COMPLEX(DP), INTENT(IN) :: sigma(3)
        COMPLEX(DP), INTENT(OUT) :: a, b
        a=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
        b=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
    ENDSUBROUTINE



    FUNCTION G_IE_RR_SMOOTH_ASYMPTOTIC_PARAMS(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:3)
        COMPLEX(DP)::a, b, s1 
        s1=(C_ONE-s)
        RES=C_ZERO
        CALL GET_POLOIDAL_AB(sigma, a ,b)
        IF (ABS(a) > TINY(s) .OR. ABS(b) >TINY(s)) THEN
            RES(0) = ((b*s1**3+a)*r**3)/sigma(2)/PI4
            RES(1) = (C_TWO*(a*b-b-a)*s1**2)/(b*s1**3+a)
            RES(2) = -(s1*(C_TWO*a*b*s1**3-a*s1**3+C_TWO*a*b-b))/(b*s1**3+a)
            RES(3) = (C_TWO*a*b*s1**3)/(b*s1**3+a)
        ENDIF
    ENDFUNCTION

    FUNCTION G_IE_RR_SMOOTH_ASYMPTOTIC_COEFFS_BY_SN(r,s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:3)
        RES=G_IE_RR_SMOOTH_ASYMPTOTIC_PARAMS(r, s, sigma)

        RES(1:)=RES(0)*RES(1:)
    ENDFUNCTION

    FUNCTION G_IE_RR_SMOOTH_ASYMPTOTICS_POW_1(r, s, z, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::z, sigma(3)
        COMPLEX(DP)::RES(4)

        COMPLEX(DP) :: a, b
        REAL(DP) :: s1
        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES=C_ZERO
        IF (ABS(a) > TINY(s) .OR. ABS(b) >TINY(s)) THEN
            s1=R_ONE-s
            RES(1) = 2.5E-1_DP*(1.E+0_DP*b*((-1.E+0_DP*b)-7.E+0_DP)&
                &*r**3*s1**3+1.E+0_DP*a*(a+7.E+0_DP)*r**3)
            RES(2) = 2.5E-1_DP*(1.E+0_DP*s1**2*(1.E&
                &+0_DP*(1.E+0_DP*(a-1.E+0_DP)*b-1.E+0_DP*a)*r**3*s1**2+1.E+0_DP&
                &*(1.E+0_DP*(1.E+0_DP-1.E+0_DP*a)*b+a)*r**3)*z**2+1.E+0_DP*(1.E+0_DP&
                &*b*(1.E+0_DP*(2.E+0_DP-2.E+0_DP*a)*b+2.E+0_DP*a&
                &**2+1.3999999999999999E+1_DP)+1.E+0_DP*a*((-2.E+0_DP*a)-1.3999999999999999E+1_DP))&
                &*r**3*s1**2)
            RES(3) = 2.5E-1_DP*(1.E+0_DP*s1*(1.E+0_DP*s1**2&
                &*(1.E+0_DP*s1*(1.E+0_DP*(a-2.E+0_DP*a*b)*r**3*s1**2+1.E+0_DP&
                &*(2.E+0_DP*a*b-1.E+0_DP*a)*r**3)+1.E+0_DP*(1.E+0_DP-2.E+0_DP*a)*b*r&
                &**3)+1.E+0_DP*(2.E+0_DP*a-1.E+0_DP)*b*r**3)*z**2+1.E&
                &+0_DP*s1*(1.E+0_DP*(1.E+0_DP*b*(2.E+0_DP*a*b-2.E+0_DP*a**2)+1.E+0_DP&
                &*a*(a+7.E+0_DP))*r**3*s1**3+1.E+0_DP*b*(1.E+0_DP&
                &*(2.E+0_DP*a-1.E+0_DP)*b-2.E+0_DP*a**2-7.E+0_DP)*r**3))
            RES(4) = 2.5E-1_DP*(1.E+0_DP*s1**3*(3.E+0_DP*a*b*r*&
                &*3*s1**2-3.E+0_DP*a*b*r**3)*z**2+1.E+0_DP*b*(2.E+0_DP*a**2-2.E+0_DP*a*b)*r**3*s1**3)
        ENDIF
        RES=-RES/sigma(2)/PI4
    ENDFUNCTION

    FUNCTION G_IE_RR_SMOOTH_ASYMPTOTICS_POW_0(r, s,  sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(4)

        COMPLEX(DP) :: a, b
        REAL(DP) :: s1
        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES=C_ZERO
        IF (ABS(a) > TINY(s) .OR. ABS(b) >TINY(s)) THEN
            s1=R_ONE-s
            RES(1) = -r**3*(b*s1**3+a)
            RES(2) = -2.0_DP*(a*b-b-a)*r**3*s1**2
            RES(3) = r**3*s1*(2.0_DP*a*b*s1**3-a*s1**3+2.0_DP*a*b-b)
            RES(4) = -2.0_DP*a*b*r**3*s1**3
        ENDIF
        RES=-RES/sigma(2)/PI4
    ENDFUNCTION


    FUNCTION G_IE_LR_SMOOTH_ASYMPTOTIC_PARAMS(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:2)
        COMPLEX(DP)::a, b, s1 
        s1=(C_ONE-s)
        CALL GET_POLOIDAL_AB(sigma, a ,b)

        IF (ABS(a) > TINY(s) .OR. ABS(b) >TINY(s)) THEN
            RES(0) = ((b*s1**3-a)*r**3)/4.0_DP/sigma(2)/PI4
            RES(1) = -(R_TWO*(b-a)*s1**2)/(b*s1**3-a)
            RES(2) = -(s1*(a*s1**3-b))/(b*s1**3-a)
        ENDIF
    ENDFUNCTION


    FUNCTION G_IE_LR_SMOOTH_ASYMPTOTIC_COEFFS_BY_SN(r,s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:2)
        RES=G_IE_LR_SMOOTH_ASYMPTOTIC_PARAMS(r, s, sigma)
        RES(0)=RES(0)*R_TWO
        RES(1:)=RES(0)*RES(1:)
    ENDFUNCTION

    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_T(r,s) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP)::RES(0:1) 


        RES(0) = -5.E-1_DP*r**2
        RES(1) = 5.E-1_DP*(1.E+0_DP*s*(1.E+0_DP*r*&
            &*2*s-2.E+0_DP*r**2)+r**2)

    ENDFUNCTION


    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_1_P(r,s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) 

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES=C_ZERO
        RES(0) = 5.E-1_DP*((-1.E+0_DP*a)-1.E+0_DP)*r**3
        RES(1) = 5.E-1_DP*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*(1.E+0_DP*(a+1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*r*&
            &*3*s+1.E+0_DP*(1.E+0_DP*((-3.E+0_DP*a)-3.E+0_DP)*b+3.E+0_DP*a&
            &+3.E+0_DP)*r**3)+1.E+0_DP*(1.E+0_DP*(3.E+0_DP*a&
            &+3.E+0_DP)*b-3.E+0_DP*a-3.E+0_DP)*r**3)+1.E+0_DP*(1.E+0_DP*((-1.E+0_DP&
            &*a)-1.E+0_DP)*b+a+1.E+0_DP)*r**3)
        RES(2) = 5.E-1_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E&
            &+0_DP)*b*r**3*s+1.E+0_DP*(a+1.E+0_DP)*b*r**3)

    ENDFUNCTION

    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_T_1(r, s) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP)::RES(0:1) ! for two modes

        RES(0) = -5.E-1_DP*r**2
        RES(1) = 5.E-1_DP*(1.E+0_DP*s*(1.E+0_DP*r*&
            &*2*s-2.E+0_DP*r**2)+r**2)
    ENDFUNCTION


    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_0(r,s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) ! for two modes

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES=C_ZERO
        RES(0) = 5.E-1_DP*((-1.E+0_DP*a)-1.E+0_DP)*r**2
        RES(1) = 5.E-1_DP*(1.E+0_DP*s&
            &*(1.E+0_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b+a+1.E+0_DP)*r**2*s&
            &+1.E+0_DP*(1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)*b-2.E+0_DP*a-2.E+0_DP)*r&
            &**2)+1.E+0_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b+a+1.E+0_DP)*r**2)
        RES(2) = 5.E-1_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E&
            &+0_DP)*b*r**2*s+1.E+0_DP*(a+1.E+0_DP)*b*r**2)

    ENDFUNCTION
    !  3 
    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_1(r,s, z, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN) :: z 
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) ! for two modes

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES(0) = 2.5E-1_DP*(1.E+0_DP*a*(a+6.E+0_DP)+5.E+0_DP)*r**2
        RES(1) = 1.25E-1_DP*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*s*(1.E+0_DP*(1.E+0_DP*(a+1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)&
            &*r**2*s*z**2+1.E+0_DP*(1.E+0_DP*((-4.E+0_DP*a)-4.E&
            &+0_DP)*b+4.E+0_DP*a+4.E+0_DP)*r**2*z**2)+1.E+0_DP*(1.E&
            &+0_DP*(5.E+0_DP*a+5.E+0_DP)*b-5.E+0_DP*a-5.E+0_DP)*r**2*z**2+1.E&
            &+0_DP*(1.E+0_DP*b*(1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)*b+1.E&
            &+0_DP*a*(2.E+0_DP*a-2.E+0_DP)-4.E+0_DP)+1.E+0_DP&
            &*a*((-2.E+0_DP*a)-1.2E+1_DP)-1.E+1_DP)*r**2)+1.E+0_DP*(1.E+0_DP*((-2.E&
            &+0_DP*a)-2.E+0_DP)*b+2.E+0_DP*a+2.E+0_DP)*r**2*z**2+1.E+0_DP&
            &*(1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a+4.E+0_DP)*b+1.E+0_DP*a&
            &*(4.E+0_DP-4.E+0_DP*a)+8.E+0_DP)+1.E+0_DP*a*(4.E+0_DP*a+2.4E+1_DP)+2.E&
            &+1_DP)*r**2)+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*((-2.E&
            &+0_DP*a)-2.E+0_DP)*b+1.E+0_DP*a*(2.E+0_DP*a-2.E+0_DP)-4.E+0_DP)&
            &+1.E+0_DP*a*((-2.E+0_DP*a)-1.2E+1_DP)-1.E+1_DP)*r**2)
        RES(2) = 2.5E-1_DP*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*(a+1.E+0_DP)*b*r**2*s*z**2+1.E+0_DP*((-3.E+0_DP*a)-3.E&
            &+0_DP)*b*r**2*z**2)+1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)*b*r**2*z&
            &**2+1.E+0_DP*b*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)&
            &*b+1.E+0_DP*a*(a-1.E+0_DP)-2.E+0_DP)*r**2)+1.E+0_DP*b*(1.E+0_DP*(a&
            &+1.E+0_DP)*b+1.E+0_DP*a*(1.E+0_DP-1.E+0_DP*a)+2.E+0_DP)*r**2)
    ENDFUNCTION

    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_2(r, s, z, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN) :: z 
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) ! for two modes

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES(0) = 3.125E-2_DP*(1.E+0_DP*z**2*(1.E&
            &+0_DP*(a+1.E+0_DP)*r**2*z**2+1.E+0_DP*(1.E+0_DP&
            &*a*((-4.E+0_DP*a)-2.E+1_DP)-1.6E+1_DP)*r**2)+1.E+0_DP*(1.E+0_DP*a&
            &*(1.E+0_DP&
            &*a*((-4.E+0_DP*a)-2.7999999999999997E+1_DP)-1.0800000000000001E+2_DP)-8.400000000000001E+1_DP)*r**2)
        RES(1) = 3.125E-2_DP*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*z**2*(1.E+0_DP*(1.E+0_DP&
            &*((-4.E+0_DP*a)-4.E+0_DP)*b+4.E+0_DP*a+4.E+0_DP)*r**2*z**2+1.E+0_DP&
            &*(1.E+0_DP*b*(1.E+0_DP*((-8.E+0_DP*a)-8.E+0_DP)*b+1.E+0_DP&
            &*a*(8.E+0_DP*a+4.8E+1_DP)+4.E+1_DP)+1.E&
            &+0_DP*a*((-8.E+0_DP*a)-1.0400000000000001E+2_DP)-9.6E+1_DP)*r**2)+1.E+0_DP*s*z**2&
            &*(1.E+0_DP*(1.E+0_DP*(a+1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*r**2*z*&
            &*2+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)*b&
            &+1.E+0_DP*a*((-2.E+0_DP*a)-1.2E+1_DP)-1.E+1_DP)+1.E+0_DP*a&
            &*(2.E+0_DP*a+2.6E+1_DP)+2.4E+1_DP)*r**2))+1.E+0_DP*z**2*(1.E+0_DP&
            &*(1.E+0_DP*(6.E+0_DP*a+6.E+0_DP)*b-6.E+0_DP*a-6.E+0_DP)*r**2*z&
            &**2+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(6.E+0_DP*a+6.E&
            &+0_DP)*b+1.E+0_DP*a*((-1.3999999999999999E&
            &+1_DP*a)-8.400000000000001E+1_DP)-7.E+1_DP)+1.E+0_DP*a*(1.3999999999999999E&
            &+1_DP*a+1.5E+2_DP)+1.3599999999999998E+2_DP)*r**2)+1.E+0_DP*(1.E+0_DP*b&
            &*(1.E+0_DP*b*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)*b+4.E+0_DP*a*&
            &*2-4.E+0_DP)+1.E+0_DP*a*((-4.E+0_DP*a**2)-8.E+0_DP)-1.2E+1_DP)+1.E&
            &+0_DP*a*(1.E+0_DP*a*(4.E&
            &+0_DP*a+2.7999999999999997E+1_DP)+1.0800000000000001E+2_DP)+8.400000000000001E+1_DP)*r**2)+1.E+0_DP*z&
            &**2*(1.E+0_DP*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)*b+4.E+0_DP*a+4.E+0_DP)&
            &*r**2*z**2+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(4.E&
            &+0_DP*a+4.E+0_DP)*b+1.E+0_DP*a*(1.2E+1_DP*a+7.2E+1_DP)&
            &+6.E+1_DP)+1.E+0_DP*a*((-1.2E+1_DP*a)-9.199999999999999E+1_DP)-8.E+1_DP)&
            &*r**2)+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*b*(1.E+0_DP*(8.E&
            &+0_DP*a+8.E+0_DP)*b-8.E+0_DP*a**2+8.E+0_DP)+1.E+0_DP*a*(8.E+0_DP&
            &*a**2+1.6E+1_DP)+2.4E+1_DP)+1.E+0_DP*a&
            &*(1.E+0_DP*a*((-8.E+0_DP*a)-5.599999999999999E+1_DP)-2.1600000000000003E+2_DP)-1.68E&
            &+2_DP)*r**2)+1.E+0_DP*z**2*(1.E+0_DP*(1.E+0_DP*(a&
            &+1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*r**2*z**2+1.E+0_DP*(1.E+0_DP&
            &*b*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)*b+1.E+0_DP*a&
            &*((-4.E+0_DP*a)-2.4E+1_DP)-2.E+1_DP)+1.E+0_DP*a*(4.E+0_DP*a+2.E+1_DP)+1.6E+1_DP)&
            &*r**2)+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*b*(1.E+0_DP&
            &*((-4.E+0_DP*a)-4.E+0_DP)*b+4.E+0_DP*a**2-4.E+0_DP)+1.E+0_DP*a&
            &*((-4.E+0_DP*a**2)-8.E+0_DP)-1.2E+1_DP)+1.E+0_DP*a*(1.E&
            &+0_DP*a*(4.E+0_DP*a+2.7999999999999997E&
            &+1_DP)+1.0800000000000001E+2_DP)+8.400000000000001E+1_DP)*r**2)
        RES(2) = 3.125E-2_DP*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)*b*r**2&
            &*s*z**4+1.E+0_DP*(1.E+1_DP*a+1.E+1_DP)*b*r**2*z**4)+1.E&
            &+0_DP*z**2*(1.E+0_DP*((-1.6E+1_DP*a)-1.6E+1_DP)*b*r**2*z*&
            &*2+1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a+4.E+0_DP)*b-4.E+0_DP*a**2&
            &+4.E+0_DP)*r**2))+1.E+0_DP*z**2*(1.E+0_DP*(8.E+0_DP*a+8.E+0_DP)*b*r*&
            &*2*z**2+1.E+0_DP*b*(1.E+0_DP*((-1.2E+1_DP*a)-1.2E+1_DP)&
            &*b+1.2E+1_DP*a**2-1.2E+1_DP)*r**2))+1.E+0_DP*z**2*(1.E+0_DP*(a+1.E&
            &+0_DP)*b*r**2*z**2+1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a&
            &+4.E+0_DP)*b+1.E+0_DP*a*((-1.2E+1_DP*a)-2.4E+1_DP)-1.2E+1_DP)*r*&
            &*2)+1.E+0_DP*b*(1.E+0_DP*b*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)&
            &*b+4.E+0_DP*a**2-4.E+0_DP)+1.E+0_DP*a*((-4.E+0_DP*a&
            &**2)-8.E+0_DP)-1.2E+1_DP)*r**2)+1.E+0_DP*z**2*(1.E+0_DP*((-1.E+0_DP*a)-1.E&
            &+0_DP)*b*r**2*z**2+1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a+4.E&
            &+0_DP)*b+1.E+0_DP*a*(4.E+0_DP*a+2.4E+1_DP)+2.E+1_DP)*r**2)&
            &+1.E+0_DP*b*(1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a+4.E+0_DP)*b-4.E+0_DP&
            &*a**2+4.E+0_DP)+1.E+0_DP*a*(4.E+0_DP*a**2+8.E+0_DP)+1.2E+1_DP)*r**2)
    ENDFUNCTION

    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_1_1_P_1(r, s,  sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) ! for two modes

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES(0) = 5.E-1_DP*((-1.E+0_DP*a)-1.E+0_DP)*r**2
        RES(1) = 5.E-1_DP*(1.E+0_DP*s*(1.E&
            &+0_DP*(1.E+0_DP*(a+1.E+0_DP)*b+a+1.E+0_DP)*r**2*s+1.E&
            &+0_DP*(1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)*b-2.E+0_DP*a-2.E+0_DP)*r**2)&
            &+1.E+0_DP*(1.E+0_DP*(a+1.E+0_DP)*b+a+1.E+0_DP)*r**2)
        RES(2) = 5.E-1_DP*(1.E+0_DP*(a+1.E+0_DP)*b*r&
            &**2*s+1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b*r**2)

    ENDFUNCTION


    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_1_1_P_2(r, s, z, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN) :: z 
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) ! for two modes

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        !  2 

        RES(0) = 2.5E-1_DP*(1.E+0_DP*a*(a+4.E+0_DP)+3.E+0_DP)*r**2
        RES(1) = 1.25E-1_DP*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*s*(1.E+0_DP*(1.E+0_DP*((-1.E+0_DP&
            &*a)-1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*r**2*s*z**2+1.E+0_DP*(1.E+0_DP*(4.E&
            &+0_DP*a+4.E+0_DP)*b+4.E+0_DP*a+4.E+0_DP)*r**2*z**2)&
            &+1.E+0_DP*(1.E+0_DP*((-5.E+0_DP*a)-5.E+0_DP)*b-5.E+0_DP*a-5.E+0_DP)*r**2*z&
            &**2+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)&
            &*b+1.E+0_DP*a*(2.E+0_DP-2.E+0_DP*a)+4.E+0_DP)+1.E&
            &+0_DP*a*((-2.E+0_DP*a)-8.E+0_DP)-6.E+0_DP)*r**2)+1.E+0_DP*(1.E+0_DP*(2.E&
            &+0_DP*a+2.E+0_DP)*b+2.E+0_DP*a+2.E+0_DP)*r**2*z**2+1.E&
            &+0_DP*(1.E+0_DP*b*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)*b+1.E&
            &+0_DP*a*(4.E+0_DP*a-4.E+0_DP)-8.E+0_DP)+1.E+0_DP*a*(4.E+0_DP*a+1.6E&
            &+1_DP)+1.2E+1_DP)*r**2)+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(2.E&
            &+0_DP*a+2.E+0_DP)*b+1.E+0_DP*a*(2.E+0_DP-2.E+0_DP*a)+4.E&
            &+0_DP)+1.E+0_DP*a*((-2.E+0_DP*a)-8.E+0_DP)-6.E+0_DP)*r**2)
        RES(2) = 2.5E-1_DP*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b*r**2*s*z**2+1.E&
            &+0_DP*(3.E+0_DP*a+3.E+0_DP)*b*r**2*z**2)+1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)*b*r&
            &**2*z**2+1.E+0_DP*b*(1.E+0_DP*(a+1.E+0_DP)*b&
            &+1.E+0_DP*a*(1.E+0_DP-1.E+0_DP*a)+2.E+0_DP)*r**2)+1.E+0_DP&
            &*b*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b+1.E+0_DP*a*(a-1.E+0_DP)-2.E+0_DP)*r**2)

    ENDFUNCTION
    
    FUNCTION CALCULATE_ALL_ASYMPS(x,s) RESULT(F)
        REAL(DP), INTENT(IN) :: x(:), s
        REAL (DP) :: F( SIZE(x), ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        REAL  (DP), PARAMETER :: K_SCALE=1e-2_DP
        REAL (DP) :: s1, s2, sa, sb, K, a
        REAL(DP) ::x2(SIZE(x))
        INTEGER :: I
        INCLUDE 'include/Lateral/expand/CALCULATE_ASYMPTOTICS_INC.F90'
    ENDFUNCTION

    FUNCTION CALCULATE_ALL_ASYMPS_DIFFS1(x,s) RESULT(F)
        REAL(DP), INTENT(IN) :: x(:), s
        REAL (DP) :: F( SIZE(x), ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        REAL  (DP), PARAMETER :: K_SCALE=1e-2_DP
        REAL (DP) :: s1, s2, sa, sb, K, a
        REAL(DP) ::x2(SIZE(x))
        INTEGER :: I
        INCLUDE 'include/Lateral/expand/CALCULATE_ASYMPTOTICS_DIFFS_1_INC.F90'
    ENDFUNCTION

    FUNCTION CALCULATE_ALL_ASYMPS_DIFFS2(x,s) RESULT(F)
        REAL(DP), INTENT(IN) :: x(:), s
        REAL (DP) :: F( SIZE(x), ASYMP_TYPE_MIN : ASYMP_TYPE_MAX)
        REAL  (DP), PARAMETER :: K_SCALE=1e-2_DP
        REAL (DP) :: s1, s2, sa, sb, K, a
        REAL(DP) ::x2(SIZE(x))
        INTEGER :: I
        INCLUDE 'include/Lateral/expand/CALCULATE_ASYMPTOTICS_DIFFS_2_INC.F90'
    ENDFUNCTION
ENDMODULE
