MODULE  SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE SPHERICAL_BESSEL_MODULE
    USE HORNER_SCHEME_MODULE
    IMPLICIT NONE
    PRIVATE

    PUBLIC :: GET_Q_COEFFS_ALL
    PUBLIC :: GET_FIELDS_AT_SRC_TOP
    PUBLIC :: GET_FIELDS_AT_SRC_BOTTOM
CONTAINS


    FUNCTION GET_Q_COEFFS_ALL(z,s, N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN):: N(2)
        COMPLEX(DP)::RES(4, 5, N(1):N(2))
        INTEGER::K,I
        K=MAX(MIN_N_THRESHOLD,INT(ABS(z/SMALL_KRN_THRESHOLD)))
        RES=C_ZERO
        DO I=N(1), MIN(K, N(2))
            RES(:,:,I)=GET_Q_COEFFS_SMALL_SN(z,s,I)
        ENDDO
        DO I=MAX(K+1, N(1)), N(2)
            RES(:,:,I)=GET_Q_COEFFS_LARGE_N(z,s,I)
        ENDDO
    ENDFUNCTION


    FUNCTION GET_Q_COEFFS_LARGE_N(z,s,n) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::zz(2)
        COMPLEX(DP)::RES(4,5)
        zz=[(C_ONE-s)*z,z]

        RES(1:2,1)=GET_Q_F_COEFFS_LARGE_N_TP_1(zz,n)
        RES(3:4,1)=GET_Q_DER_COEFFS_LARGE_N_TP_1(zz,n)

        RES(1:2,2)=GET_Q_F_COEFFS_LARGE_N_TP_2(zz,n)
        RES(3:4,2)=GET_Q_DER_COEFFS_LARGE_N_TP_2(zz,n)

        RES(1:2,3)=GET_Q_F_COEFFS_LARGE_N_TP_3(zz,n)
        RES(3:4,3)=GET_Q_DER_COEFFS_LARGE_N_TP_3(zz,n)

        RES(1:2,4)=GET_Q_F_COEFFS_LARGE_N_TP_4(zz,n)
        RES(3:4,4)=GET_Q_DER_COEFFS_LARGE_N_TP_4(zz,n)

        RES(1:2,5)=GET_Q_F_COEFFS_LARGE_N_TP_5(zz,n)
        RES(3:4,5)=GET_Q_DER_COEFFS_LARGE_N_TP_5(zz,n)

        RES(1,:)=RES(1,:)
        RES(3,:)=RES(3,:)
    CONTAINS

        INCLUDE  'include/Radial/Single/SINGLE_LARGE_N_1_INC.F90'
        INCLUDE  'include/Radial/Single/SINGLE_LARGE_N_2_INC.F90'
        INCLUDE  'include/Radial/Single/SINGLE_LARGE_N_3_INC.F90'
        INCLUDE  'include/Radial/Single/SINGLE_LARGE_N_4_INC.F90'
        INCLUDE  'include/Radial/Single/SINGLE_LARGE_N_5_INC.F90'

    ENDFUNCTION

    FUNCTION GET_Q_COEFFS_SMALL_SN(z,s,n) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(4,5)
        INCLUDE 'include/Radial/Single/G_SINGLE_HERMIT_1.F90'
        INCLUDE 'include/Radial/Single/G_SINGLE_HERMIT_2.F90'
        INCLUDE 'include/Radial/Single/G_SINGLE_HERMIT_3.F90'
        INCLUDE 'include/Radial/Single/G_SINGLE_HERMIT_4.F90'
        INCLUDE 'include/Radial/Single/G_SINGLE_HERMIT_5.F90'
        COMPLEX(DP)::s1,s2,z1,z2,U2(2),V2(2)
        z1=(C_ONE-s)*z
        s1=-s/(C_ONE-s)
        s2=s
        z2=z
        V2=n*(n+C_ONE)*[s1,s2]**2
        U2=[s1*z1,s2*z2]**2
        INCLUDE 'include/Radial/Single/SINGLE_SMALL_SN_1_INC.F90'
        INCLUDE 'include/Radial/Single/SINGLE_SMALL_SN_2_INC.F90'
        INCLUDE 'include/Radial/Single/SINGLE_SMALL_SN_3_INC.F90'
        INCLUDE 'include/Radial/Single/SINGLE_SMALL_SN_4_INC.F90'
        INCLUDE 'include/Radial/Single/SINGLE_SMALL_SN_5_INC.F90'
    ENDFUNCTION


    PURE FUNCTION GET_FIELDS_AT_SRC_TOP(A,  HJ2, Dj1, Dj2,&
            &Dh1, Dh2, kappa_j,  W,  a_bkg, b_bkg, s, L_s,  I_s) RESULT(RES) !\eqref{F_X1}
        COMPLEX(DP), INTENT(IN)::A(4, 5)
        COMPLEX(DP), INTENT(IN):: HJ2, Dj1, Dj2, Dh1, Dh2, kappa_j,  W
        COMPLEX(DP), INTENT(IN) ::  a_bkg, b_bkg
        REAL(DP), INTENT(IN)::s
        INTEGER, INTENT(IN)::L_s,  I_s
        COMPLEX(DP)::RES
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        s1=R_ONE-s
        INCLUDE 'include/Radial/Single/F_X2_INC.F90' !\eqref{F_X2}
    END FUNCTION

    PURE FUNCTION GET_FIELDS_AT_SRC_BOTTOM(A, HJ1,  Dj1, Dj2,& 
            &Dh1, Dh2, kappa_h,  W,  a_bkg, b_bkg, s, L_s,  I_s) RESULT(RES) !\eqref{F_X1}
        COMPLEX(DP), INTENT(IN)::A(4, 5)
        COMPLEX(DP), INTENT(IN)::HJ1,  Dj1, Dj2, Dh1, Dh2, kappa_h,  W
        COMPLEX(DP), INTENT(IN) ::  a_bkg, b_bkg
        REAL(DP), INTENT(IN)::s
        INTEGER, INTENT(IN)::L_s, I_s
        COMPLEX(DP)::RES
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        s1=R_ONE-s
        INCLUDE 'include/Radial/Single/F_X1_INC.F90' !\eqref{F_X1}
    END FUNCTION

END MODULE  SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
