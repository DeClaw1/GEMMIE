MODULE  ANALYTICAL_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
#define HOP 5
#if HOP==3  
    INTEGER, PARAMETER :: MAX_COS_ORDER =  3 
    INTEGER, PARAMETER :: G_1_COEFFS_LEN = 17 
    INTEGER, PARAMETER :: G_2_COEFFS_LEN = 38 
    INTEGER, PARAMETER :: G_3_COEFFS_LEN = 20 
    INTEGER, PARAMETER :: G_4_COEFFS_LEN = 20 
    INTEGER, PARAMETER :: G_5_COEFFS_LEN = 36 
    INTEGER, PARAMETER :: G_6_COEFFS_LEN = 22 
    INTEGER, PARAMETER :: G_7_COEFFS_LEN = 38
#endif

#if HOP==5  
    INTEGER, PARAMETER :: MAX_COS_ORDER =  5 
    INTEGER, PARAMETER:: G_1_COEFFS_LEN = 71 
    INTEGER, PARAMETER:: G_2_COEFFS_LEN = 120 
    INTEGER, PARAMETER:: G_3_COEFFS_LEN = 81 
    INTEGER, PARAMETER:: G_4_COEFFS_LEN = 81 
    INTEGER, PARAMETER:: G_5_COEFFS_LEN = 117 
    INTEGER, PARAMETER:: G_6_COEFFS_LEN = 84 
    INTEGER, PARAMETER:: G_7_COEFFS_LEN = 120
#endif

    INTEGER, PARAMETER :: PMAX=MAX_COS_ORDER+2
    INTEGER, PARAMETER:: G_0_COEFFS_LEN = 21 
    INTEGER, PARAMETER :: G_COEFFS_LEN(0:*)=[G_0_COEFFS_LEN,&
                                          G_1_COEFFS_LEN, G_2_COEFFS_LEN,&
                                          G_3_COEFFS_LEN, G_4_COEFFS_LEN,&
                             G_5_COEFFS_LEN, G_6_COEFFS_LEN, G_7_COEFFS_LEN]
#define test_by_g0
CONTAINS

    PURE FUNCTION CONVERT_COEFFS_FOR_G_CMP(Icmp,A,x1,x2) RESULT(RES)
        INTEGER,INTENT(IN)::Icmp
        COMPLEX(DP),INTENT(IN) :: A(0:MAX_COS_ORDER) 
        REAL(DP), INTENT(IN) :: x1, x2 
        COMPLEX(DP):: RES(1: G_COEFFS_LEN(Icmp) )
        SELECT CASE(Icmp)
#ifdef test_by_g0
        CASE(0)
            RES=CONVERT_COEFFS_FOR_G_0 (A, x1, x2)
#endif
        CASE(1)
            RES=CONVERT_COEFFS_FOR_G_1 (A, x1, x2)
        CASE(2)
            RES=CONVERT_COEFFS_FOR_G_2 (A, x1, x2)
        CASE(3)
            RES=CONVERT_COEFFS_FOR_G_3 (A, x1, x2)
        CASE(4)
            RES=CONVERT_COEFFS_FOR_G_4 (A, x1, x2)
        CASE(5)
            RES=CONVERT_COEFFS_FOR_G_5 (A, x1, x2)
        CASE(6)
            RES=CONVERT_COEFFS_FOR_G_6 (A, x1, x2)
        CASE(7)
            RES=CONVERT_COEFFS_FOR_G_7 (A, x1, x2)
        CASE DEFAULT
        ENDSELECT 
    ENDFUNCTION
    !==================================================================================================== !
#if HOP==3
    INCLUDE "include/Lateral/Analytical/integration_G_1_3.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_2_3.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_3_3.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_4_3.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_5_3.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_6_3.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_7_3.inc"
#endif

#if HOP==5
    INCLUDE "include/Lateral/Analytical/integration_G_1_5.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_2_5.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_3_5.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_4_5.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_5_5.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_6_5.inc"
    INCLUDE "include/Lateral/Analytical/integration_G_7_5.inc"
#endif
#ifdef test_by_g0
    INCLUDE "include/Lateral/Analytical/test_g0.inc"
#endif
END MODULE  ANALYTICAL_INTEGRATION_MODULE
