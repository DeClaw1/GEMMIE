MODULE  RADIAL_INTEGRATION_CTLS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    INTEGER, PARAMETER :: FUNC_1=1
    INTEGER, PARAMETER :: FUNC_2=2
    INTEGER, PARAMETER :: DER_1=3
!-------------------- MUST be consisted with generated code ---------------------------------!    
    INTEGER,  PARAMETER :: SRC_TYPE_0_1=FUNC_1
    INTEGER,  PARAMETER :: SRC_TYPE_0_0=FUNC_2
    INTEGER,  PARAMETER :: SRC_TYPE_1_1=DER_1
    INTEGER,  PARAMETER :: SRC_TYPE_2_0_M=4
!---------------------------------------------------------------------------------------------!
    INTEGER, PUBLIC, PARAMETER :: T_mod=1
    INTEGER, PUBLIC,  PARAMETER :: P_mod=2
!--------------------------------------------------------------------------------------------!

!--------------------------------------------------------------------------------------------!

    INTEGER, PUBLIC, PARAMETER :: IE_LP_SRC=SRC_TYPE_1_1
    INTEGER, PUBLIC, PARAMETER :: IE_LT_SRC=SRC_TYPE_0_1
    INTEGER, PUBLIC, PARAMETER :: IE_LR_SRC=SRC_TYPE_0_0
    INTEGER, PUBLIC, PARAMETER :: IE_RR_SRC=SRC_TYPE_0_0

    INTEGER, PUBLIC, PARAMETER :: IE_LP_RECV=SRC_TYPE_1_1
    INTEGER, PUBLIC, PARAMETER :: IE_LT_RECV=SRC_TYPE_0_1
    INTEGER, PUBLIC, PARAMETER :: IE_LR_RECV=SRC_TYPE_1_1
    INTEGER, PUBLIC, PARAMETER :: IE_RR_RECV=SRC_TYPE_0_0
    INTEGER, PUBLIC, PARAMETER :: IE_RR_RECV_MATCH=SRC_TYPE_2_0_M

    INTEGER, PUBLIC, PARAMETER :: IE_RL_RECV=SRC_TYPE_0_0

    INTEGER, PARAMETER :: RC_E_LP_SRC(2)=[DER_1,  P_mod]
    INTEGER, PARAMETER :: RC_E_LT_SRC(2)=[FUNC_1, T_mod]
    INTEGER, PARAMETER :: RC_E_LR_SRC(2)=[FUNC_2, P_mod]
    INTEGER, PARAMETER :: RC_E_RL_SRC(2)=[DER_1,  P_mod]
    INTEGER, PARAMETER :: RC_E_RR_SRC(2)=[FUNC_2, P_mod]

    INTEGER, PARAMETER :: RC_H_LP_SRC(2)=[DER_1,  P_mod]
    INTEGER, PARAMETER :: RC_H_LT_SRC(2)=[FUNC_1, T_mod]
    INTEGER, PARAMETER :: RC_H_LR_SRC(2)=[FUNC_2, P_mod]
    INTEGER, PARAMETER :: RC_H_RL_SRC(2)=[FUNC_1, T_mod]
      ENDMODULE
