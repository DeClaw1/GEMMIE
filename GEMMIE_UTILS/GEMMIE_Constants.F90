
MODULE GEMMIE_CONSTANTS
    USE PRECISION_CONTROL_MODULE
    USE FFT_Module, ONLY: SET_SYMM, SET_ASYM
    CHARACTER (LEN=*), PARAMETER :: PROG_NAME ="GEMMIE" 
!$acc declare create(PROG_NAME)

    CHARACTER(LEN=*), PARAMETER  :: GEMMIE_STARTED_MSG =PROG_NAME//" HAS BEEN STARTED AT " 
!$acc declare create(GEMMIE_STARTED_MSG)
    
    CHARACTER(LEN=*), PARAMETER  :: GEMMIE_VERSION ="0.3" 
!$acc declare create(GEMMIE_VERSION)

    INTEGER,PARAMETER,PRIVATE:: PROBLEM_NAME_LEN=50
    CHARACTER(LEN=PROBLEM_NAME_LEN), PUBLIC, PARAMETER::PROBLEM_SPHERICAL_3D="SPHERICAL 3D"
    CHARACTER(LEN=PROBLEM_NAME_LEN), PUBLIC, PARAMETER::PROBLEM_SPHERICAL_1D="SPHERICAL QUASI 1D"
    CHARACTER(LEN=PROBLEM_NAME_LEN), PUBLIC, PARAMETER::PROBLEM_SPHERICAL_TEST="TEST"
    CHARACTER(LEN=PROBLEM_NAME_LEN), PUBLIC, PARAMETER::PROBLEM_CARTESIAN_3D="CARTESIAN 3D"
    CHARACTER(LEN=PROBLEM_NAME_LEN), PUBLIC, PARAMETER::PROBLEM_CARTESIAN_1D="CARTESIAN QUASI 1D"
    CHARACTER(LEN=PROBLEM_NAME_LEN), PUBLIC, PARAMETER::PROBLEM_NAMES(5)=&
        &[PROBLEM_SPHERICAL_3D, PROBLEM_SPHERICAL_1D, PROBLEM_SPHERICAL_TEST, &
       PROBLEM_CARTESIAN_3D, PROBLEM_CARTESIAN_1D ]

    INTEGER, PARAMETER, PUBLIC :: PROBLEM_UNDEF=-1
    INTEGER, PARAMETER, PUBLIC :: PROBLEM_3D=1
    INTEGER, PARAMETER, PUBLIC :: PROBLEM_1D=2

    INTEGER, PARAMETER :: N_terms_IE_DEFAULT =100000 
!$acc declare create(N_terms_IE_DEFAULT)
    INTEGER, PARAMETER :: N_terms_RC_DEFAULT =N_terms_IE_DEFAULT 
!$acc declare create(N_terms_RC_DEFAULT)

    INTEGER, PARAMETER :: N_gauss_IE_DEFAULT =16 
!$acc declare create(N_gauss_IE_DEFAULT)
    INTEGER, PARAMETER :: N_gauss_RC_DEFAULT =32 
!$acc declare create(N_gauss_RC_DEFAULT)

    INTEGER, PARAMETER :: STEP_POW_DEFAULT =16 
!$acc declare create(STEP_POW_DEFAULT)
    REAL(DP), PARAMETER :: Q_THRESHOLD_DEFAULT =1e-4_DP 
!$acc declare create(Q_THRESHOLD_DEFAULT)

    REAL(DP), PARAMETER :: SMALL_SKR_THRESHOLD =1.0_DP ! ??? 
!$acc declare create(SMALL_SKR_THRESHOLD)
    REAL(DP), PARAMETER :: SMALL_KRN_THRESHOLD =0.5! series expansion works 
!$acc declare create(SMALL_KRN_THRESHOLD)

    REAL(DP), PUBLIC, PARAMETER :: SMALL_SN_THRESHOLD_SINGULARITY_DEFAULT =5.0 ! Integrals by hermit polynomials more-or-less works 
!$acc declare create(SMALL_SN_THRESHOLD_SINGULARITY_DEFAULT)
    REAL(DP), PUBLIC, PARAMETER :: SMALL_SN_THRESHOLD_SMOOTH_DEFAULT =5.0 ! Integrals by hermit polynomials more-or-less works 
!$acc declare create(SMALL_SN_THRESHOLD_SMOOTH_DEFAULT)
    REAL(DP), PUBLIC, PARAMETER :: HIGH_LATTITUDES_THRESHOLD_DEFAULT =12.0 ! Integrals by hermit polynomials more-or-less works 
!$acc declare create(HIGH_LATTITUDES_THRESHOLD_DEFAULT)

    REAL(DP), PUBLIC, PROTECTED :: SMALL_SN_THRESHOLD_SINGULARITY =& 
        SMALL_SN_THRESHOLD_SINGULARITY_DEFAULT        ! Integrals by hermit polynomials more-or-less works
!$acc declare create(SMALL_SN_THRESHOLD_SINGULARITY)

    REAL(DP), PUBLIC, PROTECTED :: SMALL_SN_THRESHOLD_SMOOTH =& 
        SMALL_SN_THRESHOLD_SMOOTH_DEFAULT        ! Integrals by hermit polynomials more-or-less works
!$acc declare create(SMALL_SN_THRESHOLD_SMOOTH)

    INTEGER, PARAMETER :: MIN_N_THRESHOLD =33 
!$acc declare create(MIN_N_THRESHOLD)

    REAL(DP), PUBLIC, PARAMETER :: S_MAX_THRESHOLD_ASYMP=0.000078478_DP
!$acc declare create(S_MAX_THRESHOLD_ASYMP)



    REAL(DP), PUBLIC, PARAMETER :: AIR_CONDUCTIVITY =1e-12_DP 
!$acc declare create(AIR_CONDUCTIVITY)

    REAL(DP), PUBLIC, PARAMETER :: OUTSIDE_CONDUCTITY =R_ZERO!AIR_CONDUCTIVITY 
!$acc declare create(OUTSIDE_CONDUCTITY)
    REAL(DP), PUBLIC, PARAMETER :: OUTSIDE_PERMITTIVITY =R_ZERO!EPS0 
!$acc declare create(OUTSIDE_PERMITTIVITY)

    LOGICAL, PUBLIC, PARAMETER :: IS_ABSOLUTE_INSULATOR  = (OUTSIDE_CONDUCTITY == R_ZERO) .AND. (OUTSIDE_PERMITTIVITY == R_ZERO) 
!$acc declare create(IS_ABSOLUTE_INSULATOR)
    REAL(DP), PARAMETER :: POLE_THRESHOLD =SQRT(ACCURACY)*10 
!$acc declare create(POLE_THRESHOLD)
    REAL(DP), PARAMETER :: R_ACCURACY =1e-10_DP 
!$acc declare create(R_ACCURACY)

   REAL(DP), PARAMETER :: EARTH_MEAN_RADIUS =6371200.0_DP 
!$acc declare create(EARTH_MEAN_RADIUS)

   REAL(DP), PARAMETER :: Am_to_nT =Mu0*1e9_DP 
!$acc declare create(Am_to_nT)
   REAL(DP), PARAMETER :: nT_to_Am =R_ONE/Am_to_nT 
!$acc declare create(nT_to_Am)
!--------------------------    COORDINATES SYSTEMS CONVENTION W.R.T. PGIEM2G -------------------!
        REAL(DP), PARAMETER :: THETA_2_X  =-1 
!$acc declare create(THETA_2_X)
        REAL(DP), PARAMETER :: PHI_2_Y  =1 
!$acc declare create(PHI_2_Y)
        REAL(DP), PARAMETER :: R_2_Z  =-1 
!$acc declare create(R_2_Z)

!--------------------- Field componenets
    INTEGER, PARAMETER :: E_THETA =1 
    INTEGER, PARAMETER :: E_PHI =2 
    INTEGER, PARAMETER :: E_R =3 

    INTEGER, PARAMETER :: H_THETA =4 
    INTEGER, PARAMETER :: H_PHI =5 
    INTEGER, PARAMETER :: H_R =6 

    INTEGER, PARAMETER :: E_X =1 
    INTEGER, PARAMETER :: E_Y =2 
    INTEGER, PARAMETER :: E_Z =3 

    INTEGER, PARAMETER :: H_X =4 
    INTEGER, PARAMETER :: H_Y =5 
    INTEGER, PARAMETER :: H_Z =6 
!------------------------- DOUBLE IE KERNEL INTEGRATED SCALARS

    INTEGER, PARAMETER, PUBLIC :: IE_LP =1 
!$acc declare create(IE_LP)
    INTEGER, PARAMETER, PUBLIC :: IE_LT =2 
!$acc declare create(IE_LT)
    INTEGER, PARAMETER, PUBLIC :: IE_LR =3 
!$acc declare create(IE_LR)
    INTEGER, PARAMETER, PUBLIC :: IE_RR =4 
!$acc declare create(IE_RR)
    INTEGER, PARAMETER, PUBLIC :: IE_RR2 =5 
!$acc declare create(IE_RR2)

    INTEGER, PARAMETER, PUBLIC :: N_A2A_SCALARS =IE_RR2 
!$acc declare create(N_A2A_SCALARS)
!-------------------------------------------------------------------------!



!-------------------------  G_E^E  IE general
    INTEGER, PARAMETER :: A2A_TT   = 1 
!$acc declare create(A2A_TT)
    INTEGER, PARAMETER :: A2A_TP   = 2 
!$acc declare create(A2A_TP)
    INTEGER, PARAMETER :: A2A_TR   = 3 
!$acc declare create(A2A_TR)
    INTEGER, PARAMETER :: A2A_PP  = 4 
!$acc declare create(A2A_PP)
    INTEGER, PARAMETER :: A2A_PR  = 5 
!$acc declare create(A2A_PR)
    INTEGER, PARAMETER :: A2A_RR  = 6 
!$acc declare create(A2A_RR)

    INTEGER, PARAMETER :: A2A_TP_T =7 
!$acc declare create(A2A_TP_T)
    INTEGER, PARAMETER :: A2A_TR_T =8 
!$acc declare create(A2A_TR_T)
    INTEGER, PARAMETER :: A2A_PR_T =9 
!$acc declare create(A2A_PR_T)

!------------------- PACKED IE KERNEL
    INTEGER, PARAMETER :: P_A2A_TT   = 1 
!$acc declare create(P_A2A_TT)
    INTEGER, PARAMETER :: P_A2A_TP   = 1 
!$acc declare create(P_A2A_TP)
    INTEGER, PARAMETER :: P_A2A_TR   = 2 
!$acc declare create(P_A2A_TR)

    INTEGER, PARAMETER :: P_A2A_PP  = 2 
!$acc declare create(P_A2A_PP)
    INTEGER, PARAMETER :: P_A2A_PR  = 3 
!$acc declare create(P_A2A_PR)
    INTEGER, PARAMETER :: P_A2A_RR  = 3 
!$acc declare create(P_A2A_RR)
!------------------------- PACKED BY RADIAL PART

    INTEGER, PARAMETER :: PR_A2A_TT   = 1 
!$acc declare create(PR_A2A_TT)
    INTEGER, PARAMETER :: PR_A2A_TP   = 2 
!$acc declare create(PR_A2A_TP)
    INTEGER, PARAMETER :: PR_A2A_PP   = 3 
!$acc declare create(PR_A2A_PP)
    INTEGER, PARAMETER :: PR_A2A_RR   = 4 
!$acc declare create(PR_A2A_RR)

    INTEGER, PARAMETER :: PR_A2A_TR  = 1 
!$acc declare create(PR_A2A_TR)
    INTEGER, PARAMETER :: PR_A2A_PR  = 2 
!$acc declare create(PR_A2A_PR)
!--------------------------------------------


    INTEGER, PARAMETER :: PHI_GLOBE =1 
!$acc declare create(PHI_GLOBE)
    INTEGER, PARAMETER :: PHI_LOC_SYMM =2 
!$acc declare create(PHI_LOC_SYMM)
    INTEGER, PARAMETER :: PHI_LOC_NO_SYMM =3 
!$acc declare create(PHI_LOC_NO_SYMM)

!----------------------------------------------
    INTEGER, PARAMETER :: N_S2O_SCALARS =9 
!$acc declare create(N_S2O_SCALARS)

    INTEGER, PARAMETER :: RC_E_LP =1 
!$acc declare create(RC_E_LP)
    INTEGER, PARAMETER :: RC_E_LT =2 
!$acc declare create(RC_E_LT)
    INTEGER, PARAMETER :: RC_E_LR =3 
!$acc declare create(RC_E_LR)
    INTEGER, PARAMETER :: RC_E_RL =4 
!$acc declare create(RC_E_RL)
    INTEGER, PARAMETER :: RC_E_RR =5 
!$acc declare create(RC_E_RR)

    INTEGER, PARAMETER :: RC_H_LP =6 
!$acc declare create(RC_H_LP)
    INTEGER, PARAMETER :: RC_H_LT =7 
!$acc declare create(RC_H_LT)
    INTEGER, PARAMETER :: RC_H_LR =8 
!$acc declare create(RC_H_LR)
    INTEGER, PARAMETER :: RC_H_RL =9 
!$acc declare create(RC_H_RL)
!-----------------------------------------------------

    INTEGER, PARAMETER :: S2A_E_TT =1 
!$acc declare create(S2A_E_TT)
    INTEGER, PARAMETER :: S2A_E_TP =2 
!$acc declare create(S2A_E_TP)
    INTEGER, PARAMETER :: S2A_E_TR =3 
!$acc declare create(S2A_E_TR)

    INTEGER, PARAMETER :: S2A_E_PT =4 
!$acc declare create(S2A_E_PT)
    INTEGER, PARAMETER :: S2A_E_PP =5 
!$acc declare create(S2A_E_PP)
    INTEGER, PARAMETER :: S2A_E_PR =6 
!$acc declare create(S2A_E_PR)

    INTEGER, PARAMETER :: S2A_E_RT =7 
!$acc declare create(S2A_E_RT)
    INTEGER, PARAMETER :: S2A_E_RP =8 
!$acc declare create(S2A_E_RP)
    INTEGER, PARAMETER :: S2A_E_RR =9 
!$acc declare create(S2A_E_RR)


!-----------------------------------------------------
    INTEGER, PARAMETER :: S2O_E_TT =1 
!$acc declare create(S2O_E_TT)
    INTEGER, PARAMETER :: S2O_E_TP =2 
!$acc declare create(S2O_E_TP)
    INTEGER, PARAMETER :: S2O_E_TR =3 
!$acc declare create(S2O_E_TR)

    INTEGER, PARAMETER :: S2O_E_PT =4 
!$acc declare create(S2O_E_PT)
    INTEGER, PARAMETER :: S2O_E_PP =5 
!$acc declare create(S2O_E_PP)
    INTEGER, PARAMETER :: S2O_E_PR =6 
!$acc declare create(S2O_E_PR)

    INTEGER, PARAMETER :: S2O_E_RT =7 
!$acc declare create(S2O_E_RT)
    INTEGER, PARAMETER :: S2O_E_RP =8 
!$acc declare create(S2O_E_RP)
    INTEGER, PARAMETER :: S2O_E_RR =9 
!$acc declare create(S2O_E_RR)

    INTEGER, PARAMETER :: S2O_H_TT =1 
!$acc declare create(S2O_H_TT)
    INTEGER, PARAMETER :: S2O_H_TP =2 
!$acc declare create(S2O_H_TP)
    INTEGER, PARAMETER :: S2O_H_TR =3 
!$acc declare create(S2O_H_TR)

    INTEGER, PARAMETER :: S2O_H_PT =4 
!$acc declare create(S2O_H_PT)
    INTEGER, PARAMETER :: S2O_H_PP =5 
!$acc declare create(S2O_H_PP)
    INTEGER, PARAMETER :: S2O_H_PR =6 
!$acc declare create(S2O_H_PR)

    INTEGER, PARAMETER :: S2O_H_RT =7 
!$acc declare create(S2O_H_RT)
    INTEGER, PARAMETER :: S2O_H_RP =8 
!$acc declare create(S2O_H_RP)
    INTEGER, PARAMETER :: S2O_H_RR =-9 
!$acc declare create(S2O_H_RR)

    INTEGER, PARAMETER :: SYMM =SET_SYMM 
!$acc declare create(SYMM)
    INTEGER, PARAMETER :: ASYM =SET_ASYM 
!$acc declare create(ASYM)

    INTEGER, PARAMETER :: S2O_E_SYMM (S2O_E_TT:S2O_E_RR)=& 
        [SYMM, ASYM, SYMM,&
        ASYM, SYMM, ASYM, &
        SYMM, ASYM, SYMM]
!$acc declare create(S2O_E_SYMM)

    INTEGER, PARAMETER :: S2O_H_SYMM (S2O_H_TT:S2O_H_RP)=& 
        [ASYM, SYMM, ASYM,&
        SYMM, ASYM, SYMM, &
        ASYM, SYMM]
!$acc declare create(S2O_H_SYMM)


    INTEGER, PARAMETER :: S2A_E_SYMM (S2A_E_TT:S2A_E_RR)=S2O_E_SYMM 
!$acc declare create(S2A_E_SYMM)

!-----------------------------------------------------
    INTEGER, PARAMETER :: DIPOLE_E_TT =1 
!$acc declare create(DIPOLE_E_TT)
    INTEGER, PARAMETER :: DIPOLE_E_TP =2 
!$acc declare create(DIPOLE_E_TP)
    INTEGER, PARAMETER :: DIPOLE_E_TR =3 
!$acc declare create(DIPOLE_E_TR)

    INTEGER, PARAMETER :: DIPOLE_E_PT =4 
!$acc declare create(DIPOLE_E_PT)
    INTEGER, PARAMETER :: DIPOLE_E_PP =5 
!$acc declare create(DIPOLE_E_PP)
    INTEGER, PARAMETER :: DIPOLE_E_PR =6 
!$acc declare create(DIPOLE_E_PR)

    INTEGER, PARAMETER :: DIPOLE_E_RT =7 
!$acc declare create(DIPOLE_E_RT)
    INTEGER, PARAMETER :: DIPOLE_E_RP =8 
!$acc declare create(DIPOLE_E_RP)
    INTEGER, PARAMETER :: DIPOLE_E_RR =9 
!$acc declare create(DIPOLE_E_RR)

    INTEGER, PARAMETER :: DIPOLE_H_TT =1 
!$acc declare create(DIPOLE_H_TT)
    INTEGER, PARAMETER :: DIPOLE_H_TP =2 
!$acc declare create(DIPOLE_H_TP)
    INTEGER, PARAMETER :: DIPOLE_H_TR =3 
!$acc declare create(DIPOLE_H_TR)

    INTEGER, PARAMETER :: DIPOLE_H_PT =4 
!$acc declare create(DIPOLE_H_PT)
    INTEGER, PARAMETER :: DIPOLE_H_PP =5 
!$acc declare create(DIPOLE_H_PP)
    INTEGER, PARAMETER :: DIPOLE_H_PR =6 
!$acc declare create(DIPOLE_H_PR)

    INTEGER, PARAMETER :: DIPOLE_H_RT =7 
!$acc declare create(DIPOLE_H_RT)
    INTEGER, PARAMETER :: DIPOLE_H_RP =8 
!$acc declare create(DIPOLE_H_RP)
    INTEGER, PARAMETER :: DIPOLE_H_RR =-9 
!$acc declare create(DIPOLE_H_RR)

!----------------------------------------------------------------------!

!----------------------------------------------------------------------!
    INTEGER, PARAMETER :: COLLOC_KERNEL =-10 
!$acc declare create(COLLOC_KERNEL)
    INTEGER, PARAMETER :: H_DIPOLE_FIELD =-2 
!$acc declare create(H_DIPOLE_FIELD)
    INTEGER, PARAMETER :: E_DIPOLE_FIELD =-1 
!$acc declare create(E_DIPOLE_FIELD)
    INTEGER, PARAMETER :: DIPOLE_FIELD =0 
!$acc declare create(DIPOLE_FIELD)
    INTEGER, PARAMETER :: IE_KERNEL =1 
!$acc declare create(IE_KERNEL)
    INTEGER, PARAMETER :: RC_E_KERNEL =2 
!$acc declare create(RC_E_KERNEL)
    INTEGER, PARAMETER :: RC_H_KERNEL =3 
!$acc declare create(RC_H_KERNEL)
    INTEGER, PARAMETER :: RC_EH_KERNEL =4 
!$acc declare create(RC_EH_KERNEL)
!----------------------------------------------------------------------!

    CHARACTER(len=*), PARAMETER :: prefix_E_sol ="E_sol_"

    CHARACTER(len=*), PARAMETER :: prefix_J_loc_NIE ="J_loc_NIE_" 

    CHARACTER(len=*), PARAMETER :: prefix_E_rhs_NIE ="E_add_rhs_NIE_" 
!$acc declare create(prefix_E_sol)
    CHARACTER(len=*), PARAMETER :: prefix_E_bkg ="E_bkg_" 
!$acc declare create(prefix_E_bkg)
    CHARACTER(len=*), PARAMETER :: prefix_E_a ="Ea_" 
!$acc declare create(prefix_E_a)
    CHARACTER(len=*), PARAMETER :: prefix_H_a ="Ha_" 
!$acc declare create(prefix_H_a)
    CHARACTER(len=*), PARAMETER :: prefix_E_n ="En_" 
!$acc declare create(prefix_E_n)
    CHARACTER(len=*), PARAMETER :: prefix_H_n ="Hn_" 
!$acc declare create(prefix_H_n)
    
    LOGICAL, PUBLIC, PARAMETER :: APPLY_TO_CURRENT =.TRUE.  
!$acc declare create(APPLY_TO_CURRENT)
    LOGICAL, PUBLIC, PARAMETER :: APPLY_TO_FIELD =.FALSE.  
!$acc declare create(APPLY_TO_FIELD)

    LOGICAL, PARAMETER, PUBLIC :: SOURCE_IS_ANOMALY=.TRUE.
    LOGICAL, PARAMETER, PUBLIC :: SOURCE_IS_NOT_ANOMALY=.NOT. SOURCE_IS_ANOMALY
!---------------------------------------------------------------------!

!---------------------- INVERSION ---------------------------------------!


    INTEGER,  PARAMETER :: STAB_M_DIFF_NORM=1
    INTEGER,  PARAMETER :: STAB_GRAD_NORM=2
    INTEGER,  PARAMETER :: STAB_MIN_GRAD_SUPPORT=3
!------------------------------------------------------------------------!

    CHARACTER(len=*), PARAMETER :: HDF5_COND_NAME="Conductivity"

!---------------------------------------------------------------------!
    INTERFACE
        !OPENBLAS THREAD CTL
        SUBROUTINE OPENBLAS_SET_NUM_THREADS (num_threads) BIND(C,NAME="openblas_set_num_threads")
            IMPORT
            INTEGER(C_INT), VALUE :: num_threads  
        ENDSUBROUTINE  OPENBLAS_SET_NUM_THREADS
    END INTERFACE

CONTAINS

    SUBROUTINE SET_SN_THRESHOLD(T1, T2)
        REAL(DP), INTENT(IN) :: T1 , T2 
        SMALL_SN_THRESHOLD_SINGULARITY=T1
        SMALL_SN_THRESHOLD_SMOOTH=T2
    ENDSUBROUTINE

END MODULE  GEMMIE_CONSTANTS
