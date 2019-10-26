
MODULE  RADIAL_DATA_TYPES_MODULE
    USE PRECISION_CONTROL_MODULE
    USE FSON
    IMPLICIT NONE
    INTEGER,PARAMETER::DEFAULT_STRING_LEN=1024
    TYPE FUNC_DATA
        INTEGER::N=-1
        INTEGER::M=-1
        COMPLEX(DP),ALLOCATABLE::R1(:)
        COMPLEX(DP),ALLOCATABLE::R2(:)
        COMPLEX(DP),ALLOCATABLE::Chi(:)
        COMPLEX(DP),ALLOCATABLE::Mu(:)
        COMPLEX(DP),ALLOCATABLE::Q1(:,:)
        COMPLEX(DP),ALLOCATABLE::Q2(:,:)
        COMPLEX(DP),ALLOCATABLE::Kappa(:)
    ENDTYPE

    TYPE INTERVAL_DATA
        INTEGER::N=-1
        INTEGER::M=-1
        TYPE(FUNC_DATA)::sp_bessel
        TYPE(FUNC_DATA)::sp_hankel
        COMPLEX(DP)::z1,z2
        REAL(DP)::s=-1
        REAL(DP),ALLOCATABLE::sn(:)
        REAL(DP),ALLOCATABLE::tn(:)
        COMPLEX(DP),ALLOCATABLE::Xi1(:)
        COMPLEX(DP),ALLOCATABLE::Xi2(:)
        COMPLEX(DP),ALLOCATABLE::DeltaMu(:)
        COMPLEX(DP),ALLOCATABLE::DeltaMu2(:)
        COMPLEX(DP),ALLOCATABLE::Xi1_mod(:)
        COMPLEX(DP),ALLOCATABLE::Xi2_mod(:)
        COMPLEX(DP),ALLOCATABLE::TT(:)
    ENDTYPE

    TYPE GREENS_SCALAR_SPECTRUM_TYPE
        COMPLEX(DP)::G_LAT_T,G_LAT_P
        COMPLEX(DP)::G_LAT_Z,G_Z_Z
    ENDTYPE



    TYPE SPHERICAL_LAYER_TYPE
        REAL(DP)::r1,r2
        REAL(DP)::s=-R_ONE
        REAL(DP)::sigma=-1
        REAL(DP)::omega=-1
        COMPLEX(DP)::c_sigma=-1
        COMPLEX(DP)::k,k2
        COMPLEX(DP)::z1,z2
        COMPLEX(DP)::iwm=-1

        INTEGER::N=-1

        COMPLEX(DP),ALLOCATABLE::Rj1(:)
        COMPLEX(DP),ALLOCATABLE::Rj2(:)
        COMPLEX(DP),ALLOCATABLE::Rh1(:)
        COMPLEX(DP),ALLOCATABLE::Rh2(:)
        COMPLEX(DP),ALLOCATABLE::Kappa(:)
    ENDTYPE

    TYPE ANOMALY_LAYER_TYPE
        TYPE (SPHERICAL_LAYER_TYPE) :: Spherical_Layer
        REAL(DP),ALLOCATABLE::sn(:)
        INTEGER :: I_bkg=-1 !position in background
        COMPLEX(DP),ALLOCATABLE::Kappa_j(:)
        COMPLEX(DP),ALLOCATABLE::Kappa_h(:)
        COMPLEX(DP),ALLOCATABLE ::a_bkg(:,:)
        COMPLEX(DP),ALLOCATABLE ::b_bkg(:,:)
    ENDTYPE


    TYPE :: BACKGROUND_TYPE
        INTEGER::Nl
        INTEGER::N=-17
        REAL(DP), ALLOCATABLE ::r(:)
        REAL(DP), ALLOCATABLE :: sigma(:)
        REAL(DP):: w=-R_ONE
        INTEGER :: anomaly_borders(2)=[-1,-1]
        COMPLEX(DP), ALLOCATABLE ::a_bkg(:,:)
        COMPLEX(DP), ALLOCATABLE ::b_bkg(:,:)
        TYPE(SPHERICAL_LAYER_TYPE),ALLOCATABLE::Layers(:)
    ENDTYPE

    TYPE RADIAL_ANOMALY_TYPE
        INTEGER::Nr
        INTEGER::N=-17
        REAL(DP),ALLOCATABLE::r(:)
        TYPE(ANOMALY_LAYER_TYPE),ALLOCATABLE::Layers(:)
    ENDTYPE


    TYPE ANOMALY_SHAPE_TYPE
        LOGICAL::GLOBE=.TRUE.
        INTEGER::Nphi=-1
        INTEGER::Ntheta=-1
        INTEGER::Nr=-1
        INTEGER::Mr1=-1, Mr2=-1 !Layers Mr1:Mr2 in bkg
        REAL(DP)::dphi=-R_ONE
        REAL(DP),ALLOCATABLE::thetas(:)
        REAL(DP),ALLOCATABLE::r(:)
        REAL(DP)::phi0=-R_ONE
    ENDTYPE

    TYPE FGMRES_CTL_TYPE
        REAL(DP)::misfit
        INTEGER::fgmres_maxit
        INTEGER::gmres_buf
        INTEGER::fgmres_buf
    END TYPE

    TYPE SOLVER_CTL_TYPE
        CHARACTER(len=DEFAULT_STRING_LEN)::PROBLEM
        INTEGER::PROBLEM_TYPE
        LOGICAL::SOLVE_EQUATION
        LOGICAL::SAVE_SOLUTION
        LOGICAL::LOAD_SOLUTION
        CHARACTER(len=DEFAULT_STRING_LEN)::PATH_FOR_IE_SAVE
        CHARACTER(len=DEFAULT_STRING_LEN)::PATH_FOR_IE_LOAD
        LOGICAL::COMPUTE_EM_FIELD
        LOGICAL::AT_STATIONS_ONLY
        CHARACTER(len=DEFAULT_STRING_LEN)::PATH_FOR_STATIONS
        CHARACTER(len=DEFAULT_STRING_LEN)::PATH_FOR_EM_SAVE
        TYPE(FSON_VALUE), POINTER :: input_data=>NULL()
    ENDTYPE
CONTAINS
    FUNCTION GET_BKG_SIZE(BKG) RESULT(RES)
        TYPE(BACKGROUND_TYPE),INTENT(IN)::BKG
        INTEGER::RES
        INTEGER ::N,I 
        RES=-1
        IF (ALLOCATED(BKG%Layers))  THEN
            RES=0
            DO I=0, BKG%Nl
                N=SPHERICAL_LAYER_SIZE(BKG%Layers(I))
                IF (N>0) RES=RES+N
            ENDDO
        ENDIF
    ENDFUNCTION
    FUNCTION SPHERICAL_LAYER_SIZE(Layer) RESULT(RES)
        TYPE(SPHERICAL_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER::RES
        RES=-1
        IF (Layer%N>0 .AND. ALLOCATED(Layer%Rj2))&
                RES=5*Layer%N*R_SIZE*2
    ENDFUNCTION
END MODULE  RADIAL_DATA_TYPES_MODULE
