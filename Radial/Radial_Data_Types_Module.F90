
MODULE  RADIAL_DATA_TYPES_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    IMPLICIT NONE

    TYPE :: MEDIA_LAYER_TYPE
        REAL(DP)::r1,r2
        REAL(DP)::s=-R_ONE
        REAL(DP)::sigma=-1
        REAL(DP)::omega=-1
        COMPLEX(DP)::c_sigma=-1
        COMPLEX(DP)::k,k2
        COMPLEX(DP)::z1,z2
        COMPLEX(DP)::iwm=-1

    ENDTYPE

    TYPE :: SPHERICAL_LAYER_TYPE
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

    TYPE ::  OPERATOR_LAYER_TYPE
        TYPE (SPHERICAL_LAYER_TYPE) :: Spherical_Layer
        REAL(DP),ALLOCATABLE::sn(:)
        INTEGER :: I_bkg=-1 !position in background
        COMPLEX(DP),ALLOCATABLE :: Kappa_j(:)
        COMPLEX(DP),ALLOCATABLE :: Kappa_h(:)
        COMPLEX(DP),ALLOCATABLE :: a_bkg(:,:)
        COMPLEX(DP),ALLOCATABLE :: b_bkg(:,:)
    ENDTYPE


    TYPE :: BACKGROUND_TYPE
        INTEGER::Nl
        REAL(DP), ALLOCATABLE ::r(:)
        REAL(DP), ALLOCATABLE :: sigma(:)
        REAL(DP):: w=-R_ONE
        TYPE(MEDIA_LAYER_TYPE),ALLOCATABLE::Layers(:)
    ENDTYPE

    TYPE :: RADIAL_OPERATOR_TYPE
        INTEGER::Nr
        INTEGER::N=-17
        REAL(DP),ALLOCATABLE::r(:)
        TYPE(OPERATOR_LAYER_TYPE), ALLOCATABLE::Layers(:)
    ENDTYPE

    

    TYPE :: DOMAIN_SHAPE_TYPE
        LOGICAL::GLOBE=.TRUE.
        INTEGER :: PHI_TYPE=PHI_GLOBE ! to exploit symmetries in FFT
        INTEGER::Nphi=-1
        INTEGER::Nphi_loc(2)=[1, -1]
        INTEGER::Ntheta=-1
        INTEGER::Nr=-1
        INTEGER::Mr1=-1, Mr2=-1 !Layers Mr1:Mr2 in bkg
        REAL(DP)::dphi=-R_ONE
        REAL(DP),ALLOCATABLE::thetas(:)
        REAL(DP),ALLOCATABLE::r(:)
        REAL(DP)::phi0=-R_ONE
        REAL(DP)::theta0=-R_ONE
    ENDTYPE

    INTERFACE ASSIGNMENT(=)
        MODULE PROCEDURE SET_MEDIA_TO_OPERATOR
    ENDINTERFACE
CONTAINS

    PURE SUBROUTINE SET_MEDIA_TO_OPERATOR(op_layer, med_layer)
        TYPE(MEDIA_LAYER_TYPE),INTENT(IN)::med_layer
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(INOUT)::op_layer
        op_layer%r1      =med_layer%r1         
        op_layer%r2      =med_layer%r2
        op_layer%s       =med_layer%s
        op_layer%sigma   =med_layer%sigma
        op_layer%omega   =med_layer%omega
        op_layer%c_sigma =med_layer%c_sigma
        op_layer%k       =med_layer%k
        op_layer%k2      =med_layer%k2
        op_layer%z1      =med_layer%z1
        op_layer%z2      =med_layer%z2
        op_layer%iwm     =med_layer%iwm
    ENDSUBROUTINE

#ifdef ttt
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
#endif
    FUNCTION SPHERICAL_LAYER_SIZE(Layer) RESULT(RES)
        TYPE(SPHERICAL_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER::RES
        RES=-1
        IF (Layer%N>0 .AND. ALLOCATED(Layer%Rj2))&
                RES=5*Layer%N*R_SIZE*2
    ENDFUNCTION
END MODULE  RADIAL_DATA_TYPES_MODULE
