
MODULE  LAYERED_MEDIA_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE RADIAL_DATA_TYPES_MODULE
    USE SPHERICAL_BESSEL_MODULE
    USE MODIFIED_FUNCTIONS_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE

    IMPLICIT NONE

    PRIVATE



    INTERFACE ADD_TO_BKG
        MODULE PROCEDURE ADD_GRID_NODES_TO_BACKGROUND
        MODULE PROCEDURE ADD_VIRTUAL_LAYER
        MODULE PROCEDURE ADD_DOMAIN_TO_BKG
    ENDINTERFACE

    INTERFACE GET_BACKGROUND_LAYER_INDEX
        MODULE PROCEDURE GET_BACKGROUND_LAYER_INDEX1
        MODULE PROCEDURE GET_BACKGROUND_LAYER_INDEX2
    ENDINTERFACE

    INTERFACE SET_OPTIMAL_CONDUCTIVITY
        MODULE PROCEDURE SET_OPTIMAL_CONDUCTIVITY_BY_DOMAIN
        MODULE PROCEDURE SET_OPTIMAL_CONDUCTIVITY_BY_INDICIES
    ENDINTERFACE

    INTERFACE VALIDATE_FOR_INTEGRATION
        MODULE PROCEDURE VALIDATE_FOR_INTEGRATION_DOMAIN
        MODULE PROCEDURE VALIDATE_FOR_INTEGRATION_RANGE
        MODULE PROCEDURE VALIDATE_FOR_INTEGRATION_LAYER
    ENDINTERFACE

    INTERFACE CALCULATE_NEXT_B
        MODULE PROCEDURE CALCULATE_NEXT_B_NAIVE
        MODULE PROCEDURE CALCULATE_NEXT_B_VEC
    ENDINTERFACE

    INTERFACE CALCULATE_NEXT_A
        MODULE PROCEDURE CALCULATE_NEXT_A_NAIVE
        MODULE PROCEDURE CALCULATE_NEXT_A_VEC
    ENDINTERFACE

    INTERFACE MERGE_RAD_GRIDS
        MODULE PROCEDURE MERGE_RAD_GRIDS2
        MODULE PROCEDURE MERGE_RAD_GRIDS3
    ENDINTERFACE


    PUBLIC :: SET_BKG_INDEXES,  CREATE_RADIAL_DOMAIN, ADD_LAYER_TO_DOMAIN

    PUBLIC :: DELETE_RADIAL_OPERATOR

    PUBLIC :: SET_OPTIMAL_CONDUCTIVITY
    PUBLIC :: SET_FREQUENCY, SET_FREQUENCY_AND_NORMALIZE
    PUBLIC :: ADD_TO_BKG
    PUBLIC :: ADD_EXTERNAL_LAYER_TO_BACKGROUND
    PUBLIC :: GET_BACKGROUND_LAYER_INDEX, GET_OBS_LAYER_INDEX
    PUBLIC :: VALIDATE_FOR_INTEGRATION

    PUBLIC :: GET_ADMITANCE_AT_LAYER_BOTTOM, GET_ADMITANCE_AT_PREV_LAYER_TOP
    PUBLIC :: GET_ADMITANCE_AT_LAYER_TOP, GET_ADMITANCE_AT_NEXT_LAYER_BOTTOM

    PUBLIC :: CONTINUE_FIELD_DOWN
    PUBLIC :: CONTINUE_FIELD_UP

    PUBLIC :: CALCULATE_A_AT_LAYER
    PUBLIC :: CALCULATE_B_AT_LAYER

    PUBLIC :: GET_LAYER_VR
    PUBLIC :: MERGE_TWO_DOMAINS, GET_RAD_OP_INDEXES, GET_SUB_DOMAIN_INDEXES




CONTAINS

    SUBROUTINE MERGE_RAD_GRIDS2(r1, r2, r3)
        USE ARRAYS_UTILITIES
        REAL(DP),              INTENT(IN)::r1(1:)
        REAL(DP),              INTENT(IN)::r2(1:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: r3(:)
        REAL(DP) ::tmp_r(SIZE(r1)+SIZE(r2))
        LOGICAL :: mask(SIZE(r1)+SIZE(r2)-1)
        INTEGER::K
        IF (ALLOCATED(r3)) DEALLOCATE(r3)
        tmp_r(1:SIZE(r1))=r1
        tmp_r(SIZE(r1)+1:)=r2
        CALL SORT_ARRAY(tmp_r)
        K=SIZE(tmp_r)
        tmp_r=tmp_r(K:1:-1)
        mask=.NOT. (ABS(R_ONE-tmp_r(2:)/tmp_r(:K-1))<R_ACCURACY)! to avoid division by zero
        K=COUNT(mask)+1
        ALLOCATE(r3(1:K))
        r3(1)=tmp_r(1)
        r3(2:)=PACK(tmp_r(2:), mask)
    ENDSUBROUTINE

    SUBROUTINE MERGE_RAD_GRIDS3(r1, r2, r3, r_out)
        USE ARRAYS_UTILITIES
        REAL(DP),              INTENT(IN)::r1(1:)
        REAL(DP),              INTENT(IN)::r2(1:)
        REAL(DP),              INTENT(IN)::r3(1:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: r_out(:)
        REAL(DP) ::tmp_r(SIZE(r1)+SIZE(r2)+SIZE(r3))
        LOGICAL :: mask(SIZE(r1)+SIZE(r2)+SIZE(r3)-1)
        INTEGER::K
        IF (ALLOCATED(r_out)) DEALLOCATE(r_out)
        tmp_r=[r1, r2, r3]
        CALL SORT_ARRAY(tmp_r)
        K=SIZE(tmp_r)
        tmp_r=tmp_r(K:1:-1)
        mask=.NOT. (ABS(R_ONE-tmp_r(2:)/tmp_r(:K-1))<R_ACCURACY)! to avoid division by zero
        K=COUNT(mask)+1
        ALLOCATE(r_out(1:K))
        r_out(1)=tmp_r(1)
        r_out(2:)=PACK(tmp_r(2:), mask)
    ENDSUBROUTINE


    SUBROUTINE ADD_GRID_NODES_TO_BACKGROUND(r_add, BKG)
        USE ARRAYS_UTILITIES
        REAL(DP), INTENT(IN) :: r_add(0:)
        TYPE(BACKGROUND_TYPE), INTENT(INOUT)::BKG
        REAL(DP) :: r_old(SIZE(BKG%r))
        REAL(DP) :: sigma_old(0:SIZE(BKG%sigma)-1), eps_old(0:SIZE(BKG%sigma)-1)
        INTEGER:: I, J, M1, M2
        r_old=BKG%r
        sigma_old=BKG%sigma
        eps_old=BKG%eps
        CALL MERGE_RAD_GRIDS(r_old, r_add, BKG%r)
        BKG%Nl=SIZE(BKG%r)
        IF (ALLOCATED(BKG%sigma)) DEALLOCATE(BKG%sigma)
        IF (ALLOCATED(BKG%eps)) DEALLOCATE(BKG%eps)
        ALLOCATE(BKG%sigma(0:BKG%Nl-1))
        ALLOCATE(BKG%eps(0:BKG%Nl-1))
        BKG%sigma(0)=sigma_old(0)
        BKG%eps(0)=eps_old(0)
        DO I=1, BKG%Nl-1
            J=GET_BACKGROUND_LAYER_INDEX(SUM(BKG%r(I:I+1))/R_TWO,r_old)
            BKG%sigma(I)=sigma_old(J)
            BKG%eps(I)=eps_old(J)
        ENDDO
        IF (SIZE(r_add)==1) RETURN
        M1 = GET_BACKGROUND_LAYER_INDEX(r_add(0)*(R_ONE+R_ACCURACY), BKG%r)
        M2 = GET_BACKGROUND_LAYER_INDEX(r_add(SIZE(r_add)-1)*(R_ONE-R_ACCURACY), BKG%r)
        IF (M2-M1 /= SIZE(r_add)-2) THEN
            !CALL LOGGER_ERROR("Depthes of anomalous layers and background layers are inconsistent")
            !CALL LOGGER_ERROR("GEMMIE IS FORCED TO HALT")
            !CALL FINALIZE_GEMMIE()
            !STOP 4
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE ADD_EXTERNAL_LAYER_TO_BACKGROUND(bkg_old, d, sg, bkg_new)
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg_old
        REAL(DP), INTENT(IN) :: d, sg
        TYPE(BACKGROUND_TYPE), INTENT(OUT)::bkg_new
        bkg_new%Nl=bkg_old%Nl+1
        ALLOCATE(bkg_new%r(1:bkg_new%Nl))
        ALLOCATE(bkg_new%sigma(0:bkg_new%Nl-1))
        ALLOCATE(bkg_new%eps(0:bkg_new%Nl-1))
        bkg_new%r(1:bkg_old%Nl)=bkg_old%r
        bkg_new%sigma(0:bkg_old%Nl-1)=bkg_old%sigma
        bkg_new%eps(0:bkg_old%Nl-1)=bkg_old%eps
        bkg_new%r(bkg_new%Nl)=bkg_old%r(bkg_old%Nl)+d
        bkg_new%sigma(bkg_new%Nl-1)=sg
        bkg_new%eps(bkg_new%Nl-1)=R_ONE
        bkg_new%MainSphereRadius=bkg_new%r(bkg_new%Nl)
        bkg_new%w=bkg_old%w
    ENDSUBROUTINE

    SUBROUTINE ADD_VIRTUAL_LAYER(r, BKG)
        REAL(DP), INTENT(IN) :: r
        TYPE(BACKGROUND_TYPE), INTENT(INOUT)::BKG
        CALL ADD_GRID_NODES_TO_BACKGROUND([r], BKG)
    ENDSUBROUTINE

    SUBROUTINE ADD_DOMAIN_TO_BKG(domain_shape, BKG)
        TYPE(SPH_DOMAIN_SHAPE_TYPE),INTENT(IN)::domain_shape
        TYPE(BACKGROUND_TYPE), INTENT(INOUT)::BKG
        CALL ADD_GRID_NODES_TO_BACKGROUND(domain_shape%r, BKG)
    ENDSUBROUTINE

    PURE FUNCTION GET_BACKGROUND_LAYER_INDEX1(x,R) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        REAL(DP),INTENT(IN)::R(1:)
        INTEGER::RES
        RES=MINLOC(DIM(x,R),1)-1
        IF (RES<=0) RES=SIZE(R)
    ENDFUNCTION

    PURE FUNCTION GET_OBS_LAYER_INDEX(x, R) RESULT(RES)
        REAL(DP),INTENT(IN)::x
        REAL(DP),INTENT(IN)::R(1:)
        INTEGER::RES
        RES = GET_BACKGROUND_LAYER_INDEX(x*(R_ONE-R_ACCURACY), R)
    ENDFUNCTION

    PURE FUNCTION GET_BACKGROUND_LAYER_INDEX2(x,R) RESULT(RES)
        REAL(DP),INTENT(IN)::x(2)
        REAL(DP),INTENT(IN)::R(1:)
        INTEGER::RES(2)
        RES(1) = GET_BACKGROUND_LAYER_INDEX(x(1)*(R_ONE+R_ACCURACY), R)
        RES(2) = GET_BACKGROUND_LAYER_INDEX(x(2)*(R_ONE-R_ACCURACY), R)
    ENDFUNCTION

    SUBROUTINE SET_BKG_INDEXES(bkg, domain, validate)
        TYPE(BACKGROUND_TYPE), INTENT(IN)::BKG
        TYPE(SPH_DOMAIN_SHAPE_TYPE),INTENT(INOUT)::domain
        LOGICAL, OPTIONAL, INTENT(IN) :: validate
        domain%Mr1 = GET_BACKGROUND_LAYER_INDEX(domain%r(0)*(R_ONE+R_ACCURACY), BKG%r)
        domain%Mr2 = GET_BACKGROUND_LAYER_INDEX(domain%r(domain%Nr)*(R_ONE-R_ACCURACY), BKG%r)
        IF (PRESENT(validate)) THEN
            IF (validate) THEN
                CALL VALIDATE_FOR_INTEGRATION(domain, bkg)
            ENDIF
        ENDIF
    ENDSUBROUTINE

    FUNCTION GET_RAD_OP_INDEXES(rad_op, domain) RESULT(RES)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN)::rad_op
        TYPE(SPH_DOMAIN_SHAPE_TYPE),INTENT(IN)::domain
        INTEGER  :: RES(2)

        RES(1) = GET_BACKGROUND_LAYER_INDEX(domain%r(0)*(R_ONE+R_ACCURACY), rad_op%Layers(:)%Spherical_Layer%r1)
        RES(2) = GET_BACKGROUND_LAYER_INDEX(domain%r(domain%Nr)*(R_ONE-R_ACCURACY), rad_op%Layers(:)%Spherical_Layer%r1)
    ENDFUNCTION

    FUNCTION GET_SUB_DOMAIN_INDEXES(main_domain, sub_domain) RESULT(RES)
        TYPE(SPH_DOMAIN_SHAPE_TYPE),INTENT(IN)::main_domain
        TYPE(SPH_DOMAIN_SHAPE_TYPE),INTENT(IN)::sub_domain
        INTEGER  :: RES(2)

        RES(1) = GET_BACKGROUND_LAYER_INDEX(sub_domain%r(0)*(R_ONE+R_ACCURACY), main_domain%r)
        RES(2) = GET_BACKGROUND_LAYER_INDEX(sub_domain%r(sub_domain%Nr)*(R_ONE-R_ACCURACY), main_domain%r)
    ENDFUNCTION

    SUBROUTINE VALIDATE_FOR_INTEGRATION_DOMAIN(domain, bkg)
        TYPE(BACKGROUND_TYPE), INTENT(IN)::BKG
        TYPE(SPH_DOMAIN_SHAPE_TYPE),INTENT(IN)::domain
        INTEGER :: II(2)
        II=[domain%Mr1, domain%Mr2]
        CALL VALIDATE_FOR_INTEGRATION(II, bkg)
    ENDSUBROUTINE

    SUBROUTINE VALIDATE_FOR_INTEGRATION_RANGE(II, bkg)
        INTEGER, INTENT(IN) :: II(2)
        TYPE(BACKGROUND_TYPE), INTENT(IN)::BKG
        INTEGER :: I
        DO I=II(1), II(2)
            CALL VALIDATE_FOR_INTEGRATION(I, bkg)
        ENDDO
    ENDSUBROUTINE
    SUBROUTINE VALIDATE_FOR_INTEGRATION_LAYER(I, bkg)
        INTEGER, INTENT(IN) :: I
        TYPE(BACKGROUND_TYPE), INTENT(IN)::BKG
        IF ( .NOT. CHECK_LAYER_PARAMETERS(BKG%Layers(I))) &
            & CALL STOP_UNSUPPORTED(BKG%Layers(I))
    ENDSUBROUTINE

    FUNCTION CHECK_LAYER_PARAMETERS(Layer) RESULT(RES)
        TYPE (MEDIA_LAYER_TYPE), INTENT(IN)::Layer
        LOGICAL::RES
        ASSOCIATE(z=>Layer%z2, s=>Layer%s)
            RES=.TRUE.
#if check_layer_enable
            IF (MIN_N_THRESHOLD > SMALL_SN_THRESHOLD/s) THEN
                RES=.FALSE.
                RETURN
            ENDIF
            IF (ABS(z/SMALL_KRN_THRESHOLD)>    SMALL_SN_THRESHOLD/s) THEN
                RES=.FALSE.
                RETURN
            ENDIF
#endif
        END ASSOCIATE
    ENDFUNCTION   

    SUBROUTINE STOP_UNSUPPORTED(Layer)
        TYPE (MEDIA_LAYER_TYPE), INTENT(IN)::Layer
        CHARACTER(len=1024) :: message
        WRITE(message, * ) Layer%s, Layer%z2
#ifdef stop_unsupported 
        CALL LOGGER_ERROR("Unsupported combination of conductivity, period and harmonics index: "&
            &//TRIM(message))
        CALL FINALIZE_GEMMIE()
        STOP 5
#else
        CALL LOGGER_ERROR("HIGH POSSIBILITY FOR INCORRECT SOLUTION DUE LAYER THICKNESS AND WAVENUMBER : "&
            &//TRIM(message))
#endif
    ENDSUBROUTINE

    SUBROUTINE SET_FREQUENCY_AND_NORMALIZE(freq, domain, BKG)
        REAL(DP),INTENT(IN)::freq
        TYPE(SPH_DOMAIN_SHAPE_TYPE),INTENT(IN)::domain
        TYPE(BACKGROUND_TYPE), INTENT(INOUT) :: BKG

        CALL SET_MODEL_RADIUS(bkg)
        CALL SET_FREQUENCY(freq, bkg)
        CALL VALIDATE_FOR_INTEGRATION(domain, bkg)

    ENDSUBROUTINE

    SUBROUTINE SET_FREQUENCY(f, BKG)
        REAL(DP),INTENT(IN)::f
        TYPE(BACKGROUND_TYPE), INTENT(INOUT) :: BKG
        INTEGER::I
        REAL(DP) :: w
        w=R_TWO*PI*f

        IF ( .NOT. BKG%normalized)  BKG%MainSphereRadius=R_ONE

        BKG%w=w

        IF ( .NOT. ALLOCATED(BKG%Layers)) THEN
                ALLOCATE(BKG%Layers(0:BKG%Nl))
        ENDIF

        BKG%Layers(0)=CREATE_MEDIA_LAYER(R_ZERO, BKG%r(1),&
            BKG%sigma(0), BKG%eps(0), w,&
            BKG%MainSphereRadius, BKG%OUTSIDE_CONDUCTITY)

        DO I=1,BKG%Nl-1
            BKG%Layers(I)=CREATE_MEDIA_LAYER(BKG%r(I), BKG%r(I+1), &
                BKG%sigma(I), BKG%eps(I), w,&
                BKG%MainSphereRadius, BKG%OUTSIDE_CONDUCTITY)
        ENDDO

        BKG%Layers(BKG%Nl)=CREATE_MEDIA_LAYER(BKG%r(BKG%Nl), -R_ONE,&
            R_ZERO, R_ZERO, w,&
            BKG%MainSphereRadius, BKG%OUTSIDE_CONDUCTITY)
    ENDSUBROUTINE

    SUBROUTINE SET_OPTIMAL_CONDUCTIVITY_BY_DOMAIN(siga, domain_shape,  mpi, BKG)
        REAL(DP),INTENT(IN)::siga(:,:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) ::domain_shape
        TYPE(BACKGROUND_TYPE), INTENT(INOUT) :: BKG
        INTEGER :: II(2)
        II(1)=domain_shape%Mr1
        II(2)=domain_shape%Mr2
        CALL SET_OPTIMAL_CONDUCTIVITY(siga, II, domain_shape%GLOBE, mpi, BKG)
    ENDSUBROUTINE
    
    SUBROUTINE SET_OPTIMAL_CONDUCTIVITY_BY_INDICIES(siga, II, GLOBE,  mpi, BKG)
        REAL(DP),INTENT(IN)::siga(:,:,:)
        INTEGER, INTENT(IN) :: II(2)
        LOGICAL, INTENT(IN) :: GLOBE
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(BACKGROUND_TYPE), INTENT(INOUT) :: BKG
        REAL(DP) :: sig_max, sig_min
        INTEGER :: I, J
        DO I=1, SIZE(siga,1)
            J=II(1)+I-1
            sig_max=MAXVAL(siga(I,:,:))
            IF (.NOT. GLOBE)  sig_max=MAX(sig_max,BKG%sigma(J))
            IF (mpi%comm_size>1 ) CALL GET_MAX(sig_max, mpi%comm)
            sig_min=MINVAL(siga(I,:,:))
            IF (.NOT. GLOBE) sig_min=MIN(sig_min,BKG%sigma(J))
            IF (mpi%comm_size>1 ) CALL GET_MIN(sig_min, mpi%comm)
            BKG%sigma(J)=SQRT(sig_min*sig_max)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE ADD_LAYER_TO_DOMAIN1(r, Domain_shape, bkg, New_domain, New_bkg) 
        REAL(DP), INTENT(IN) :: r
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Domain_shape
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(OUT) :: New_domain
        TYPE(BACKGROUND_TYPE),  INTENT(OUT) :: New_bkg
        REAL(DP), ALLOCATABLE :: tmp_r(:) 
        New_bkg=bkg
        New_domain=Domain_shape
        CALL ADD_TO_BKG(r, New_bkg)

        CALL MERGE_RAD_GRIDS([r], Domain_shape%r, tmp_r)
        New_domain%Nr=SIZE(tmp_r)-1
        DEALLOCATE(New_domain%r)
        ALLOCATE(New_domain%r(0:New_domain%Nr))
        New_domain%r=tmp_r
        CALL ADD_TO_BKG(New_domain, New_Bkg)
        CALL SET_BKG_INDEXES(New_bkg, New_domain)
    ENDSUBROUTINE

    SUBROUTINE ADD_LAYER_TO_DOMAIN(r, Domain,  bkg, New_domain, bkg2)
        REAL(DP), INTENT(IN) :: r 
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Domain
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(OUT) :: New_domain

        TYPE(BACKGROUND_TYPE),  OPTIONAL,  INTENT(INOUT) :: bkg2
        CALL ADD_LAYERS_TO_DOMAIN([r], Domain,  bkg, New_domain)
        IF (PRESENT(bkg2)) THEN
            bkg2=bkg
            CALL ADD_TO_BKG(New_domain, Bkg2)
            CALL SET_BKG_INDEXES(Bkg2, New_domain)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE ADD_LAYERS_TO_DOMAIN(r, Domain,  bkg, New_domain)
        REAL(DP), INTENT(IN) :: r(1:) 
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Domain
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(OUT) :: New_domain
        REAL(DP), ALLOCATABLE :: r_tmp(:)
        REAL(DP) :: r_min, r_max
        INTEGER :: I_l(2)
       
        r_min=MIN(Domain%r(0), r(1))
        r_max=MAX(Domain%r(Domain%Nr), r(SIZE(r)))
        New_domain=Domain

        CALL MERGE_RAD_GRIDS(Domain%r, r, bkg%r, r_tmp)
        I_l(1) = GET_BACKGROUND_LAYER_INDEX(r_min*(R_ONE+R_ACCURACY), r_tmp)
        I_l(2) = GET_BACKGROUND_LAYER_INDEX(r_max*(R_ONE-R_ACCURACY), r_tmp)
        New_domain%Nr=I_l(2)-I_l(1)+1
        DEALLOCATE(New_domain%r)
        ALLOCATE(New_domain%r(0:New_domain%Nr))
        New_domain%r=r_tmp(I_l(1):I_l(2)+1)
    ENDSUBROUTINE


    SUBROUTINE MERGE_TWO_DOMAINS(Domain_1, Domain_2, bkg, New_domain) 
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Domain_1, Domain_2
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(OUT) :: New_domain
        CALL ADD_LAYERS_TO_DOMAIN(Domain_2%r, Domain_1, bkg, New_domain)
        New_domain%GLOBE=Domain_1%GLOBE .OR. Domain_2%GLOBE
        New_domain%PHI_TYPE=MIN(Domain_1%PHI_TYPE, Domain_2%PHI_TYPE)

    ENDSUBROUTINE


    SUBROUTINE CREATE_RADIAL_DOMAIN(Domain_shape, bkg, mpi,  Nterms, Domain)
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Domain_shape
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(MPI_STATE_TYPE),    INTENT(IN) :: mpi
        INTEGER,                 INTENT(IN) :: Nterms
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(INOUT) ::Domain

        INTEGER::I, J, Nr, N, Jn, N2(2), Nsn
        COMPLEX(DP)::ab(2), A
        REAL(DP)::s1, w
        LOGICAL :: is_zero
        Nr=Domain_shape%Nr
        Domain%Nr=Nr
        Domain%N=Nterms
        N=Nterms
        ALLOCATE(Domain%Layers(Nr))
        Nsn=MAX(N,20)
        DO I=1,Nr
            J=Domain_shape%Mr1+I-1
            IF (J<UBOUND(BKG%r,1)) THEN 
                Domain%Layers(I)%Spherical_Layer=&
                    CREATE_SPHERICAL_LAYER(BKG%r(J),BKG%r(J+1),&
                    &BKG%sigma(J), BKG%eps(J), BKG%w,N+1, BKG%MainSphereRadius)
            ELSE
                Domain%Layers(I)%Spherical_Layer=&
                    CREATE_SPHERICAL_LAYER(BKG%r(J),-R_ONE,&
                    &TINY(R_ONE), R_ONE, BKG%w,N+1, BKG%MainSphereRadius)
            ENDIF
        ENDDO

        DO I=1,Nr
            ASSOCIATE(Layer=>Domain%Layers(I))
                ALLOCATE(Layer%sn(0:Nsn))
                ALLOCATE(Layer%Kappa_j(0:N))
                ALLOCATE(Layer%Kappa_h(0:N))
                Layer%I_bkg=Domain_shape%Mr1+I-1
                ASSOCIATE(&
                        Rj1=>Layer%Spherical_Layer%Rj1,&
                        Rh1=>Layer%Spherical_Layer%Rh1,&
                        Rj2=>Layer%Spherical_Layer%Rj2,&
                        Rh2=>Layer%Spherical_Layer%Rh2,&
                        z1=>Layer%Spherical_Layer%z1,&
                        z2=>Layer%Spherical_Layer%z2,&
                        s=>Layer%Spherical_Layer%s,&
                        sn=>Layer%sn&
                        )
                    sn=R_ZERO
                    sn(0)=R_ONE
                    s1=(R_ONE-s)
                    IF (Layer%Spherical_Layer%r2> R_ZERO .AND. Layer%Spherical_Layer%r1 > R_ZERO) THEN
                        DO J=1,Nsn
                            sn(J)=sn(J-1)*s1
#ifdef trap_errorneous
                            IF (sn(J)<10*TINY(R_ONE)) EXIT
#endif
                        ENDDO
                    ENDIF
                    IF (ABS(z2)>=SQRT(TINY(R_ONE))) THEN
                        Layer%Kappa_j=C_ZERO
                        Layer%Kappa_h=C_ZERO
                        IF (Layer%Spherical_Layer%r2> R_ZERO .AND. Layer%Spherical_Layer%r1> R_ZERO ) THEN 
                            Layer%Kappa_j(0)=INIT_KAPPA_J(z2,s)
                            KAPPA_J: DO J=0,N-1
                                A=Rj1(J)/Rj2(J)*s1
                                w=(ABS(REAL(A))+ABS(AIMAG(A)))/R_TWO
                                IF ( w < TINY(R_ONE)) EXIT KAPPA_J
                                CALL MULT_ZERO(Layer%Kappa_j(J),A, Layer%Kappa_j(J+1),is_zero)
                                IF (is_zero) EXIT KAPPA_J
                            ENDDO KAPPA_J
                            Layer%Kappa_h(0)=INIT_KAPPA_H(z2,s)
                            KAPPA_H: DO J=0,N-1
                                A=Rh2(J)/Rh1(J)*s1
                                w=(ABS(REAL(A))+ABS(AIMAG(A)))/R_TWO
                                IF ( w < TINY(R_ONE)) EXIT KAPPA_H
                                CALL MULT_ZERO(Layer%Kappa_h(J),A, Layer%Kappa_h(J+1),is_zero)
                                IF (is_zero) EXIT KAPPA_H
                            ENDDO KAPPA_H
                        ENDIF
                    ELSE
                        Layer%Kappa_j=sn(0:N)
                        Layer%Kappa_h=sn(0:N)*sn(1)
                    ENDIF
                END ASSOCIATE
            END ASSOCIATE
        ENDDO

        N2=GET_SUB_ARRAY_INDEXES(Nterms, mpi)

        ALLOCATE(Domain%Layers(Nr)%a_bkg(2,N2(1):N2(2)))


        IF (Domain_shape%Mr2<UBOUND(BKG%r,1)) THEN 
            Domain%Layers(Nr)%a_bkg=CALCULATE_A_AT_LAYER(&
                BKG%Layers,Domain_shape%Mr2, N, N2)
            !CALL GATHER_ARRAY(Domain%Layers(Nr)%a_bkg, mpi)
        ELSE
            Domain%Layers(Nr)%a_bkg=-R_ONE
        ENDIF

        DO I=Nr-1,1,-1
            ALLOCATE(Domain%Layers(I)%a_bkg(2,N2(1):N2(2)))
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Jn, ab)
            !$OMP DO SCHEDULE(GUIDED)
            DO Jn=N2(1), N2(2)
                ab=Domain%Layers(I+1)%a_bkg(:,Jn)
                ab=CALCULATE_NEXT_A_VEC2(ab,Domain%Layers(I)%Spherical_Layer,&
                    Domain%Layers(I+1)%Spherical_Layer, Jn)
                Domain%Layers(I)%a_bkg(:,Jn)=ab
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
        ENDDO

        ALLOCATE(Domain%Layers(1)%b_bkg(2,N2(1):N2(2)))
        Domain%Layers(1)%b_bkg=CALCULATE_B_AT_LAYER(&
            BKG%Layers, Domain_shape%Mr1, N, N2) ! [1, N])
        DO I=2,Nr
            ALLOCATE(Domain%Layers(I)%b_bkg(2, N2(1):N2(2)))
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Jn, ab)
            !$OMP DO SCHEDULE(GUIDED)
            DO Jn=N2(1), N2(2)
                ab=Domain%Layers(I-1)%b_bkg(:,Jn)
                ab=CALCULATE_NEXT_B_VEC2(ab,Domain%Layers(I-1)%Spherical_Layer,&
                    Domain%Layers(I)%Spherical_Layer, Jn)
                Domain%Layers(I)%b_bkg(:,Jn)=ab
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE DELETE_RADIAL_OPERATOR(rad_op)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(INOUT)::rad_op
        IF (ALLOCATED(rad_op%Layers)) THEN
                DEALLOCATE(rad_op%Layers)
        ENDIF
    ENDSUBROUTINE


    PURE FUNCTION CREATE_MEDIA_LAYER(r1, r2, sigma, eps, w, Rnrm, sig0) RESULT(Layer)
        REAL(DP),INTENT(IN)::r1,r2,sigma, eps
        REAL(DP),INTENT(IN)::w, Rnrm, sig0
        TYPE(MEDIA_LAYER_TYPE) :: Layer
        Layer%r1=r1/Rnrm
        Layer%r2=r2/Rnrm
        IF (r2>R_ZERO) THEN
            Layer%s=R_ONE-r1/r2
            Layer%sigma=sigma
            Layer%eps=eps
#ifndef NO_DISPLACEMENT_CURRENTS
            Layer%c_sigma=sigma-C_IONE*w*EPS0*eps
#else
            Layer%c_sigma=CMPLX(sigma, KIND=DP)
#endif
        ELSEIF (IS_ABSOLUTE_INSULATOR) THEN
            Layer%s=R_ONE
            Layer%sigma=R_ZERO
            Layer%eps=R_ZERO
            Layer%c_sigma=C_ZERO
        ELSE
            Layer%s=R_ONE
            Layer%sigma=sig0
            Layer%eps=R_ONE
#ifndef NO_DISPLACEMENT_CURRENTS
            Layer%c_sigma=sig0-C_IONE*w*EPS0
#else
            Layer%c_sigma=CMPLX(sigma, KIND=DP)
#endif
        ENDIF
        Layer%omega=w
        Layer%iwm=C_IONE*w*MU0*Rnrm**2
        Layer%k2=C_IONE*w*MU0*Layer%c_sigma*Rnrm**2
        Layer%k=SQRT(C_IONE*w*MU0*Layer%c_sigma)*Rnrm

        Layer%z1=Layer%k*Layer%r1
        Layer%z2=Layer%k*Layer%r2
    ENDFUNCTION


    FUNCTION CREATE_SPHERICAL_LAYER(r1,r2,sigma, eps, w,N, Rnrm) RESULT(RES)
        REAL(DP),INTENT(IN) :: r1, r2, sigma, eps
        REAL(DP),INTENT(IN) :: w
        INTEGER,INTENT(IN)  :: N
        REAL(DP), INTENT(IN) :: Rnrm
        TYPE(SPHERICAL_LAYER_TYPE)::RES
        RES%r1=r1/Rnrm
        RES%r2=r2/Rnrm
        RES%s=R_ONE-r1/r2
        !-----------------------------  set some strange values ----------------!
        IF (r1<0 .OR. r2<0) RES%s=R_ONE
        IF (r2 < 0) RES%r2=-r1  
        IF (r1 < 0) RES%r1=-r2
        !----------------------------------------------------------------------!
        RES%sigma=sigma
        RES%eps=eps
        RES%omega=w
#ifndef NO_DISPLACEMENT_CURRENTS
        RES%c_sigma=sigma-C_IONE*w*EPS0*eps
#else
        RES%c_sigma=CMPLX(sigma, KIND=DP)
#endif
        RES%iwm=C_IONE*w*MU0*Rnrm**2
        RES%k2=C_IONE*w*MULT_OR_ZERO(MU0, RES%c_sigma)*Rnrm**2

        RES%k=SQRT(RES%k2)

        RES%z1=RES%k*RES%r1
        RES%z2=RES%k*RES%r2
        RES%N=N
        ALLOCATE(RES%Rj1(0:N),RES%Rh1(0:N))
        ALLOCATE(RES%Rj2(0:N),RES%Rh2(0:N))
        ALLOCATE(RES%Kappa(0:N))
        CALL PREPARE_RATIOS(RES)
    ENDFUNCTION

    SUBROUTINE PREPARE_RATIOS(Layer)
        TYPE(SPHERICAL_LAYER_TYPE), INTENT(INOUT)::Layer
        COMPLEX(DP) :: A
        REAL(DP) :: s2
        REAL(DP) ::w
        INTEGER :: I
        ASSOCIATE(  N=>Layer%N,&
                r1=>Layer%r1,&
                r2=>Layer%r2,&
                z1=>Layer%z1,&
                z2=>Layer%z2,&
                Rj1=>Layer%Rj1,Rj2=>Layer%Rj2,&
                Rh1=>Layer%Rh1,Rh2=>Layer%Rh2,&
                Kappa=>Layer%Kappa,s=>Layer%s&
                )
            Kappa=C_ZERO
            IF (r1>R_ZERO .AND. r2>R_ZERO) THEN
                Rj1=GENERATE_SP_BESSEL_RATIO_NRM(z1,N)
                Rj2=GENERATE_SP_BESSEL_RATIO_NRM(z2,N)
                Rh1=GENERATE_SP_HANKEL_RATIO_NRM(z1,N)
                Rh2=GENERATE_SP_HANKEL_RATIO_NRM(z2,N)
                Kappa(0)=INIT_KAPPA(z2,s)
                s2=(R_ONE-s)**2
                DO I=0,N-1
                    A=Rj1(I)*Rh2(I)/Rj2(I)/Rh1(I)*s2
                    w=(ABS(REAL(A))+ABS(AIMAG(A)))/R_TWO
                    IF ( w < TINY(R_ONE)) EXIT

                    !IF (KAPPA_IS_SMALL(Kappa(I),&
                    !    &TINY(R_ONE)/w))  EXIT
                    Kappa(I+1)=MULT_OR_ZERO(Kappa(I), A)
                    IF (KAPPA_IS_SMALL(Kappa(I),TINY(R_ONE)/EPSILON(R_ONE)**2)) EXIT
                ENDDO
            ELSEIF (r2<=R_ZERO) THEN
                Rj1=GENERATE_SP_BESSEL_RATIO_NRM(z1,N)
                Rh1=GENERATE_SP_HANKEL_RATIO_NRM(z1,N)
                Rj2=C_ZERO
                Rh2=C_ZERO
            ELSE
                Rj2=GENERATE_SP_BESSEL_RATIO_NRM(z2,N)
                Rh2=GENERATE_SP_HANKEL_RATIO_NRM(z2,N)
                Rj1=C_ZERO
                Rh1=C_ZERO
            ENDIF
        END ASSOCIATE
    CONTAINS
        PURE FUNCTION INIT_KAPPA(z,s) RESULT(RES)
            COMPLEX(DP),INTENT(IN)::z
            REAL(DP),INTENT(IN)::s
            COMPLEX(DP)::RES
            REAL(DP),PARAMETER::Z_ABS_THRESHOLD=ACCURACY**0.2_DP
            COMPLEX(DP)::ES, EE 
            IF (ABS(z)<Z_ABS_THRESHOLD) THEN
                RES=(z*(z*(z*(s*(s**2*((15.0_DP-6.0_DP*s)*s-10.0_DP)+1.0_DP)*z&
                    &+s**2*(s*(15.0_DP*C_IONE*s-30.0_DP*C_IONE)+15.0_DP*C_IONE))&
                    &+s*(s*(30.0_DP*s-45.0_DP)+15.0_DP))&
                    &+s*(45.0_DP*C_IONE-45.0_DP*C_IONE*s))-&
                    &45.0_DP*s+45.0_DP)/45.0_DP
            ELSE
                EE=EXP_Z(C_IONE*z*C_TWO)
                ES=EXP_Z(C_IONE*z*s*C_TWO)
                IF  (ABS(EE)<ACCURACY) THEN
                    RES=ES-EE
                ELSE
                    RES=(EE-ES)/(EE-C_ONE)
                ENDIF
            ENDIF
        ENDFUNCTION
    ENDSUBROUTINE

    PURE SUBROUTINE MULT_ZERO(x,y, RES, is_zero) !y=y*x or zero if (y*x) is small
        COMPLEX(DP), INTENT(IN)::x, y
        COMPLEX(DP), INTENT(INOUT)::RES
        LOGICAL, INTENT(OUT) :: is_zero
#ifndef __PGI
        INTEGER, PARAMETER :: EP=EXPONENT(TINY(R_ONE))-EXPONENT(EPSILON(R_ONE))-2
#else
        INTEGER, PARAMETER :: EP=-972
#endif
        REAL(DP):: TMP_X(2), TMP_Y(2), ex(2), ey(2), TMP_RES(2)
        TMP_X(1)=REAL(x, DP)
        TMP_X(2)=AIMAG(x)

        TMP_Y(1)=REAL(y, DP)
        TMP_Y(2)=AIMAG(y)
        ex=EXPONENT(TMP_X)
        ey=EXPONENT(TMP_Y)
        is_zero=.TRUE.
        TMP_RES=R_ZERO

        IF (ex(1)+ey(1)>EP) THEN
            TMP_RES(1)=TMP_X(1)*TMP_Y(1)
            is_zero=.FALSE.
        ENDIF
        IF (ex(2)+ey(2)>EP) THEN
            TMP_RES(1)=TMP_RES(1)-TMP_X(2)*TMP_Y(2)
            is_zero=.FALSE.
        ENDIF

        IF (ex(1)+ey(2)>EP) THEN
            TMP_RES(2)=TMP_X(1)*TMP_Y(2)
            is_zero=.FALSE.
        ENDIF
        IF (ex(2)+ey(1)>EP) THEN
            TMP_RES(2)=TMP_RES(2)+TMP_X(2)*TMP_Y(1)
            is_zero=.FALSE.
        ENDIF

        IF (is_zero) THEN
            RES=C_ZERO
        ELSE
            RES=CMPLX(TMP_RES(1), TMP_RES(2),DP)
        ENDIF
    ENDSUBROUTINE


    PURE FUNCTION KAPPA_IS_SMALL(Kappa,T) RESULT(RES)
        COMPLEX(DP), INTENT(IN)::Kappa
        REAL(DP), INTENT(IN):: T
        LOGICAL ::RES
        RES=.FALSE.
        IF (MAX(ABS(REAL(Kappa)),ABS(AIMAG(Kappa)))>T)&
            RETURN
        RES=.TRUE.
    ENDFUNCTION

    FUNCTION INIT_KAPPA_J(z,s) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        COMPLEX(DP)::RES
        REAL(DP),PARAMETER::Z_ABS_THRESHOLD=ACCURACY**0.2_DP
        COMPLEX(DP)::ES, ES1 
        IF (ABS(z)<Z_ABS_THRESHOLD) THEN
            RES=(z**2*(z**2*(s*(s*(s*(s*((18.0_DP-3.0_DP*s)*s-24.0_DP)-24.0_DP)+32.0_DP)+32.0_DP)*z**2+&
                s*(s*(s*(126.0_DP*s-504.0_DP)+336.0_DP)+336.0_DP))+(5040.0_DP-2520.0_DP*s)*s)+15120.0_DP)/1.512e+4_DP
        ELSE
            ES=EXP_Z(C_IONE*z*s)
            ES1=EXP_Z(C_IONE*z*(C_ONE-s))
            IF  (ABS(ES1)<SQRT(ACCURACY)) THEN
                !RES=ES*(C_ONE-(C_ONE-ES**2)*ES1**2)/(C_ONE-s)
                RES=ES/(C_ONE-s)
            ELSE
                RES=ES*(C_ONE-ES1**2)/(C_ONE-ES**2*ES1**2)/(C_ONE-s)
            ENDIF
        ENDIF
    ENDFUNCTION

    PURE FUNCTION INIT_KAPPA_H(z,s) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        COMPLEX(DP)::RES
        COMPLEX(DP)::ES 
        ES=EXP_Z(C_IONE*z*s)
        RES=(C_ONE-s)*ES
    ENDFUNCTION

    FUNCTION CALCULATE_A_AT_LAYER(Layers, l, N, M) RESULT(RES)
        TYPE(MEDIA_LAYER_TYPE),INTENT(IN)::Layers(0:)
        INTEGER,INTENT(IN)::l, N, M(2)
        COMPLEX(DP) ::RES(2,M(1):M(2))
        COMPLEX(DP) :: q(2)
        TYPE(SPHERICAL_LAYER_TYPE) :: tmp_layers(0:1)
        INTEGER  ::  J, Il, II(0:1),Nl

        ALLOCATE(tmp_layers(0)%Rj1(0:N))
        ALLOCATE(tmp_layers(0)%Rj2(0:N))
        ALLOCATE(tmp_layers(0)%Rh1(0:N))
        ALLOCATE(tmp_layers(0)%Rh2(0:N))
        ALLOCATE(tmp_layers(0)%Kappa(0:N))

        ALLOCATE(tmp_layers(1)%Rj1(0:N))
        ALLOCATE(tmp_layers(1)%Rj2(0:N))
        ALLOCATE(tmp_layers(1)%Rh1(0:N))
        ALLOCATE(tmp_layers(1)%Rh2(0:N))
        ALLOCATE(tmp_layers(1)%Kappa(0:N))

        Nl=SIZE(Layers)-1

        tmp_layers(1)=Layers(Nl)
        tmp_layers(1)%N=N
        tmp_layers(1)%Kappa=C_ZERO
        CALL PREPARE_RATIOS(tmp_layers(1))
        tmp_layers(1)%Kappa(0)=C_ONE
        RES=C_ZERO
        II=[0,1]
        DO Il=Nl-1,l,-1
            tmp_layers(II(0))=Layers(Il)
            tmp_layers(II(0))%N=N
            CALL PREPARE_RATIOS(tmp_layers(II(0)))

            DO J=M(1), M(2)
	    	q=RES(:, J)
                RES(:,J)=CALCULATE_NEXT_A(q, tmp_layers, II, Il, J)
            ENDDO

            II=1-II
        ENDDO
    ENDFUNCTION


    PURE FUNCTION CALCULATE_NEXT_A_NAIVE(a2,Layers,l,n) RESULT(RES)!a_{l+1} - > a_{l}
        INTEGER,INTENT(IN)::l,n
        COMPLEX(DP),INTENT(IN)::a2(2)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(l:l+1)
        COMPLEX(DP)::RES(2)
        INTEGER, PARAMETER::II(2)=[0,1]
        RES=CALCULATE_NEXT_A(a2,Layers,II,l,n)
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_A_VEC(a2,Layers,II,l,n) RESULT(RES)!a_{l+1} - > a_{l}
        INTEGER,INTENT(IN)::l,n
        COMPLEX(DP),INTENT(IN)::a2(2)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(0:1)
        INTEGER, INTENT(IN)::II(l:l+1)
        COMPLEX(DP)::RES(2)
        COMPLEX(DP)::sg, z2, W0
        ASSOCIATE(    r=>Layers(II(l))%r2,&
                &    sigma2=>Layers(II(l+1))%c_sigma,&
                &    sigma1=>Layers(II(l))%c_sigma,&
                &    Rj1=>Layers(II(l))%Rj2(n),&
                &    Rj2=>Layers(II(l+1))%Rj1(n),&
                &    Rh1=>Layers(II(l))%Rh2(n),&
                &    Rh2=>Layers(II(l+1))%Rh1(n),&
                &    W=>Layers(II(l+1))%Kappa(n)&
                &)
            W0=W
            CALL ZEROISE_WRT_ONE(MAXVAL(ABS(a2)),W0)
            IF (ABS(sigma2)<ABS(sigma1)) THEN
                sg=sigma2/sigma1
                z2=r*r*Layers(II(l))%k2
                RES=CALCULATE_NEXT_A_1(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,a2)
            ELSE
                sg=sigma1/sigma2
                z2=r*r*Layers(II(l+1))%k2
                RES=CALCULATE_NEXT_A_2(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,a2)
            ENDIF

        END ASSOCIATE
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_A_VEC2(a2,Layer0, Layer1, n) RESULT(RES)!a_{l+1} - > a_{l}
        INTEGER,INTENT(IN)::n
        COMPLEX(DP),INTENT(IN)::a2(2)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layer0, Layer1
        COMPLEX(DP)::RES(2)
        COMPLEX(DP)::sg, z2, W0
        ASSOCIATE(    r=>Layer0%r2,&
                &    sigma2=>Layer1%c_sigma,&
                &    sigma1=>Layer0%c_sigma,&
                &    Rj1=>Layer0%Rj2(n),&
                &    Rj2=>Layer1%Rj1(n),&
                &    Rh1=>Layer0%Rh2(n),&
                &    Rh2=>Layer1%Rh1(n),&
                &    W=>Layer1%Kappa(n)&
                &)
            W0=W
            CALL ZEROISE_WRT_ONE(MAXVAL(ABS(a2)),W0)
            IF (ABS(sigma2)<ABS(sigma1)) THEN
                sg=sigma2/sigma1
                z2=r*r*Layer0%k2
                RES=CALCULATE_NEXT_A_1(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,a2)
            ELSE
                sg=sigma1/sigma2
                z2=r*r*Layer1%k2
                RES=CALCULATE_NEXT_A_2(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,a2)
            ENDIF

        END ASSOCIATE
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_A_1(sg,z2,W,RH1,RH2,RJ1,RJ2,n,a2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::sg,z2,W,RH1,RH2,RJ1,RJ2,a2(2)
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(2)
        INTEGER :: n1
        RES(1) = ((-a2(1)*RJ2*W*sg*z2)+a2(1)*RH1*W-RH2&
            &+RH1)/((a2(1)*RJ2*W*sg-a2(1)*RJ1*W-RJ1)*z2+RH2)

        n1=n+1 
        RES(2) = ((-a2(2)*RJ2*W*sg*z2)+(((-a2(2)*W)-C_ONE)*n1+a2(2)&
            &*RH1*W+RH1)*sg+(a2(2)*W+C_ONE)*n1-RH2)/(((a2(2)*RJ2-a2(2)*RJ1)*W-RJ1)&
            &*sg*z2+(a2(2)*W+C_ONE)*n1*sg+((-a2(2)*W)-C_ONE)*n1+RH2)
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_A_2(sg,z2,W,RH1,RH2,RJ1,RJ2,n,a2) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::sg,z2,W,RH1,RH2,RJ1,RJ2,a2(2)
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(2)
        INTEGER :: n1

        RES(1) = (a2(1)*RJ2*W*z2-a2(1)*RH1*W+RH2-RH1)/(((a2(1)&
            &*RJ1*W+RJ1)*sg-a2(1)*RJ2*W)*z2-RH2)
        n1=n+1
        RES(2) = ((-a2(2)*RJ2*W*sg*z2)+((a2(2)*W+C_ONE)*n1-RH2)&
            &*sg+((-a2(2)*W)-C_ONE)*n1+a2(2)*RH1*W+RH1)/(((a2(2)*RJ2-a2(2)*RJ1)*W-RJ1)&
            &*sg*z2+(((-a2(2)*W)-C_ONE)*n1+RH2)*sg+(a2(2)*W+C_ONE)*n1)
    ENDFUNCTION



    FUNCTION CALCULATE_B_AT_LAYER(Layers,l, N, M) RESULT(RES)
        TYPE(MEDIA_LAYER_TYPE),INTENT(IN)::Layers(0:)
        INTEGER,INTENT(IN)::l, N, M(2)
        COMPLEX(DP) ::RES(2, M(1):M(2))
        COMPLEX(DP) ::q(2)
        TYPE(SPHERICAL_LAYER_TYPE) :: tmp_layers(0:1)
        INTEGER  ::  J, Il, II(0:1)

        ALLOCATE(tmp_layers(0)%Rj1(0:N))
        ALLOCATE(tmp_layers(0)%Rj2(0:N))
        ALLOCATE(tmp_layers(0)%Rh1(0:N))
        ALLOCATE(tmp_layers(0)%Rh2(0:N))
        ALLOCATE(tmp_layers(0)%Kappa(0:N))

        ALLOCATE(tmp_layers(1)%Rj1(0:N))
        ALLOCATE(tmp_layers(1)%Rj2(0:N))
        ALLOCATE(tmp_layers(1)%Rh1(0:N))
        ALLOCATE(tmp_layers(1)%Rh2(0:N))
        ALLOCATE(tmp_layers(1)%Kappa(0:N))

        tmp_layers(0)=Layers(0)
        tmp_layers(0)%N=N
        CALL PREPARE_RATIOS(tmp_layers(0))
        RES=C_ZERO
        II=[0,1]
        DO Il=1,l
            tmp_layers(II(1))=Layers(Il)
            tmp_layers(II(1))%N=N
            CALL PREPARE_RATIOS(tmp_layers(II(1)))
            DO J=M(1), M(2)
	    	q=RES(:,J)
                RES(:,J)=CALCULATE_NEXT_B(q, tmp_layers,II,Il,J)
            ENDDO
            II=1-II
        ENDDO

    ENDFUNCTION


    PURE FUNCTION CALCULATE_NEXT_B_NAIVE(b1,Layers,l,n) RESULT(RES)
        INTEGER,INTENT(IN)::l,n
        COMPLEX(DP),INTENT(IN)::b1(2)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(l-1:l)
        COMPLEX(DP)::RES(2)
        INTEGER, PARAMETER::II(2)=[0,1]
        RES=CALCULATE_NEXT_B(b1,Layers,II,l,n)
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_B_VEC(b1,Layers,II,l,n) RESULT(RES)
        INTEGER,INTENT(IN)::l,n
        COMPLEX(DP),INTENT(IN)::b1(2)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layers(0:1)
        INTEGER,INTENT(IN)::II(l-1:l)
        COMPLEX(DP)::RES(2)
        COMPLEX(DP)::sg, z2, W0
        COMPLEX(DP) :: k2, sigma2, sigma1, Rj1, Rj2, Rh1, Rh2, W
        REAL(DP) :: r
        k2=Layers(II(l))%k2 
        r=Layers(II(l))%r1 
        sigma2=Layers(II(l))%c_sigma 
        sigma1=Layers(II(l-1))%c_sigma 
        Rj1=Layers(II(l-1))%Rj2(n) 
        Rj2=Layers(II(l))%Rj1(n) 
        Rh1=Layers(II(l-1))%Rh2(n) 
        Rh2=Layers(II(l))%Rh1(n) 
        W=Layers(II(l-1))%Kappa(n)

        W0=W
        CALL ZEROISE_WRT_ONE(MAXVAL(ABS(b1)),W0)
        IF (ABS(sigma1)>ABS(sigma2)) THEN
            sg=sigma2/sigma1
            z2=r*r*Layers(II(l-1))%k2
            RES=CALCULATE_NEXT_B_1(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,b1)
        ELSE
            sg=sigma1/sigma2
            z2=r*r*Layers(II(l))%k2
            RES=CALCULATE_NEXT_B_2(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,b1)
        ENDIF
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_B_VEC2(b1,Layer0, Layer1, n) RESULT(RES)
        INTEGER,INTENT(IN)::n
        COMPLEX(DP),INTENT(IN)::b1(2)
        TYPE(SPHERICAL_LAYER_TYPE),INTENT(IN)::Layer0, Layer1
        COMPLEX(DP)::RES(2)
        COMPLEX(DP)::sg, z2, W0
        COMPLEX(DP) :: k2, sigma2, sigma1, Rj1, Rj2, Rh1, Rh2, W
        REAL(DP) :: r
        k2=Layer1%k2 
        r=Layer1%r1 
        sigma2=Layer1%c_sigma 
        sigma1=Layer0%c_sigma 
        Rj1=Layer0%Rj2(n) 
        Rj2=Layer1%Rj1(n) 
        Rh1=Layer0%Rh2(n) 
        Rh2=Layer1%Rh1(n) 
        W=Layer0%Kappa(n)

        W0=W
        CALL ZEROISE_WRT_ONE(MAXVAL(ABS(b1)),W0)
        IF (ABS(sigma1)>ABS(sigma2)) THEN
            sg=sigma2/sigma1
            z2=r*r*Layer0%k2
            RES=CALCULATE_NEXT_B_1(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,b1)
        ELSE
            sg=sigma1/sigma2
            z2=r*r*Layer1%k2
            RES=CALCULATE_NEXT_B_2(sg,z2,W0,RH1,RH2,RJ1,RJ2,n,b1)
        ENDIF
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_B_1(sg,z2,W,RH1,RH2,RJ1,RJ2,n,b1) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::sg,z2,W,RH1,RH2,RJ1,RJ2,b1(2)
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(2)
        COMPLEX(DP) :: n1

        RES(1) = (((b1(1)*RJ2*W+RJ2)*sg-RJ1)*z2-b1(1)*RH1&
            &*W)/(RJ1*z2+(b1(1)*RH1-b1(1)*RH2)*W-RH2)

        n1=n+C_ONE
        RES(2) = ((b1(2)*RJ2*W+RJ2-RJ1)*sg*z2+((b1(2)*W+C_ONE)&
            &*n1-b1(2)*RH1*W)*sg+((-b1(2)*W)-C_ONE)*n1)/(RJ1*sg*z2+(((-b1(2)*W)-C_ONE)&
            &*n1+b1(2)*RH1*W)*sg+(b1(2)*W+C_ONE)*n1-b1(2)*RH2*W-RH2)
    ENDFUNCTION

    PURE FUNCTION CALCULATE_NEXT_B_2(sg,z2,W,RH1,RH2,RJ1,RJ2,n,b1) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::sg,z2,W,RH1,RH2,RJ1,RJ2,b1(2)
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(2)
        COMPLEX(DP) :: n1
        RES(1) = (((-RJ1*sg)+b1(1)*RJ2*W+RJ2)*z2-b1(1)*RH1*W)/(RJ1&
            &*sg*z2+(b1(1)*RH1-b1(1)*RH2)*W-RH2)

        n1=n+C_ONE
        RES(2) = ((b1(2)*RJ2*W+RJ2-RJ1)*sg*z2+((-b1(2)*W)-C_ONE)&
            &*n1*sg+(b1(2)*W+C_ONE)*n1-b1(2)*RH1*W)/(RJ1*sg*z2+((b1(2)*W+C_ONE)&
            &*n1-b1(2)*RH2*W-RH2)*sg+((-b1(2)*W)-C_ONE)*n1+b1(2)*RH1*W)

    ENDFUNCTION

    FUNCTION GET_ADMITANCE_AT_LAYER_BOTTOM(Layer, n) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP) :: RES(2)
        COMPLEX(DP) :: Zj, Zh
        ASSOCIATE(&
                r=>Layer%Spherical_Layer%r1,&
                Rj1=>Layer%Spherical_Layer%Rj1(n),&
                Rh1=>Layer%Spherical_Layer%Rh1(n),&
                k2=>Layer%Spherical_Layer%k2,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                b_bkg=>Layer%b_bkg(:,n)&
                )
           Zj=GET_ADMITANCE_J(Rj1, r, k2, n)
           Zh=GET_ADMITANCE_H(Rh1, r,  n)
           RES=(Zj+b_bkg*Zh)/(C_ONE+b_bkg)
       END ASSOCIATE
    ENDFUNCTION
    FUNCTION GET_ADMITANCE_AT_PREV_LAYER_TOP(Layer, n, prev_sigma) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: prev_sigma
        COMPLEX(DP) :: RES(2)
        ASSOCIATE(&
                sigma=>Layer%Spherical_Layer%c_sigma&
                )
           RES=GET_ADMITANCE_AT_LAYER_BOTTOM(Layer, n)
           RES(2)=RES(2)*prev_sigma/sigma
       END ASSOCIATE
    ENDFUNCTION

    FUNCTION GET_ADMITANCE_AT_LAYER_TOP(Layer, n) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP) :: RES(2)
        COMPLEX(DP) :: Zj, Zh
        ASSOCIATE(&
                r=>Layer%Spherical_Layer%r2,&
                Rj2=>Layer%Spherical_Layer%Rj2(n),&
                Rh2=>Layer%Spherical_Layer%Rh2(n),&
                k2=>Layer%Spherical_Layer%k2,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                a_bkg=>Layer%a_bkg(:,n)&
                )
           Zj=GET_ADMITANCE_J(Rj2, r, k2, n)
           Zh=GET_ADMITANCE_H(Rh2, r,  n)
           RES=(Zh+a_bkg*Zj)/(C_ONE+a_bkg)
       END ASSOCIATE
    ENDFUNCTION

    FUNCTION GET_ADMITANCE_AT_NEXT_LAYER_BOTTOM(Layer, n, next_sigma) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: next_sigma
        COMPLEX(DP) :: RES(2)
        ASSOCIATE(&
                sigma=>Layer%Spherical_Layer%c_sigma&
                )
            IF (ABS(next_sigma) <10*TINY(R_ONE)) THEN
                RES=-n/Layer%Spherical_Layer%r2
            ELSE
               RES=GET_ADMITANCE_AT_LAYER_TOP(Layer, n)
               RES(2)=RES(2)*next_sigma/sigma
           ENDIF
       END ASSOCIATE
    ENDFUNCTION

    ELEMENTAL    FUNCTION GET_ADMITANCE_J(Rj, r, k2, n) RESULT(Y)
        COMPLEX(DP), INTENT(IN)::Rj, k2
        REAL(DP), INTENT(IN) :: r
        INTEGER, INTENT(IN)::n
        COMPLEX(DP):: Y
        Y = -r*k2*Rj+(n+C_ONE)/r
    ENDFUNCTION

    ELEMENTAL    FUNCTION GET_ADMITANCE_H(Rh, r, n) RESULT(Y)
        COMPLEX(DP), INTENT(IN)::Rh
        REAL(DP), INTENT(IN) :: r
        INTEGER, INTENT(IN)::n
        COMPLEX(DP):: Y
        Y = -Rh/r+(n+C_ONE)/r
    ENDFUNCTION

    FUNCTION GET_LAYER_VR(Layer) RESULT(RES)
        TYPE(SPHERICAL_LAYER_TYPE), INTENT(IN) :: Layer
        REAL(DP) :: RES
        RES=(Layer%r2**3*Layer%s*(Layer%s**2-3.0_DP*Layer%s+3.0_DP))/3e0_DP
    ENDFUNCTION

   PURE FUNCTION CONTINUE_FIELD_DOWN(Layer,n) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP) :: RES(2)
        COMPLEX(DP) :: b(2), b1(2) 
        ASSOCIATE(&
                kappa_j=>Layer%Kappa_j(n),&
                Kappa=>Layer%Spherical_Layer%Kappa(n),&
                b_bkg=>Layer%b_bkg(:,n),&
                s1=>R_ONE-Layer%Spherical_Layer%s&
                )
            b=b_bkg
            CALL ZEROISE_WRT_ONE(R_ONE, b)
            b1=b+C_ONE
            b=MULT_OR_ZERO(b_bkg,Kappa)
            CALL ZEROISE_WRT_ONE(R_ONE, b)
            b=b+C_ONE
            RES=MULT_OR_ZERO(b1/b,kappa_j)*s1
       END ASSOCIATE
    ENDFUNCTION

   PURE FUNCTION CONTINUE_FIELD_UP(Layer,n) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP) :: RES(2)
        COMPLEX(DP) :: a(2), a1(2) 
        ASSOCIATE(&
                kappa_h=>Layer%Kappa_h(n),&
                Kappa=>Layer%Spherical_Layer%Kappa(n),&
                a_bkg=>Layer%a_bkg(:,n),&
                s1=>R_ONE-Layer%Spherical_Layer%s&
                )
            a=a_bkg
            CALL ZEROISE_WRT_ONE(R_ONE, a)
            a1=a+C_ONE
            a=MULT_OR_ZERO(a_bkg,Kappa)
            CALL ZEROISE_WRT_ONE(R_ONE, a)
            a=a+C_ONE
            RES=MULT_OR_ZERO(a1/a,kappa_h)/s1
       END ASSOCIATE
    ENDFUNCTION

END MODULE  LAYERED_MEDIA_MODULE
