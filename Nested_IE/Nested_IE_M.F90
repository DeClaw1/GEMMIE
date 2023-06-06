MODULE NESTED_IE_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE

    USE MPI_UTILITIES_MODULE
    USE MODEL_DATA_MODULE
    USE MASK_MODULE
    USE FIELDS_PROJECTIONS_MODULE
    USE CTL_TYPES_MODULE
    USE ARRAYS_UTILITIES
    IMPLICIT NONE
    PRIVATE

    TYPE :: NESTED_MODEL_DATA_TYPE
        TYPE(MODEL_DOMAIN_TYPE) :: m_data
        INTEGER, ALLOCATABLE :: old_mask(:,:,:)
        TYPE( NESTED_MODEL_DATA_TYPE), POINTER :: nested(:)=>NULL()
    ENDTYPE

    INTEGER, PUBLIC, PARAMETER :: MASK_FINE=-2

    PUBLIC :: NESTED_MODEL_DATA_TYPE
    PUBLIC :: PREPARE_INITIAL_MODELS_NIE
CONTAINS

    SUBROUTINE PREPARE_INITIAL_MODELS_NIE(run_data, NIE_runs, m_tree, m_out)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(INOUT) :: m_tree
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_out
        INTEGER :: Nm
        Nm=0
        CALL PREPARE_MASKS_NIE_REC(run_data, NIE_runs, m_tree, Nm)
        ALLOCATE(m_out%m(Nm), m_out%u_bnd(Nm), m_out%l_bnd(Nm))
        m_out%sigma2m=m_tree%m_data%sigma2m
        CALL PREPARE_M_VALUES_NIE_REC(run_data, NIE_runs, m_tree, m_out)

    ENDSUBROUTINE


   RECURSIVE SUBROUTINE PREPARE_MASKS_NIE_REC(run_data, NIE_runs, m_tree, Nm)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(INOUT) :: m_tree
        INTEGER, INTENT(INOUT) :: Nm
        INTEGER :: I
        CALL UPDATE_SIGMA(m_tree%m_data)
        IF (ASSOCIATED(NIE_runs)) THEN
            CALL ALLOCATE_SAME_SHAPE(m_tree%m_data%Mask, m_tree%old_mask)
            m_tree%old_mask=m_tree%m_data%Mask
            DO I=1, SIZE(NIE_runs)
                m_tree%m_data%Mask(&
                    run_data%NIE_DATA(I)%Nr_loc_dom(1):run_data%NIE_DATA(I)%Nr_loc_dom(2), &
                    run_data%NIE_DATA(I)%Ntheta_loc_dom(1):run_data%NIE_DATA(I)%Ntheta_loc_dom(2), &
                    run_data%NIE_DATA(I)%Nphi_loc_dom(1):run_data%NIE_DATA(I)%Nphi_loc_dom(2))=MASK_FINE
            ENDDO
            CALL FINALIZE_MASK_FIX(m_tree%m_data%Mask)
            CALL INCREASE_MASK_BY_CONST(SIZE(m_tree%m_data%Mask), Nm,&
               m_tree%m_data%Mask)
            Nm=MAXVAL(m_tree%m_data%Mask)
            DO I=1, SIZE(NIE_runs)
                CALL PREPARE_MASKS_NIE_REC(NIE_runs(I)%run_data, NIE_runs(I)%NIE_runs,&
                    m_tree%nested(I), Nm)
            ENDDO
        ELSE
            CALL INCREASE_MASK_BY_CONST(SIZE(m_tree%m_data%Mask), Nm,&
               m_tree%m_data%Mask)
            Nm=MAXVAL(m_tree%m_data%Mask)
        ENDIF
    ENDSUBROUTINE

    PURE SUBROUTINE INCREASE_MASK_BY_CONST(N_size, Ninc, Mask)
        INTEGER, INTENT(IN) :: N_size
        INTEGER, INTENT(IN)  :: Ninc
        INTEGER, INTENT(INOUT) :: Mask(N_size)
        INTEGER :: I
        DO I=1, N_size
            IF (Mask(I)>0) Mask(I)=Mask(I)+Ninc
        ENDDO

    ENDSUBROUTINE


   RECURSIVE SUBROUTINE PREPARE_M_VALUES_NIE_REC(run_data, NIE_runs, m_tree, m_out)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE (NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(IN) :: m_tree
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_out
        INTEGER :: Ix, Iy, Iz
        INTEGER :: I
        IF (ASSOCIATED(NIE_runs)) THEN
            DO I=1, SIZE(NIE_runs)
                CALL PREPARE_M_VALUES_NIE_REC(NIE_runs(I)%run_data, NIE_runs(I)%NIE_runs,&
                    m_tree%nested(I), m_out)
            ENDDO
        ENDIF
        CALL SET_M_VALUES(m_tree%old_mask, m_tree%m_data, m_out)
    ENDSUBROUTINE

   RECURSIVE SUBROUTINE UPDATE_SIGMA_NIE_REC(m_all, m_tree, run_data, NIE_runs)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_all
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(INOUT) :: m_tree
        INTEGER :: Ix, Iy, Iz
        INTEGER :: I
        CALL UPDATE_SIGMA(m_all, m_tree%m_data)
        run_data%siga=m_tree%m_data%siga
        IF (ASSOCIATED(NIE_runs)) THEN
            DO I=1, SIZE(NIE_runs)
                CALL UPDATE_SIGMA_NIE_REC(m_all, m_tree%nested(I), &
                    NIE_runs(I)%run_data, NIE_runs(I)%NIE_runs)
                CALL PROJECT_CONDUCTIVITY_CART_TO_CART(NIE_runs(I)%run_data%CART_Anomaly, &
                    NIE_runs(I)%run_data%siga, run_data%CART_Anomaly, run_data%siga)
            ENDDO
        ENDIF
        m_all%sigma_min_max(1)=MIN(&
            m_tree%m_data%sigma_min_max(1), &
            m_all%sigma_min_max(1))

        m_all%sigma_min_max(2)=MAX(&
            m_tree%m_data%sigma_min_max(2), &
            m_all%sigma_min_max(2))
    ENDSUBROUTINE

    SUBROUTINE SET_M_VALUES(old_mask, m_data, m_out)
        INTEGER, INTENT(IN) :: old_mask(:,:,:)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_out
        INTEGER ::  Jn, Jo
        INTEGER ::  Iz, Ix, Iy
        DO Iy=1, SIZE(old_mask,3)
            DO Ix=1, SIZE(old_mask,2)
                DO Iz=1, SIZE(old_mask, 1)
                    Jn=m_data%Mask(Iz, Ix, Iy)
                    Jo=old_mask(Iz, Ix, Iy)
                    IF (Jn>0) THEN
                        m_out%u_bnd(Jn)=m_data%u_bnd(Jo)
                        m_out%l_bnd(Jn)=m_data%l_bnd(Jo)
                        m_out%m(Jn)=SIGMA_TO_M(m_data%siga(Iz, Ix, Iy), m_out, Jn)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
ENDMODULE
