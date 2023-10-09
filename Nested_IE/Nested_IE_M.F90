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
    USE NIE_UTILITIES
    IMPLICIT NONE
    PRIVATE

    TYPE :: NESTED_MODEL_DATA_TYPE
        TYPE(MODEL_DOMAIN_TYPE) :: m_data
        INTEGER, ALLOCATABLE :: old_mask(:,:,:)
        TYPE( NESTED_MODEL_DATA_TYPE), POINTER :: nested(:)=>NULL()
    ENDTYPE

    INTEGER, PUBLIC, PARAMETER :: MASK_FINE=-2
    INTEGER, PUBLIC, PARAMETER :: MASK_RIM=-3

    PUBLIC :: NESTED_MODEL_DATA_TYPE
    PUBLIC :: PREPARE_INITIAL_MODELS_NIE
    PUBLIC :: SET_NEG_VAL_TO_MASK_FIX

CONTAINS

    SUBROUTINE PREPARE_INITIAL_MODELS_NIE(run_data, NIE_runs, m_tree, m_out)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(INOUT) :: m_tree
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_out
        INTEGER :: Nm
        Nm=0
        CALL SAVE_MASKS_NIE_REC(m_tree)

        CALL PREPARE_MASKS_NIE_REC(run_data, NIE_runs, m_tree, Nm)
        ALLOCATE(m_out%m(Nm), m_out%u_bnd(Nm), m_out%l_bnd(Nm))
        m_out%sigma2m=m_tree%m_data%sigma2m
        CALL PREPARE_M_VALUES_NIE_REC(m_tree, m_out)
        CALL FINALIZE_MASKS_NIE_REC(Nm, run_data, NIE_runs, m_tree)
    ENDSUBROUTINE

   RECURSIVE SUBROUTINE SAVE_MASKS_NIE_REC(m_tree)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(INOUT) :: m_tree
        INTEGER :: I
        CALL UPDATE_SIGMA(m_tree%m_data)
        CALL ALLOCATE_SAME_SHAPE(m_tree%m_data%Mask, m_tree%old_mask)
        m_tree%old_mask=m_tree%m_data%Mask
        IF (ASSOCIATED(m_tree%nested)) THEN
            DO I=1, SIZE(m_tree%nested)
                CALL SAVE_MASKS_NIE_REC(m_tree%nested(I))
            ENDDO
        ENDIF
    ENDSUBROUTINE

   RECURSIVE SUBROUTINE PREPARE_MASKS_NIE_REC(run_data, NIE_runs, m_tree, Nm)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(INOUT) :: m_tree
        INTEGER, INTENT(INOUT) :: Nm
        INTEGER :: I
        IF (ASSOCIATED(NIE_runs)) THEN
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
                CALL SET_MASK_FOR_RIM(run_data%NIE_DATA(I), NIE_runs(I)%run_data, &
                    m_tree%nested(I)%m_data%Mask)
                CALL PREPARE_MASKS_NIE_REC(NIE_runs(I)%run_data, NIE_runs(I)%NIE_runs,&
                    m_tree%nested(I), Nm)
            ENDDO
        ELSE
            CALL FINALIZE_MASK_FIX(m_tree%m_data%Mask)
            CALL INCREASE_MASK_BY_CONST(SIZE(m_tree%m_data%Mask), Nm,&
               m_tree%m_data%Mask)
            Nm=MAXVAL(m_tree%m_data%Mask)
        ENDIF
    ENDSUBROUTINE

    RECURSIVE SUBROUTINE FINALIZE_MASKS_NIE_REC(Nm, run_data, NIE_runs, m_tree)
        INTEGER, INTENT(IN) :: Nm
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE (NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(INOUT) :: m_tree
        INTEGER :: I
        IF (ASSOCIATED(NIE_runs)) THEN
            DO I=1, SIZE(NIE_runs)
                CALL FINALIZE_MASK_VAL_IN_RIM(run_data%NIE_DATA(I), NIE_runs(I)%run_data, &
                    Nm, m_tree%m_data%Mask,   m_tree%nested(I)%m_data%Mask)
                CALL FINALIZE_MASKS_NIE_REC(Nm, NIE_runs(I)%run_data, NIE_runs(I)%NIE_runs,&
                    m_tree%nested(I))
            ENDDO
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

    PURE SUBROUTINE SET_NEG_VAL_TO_MASK_FIX(N_size,  Mask)
        INTEGER, INTENT(IN) :: N_size
        INTEGER, INTENT(INOUT) :: Mask(N_size)
        INTEGER :: I
        DO I=1, N_size
            IF (Mask(I)<0) Mask(I)=MASK_FIX
        ENDDO

    ENDSUBROUTINE

   RECURSIVE SUBROUTINE PREPARE_M_VALUES_NIE_REC(m_tree, m_out)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(IN) :: m_tree
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_out
        INTEGER :: I
        IF (ASSOCIATED(m_tree%nested)) THEN
            DO I=1, SIZE(m_tree%nested)
                CALL PREPARE_M_VALUES_NIE_REC(m_tree%nested(I), m_out)
            ENDDO
        ENDIF
        CALL SET_M_VALUES(m_tree%old_mask, m_tree%m_data, m_out)
    ENDSUBROUTINE

   RECURSIVE SUBROUTINE UPDATE_SIGMA_NIE_REC(m_all, m_tree, run_data, NIE_runs)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_all
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(INOUT) :: m_tree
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
                        CALL SIGMA_TO_M(m_data%siga(Iz, Ix, Iy), m_out, Jn, m_out%m(Jn))
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SET_MASK_FOR_RIM(NIE_domain, run_data, Mask)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(INOUT) :: Mask(1:,1:,run_data%CART_Anomaly%Ny_loc(1):)
        INTEGER :: Iz, Ix, Iy
        REAL(DP) :: x, y, z
        ASSOCIATE(Anomaly=>run_data%CART_Anomaly)
            DO Iy=Anomaly%Ny_loc(1),  Anomaly%Ny_loc(2)
                y=(Iy-1)*Anomaly%dy+Anomaly%dy*R_HALF-Anomaly%Y_origin
                DO Ix=1, Anomaly%Nx
                    x=(Ix-1)*Anomaly%dx+Anomaly%dx*R_HALF-Anomaly%X_origin
                    DO Iz=1, Anomaly%Nz
                        z=SUM(Anomaly%z(Iz-1:Iz))/R_TWO
                        IF (.NOT. INSIDE_LOCAL_DOMAIN(NIE_domain,z, x, y)) THEN
                            Mask(Iz, Ix, Iy)=MASK_RIM
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_MASK_VAL_IN_RIM(NIE_domain, run_data, Nm, Mask_C, Mask_F)
        TYPE(S2S_NIE_DATA_TYPE), INTENT(IN) :: NIE_domain
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: Nm
        INTEGER, INTENT(IN) :: Mask_C(1:,1:, NIE_domain%Cart_Main_Domain%Ny_loc(1):)
        INTEGER, INTENT(INOUT) :: Mask_F(1:,1:,run_data%CART_Anomaly%Ny_loc(1):)
        INTEGER :: Iz, Ix, Iy
        INTEGER :: Jz, Jx, Jy
        REAL(DP) :: x, y, z
        ASSOCIATE(Anomaly=>run_data%CART_Anomaly)
            DO Iy=Anomaly%Ny_loc(1),  Anomaly%Ny_loc(2)
                y=(Iy-1)*Anomaly%dy+Anomaly%dy*R_HALF-Anomaly%Y_origin
                DO Ix=1, Anomaly%Nx
                    x=(Ix-1)*Anomaly%dx+Anomaly%dx*R_HALF-Anomaly%X_origin
                    DO Iz=1, Anomaly%Nz
                        z=SUM(Anomaly%z(Iz-1:Iz))/R_TWO
                        IF (.NOT. INSIDE_LOCAL_DOMAIN(NIE_domain, z, x, y)) THEN
                            Jz=Z_INDEX_IN_MAIN_DOMAIN(NIE_domain, z)
                            Jx=X_INDEX_IN_MAIN_DOMAIN(NIE_domain, x)
                            Jy=Y_INDEX_IN_MAIN_DOMAIN(NIE_domain, y)
                            IF (Mask_C(Jz, Jx, Jy) >0) THEN
                                Mask_F(Iz, Ix, Iy)=-Nm-Mask_C(Jz, Jx, Jy)
                            ELSEIF (Mask_C(Jz, Jx, Jy)==MASK_FIX) THEN
                                Mask_F(Iz, Ix, Iy)=MASK_FIX
                            ELSE
                                CALL LOGGER_ERROR("Something starnge with nestied domains!")
                                STOP 33
                            ENDIF
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

ENDMODULE
