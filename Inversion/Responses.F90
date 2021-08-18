MODULE RESPONSES_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE ARRAYS_UTILITIES
    IMPLICIT NONE

    PRIVATE

    INTEGER, PARAMETER :: BND1(2,2)=RESHAPE( [1,1,1,1],[2,2])
    INTEGER, PARAMETER :: BND1_DU(4,2)=RESHAPE( [1,1,1,1,&
        1,1,1,1],[4,2])
    INTEGER, PARAMETER :: BND1_DV(4,2)=RESHAPE( [1,1,1,1,&
        1,1,2,1],[4,2])

    INTEGER, PARAMETER :: BND2(2,2)=RESHAPE( [1,1,1,2],[2,2])
    INTEGER, PARAMETER :: BND2_DU(4,2)=RESHAPE( [1,1,1,1,&
        1,2,1,2],[4,2])
    INTEGER, PARAMETER :: BND4(2,2)=RESHAPE( [1,1,2,2],[2,2])
    INTEGER, PARAMETER :: BND4_D(4,2)=RESHAPE( [1,1,1,1,2,2,2,2],[4,2])
    INTEGER, PARAMETER :: BND6(3,2)=RESHAPE( [1,1,1,2,2,2],[3,2])
    INTEGER, PARAMETER :: BND6_D(6,2)=RESHAPE( [1,1,1,1,1,1,&
        2,2,2,2,2,2],[6,2])



    INTEGER, PUBLIC, PARAMETER :: UNDEFINED_RESPONSE=0
    INTEGER, PUBLIC, PARAMETER :: Impedance_Tensor=1
    INTEGER, PUBLIC, PARAMETER :: Intersite_Impedance_Tensor=21
    INTEGER, PUBLIC, PARAMETER :: Tipper=2
    INTEGER, PUBLIC, PARAMETER :: Horizontal_Electric_Tensor=3
    INTEGER, PUBLIC, PARAMETER :: Horizontal_Magnetic_Tensor=4

    INTEGER, PUBLIC, PARAMETER :: Generalized_Impedance=5
    INTEGER, PUBLIC, PARAMETER :: Apparent_Resistivity=6
    INTEGER, PUBLIC, PARAMETER :: Impedance_Phase=7

    INTEGER, PUBLIC, PARAMETER :: Total_Electric_Field=8
    INTEGER, PUBLIC, PARAMETER :: Total_Magnetic_Field=9

    INTEGER, PUBLIC, PARAMETER :: C_response=33

    INTEGER, PUBLIC, PARAMETER :: INSITE_RESP=-10

    TYPE OBSERVED_RESPONSES
        INTEGER :: resp_kind=UNDEFINED_RESPONSE
        INTEGER :: I_base=INSITE_RESP   !Base station number. -1 means insite response
        REAL(DP) :: freq =-R_ONE
        COMPLEX(DP), ALLOCATABLE :: val(:,:)
        REAL(DP), ALLOCATABLE :: W(:,:) 
    ENDTYPE

    TYPE RESPONSES_TYPE
        INTEGER :: resp_kind=UNDEFINED_RESPONSE
        INTEGER :: I_base=INSITE_RESP !Base station number.
        INTEGER :: J_base_ind=-1  !index of base station in base stations array
        REAL(DP) :: freq =-R_ONE
        COMPLEX(DP), ALLOCATABLE :: val(:,:)
        COMPLEX(DP), ALLOCATABLE :: dval_u(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: dval_v(:,:,:,:)
        INTEGER, ALLOCATABLE :: I_src(:) !Indexes in run_data%Sources
    ENDTYPE

    TYPE STATION_TYPE
        INTEGER :: N !Global station  number
        REAL(DP) :: coords(3) ! x,y,z, or theta, phi, r
        INTEGER  :: grid_coords(3)=-HUGE(1) !z, x, y or r, theta, phi
        TYPE(OBSERVED_RESPONSES), ALLOCATABLE :: obs_data(:)
        TYPE(RESPONSES_TYPE), ALLOCATABLE :: modelled_data(:)
        CHARACTER(len=:), ALLOCATABLE :: st_name
    !    INTEGER :: N_base=-1   !Number in the base stations array
    ENDTYPE

    INTERFACE CALCULATE_RESPONSE_AND_DERIVATIVES
        MODULE PROCEDURE CALCULATE_RESPONSE_AND_DERIVATIVES_N
        MODULE PROCEDURE  CALCULATE_RESP_AND_DER_BY_FIELDS_INSITE
        MODULE PROCEDURE  CALCULATE_RESP_AND_DER_BY_FIELDS_INTERSITE

        MODULE PROCEDURE CALCULATE_RESP_AND_DER_BY_FIELDS_INSITE_OBS
        MODULE PROCEDURE  CALCULATE_RESP_AND_DER_BY_FIELDS_INTERSITE_OBS
    ENDINTERFACE

    PUBLIC :: OBSERVED_RESPONSES, STATION_TYPE
    PUBLIC :: RESPONSES_TYPE, CALCULATE_RESPONSE_AND_DERIVATIVES
    PUBLIC :: PREPARE_MODELLED_RESPONSES, ALLOCATE_OBSERVED_RESPONSE
    PUBLIC :: IS_INTERSITE
CONTAINS

    SUBROUTINE CALCULATE_RESP_AND_DER_BY_FIELDS_INSITE(E, H, RESP, add_prm) 
        COMPLEX(DP), INTENT(IN) :: E(:,:)
        COMPLEX(DP), INTENT(IN) :: H(:,:)
        TYPE (RESPONSES_TYPE), INTENT(INOUT) :: RESP
        REAL(DP), INTENT(IN) :: add_prm
        
        SELECTCASE (RESP%resp_kind)
            CASE (Tipper)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(H(3:3, 1:2), &
                    H(1:2,1:2), RESP%val, RESP%dval_u, RESP%dval_v)

            CASE (Impedance_Tensor, Apparent_Resistivity, Impedance_Phase)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    H(1:2,1:2), RESP%val, RESP%dval_u, RESP%dval_v)
                IF(RESP%resp_kind==Apparent_Resistivity) THEN
                    CALL IMPEDANCE_TO_APPARENT_RESISTIVITY(RESP, add_prm)
                ELSEIF (RESP%resp_kind==Impedance_Phase) THEN
                    CALL IMPEDANCE_TO_PHASE(RESP)
                ENDIF
            CASE (Generalized_Impedance)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2,1:3), H, &
                     RESP%val, RESP%dval_u, RESP%dval_v)
           CASE (C_response)
                !CALL CALCULATE_C_RESPONSE(H, add_prm, RESP%val, RESP%dval_u, RESP%dval_v)
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__//" AT ",__LINE__)

            CASE DEFAULT
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__//" AT ",__LINE__)
                STOP 25
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_RESP_AND_DER_BY_FIELDS_INSITE_OBS(E, H, RESP, add_prm) 
        COMPLEX(DP), INTENT(IN) :: E(:,:)
        COMPLEX(DP), INTENT(IN) :: H(:,:)
        TYPE (OBSERVED_RESPONSES), INTENT(INOUT) :: RESP
        REAL(DP), OPTIONAL, INTENT(IN) :: add_prm
        
        SELECTCASE (RESP%resp_kind)
            CASE (Tipper)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(H(3:3, 1:2), &
                    H(1:2,1:2), RESP%val)

            CASE (Impedance_Tensor, Apparent_Resistivity, Impedance_Phase)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    H(1:2,1:2), RESP%val)
                IF(RESP%resp_kind==Apparent_Resistivity) THEN
                    RESP%val=CMPLX(ABS(RESP%val)**2/add_prm/MU0, KIND=DP)
                ELSEIF (RESP%resp_kind==Impedance_Phase) THEN
                    RESP%val=CMPLX(ATAN2(AIMAG(RESP%val), REAL(RESP%val,DP)), KIND=DP)
                ENDIF
            CASE (Generalized_Impedance)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2,1:3), H, &
                     RESP%val)
           CASE (C_response)
                !CALL CALCULATE_C_RESPONSE(H, add_prm, RESP%val, RESP%dval_u, RESP%dval_v)
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__//" AT ",__LINE__)

            CASE DEFAULT
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__//" AT ",__LINE__)
                STOP 25
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE IMPEDANCE_TO_APPARENT_RESISTIVITY(RESP, w)
        TYPE (RESPONSES_TYPE), INTENT(INOUT) :: RESP
        REAL(DP), INTENT(IN) :: w
        REAL(DP) :: val(2,2)
        COMPLEX(DP) :: dE(2,2,2,2)
        COMPLEX(DP) :: dH(2,2,2,2)
        INTEGER :: I, J
        val=ABS(RESP%val)**2/w/MU0
        DO I=1,2
            DO J=1,2
                dE(:,:,J,I)=C_TWO*CONJG(RESP%val)/w/MU0*RESP%dval_u(:,:,J,I)
                dH(:,:,J,I)=C_TWO*CONJG(RESP%val)/w/MU0*RESP%dval_v(:,:,J,I)
            ENDDO
        ENDDO

        RESP%val=CMPLX(val, KIND=DP)
        RESP%dval_u=dE
        RESP%dval_v=dH
    ENDSUBROUTINE

    SUBROUTINE IMPEDANCE_TO_PHASE(RESP)
        TYPE (RESPONSES_TYPE), INTENT(INOUT) :: RESP
        REAL(DP) :: val(2,2)
        COMPLEX(DP) :: dE(2,2,2,2)
        COMPLEX(DP) :: dH(2,2,2,2)
        INTEGER :: I, J
        REAL(DP), PARAMETER :: ABS_TH=1e-10_DP
        REAL(DP) :: rho
        val=ATAN2(AIMAG(RESP%val), REAL(RESP%val,DP))
        DO I=1,2
            DO J=1,2
                rho=ABS(RESP%val(J,I))**2/RESP%freq/MU0/Pi/R_TWO
                IF (rho < ABS_TH) THEN
                    RESP%val(J,I)=C_ONE
                    RESP%dval_u(J,:I,:,:)=C_ZERO
                    RESP%dval_v(J,:I,:,:)=C_ZERO
                ENDIF
            ENDDO
        ENDDO
        DO I=1,2
            DO J=1,2
                dE(:,:,J,I)=-C_IONE/RESP%val*RESP%dval_u(:,:,J,I)
                dH(:,:,J,I)=-C_IONE/RESP%val*RESP%dval_v(:,:,J,I)
            ENDDO
        ENDDO
        RESP%val=CMPLX(val, KIND=DP)
        RESP%dval_u=dE
        RESP%dval_v=dH
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_RESP_AND_DER_BY_FIELDS_INTERSITE(E, H, E_b, H_b, RESP) 
        COMPLEX(DP), INTENT(IN) :: E(:,:)
        COMPLEX(DP), INTENT(IN) :: H(:,:)
        COMPLEX(DP), INTENT(IN) :: E_b(:,:)
        COMPLEX(DP), INTENT(IN) :: H_b(:,:)
        TYPE (RESPONSES_TYPE), INTENT(INOUT) :: RESP
        
        SELECTCASE (RESP%resp_kind)

            CASE (Intersite_Impedance_Tensor) !Magnetic fields from base site
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    H_b(1:2,1:2), RESP%val, RESP%dval_u, RESP%dval_v)

            CASE (Horizontal_Electric_Tensor)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    E_b(1:2,1:2), RESP%val, RESP%dval_u, RESP%dval_v)
            CASE (Horizontal_Magnetic_Tensor)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(H(1:2, 1:2), &
                    H_b(1:2, 1:2), RESP%val, RESP%dval_u, RESP%dval_v)

            CASE (Generalized_Impedance)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2,1:3), H_b(1:3,1:3), &
                     RESP%val, RESP%dval_u, RESP%dval_v)
            CASE DEFAULT
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE:  ", RESP%resp_kind)
                CALL PRINTF_ERR("IN "//__FILE__//" AT ",__LINE__)
                STOP 25
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_RESP_AND_DER_BY_FIELDS_INTERSITE_OBS(E, H, E_b, H_b, RESP) 
        COMPLEX(DP), INTENT(IN) :: E(:,:)
        COMPLEX(DP), INTENT(IN) :: H(:,:)
        COMPLEX(DP), INTENT(IN) :: E_b(:,:)
        COMPLEX(DP), INTENT(IN) :: H_b(:,:)
        TYPE (OBSERVED_RESPONSES), INTENT(INOUT) :: RESP
        
        SELECTCASE (RESP%resp_kind)

            CASE (Intersite_Impedance_Tensor) !Magnetic fields from base site
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    H_b(1:2,1:2), RESP%val)

            CASE (Horizontal_Electric_Tensor)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    E_b(1:2,1:2), RESP%val)
            CASE (Horizontal_Magnetic_Tensor)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(H(1:2, 1:2), &
                    H_b(1:2, 1:2), RESP%val)

            CASE (Generalized_Impedance)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2,1:3), H_b(1:3,1:3), &
                     RESP%val)
            CASE DEFAULT
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__//" AT ",__LINE__)
                STOP 25
        ENDSELECT
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_RESPONSE_AND_DERIVATIVES_N(U, V, RESP, DResp_U, DResp_V)
        COMPLEX(DP), INTENT(IN) :: U(:,:)
        COMPLEX(DP), INTENT(IN) :: V(:,:)
        COMPLEX(DP), INTENT(OUT) :: RESP(:,:)
        COMPLEX(DP), OPTIONAL, INTENT(OUT) :: DResp_U(:,:,:,:), DResp_V(:,:,:,:)
        COMPLEX(DP) :: R(SIZE(U,1),SIZE(U,2)), Q(SIZE(V,1), SIZE(V,2)), S(SIZE(V,1),SIZE(V,2))
        INTEGER  :: I, J
        INTEGER :: Nu(2), Nv(2)
        Nu=SHAPE(U)
        Nv=SHAPE(V)
        R=U
        S=V

        Q=INV_M(S)

        RESP=MATMUL(R,Q)

        IF (PRESENT(DResp_U)) THEN
            Dresp_U=C_ZERO

            R=C_ZERO

            DO I=1, Nu(2)
                DO J=1, Nu(1)
                    R(J, I)=C_ONE
                    DResp_U(:,:, J, I)=MATMUL(R, Q)
                    R(J, I)=C_ZERO
                ENDDO
            ENDDO
        ENDIF

        IF (PRESENT(DResp_V)) THEN
            Dresp_V=C_ZERO
            S=C_ZERO
            DO I=1, Nv(2)
                DO J=1, Nv(1)
                    S(J,I)=C_ONE
                    DResp_V(:,:, J, I)=-MATMUL(RESP, MATMUL(S,Q))
                    S(J,I)=C_ZERO
                ENDDO
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_SOURCES_INDEXES(run_data, RESP)
        TYPE (RUN_INPUT), INTENT(IN) :: run_data
        TYPE (RESPONSES_TYPE), INTENT(INOUT) :: RESP
        INTEGER :: I_src
        IF (run_data%solver%SPHERICAL) THEN
            ALLOCATE(RESP%I_src(1))
            RESP%I_src=-1
            IF (RESP%resp_kind==C_response) THEN
                DO I_src=1, SIZE(run_data%Sources)
                    IF (EQ_REALS(run_data%Sources(I_src)%freq, RESP%freq)) THEN
                        RESP%I_src(1)=I_src
                    ENDIF
                ENDDO
            ENDIF
        ELSE

            IF (RESP%resp_kind==Generalized_Impedance) THEN
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__//" AT ",__LINE__)
                STOP 25
            ENDIF

            ALLOCATE(RESP%I_src(2))
            RESP%I_src=-1
            DO I_src=1, SIZE(run_data%Sources)
                IF (EQ_REALS(run_data%Sources(I_src)%freq, RESP%freq)) THEN
                    IF (run_data%Sources(I_src)%src_type==MT_PX_SOURCE) THEN
                        RESP%I_src(1)=I_src
                    ELSEIF(run_data%Sources(I_src)%src_type==MT_PY_SOURCE) THEN
                        RESP%I_src(2)=I_src
                    ENDIF
                ENDIF
            ENDDO
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE REMOVE_RESPONSES_FOR_ABSENT_SOURCES(Station)
        TYPE (STATION_TYPE), INTENT(INOUT) :: Station
        TYPE(OBSERVED_RESPONSES), ALLOCATABLE :: obs(:)
        TYPE (RESPONSES_TYPE), ALLOCATABLE :: resp(:)
        INTEGER :: I, N, Nobs, J, Msrc
        IF (.NOT. ALLOCATED(Station%obs_data)) RETURN
        N=0
        Nobs=SIZE(Station%obs_data)
        DO I=1, Nobs 
            IF (ALL(Station%modelled_data(I)%I_src>0)) N=N+1
        ENDDO
        IF (N==Nobs) RETURN
        ALLOCATE(obs(N), resp(N))
        J=1
        Msrc=HUGE(Msrc)
        DO I=1, Nobs 
            IF (ALL(Station%modelled_data(I)%I_src>0)) THEN
                obs(J)=Station%obs_data(I)
                resp(J)=Station%modelled_data(I)
                Msrc=MIN(Msrc, MINVAL(Station%modelled_data(I)%I_src))
                J=J+1
            ENDIF
        ENDDO
        DEALLOCATE(Station%obs_data, Station%modelled_data)
        ALLOCATE(Station%obs_data(N), Station%modelled_data(N))
        Msrc=Msrc-1
        DO I=1, N
            Station%obs_data(I)=obs(I)
            Station%modelled_data(I)=resp(I)
            Station%modelled_data(I)%I_src=Station%modelled_data(I)%I_src-Msrc
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE PREPARE_MODELLED_RESPONSES(run_data, base_stations, Stations)
        TYPE (RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, ALLOCATABLE, INTENT(IN) :: base_stations(:)
        TYPE (STATION_TYPE), INTENT(INOUT) :: Stations(:)
        INTEGER :: Ist, Irp, Ib
        DO Ist=1, SIZE(Stations)
            IF (ALLOCATED(Stations(Ist)%obs_data)) THEN
                ALLOCATE(Stations(Ist)%modelled_data(SIZE(Stations(Ist)%obs_data)))
                DO Irp=1, SIZE(Stations(Ist)%obs_data)
                    ASSOCIATE(obs=>Stations(Ist)%obs_data(Irp), &
                            modelled=>Stations(Ist)%modelled_data(Irp))

                        modelled%resp_kind=obs%resp_kind
                        modelled%I_base=obs%I_base

                        IF (modelled%I_base/=INSITE_RESP) THEN
                            IF (ALLOCATED(base_stations)) THEN
                                DO Ib=1, SIZE(base_stations) 
                                    IF (modelled%I_base==base_stations(Ib)) &
                                        modelled%J_base_ind=Ib
                                ENDDO
                            ENDIF
                        ENDIF

                        modelled%freq=obs%freq
                        SELECTCASE (obs%resp_kind)
                            CASE (Tipper)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%val, BND2)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%dval_u, BND2_DU)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%dval_v, BND4_D)

                            CASE (Impedance_Tensor, Intersite_Impedance_Tensor, &
                                    Apparent_Resistivity, Impedance_Phase, &
                                    Horizontal_Electric_Tensor, Horizontal_Magnetic_Tensor)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%val, BND4)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%dval_u, BND4_D)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%dval_v, BND4_D)
                            CASE (Generalized_Impedance)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%val, BND6)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%dval_u, BND6_D)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%dval_v, BND6_D)
                            CASE (C_response)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%val, BND1)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%dval_u, BND1_DU)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%dval_v, BND1_DV)
                            CASE DEFAULT
                                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE: ", obs%resp_kind)
                                CALL PRINTF_ERR("IN "//__FILE__//" AT ",__LINE__)
                                STOP 25
                        ENDSELECT
                        CALL SET_SOURCES_INDEXES(run_data, modelled)
                    ENDASSOCIATE
                ENDDO
                CALL REMOVE_RESPONSES_FOR_ABSENT_SOURCES(Stations(Ist))
            ENDIF
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE ALLOCATE_OBSERVED_RESPONSE(obs)
        TYPE(OBSERVED_RESPONSES), INTENT(INOUT) :: obs
        SELECTCASE (obs%resp_kind)
            CASE (Tipper)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(obs%val, BND2)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(obs%W, BND2)
            CASE (Impedance_Tensor, Apparent_Resistivity, Impedance_Phase, &
                    Horizontal_Electric_Tensor, Horizontal_Magnetic_Tensor, &
                    Intersite_Impedance_Tensor)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(obs%val, BND4)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(obs%W, BND4)
            CASE (Generalized_Impedance)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(obs%val, BND6)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(obs%W, BND6)
            CASE (C_response)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(obs%val, BND1)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(obs%W, BND1)
            CASE DEFAULT
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE: ", obs%resp_kind)
                CALL PRINTF_ERR("IN "//__FILE__//" AT ",__LINE__)
                STOP 25
        ENDSELECT
    ENDSUBROUTINE

    FUNCTION IS_INTERSITE(K_resp) RESULT(RES)
        INTEGER, INTENT(IN) :: K_resp
        LOGICAL :: RES
        RES=.FALSE.

        SELECTCASE (K_resp)
            CASE (Intersite_Impedance_Tensor) 
                RES=.TRUE.
            CASE (Horizontal_Electric_Tensor)
                RES=.TRUE.
            CASE (Horizontal_Magnetic_Tensor)
                RES=.TRUE.
            CASE DEFAULT
        ENDSELECT
    ENDFUNCTION



    FUNCTION INV_M(A) RESULT(RES)
        COMPLEX(DP), INTENT(IN) ::A(:,:)
        COMPLEX(DP) :: RES(SIZE(A,1), SIZE(A,2))
        INTEGER ::N 
        N=SIZE(A,1)
        SELECTCASE (N)
            CASE (2)
                RES=INV_M_2x2(A)
            CASE (3)
                RES=INV_M_3x3(A)
            CASE (1)
                RES=INV_M_1x1(A)
            CASE DEFAULT
                CALL LOGGER_ERROR("UNSUPPORTED ARRAY SIZE")
                STOP 45
        ENDSELECT
    ENDFUNCTION 

    FUNCTION INV_M_1x1(A) RESULT(RES) 
        COMPLEX(DP), INTENT(IN) ::A(1,1)
        COMPLEX(DP) :: RES(1,1)
        RES=C_ONE/A
    ENDFUNCTION

    FUNCTION INV_M_2x2(A) RESULT(RES) 
        COMPLEX(DP), INTENT(IN) ::A(2,2)
        COMPLEX(DP) :: RES(2,2)
        COMPLEX(DP) :: D
        D=A(1,1)*A(2,2)-A(1,2)*A(2,1)
        RES(1,1)=A(2,2)
        RES(1,2)=-A(1,2)
        RES(2,1)=-A(2,1)
        RES(2,2)=A(1,1)
        RES=RES/D
    ENDFUNCTION

    FUNCTION INV_M_3x3(A) RESULT(RES) 
        COMPLEX(DP), INTENT(IN) ::A(3,3)
        COMPLEX(DP) :: RES(3,3)
        COMPLEX(DP) :: D

        D=A(1,1)*(A(2,2)*A(3,3)-A(2,3)*A(3,2))&
            -A(1,2)*(A(2,1)*A(3,3)-A(2,3)*A(3,1))&
            +A(1,3)*(A(2,1)*A(3,2)-A(2,2)*A(3,1))

        RES=RESHAPE([A(2,2)*A(3,3)-A(2,3)*A(3,2), &
            -(A(1,2)*A(3,3)-A(1,3)*A(3,2)), &
            A(1,2)*A(2,3)-A(1,3)*A(2,2), &
            -(A(2,1)*A(3,3)-A(2,3)*A(3,1)), &
            A(1,1)*A(3,3)-A(1,3)*A(3,1), &
            -(A(1,1)*A(2,3)-A(1,3)*A(2,1)), &
            A(2,1)*A(3,2)-A(2,2)*A(3,1), &
            -(A(1,1)*A(3,2)-A(1,2)*A(3,1)), &
            A(1,1)*A(2,2)-A(1,2)*A(2,1)], [3,3])

        RES=RES/D
    ENDFUNCTION
ENDMODULE
