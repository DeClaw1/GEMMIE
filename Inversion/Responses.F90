MODULE RESPONSES_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS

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
    INTEGER, PUBLIC, PARAMETER :: Impedance_Tenzor=1
    INTEGER, PUBLIC, PARAMETER :: Tipper=2
    INTEGER, PUBLIC, PARAMETER :: Horizontal_Electric_Tenzor=3
    INTEGER, PUBLIC, PARAMETER :: Horizontal_Magnetic_Tenzor=4

    INTEGER, PUBLIC, PARAMETER :: Generalized_Impedance=5
    INTEGER, PUBLIC, PARAMETER :: Apparent_Resistivity=6
    INTEGER, PUBLIC, PARAMETER :: Impedance_Phase=7

    INTEGER, PUBLIC, PARAMETER :: C_response=-1

    INTEGER, PUBLIC, PARAMETER :: INSITE_RESP=-10

    TYPE OBSERVED_RESPONSES
        INTEGER :: resp_kind=UNDEFINED_RESPONSE
        INTEGER :: I_base=INSITE_RESP   !Base station number. -1 means insite response
        COMPLEX(DP), ALLOCATABLE :: val(:,:)
        REAL(DP), ALLOCATABLE :: W(:,:) 
        INTEGER, ALLOCATABLE :: I_src(:) !Indexes in run_data%Sources
    ENDTYPE

    TYPE RESPONSES_TYPE
        INTEGER :: resp_kind=UNDEFINED_RESPONSE
        INTEGER :: I_base=INSITE_RESP !Base station number.
        COMPLEX(DP), ALLOCATABLE :: val(:,:)
        COMPLEX(DP), ALLOCATABLE :: dval_u(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: dval_v(:,:,:,:)
        INTEGER, ALLOCATABLE :: I_src(:) !Indexes in run_data%Sources
    ENDTYPE

    INTERFACE CALCULATE_RESPONSE_AND_DERIVATIVES
        MODULE PROCEDURE CALCULATE_RESPONSE_AND_DERIVATIVES_N
        MODULE PROCEDURE  CALCULATE_RESP_AND_DER_BY_FIELDS_INSITE
        MODULE PROCEDURE  CALCULATE_RESP_AND_DER_BY_FIELDS_INTERSITE
    ENDINTERFACE

    PUBLIC :: OBSERVED_RESPONSES
    PUBLIC :: RESPONSES_TYPE, CALCULATE_RESPONSE_AND_DERIVATIVES
    PUBLIC :: PREPARE_MODELLED_RESPONSES
CONTAINS

    SUBROUTINE CALCULATE_RESP_AND_DER_BY_FIELDS_INSITE(E, H, RESP, add_prm) 
        COMPLEX(DP), INTENT(IN) :: E(:,:)
        COMPLEX(DP), INTENT(IN) :: H(:,:)
        TYPE (RESPONSES_TYPE), INTENT(INOUT) :: RESP
        REAL(DP), INTENT(IN) :: add_prm
        
        SELECTCASE (RESP%resp_kind)
            CASE (Tipper)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%val, BND2)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_u, BND2_DU)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_v, BND4_D)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(H(3:3, 1:2), &
                    H(1:2,1:2), RESP%val, RESP%dval_u, RESP%dval_v)

            CASE (Impedance_Tenzor, Apparent_Resistivity, Impedance_Phase)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%val, BND4)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_u, BND4_D)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_v, BND4_D)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    H(1:2,1:2), RESP%val, RESP%dval_u, RESP%dval_v)
                IF(RESP%resp_kind==Apparent_Resistivity) THEN
                    CALL IMPEDANCE_TO_APPARENT_RESISTIVITY(RESP, add_prm)
                ELSEIF (RESP%resp_kind==Impedance_Phase) THEN
                    CALL IMPEDANCE_TO_PHASE(RESP)
                ENDIF
            CASE (Generalized_Impedance)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%val, BND6)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_u, BND6_D)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_v, BND6_D)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2,1:3), H, &
                     RESP%val, RESP%dval_u, RESP%dval_v)
           CASE (C_response)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%val, BND1)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_u, BND1_DU)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_v, BND1_DV)
                !CALL CALCULATE_C_RESPONSE(H, add_prm, RESP%val, RESP%dval_u, RESP%dval_v)
                CALL LOGGER_ERROR("UNSUPPORTED RESPONSE TYPE")

            CASE DEFAULT
                CALL LOGGER_ERROR("UNSUPPORTED RESPONSE TYPE")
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
        val=ATAN2(AIMAG(RESP%val), REAL(RESP%val,DP))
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

            CASE (Impedance_Tenzor) !Magnetic fields from base site
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%val, BND4)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_u, BND4_D)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_v, BND4_D)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    H_b(1:2,1:2), RESP%val, RESP%dval_u, RESP%dval_v)

            CASE (Horizontal_Electric_Tenzor)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%val, BND4)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_u, BND4_D)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_v, BND4_D)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    E_b(1:2,1:2), RESP%val, RESP%dval_u, RESP%dval_v)
            CASE (Horizontal_Magnetic_Tenzor)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%val, BND4)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_u, BND4_D)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_v, BND4_D)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(H(1:2, 1:2), &
                    H_b(1:2, 1:2), RESP%val, RESP%dval_u, RESP%dval_v)

            CASE (Generalized_Impedance)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%val, BND6)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_u, BND6_D)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(RESP%dval_v, BND6_D)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2,1:3), H_b(1:3,1:3), &
                     RESP%val, RESP%dval_u, RESP%dval_v)
            CASE DEFAULT
                CALL LOGGER_ERROR("UNSUPPORTED RESPONSE TYPE")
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

    ELEMENTAL SUBROUTINE PREPARE_MODELLED_RESPONSES(obs, modelled)
        TYPE(OBSERVED_RESPONSES), INTENT(IN) :: obs
        TYPE(RESPONSES_TYPE), INTENT(INOUT) :: modelled
        modelled%resp_kind=obs%resp_kind
        modelled%I_base=obs%I_base
        ALLOCATE(modelled%I_src(SIZE(obs%I_src)))
        modelled%I_src=obs%I_src

        SELECTCASE (obs%resp_kind)
            CASE (Tipper)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%val, BND2)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%dval_u, BND2_DU)
                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%dval_v, BND4_D)

            CASE (Impedance_Tenzor, Apparent_Resistivity, Impedance_Phase, &
                    Horizontal_Electric_Tenzor, Horizontal_Magnetic_Tenzor)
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
        ENDSELECT
    ENDSUBROUTINE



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
