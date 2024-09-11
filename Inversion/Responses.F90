MODULE RESPONSES_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE ARRAYS_UTILITIES
    USE MPI_UTILITIES_MODULE
    USE SOURCES_MODULE
    IMPLICIT NONE

    PRIVATE

    INTEGER, PARAMETER :: BND1(2,2)=RESHAPE( [1,1,1,1],[2,2])
    INTEGER, PARAMETER :: BND2(2,2)=RESHAPE( [1,1,1,2],[2,2])
    INTEGER, PARAMETER :: BND4(2,2)=RESHAPE( [1,1,2,2],[2,2])
    INTEGER, PARAMETER :: BND6(3,2)=RESHAPE( [1,1,1,2,2,2],[3,2])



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

    REAL(DP), PUBLIC, PARAMETER :: ROT_FWD=R_ONE
    REAL(DP), PUBLIC, PARAMETER :: ROT_BWD=-ROT_FWD

    INTEGER, PUBLIC,  PARAMETER :: MAX_POL_PER_RESPONSE=3

    INTEGER, PUBLIC, PARAMETER :: NESTED_DEPTH_MAX=3

    TYPE OBSERVED_RESPONSES
        INTEGER :: resp_kind=UNDEFINED_RESPONSE
        INTEGER :: I_base=INSITE_RESP   !Base station number. -1 means insite response
        REAL(DP) :: freq =-R_ONE
        REAL(DP) :: angle=R_ZERO ! rotate modelled responses to this angle to get observed ones
        COMPLEX(DP), ALLOCATABLE :: val(:,:)
        REAL(DP), ALLOCATABLE :: W(:,:) 
    ENDTYPE

    TYPE RESPONSES_TYPE
        INTEGER :: resp_kind=UNDEFINED_RESPONSE
        INTEGER :: I_base=INSITE_RESP !Base station number.
        INTEGER :: J_base_ind=-1  !index of base station in base stations array
        REAL(DP) :: freq =-R_ONE
        REAL(DP) ::  sin_rot=R_ZERO, cos_rot=R_ZERO
        COMPLEX(DP), ALLOCATABLE :: val(:,:)
        COMPLEX(DP), ALLOCATABLE :: dval_E(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: dval_H(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: dval_Eb(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: dval_Hb(:,:,:,:)
        INTEGER, ALLOCATABLE :: I_src(:) !Indexes in run_data%Sources
        COMPLEX(DP), ALLOCATABLE :: E_mod(:,:)
        COMPLEX(DP), ALLOCATABLE :: H_mod(:,:)
        !----------------------------------------------------------------------------------------!
        COMPLEX(DP), ALLOCATABLE :: Q(:,:)
        COMPLEX(DP), ALLOCATABLE :: d2val_E2(:,:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: d2val_EH(:,:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: d2val_H2(:,:,:,:,:,:)
    ENDTYPE

    TYPE STATION_TYPE
        INTEGER  :: Nst !Global station index during calculation
        REAL(DP) :: coords(3) ! x,y,z, or theta, phi, r
        INTEGER  :: grid_coords(3, NESTED_DEPTH_MAX)=-HUGE(1) !z, x, y or r, theta, phi; 
        REAL(DP), ALLOCATABLE :: interp_coeffs(:,:)
        INTEGER :: ind_NIE(1:NESTED_DEPTH_MAX)=-1
        LOGICAL :: at_proc(1:NESTED_DEPTH_MAX)=.FALSE.
        INTEGER :: N_NIE=1
        TYPE(OBSERVED_RESPONSES), ALLOCATABLE :: obs_data(:)
        TYPE(RESPONSES_TYPE), ALLOCATABLE :: modelled_data(:)
        CHARACTER(len=:), ALLOCATABLE :: st_name
        INTEGER :: N !Station number in input file
        REAL(DP), ALLOCATABLE :: D_E(:,:)
        REAL(DP), ALLOCATABLE :: DD_E(:,:)
        CHARACTER(len=:), ALLOCATABLE :: proj_cmd
        COMPLEX(DP), POINTER :: EH_tot(:, :) =>NULL() !EH_tot(EX:HZ, N_sources)
        COMPLEX(DP), POINTER :: EH_mod(:, :)!EH_mod(EX:HZ, Np*N_freq)
        COMPLEX(DP), ALLOCATABLE :: M_interp_freq(:, :)
        TYPE(MPI_STATE_TYPE) :: mpi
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
    PUBLIC :: ROTATE_FIELDS
    PUBLIC :: RESET_SOURCES
CONTAINS

    SUBROUTINE CALCULATE_RESP_AND_DER_BY_FIELDS_INSITE(E, H, RESP, add_prm) 
        COMPLEX(DP), INTENT(IN) :: E(:,:)
        COMPLEX(DP), INTENT(IN) :: H(:,:)
        TYPE (RESPONSES_TYPE), INTENT(INOUT) :: RESP
        REAL(DP), INTENT(IN) :: add_prm
        COMPLEX(DP) ::dval_u(SIZE(RESP%val,1), SIZE(RESP%val,2), 3, SIZE(RESP%dval_E,4))
        COMPLEX(DP) ::dval_v(SIZE(RESP%val,1), SIZE(RESP%val,2), 3, SIZE(RESP%dval_E,4))
        
        RESP%dval_E = C_ZERO
        RESP%dval_H = C_ZERO

        dval_u=C_ZERO
        dval_v=C_ZERO
        SELECTCASE (RESP%resp_kind)
            CASE (Tipper)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(H(3:3, 1:2), &
                    H(1:2,1:2), RESP%val, dval_u, dval_v, RESP%Q)
                RESP%dval_H(:, :, H_X:H_Y, 1:2)=dval_v(:,:,1:2,1:2)
                RESP%dval_H(:, :, H_Z:H_Z, 1:2)=dval_u(:,:,1:1,1:2)

            CASE (Impedance_Tensor, Apparent_Resistivity, Impedance_Phase)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    H(1:2,1:2), RESP%val, dval_u, dval_v, RESP%Q)

                IF(RESP%resp_kind==Apparent_Resistivity) THEN
                    CALL IMPEDANCE_TO_APPARENT_RESISTIVITY_2(RESP%val, &
                       dval_u, dval_v, RESP%freq)
                ELSEIF (RESP%resp_kind==Impedance_Phase) THEN
#ifndef _CRAYFTN
                    CALL IMPEDANCE_TO_PHASE_2(RESP%val, &
                       dval_u, dval_v, RESP%freq)
#endif
                ENDIF

                RESP%dval_E(:,:,E_X:E_Y,:)=dval_u(:,:,1:2,:)
                RESP%dval_H(:,:,H_X:H_Y,:)=dval_v(:,:,1:2,:)

            CASE (Generalized_Impedance)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2,1:3), H, &
                     RESP%val, dval_u, dval_v)

                RESP%dval_E(:,:,E_X:E_Y,:)=dval_u(:,:,1:2,:)
                RESP%dval_H(:,:,H_X:H_Y,:)=dval_v(:,:,1:2,:)

           CASE (C_response)
                !CALL CALCULATE_C_RESPONSE(H, add_prm, RESP%val, dval_u, dval_v)
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__//" AT ",__LINE__)

            CASE DEFAULT
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__//" AT ",__LINE__)
                STOP 25
        ENDSELECT

        IF (ALLOCATED(RESP%d2val_H2)) THEN
            CALL CALCULATE_RESP_SECOND_DERIVATIVES(RESP) 
        ENDIF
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
#ifdef old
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
                rho=ABS(RESP%val(J,I))**2/RESP%freq/MU0/PI/R_TWO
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
#else
    SUBROUTINE IMPEDANCE_TO_APPARENT_RESISTIVITY_2(Z, du, dv, freq)
        COMPLEX(DP), INTENT(INOUT) :: Z(:,:) 
        COMPLEX(DP), INTENT(INOUT) :: du(:,:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: dv(:,:,:,:)
        REAL(DP), INTENT(IN) :: freq
        REAL(DP) :: val(2,2)
        COMPLEX(DP) :: dE(2,2,2,2)
        COMPLEX(DP) :: dH(2,2,2,2)
        INTEGER :: I, J
        REAL(DP) :: w
        w=freq*PI*R_TWO
        val=ABS(Z)**2/w/MU0
        DO I=1,2
            DO J=1,2
                dE(:,:,J,I)=C_TWO*CONJG(Z)/w/MU0*du(:,:,J,I)
                dH(:,:,J,I)=C_TWO*CONJG(Z)/w/MU0*dv(:,:,J,I)
            ENDDO
        ENDDO

        Z=CMPLX(val, KIND=DP)
        du(:,:,1:2,1:2)=dE
        dv(:,:,1:2,1:2)=dH
    ENDSUBROUTINE


    SUBROUTINE IMPEDANCE_TO_PHASE_2(Z, du, dv, freq)
        COMPLEX(DP), INTENT(INOUT) :: Z(:,:) 
        COMPLEX(DP), INTENT(INOUT) :: du(:,:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: dv(:,:,:,:)
        REAL(DP), INTENT(IN) :: freq
        REAL(DP) :: val(2,2)
        COMPLEX(DP) :: dE(2,2,2,2)
        COMPLEX(DP) :: dH(2,2,2,2)
        INTEGER :: I, J
        REAL(DP), PARAMETER :: ABS_TH=1e-10_DP
        REAL(DP) :: rho
        val=ATAN2(AIMAG(Z), REAL(Z, DP))
        DO I=1,2
            DO J=1,2
                rho=ABS(Z(J,I))**2/freq/MU0/PI/R_TWO
                IF (rho < ABS_TH) THEN
                    Z(J,I)=PI/R_TWO
                    du(J,:I,:,:)=C_ZERO
                    dv(J,:I,:,:)=C_ZERO
                ENDIF
            ENDDO
        ENDDO

        DO I=1,2
            DO J=1,2
                dE(:,:,J,I)=-C_IONE/Z*du(:,:,J,I)
                dH(:,:,J,I)=-C_IONE/Z*dv(:,:,J,I)
            ENDDO
        ENDDO
        Z=CMPLX(val, KIND=DP)
        du=dE
        dv=dH
    ENDSUBROUTINE
#endif
    SUBROUTINE CALCULATE_RESP_AND_DER_BY_FIELDS_INTERSITE(E, H, E_b, H_b, RESP) 
        COMPLEX(DP), INTENT(IN) :: E(:,:)
        COMPLEX(DP), INTENT(IN) :: H(:,:)
        COMPLEX(DP), INTENT(IN) :: E_b(:,:)
        COMPLEX(DP), INTENT(IN) :: H_b(:,:)
        TYPE (RESPONSES_TYPE), INTENT(INOUT) :: RESP
        COMPLEX(DP) ::dval_u(SIZE(RESP%val,1), SIZE(RESP%val,2), 3, SIZE(RESP%dval_E,4))
        COMPLEX(DP) ::dval_v(SIZE(RESP%val,1), SIZE(RESP%val,2), 3, SIZE(RESP%dval_E,4))
        
        dval_u=C_ZERO
        dval_v=C_ZERO
        
        RESP%dval_E  =C_ZERO
        RESP%dval_Eb  =C_ZERO
        RESP%dval_H =C_ZERO
        RESP%dval_Hb =C_ZERO

        SELECTCASE (RESP%resp_kind)

            CASE (Intersite_Impedance_Tensor) !Magnetic fields from base site
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    H_b(1:2,1:2), RESP%val, dval_u, dval_v)

                RESP%dval_E(:,:,E_X:E_Y,:)=dval_u(:,:,1:2,:)
                RESP%dval_Hb(:,:,H_X:H_Y,:)=dval_v(:,:,1:2,:)


            CASE (Horizontal_Electric_Tensor)
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:2), &
                    E_b(1:2,1:2), RESP%val, dval_u, dval_v)
                RESP%dval_E  (:,:,E_X:E_Y, :)=dval_u(:,:,1:2,:)
                RESP%dval_Eb (:,:,E_X:E_Y, :)=dval_v(:,:,1:2,:)

            CASE (Horizontal_Magnetic_Tensor)

                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(H(1:2, 1:2), &
                    H_b(1:2,1:2), RESP%val, dval_u, dval_v)
                RESP%dval_H  (:,:,H_X:H_Y, :)=dval_u(:,:,1:2,:)
                RESP%dval_Hb (:,:,H_X:H_Y, :)=dval_v(:,:,1:2,:)
            CASE (Generalized_Impedance)

#ifndef _CRAYFTN
                CALL CALCULATE_RESPONSE_AND_DERIVATIVES(E(1:2, 1:3), &
                    H_b(1:2,1:3), RESP%val, dval_u, dval_v)
#endif
                RESP%dval_E(:,:,E_X:E_Y,:)=dval_u(:,:,1:2,:)
                RESP%dval_Hb(:,:,H_X:H_Y,:)=dval_v(:,:,1:2,:)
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


    SUBROUTINE CALCULATE_RESPONSE_AND_DERIVATIVES_N(U, V, RESP, DResp_U, DResp_V, Q0)
        COMPLEX(DP), INTENT(IN) :: U(:,:)
        COMPLEX(DP), INTENT(IN) :: V(:,:)
        COMPLEX(DP), INTENT(OUT) :: RESP(:,:)
        COMPLEX(DP), OPTIONAL, INTENT(OUT) :: DResp_U(:,:,:,:), DResp_V(:,:,:,:)
        COMPLEX(DP), OPTIONAL, ALLOCATABLE, INTENT(INOUT) :: Q0(:,:)
        COMPLEX(DP) :: R(SIZE(U,1), SIZE(U,2))
        COMPLEX(DP) :: Q(SIZE(V,2), SIZE(V,1)), S(SIZE(V,1),SIZE(V,1))
        INTEGER  :: I, J
        INTEGER :: Nu(2), Nv(2)
        Nu=SHAPE(U)
        Nv=SHAPE(V)

        R=U

        CALL CALCULATE_MATRIX_Q(U, V, Q)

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

        IF (PRESENT(Q0)) THEN
            IF (ALLOCATED(Q0)) Q0=Q
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_MATRIX_Q(U, V, Q)
        COMPLEX(DP), INTENT(IN) :: U(:,:)
        COMPLEX(DP), INTENT(IN) :: V(:,:)
        COMPLEX(DP), INTENT(OUT) :: Q(:, :)
        COMPLEX(DP) :: Q2(SIZE(V,1), SIZE(V,1)), VT(SIZE(V,2), SIZE(V,1))
        INTEGER  :: I, J
        INTEGER :: Nu(2), Nv(2)
        Nu=SHAPE(U)
        Nv=SHAPE(V)

        IF (Nv(1)==Nv(2)) THEN
            Q=INV_M(V)
        ELSE
            VT=CONJG(TRANSPOSE(V))
            Q2=MATMUL(V, VT)
            Q2=INV_M(Q2)
            Q=MATMUL(VT, Q2)
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_RESP_SEC_DER_UV(Q, D2Resp_UV)
        COMPLEX(DP), INTENT(IN) :: Q(:,:)
        COMPLEX(DP),  INTENT(OUT) :: D2Resp_UV(:,:,:,:,:,:)
        COMPLEX(DP) :: R(SIZE(D2Resp_UV,3), SIZE(Q, 1))
        COMPLEX(DP) :: S(SIZE(Q,1), SIZE(Q, 1))
        COMPLEX(DP) :: TMP(SIZE(Q,1), SIZE(Q,1))
        INTEGER  :: Ixy, Jxy, Ip, Jp
        
        D2Resp_UV=C_ZERO

        R=C_ZERO
        S=C_ZERO

        DO Jp=1, SIZE(D2Resp_UV,6)
            DO Jxy=1,SIZE(D2Resp_UV, 5)
                S(Jxy, Jp)=C_ONE
                DO Ip=1, SIZE(D2Resp_UV, 4)
                    DO Ixy=1, SIZE(D2Resp_UV, 3)
                        R(Ixy, Ip)=C_ONE
                        TMP=MATMUL(S, Q)
                        TMP=MATMUL(Q, TMP)
                        TMP=MATMUL(R, TMP)
                        D2Resp_UV(:,:,Ixy, Ip, Jxy, Jp)=-TMP
                        R(Ixy, Ip)=C_ZERO
                    ENDDO
                ENDDO
                S(Jxy, Jp)=C_ZERO
            ENDDO
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_RESP_SEC_DER_V2( Q, C, D2Resp_V2)
        COMPLEX(DP), INTENT(IN) :: Q(:,:), C(:,:)
        COMPLEX(DP),  INTENT(OUT) :: D2Resp_V2(:,:,:,:,:,:)
        COMPLEX(DP) :: S1(SIZE(Q,1), SIZE(Q,1))
        COMPLEX(DP) :: S2(SIZE(Q,1), SIZE(Q,1))
        COMPLEX(DP) :: TMP1(SIZE(Q,1), SIZE(Q,1)), TMP2(SIZE(Q,1), SIZE(Q,1))
        INTEGER  :: Ixy, Jxy, Ip, Jp
        
        D2Resp_V2=C_ZERO

        S1=C_ZERO
        S2=C_ZERO
        DO Jp=1, SIZE(D2Resp_V2,6)
            DO Jxy=1,SIZE(D2Resp_V2, 5)
                S1(Jxy, Jp)=C_ONE
                DO Ip=1, SIZE(D2Resp_V2, 4)
                    DO Ixy=1, SIZE(D2Resp_V2, 3)
                        S2(Ixy, Ip)=C_ONE
                        TMP1=MATMUL(Q, S2)
                        TMP1=MATMUL(S1, TMP1)
                        TMP2=MATMUL(Q, S1)
                        TMP2=MATMUL(S2, TMP2)
                        TMP1=TMP1+TMP2
                        TMP1=MATMUL(TMP1, Q)
                        TMP1=MATMUL(C, TMP1)
                        D2Resp_V2(:,:,Ixy, Ip, Jxy, Jp)=TMP1
                        S2(Jp, Jxy)=C_ZERO
                    ENDDO
                ENDDO
                S1(Ip, Ixy)=C_ZERO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_RESP_SECOND_DERIVATIVES(RESP) 
        TYPE (RESPONSES_TYPE), INTENT(INOUT) :: RESP
        
        RESP%d2val_E2 = C_ZERO
        RESP%d2val_EH = C_ZERO
        RESP%d2val_H2 = C_ZERO

        SELECTCASE (RESP%resp_kind)
            CASE (Tipper)

                CALL CALCULATE_RESP_SEC_DER_UV(RESP%Q, &
                   RESP%d2val_H2(:,:,H_Z:H_Z,:, H_X:H_Y,:))

                CALL CALCULATE_RESP_SEC_DER_V2(RESP%Q, RESP%val, &
                   RESP%d2val_H2(:,:,H_X:H_Y,:, H_X:H_Y,:))

            CASE (Impedance_Tensor)
                CALL CALCULATE_RESP_SEC_DER_UV(RESP%Q, &
                   RESP%d2val_EH(:,:,E_X:E_Y,:, H_X:H_Y,:))

                CALL CALCULATE_RESP_SEC_DER_V2(RESP%Q, RESP%val, &
                   RESP%d2val_H2(:,:,H_X:H_Y,:, H_X:H_Y,:))


           CASE (C_response)
                !CALL CALCULATE_C_RESPONSE(H, add_prm, RESP%val, dval_u, dval_v)
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__//" AT ",__LINE__)

            CASE DEFAULT
                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE IN "//__FILE__//" AT ",__LINE__)
                STOP 25
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE ROTATE_FIELDS(RESP, DIR, EH) 
        TYPE (RESPONSES_TYPE), INTENT(IN) :: RESP
        REAL(DP), INTENT(IN) :: DIR
        COMPLEX(DP), INTENT(INOUT) :: EH(:,:)
        COMPLEX(DP) :: Ux, Uy
        INTEGER :: I
        DO I=1, SIZE(EH,2)
            Ux= RESP%cos_rot*EH(1, I)     + RESP%sin_rot*EH(2,I)*DIR
            Uy=-RESP%sin_rot*EH(1, I)*DIR + RESP%cos_rot*EH(2,I)
            EH(1,I)=Ux
            EH(2,I)=Uy
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE RESET_SOURCES(run_data, freqs)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        REAL(DP), INTENT(IN) :: freqs(:)
        INTEGER :: Nf, Jf
        DEALLOCATE(run_data%Sources)
        Nf=SIZE(freqs)
        ALLOCATE(run_data%Sources(2*Nf))
        DO Jf=1, Nf 
            run_data%Sources(2*Jf-1)%freq=freqs(Jf)
            run_data%Sources(2*Jf-1)%src_type=MT_PX_SOURCE

            run_data%Sources(2*Jf)%freq=freqs(Jf)
            run_data%Sources(2*Jf)%src_type=MT_PY_SOURCE
        ENDDO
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
        INTEGER :: Npol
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
                        modelled%cos_rot=COS(obs%angle)
                        modelled%sin_rot=SIN(obs%angle)

                        SELECTCASE (obs%resp_kind)
                            CASE (Tipper)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%val, BND2)
                                Npol=2
                            CASE (Impedance_Tensor, &
                                    Apparent_Resistivity, Impedance_Phase)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%val, BND4)
                                Npol=2
                            CASE ( Intersite_Impedance_Tensor, &
                                    Horizontal_Electric_Tensor, Horizontal_Magnetic_Tensor)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%val, BND4)
                                Npol=2
                            CASE (Generalized_Impedance)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%val, BND6)
                                Npol=3
                            CASE (C_response)
                                CALL REALLOCATE_IF_SHAPE_DIFFERENT(modelled%val, BND1)
                                Npol=1
                            CASE DEFAULT
                                CALL PRINTF_ERR("UNSUPPORTED RESPONSE TYPE: ", obs%resp_kind)
                                CALL PRINTF_ERR("IN "//__FILE__//" AT ",__LINE__)
                                STOP 25
                        ENDSELECT

                        CALL ALLOCATE_DEH(Npol, modelled)
                        IF (run_data%inv_input%store_fields) THEN
                            ALLOCATE(modelled%E_mod(3, Npol))
                            ALLOCATE(modelled%H_mod(3, Npol))
                        ENDIF
                        CALL SET_SOURCES_INDEXES(run_data, modelled)
                    END ASSOCIATE
                ENDDO
                CALL REMOVE_RESPONSES_FOR_ABSENT_SOURCES(Stations(Ist))
            ENDIF
            IF (run_data%inv_input%use_DM) THEN
                IF (.NOT. ALLOCATED(Stations(Ist)%D_E)) THEN
                    ALLOCATE(Stations(Ist)%D_E(2 , 2))
                    Stations(Ist)%D_E = R_ZERO
                    Stations(Ist)%D_E(1, 1) = R_ONE
                    Stations(Ist)%D_E(2, 2) = R_ONE
                ENDIF
                IF (ALLOCATED(Stations(Ist)%DD_E)) DEALLOCATE(Stations(Ist)%DD_E)
                ALLOCATE(Stations(Ist)%DD_E(2 , 2))
                Stations(Ist)%DD_E = R_ZERO
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_DEH(Npol, resp)
        INTEGER, INTENT(IN) :: Npol
        TYPE(RESPONSES_TYPE), INTENT(INOUT) :: resp
        IF (ALLOCATED(resp%dval_E)) DEALLOCATE(resp%dval_E)
        IF (ALLOCATED(resp%dval_H)) DEALLOCATE(resp%dval_H)
        ALLOCATE(resp%dval_E(SIZE(resp%val,1), SIZE(resp%val,2),&
            E_X:E_Z, Npol))
        ALLOCATE(resp%dval_H(SIZE(resp%val,1), SIZE(resp%val,2),&
            H_X:H_Z, Npol))

        resp%dval_E=C_ZERO
        resp%dval_H=C_ZERO

        IF (resp%I_base/=INSITE_RESP) THEN
            IF (ALLOCATED(resp%dval_Eb)) DEALLOCATE(resp%dval_Eb)
            IF (ALLOCATED(resp%dval_Hb)) DEALLOCATE(resp%dval_Hb)
            ALLOCATE(resp%dval_Eb(SIZE(resp%val,1), SIZE(resp%val,2),&
                E_X:E_Z, Npol))
            ALLOCATE(resp%dval_Hb(SIZE(resp%val,1), SIZE(resp%val,2),&
                H_X:H_Z, Npol))

            resp%dval_Eb=C_ZERO
            resp%dval_Hb=C_ZERO
        ENDIF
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
