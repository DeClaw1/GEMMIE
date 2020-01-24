
MODULE  APPLY_OPERATOR_A2A_Module

    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS

    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE OPERATORS_MODULE
    USE FFT_Module

    IMPLICIT NONE
    PRIVATE 

    INTEGER, PARAMETER :: ONE=1

    PUBLIC:: APPLY_OPERATOR_A2A
CONTAINS

    SUBROUTINE APPLY_OPERATOR_A2A(IE_OP, E_in, E_out)
        TYPE(OPERATOR_A2A), INTENT(INOUT) :: IE_OP 
        COMPLEX(DP), INTENT(IN)::E_in(IE_OP%Ns, 1:3, &
                IE_OP%Anomaly%Nphi_loc(1):IE_OP%Anomaly%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT)::E_out(IE_OP%Ns, 1:3, &
                IE_OP%Anomaly%Nphi_loc(1):IE_OP%Anomaly%Nphi_loc(2) )

        COMPLEX(DP) :: currents(IE_OP%Ns, 1:3, &
                IE_OP%Anomaly%Nphi_loc(1):IE_OP%Anomaly%Nphi_loc(2) )

        COMPLEX(DP) :: currents_fft_1(IE_OP%Ns, 1:3, 1:2, &
                IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP) :: currents_fft_2(IE_OP%Ns, 1:3, 1:2, &
                IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )

        INTEGER :: Iphi 

        CALL FIELDS_TO_CURRENTS_PRECOND(IE_OP, E_in, currents)

        CALL CURRENTS_FFT_FORWARD(IE_OP, currents, currents_fft_1)

        currents_fft_2=C_ZERO 

        DO Iphi=IE_OP%GRID_LAT%Nphi_loc(1), IE_OP%GRID_LAT%Nphi_loc(2)
            ! =================================  E_THETA ========= 

            CALL APPLY_PACKED_CMP(IE_OP,   E_THETA, E_THETA, Iphi,  &
                    currents_fft_1,  currents_fft_2)

            CALL APPLY_NOT_PACKED_CMP(IE_OP, E_PHI, E_THETA, Iphi,  &
                    currents_fft_1,  currents_fft_2)

            CALL APPLY_NOT_PACKED_CMP(IE_OP,   E_R, E_THETA, Iphi,  &
                    currents_fft_1,  currents_fft_2)

            ! =================================  E_PHI ========= 
            CALL APPLY_NOT_PACKED_CMP(IE_OP, E_THETA, E_PHI, Iphi,  &
                    currents_fft_1,  currents_fft_2)

            CALL APPLY_PACKED_CMP(IE_OP,       E_PHI, E_PHI, Iphi,  &
                    currents_fft_1,  currents_fft_2)

            CALL APPLY_NOT_PACKED_CMP(IE_OP,     E_R, E_PHI, Iphi,  &
                    currents_fft_1,  currents_fft_2)

            ! =================================  E_R ========= 
            CALL APPLY_NOT_PACKED_CMP(IE_OP, E_THETA, E_R, Iphi,  &
                    currents_fft_1,  currents_fft_2)

            CALL APPLY_NOT_PACKED_CMP(IE_OP,   E_PHI, E_R, Iphi,  &
                    currents_fft_1,  currents_fft_2)

            CALL APPLY_PACKED_CMP(IE_OP,         E_R, E_R, Iphi,  &
                    currents_fft_1,  currents_fft_2)

        ENDDO

        CALL CURRENTS_FFT_BACKWARD(IE_OP, currents_fft_2, currents)

        CALL CURRENTS_TO_FIELDS_FINALIZE(IE_OP, E_in, currents, E_out)
    ENDSUBROUTINE

    SUBROUTINE APPLY_PACKED_CMP(IE_OP,  F_cmp_in, F_cmp_out, Iphi,  current_in,  current_out)
        TYPE(OPERATOR_A2A), INTENT(IN) :: IE_OP 
        INTEGER, INTENT(IN) ::  F_cmp_in, F_cmp_out, Iphi
        COMPLEX(DP), INTENT(INOUT) :: current_in(IE_OP%Ns, 1:3, 1:2, &
                IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: current_out(IE_OP%Ns, 1:3, 1:2,  &
                IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )

        INTEGER, PARAMETER ::  CMP(3,3)=RESHAPE(&
                [ P_E_TT, - 1, - 1,           &
                & - 1, P_E_PP, - 1  , &
                & - 1, - 1, P_E_RR], [3,3])
        INTEGER :: G_cmp

        G_cmp=CMP(F_cmp_in, F_cmp_out)
        CALL SIMPLE_ZSPMV('U', IE_OP%Ns, C_ONE, &
                IE_OP%G_lin(:, Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
                current_out(:, F_cmp_out, 1, Iphi))

        CALL SIMPLE_ZSPMV('U', IE_OP%Ns, C_ONE, &
                IE_OP%G_lin(:, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
                current_out(:, F_cmp_out, 2, Iphi))
    ENDSUBROUTINE


    SUBROUTINE FIELDS_TO_CURRENTS_PRECOND(IE_OP, E_in, J_out)
        TYPE(OPERATOR_A2A), INTENT(IN) :: IE_OP 
        COMPLEX(DP), INTENT(IN) :: E_in(IE_OP%Anomaly%Nr, IE_OP%Anomaly%Ntheta, 1:3, &
                IE_OP%Anomaly%Nphi_loc(1):IE_OP%Anomaly%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT):: J_out(IE_OP%Anomaly%Nr, IE_OP%Anomaly%Ntheta, 1:3, &
                IE_OP%Anomaly%Nphi_loc(1):IE_OP%Anomaly%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        COMPLEX(DP) :: asiga, dsig, gsig
        REAL(DP) ::  S
        DO Iphi=IE_OP%Anomaly%Nphi_loc(1), IE_OP%Anomaly%Nphi_loc(2)
            DO Itheta=1, IE_OP%Anomaly%Ntheta
                DO Ir=1, IE_OP%Anomaly%Nr
                    S=R_ONE/(IE_OP%sq_v_r(Ir)*IE_OP%sq_v_lat(Itheta))

                    asiga=C_TWO*IE_OP%sq_sigb(Ir)/(IE_OP%siga(Ir, Itheta, Iphi)+CONJG(IE_OP%sigb(Ir)))
                    dsig=IE_OP%siga(Ir, Itheta, Iphi)-IE_OP%sigb(Ir)
                    gsig=dsig*asiga
                    DO K=E_THETA, E_R
                        J_out(Ir, Itheta, K, Iphi)= E_in(Ir, Itheta, K, Iphi)*gsig*S
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CURRENTS_TO_FIELDS_FINALIZE(IE_OP, E_in, J_in, E_out)
        TYPE(OPERATOR_A2A), INTENT(IN) :: IE_OP 
        COMPLEX(DP), INTENT(IN) :: E_in(IE_OP%Anomaly%Nr, IE_OP%Anomaly%Ntheta, 1:3, &
                IE_OP%Anomaly%Nphi_loc(1):IE_OP%Anomaly%Nphi_loc(2) )
        COMPLEX(DP), INTENT(IN) :: J_in(IE_OP%Anomaly%Nr, IE_OP%Anomaly%Ntheta, 1:3, &
                IE_OP%Anomaly%Nphi_loc(1):IE_OP%Anomaly%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT):: E_out(IE_OP%Anomaly%Nr, IE_OP%Anomaly%Ntheta, 1:3, &
                IE_OP%Anomaly%Nphi_loc(1):IE_OP%Anomaly%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        COMPLEX(DP) :: asiga, tmp1, tmp2
        REAL(DP) :: S
        DO Iphi=IE_OP%Anomaly%Nphi_loc(1), IE_OP%Anomaly%Nphi_loc(2)
            DO Itheta=1, IE_OP%Anomaly%Ntheta
                DO Ir=1, IE_OP%Anomaly%Nr
                    S=R_ONE/(IE_OP%sq_v_r(Ir)*IE_OP%sq_v_lat(Itheta))
                    asiga=C_TWO*IE_OP%sq_sigb(Ir)/(IE_OP%siga(Ir, Itheta, Iphi)+CONJG(IE_OP%sigb(Ir)))
                    DO K=E_THETA, E_R
                        tmp1=E_in(Ir, Itheta, K, Iphi)*asiga
                        tmp2=tmp1-J_in(Ir, Itheta, K, Iphi)*S
                        E_out(Ir, Itheta, K, Iphi)= tmp2*IE_OP%sq_sigb(Ir)
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE APPLY_NOT_PACKED_CMP(IE_OP, F_cmp_in, F_cmp_out , Iphi, current_in,  current_out)
        TYPE(OPERATOR_A2A), INTENT(IN) :: IE_OP 
        INTEGER, INTENT(IN) :: F_cmp_in, F_cmp_out, Iphi
        COMPLEX(DP), INTENT(INOUT) :: current_in(IE_OP%Ns, 1:3, 1:2, &
                IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: current_out(IE_OP%Ns, 1:3, 1:2,  &
                IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        CHARACTER(len=1), PARAMETER :: TRANS(E_THETA : E_R, E_THETA : E_R)=RESHAPE(&
                [ 'U', 'T', 'T', &
                & 'N', 'U', 'T', &
                & 'N', 'N', 'U' ],[3,3])
        COMPLEX(DP), PARAMETER :: ALPHAS(P_E_TP : P_E_PR)=[-C_ONE, -C_ONE, C_ONE]

        INTEGER, PARAMETER ::  CMP(3,3)=RESHAPE(&
                [ -1, P_E_TP, P_E_TR,           &
                & P_E_TP, - 1, P_E_PR  , &
                & P_E_TR, P_E_PR, -1], [3,3])

        CHARACTER(len=1) ::T
        INTEGER :: G_cmp
        T=TRANS(F_cmp_in, F_cmp_out)
        G_cmp=CMP(F_cmp_in, F_cmp_out)
        CALL SIMPLE_ZGEMV(T , IE_OP%Ns, C_ONE, &
                IE_OP%G_sq(:,  :, Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
                current_out(:, F_cmp_out, 1, Iphi))

        CALL SIMPLE_ZGEMV(T, IE_OP%Ns, ALPHAS(G_cmp), &
                IE_OP%G_sq(:, :, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
                current_out(:, F_cmp_out, 2, Iphi))
    ENDSUBROUTINE


    SUBROUTINE CURRENTS_FFT_FORWARD(IE_OP, j_in, j_out)
        TYPE(OPERATOR_A2A), INTENT(INOUT) :: IE_OP
        COMPLEX(DP), INTENT(INOUT) :: j_in(3*IE_OP%Ns, IE_OP%Anomaly%Nphi_loc(1):IE_OP%Anomaly%Nphi_loc(2))
        COMPLEX(DP), INTENT(INOUT) :: j_out(3*IE_OP%Ns, 1:2,&
                IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )

        LOGICAL :: ADD_ZEROS
        ADD_ZEROS= .NOT. IE_OP%Anomaly%GLOBE
        CALL CALC_FFT_REPACK(IE_OP%GRID_LAT%Nphi,j_in, IE_OP%FFT_calc,&
            FFT_FWD, ADD_ZEROS, j_out)

    ENDSUBROUTINE

    SUBROUTINE CURRENTS_FFT_BACKWARD(IE_OP, j_in, j_out)
        TYPE(OPERATOR_A2A), INTENT(INOUT) :: IE_OP 
        COMPLEX(DP), INTENT(INOUT) :: j_in(3*IE_OP%Ns, 1:2,&
                IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: j_out(3*IE_OP%Ns, IE_OP%Anomaly%Nphi_loc(1):IE_OP%Anomaly%Nphi_loc(2))
        LOGICAL ::  GET_FIRST_HALF
        GET_FIRST_HALF= .NOT. IE_OP%Anomaly%GLOBE
        CALL CALC_FFT_REPACK(IE_OP%GRID_LAT%Nphi,j_in, IE_OP%FFT_calc,&
            FFT_BWD, GET_FIRST_HALF, j_out)

    ENDSUBROUTINE

    SUBROUTINE SIMPLE_ZGEMV(TRANS, N, ALPHA, G, p_in, p_out)
        CHARACTER,INTENT(IN)::TRANS(1)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP),INTENT(IN)::ALPHA
        COMPLEX(DP),INTENT(IN)::G(N, N)
        COMPLEX(DP),INTENT(IN)::p_in(1:N)
        COMPLEX(DP),INTENT(INOUT)::p_out(1:N)

        CALL ZGEMV(TRANS, N, N, ALPHA, G, N, p_in, ONE, C_ONE, p_out, ONE)
    ENDSUBROUTINE

    SUBROUTINE SIMPLE_ZSPMV(TRANS, N, ALPHA, G, p_in, p_out)
        CHARACTER,INTENT(IN)::TRANS(1)
        INTEGER,INTENT(IN)::N
        COMPLEX(DP),INTENT(IN)::ALPHA
        COMPLEX(DP),INTENT(IN)::G((N*(N+1)/2))
        COMPLEX(DP),INTENT(IN)::p_in(1:N)
        COMPLEX(DP),INTENT(INOUT)::p_out(1:N)

        CALL ZSPMV(TRANS, N, ALPHA, G, p_in, ONE, C_ONE, p_out, ONE)
    ENDSUBROUTINE

END MODULE  APPLY_OPERATOR_A2A_Module
