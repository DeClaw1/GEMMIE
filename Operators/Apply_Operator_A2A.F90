
MODULE  APPLY_OPERATOR_A2A_Module

    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS

    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE A2A_OPERATOR_MODULE
    USE INTEGRAL_OPERATORS_MODULE

    USE IO_UTILITIES
    IMPLICIT NONE
    PRIVATE 

    INTEGER, PARAMETER :: ONE=1

    INTEGER :: counter=0

    PUBLIC:: APPLY_OPERATOR_A2A
CONTAINS
!#define only_lat
    SUBROUTINE APPLY_OPERATOR_A2A(A2A_OP, E_in, E_out, NO_PRECOND)
        TYPE(OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP), INTENT(IN)::E_in(A2A_OP%Ns, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT)::E_out(A2A_OP%Ns, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )

        LOGICAL, OPTIONAL, INTENT(IN) :: NO_PRECOND
        COMPLEX(DP) :: currents(A2A_OP%Ns, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: currents_fft_1(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP) :: currents_fft_2(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        IF (.NOT. PRESENT(NO_PRECOND)) THEN
            CALL FIELDS_TO_CURRENTS_PRECOND(A2A_OP, E_in, currents)
        ELSE
            IF (NO_PRECOND) THEN 
                CALL FIELDS_TO_CURRENTS_NO_PRECOND(A2A_OP, E_in, currents)
            ELSE
                CALL FIELDS_TO_CURRENTS_PRECOND(A2A_OP, E_in, currents)
            ENDIF
        ENDIF

        CALL FFT_CURRENTS_FORWARD(A2A_OP%IE_OP , currents, currents_fft_1)

        currents_fft_2=C_ZERO
        IF (A2A_OP%USE_ONLY_LATERAL_PART) THEN
            CALL APPLY_FOR_SINGLE_PHI_ONLY_LAT(A2A_OP,currents_fft_1,  currents_fft_2)
        ELSE
            CALL APPLY_FOR_SINGLE_PHI_FULL_3D(A2A_OP,currents_fft_1,  currents_fft_2)
        ENDIF

        CALL FFT_CURRENTS_BACKWARD(A2A_OP%IE_OP, currents_fft_2, currents)


        IF (.NOT. PRESENT(NO_PRECOND)) THEN
            CALL CURRENTS_TO_FIELDS_FINALIZE_PRECOND(A2A_OP, E_in, currents, E_out)
        ELSE
            IF (NO_PRECOND) THEN 
                CALL CURRENTS_TO_FIELDS_FINALIZE_NO_PRECOND(A2A_OP, E_in, currents, E_out)
            ELSE
                CALL CURRENTS_TO_FIELDS_FINALIZE_PRECOND(A2A_OP, E_in, currents, E_out)
            ENDIF
        ENDIF
#define phi_pos 600
#ifdef phi_pos
        IF (A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1) <=phi_pos .AND.&
            phi_pos <= A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2)) THEN
            counter=counter+1
            PRINT*, counter, ABS(E_in(1, E_THETA,phi_pos)/E_in(A2A_OP%Ns, E_THETA, phi_pos)+1), &
                ABS(E_in(1, E_PHI, phi_pos)/E_in(A2A_OP%Ns, E_PHI, phi_pos)-1)
            PRINT*, counter, ABS(E_out(1, E_THETA,phi_pos)/E_out(A2A_OP%Ns, E_THETA, phi_pos)+1), &
                ABS(E_out(1, E_PHI, phi_pos)/E_out(A2A_OP%Ns, E_PHI, phi_pos)-1)

        ENDIF
#endif

    ENDSUBROUTINE


    SUBROUTINE APPLY_FOR_SINGLE_PHI_ONLY_LAT(A2A_OP, currents_fft_1, currents_fft_2)
        TYPE(OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP),INTENT(IN) :: currents_fft_1(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: currents_fft_2(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        INTEGER :: Iphi

        ASSOCIATE(Nphi_loc=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc)
            DO Iphi=Nphi_loc(1), Nphi_loc(2)
                ! =================================  E_THETA ========= 
                CALL APPLY_PACKED_CMP(A2A_OP,   E_THETA, E_THETA, Iphi,  &
                    currents_fft_1,  currents_fft_2)

                CALL APPLY_NOT_PACKED_CMP(A2A_OP, E_PHI, E_THETA, Iphi,  &
                    currents_fft_1,  currents_fft_2)
                ! =================================  E_PHI ========= 
                CALL APPLY_NOT_PACKED_CMP(A2A_OP, E_THETA, E_PHI, Iphi,  &
                    currents_fft_1,  currents_fft_2)

                CALL APPLY_PACKED_CMP(A2A_OP,       E_PHI, E_PHI, Iphi,  &
                    currents_fft_1,  currents_fft_2)
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE APPLY_FOR_SINGLE_PHI_FULL_3D(A2A_OP, currents_fft_1, currents_fft_2)
        TYPE(OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP),INTENT(IN) :: currents_fft_1(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: currents_fft_2(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        INTEGER :: Iphi
        ASSOCIATE(Nphi_loc=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc)
            DO Iphi=Nphi_loc(1), Nphi_loc(2)
                ! =================================  E_THETA ========= 
                CALL APPLY_PACKED_CMP(A2A_OP,   E_THETA, E_THETA, Iphi,  &
                    currents_fft_1,  currents_fft_2)

                CALL APPLY_NOT_PACKED_CMP(A2A_OP, E_PHI, E_THETA, Iphi,  &
                    currents_fft_1,  currents_fft_2)

                CALL APPLY_NOT_PACKED_CMP(A2A_OP,   E_R, E_THETA, Iphi,  &
                    currents_fft_1,  currents_fft_2)
                ! =================================  E_PHI ========= 
                CALL APPLY_NOT_PACKED_CMP(A2A_OP, E_THETA, E_PHI, Iphi,  &
                    currents_fft_1,  currents_fft_2)

                CALL APPLY_PACKED_CMP(A2A_OP,       E_PHI, E_PHI, Iphi,  &
                    currents_fft_1,  currents_fft_2)

                CALL APPLY_NOT_PACKED_CMP(A2A_OP,     E_R, E_PHI, Iphi,  &
                    currents_fft_1,  currents_fft_2)

                ! =================================  E_R ========= 
                CALL APPLY_NOT_PACKED_CMP(A2A_OP, E_THETA, E_R, Iphi,  &
                    currents_fft_1,  currents_fft_2)
                CALL APPLY_NOT_PACKED_CMP(A2A_OP,   E_PHI, E_R, Iphi,  &
                    currents_fft_1,  currents_fft_2)

                CALL APPLY_PACKED_CMP(A2A_OP,         E_R, E_R, Iphi,  &
                    currents_fft_1,  currents_fft_2)
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE APPLY_PACKED_CMP(A2A_OP,  F_cmp_in, F_cmp_out, Iphi,  current_in,  current_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        INTEGER, INTENT(IN) ::  F_cmp_in, F_cmp_out, Iphi
        COMPLEX(DP), INTENT(IN) :: current_in(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: current_out(A2A_OP%Ns, 1:3, 1:2,  &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        INTEGER, PARAMETER ::  CMP(3,3)=RESHAPE(&
            [ P_A2A_TT, - 1, - 1,           &
            & - 1, P_A2A_PP, - 1  , &
            & - 1, - 1, P_A2A_RR], [3,3])
        INTEGER :: G_cmp
        CHARACTER(len=1), PARAMETER :: T='U'

        G_cmp=CMP(F_cmp_in, F_cmp_out)
        CALL SIMPLE_ZSPMV(T, A2A_OP%Ns, C_ONE, &
            A2A_OP%G_lin(:, Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
            current_out(:, F_cmp_out, 1, Iphi))

        CALL SIMPLE_ZSPMV(T, A2A_OP%Ns, C_ONE, &
            A2A_OP%G_lin(:, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
            current_out(:, F_cmp_out, 2, Iphi))
    ENDSUBROUTINE


    SUBROUTINE FIELDS_TO_CURRENTS_PRECOND(A2A_OP, E_in, J_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: E_in(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT):: J_out(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        COMPLEX(DP) :: asiga, dsig, gsig, sigb
        REAL(DP) ::  S
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        S=R_ONE/(A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta))
                        sigb=A2A_OP%IE_OP%rad_op%Layers(Ir)%Spherical_Layer%c_sigma

                        asiga=C_TWO*A2A_OP%sq_sigb(Ir)/(A2A_OP%siga(Ir, Itheta, Iphi)+CONJG(sigb))
                        dsig=A2A_OP%siga(Ir, Itheta, Iphi)-sigb
#ifndef not_use_cie
                        gsig=dsig*asiga
#else
                        gsig=dsig
#endif
                        DO K=E_THETA, E_R
                            J_out(Ir, Itheta, K, Iphi)= E_in(Ir, Itheta, K, Iphi)*gsig*S
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CURRENTS_TO_FIELDS_FINALIZE_PRECOND(A2A_OP, E_in, J_in, E_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: E_in(A2A_OP%IE_OP%Domain%Nr,A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(IN) :: J_in(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT):: E_out(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        COMPLEX(DP) :: asiga, tmp1, tmp2
        REAL(DP) :: S
        COMPLEX(DP) :: sigb
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        S=R_ONE/(A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta))
                        sigb=A2A_OP%IE_OP%rad_op%Layers(Ir)%Spherical_Layer%c_sigma
                        asiga=C_TWO*A2A_OP%sq_sigb(Ir)/(A2A_OP%siga(Ir, Itheta, Iphi)+CONJG(sigb))
                        DO K=E_THETA, E_R
#ifndef not_use_cie
                            tmp1=E_in(Ir, Itheta, K, Iphi)*asiga
                            tmp2=tmp1-J_in(Ir, Itheta, K, Iphi)*S
                            E_out(Ir, Itheta, K, Iphi)= tmp2*A2A_OP%sq_sigb(Ir)
#else
                            tmp1=E_in(Ir, Itheta, K, Iphi)
                            tmp2=tmp1-J_in(Ir, Itheta, K, Iphi)*S
                            E_out(Ir, Itheta, K, Iphi)= tmp2
#endif
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FIELDS_TO_CURRENTS_NO_PRECOND(A2A_OP, E_in, J_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: E_in(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT):: J_out(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        REAL(DP) ::  S
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        S=R_ONE!/(A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta))

                        DO K=E_THETA, E_R
                            J_out(Ir, Itheta, K, Iphi)= E_in(Ir, Itheta, K, Iphi)*S
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CURRENTS_TO_FIELDS_FINALIZE_NO_PRECOND(A2A_OP, E_in, J_in, E_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: E_in(A2A_OP%IE_OP%Domain%Nr,A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(IN) :: J_in(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT):: E_out(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        COMPLEX(DP) ::  tmp2
        REAL(DP) :: S
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        S=R_ONE/(A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta))**2
                        DO K=E_THETA, E_R
                            E_out(Ir, Itheta, K, Iphi)=&
                            J_in(Ir, Itheta, K, Iphi)*S
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE APPLY_NOT_PACKED_CMP(A2A_OP, F_cmp_in, F_cmp_out , Iphi, current_in,  current_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        INTEGER, INTENT(IN) :: F_cmp_in, F_cmp_out, Iphi
        COMPLEX(DP), INTENT(IN) :: current_in(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: current_out(A2A_OP%Ns, 1:3, 1:2,  &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        CHARACTER(len=1), PARAMETER :: TRANS(E_THETA : E_R, E_THETA : E_R)=RESHAPE(&
            [ 'U', 'N', 'N', &
            & 'T', 'U', 'N', &
            & 'T', 'T', 'U' ],[3,3])

        COMPLEX(DP), PARAMETER :: PHI_ALPHAS(P_A2A_TP : P_A2A_PR)=[-C_ONE, C_ONE, -C_ONE]

        INTEGER, PARAMETER ::  CMP(3,3)=RESHAPE(&
            [ -1,       P_A2A_TP, P_A2A_TR,           &
            & P_A2A_TP, - 1,      P_A2A_PR  , &
            & P_A2A_TR, P_A2A_PR, -1], [3,3])

        COMPLEX(DP), PARAMETER ::  THETA_ALPHAS(3,3)=RESHAPE(&
            [  C_ZERO, C_ONE,  -C_ONE,           &
            &  -C_ONE, C_ZERO, -C_ONE, &
            &  C_ONE, C_ONE,  C_ZERO], [3,3])
        CHARACTER(len=1) ::T
        INTEGER :: G_cmp
        COMPLEX(DP) :: ALPHA
        T=TRANS(F_cmp_out, F_cmp_in)
        G_cmp=CMP(F_cmp_out, F_cmp_in)
        ALPHA=THETA_ALPHAS(F_cmp_out, F_cmp_in)

        CALL SIMPLE_ZGEMV(T , A2A_OP%Ns,ALPHA*C_ONE, &
            A2A_OP%G_sq(:,  :, Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
            current_out(:, F_cmp_out, 1, Iphi))

        CALL SIMPLE_ZGEMV(T, A2A_OP%Ns, ALPHA*PHI_ALPHAS(G_cmp), &
            A2A_OP%G_sq(:, :, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
            current_out(:, F_cmp_out, 2, Iphi))
    ENDSUBROUTINE




    SUBROUTINE SIMPLE_ZGEMV(TRANS, N, ALPHA, G, p_in, p_out)
        CHARACTER,INTENT(IN)::TRANS
        INTEGER,INTENT(IN)::N
        COMPLEX(DP),INTENT(IN)::ALPHA
        COMPLEX(DP),INTENT(IN)::G(N, N)
        COMPLEX(DP),INTENT(IN)::p_in(1:N)
        COMPLEX(DP),INTENT(INOUT)::p_out(1:N)

        CALL ZGEMV(TRANS, N, N, ALPHA, G, N, p_in, ONE, C_ONE, p_out, ONE)
    ENDSUBROUTINE

    SUBROUTINE SIMPLE_ZSPMV(TRANS, N, ALPHA, G, p_in, p_out)
        CHARACTER,INTENT(IN)::TRANS
        INTEGER,INTENT(IN)::N
        COMPLEX(DP),INTENT(IN)::ALPHA
        COMPLEX(DP),INTENT(IN)::G((N*(N+1)/2))
        COMPLEX(DP),INTENT(IN)::p_in(1:N)
        COMPLEX(DP),INTENT(INOUT)::p_out(1:N)

        CALL ZSPMV(TRANS, N, ALPHA, G, p_in, ONE, C_ONE, p_out, ONE)
    ENDSUBROUTINE

END MODULE  
