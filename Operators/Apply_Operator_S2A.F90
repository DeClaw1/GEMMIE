
MODULE  APPLY_OPERATOR_S2A_MODULE

    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS

    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE S2A_OPERATOR_MODULE
    USE INTEGRAL_OPERATORS_MODULE

    IMPLICIT NONE
    PRIVATE 

    COMPLEX(DP), PARAMETER :: PHI_ALPHAS_E(S2A_E_TT:S2A_E_RR)=C_ONE*S2A_E_SYMM

#ifndef __PGI
    INTEGER, PARAMETER ::  CMP_E(E_THETA:E_R, E_THETA:E_R)=TRANSPOSE(RESHAPE(&
        [S2A_E_TT, S2A_E_TP, S2A_E_TR,  &
        S2A_E_PT, S2A_E_PP, S2A_E_PR,  &
        S2A_E_RT, S2A_E_RP, S2A_E_RR  &
        ], [3,3]))
#else

    INTEGER, PARAMETER ::  CMP_E(E_THETA:E_R, E_THETA:E_R)=(RESHAPE(&
        [S2A_E_TT, S2A_E_PT, S2A_E_RT,  &
        S2A_E_TP, S2A_E_PP, S2A_E_RP,  &
        S2A_E_TR, S2A_E_PR, S2A_E_RR  &
        ], [3,3]))
#endif


    INTEGER, PARAMETER :: ONE=1
    PUBLIC:: APPLY_OPERATOR_S2A
!#define only_lat

CONTAINS




    SUBROUTINE APPLY_OPERATOR_S2A(S2A_OP, J_in, E_out)
        TYPE(OPERATOR_D2D), INTENT(INOUT) :: S2A_OP 
        COMPLEX(DP), INTENT(IN)::J_in(:,:,:,:)

        COMPLEX(DP), INTENT(OUT)::E_out(:,:,:,:)

        COMPLEX(DP) :: currents_fft_1(S2A_OP%N_Src, E_THETA:E_R, &
            1:2,  S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP) :: fields_fft_2(S2A_OP%N_Recv, E_THETA:E_R, &
            1:2,  S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        INTEGER :: Iphi 

        CALL FFT_CURRENTS_FORWARD_S2A(S2A_OP , J_in, currents_fft_1)

        fields_fft_2=C_ZERO
        E_out=C_ZERO
        ASSOCIATE(Nphi_loc=>S2A_OP%IE_OP%GRID_LAT%Nphi_loc)
            IF (.NOT. S2A_OP%USE_ONLY_LATERAL_PART) THEN
                !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Iphi)
                !$OMP DO SCHEDULE(GUIDED)
                DO Iphi=Nphi_loc(1), Nphi_loc(2)


                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_THETA, E_THETA, Iphi,  &
                        currents_fft_1,  fields_fft_2)
                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_PHI, E_THETA, Iphi,  &
                        currents_fft_1,  fields_fft_2)
                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_R, E_THETA, Iphi,  &
                        currents_fft_1,  fields_fft_2)

                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_THETA, E_PHI, Iphi,  &
                        currents_fft_1,  fields_fft_2)

                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_PHI, E_PHI, Iphi,  &
                        currents_fft_1,  fields_fft_2)

                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_R, E_PHI, Iphi,  &
                        currents_fft_1,  fields_fft_2)

                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_THETA, E_R, Iphi,  &
                        currents_fft_1,  fields_fft_2)
                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_PHI, E_R, Iphi,  &
                        currents_fft_1,  fields_fft_2)
                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_R, E_R, Iphi,  &
                        currents_fft_1,  fields_fft_2)
                ENDDO
                !$OMP END DO
                !$OMP END PARALLEL
            ELSE

                !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Iphi)
                !$OMP DO SCHEDULE(GUIDED)
                DO Iphi=Nphi_loc(1), Nphi_loc(2)


                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_THETA, E_THETA, Iphi,  &
                        currents_fft_1,  fields_fft_2)

                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_PHI, E_THETA, Iphi,  &
                        currents_fft_1,  fields_fft_2)

                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_THETA, E_PHI, Iphi,  &
                        currents_fft_1,  fields_fft_2)

                    CALL APPLY_TENSOR_CMP (S2A_OP,   E_PHI, E_PHI, Iphi,  &
                        currents_fft_1,  fields_fft_2)


                ENDDO
                !$OMP END DO
                !$OMP END PARALLEL
            ENDIF
        END ASSOCIATE
        CALL FFT_FIELDS_BACKWARD_S2A(S2A_OP, fields_fft_2, E_out)
    ENDSUBROUTINE

    SUBROUTINE APPLY_TENSOR_CMP(S2A_OP, F_cmp_in, F_cmp_out , Iphi, current_in,  E_out)
        TYPE(OPERATOR_D2D), INTENT(IN) :: S2A_OP 
        INTEGER, INTENT(IN) :: F_cmp_in, F_cmp_out, Iphi
        COMPLEX(DP), INTENT(IN) :: current_in(S2A_OP%N_src, E_THETA:E_R, 1:2, &
            S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP), INTENT(INOUT) :: E_out(S2A_OP%N_recv, E_THETA:E_R, 1:2, &
            S2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )


        INTEGER :: G_cmp
        G_cmp=CMP_E(F_cmp_out, F_cmp_in)
        CALL ZGEMV_S2A(S2A_OP%N_src, S2A_OP%N_recv , C_ONE , &
            S2A_OP%G(:,  :, :, :,  Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
            E_out(:, F_cmp_out, 1, Iphi))

        CALL ZGEMV_S2A(S2A_OP%N_src, S2A_OP%N_recv ,PHI_ALPHAS_E(G_cmp), &
            S2A_OP%G(:, :,:,  :, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
            E_out(:, F_cmp_out, 2, Iphi))
    ENDSUBROUTINE

    SUBROUTINE ZGEMV_S2A(M, N, ALPHA, G, p_in, p_out)
        INTEGER,INTENT(IN)::N, M
        COMPLEX(DP),INTENT(IN)::ALPHA
        COMPLEX(DP),INTENT(IN)::G(M, N)
        COMPLEX(DP),INTENT(IN)::p_in(1:M)
        COMPLEX(DP),INTENT(INOUT)::p_out(1:N)

        CALL ZGEMV('T', M, N, ALPHA, G, M, p_in, ONE, C_ONE, p_out, ONE)
    ENDSUBROUTINE


END MODULE  
