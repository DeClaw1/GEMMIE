
MODULE  APPLY_OPERATOR_A2O_MODULE

    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS

    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE S2O_OPERATOR_MODULE
    USE INTEGRAL_OPERATORS_MODULE

    USE IO_UTILITIES
    IMPLICIT NONE
    PRIVATE 

    COMPLEX(DP), PARAMETER :: PHI_ALPHAS_E(S2O_E_TT:S2O_E_RR)=C_ONE*S2O_E_SYMM
    COMPLEX(DP), PARAMETER :: PHI_ALPHAS_H(S2O_H_TT:S2O_H_RP)=C_ONE*S2O_H_SYMM

#ifndef __PGI
    INTEGER, PARAMETER ::  CMP_E(E_THETA:E_R, E_THETA:E_R)=TRANSPOSE(RESHAPE(&
        [S2O_E_TT, S2O_E_TP, S2O_E_TR,  &
        S2O_E_PT, S2O_E_PP, S2O_E_PR,  &
        S2O_E_RT, S2O_E_RP, S2O_E_RR  &
        ], [3,3]))

    INTEGER, PARAMETER ::  CMP_H(H_THETA:H_R, E_THETA:E_R)=TRANSPOSE(RESHAPE(&
        [S2O_H_TT, S2O_H_TP, S2O_H_TR,  &
        S2O_H_PT, S2O_H_PP, S2O_H_PR,  &
        S2O_H_RT, S2O_H_RP, S2O_H_RR  &
        ], [3,3]))
#else
    INTEGER, PARAMETER ::  CMP_E(E_THETA:E_R, E_THETA:E_R)=(RESHAPE(&
        [S2O_E_TT, S2O_E_PT, S2O_E_RT,  &
        S2O_E_TP, S2O_E_PP, S2O_E_RP,  &
        S2O_E_TR, S2O_E_PR, S2O_E_RR  &
        ], [3,3]))

    INTEGER, PARAMETER ::  CMP_H(H_THETA:H_R, E_THETA:E_R)=(RESHAPE(&
        [S2O_H_TT, S2O_H_PT, S2O_H_RT,  &
        S2O_H_PT, S2O_H_PP, S2O_H_RP,  &
        S2O_H_TR, S2O_H_PR, S2O_H_RR  &
        ], [3,3]))
#endif

    INTEGER, PARAMETER :: ONE=1
    LOGICAL, PUBLIC, PARAMETER :: E_BASED_SRC=.TRUE.
    LOGICAL, PUBLIC, PARAMETER :: H_BASED_SRC= .NOT. E_BASED_SRC
    PUBLIC:: APPLY_OPERATOR_S2O, APPLY_OPERATOR_S2O_ADJOINT
!#define only_lat

CONTAINS
    SUBROUTINE APPLY_OPERATOR_S2O(S2O_OP, E_in, E_out, H_out, E_is_J)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 
        COMPLEX(DP), INTENT(IN)::E_in(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), INTENT(OUT)::E_out(S2O_OP%Ntheta_obs, 1:3,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), INTENT(OUT)::H_out(S2O_OP%Ntheta_obs, 1:3,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )
        LOGICAL, OPTIONAL, INTENT(IN) :: E_is_J

        COMPLEX(DP), ALLOCATABLE :: currents(:, :, :) !
!            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), ALLOCATABLE :: currents_fft_1(:, :, :, :)
!        S2O_OP%Ns, E_THETA:E_R, &
 !           1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        ALLOCATE(currents(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) ))

        ALLOCATE(currents_fft_1(S2O_OP%Ns, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) ))
        IF (.NOT. PRESENT(E_is_J)) THEN
            CALL FIELDS_TO_CURRENTS(S2O_OP, E_in, currents)
        ELSE
            IF (E_is_j .EQV. APPLY_TO_CURRENT) THEN
               currents=RESHAPE(E_in, SHAPE(currents)) 
            ELSE
                CALL FIELDS_TO_CURRENTS(S2O_OP, E_in, currents)
            ENDIF
        ENDIF

        CALL FFT_CURRENTS_FORWARD_S2O(S2O_OP , currents, currents_fft_1)

        CALL APPLY_OPERATOR_S2O_FOR_E(S2O_OP, currents_fft_1, E_out)
        CALL APPLY_OPERATOR_S2O_FOR_H(S2O_OP, currents_fft_1, H_out)

    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_S2O_FOR_E(S2O_OP, currents_fft_1, E_out)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 

        COMPLEX(DP), INTENT(OUT)::E_out(S2O_OP%Ntheta_obs, E_THETA:E_R,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), INTENT(IN) :: currents_fft_1(S2O_OP%Ns, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP) :: fields_fft_2(S2O_OP%Ntheta_obs, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        INTEGER :: Iphi 

        fields_fft_2=C_ZERO
        
        ASSOCIATE(Nphi_loc=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc)
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Iphi)
            !$OMP DO SCHEDULE(GUIDED)
            DO Iphi=Nphi_loc(1), Nphi_loc(2)


                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_THETA, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_PHI, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
#ifndef only_lat
                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_R, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
#endif

                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_THETA, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_PHI, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)

#ifndef only_lat
                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_R, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
#endif

#ifndef only_lat
                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_THETA, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_PHI, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_R, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
#endif
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
        END ASSOCIATE
        CALL FFT_FIELDS_BACKWARD_S2O(S2O_OP, fields_fft_2, E_out)
    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_S2O_FOR_H(S2O_OP, currents_fft_1, H_out)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 

        COMPLEX(DP), INTENT(IN) :: currents_fft_1(S2O_OP%Ns, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP), INTENT(OUT)::H_out(S2O_OP%Ntheta_obs, H_THETA:H_R,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )



        COMPLEX(DP) :: fields_fft_2(S2O_OP%Ntheta_obs, H_THETA:H_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )


        INTEGER :: Iphi 

        fields_fft_2=C_ZERO
        
        ASSOCIATE(Nphi_loc=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc)
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Iphi)
            !$OMP DO SCHEDULE(GUIDED)
            DO Iphi=Nphi_loc(1), Nphi_loc(2)
                CALL APPLY_TENSOR_CMP_FOR_H (S2O_OP,   E_THETA, H_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H (S2O_OP,   E_PHI, H_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H (S2O_OP,   E_R, H_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_H (S2O_OP,   E_THETA, H_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H (S2O_OP,   E_PHI, H_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H (S2O_OP,   E_R, H_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_H (S2O_OP,   E_THETA, H_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H (S2O_OP,   E_PHI, H_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
        END ASSOCIATE
        CALL FFT_FIELDS_BACKWARD_S2O(S2O_OP, fields_fft_2, H_out)
    ENDSUBROUTINE
    

    SUBROUTINE FIELDS_TO_CURRENTS(S2O_OP, E_in, J_out)
        TYPE(OPERATOR_D2O), INTENT(IN) :: S2O_OP 
        COMPLEX(DP), INTENT(IN)::E_in(S2O_OP%Nr_src, S2O_OP%IE_OP%GRID_LAT%Ntheta, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), INTENT(INOUT) :: J_out(S2O_OP%Nr_src, S2O_OP%IE_OP%GRID_LAT%Ntheta, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K, L, I_bkg
        COMPLEX(DP) ::  dsig, sigb


        ASSOCIATE(Nphi_a=>S2O_OP%IE_OP%Domain%Nphi_loc, Ntheta=>S2O_OP%IE_OP%Domain%Ntheta,&
                Nr=>S2O_OP%IE_OP%Domain%Nr)
            L=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, L
                        I_bkg=S2O_OP%L_src(1)+Ir-1
                        sigb=S2O_OP%IE_OP%Bkg%Layers(I_bkg)%c_sigma
                        dsig=S2O_OP%siga(Ir, Itheta, Iphi)-sigb
                        DO K=E_THETA, E_R
                            J_out(Ir, Itheta, K, Iphi)= E_in(Ir, Itheta, K, Iphi)*dsig
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE APPLY_TENSOR_CMP_FOR_E(S2O_OP, F_cmp_in, F_cmp_out , Iphi, current_in,  E_out)
        TYPE(OPERATOR_D2O), INTENT(IN) :: S2O_OP 
        INTEGER, INTENT(IN) :: F_cmp_in, F_cmp_out, Iphi
        COMPLEX(DP), INTENT(IN) :: current_in(S2O_OP%Ns, E_THETA:E_R, 1:2, &
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP), INTENT(INOUT) :: E_out(S2O_OP%Ntheta_obs, E_THETA:E_R, 1:2, &
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )


        INTEGER :: G_cmp
        G_cmp=CMP_E(F_cmp_out, F_cmp_in)
        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs , C_ONE , &
            S2O_OP%G_E(:,  :, :,  Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
            E_out(:, F_cmp_out, 1, Iphi))

        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs ,PHI_ALPHAS_E(G_cmp), &
            S2O_OP%G_E(:, :,  :, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
            E_out(:, F_cmp_out, 2, Iphi))
    ENDSUBROUTINE

    SUBROUTINE APPLY_TENSOR_CMP_FOR_H(S2O_OP, F_cmp_in, F_cmp_out , Iphi, current_in,  H_out)
        TYPE(OPERATOR_D2O), INTENT(IN) :: S2O_OP 
        INTEGER, INTENT(IN) :: F_cmp_in, F_cmp_out, Iphi
        COMPLEX(DP), INTENT(IN) :: current_in(S2O_OP%Ns, E_THETA:E_R, 1:2, &
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP), INTENT(INOUT) :: H_out(S2O_OP%Ntheta_obs, H_THETA:H_R, 1:2, &
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )


        INTEGER :: G_cmp
        G_cmp=CMP_H(F_cmp_out, F_cmp_in)

        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs ,C_ONE , &
            S2O_OP%G_H(:, :, :, Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
            H_out(:, F_cmp_out, 1, Iphi))

        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs ,PHI_ALPHAS_H(G_cmp), &
            S2O_OP%G_H(:, :, :, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
            H_out(:, F_cmp_out, 2, Iphi))
    ENDSUBROUTINE


    SUBROUTINE ZGEMV_S2O(M, N, ALPHA, G, p_in, p_out)
        INTEGER,INTENT(IN)::N, M
        COMPLEX(DP),INTENT(IN)::ALPHA
        COMPLEX(DP),INTENT(IN)::G(M, N)
        COMPLEX(DP),INTENT(IN)::p_in(1:M)
        COMPLEX(DP),INTENT(INOUT)::p_out(1:N)

        CALL ZGEMV('T', M, N, ALPHA, G, M, p_in, ONE, C_ONE, p_out, ONE)
    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_S2O_ADJOINT(S2O_OP, F_type, F_in, E_rhs_sph)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 

        LOGICAL, INTENT(IN) :: F_type

        COMPLEX(DP), INTENT(IN)::F_in(S2O_OP%Ntheta_obs, 1:3,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )


        COMPLEX(DP), INTENT(INOUT)::E_rhs_sph(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: currents(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: currents_fft_1(S2O_OP%Ns, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP) :: fields_fft_2(S2O_OP%Ntheta_obs, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        CALL FFT_FIELDS_BACKWARD_S2O(S2O_OP, F_in, fields_fft_2)

        CALL CORRECTION_MULT_FOR_FFT(S2O_OP%IE_OP%GRID_LAT%Nphi, S2O_OP%IE_OP%GRID_LAT%Nphi_loc, &
            C_IONE, fields_fft_2)

        IF (F_type .EQV. E_BASED_SRC) THEN
            CALL APPLY_OPERATOR_S2O_FOR_E_ADJOINT(S2O_OP, fields_fft_2, currents_fft_1)
        ELSE
            CALL APPLY_OPERATOR_S2O_FOR_H_ADJOINT(S2O_OP, fields_fft_2, currents_fft_1)
        ENDIF
        
        CALL CORRECTION_MULT_FOR_FFT(S2O_OP%IE_OP%GRID_LAT%Nphi, S2O_OP%IE_OP%GRID_LAT%Nphi_loc, &
            -C_IONE, currents_fft_1)

        CALL FFT_CURRENTS_FORWARD_S2O(S2O_OP , currents_fft_1, currents)
        
        ! Normalization currents
        E_rhs_sph=E_rhs_sph+currents

    ENDSUBROUTINE

    SUBROUTINE CORRECTION_MULT_FOR_FFT(Nphi, Nphi_loc, c, fields)
        INTEGER, INTENT(IN) ::Nphi, Nphi_loc(2)
        COMPLEX(DP), INTENT(IN) :: c
        COMPLEX(DP), INTENT(INOUT) :: fields(:,:,:,Nphi_loc(1):)
        INTEGER :: Iphi 
        COMPLEX(DP) :: F
        DO Iphi=Nphi_loc(1), Nphi_loc(2)
            F=EXP((c*R_TWO*PI*(Iphi-1))/Nphi)
            fields(:,:,:,Iphi)=fields(:,:,:,Iphi)*F
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_S2O_FOR_E_ADJOINT(S2O_OP, fields_fft_2, currents_fft_1)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 

        COMPLEX(DP), INTENT(IN) :: fields_fft_2(S2O_OP%Ntheta_obs, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP), INTENT(INOUT) :: currents_fft_1(S2O_OP%Ns, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )


        INTEGER :: Iphi 

        currents_fft_1=C_ZERO
        
        ASSOCIATE(Nphi_loc=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc)
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Iphi)
            !$OMP DO SCHEDULE(GUIDED)
            DO Iphi=Nphi_loc(1), Nphi_loc(2)


                CALL APPLY_TENSOR_CMP_FOR_E_ADJOINT (S2O_OP,   E_THETA, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E_ADJOINT (S2O_OP,   E_PHI, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
#ifndef only_lat
                CALL APPLY_TENSOR_CMP_FOR_E_ADJOINT (S2O_OP,   E_R, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
#endif

                CALL APPLY_TENSOR_CMP_FOR_E_ADJOINT (S2O_OP,   E_THETA, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_E_ADJOINT (S2O_OP,   E_PHI, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)

#ifndef only_lat
                CALL APPLY_TENSOR_CMP_FOR_E_ADJOINT (S2O_OP,   E_R, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
#endif

#ifndef only_lat
                CALL APPLY_TENSOR_CMP_FOR_E_ADJOINT (S2O_OP,   E_THETA, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E_ADJOINT (S2O_OP,   E_PHI, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E_ADJOINT (S2O_OP,   E_R, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
#endif
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_S2O_FOR_H_ADJOINT(S2O_OP, fields_fft_2, currents_fft_1)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 

        COMPLEX(DP), INTENT(IN) :: fields_fft_2(S2O_OP%Ntheta_obs, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP), INTENT(INOUT) :: currents_fft_1(S2O_OP%Ns, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )


        INTEGER :: Iphi 

        currents_fft_1=C_ZERO

        ASSOCIATE(Nphi_loc=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc)
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Iphi)
            !$OMP DO SCHEDULE(GUIDED)
            DO Iphi=Nphi_loc(1), Nphi_loc(2)
                CALL APPLY_TENSOR_CMP_FOR_H_ADJOINT (S2O_OP,   E_THETA, H_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H_ADJOINT (S2O_OP,   E_PHI, H_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H_ADJOINT (S2O_OP,   E_R, H_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_H_ADJOINT (S2O_OP,   E_THETA, H_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H_ADJOINT (S2O_OP,   E_PHI, H_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H_ADJOINT (S2O_OP,   E_R, H_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_H_ADJOINT (S2O_OP,   E_THETA, H_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H_ADJOINT (S2O_OP,   E_PHI, H_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE APPLY_TENSOR_CMP_FOR_E_ADJOINT(S2O_OP, F_cmp_in, F_cmp_out , Iphi, current_in,  E_out)
        TYPE(OPERATOR_D2O), INTENT(IN) :: S2O_OP 
        INTEGER, INTENT(IN) :: F_cmp_in, F_cmp_out, Iphi
        COMPLEX(DP), INTENT(INOUT) :: current_in(S2O_OP%Ns, E_THETA:E_R, 1:2, &
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP), INTENT(IN) :: E_out(S2O_OP%Ntheta_obs, E_THETA:E_R, 1:2, &
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )


        INTEGER :: G_cmp
        G_cmp=CMP_E(F_cmp_out, F_cmp_in)
        CALL ZGEMV_S2O_ADJOINT(S2O_OP%Ns, S2O_OP%Ntheta_obs , C_ONE , &
            S2O_OP%G_E(:,  :, :,  Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
            E_out(:, F_cmp_out, 1, Iphi))

        CALL ZGEMV_S2O_ADJOINT(S2O_OP%Ns, S2O_OP%Ntheta_obs ,PHI_ALPHAS_E(G_cmp), &
            S2O_OP%G_E(:, :,  :, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
            E_out(:, F_cmp_out, 2, Iphi))
    ENDSUBROUTINE

    SUBROUTINE APPLY_TENSOR_CMP_FOR_H_ADJOINT(S2O_OP, F_cmp_in, F_cmp_out , Iphi, current_in,  H_out)
        TYPE(OPERATOR_D2O), INTENT(IN) :: S2O_OP 
        INTEGER, INTENT(IN) :: F_cmp_in, F_cmp_out, Iphi
        COMPLEX(DP), INTENT(INOUT) :: current_in(S2O_OP%Ns, E_THETA:E_R, 1:2, &
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP), INTENT(IN) :: H_out(S2O_OP%Ntheta_obs, H_THETA:H_R, 1:2, &
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )


        INTEGER :: G_cmp
        G_cmp=CMP_H(F_cmp_out, F_cmp_in)

        CALL ZGEMV_S2O_ADJOINT(S2O_OP%Ns, S2O_OP%Ntheta_obs ,C_ONE , &
            S2O_OP%G_H(:, :, :, Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
            H_out(:, F_cmp_out, 1, Iphi))

        CALL ZGEMV_S2O_ADJOINT(S2O_OP%Ns, S2O_OP%Ntheta_obs ,PHI_ALPHAS_H(G_cmp), &
            S2O_OP%G_H(:, :, :, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
            H_out(:, F_cmp_out, 2, Iphi))
    ENDSUBROUTINE

    SUBROUTINE ZGEMV_S2O_ADJOINT(M, N, ALPHA, G, p_out, p_in)
        INTEGER,INTENT(IN)::N, M
        COMPLEX(DP),INTENT(IN)::ALPHA
        COMPLEX(DP),INTENT(IN)::G(M, N)
        COMPLEX(DP),INTENT(IN)::p_in(1:N)
        COMPLEX(DP),INTENT(INOUT)::p_out(1:M)

        CALL ZGEMV('N', M, N, ALPHA, G, M, p_in, ONE, C_ONE, p_out, ONE)
    ENDSUBROUTINE

END MODULE  
