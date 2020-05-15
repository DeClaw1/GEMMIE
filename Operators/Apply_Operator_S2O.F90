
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

    INTEGER, PARAMETER :: ONE=1
    PUBLIC:: APPLY_OPERATOR_S2O

CONTAINS
    SUBROUTINE APPLY_OPERATOR_S2O(S2O_OP, E_in, E_out, H_out, APPLY_TO_CURRENT)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 
        COMPLEX(DP), INTENT(IN)::E_in(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), INTENT(OUT)::E_out(S2O_OP%Ntheta_obs, 1:3,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), INTENT(OUT)::H_out(S2O_OP%Ntheta_obs, 1:3,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )
        LOGICAL, OPTIONAL, INTENT(IN) :: APPLY_TO_CURRENT
        IF (PRESENT(APPLY_TO_CURRENT) ) THEN
            IF (S2O_OP%IE_OP%FFT_IS_DONE) THEN 
                CALL APPLY_OPERATOR_S2O_FOR_E(S2O_OP, E_in, E_out, APPLY_TO_CURRENT)
                CALL APPLY_OPERATOR_S2O_FOR_H(S2O_OP, E_in, H_out, APPLY_TO_CURRENT)
            ELSE
                CALL APPLY_OPERATOR_S2O_FOR_E_NO_FFT(S2O_OP, E_in, E_out(:,:,S2O_OP%IE_OP%Domain%Nphi_loc(1)), APPLY_TO_CURRENT)
                CALL APPLY_OPERATOR_S2O_FOR_H_NO_FFT(S2O_OP, E_in, H_out(:,:,S2O_OP%IE_OP%Domain%Nphi_loc(1)), APPLY_TO_CURRENT)
            ENDIF

        ELSE
            IF (S2O_OP%IE_OP%FFT_IS_DONE) THEN 
                CALL APPLY_OPERATOR_S2O_FOR_E(S2O_OP, E_in, E_out)
                CALL APPLY_OPERATOR_S2O_FOR_H(S2O_OP, E_in, H_out)
            ELSE
                CALL APPLY_OPERATOR_S2O_FOR_E_NO_FFT(S2O_OP, E_in, E_out(:,:,S2O_OP%IE_OP%Domain%Nphi_loc(1)))
                CALL APPLY_OPERATOR_S2O_FOR_H_NO_FFT(S2O_OP, E_in, H_out(:,:,S2O_OP%IE_OP%Domain%Nphi_loc(1)))
            ENDIF
        ENDIF
    ENDSUBROUTINE 
    SUBROUTINE APPLY_OPERATOR_S2O_FOR_E(S2O_OP, E_in, E_out, APPLY_TO_CURRENT)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 
        COMPLEX(DP), INTENT(IN)::E_in(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), INTENT(OUT)::E_out(S2O_OP%Ntheta_obs, E_THETA:E_R,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        LOGICAL, OPTIONAL, INTENT(IN) :: APPLY_TO_CURRENT
        COMPLEX(DP) :: currents(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: currents_fft_1(S2O_OP%Ns, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP) :: fields_fft_2(S2O_OP%Ntheta_obs, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        INTEGER :: Iphi 
        IF (.NOT. PRESENT(APPLY_TO_CURRENT)) THEN
            CALL FIELDS_TO_CURRENTS(S2O_OP, E_in, currents)
        ELSE
            IF (APPLY_TO_CURRENT) THEN
               currents=RESHAPE(E_in, SHAPE(currents)) 
            ELSE
                CALL FIELDS_TO_CURRENTS(S2O_OP, E_in, currents)
            ENDIF
        ENDIF

        CALL FFT_CURRENTS_FORWARD(S2O_OP%IE_OP , currents, currents_fft_1)

        fields_fft_2=C_ZERO
        E_out=C_ZERO
!#define testing
        ASSOCIATE(Nphi_loc=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc)
#ifndef testing
            DO Iphi=Nphi_loc(1), Nphi_loc(2)

                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_THETA, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_PHI, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_R, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_THETA, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_PHI, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_R, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_THETA, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_PHI, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_R, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
            ENDDO
#endif
#ifdef testing
#define all

#if defined(cross) || defined (all)
            DO Iphi=Nphi_loc(1), Nphi_loc(2)
                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_THETA, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
            ENDDO
#endif

#ifdef cross
           IF (S2O_OP%IE_OP%mpi%master) CALL DUMP_ARRAY_COMPLEX(SHAPE(fields_fft_2),fields_fft_2, "cross_p.bin")
#endif

#if defined(inline) || defined (all)
            DO Iphi=Nphi_loc(1), Nphi_loc(2)

                CALL APPLY_TENSOR_CMP_FOR_E (S2O_OP,   E_PHI, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
            ENDDO
#endif

#ifdef inline
                    IF (S2O_OP%IE_OP%mpi%master)     CALL DUMP_ARRAY_COMPLEX(SHAPE(fields_fft_2),fields_fft_2, "inline_p.bin")
#endif

#ifdef all
             IF (S2O_OP%IE_OP%mpi%master)           CALL DUMP_ARRAY_COMPLEX(SHAPE(fields_fft_2),fields_fft_2, "all_p.bin")
#endif
#endif
        ENDASSOCIATE
        CALL FFT_FIELDS_BACKWARD(S2O_OP, fields_fft_2, E_out)
#ifdef testing
#ifdef cross
        IF (S2O_OP%IE_OP%mpi%master) CALL DUMP_ARRAY_COMPLEX(SHAPE(E_out),E_out, "E_out_cross_p.bin")
#endif
#ifdef inline
        IF (S2O_OP%IE_OP%mpi%master) CALL DUMP_ARRAY_COMPLEX(SHAPE(E_out),E_out, "E_out_inline_p.bin")
#endif
#ifdef all
        IF (S2O_OP%IE_OP%mpi%master) CALL DUMP_ARRAY_COMPLEX(SHAPE(E_out),E_out, "E_out_all_p.bin")
#endif
#endif
    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_S2O_FOR_H(S2O_OP, E_in, H_out, APPLY_TO_CURRENT)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 
        COMPLEX(DP), INTENT(IN)::E_in(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), INTENT(OUT)::H_out(S2O_OP%Ntheta_obs, H_THETA:H_R,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        LOGICAL, OPTIONAL, INTENT(IN) :: APPLY_TO_CURRENT
        COMPLEX(DP) :: currents(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: currents_fft_1(S2O_OP%Ns, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP) :: fields_fft_2(S2O_OP%Ntheta_obs, H_THETA:H_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )


        INTEGER :: Iphi 
        IF (.NOT. PRESENT(APPLY_TO_CURRENT)) THEN
            CALL FIELDS_TO_CURRENTS(S2O_OP, E_in, currents)
        ELSE
            IF (APPLY_TO_CURRENT) THEN
               currents=RESHAPE(E_in, SHAPE(currents)) 
            ELSE
                CALL FIELDS_TO_CURRENTS(S2O_OP, E_in, currents)
            ENDIF
        ENDIF
        
        CALL FFT_CURRENTS_FORWARD(S2O_OP%IE_OP , currents, currents_fft_1)

        fields_fft_2=C_ZERO

        ASSOCIATE(Nphi_loc=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc)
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
        ENDASSOCIATE
        CALL FFT_FIELDS_BACKWARD(S2O_OP, fields_fft_2, H_out)
    ENDSUBROUTINE
    
    SUBROUTINE APPLY_OPERATOR_S2O_FOR_E_NO_FFT(S2O_OP, E_in, E_out, APPLY_TO_CURRENT)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 
        COMPLEX(DP), INTENT(IN)::E_in(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), INTENT(OUT)::E_out(S2O_OP%Ntheta_obs, E_THETA:E_R)

        LOGICAL, OPTIONAL, INTENT(IN) :: APPLY_TO_CURRENT
        COMPLEX(DP) :: currents(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: currents_fft_1(S2O_OP%Ns, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP) :: fields_fft_2(S2O_OP%Ntheta_obs, E_THETA:E_R)

        INTEGER :: Iphi 
        IF (.NOT. PRESENT(APPLY_TO_CURRENT)) THEN
            CALL FIELDS_TO_CURRENTS(S2O_OP, E_in, currents)
        ELSE
            IF (APPLY_TO_CURRENT) THEN
               currents=RESHAPE(E_in, SHAPE(currents)) 
            ELSE
                CALL FIELDS_TO_CURRENTS(S2O_OP, E_in, currents)
            ENDIF
        ENDIF
        CALL FFT_CURRENTS_FORWARD(S2O_OP%IE_OP , currents, currents_fft_1)

        fields_fft_2=C_ZERO

        ASSOCIATE(Nphi_loc=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc)
            DO Iphi=Nphi_loc(1), Nphi_loc(2)
                CALL APPLY_TENSOR_CMP_FOR_E_NO_FFT (S2O_OP,   E_THETA, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E_NO_FFT (S2O_OP,   E_PHI, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E_NO_FFT (S2O_OP,   E_R, E_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_E_NO_FFT (S2O_OP,   E_THETA, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E_NO_FFT (S2O_OP,   E_PHI, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E_NO_FFT (S2O_OP,   E_R, E_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_E_NO_FFT (S2O_OP,   E_THETA, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E_NO_FFT (S2O_OP,   E_PHI, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_E_NO_FFT (S2O_OP,   E_R, E_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
            ENDDO
        ENDASSOCIATE
        CALL GET_ARRAY_SUM(fields_fft_2, S2O_OP%IE_OP%mpi)
        E_out=fields_fft_2
    ENDSUBROUTINE

    SUBROUTINE APPLY_OPERATOR_S2O_FOR_H_NO_FFT(S2O_OP, E_in, H_out, APPLY_TO_CURRENT)
        TYPE(OPERATOR_D2O), INTENT(INOUT) :: S2O_OP 
        COMPLEX(DP), INTENT(IN)::E_in(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), INTENT(OUT)::H_out(S2O_OP%Ntheta_obs, H_THETA:H_R)

        LOGICAL, OPTIONAL, INTENT(IN) :: APPLY_TO_CURRENT
        COMPLEX(DP) :: currents(S2O_OP%Ns, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: currents_fft_1(S2O_OP%Ns, E_THETA:E_R, &
            1:2,  S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP) :: fields_fft_2(S2O_OP%Ntheta_obs, H_THETA:H_R)

        INTEGER :: Iphi 
        IF (.NOT. PRESENT(APPLY_TO_CURRENT)) THEN
            CALL FIELDS_TO_CURRENTS(S2O_OP, E_in, currents)
        ELSE
            IF (APPLY_TO_CURRENT) THEN
               currents=RESHAPE(E_in, SHAPE(currents)) 
            ELSE
                CALL FIELDS_TO_CURRENTS(S2O_OP, E_in, currents)
            ENDIF
        ENDIF
        CALL FFT_CURRENTS_FORWARD(S2O_OP%IE_OP , currents, currents_fft_1)

        fields_fft_2=C_ZERO

        ASSOCIATE(Nphi_loc=>S2O_OP%IE_OP%GRID_LAT%Nphi_loc)
            DO Iphi=Nphi_loc(1), Nphi_loc(2)
                CALL APPLY_TENSOR_CMP_FOR_H_NO_FFT (S2O_OP,   E_THETA, H_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H_NO_FFT  (S2O_OP,   E_PHI, H_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H_NO_FFT  (S2O_OP,   E_R, H_THETA, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_H_NO_FFT  (S2O_OP,   E_THETA, H_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H_NO_FFT  (S2O_OP,   E_PHI, H_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H_NO_FFT  (S2O_OP,   E_R, H_PHI, Iphi,  &
                    currents_fft_1,  fields_fft_2)

                CALL APPLY_TENSOR_CMP_FOR_H_NO_FFT  (S2O_OP,   E_THETA, H_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
                CALL APPLY_TENSOR_CMP_FOR_H_NO_FFT  (S2O_OP,   E_PHI, H_R, Iphi,  &
                    currents_fft_1,  fields_fft_2)
            ENDDO
        ENDASSOCIATE
        CALL GET_ARRAY_SUM(fields_fft_2, S2O_OP%IE_OP%mpi)
        H_out=fields_fft_2
    ENDSUBROUTINE


    SUBROUTINE FIELDS_TO_CURRENTS(S2O_OP, E_in, J_out)
        TYPE(OPERATOR_D2O), INTENT(IN) :: S2O_OP 
        COMPLEX(DP), INTENT(IN)::E_in(S2O_OP%Nr_src, S2O_OP%IE_OP%GRID_LAT%Ntheta, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP), INTENT(INOUT) :: J_out(S2O_OP%Nr_src, S2O_OP%IE_OP%GRID_LAT%Ntheta, E_THETA:E_R, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K, L
        COMPLEX(DP) ::  dsig,sigb
        ASSOCIATE(Nphi_a=>S2O_OP%IE_OP%Domain%Nphi_loc, Ntheta=>S2O_OP%IE_OP%Domain%Ntheta,&
                Nr=>S2O_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            L=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, L
                        sigb=S2O_OP%IE_OP%rad_op%Layers(Ir)%Spherical_Layer%c_sigma
                        dsig=S2O_OP%siga(Ir, Itheta, Iphi)-sigb
                        DO K=E_THETA, E_R
                            J_out(Ir, Itheta, K, Iphi)= E_in(Ir, Itheta, K, Iphi)*dsig
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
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
        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs ,PHI_ALPHAS_E(G_cmp), &
            S2O_OP%G_E(:,  :, :,  Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
            E_out(:, F_cmp_out, 1, Iphi))

        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs , C_ONE , &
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

        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs ,PHI_ALPHAS_H(G_cmp), &
            S2O_OP%G_H(:, :, :, Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
            H_out(:, F_cmp_out, 1, Iphi))

        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs ,C_ONE , &
            S2O_OP%G_H(:, :, :, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
            H_out(:, F_cmp_out, 2, Iphi))
    ENDSUBROUTINE
    SUBROUTINE APPLY_TENSOR_CMP_FOR_E_NO_FFT(S2O_OP, F_cmp_in, F_cmp_out , Iphi, current_in,  E_out)
        TYPE(OPERATOR_D2O), INTENT(IN) :: S2O_OP 
        INTEGER, INTENT(IN) :: F_cmp_in, F_cmp_out, Iphi
        COMPLEX(DP), INTENT(IN) :: current_in(S2O_OP%Ns, E_THETA:E_R, 1:2,  &
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP), INTENT(INOUT) :: E_out(S2O_OP%Ntheta_obs, E_THETA:E_R)


        INTEGER :: G_cmp
        G_cmp=CMP_E(F_cmp_out, F_cmp_in)

        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs ,C_ONE, &
            S2O_OP%G_E(:, :, :, Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
            E_out(:, F_cmp_out))

        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs , PHI_ALPHAS_E(G_cmp), &
            S2O_OP%G_E(:, :, :, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
            E_out(:, F_cmp_out))
    ENDSUBROUTINE



    SUBROUTINE APPLY_TENSOR_CMP_FOR_H_NO_FFT(S2O_OP, F_cmp_in, F_cmp_out , Iphi, current_in,  H_out)
        TYPE(OPERATOR_D2O), INTENT(IN) :: S2O_OP 
        INTEGER, INTENT(IN) :: F_cmp_in, F_cmp_out, Iphi
        COMPLEX(DP), INTENT(IN) :: current_in(S2O_OP%Ns, E_THETA:E_R, 1:2,  &
            S2O_OP%IE_OP%GRID_LAT%Nphi_loc(1):S2O_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        COMPLEX(DP), INTENT(INOUT) :: H_out(S2O_OP%Ntheta_obs, H_THETA:H_R)


        INTEGER :: G_cmp
        G_cmp=CMP_H(F_cmp_out, F_cmp_in)

        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs ,C_ONE, &
            S2O_OP%G_H(:, :, :, Iphi, G_cmp), current_in(:, F_cmp_in, 1, Iphi), &
            H_out(:, F_cmp_out))

        CALL ZGEMV_S2O(S2O_OP%Ns, S2O_OP%Ntheta_obs , PHI_ALPHAS_H(G_cmp), &
            S2O_OP%G_H(:, :, :, Iphi, G_cmp), current_in(:, F_cmp_in, 2, Iphi), &
            H_out(:, F_cmp_out))
    ENDSUBROUTINE




    SUBROUTINE ZGEMV_S2O(M, N, ALPHA, G, p_in, p_out)
        INTEGER,INTENT(IN)::N, M
        COMPLEX(DP),INTENT(IN)::ALPHA
        COMPLEX(DP),INTENT(IN)::G(M, N)
        COMPLEX(DP),INTENT(IN)::p_in(1:M)
        COMPLEX(DP),INTENT(INOUT)::p_out(1:N)

        CALL ZGEMV('T', M, N, ALPHA, G, M, p_in, ONE, C_ONE, p_out, ONE)
    ENDSUBROUTINE


END MODULE  
