
MODULE  APPLY_OPERATOR_A2A_Module

    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS

    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE A2A_OPERATOR_MODULE
    USE INTEGRAL_OPERATORS_MODULE
    USE Distributed_IO_Module
    USE TIMER_MODULE
    IMPLICIT NONE
    PRIVATE 

    INTEGER, PARAMETER :: ONE=1

    INTEGER, PUBLIC, PARAMETER :: APPLY_FULL_OPERATOR_PRECOND=1
    INTEGER, PUBLIC, PARAMETER :: APPLY_GREENS_TENSOR_TO_CURRENT=2   
    INTEGER, PUBLIC, PARAMETER :: APPLY_GREENS_TENSOR_TO_FIELD=3   
    INTEGER, PUBLIC, PARAMETER :: APPLY_GREENS_TENSOR_TO_CURRENT_ADDTO=4
    INTEGER, PUBLIC, PARAMETER :: APPLY_GREENS_TENSOR_TO_FIELD_ADDTO=5   
    
    INTERFACE GET_DSIG
        MODULE PROCEDURE GET_DSIG_A2A
    ENDINTERFACE

    INTERFACE GET_SIGB
        MODULE PROCEDURE GET_SIGB_A2A
    ENDINTERFACE

    PUBLIC:: APPLY_OPERATOR_A2A_SPH, GET_DSIG, GET_SIGB
CONTAINS
!#define only_lat
    SUBROUTINE APPLY_OPERATOR_A2A_SPH(A2A_OP, E_in, E_out, OP_TYPE)
        TYPE(OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP), INTENT(IN)::E_in(A2A_OP%Ns, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT)::E_out(A2A_OP%Ns, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )

        INTEGER,  INTENT(IN) :: OP_TYPE

        COMPLEX(DP) :: currents(A2A_OP%Ns, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP) :: currents_fft_1(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP) :: currents_fft_2(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        SELECT CASE(OP_TYPE)
            CASE (APPLY_FULL_OPERATOR_PRECOND)
                CALL FIELDS_TO_CURRENTS_PRECOND(A2A_OP, E_in, currents)
            CASE (APPLY_GREENS_TENSOR_TO_FIELD, &
                    APPLY_GREENS_TENSOR_TO_FIELD_ADDTO)
                CALL FIELDS_TO_CURRENTS_NO_PRECOND(A2A_OP, E_in, currents)
            CASE (APPLY_GREENS_TENSOR_TO_CURRENT, &
                    APPLY_GREENS_TENSOR_TO_CURRENT_ADDTO)
                CALL SCALE_INPUT_CURRENTS(A2A_OP, E_in, currents)
            CASE  DEFAULT
                CALL PRINTF_ERR("Wrong operator type for A2A: ", OP_TYPE)
                STOP 222
        ENDSELECT
        
        CALL START_TIMER(A2A_OP%FFT_TIMER)
        CALL FFT_CURRENTS_FORWARD_A2A(A2A_OP , currents, currents_fft_1)
        CALL STOP_TIMER(A2A_OP%FFT_TIMER)

        currents_fft_2=C_ZERO
        CALL START_TIMER(A2A_OP%ZGEMV_TIMER)
        IF (A2A_OP%USE_ONLY_LATERAL_PART) THEN
            CALL APPLY_FOR_SINGLE_PHI_ONLY_LAT(A2A_OP,currents_fft_1,&
                currents_fft_2)
        ELSE
            CALL APPLY_FOR_SINGLE_PHI_FULL_3D(A2A_OP,currents_fft_1,&
                currents_fft_2)
        ENDIF
        CALL STOP_TIMER(A2A_OP%ZGEMV_TIMER)

        CALL START_TIMER(A2A_OP%FFT_TIMER)
        CALL FFT_CURRENTS_BACKWARD_A2A(A2A_OP, currents_fft_2, currents)
        CALL STOP_TIMER(A2A_OP%FFT_TIMER)

        SELECT CASE(OP_TYPE)
            CASE (APPLY_FULL_OPERATOR_PRECOND)
                CALL CURRENTS_TO_FIELDS_FINALIZE_PRECOND(A2A_OP, E_in,&
                    currents, E_out)
            CASE (APPLY_GREENS_TENSOR_TO_FIELD, &
                    APPLY_GREENS_TENSOR_TO_CURRENT)
                E_out=C_ZERO
                CALL CURRENTS_TO_FIELDS_FINALIZE_NO_PRECOND(A2A_OP, &
                    currents, E_out)
            CASE (APPLY_GREENS_TENSOR_TO_CURRENT_ADDTO, &
                    APPLY_GREENS_TENSOR_TO_FIELD_ADDTO)
                CALL CURRENTS_TO_FIELDS_FINALIZE_NO_PRECOND(A2A_OP, &
                    currents, E_out)
            CASE  DEFAULT
                CALL PRINTF_ERR("Wrong operator type for A2A: ", OP_TYPE)
                STOP 222
        ENDSELECT
        

        A2A_OP%Mult_counter=A2A_OP%Mult_counter+1
    ENDSUBROUTINE


    SUBROUTINE APPLY_FOR_SINGLE_PHI_ONLY_LAT(A2A_OP, currents_fft_1, currents_fft_2)
        TYPE(OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP),INTENT(IN) :: currents_fft_1(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: currents_fft_2(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        INTEGER :: Iphi

        ASSOCIATE(Nphi_loc=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc)
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Iphi)
            !$OMP DO SCHEDULE(GUIDED)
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
            !$OMP END DO
            !$OMP END PARALLEL
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE APPLY_FOR_SINGLE_PHI_FULL_3D(A2A_OP, currents_fft_1, currents_fft_2)
        TYPE(OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP 
        COMPLEX(DP),INTENT(IN) :: currents_fft_1(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT) :: currents_fft_2(A2A_OP%Ns, 1:3, 1:2, &
            A2A_OP%IE_OP%GRID_LAT%Nphi_loc(1):A2A_OP%IE_OP%GRID_LAT%Nphi_loc(2) )

        INTEGER :: Iphi
        ASSOCIATE(Nphi_loc=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc)
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(Iphi)
            !$OMP DO SCHEDULE(GUIDED)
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
            !$OMP END DO
            !$OMP END PARALLEL
        END ASSOCIATE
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
        INTEGER :: Iphi, Ir, Itheta, K, I_bkg
        COMPLEX(DP) :: asiga, dsig, gsig, sigb
        REAL(DP) ::  S
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        S=R_ONE/(A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta))

                        I_bkg=A2A_OP%IE_OP%Domain%Mr1+Ir-1
                        sigb=A2A_OP%IE_OP%Bkg%Layers(I_bkg)%c_sigma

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
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CURRENTS_TO_FIELDS_FINALIZE_PRECOND(A2A_OP, E_in, J_in, E_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: E_in(A2A_OP%IE_OP%Domain%Nr,A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(IN) :: J_in(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT):: E_out(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K, I_bkg
        COMPLEX(DP) :: asiga, tmp1, tmp2
        REAL(DP) :: S
        COMPLEX(DP) :: sigb
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        S=R_ONE/(A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta))
                        I_bkg=A2A_OP%IE_OP%Domain%Mr1+Ir-1
                        sigb=A2A_OP%IE_OP%Bkg%Layers(I_bkg)%c_sigma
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
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FIELDS_TO_CURRENTS_NO_PRECOND(A2A_OP, E_in, J_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: E_in(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT):: J_out(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        COMPLEX(DP) ::  dsig
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        dsig=GET_DSIG(A2A_OP, Ir, Itheta, Iphi)
                        DO K=E_THETA, E_R
                            J_out(Ir, Itheta, K, Iphi)= &
                                E_in(Ir, Itheta, K, Iphi)*dsig
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    FUNCTION GET_DSIG_A2A(A2A_OP, Ir, Itheta, Iphi) RESULT(RES)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: Ir, Itheta, Iphi
        COMPLEX(DP) :: RES 
        COMPLEX(DP) :: sigb
        sigb=GET_SIGB_A2A(A2A_OP, Ir)
        RES=A2A_OP%siga(Ir, Itheta, Iphi)-sigb
    ENDFUNCTION

    FUNCTION GET_SIGB_A2A(A2A_OP, Ir) RESULT(sigb)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: Ir
        COMPLEX(DP) :: sigb
        INTEGER :: I_bkg
        I_bkg=A2A_OP%IE_OP%Domain%Mr1+Ir-1
        sigb=A2A_OP%IE_OP%Bkg%Layers(I_bkg)%c_sigma
    ENDFUNCTION


    SUBROUTINE SCALE_INPUT_CURRENTS(A2A_OP, J_in, J_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: J_in(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT):: J_out(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, &
                Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        DO K=E_THETA, E_R
                            J_out(Ir, Itheta, K, Iphi)=&
                                J_in(Ir, Itheta, K, Iphi)
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CURRENTS_TO_FIELDS_FINALIZE_NO_PRECOND(A2A_OP, J_in, E_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: J_in(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(INOUT):: E_out(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        REAL(DP) :: S
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        S=R_ONE/(A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta))**2
                        DO K=E_THETA, E_R
                            E_out(Ir, Itheta, K, Iphi)=E_out(Ir, Itheta, K, Iphi)+&
                                J_in(Ir, Itheta, K, Iphi)*S
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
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
            [  C_ZERO, C_ONE,  C_ONE,           &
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
