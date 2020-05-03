
MODULE TESTER
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    USE CTL_TYPES
    USE LOGGER_MODULE
    USE A2A_OPERATOR_MODULE
    USE S2O_OPERATOR_MODULE
    USE APPLY_OPERATOR_A2A_MODULE
    USE MPI_UTILITIES_MODULE
    USE GLOBE_SOURCES
    USE SLAE_SOLVER 
    USE APPLY_OPERATOR_A2O_MODULE
    USE IO_UTILITIES
    USE INTEGRAL_OPERATORS_MODULE
    IMPLICIT NONE
    PRIVATE

    !For integral equation kernel!

    PUBLIC :: TEST_GEMMIE
    PUBLIC :: TEST_GEMMIE_S2O
    PUBLIC :: TEST_GEMMIE2
CONTAINS


    SUBROUTINE TEST_GEMMIE(A2A_OP, S2O_OP, fgmres_ctl)
        USE IO_UTILITIES
        TYPE(OPERATOR_D2D_MATCH),INTENT(INOUT) :: A2A_OP
        TYPE(OPERATOR_D2O),INTENT(INOUT) :: S2O_OP
        TYPE (FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        COMPLEX(DP) ::  E_sol(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP) ::  E_bkg(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP) :: E_a(S2O_OP%Ntheta_obs, 1:3,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: H_a(S2O_OP%Ntheta_obs, 1:3,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), ALLOCATABLE :: E0(:,:,:,:)
        COMPLEX(DP) :: e_coeffs(-1:1, 1)
        INTEGER ::  Ns
        COMPLEX(DP) :: E(E_THETA:E_R, S2O_OP%Ntheta_obs, 1)
        COMPLEX(DP) :: H(H_THETA:H_R, S2O_OP%Ntheta_obs, 1)
        COMPLEX(DP) :: E_a1(S2O_OP%Ntheta_obs, 1:3,&
               1:S2O_OP%IE_OP%Domain%Nphi )

        COMPLEX(DP) :: H_a1(S2O_OP%Ntheta_obs, 1:3,&
               1:S2O_OP%IE_OP%Domain%Nphi )

        COMPLEX(DP) ::  E_sol1(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            1:A2A_OP%IE_OP%Domain%Nphi )

        CHARACTER(len=128) :: p
        

        E_sol=C_ZERO
        E_bkg=C_ZERO
        e_coeffs=C_ZERO
        e_coeffs(0,1)=C_ONE
!        e_coeffs(-1,1)=-C_ONE

        ASSOCIATE(IE_OP=>A2A_OP%IE_OP)
            IF (IE_OP%Period /= ZERO_FREQ)  THEN
                WRITE(p,'(F10.3, A1)') IE_OP%Period, "h"
            ELSE
                p="ZERO_FREQ"
            ENDIF
            p=ADJUSTL(p)
            CALL MK_DIR(trim(p))
            Ns=UBOUND(IE_OP%BKG%r,1)
            CALL  CALCULATE_RHS_FOR_IE(IE_OP%bkg, IE_OP%Domain,  Ns, e_coeffs,  E_bkg)

            IF (A2A_OP%IE_OP%mpi%master) THEN
                CALL DUMP_ARRAY_COMPLEX(SHAPE(E_bkg), E_bkg, TRIM(p)//"/"//"E_bkg.bin")
            ENDIF
            
            CALL Solve_IE(A2A_OP, fgmres_ctl, E_bkg, E_sol, E0)

            CALL GATHER_QUND_ARRAY_AT_MASTER(E_sol, IE_OP%mpi, E_sol1)

            IF (A2A_OP%IE_OP%mpi%master) THEN
                CALL DUMP_ARRAY_COMPLEX(SHAPE(E_sol1), E_sol1, TRIM(p)//"/"//"E_sol.bin")
            ENDIF

            CALL APPLY_OPERATOR_S2O(S2O_OP, E_sol, E_a, H_a)

            CALL GATHER_QUND_ARRAY_AT_MASTER(E_a, IE_OP%mpi, E_a1) 
            CALL GATHER_QUND_ARRAY_AT_MASTER(H_a, IE_OP%mpi, H_a1) 

            IF (A2A_OP%IE_OP%mpi%master) THEN
                CALL DUMP_ARRAY_COMPLEX(SHAPE(E_a1), E_a1, TRIM(p)//"/"//"E_a.bin")
                CALL DUMP_ARRAY_COMPLEX(SHAPE(H_a1), H_a1, TRIM(p)//"/"//"H_a.bin")
            ENDIF

            CALL CALC_NORMAL_FIELD(S2O_OP, Ns, Ns, C_ONE, 0, 1,&
                TRIM(p)//"/"//"E_bkg0.bin", TRIM(p)//"/"//"H_bkg0.bin")

        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE TEST_GEMMIE2(A2A_OP, fgmres_ctl)
        USE IO_UTILITIES
        TYPE(OPERATOR_D2D_MATCH),INTENT(INOUT) :: A2A_OP
        TYPE (FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        COMPLEX(DP) ::  E_sol(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP) ::  E_bkg(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP) ::  E_tmp(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), ALLOCATABLE :: E0(:,:,:,:)
        COMPLEX(DP) :: e_coeffs(-1:1, 1)
        INTEGER ::  Ns

        COMPLEX(DP) ::  E_sol1(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            1:A2A_OP%IE_OP%Domain%Nphi )


        E_sol=C_ZERO
        E_bkg=C_ZERO
        e_coeffs=C_ZERO
        e_coeffs(1,1)=C_ONE
        e_coeffs(-1,1)=-C_ONE

        ASSOCIATE(IE_OP=>A2A_OP%IE_OP)
            Ns=UBOUND(IE_OP%BKG%r,1)
            CALL  CALCULATE_RHS_FOR_IE(IE_OP%bkg, IE_OP%Domain,  Ns, e_coeffs,  E_bkg)

            IF (A2A_OP%IE_OP%mpi%master) THEN
                CALL DUMP_ARRAY_COMPLEX(SHAPE(E_bkg), E_bkg, "E_bkg.bin")
            ENDIF
            CALL APPLY_OPERATOR_A2A(A2A_OP, E_bkg, E_tmp, .TRUE.)
            IF (A2A_OP%IE_OP%mpi%master) THEN
                CALL DUMP_ARRAY_COMPLEX(SHAPE(E_tmp), E_tmp, "E_tmp.bin")
            ENDIF
            CALL Solve_IE(A2A_OP, fgmres_ctl, E_bkg, E_sol, E0)

            CALL GATHER_QUND_ARRAY_AT_MASTER(E_sol, IE_OP%mpi, E_sol1)

            IF (A2A_OP%IE_OP%mpi%master) THEN
                CALL DUMP_ARRAY_COMPLEX(SHAPE(E_sol1), E_sol1, "E_sol.bin")
            ENDIF

        ENDASSOCIATE
    ENDSUBROUTINE



    SUBROUTINE TEST_GEMMIE_S2O(S2O_OP)
        USE IO_UTILITIES
        TYPE(OPERATOR_D2O),INTENT(INOUT) :: S2O_OP
        COMPLEX(DP) ::  E_bkg(S2O_OP%IE_OP%Domain%Nr, S2O_OP%IE_OP%Domain%Ntheta, 3, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP) :: E_a(S2O_OP%Ntheta_obs, 1:3,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: H_a(S2O_OP%Ntheta_obs, 1:3,&
               S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP) ::  E_all(S2O_OP%IE_OP%Domain%Nr, S2O_OP%IE_OP%Domain%Ntheta, 3, &
            1:S2O_OP%IE_OP%Domain%Nphi)
        COMPLEX(DP), ALLOCATABLE :: E0(:,:,:,:)
        COMPLEX(DP) :: e_coeffs(-1:1, 1)
        INTEGER ::  Ns
        COMPLEX(DP) :: E(E_THETA:E_R, S2O_OP%Ntheta_obs, 1)
        COMPLEX(DP) :: H(H_THETA:H_R, S2O_OP%Ntheta_obs, 1)
        E_bkg=C_ZERO
        e_coeffs=C_ZERO
        e_coeffs(0,1)=C_ONE
        !e_coeffs(-1,1)=-C_ONE

        
        ASSOCIATE(IE_OP=>S2O_OP%IE_OP)
            Ns=UBOUND(IE_OP%BKG%r,1)
            CALL  CALCULATE_RHS_FOR_IE(IE_OP%bkg, IE_OP%Domain,  Ns, e_coeffs,  E_bkg)

            CALL GATHER_QUND_ARRAY_AT_MASTER(E_bkg, IE_OP%mpi, E_all)
            IF (S2O_OP%IE_OP%mpi%master) THEN
                CALL DUMP_ARRAY_COMPLEX(SHAPE(E_all), E_all, "E_bkg.bin")
            ENDIF
            

            CALL APPLY_OPERATOR_S2O(S2O_OP, E_bkg, E_a, H_a, .TRUE.)

            IF (S2O_OP%IE_OP%mpi%master) THEN
                CALL DUMP_ARRAY_COMPLEX(SHAPE(E_a), E_a, "E_a.bin")
                CALL DUMP_ARRAY_COMPLEX(SHAPE(H_a), H_a, "H_a.bin")
            ENDIF
            CALL EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(IE_OP%bkg, Ns, Ns, e_coeffs,&
                S2O_OP%theta_obs, [S2O_OP%IE_OP%GRID_LAT%dphi/R_TWO], E, H) 
            IF (S2O_OP%IE_OP%mpi%master) THEN
!                CALL DUMP_ARRAY_COMPLEX(SHAPE(E), E, "E_n.bin")
!                CALL DUMP_ARRAY_COMPLEX(SHAPE(H), H, "H_n.bin")
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CALC_NORMAL_FIELD(S2O_OP,  Ns, Nr, c, I_m, I_n, fname_E, fname_H)
        USE IO_UTILITIES
        TYPE(OPERATOR_D2O),INTENT(IN) :: S2O_OP
        INTEGER, INTENT(IN) ::  Ns, Nr, I_m, I_n
        COMPLEX(DP), INTENT(IN) :: c
        CHARACTER(len=*), INTENT(IN) :: fname_E
        CHARACTER(len=*), INTENT(IN) :: fname_H

        COMPLEX(DP) :: E(E_THETA:E_R, S2O_OP%Ntheta_obs ,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1): S2O_OP%IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP):: H(E_THETA:E_R, S2O_OP%Ntheta_obs ,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1): S2O_OP%IE_OP%Domain%Nphi_loc(2))
        REAL(DP) :: phi_s(S2O_OP%IE_OP%Domain%Nphi_loc(1): S2O_OP%IE_OP%Domain%Nphi_loc(2))
        COMPLEX(DP) :: e_coeffs(-I_n:I_n, I_n)

        COMPLEX(DP) :: E1(E_THETA:E_R, S2O_OP%Ntheta_obs , S2O_OP%IE_OP%Domain%Nphi)
        COMPLEX(DP):: H1(E_THETA:E_R, S2O_OP%Ntheta_obs ,   S2O_OP%IE_OP%Domain%Nphi)
        INTEGER::I

        e_coeffs=C_ZERO
        e_coeffs(-I_m, I_n)=-c
        e_coeffs(I_m, I_n)=c

        DO I=S2O_OP%IE_OP%Domain%Nphi_loc(1), S2O_OP%IE_OP%Domain%Nphi_loc(2)
            phi_s(I)=(I-0.5_DP)*S2O_OP%IE_OP%Domain%Dphi
        ENDDO
        
        CALL EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(S2O_OP%IE_OP%bkg, Ns, Nr, e_coeffs,&
            S2O_OP%theta_obs, phi_s, E, H)


        CALL GATHER_QUND_ARRAY_AT_MASTER(E, S2O_OP%IE_OP%mpi, E1)
        CALL GATHER_QUND_ARRAY_AT_MASTER(H, S2O_OP%IE_OP%mpi, H1)
        IF (S2O_OP%IE_OP%mpi%master) THEN
            CALL DUMP_ARRAY_COMPLEX(SHAPE(E1), E1, fname_E )
            CALL DUMP_ARRAY_COMPLEX(SHAPE(H1), H1, fname_H )
        ENDIF
    ENDSUBROUTINE
END MODULE  
