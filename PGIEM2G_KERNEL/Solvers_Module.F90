!Copyright (c) 2017 Mikhail Kruglyakov 
!This file is part of PGIEM2G.
!
!PGIEM2G is free software: you can redistribute it and/or modify
!it under the terms of the GNU General Public License as published by
!the Free Software Foundation, either version 2 of the License.
!
!GIEM2G is distributed in the hope that it will be useful,
!but WITHOUT ANY WARRANTY; without even the implied warranty of
!MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!GNU General Public License for more details.
!
!You should have received a copy of the GNU General Public License
!along with GIEM2G.  If not, see <http://www.gnu.org/licenses/>.
!
!
!

MODULE  SOLVERS_MODULE
    USE MPI_SAVELOAD_MODULE
    USE DATA_TYPES_MODULE   
    USE CALC_A2A_TENSOR_MODULE
    USE CALC_A2O_TENSOR_MODULE
    USE OPERATOR_A2A_MODULE
    USE OPERATOR_A2O_MODULE
    USE PGIEM2G_APPLY_OPERATOR_A2O_MODULE
    USE FIELDS_AND_CURRENTS_MODULE
    USE SOURCES_MODULE
    USE IE_SOLVER_MODULE
    USE PGIEM2G_CHECK_MEMORY
    USE PGIEM2G_LOGGER_MODULE
    USE Timer_Module
    USE UPSCALING_MODULE
    USE TESTING_MODULE
    USE GURU_INTERFACE_MODULE
    IMPLICIT NONE
    INTERFACE SET_ANOMALOUS_CONDUCTIVITY
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_IE_SCALAR            
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_RC_SCALAR            
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_IE_TENSOR            
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_RC_TENSOR            
    ENDINTERFACE

CONTAINS

    SUBROUTINE RUN_SOLVER(input_data,comm,threads_ok)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        INTEGER(MPI_CTL_KIND),INTENT(IN)::comm
        LOGICAL,INTENT(IN)::threads_ok
        INTEGER(MPI_CTL_KIND)::me,Np,IERROR
        REAL(REALPARM),POINTER::freqs(:)=>NULL()
        TYPE (RECEIVERS_TYPE)::recvs
        TYPE(Operator_A2A)::ie_op
        TYPE(OPERATOR_A2O)::rc_op
        TYPE (BKG_DATA_TYPE)::bkg
        TYPE (ANOMALY_TYPE)::anomaly, src_domain
        TYPE (FGMRES_CTL_TYPE)::fgmres_ctl
        TYPE(POL_ORDER_TYPE)::porder
        TYPE(FSON_VALUE), POINTER :: test_item,test_item2
        CHARACTER(LEN=2048,KIND=C_CHAR)::message 
        TYPE(SOLVER_CTL_TYPE)::solver_ctl
        LOGICAL::UPSCALING
        LOGICAL::IMPLEMENTED
        IF (comm==MPI_COMM_NULL) RETURN
        CALL MPI_COMM_RANK(comm, me, IERROR)
        CALL MPI_COMM_SIZE(comm,Np,IERROR) 
        CALL LOAD_SOLVER_CTL(solver_ctl,comm,input_data,IMPLEMENTED)
        IF (.NOT. IMPLEMENTED) THEN
            CALL LOGGER("SOLVER PROBLEM "//trim(solver_ctl%PROBLEM)//" IS NOT IMPLEMENTED");
            RETURN
        ENDIF
        CALL PRINT_SOLVER_CTL(solver_ctl)
        IF ( solver_ctl%PROBLEM_TYPE/=Q1D)  THEN 
            CALL LoadBackground(bkg,comm,input_data)
            CALL LoadAnomalyShape(anomaly, bkg, comm, input_data)
            CALL PRINT_BORDER
            WRITE (message,'(A, I5)') ' Nx: ',anomaly%Nx
            CALL LOGGER(message)
            WRITE (message,'(A, I5)') ' Ny: ',anomaly%Ny
            CALL LOGGER(message)
            WRITE (message,'(A, I5)') ' Nz: ',anomaly%Nz
            CALL LOGGER(message)
            CALL PRINT_BORDER

            CALL LoadFGMRES_Ctl(fgmres_ctl,comm,input_data)
            CALL LOAD_POLYNOMIAL_DATA(input_data,porder)

            UPSCALING=.FALSE.
            CALL FSON_GET(input_data, "Upscaling", test_item)
            IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item, "", UPSCALING)

            IF (solver_ctl%SOLVE_EQUATION) THEN
                CALL PREPARE_OPERATOR_A2A(ie_op,anomaly,bkg,porder,comm,threads_ok)
                ie_op%UPSCALING=UPSCALING
            ENDIF
            IF (solver_ctl%COMPUTE_EM_FIELD) THEN
                CALL LOAD_RECIEVERS(recvs,comm,input_data)
                CALL PREPARE_RECV_DOMAINS(recvs,anomaly,bkg)
                CALL PREPARE_OPERATOR_A2O(rc_op,anomaly,bkg,recvs,porder,comm,threads_ok);
                rc_op%UPSCALING=UPSCALING
                IF (solver_ctl%AT_STATIONS_ONLY) THEN
                    IF (me==0) THEN
                        CALL LoadStations(TRIM(solver_ctl%PATH_FOR_STATIONS),rc_op%stations)
                    ENDIF
                ENDIF
                IF (me==0) THEN
                    rc_op%bounds_x=GET_RECV_LAT_BOUNDARIES("X", input_data)
                    rc_op%bounds_y=GET_RECV_LAT_BOUNDARIES("Y", input_data)
                ENDIF
            ENDIF
        ELSE
            rc_op%mpi%comm=comm
            CALL LOAD_RECIEVERS(recvs,comm,input_data)
            IF (solver_ctl%AT_STATIONS_ONLY) THEN
                IF (me==0) THEN
                    CALL LoadStations(TRIM(solver_ctl%PATH_FOR_STATIONS),rc_op%stations)
                ENDIF
            ENDIF
            IF (me==0) THEN
                rc_op%bounds_x=GET_RECV_LAT_BOUNDARIES("X", input_data)
                rc_op%bounds_y=GET_RECV_LAT_BOUNDARIES("Y", input_data)
            ENDIF
        ENDIF

        CALL LOGGER("After allocating memory for kernels")
        CALL CHECK_MEM(me,0,comm)
        CALL SET_FILTER_PARAMS(solver_ctl%input_data)
        SELECT CASE(solver_ctl%PROBLEM_TYPE)
            CASE (MT)
                CALL LOAD_FREQUENCIES_FROM_LIST(freqs,comm,input_data)
                CALL SOLVE_PROBLEM(ie_op,rc_op,solver_ctl,fgmres_ctl,freqs)
            CASE (RHS)
                CALL LOAD_FREQUENCIES_FROM_SOURCES(freqs,comm,input_data)
                CALL SOLVE_PROBLEM(ie_op,rc_op,solver_ctl,fgmres_ctl,freqs)
            CASE (Q1D)
                CALL LOAD_FREQUENCIES_FROM_SOURCES(freqs,comm,input_data)
                CALL SOLVE_PROBLEM(ie_op,rc_op,solver_ctl,fgmres_ctl,freqs)
            CASE (DIST_SRC)
                CALL LOAD_FREQUENCIES_FROM_SOURCES(freqs,comm,input_data)
                CALL SOLVE_PROBLEM(ie_op,rc_op,solver_ctl,fgmres_ctl,freqs)
            CASE (TESTS)
                CALL LOAD_FREQUENCIES_FROM_LIST(freqs,comm,input_data)
                SELECT CASE(trim(solver_ctl%PROBLEM))
                    CASE ("TEST IE1")
                        CALL TEST_IE_OP(ie_op,freqs(1),solver_ctl)
                    CASE ("TEST IE2")
                        CALL TEST_IE_OP2(ie_op,freqs(1),solver_ctl)
                    CASE ("TEST IE3")
                        CALL TEST_IE_OP3(ie_op,freqs(1),solver_ctl)
                    CASE ("TEST IE4")

                        CALL TEST_IE_OP4(ie_op,freqs(1),solver_ctl)
                    CASE ("TEST RC")
                        CALL TEST_RC_OP(rc_op,freqs(1))
                    CASE ("QUASI_1D")
                    CASE ("TEST DISTRIBUTED")
                    CALL TEST_S2A(solver_ctl)    
                    CASE DEFAULT
            ENDSELECT
            CASE DEFAULT
        ENDSELECT
        
        IF (solver_ctl%PROBLEM_TYPE/=Q1D) THEN
            IF (solver_ctl%SOLVE_EQUATION)  CALL DELETE_OPERATOR_A2A(ie_op)
            IF (solver_ctl%COMPUTE_EM_FIELD) CALL DELETE_OPERATOR_A2O(RC_OP)
        ENDIF
        CALL DELETE_ANOMALY(anomaly)
    ENDSUBROUTINE



    SUBROUTINE SOLVE_PROBLEM(ie_op,rc_op,solver_ctl,fgmres_ctl,freqs)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        TYPE(SOLVER_CTL_TYPE),INTENT(IN)::solver_ctl
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        TYPE(FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        REAL(REALPARM),INTENT(IN)::freqs(:)
        COMPLEX(REALPARM),POINTER::guess_x(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::guess_y(:,:,:,:,:,:,:)
        REAL(REALPARM),POINTER::siga(:,:,:)
        COMPLEX(REALPARM), POINTER :: Et(:,:,:,:), Ht(:,:,:,:)
        COMPLEX(REALPARM), POINTER :: EHnull(:,:,:,:)
        INTEGER::Nfreq,Ifreq
        INTEGER::Nx,Ny_loc,Nz
        CHARACTER(len=256)::message
        CHARACTER(len=DEFAULT_STRING_LEN)::fname
        CHARACTER(len=22)::fstr
        Nfreq=SIZE(freqs)
        guess_x=>NULL()
        guess_y=>NULL()
        siga=>NULL()
        IF (solver_ctl%PROBLEM_TYPE/=Q1D) THEN
            IF (solver_ctl%SOLVE_EQUATION) THEN
                Nx=ie_op%Nx
                Ny_loc=ie_op%Ny_loc
                Nz=ie_op%col%Nz
                IF (ie_op%real_space) THEN
                    ALLOCATE(siga(Nz,Nx,Ny_loc))
                    CALL LOAD_SCALAR_CONDUCTIVITY(siga,ie_op%mpi%real_comm,solver_ctl%input_data)
                ELSE
                    siga=>NULL()
                ENDIF
            ELSEIF(solver_ctl%COMPUTE_EM_FIELD) THEN
                Nx=rc_op%Nx
                Ny_loc=rc_op%Ny_loc
                Nz=rc_op%col%Nz
                IF (rc_op%real_space) THEN
                    ALLOCATE(siga(Nz,Nx,Ny_loc))
                    CALL LOAD_SCALAR_CONDUCTIVITY(siga,rc_op%mpi%real_comm,solver_ctl%input_data)
                ELSE
                    siga=>NULL()
                ENDIF
            ELSE
                RETURN
            ENDIF
        ENDIF

        DO Ifreq=1,Nfreq
            WRITE (message,'(A, F22.10, A, I3, A, I3)') 'Frequency:',&
                freqs(Ifreq), ' Hz', Ifreq, ' from', Nfreq
            CALL LOGGER(message)
            IF ( solver_ctl%PROBLEM_TYPE /= Q1D ) THEN
                IF (solver_ctl%SOLVE_EQUATION ) THEN
                    CALL Set_Freq(ie_op%col%bkg,freqs(Ifreq))
                    CALL CalcIntegralGreenTensor(ie_op)

                    CALL CALC_FFT_OF_A2A_KERNEL(ie_op)
                    CALL SET_ANOMALOUS_CONDUCTIVITY(ie_op,siga,freqs(Ifreq))
                    IF (ie_op%UPSCALING)    CALL FILL_GAMMAT(ie_op)
                ENDIF
                IF (solver_ctl%COMPUTE_EM_FIELD ) THEN
                    CALL Set_Freq(rc_op%col%bkg,freqs(Ifreq))
                    CALL CalcRecalculationGreenTensor(rc_op)
                    CALL CALC_FFT_OF_A2O_KERNEL(rc_op)
                    CALL SET_ANOMALOUS_CONDUCTIVITY(rc_op,siga,freqs(Ifreq))
                    IF (rc_op%UPSCALING)    CALL FILL_GAMMAT(rc_op)
                ENDIF
                CALL SOLVE_PROBLEM_AT_ONE_FREQUENCY(ie_op,fgmres_ctl,rc_op,&
                    &solver_ctl,freqs(Ifreq),guess_x,guess_y,Ifreq)
            ELSE
                CALL CALCUALTE_EM_FIELD_FOR_DISTRIBUTED_SOURCE(rc_op, Ifreq,&
                    solver_ctl, Et, Ht)

                fstr=FREQ_TO_STRING(freqs(Ifreq))
                fname="/"//trim(NAME_BY_TYPE(solver_ctl%PROBLEM_TYPE,0))//"_F"//fstr
                EHnull=>NULL()
                CALL SAVE_EM_FIELDS(rc_op, solver_ctl, &
                    EHnull, EHnull,  Et, Ht, EHnull, trim(fname), freqs(Ifreq))
                IF (ASSOCIATED(Et)) DEALLOCATE(Et)
                IF (ASSOCIATED(Ht)) DEALLOCATE(Ht)
            ENDIF

        ENDDO
        IF (ASSOCIATED(siga)) DEALLOCATE(siga)
    ENDSUBROUTINE


    SUBROUTINE SOLVE_PROBLEM_AT_ONE_FREQUENCY(ie_op,fgmres_ctl,rc_op,solver_ctl,freq,guess_x,guess_y,Ifreq)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        TYPE(SOLVER_CTL_TYPE),INTENT(IN)::solver_ctl
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        TYPE(FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        REAL(REALPARM),INTENT(IN)::freq
        COMPLEX(REALPARM),POINTER,INTENT(INOUT)::guess_x(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(INOUT)::guess_y(:,:,:,:,:,:,:)
        INTEGER,INTENT(IN)::Ifreq
        COMPLEX(REALPARM),POINTER::Ea(:,:,:,:),Ha(:,:,:,:)
        COMPLEX(REALPARM),POINTER::Et(:,:,:,:),Ht(:,:,:,:)
        COMPLEX(REALPARM),POINTER::E_bkg(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::J_src(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::E_sol(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::Fbkg(:,:,:,:)
        TYPE(ANOMALY_TYPE)::anomaly
        CHARACTER(len=DEFAULT_STRING_LEN)::fname
        CHARACTER(len=22)::fstr
        INTEGER::Nr
        LOGICAL::success
        fstr=FREQ_TO_STRING(freq)

        IF (solver_ctl%SOLVE_EQUATION) THEN
            E_sol=>ALLOCATE_E(ie_op)
            E_bkg=>ALLOCATE_E(ie_op)
            anomaly=VERTICAL_DOMAIN_TO_ANOMALY(ie_op%col)
        ELSE
            E_sol=>NULL()
            E_bkg=>NULL()
        ENDIF
        IF (solver_ctl%COMPUTE_EM_FIELD) THEN
            CALL ALLOCATE_EH(rc_op,Ea,Ha)
            IF (rc_op%real_space) THEN
                SELECT CASE(solver_ctl%PROBLEM_TYPE) 
                CASE(MT)
                    ALLOCATE(Fbkg(rc_op%Nr,EX:HZ,1,1))
                CASE(RHS)
                    Fbkg=>NULL()
                CASE DEFAULT
                    Fbkg=>NULL()
                ENDSELECT
            ELSE
                Fbkg=>NULL()
            ENDIF
	    IF (.NOT. solver_ctl%COMPUTE_ONLY_ANOMALOUS_EM ) THEN
		CALL ALLOCATE_EH(rc_op,Et,Ht)
	    ENDIF
        ENDIF

        SELECT CASE(solver_ctl%PROBLEM_TYPE)
        CASE(MT)    
            IF (solver_ctl%SOLVE_EQUATION) THEN
                IF (ie_op%real_space) THEN
                    CALL PlaneWaveIntegralP2(EY,ie_op%col%bkg,anomaly,E_bkg)
                ENDIF   
            ENDIF

            IF (solver_ctl%COMPUTE_EM_FIELD) THEN
                IF (rc_op%real_space) THEN
                    CALL PLANE_WAVE(EY,rc_op%col%bkg,rc_op%recvs,Fbkg)
                ENDIF
            ENDIF
            CALL SOLVE_PROBLEM_ONE_SOURCE(ie_op,fgmres_ctl,rc_op,solver_ctl,freq,&
                    &E_bkg,E_sol,guess_y,Ea,Ha,Et,Ht,Fbkg,EY,&
                    &anomaly)

            IF (solver_ctl%SOLVE_EQUATION) THEN
                IF (ie_op%real_space) THEN
                    CALL PlaneWaveIntegralP2(EX,ie_op%col%bkg,anomaly,E_bkg)
                ENDIF   
            ENDIF

            IF (solver_ctl%COMPUTE_EM_FIELD) THEN
                IF (rc_op%real_space) THEN
                    CALL PLANE_WAVE(EX,rc_op%col%bkg,rc_op%recvs,Fbkg)
                ENDIF
            ENDIF

            CALL SOLVE_PROBLEM_ONE_SOURCE(ie_op,fgmres_ctl,rc_op,solver_ctl,freq,&
                    &E_bkg,E_sol,guess_x,Ea,Ha,Et,Ht,Fbkg,EX,&
                    &anomaly)
        CASE(RHS)
            IF (ie_op%real_space) THEN
                CALL LOAD_SOURCE(ie_op%mpi%real_comm,solver_ctl%input_data,Ifreq,E_bkg,success)
            ENDIF
            IF (.NOT. success) THEN
                CALL LOGGER("There are no file with source data for "//trim(fstr)//" Hz")
                STOP
            ELSE
                CALL SOLVE_PROBLEM_ONE_SOURCE(ie_op,fgmres_ctl,rc_op,solver_ctl,freq,&
                        &E_bkg,E_sol,guess_x,Ea,Ha,Et,Ht,Fbkg,Ifreq,&
                        &anomaly)
            ENDIF
        CASE (DIST_SRC)
            J_src=>NULL()
            IF (solver_ctl%SOLVE_EQUATION) THEN
            CALL CALCULATE_E_BKG_FOR_DISTRIBUTED_SOURCE(ie_op%mpi%comm, &
                solver_ctl, Ifreq,  E_bkg, J_src)
            ENDIF
            IF (solver_ctl%COMPUTE_EM_FIELD .AND. .NOT. solver_ctl%COMPUTE_ONLY_ANOMALOUS_EM ) THEN
                CALL CALCUALTE_EM_FIELD_FOR_DISTRIBUTED_SOURCE(rc_op, Ifreq,&
                    solver_ctl, Et, Ht, J_src)
            ELSE
                Et=>NULL()
                Ht=>NULL()
            ENDIF

            CALL SOLVE_PROBLEM_ONE_SOURCE(ie_op, fgmres_ctl, rc_op, solver_ctl, freq,&
                &E_bkg, E_sol, guess_x, Ea, Ha, Et, Ht, Fbkg, Ifreq,&
                &anomaly )
            IF (ASSOCIATED(J_src)) DEALLOCATE(J_src)
        CASE (TESTS)
            E_sol=>ALLOCATE_E(rc_op)
            IF (rc_op%real_space) THEN
                CALL LOAD_SOURCE(rc_op%mpi%real_comm,solver_ctl%input_data,Ifreq,E_sol,success)
            ENDIF
            IF (.NOT. success) THEN
                CALL LOGGER("There are no file with source data for "//trim(fstr)//" Hz")
                STOP
            ELSE
                CALL SET_FAKE_CONDUCTIVITY_FOR_QUASI_1D(rc_op)
                CALL SOLVE_PROBLEM_ONE_SOURCE(ie_op,fgmres_ctl,rc_op,solver_ctl,freq,&
                        &E_bkg,E_sol,guess_x,Ea,Ha,Et,Ht,Fbkg,Ifreq,&
                        &anomaly)
            ENDIF
        CASE DEFAULT
            CALL LOGGER("Wrong problem type")
            STOP

        ENDSELECT
        CALL DELETE_ANOMALY(anomaly)
        IF (ASSOCIATED(E_sol)) DEALLOCATE(E_sol)    
        IF (ASSOCIATED(E_bkg)) DEALLOCATE(E_bkg)    
        IF (solver_ctl%COMPUTE_EM_FIELD) THEN
            IF (rc_op%real_space) THEN
                IF (ASSOCIATED(Fbkg)) DEALLOCATE(Fbkg)
                IF (ASSOCIATED (Ea)) DEALLOCATE(Ea)
                IF (ASSOCIATED (Ha)) DEALLOCATE(Ha)
                IF (ASSOCIATED (Et)) DEALLOCATE(Et)
                IF (ASSOCIATED (Ht)) DEALLOCATE(Ht)
            ENDIF
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE SOLVE_PROBLEM_ONE_SOURCE(ie_op,fgmres_ctl,rc_op,solver_ctl,freq,&
                &E_bkg,E_sol,guess,Ea,Ha,Et,Ht,&
                &Fbkg,pol,anomaly)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        TYPE(SOLVER_CTL_TYPE),INTENT(IN)::solver_ctl
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        TYPE(FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        REAL(REALPARM),INTENT(IN)::freq
        COMPLEX(REALPARM),POINTER,INTENT(IN)::E_bkg(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::E_sol(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(INOUT)::guess(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Ea(:,:,:,:),Ha(:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Et(:,:,:,:),Ht(:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Fbkg(:,:,:,:)
        INTEGER,INTENT(IN)::pol
        TYPE(ANOMALY_TYPE),INTENT(IN)::anomaly
        CHARACTER(len=DEFAULT_STRING_LEN)::fname
        CHARACTER(len=22)::fstr
        CHARACTER(len=10)::pname
        INTEGER::Nr
        fstr=FREQ_TO_STRING(freq)

        pname=NAME_BY_TYPE(solver_ctl%PROBLEM_TYPE,pol)

        IF (solver_ctl%SOLVE_EQUATION) THEN

            fname="/SOL_"//trim(pname)//"_F"//fstr//".bin"
            CALL SOLVE_IE_FOR_ONE_FREQUENCY(ie_op,solver_ctl,trim(fname),fgmres_ctl,E_bkg,guess,E_sol)
            IF (ASSOCIATED(guess))  THEN
                guess=E_sol
            ELSE
                guess=>ALLOCATE_E(ie_op)
                IF (ie_op%real_space) guess=E_sol
            ENDIF
            IF (solver_ctl%COMPUTE_EM_FIELD) THEN
                CALL COMPUTE_EM_FIELDS_FOR_ONE_FREQUENCY(rc_op,solver_ctl,E_sol,trim(fname),Ea,Ha)

                fname="/"//trim(pname)//"_F"//fstr
                CALL SAVE_EM_FIELDS(rc_op,solver_ctl, Ea, Ha, Et, Ht, Fbkg,trim(fname),freq)
            ENDIF
        ELSEIF (solver_ctl%COMPUTE_EM_FIELD) THEN
            fname="/SOL_"//trim(pname)//"_F"//fstr//".bin"
            CALL COMPUTE_EM_FIELDS_FOR_ONE_FREQUENCY(rc_op,solver_ctl,E_sol,trim(fname),Ea,Ha)

            fname="/"//trim(pname)//"_F"//fstr
            CALL SAVE_EM_FIELDS(rc_op,solver_ctl, Ea, Ha, Et, Ht, Fbkg,trim(fname),freq)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE   SOLVE_IE_FOR_ONE_FREQUENCY(ie_op,solver_ctl,fname,fgmres_ctl,E_bkg,E_guess,E_sol)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        TYPE(SOLVER_CTL_TYPE),INTENT(IN)::solver_ctl
        TYPE(FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        CHARACTER(len=*),INTENT(IN)::fname
        COMPLEX(REALPARM),POINTER,INTENT(IN)::E_bkg(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::E_sol(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::E_guess(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER::E_tmp(:,:,:,:,:,:,:)
        REAL(DOUBLEPARM)::time1,time2
        LOGICAL::use_guess
        INTEGER::Px,Py,Pz,Nx,Nz,Ny_loc
        INTEGER(MPI_CTL_KIND)::IERROR
        time1=GetTime()
        Px=ie_op%col%Px
        Py=ie_op%col%Py
        Pz=ie_op%col%Pz
        Nx=ie_op%Nx
        Ny_loc=ie_op%Ny_loc
        Nz=ie_op%col%Nz
        E_tmp=>NULL()
        IF (solver_ctl%LOAD_SOLUTION)   THEN
            IF (ie_op%real_space) THEN
                IF (ASSOCIATED(E_guess)) THEN
                    CALL LoadIESolutionOneFIleBinary(E_guess,ie_op%mpi%real_comm,&
                            &trim(solver_ctl%PATH_FOR_IE_LOAD)//fname,use_guess)
                    IF (use_guess)  E_tmp=>E_guess
                ELSE
                    E_tmp=>ALLOCATE_E(ie_op)
                    CALL LoadIESolutionOneFIleBinary(E_tmp,ie_op%mpi%real_comm,&
                            &trim(solver_ctl%PATH_FOR_IE_LOAD)//fname,use_guess)
                    IF (.NOT. use_guess)    THEN
                        DEALLOCATE(E_tmp)
                        E_tmp=>NULL()
                    ENDIF
                ENDIF
            ENDIF
        ELSEIF (ASSOCIATED(E_guess)) THEN
            E_tmp=>E_guess
            use_guess=.TRUE.
        ELSE
            use_guess=.FALSE.
        ENDIF
        CALL MPI_BARRIER(ie_op%mpi%comm,IERROR)
        time2=GetTime()-time1
        CALL MPI_BCAST(use_guess, 1, MPI_LOGICAL, 0,ie_op%mpi%comm, IERROR)
        IF (solver_ctl%LOAD_SOLUTION)   THEN
            IF (use_guess) THEN
                CALL PRINT_CALC_TIME("Load IE Solution in",time2)
            ELSE
                CALL LOGGER("Solution guess file not found")
            ENDIF
        ELSEIF (use_guess) THEN
            CALL LOGGER("Use previous solution as guess ")
        ELSE
            CALL LOGGER("Use background field as solution guess")
        ENDIF
        IF (use_guess) THEN
            CALL SolveEquation(ie_op,fgmres_ctl,E_bkg,E_sol,E_tmp)
        ELSE
            CALL SolveEquation(ie_op,fgmres_ctl,E_bkg,E_sol)
        ENDIF

        IF (solver_ctl%SAVE_SOLUTION)   THEN
            time1=GetTime()
            IF (ie_op%real_space) THEN
                CALL SaveIESolutionOneFIleBinary(E_sol,ie_op%mpi%real_comm,&
                        &trim(solver_ctl%PATH_FOR_IE_SAVE)//fname)
            ENDIF
            CALL MPI_BARRIER(ie_op%mpi%comm,IERROR)
            time2=GetTime()-time1
            CALL PRINT_CALC_TIME("Save IE Solution in",time2)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE  COMPUTE_EM_FIELDS_FOR_ONE_FREQUENCY(rc_op,solver_ctl,E_sol,fname,Ea,Ha)
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        TYPE(SOLVER_CTL_TYPE),INTENT(IN)::solver_ctl
        CHARACTER(len=*),INTENT(IN)::fname
        COMPLEX(REALPARM),POINTER,INTENT(IN)::E_sol(:,:,:,:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Ea(:,:,:,:),Ha(:,:,:,:)
        COMPLEX(REALPARM),POINTER::E_tmp(:,:,:,:,:,:,:)
        REAL(DOUBLEPARM)::time1,time2
        INTEGER::Px,Py,Pz,Nx,Nz,Ny_loc
        LOGICAL::loaded
        INTEGER(MPI_CTL_KIND)::IERROR
        time2=GetTime()
        Px=rc_op%col%Px
        Py=rc_op%col%Py
        Pz=rc_op%col%Pz
        Nx=rc_op%Nx
        Ny_loc=rc_op%Ny_loc
        Nz=rc_op%col%Nz
        loaded=.TRUE.
        IF (solver_ctl%SOLVE_EQUATION .OR. solver_ctl%PROBLEM_TYPE==Q1D)  THEN
            E_tmp=>E_sol
        ELSE
            IF (rc_op%real_space) THEN
                E_tmp=>ALLOCATE_E(rc_op)
                CALL LoadIESolutionOneFIleBinary(E_tmp,rc_op%mpi%real_comm,&
                        &trim(solver_ctl%PATH_FOR_IE_LOAD)//fname,loaded)
                IF (.NOT. loaded)   THEN
                    DEALLOCATE(E_tmp)
                    E_tmp=>NULL()
                ENDIF
            ELSE
                E_tmp=>NULL()
            ENDIF
            CALL MPI_BARRIER(rc_op%mpi%comm,IERROR)
            time1=GetTime()-time2;
            CALL MPI_BCAST(loaded, 1, MPI_LOGICAL, 0,rc_op%mpi%comm, IERROR)
            IF (loaded) THEN
                CALL PRINT_CALC_TIME("Load IE Solution in",time1)
            ELSE
                CALL LOGGER("IE Solution not found")
                RETURN
            ENDIF
        ENDIF
        CALL ReCalculation(rc_op,E_tmp,Ea,Ha)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FOR_DISTRIBUTED_SOURCE(comm, solver_ctl, Ifreq,  E_bkg, J_src)
        INTEGER (MPI_CTL_KIND), INTENT(IN) :: comm
        TYPE(SOLVER_CTL_TYPE),INTENT(IN)::solver_ctl
        INTEGER,INTENT(IN)::Ifreq
        COMPLEX(REALPARM),POINTER,INTENT(IN)::E_bkg(:,:,:,:,:,:,:)
        COMPLEX(REALPARM), INTENT(INOUT), POINTER::J_src (:,:,:,:,:,:,:)
        COMPLEX(REALPARM), POINTER :: E_large(:,:,:,:,:,:,:)
        REAL(REALPARM) :: freq
        TYPE(Operator_A2A)::s2a_op
        CHARACTER(len=256)::message
        TYPE (ANOMALY_TYPE) ::anomaly,  src
        TYPE (BKG_DATA_TYPE)::bkg
        TYPE(POL_ORDER_TYPE):: P
        LOGICAL :: success
        INTEGER  :: src_type

        CALL LoadBackground( bkg, comm, solver_ctl%input_data)
        CALL LoadAnomalyShape( anomaly, bkg,comm, solver_ctl%input_data)

        CALL LOAD_POLYNOMIAL_DATA(solver_ctl%input_data, p)
        CALL LoadSourceDomain(src,  comm, solver_ctl%input_data, src_type)


        CALL PREPARE_OPERATOR_S2A(s2a_op, src,  anomaly, bkg, P, comm,&
            .TRUE.)

        freq= GET_FREQ_BY_INDEX(Ifreq, comm, solver_ctl%input_data)

        CALL Set_Freq(s2a_op%col%bkg, freq)
        

        CALL CALC_SRC_TO_ANOMALY_TENSOR(src, s2a_op)


        CALL CALC_FFT_OF_A2A_KERNEL(s2a_op)
        IF (.NOT. ASSOCIATED(J_src)) J_src=>ALLOCATE_E(s2a_op)
        IF (s2a_op%real_space) THEN
            CALL LOAD_SOURCE(s2a_op%mpi%real_comm, &
                solver_ctl%input_data, &
                Ifreq, J_src, success)
            IF (.NOT. success)   STOP
        ENDIF
        E_large=>ALLOCATE_E(s2a_op)

        CALL APPLY_SRC_TO_ANOMALY_OPERATOR(s2a_op, J_src, E_large)
        CALL CUT_E_BKG(s2a_op, src_type, E_large, E_bkg)
        IF ( ASSOCIATED(E_large)) DEALLOCATE(E_large)
        CALL DELETE_OPERATOR_A2A(s2a_op)
    ENDSUBROUTINE

    SUBROUTINE CUT_E_BKG(s2a_op, src_type, E_large, E_bkg)
        TYPE(Operator_A2A), INTENT(IN) :: s2a_op
        INTEGER, INTENT(IN)::src_type
        COMPLEX(REALPARM),POINTER,INTENT(IN)::E_bkg(:,:,:,:,:,:,:)
        COMPLEX(REALPARM), POINTER, INTENT(IN) :: E_large(:,:,:,:,:,:,:)
        INTEGER :: NNx(2), NNy(2), N, Ny1, Ny2, I
        IF (s2a_op%real_space) THEN
            SELECT CASE(src_type)
            CASE(1)
                E_bkg=E_large
            CASE(4)
                NNx(1)=s2a_op%Nx/4+1
                NNx(2)=s2a_op%Nx-NNx(1)+1

                NNy(1)=s2a_op%Ny/4+1
                NNy(2)=s2a_op%Ny-NNy(1)+1

                N=SIZE(E_bkg)/SIZE(E_bkg,7)/SIZE(E_bkg,6)
                Ny1=s2a_op%Ny_loc
                Ny2=Ny1/2
                DO I=1, SIZE(E_bkg,7)
                    CALL CUT_ARRAY_ALONG_Y(N,  NNy,  Ny1, Ny2,&
                        s2a_op%mpi%real_comm,&
                        E_large(:,:,:,:, NNx(1) : NNx(2), :, I),&
                        E_bkg(:,:,:,:,:,:,I))
                ENDDO
            CASE DEFAULT
                STOP 55
            ENDSELECT

        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCUALTE_EM_FIELD_FOR_DISTRIBUTED_SOURCE(rc_op, Ifreq, solver_ctl,  Et_out, Ht_out, J_src0)
        TYPE (OPERATOR_A2O), INTENT(INOUT)   :: rc_op
        INTEGER, INTENT(IN) :: Ifreq
        TYPE(SOLVER_CTL_TYPE),INTENT(IN)::solver_ctl
        COMPLEX(REALPARM),POINTER, INTENT(INOUT)::Et_out(:,:,:,:),Ht_out(:,:,:,:)
        COMPLEX(REALPARM),POINTER, OPTIONAL::J_src0 (:,:,:,:,:,:,:)

        COMPLEX(REALPARM),POINTER::Et(:,:,:,:),Ht(:,:,:,:)
        INTEGER(MPI_CTL_KIND)::me, IERROR
        REAL(REALPARM) ::freq
        TYPE (RECEIVERS_TYPE) :: recvs
        TYPE (OPERATOR_A2O)   :: s2o_op
        TYPE (BKG_DATA_TYPE)  :: bkg
        TYPE (ANOMALY_TYPE)   :: src_domain
        TYPE(POL_ORDER_TYPE)::porder
        COMPLEX(REALPARM),POINTER::J_src (:,:,:,:,:,:,:)
        LOGICAL :: success
        INTEGER :: src_type
        
        CALL LoadBackground(bkg,rc_op%mpi%comm,solver_ctl%input_data)

        CALL LOAD_DOMAIN_SHAPE(src_domain, "Source Domain",rc_op%mpi%comm, solver_ctl%input_data, src_type)
        CALL SET_BKG_LAYERS(bkg, src_domain)

        CALL LOAD_RECIEVERS(recvs, rc_op%mpi%comm, solver_ctl%input_data)
        CALL PREPARE_RECV_DOMAINS(recvs, src_domain, bkg)
#ifdef PWC_SOURCE
        porder%Nx=0
        porder%Ny=0
        porder%Nz=0
#else
        CALL LOAD_POLYNOMIAL_DATA(solver_ctl%input_data, porder)
#endif
        CALL PREPARE_OPERATOR_A2O(s2o_op, src_domain, bkg, recvs,&
            porder, rc_op%mpi%comm, rc_op%fftw_threads_ok);
        freq=GET_FREQ_BY_INDEX(Ifreq, rc_op%mpi%comm, solver_ctl%input_data)
        CALL Set_Freq(s2o_op%col%bkg, freq)
        CALL CalcRecalculationGreenTensor(s2o_op)
        
        CALL CALC_FFT_OF_A2O_KERNEL(s2o_op)


        CALL SET_FAKE_CONDUCTIVITY_FOR_QUASI_1D(s2o_op)
        CALL ALLOCATE_EH(s2o_op, Et, Ht)
#ifndef PWC_SOURCE
        IF (solver_ctl%SOLVE_EQUATION) THEN
            J_src=>J_src0
        ELSE
#endif
            J_src=>ALLOCATE_E(s2o_op)
            IF (s2o_op%real_space) THEN
                CALL LOAD_SOURCE(s2o_op%mpi%real_comm, solver_ctl%input_data,Ifreq, J_src, success)
            ENDIF
#ifndef PWC_SOURCE
        ENDIF
#endif
        CALL ReCalculation(s2o_op, J_src, Et, Ht)
        IF (solver_ctl%PROBLEM_TYPE==Q1D) THEN

            rc_op=s2o_op
            IF (solver_ctl%AT_STATIONS_ONLY) THEN
                IF (s2o_op%mpi%me==0) THEN
                    CALL LoadStations(TRIM(solver_ctl%PATH_FOR_STATIONS),rc_op%stations)
                ENDIF
            ENDIF
            IF (s2o_op%mpi%me==0) THEN
                rc_op%bounds_x=GET_RECV_LAT_BOUNDARIES("X", solver_ctl%input_data)
                rc_op%bounds_y=GET_RECV_LAT_BOUNDARIES("Y", solver_ctl%input_data)
            ENDIF
            CALL ALLOCATE_EH(s2o_op, Et_out, Ht_out)
            IF (s2o_op%real_space) THEN
                CALL CUT_EM(s2o_op, 1, Et, Ht, Et_out, Ht_out)
            ENDIF
        ELSE
            IF (s2o_op%real_space .AND. .NOT. rc_op%real_space) THEN
                PRINT*, "???", s2o_op%mpi%me, rc_op%mpi%me
            ENDIF
            IF (s2o_op%real_space) THEN
                CALL CUT_EM(s2o_op, src_type, Et, Ht, Et_out, Ht_out)
            ENDIF
        ENDIF

        CALL DELETE_OPERATOR_A2O(s2o_op)
#ifndef PWC_SOURCE
        IF ( .NOT. solver_ctl%SOLVE_EQUATION .AND.  ASSOCIATED(J_src))  DEALLOCATE(J_src)
#else
        IF ( ASSOCIATED(J_src))  DEALLOCATE(J_src)
#endif
        IF ( ASSOCIATED(Et)) DEALLOCATE(Et)
        IF ( ASSOCIATED(Ht)) DEALLOCATE(Ht)
    ENDSUBROUTINE

    SUBROUTINE CUT_EM(s2o_op, src_type, Et, Ht, Et_out, Ht_out)
        TYPE(Operator_A2O), INTENT(IN) :: s2o_op
        INTEGER, INTENT(IN)::src_type
        COMPLEX(REALPARM), INTENT(IN) :: Et(:,:,:,:),Ht(:,:,:,:)
        COMPLEX(REALPARM), INTENT(INOUT) :: Et_out(:,:,:,:),Ht_out(:,:,:,:)
        INTEGER :: NNx(2), NNy(2), N, Ny1, Ny2, I
	INTEGER :: S1(4), S2(4)
	    S1=SHAPE(Et_out)
	    S2=SHAPE(Ht_out)
	    IF (ANY(S1/=S2)) STOP 333
            SELECT CASE(src_type)
            CASE(1)
                Et_out=Et
                Ht_out=Ht
            CASE(4)
                NNx(1)=s2o_op%Nx/4+1
                NNx(2)=s2o_op%Nx-NNx(1)+1

                NNy(1)=s2o_op%Ny/4+1
                NNy(2)=s2o_op%Ny-NNy(1)+1

                N=SIZE(Et_out)/SIZE(Et_out,4)
                Ny1=s2o_op%Ny_loc
                Ny2=Ny1/2

                CALL CUT_ARRAY_ALONG_Y(N,  NNy,  Ny1, Ny2,&
                    s2o_op%mpi%real_comm,&
                    Et(:,:, NNx(1) : NNx(2), :),&
                    Et_out)

                CALL CUT_ARRAY_ALONG_Y(N,  NNy,  Ny1, Ny2,&
                    s2o_op%mpi%real_comm,&
                    Ht(:,:, NNx(1) : NNx(2), :),&
                    Ht_out)
            CASE DEFAULT
                STOP 55
            ENDSELECT

    ENDSUBROUTINE

    SUBROUTINE SAVE_EM_FIELDS(rc_op,solver_ctl,Ea,Ha,Et,Ht,Fbkg,fname,freq)
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        TYPE(SOLVER_CTL_TYPE),INTENT(IN)::solver_ctl
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Ea(:,:,:,:),Ha(:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Fbkg(:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Et(:,:,:,:)
        COMPLEX(REALPARM),POINTER,INTENT(IN)::Ht(:,:,:,:)
        CHARACTER(len=*),INTENT(IN)::fname
        REAL(REALPARM)::freq
        INTEGER::Nr,Ir
        TYPE(ANOMALY_TYPE)::anomaly
        REAL(DOUBLEPARM)::time
        INTEGER(MPI_CTL_KIND)::IERROR


        IF (rc_op%real_space) THEN
            Nr=SIZE(Ea,1)
            IF (ASSOCIATED(Fbkg)) THEN
                IF ((SIZE(Fbkg,3)==1).AND.(SIZE(Fbkg,4)==1)) THEN
                    DO Ir=1,Nr
                        Et(Ir,EX,:,:)=Ea(Ir,EX,:,:)+Fbkg(Ir,EX,1,1)
                        Et(Ir,EY,:,:)=Ea(Ir,EY,:,:)+Fbkg(Ir,EY,1,1)
                        Et(Ir,EZ,:,:)=Ea(Ir,EZ,:,:)+Fbkg(Ir,EZ,1,1)

                        Ht(Ir,HX,:,:)=Ha(Ir,HX,:,:)+Fbkg(Ir,HX,1,1)
                        Ht(Ir,HY,:,:)=Ha(Ir,HY,:,:)+Fbkg(Ir,HY,1,1)
                        Ht(Ir,HZ,:,:)=Ha(Ir,HZ,:,:)+Fbkg(Ir,HZ,1,1)
                    ENDDO
                ELSE
                    Et=Ea+Fbkg(:,EX:EZ,:,:)
                    Ht=Ha+Fbkg(:,HX:HZ,:,:)
                ENDIF
            ELSEIF ( solver_ctl%PROBLEM_TYPE/=Q1D  .AND. .NOT. solver_ctl%COMPUTE_ONLY_ANOMALOUS_EM) THEN
                    Et=Et+Ea 
                    Ht=Ht+Ha
            ENDIF
            anomaly=GET_ANOMALY(rc_op)
            time=GetTime()
            IF (solver_ctl%SAVE_ONLY_TOTAL_EM  )  THEN
                IF (solver_ctl%AT_STATIONS_ONLY) THEN
                    CALL SaveOutputOneFile_SingleType("t", Et, Ht,anomaly, rc_op%recvs, &
                        freq, rc_op%mpi%real_comm, trim(solver_ctl%PATH_FOR_EM_SAVE)//fname,&
                        rc_op%bounds_x, rc_op%bounds_y, rc_op%stations)
                ELSE
                    CALL SaveOutputOneFile_SingleType("t", Et, Ht,anomaly, rc_op%recvs, &
                        freq, rc_op%mpi%real_comm, trim(solver_ctl%PATH_FOR_EM_SAVE)//fname,&
                        rc_op%bounds_x, rc_op%bounds_y)
                ENDIF
            ELSEIF (solver_ctl%COMPUTE_ONLY_ANOMALOUS_EM) THEN
                IF (solver_ctl%AT_STATIONS_ONLY) THEN
                    CALL SaveOutputOneFile_SingleType("a", Ea, Ha, anomaly, rc_op%recvs, &
                        freq, rc_op%mpi%real_comm, trim(solver_ctl%PATH_FOR_EM_SAVE)//fname,&
                        rc_op%bounds_x, rc_op%bounds_y, rc_op%stations)
                ELSE
                    CALL SaveOutputOneFile_SingleType("a", Ea, Ha, anomaly, rc_op%recvs, &
                        freq, rc_op%mpi%real_comm, trim(solver_ctl%PATH_FOR_EM_SAVE)//fname,&
                        rc_op%bounds_x, rc_op%bounds_y)
                ENDIF

            ELSEIF (solver_ctl%AT_STATIONS_ONLY) THEN
                CALL SaveOutputOneFile(Ea,Et,Ha,Ht,anomaly,rc_op%recvs,&
                    &freq,rc_op%mpi%real_comm,trim(solver_ctl%PATH_FOR_EM_SAVE)//fname,rc_op%stations)
            ELSE
                CALL SaveOutputOneFile(Ea,Et,Ha,Ht,anomaly,rc_op%recvs,&
                    &freq,rc_op%mpi%real_comm,trim(solver_ctl%PATH_FOR_EM_SAVE)//fname)
            ENDIF
            CALL MPI_BARRIER(rc_op%mpi%real_comm,IERROR)    
            time=GetTime()-time
            CALL PRINT_CALC_TIME("Save EM fields in",time) 
            CALL DELETE_ANOMALY(anomaly)
        ENDIF
    ENDSUBROUTINE
    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_IE_SCALAR(ie_op,siga,freq)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        REAL(REALPARM),INTENT(IN),POINTER::siga(:,:,:)
        REAL(REALPARM),INTENT(IN)::freq
        REAL(REALPARM)::w
        INTEGER::Ix,Iy,Iz
        ie_op%UPSCALING=.FALSE.
        IF (ie_op%real_space) THEN
            IF (ASSOCIATED(ie_op%csiga)) DEALLOCATE(ie_op%csiga)
            ALLOCATE(ie_op%csiga(ie_op%Nx,ie_op%Ny_loc,ie_op%col%Nz))
            w=freq*PI*R_TWO
            DO Iz=1,ie_op%col%Nz
                DO Iy=1,ie_op%Ny_loc
                    DO Ix=1,ie_op%Nx
#ifndef NO_DISPLACEMENT_CURRENTS
                        ie_op%csiga(Ix,Iy,Iz)=siga(Iz,Ix,Iy)-C_IONE*w*EPS0  
#else
                        ie_op%csiga(Ix,Iy,Iz)=siga(Iz,Ix,Iy)    
#endif
                    ENDDO
                ENDDO
            ENDDO
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_IE_TENSOR(ie_op,GammaT)
        TYPE(Operator_A2A),INTENT(INOUT)::ie_op
        COMPLEX(REALPARM),INTENT(IN),POINTER::GammaT(:,:,:,:,:)
        REAL(REALPARM)::w
        INTEGER::Ix,Iy,Iz,Nc
        ie_op%UPSCALING=.TRUE.
        IF (ie_op%real_space) THEN
            IF (ASSOCIATED(ie_op%csiga)) DEALLOCATE(ie_op%csiga)
            IF (ASSOCIATED(ie_op%GammaT)) DEALLOCATE(ie_op%GammaT)
            Nc=SIZE(GammaT,1)
            ALLOCATE(ie_op%GammaT(Nc,Nc,ie_op%col%Nz,ie_op%Nx,ie_op%Ny_loc))
            ie_op%GammaT=GammaT
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_RC_SCALAR(rc_op,siga,freq)
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        REAL(REALPARM),INTENT(IN),POINTER::siga(:,:,:)
        REAL(REALPARM),INTENT(IN)::freq
        REAL(REALPARM)::w
        INTEGER::Ix,Iy,Iz
        rc_op%UPSCALING=.FALSE.
        IF (rc_op%real_space) THEN
            IF (ASSOCIATED(rc_op%csiga)) DEALLOCATE(rc_op%csiga)
            ALLOCATE(rc_op%csiga(rc_op%Nx,rc_op%Ny_loc,rc_op%col%Nz))
            w=freq*PI*2
            DO Iz=1,rc_op%col%Nz
                DO Iy=1,rc_op%Ny_loc
                    DO Ix=1,rc_op%Nx
#ifndef NO_DISPLACEMENT_CURRENTS
                        rc_op%csiga(Ix,Iy,Iz)=siga(Iz,Ix,Iy)-C_IONE*w*EPS0  
#else
                        rc_op%csiga(Ix,Iy,Iz)=siga(Iz,Ix,Iy)    
#endif
                    ENDDO
                ENDDO
            ENDDO
        ENDIF

    ENDSUBROUTINE
    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_RC_TENSOR(rc_op,GammaT)
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        COMPLEX(REALPARM),INTENT(IN),POINTER::GammaT(:,:,:,:,:)
        REAL(REALPARM)::w
        INTEGER::Ix,Iy,Iz,Nc
        rc_op%UPSCALING=.TRUE.
        IF (rc_op%real_space) THEN
            IF (ASSOCIATED(rc_op%csiga)) DEALLOCATE(rc_op%csiga)
            IF (ASSOCIATED(rc_op%GammaT)) DEALLOCATE(rc_op%GammaT)
            Nc=SIZE(GammaT,1)
            ALLOCATE(rc_op%GammaT(Nc,Nc,rc_op%col%Nz,rc_op%Nx,rc_op%Ny_loc))
            rc_op%GammaT=GammaT
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE SET_FAKE_CONDUCTIVITY_FOR_QUASI_1D(rc_op)
        TYPE(Operator_A2O),INTENT(INOUT)::rc_op
        INTEGER::Ix,Iy,Iz
        rc_op%UPSCALING=.FALSE.
        IF (rc_op%real_space) THEN
            IF (ASSOCIATED(rc_op%csiga)) DEALLOCATE(rc_op%csiga)
            ALLOCATE(rc_op%csiga(rc_op%Nx,rc_op%Ny_loc,rc_op%col%Nz))
            DO Iz=1,rc_op%col%Nz
                DO Iy=1,rc_op%Ny_loc
                    DO Ix=1,rc_op%Nx
                        rc_op%csiga(Ix,Iy,Iz)=C_ONE+rc_op%csigb(Iz)
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
    ENDSUBROUTINE


    FUNCTION FREQ_TO_STRING(freq) RESULT(fstr)
        REAL(REALPARM),INTENT(IN)::freq
        CHARACTER(len=22)::fstr
        INTEGER::I
        WRITE (fstr,'(F22.10)') freq
        DO I=1,11
            IF (fstr(I:I)==' ') fstr(I:I)='0'
        ENDDO
    ENDFUNCTION

    FUNCTION NAME_BY_TYPE(ptype,pol) RESULT(str)
        INTEGER(KIND(MT)),INTENT(IN)::ptype
        INTEGER,INTENT(IN)::pol
        CHARACTER(len=DEFAULT_STRING_LEN)::str
        SELECT CASE(ptype)
        CASE(MT) 
            IF (pol==EX) THEN
                str="MT_PX"
            ELSEIF(pol==EY) THEN
                str="MT_PY"
            ELSE
                STOP
            ENDIF
        CASE(RHS)
            WRITE (str, '(A, I0.5)') "RHS_", pol
        CASE(Q1D)
            str="QUASI_1D" 
        CASE(DIST_SRC)
            str="DIST_SRC"
        CASE (TESTS) 
        CASE DEFAULT
            str="NOT_IMPLEMENTED"
        ENDSELECT
    ENDFUNCTION


    SUBROUTINE PRINT_SOLVER_CTL(solver_ctl)
        TYPE(SOLVER_CTL_TYPE),INTENT(IN)::solver_ctl
        CALL Logger("Problem: "//trim(solver_ctl%PROBLEM))
        IF (solver_ctl%SOLVE_EQUATION) THEN
            CALL LOGGER("IE equation will be solved")
        ELSE
            CALL LOGGER("IE equation will NOT be solved")
        ENDIF

        IF (solver_ctl%LOAD_SOLUTION) THEN
            CALL LOGGER("Previous solution will be loaded as initial guess")
            CALL LOGGER("Path for loaded solution: "//trim(solver_ctl%PATH_FOR_IE_LOAD))
        ENDIF
        IF (solver_ctl%SAVE_SOLUTION) THEN
            CALL LOGGER("IE solution  will be saved ")
            CALL LOGGER("Path to save solution: "//trim(solver_ctl%PATH_FOR_IE_SAVE))
        ENDIF

        IF (solver_ctl%COMPUTE_EM_FIELD) THEN
            CALL LOGGER("EM field at recievers will be computed ")
            CALL LOGGER("Path for EM output: "//trim(solver_ctl%PATH_FOR_EM_SAVE))
        ENDIF
        IF (solver_ctl%COMPUTE_ONLY_ANOMALOUS_EM) THEN
            CALL LOGGER("Only anomalous EM fields will be computed ")
        ENDIF

        IF (solver_ctl%SAVE_ONLY_TOTAL_EM) THEN
            CALL LOGGER("Only TOTAL EM fields will be stored to disk ")
        ENDIF
        IF (solver_ctl%AT_STATIONS_ONLY) THEN
            CALL LOGGER("EM field at recievers will be stored only&
                    &for stations ")
            CALL LOGGER("Path for stations: "//trim(solver_ctl%PATH_FOR_STATIONS))
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE CUT_ARRAY_ALONG_Y(N,  Ny_out,  N_in, N_out, comm,  A,  B)
        INTEGER, INTENT(IN) :: N, N_in, N_out
        INTEGER, INTENT(IN) :: Ny_out(2)
        INTEGER(MPI_CTL_KIND), INTENT(IN) :: comm
        COMPLEX(REALPARM), INTENT(IN) :: A(N, N_in)
        COMPLEX(REALPARM), INTENT(INOUT) ::  B(N, N_out)
        INTEGER :: I, I_in_glob, I_out_glob, L, K_send
        INTEGER(MPI_CTL_KIND)::me, Np, IERROR
        INTEGER(MPI_CTL_KIND):: requests_recv(N_out)
        INTEGER(MPI_CTL_KIND):: requests_send(N_in)
        CALL MPI_COMM_RANK(comm, me, IERROR)
        CALL MPI_COMM_SIZE(comm, Np, IERROR)
        DO I=1, N_out
            I_out_glob=me*N_out+I
            CALL  MPI_IRECV(B(:, I), N, MPI_DOUBLE_COMPLEX, MPI_ANY_SOURCE, I_out_glob, &
                &comm, requests_recv(I),IERROR)
        ENDDO
        K_send=0
        DO I=1, N_in
            I_in_glob=me*N_in+I
            IF (I_in_glob>=Ny_out(1) .AND. I_in_glob<=Ny_out(2)) THEN
                K_send=K_send+1
                I_out_glob=I_in_glob-Ny_out(1)+1
                L=(I_out_glob-1)/N_out
                CALL  MPI_ISEND(A(:,I), N, MPI_DOUBLE_COMPLEX,&
                    L, I_out_glob,&
                    &comm,requests_send(K_send),IERROR)
            ENDIF
        ENDDO

        CALL MPI_WAITALL(N_out, requests_recv,  MPI_STATUSES_IGNORE, IERROR)
        IF (K_send>0) &
            &        CALL MPI_WAITALL(K_send, requests_send(1:K_send),  MPI_STATUSES_IGNORE, IERROR)
    ENDSUBROUTINE

ENDMODULE
