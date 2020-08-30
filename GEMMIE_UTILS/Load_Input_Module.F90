!Copyright (c) 2016 Mikhail Kruglyakov 
!This file is part of GIEM2G.
!
!GIEM2G is free software: you can redistribute it and/or modify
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

MODULE LOAD_INPUT_MODULE
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE MODIFIED_FUNCTIONS_MODULE, ONLY: DEG2RAD
    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE
    USE PROCESS_JSON
    USE RADIAL_DATA_TYPES_MODULE
    USE CTL_TYPES
    USE IO_UTILITIES
    USE INTEGRATION_TRICKS, ONLY: SET_HIGH_LATTITUDES
    IMPLICIT NONE

    INTEGER, PARAMETER,PRIVATE :: Double_P = SELECTED_REAL_KIND(15)

    INTEGER,PARAMETER,PRIVATE:: PROBLEM_NAME_LEN=50
    CHARACTER(LEN=PROBLEM_NAME_LEN),PARAMETER::PROBLEM_GLOBAL_SPH="GLOBAL SPH"
    CHARACTER(LEN=PROBLEM_NAME_LEN),PARAMETER::PROBLEM_GLOBAL_DSTS="GLOBAL DISTRIBUTED SOURCE"
    CHARACTER(LEN=PROBLEM_NAME_LEN),PARAMETER::PROBLEM_GLOBAL_RHS="RHS"
    CHARACTER(LEN=PROBLEM_NAME_LEN),PARAMETER::PROBLEM_NAMES(3)=&
        &[PROBLEM_GLOBAL_SPH,PROBLEM_GLOBAL_DSTS,PROBLEM_GLOBAL_RHS]
    INTEGER,PARAMETER,PRIVATE::NOT_IMPLEMENTED=2


    INTERFACE LOAD_ARRAY_BIN
        MODULE PROCEDURE LOAD_COMPLEX_ARRAY_3
        MODULE PROCEDURE LOAD_COMPLEX_ARRAY_4
        MODULE PROCEDURE LOAD_COMPLEX_ARRAY_5
        MODULE PROCEDURE LOAD_COMPLEX_ARRAY_BIN_SERIAL
    ENDINTERFACE

CONTAINS

    FUNCTION LOAD_SOLVER_CTL(input_data,implemented) RESULT(solver_ctl)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (SOLVER_CTL_TYPE)::solver_ctl
        LOGICAL,INTENT(OUT),OPTIONAL::implemented
        TYPE(FSON_VALUE), POINTER :: test_item
        LOGICAL::tmp
        solver_ctl%input_data=>input_data
        solver_ctl%PROBLEM="GLOBAL SPH"
        solver_ctl%SOLVE_EQUATION=.TRUE.
        solver_ctl%SAVE_SOLUTION=.TRUE.
        solver_ctl%LOAD_SOLUTION=.TRUE.
        solver_ctl%PATH_FOR_IE_SAVE="."
        solver_ctl%PATH_FOR_IE_LOAD="."
        solver_ctl%COMPUTE_EM_FIELD=.TRUE.
        solver_ctl%AT_STATIONS_ONLY=.FALSE.
        solver_ctl%PATH_FOR_STATIONS="./Stations.dat"
        solver_ctl%PATH_FOR_EM_SAVE="."

        CALL FSON_GET(input_data, "Problem type", test_item)
        IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,&
            & "", solver_ctl%PROBLEM)
        IF (PRESENT(implemented))    THEN
            implemented=IS_IMPLEMENTED(trim(solver_ctl%PROBLEM))
            IF (.NOT. implemented) RETURN
        ENDIF
        CALL FSON_GET(input_data, "Solve Equation", test_item)
        IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,&
            & "", solver_ctl%SOLVE_EQUATION)

        IF (solver_ctl%SOLVE_EQUATION) THEN
            CALL FSON_GET(input_data, "Save Solution", test_item)
            IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,&
                & "",solver_ctl%SAVE_SOLUTION)
            CALL FSON_GET(input_data, "Load Solution", test_item)
            IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,&
                & "",solver_ctl%LOAD_SOLUTION)
        ELSE
            solver_ctl%SAVE_SOLUTION=.FALSE.
            solver_ctl%LOAD_SOLUTION=.FALSE.
        ENDIF

        IF (solver_ctl%SAVE_SOLUTION) THEN
            CALL FSON_GET(input_data, "IE solver output", test_item)
            IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,&
                & "",solver_ctl%PATH_FOR_IE_SAVE)
            CALL MK_DIR(solver_ctl%PATH_FOR_IE_SAVE)
        ENDIF
        CALL FSON_GET(input_data, "Recalculate Fields", test_item)
        IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,&
            & "", solver_ctl%COMPUTE_EM_FIELD)
        IF (solver_ctl%COMPUTE_EM_FIELD ) THEN
            CALL FSON_GET(input_data, "EM output", test_item)
            IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,&
                & "",solver_ctl%PATH_FOR_EM_SAVE)
            CALL MK_DIR(solver_ctl%PATH_FOR_EM_SAVE)
            CALL FSON_GET(input_data, "Save all output", test_item)
            IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item, "",tmp)
            solver_ctl%AT_STATIONS_ONLY=.NOT. tmp
            IF (.NOT. solver_ctl%SOLVE_EQUATION) solver_ctl%LOAD_SOLUTION=.TRUE.
            CALL FSON_GET(input_data, "Load Solution", test_item)
            IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item,&
                & "",solver_ctl%LOAD_SOLUTION)
        ENDIF

        IF (solver_ctl%AT_STATIONS_ONLY ) THEN
            CALL FSON_GET(input_data, "Stations", test_item)
            IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item, "",solver_ctl%PATH_FOR_STATIONS)
        ENDIF
        IF (solver_ctl%LOAD_SOLUTION) THEN
            CALL FSON_GET(input_data, "IE solver input", test_item)
            IF (ASSOCIATED(test_item)) CALL FSON_GET(test_item, "",solver_ctl%PATH_FOR_IE_LOAD)
            CALL MK_DIR(solver_ctl%PATH_FOR_IE_LOAD)
        ENDIF
        CALL FSON_GET(input_data, "", solver_ctl%input_data)
    ENDFUNCTION


    SUBROUTINE Load_Background(input_data,sigma,r, Sphere_Radius )
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        REAL(DP),ALLOCATABLE,INTENT(OUT)::r(:),sigma(:)
        REAL(DP), INTENT(OUT) ::Sphere_Radius
        INTEGER::N,I
        REAL(Double_P),ALLOCATABLE::sg(:),t(:)
        CALL FSON_GET(input_data, "Model Radius", Sphere_Radius)
        CALL FSON_GET(input_data, "Background.Conductivity", sg)
        N=SIZE(sg);
        ALLOCATE(sigma(N))
        sigma=sg(N:1:-1)
        ALLOCATE(r(N))
        r(N)=Sphere_Radius
        IF (N>1) THEN
            CALL FSON_GET(input_data, "Background.Thickness", t)
            IF ( (N-SIZE(t))/=1 )    THEN
                CALL LOGGER("INCONSISTENT BACKGROUND!")
                STOP
            ENDIF
            IF (t(1)<0) THEN
                r(N)=Sphere_Radius-t(1)
                t(1)=-t(1)
            ENDIF
            DO I=1,N 
                IF (t(I)>0) EXIT
                r(N)=r(N)-t(I)
                t(I)=-t(I)
            ENDDO
            DO I=N-1,1,-1
                r(I)=r(I+1)-t(N-I)
            ENDDO
            DEALLOCATE(t)
        ENDIF
    ENDSUBROUTINE

    FUNCTION Load_Anomaly_Shape(input_data) RESULT(Anomaly)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE(DOMAIN_SHAPE_TYPE)::Anomaly

        TYPE(FSON_VALUE), POINTER :: ap
        INTEGER::I
        REAL(DP),ALLOCATABLE::thetas(:),d(:)
        REAL(DP)::Sphere_Radius,phi0
        REAL(DP)::dtheta,dphi
        TYPE(FSON_VALUE), POINTER :: check
        CALL FSON_GET(input_data, "Model Radius", Sphere_Radius)
        CALL FSON_GET(input_data, "Anomaly", ap)

        CALL FSON_GET(ap, "Globe", check)
        IF (ASSOCIATED(check))    CALL FSON_GET(check, "",Anomaly%Globe)
        CALL FSON_GET(ap, "Nphi", Anomaly%Nphi)
        CALL FSON_GET(ap, "Nr", Anomaly%Nr)
        CALL FSON_GET(ap, "Ntheta", check)
        IF (ASSOCIATED(check))    CALL FSON_GET(check, "",Anomaly%Ntheta)

        CALL FSON_GET(ap, "Thetas", check)
        IF (ASSOCIATED(check))    CALL FSON_GET(check, "",thetas)
        IF (Anomaly%Ntheta<0) THEN
            Anomaly%Ntheta=SIZE(thetas)-1
        ELSEIF (Anomaly%Ntheta>0) THEN
            ALLOCATE(Anomaly%thetas(0:Anomaly%Ntheta))
        ELSE
            CALL LOGGER("Something wrong with cells along theta")
            STOP
        ENDIF
        IF (Anomaly%Globe) THEN
            Anomaly%dphi=R_TWO*PI/Anomaly%Nphi
            Anomaly%PHI_TYPE=PHI_GLOBE
            IF (SIZE(thetas)==1) THEN
                dtheta=PI/Anomaly%Ntheta
                Anomaly%thetas(0)=R_ZERO
                DO I=1, Anomaly%Ntheta-1
                    Anomaly%thetas(I)=I*dtheta
                ENDDO
                Anomaly%thetas(Anomaly%Ntheta)=PI
            ELSEIF (Anomaly%Ntheta==SIZE(thetas)-1) THEN
                Anomaly%thetas=thetas
            ELSE 
                CALL LOGGER("Inconsistent data for theta")
                STOP
            ENDIF
        ELSE
            Anomaly%PHI_TYPE=PHI_LOC_SYMM
            CALL FSON_GET(ap, "dphi", dphi)
            CALL FSON_GET(ap, "Start phi", check)
            phi0=R_ZERO
            IF (ASSOCIATED(check))    CALL FSON_GET(check, "",phi0)
            Anomaly%dphi=DEG2RAD(dphi)
            Anomaly%phi0=DEG2RAD(phi0)
            IF (SIZE(thetas)==1) THEN
                dtheta=PI/Anomaly%Ntheta
                Anomaly%thetas(0)=R_ZERO
                DO I=1, Anomaly%Ntheta-1
                    Anomaly%thetas(I)=I*dtheta
                ENDDO
                Anomaly%thetas(Anomaly%Ntheta)=PI
            ELSEIF (Anomaly%Ntheta/=SIZE(thetas)-1) THEN
                CALL LOGGER("Inconsistent data for theta")
                STOP
            ELSE
                Anomaly%thetas=DEG2RAD(thetas)
            ENDIF    
        ENDIF
        IF (ALLOCATED(thetas)) DEALLOCATE(thetas)
        CALL FSON_GET(ap, "rdepths", d)
        ALLOCATE(Anomaly%r(0:Anomaly%Nr))
        DO I=0,Anomaly%Nr
            Anomaly%r(I)=Sphere_Radius-d(I+1)
        ENDDO
        Anomaly%r=Anomaly%r(Anomaly%Nr:0:-1)
        DEALLOCATE(d)
    ENDFUNCTION

    SUBROUTINE LOAD_SOURCES_PARAMS(input_data, SRC_PRMS, OUT_PRMS)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (SOURCE_PARAMS_TYPE), ALLOCATABLE, INTENT(INOUT) :: SRC_PRMS(:)
        TYPE (OUTPUT_PARAMS_TYPE), ALLOCATABLE, INTENT(INOUT) :: OUT_PRMS(:)
        TYPE(FSON_VALUE), POINTER :: tmp
        TYPE(FSON_VALUE), POINTER :: check1,check2

        CHARACTER(len=:), ALLOCATABLE :: src_path
        CHARACTER(len=:), ALLOCATABLE :: res_path


        REAL(DP)::f
        INTEGER:: Nfreq, I, str_len

        CALL FSON_GET(input_data, "EM output", check1)
        IF (ASSOCIATED(check1)) THEN
            CALL GET_TRIMMED_STR(check1,"",res_path)
        ELSE
            ALLOCATE(CHARACTER(len=1)::res_path)
            res_path="."
        ENDIF

        CALL FSON_GET(input_data, "Sources path", check1)
        IF (ASSOCIATED(check1)) THEN
            CALL GET_TRIMMED_STR(check1,"",src_path)
        ELSE
            ALLOCATE(CHARACTER(len=1)::src_path)
            src_path="."
        ENDIF

        CALL FSON_GET(input_data, "Sources",tmp)
        Nfreq=FSON_VALUE_COUNT(tmp)
        ALLOCATE(SRC_PRMS(Nfreq))
        ALLOCATE(OUT_PRMS(Nfreq))

        DO I=1,Nfreq
            check1=>FSON_VALUE_GET(tmp, I)
            CALL FSON_GET(check1, "Frequency",check2)
            IF (ASSOCIATED(check2)) THEN
                CALL FSON_GET(check2, "",f)
                SRC_PRMS(I)%freq=f
            ELSE
                CALL FSON_GET(check1, "Period",check2)
                IF (ASSOCIATED(check2)) THEN
                    CALL FSON_GET(check2, "",f)
                    SRC_PRMS(I)%freq=R_ONE/f
                ELSE
                    CALL LOGGER_ERROR("Something wrong with frequencies")
                    CALL FINALIZE_GEMMIE()
                    STOP
                ENDIF
            ENDIF
            CALL GET_TRIMMED_STR(check1, "Source type", SRC_PRMS(I)%src_type)

            CALL GET_TRIMMED_STR(check1, "Source file", SRC_PRMS(I)%src_fname)
            CALL GET_TRIMMED_STR(check1, "Results file", OUT_PRMS(I)%fn_template)
            ALLOCATE(CHARACTER(len=LEN_TRIM(src_path)):: SRC_PRMS(I)%src_path)
            SRC_PRMS(I)%src_path =src_path
            ALLOCATE(CHARACTER(len=LEN_TRIM(res_path)):: OUT_PRMS(I)%out_path)
            OUT_PRMS(I)%out_path=res_path
            CALL FSON_GET(check1, "Initial guess",check2)
            IF (ASSOCIATED(check2)) THEN
                CALL GET_TRIMMED_STR(check1, "Initial guess", SRC_PRMS(I)%guess_path)
            ENDIF
        ENDDO
        CALL MK_DIR(OUT_PRMS(1)%out_path)
    ENDSUBROUTINE

    SUBROUTINE GET_TRIMMED_STR(input_data,path, res)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER(len=*), INTENT(IN) :: path
        CHARACTER(len=:), ALLOCATABLE, INTENT(INOUT) :: res
        CHARACTER(len=DEFAULT_STRING_LEN) :: str
        INTEGER:: N
        IF (ALLOCATED(res)) DEALLOCATE(res)
        CALL FSON_GET(input_data, path, str)
        str=ADJUSTL(str)
        N=LEN_TRIM(str)
        ALLOCATE(CHARACTER(len=N)::res)
        res=TRIM(str)
    ENDSUBROUTINE

    FUNCTION Load_FGMRES_Ctl(input_data) RESULT(fgmres_ctl)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (FGMRES_CTL_TYPE)::fgmres_ctl

        TYPE(FSON_VALUE), POINTER :: fgmres
        INTEGER :: buf_length,maxit,maxit_precond
        REAL(Double_P)::misfit
        IF (ASSOCIATED(input_data)) THEN
            CALL FSON_GET(input_data, "FGMRES",fgmres)
            CALL FSON_GET(fgmres, "OuterBufferSize",buf_length)
            CALL FSON_GET(fgmres, "InnerBufferSize",maxit_precond)
            CALL FSON_GET(fgmres, "MaxRestart",maxit)
            CALL FSON_GET(fgmres, "Tolerance",misfit)
            fgmres_ctl%misfit=misfit
            fgmres_ctl%fgmres_maxit=maxit
            fgmres_ctl%fgmres_buf=buf_length
            fgmres_ctl%gmres_buf=maxit_precond
        ENDIF
    ENDFUNCTION

    SUBROUTINE LOAD_RECIEVERS(input_data, recv_r, theta_r)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: recv_r(:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: theta_r(:)
        REAL(DP), ALLOCATABLE :: depths(:)
        REAL(DP) :: Sphere_Radius
        TYPE(FSON_VALUE), POINTER :: tmp
        TYPE(DOMAIN_SHAPE_TYPE)::Anomaly
        CALL FSON_GET(input_data, "Recievers.Depths", depths)
        CALL FSON_GET(input_data, "Model Radius", tmp)
        IF (ASSOCIATED(tmp)) THEN
            CALL FSON_GET(tmp, "", Sphere_Radius)
        ELSE
            Sphere_Radius=EARTH_MEAN_RADIUS
        ENDIF
        IF (ALLOCATED(recv_r)) DEALLOCATE(recv_r)
        ALLOCATE(recv_r(SIZE(depths)))
        recv_r=Sphere_Radius-depths
        CALL FSON_GET(input_data, "Recievers.Thetas", tmp)
        IF (ALLOCATED(theta_r)) DEALLOCATE(theta_r)
        IF (ASSOCIATED(tmp)) THEN
            CALL FSON_GET(input_data, "Recievers.Thetas", theta_r)
            theta_r=DEG2RAD(theta_r)
        ELSE
            Anomaly=Load_Anomaly_Shape(input_data)
            ALLOCATE(theta_r(Anomaly%Ntheta))
            theta_r=GET_INTERVALS_CENTRES(Anomaly%thetas)
        ENDIF
    ENDSUBROUTINE

    FUNCTION GET_INTERVALS_CENTRES(A) RESULT(RES)
        REAL(DP), INTENT(IN) :: A(0:)
        REAL(DP)             :: RES(1:SIZE(A)-1)
        RES=(A(0:SIZE(A)-2)+A(1:SIZE(A)-1))/R_TWO
    ENDFUNCTION

    FUNCTION IS_IMPLEMENTED(problem) RESULT(RES)
        CHARACTER(len=*),INTENT(IN)::problem
        LOGICAL::RES
        INTEGER::I
        RES=.TRUE.
        DO I=1,MIN(SIZE(PROBLEM_NAMES),NOT_IMPLEMENTED)
            IF (TRIM(problem)==TRIM(PROBLEM_NAMES(I))) RETURN
        ENDDO
        !-------------------- TESTS-------------------------------------!
        SELECT CASE(trim(problem))
        CASE ("TEST")
            RES=.TRUE.
        CASE DEFAULT
            RES=.FALSE.
        ENDSELECT

    ENDFUNCTION

    FUNCTION READ_COMPUTATIONAL_PARAMS(input_data) RESULT(cpt)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (COMPUTATIONAL_PARAMETERS_TYPE) :: cpt
        TYPE(FSON_VALUE), POINTER :: cpt_ptr,tmp
        
        REAL(DP) :: T1, T2, HL
        CALL FSON_GET(input_data, "Computational Parameters", cpt_ptr)
        CALL FSON_GET(cpt_ptr, "N",cpt%Nterms_IE)

        CALL FSON_GET(cpt_ptr, "N_RC",tmp)
        IF (ASSOCIATED (tmp)) THEN
            CALL FSON_GET(cpt_ptr, "N_RC",cpt%Nterms_RC)
        ELSE
            cpt%Nterms_RC=cpt%Nterms_IE
        ENDIF

        CALL FSON_GET(cpt_ptr,"Ngauss_IE_phi", cpt%Ng_IE_phi)
        CALL FSON_GET(cpt_ptr,"Ngauss_IE_theta", cpt%Ng_IE_theta)
        CALL FSON_GET(cpt_ptr,"Ngauss_RC_phi", cpt%Ng_RC_phi)
        CALL FSON_GET(cpt_ptr,"Ngauss_RC_theta", cpt%Ng_RC_theta)

        CALL SET_IF_DEFINED(cpt_ptr, "Use optimal conductivity",cpt%use_opt_cond)
        CALL SET_IF_DEFINED(cpt_ptr, "Use only lateral components",cpt%use_only_lat)

        CALL SET_IF_DEFINED(cpt_ptr, "No anomalies at poles",cpt%no_anomaly_at_poles)
        CALL SET_IF_DEFINED(cpt_ptr, "Dump tensors",cpt%dump_tensors)

        CALL FSON_GET(cpt_ptr, "Tensors",tmp)
        IF (ASSOCIATED(tmp)) THEN
            cpt%load_a2a_tensors=.TRUE.
            CALL GET_TRIMMED_STR(tmp, "path", cpt%tensors_path)
            CALL GET_TRIMMED_STR(tmp, "tag", cpt%tensors_tag)
        ELSE
            cpt%load_a2a_tensors=.FALSE.
        ENDIF



        CALL FSON_GET(cpt_ptr,"T1", T1)
        CALL FSON_GET(cpt_ptr,"T2", T2)

        CALL SET_SN_THRESHOLD(T1, T2)
        HL=6.0_DP
        CALL SET_IF_DEFINED(cpt_ptr, "High lattitudes", HL)
        CALL SET_HIGH_LATTITUDES(HL)
    ENDFUNCTION

    SUBROUTINE SET_IF_DEFINED(input_data, key, val)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER(len=*), INTENT(IN) :: key
        CLASS(*), INTENT(INOUT) :: val
        TYPE(FSON_VALUE), POINTER :: check
        
        CALL FSON_GET(input_data, key, check)
        IF (ASSOCIATED(check)) THEN
            SELECTTYPE (val) 
                TYPE IS (LOGICAL)
                    CALL FSON_GET(input_data, key, val)
                TYPE IS (REAL(DP))
                    CALL FSON_GET(input_data, key, val)
                TYPE IS (INTEGER)
                    CALL FSON_GET(input_data, key, val)
                ENDSELECT
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE LOAD_ANOMALOUS_CONDUCTIVITY(anomaly, mpi, input_data, siga)
        TYPE (DOMAIN_SHAPE_TYPE),INTENT(IN)::anomaly
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FSON_VALUE), POINTER, INTENT(IN) :: input_data
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: siga(:,:,:)
        CHARACTER(len=4096)::anomaly_sig
        REAL(DP),ALLOCATABLE::siga1(:)
        INTEGER :: Nloc(0:mpi%comm_size-1)
        INTEGER::I, U, Nc, L
        INTEGER :: ERR
        CHARACTER(len=2048)::ERR_MSG
        CHARACTER(len=1):: TMP
        Nloc=GET_SUB_ARRAYS_LENGTHS(anomaly%Nphi, mpi%comm_size)
        IF (ALLOCATED(siga)) DEALLOCATE(siga)
        ALLOCATE(siga(anomaly%Nr,anomaly%Ntheta,Nloc(mpi%me)))
        IF (mpi%master) THEN  
            ALLOCATE(siga1(anomaly%Nr*anomaly%Ntheta*MAXVAL(Nloc)))
            CALL FSON_GET(input_data, "Anomaly.Conductivity",anomaly_sig)
            CALL LOGGER('Loading sigma from '//trim(anomaly_sig))
            U=OPEN_FOR_READ(anomaly_sig)
            READ(UNIT=U, FMT=*, IOSTAT=ERR, IOMSG=ERR_MSG) siga
            IF (ERR /= 0 ) CALL ERROR_STOP("In file "//trim(anomaly_sig)//NEW_LINE('F')//trim(ERR_MSG))
            DO I=1, mpi%comm_size-1
                L=anomaly%Nr*anomaly%Ntheta*Nloc(I)
                READ(UNIT=U, FMT=*, IOSTAT=ERR, IOMSG=ERR_MSG) siga1(1:L)
                IF (ERR /= 0 ) CALL ERROR_STOP("In file "//trim(anomaly_sig)//NEW_LINE('F')//trim(ERR_MSG))
                Nc=anomaly%Nr*anomaly%Ntheta*Nloc(I)
                IF (Nc>0) CALL SEND_ARRAY(siga1(1:L), mpi,  I, I)
            ENDDO
            READ(UNIT=U, FMT=*, IOSTAT=ERR, IOMSG=ERR_MSG) TMP
            IF (ERR /= IOSTAT_END ) CALL LOGGER_ERROR("The conducitivity file "//trim(anomaly_sig)&
                //" is larger than one needs for anomaly")
            CLOSE(U)
            DEALLOCATE(siga1)
        ELSE
            Nc=anomaly%Nr*anomaly%Ntheta*Nloc(mpi%me)
            IF (Nc>0) CALL RECIEVE_ARRAY(mpi,  mpi%master_proc, mpi%me, siga)
        ENDIF

    ENDSUBROUTINE




    SUBROUTINE LOAD_SHS_BASED_SRC(SRC_PRMS, coeffs, mpi)
        TYPE (SOURCE_PARAMS_TYPE), INTENT(IN) :: SRC_PRMS
        COMPLEX(DP), INTENT(OUT), ALLOCATABLE :: coeffs(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: U
        INTEGER :: N, M
        INTEGER :: I, Nlines
        REAL(DP) :: x, y
        INTEGER :: ERR
        CHARACTER(len=2048)::ERR_MSG
        CHARACTER(len=LEN_TRIM(SRC_PRMS%src_path)+LEN_TRIM(SRC_PRMS%src_fname)+1) ::fname
        IF (mpi%master) THEN
            fname=SRC_PRMS%src_path//"/"//SRC_PRMS%src_fname
            U=OPEN_FOR_READ(fname)
            READ (UNIT=U, FMT=*) !Skip header
            N=-1
            Nlines=0
            DO
                READ(UNIT=U, FMT=*, IOSTAT=ERR, IOMSG=ERR_MSG) M
                IF (ERR == IOSTAT_END) EXIT
                IF (ERR /= 0 ) CALL ERROR_STOP("In file "//trim(fname)//NEW_LINE('F')//trim(ERR_MSG))
                N=MAX(N, M)
                Nlines=Nlines+1
            ENDDO
            IF (N<0) CALL ERROR_STOP("There are no SHS coefficients in file "//trim(fname))

            ALLOCATE(coeffs(-N:N, N))
            coeffs=C_ZERO
            REWIND( UNIT=U, IOSTAT=ERR, IOMSG=ERR_MSG) 
            READ (UNIT=U, FMT=*) !Skip header
            DO I=1, Nlines
                READ(UNIT=U, FMT=*, IOSTAT=ERR, IOMSG=ERR_MSG) N, M, x, y
                IF (ERR /= 0 ) CALL ERROR_STOP("In file "//trim(fname)//NEW_LINE('F')//trim(ERR_MSG))
                coeffs(M, N)= CMPLX(x,y, DP)
            ENDDO

            CLOSE(U)
        ENDIF
        CALL BROADCAST_FROM_MASTER(N, mpi)
        IF (mpi%master) THEN
            CALL BROADCAST_FROM_MASTER(coeffs, mpi)
        ELSE
            ALLOCATE(coeffs(-N:N, N))
            CALL BROADCAST_FROM_MASTER(coeffs, mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE LOAD_COMPLEX_ARRAY_3(fname, mpi, A)
        CHARACTER(len=*), INTENT(IN)::fname
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A(:,:,:)
        CALL LOAD_COMPLEX_ARRAY_BIN_E(fname, mpi,  SHAPE(A), A)
    ENDSUBROUTINE

    SUBROUTINE LOAD_COMPLEX_ARRAY_4(fname, mpi, A)
        CHARACTER(len=*), INTENT(IN)::fname
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A(:,:,:,:)
        CALL LOAD_COMPLEX_ARRAY_BIN_E(fname, mpi,  SHAPE(A), A)
    ENDSUBROUTINE

    SUBROUTINE LOAD_COMPLEX_ARRAY_5(fname, mpi, A)
        CHARACTER(len=*), INTENT(IN)::fname
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: A(:,:,:,:,:)
        CALL LOAD_COMPLEX_ARRAY_BIN_E(fname, mpi,  SHAPE(A), A)
    ENDSUBROUTINE

    SUBROUTINE LOAD_COMPLEX_ARRAY_BIN_E(fname, mpi, Ndims, A)
        CHARACTER(len=*), INTENT(IN)::fname
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER,  INTENT(IN) :: Ndims(:)
        COMPLEX(DP),  INTENT(INOUT) :: A(PRODUCT(Ndims))
        COMPLEX(DP), ALLOCATABLE :: A_tmp(:)
        INTEGER :: Ndims2(SIZE(Ndims))
        INTEGER :: K, U, N, M, L, I
        INTEGER :: loc_sizes(0:mpi%comm_size-1)
        N=SIZE(Ndims)
        IF (mpi%master) THEN 
            U=OPEN_FOR_BINARY_READ(fname=fname)
            READ(UNIT=U) K
            IF (K /= SIZE(Ndims)) THEN
                CALL LOGGER_ERROR("INCONSISTENT ARRAY SIZES!")
                STOP
            ENDIF
            READ(UNIT=U) Ndims2
            IF ( ANY( Ndims(1:N-1) /= Ndims2(1:N-1) ) ) THEN
                CALL LOGGER_ERROR("INCONSISTENT ARRAY SHAPES!")
                PRINT*, Ndims(1:N-1)
                PRINT*, Ndims2(1:N-1)
                STOP
            ENDIF
            M=Ndims2(N)
        ENDIF
        CALL BROADCAST_FROM_MASTER(M, mpi)
        loc_sizes=GET_SUB_ARRAYS_LENGTHS(M, mpi%comm_size)
        IF (loc_sizes(mpi%me) /= Ndims(N)) THEN
                CALL LOGGER_ERROR("INCONSISTENT ARRAYS SIZES IN THE CALL OF LOAD_COMPLEX_ARRAY!")
                STOP
        ENDIF
        IF (mpi%master) THEN
            READ(UNIT=U) A
            IF (mpi%comm_size /= 1) ALLOCATE(A_tmp(PRODUCT(Ndims(1:N-1))*MAXVAL(loc_sizes)))
            DO I=1, mpi%comm_size-1
                L=PRODUCT(Ndims(1:N-1))*loc_sizes(I)
                READ(UNIT=U) A_tmp(1:L)
                CALL SEND_ARRAY(A_tmp(1:L), mpi, I, I)
            ENDDO
            IF (ALLOCATED(A_tmp)) DEALLOCATE(A_tmp)
        ELSE
            L=PRODUCT(Ndims)
            CALL RECIEVE_ARRAY(mpi, mpi%master_proc, mpi%me, A(1:L))
        ENDIF
        IF (mpi%master) CLOSE(U)
    ENDSUBROUTINE

    SUBROUTINE LOAD_COMPLEX_ARRAY_BIN_SERIAL(fname,  Ndims, A)
        CHARACTER(len=*), INTENT(IN)::fname
        INTEGER,  INTENT(IN) :: Ndims(:)
        COMPLEX(DP),  INTENT(INOUT) :: A(PRODUCT(Ndims))
        INTEGER :: Ndims2(SIZE(Ndims))
        INTEGER :: K, U

        U=OPEN_FOR_BINARY_READ(fname=fname)
        READ(UNIT=U) K
        
        IF (K /= SIZE(Ndims)) THEN
            CALL LOGGER_ERROR("INCONSISTENT NUMBER OF DIMENSIONS!")
            CALL PRINTF_ERR("DIMENSIONS IN CALLER: ", SIZE(Ndims))
            CALL PRINTF_ERR("DIMENSIONS IN FILE: ", K)
            CALL FINALIZE_LOGGER()
            STOP
        ENDIF

        READ(UNIT=U) Ndims2

        IF ( ANY( Ndims /= Ndims2)) THEN
            CALL LOGGER_ERROR("INCONSISTENT ARRAY SHAPES!")
            CALL PRINTF_ERR("FIRST DIMENSIONS IN CALLER: ", Ndims)
            CALL PRINTF_ERR("FIRST DIMENSIONS IN FILE: ", Ndims2)
            CALL FINALIZE_LOGGER()
            STOP
        ENDIF

        READ(UNIT=U) A
        CLOSE(U)
    ENDSUBROUTINE


END MODULE
