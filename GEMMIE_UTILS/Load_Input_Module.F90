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
    USE LAYERED_MEDIA_MODULE
    USE CTL_TYPES_MODULE

    USE IO_UTILITIES
    USE Distributed_IO_Module
    USE INTEGRATION_TRICKS, ONLY: SET_HIGH_LATTITUDES
    IMPLICIT NONE
    
    PRIVATE
    INTEGER, PARAMETER,PRIVATE :: Double_P = SELECTED_REAL_KIND(15)
    
    INTEGER, PARAMETER, PRIVATE :: MAX_STRING_LEN=2048

    INTEGER,PARAMETER,PRIVATE:: PROBLEM_NAME_LEN=50
    CHARACTER(LEN=PROBLEM_NAME_LEN), PUBLIC, PARAMETER::PROBLEM_GLOBAL_3D="GLOBAL 3D"
    CHARACTER(LEN=PROBLEM_NAME_LEN), PUBLIC, PARAMETER::PROBLEM_GLOBAL_1D="GLOBAL QUASI 1D"
    CHARACTER(LEN=PROBLEM_NAME_LEN), PUBLIC, PARAMETER::PROBLEM_GLOBAL_TEST="TEST"
    CHARACTER(LEN=PROBLEM_NAME_LEN), PUBLIC, PARAMETER::PROBLEM_NAMES(*)=&
        &[PROBLEM_GLOBAL_3D, PROBLEM_GLOBAL_1D, PROBLEM_GLOBAL_TEST]

    INTEGER,PARAMETER,PRIVATE::NOT_IMPLEMENTED=SIZE(PROBLEM_NAMES)+1

    INTERFACE SET_IF_DEFINED
        MODULE PROCEDURE SET_IF_DEFINED_NOT_STR
        MODULE PROCEDURE SET_IF_DEFINED_STR
    ENDINTERFACE

    INTERFACE GET_SOURCE_FILE_NAME
        MODULE PROCEDURE GET_SOURCE_FILE_NAME1
        MODULE PROCEDURE GET_SOURCE_FILE_NAME2
    ENDINTERFACE
    
    PUBLIC :: LOAD_RUN_INPUT
    PUBLIC :: LOAD_SRC_INSIDE_ANOMALY
    PUBLIC :: LOAD_SRC_OUTSIDE_ANOMALY
    PUBLIC :: SET_NEW_BACKGROUND
    PUBLIC :: SET_NEW_ANOMALOUS_CONDUCTIVITY
CONTAINS

    SUBROUTINE LOAD_RUN_INPUT(run_data, mpi, success)
        TYPE (RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        LOGICAL, INTENT(OUT) :: success
        INTEGER :: IERROR
        CHARACTER (len=2048) :: ERR_MSG
        run_data%solver=LOAD_SOLVER_CTL(run_data%input_data, success)
        IF (.NOT. success) RETURN

        run_data%cpt=READ_COMPUTATIONAL_PARAMS(run_data%input_data)
        run_data%bkg=LOAD_BACKGROUND_DATA(run_data%input_data)
        run_data%Anomaly=Load_Domain_Shape(run_data%input_data, "Anomaly")

        run_data%Anomaly%Nphi_loc=GET_SUB_ARRAY_INDEXES(run_data%Anomaly%Nphi,&
            mpi%me, mpi%comm_size)

        run_data%work_bkg=run_data%bkg
        run_data%recvs=LOAD_RECIEVERS(run_data%input_data)

        IF (run_data%solver%PROBLEM/=PROBLEM_GLOBAL_1D) THEN

            CALL ADD_TO_BKG(run_data%Anomaly, run_data%work_bkg)
            CALL SET_BKG_INDEXES(run_data%work_bkg, run_data%anomaly)
            CALL LOAD_ANOMALOUS_CONDUCTIVITY_BIN(run_data%input_data, run_data%Anomaly, &
                mpi, run_data%siga, IERROR, ERR_MSG)
            IF (IERROR/=0) THEN
                CALL LOGGER_ERROR("Error during loading anomalous conductivity:")
                CALL LOGGER_ERROR(TRIM(ERR_MSG))
                CALL FINALIZE_GEMMIE()
                STOP 2
            ENDIF
            IF (run_data%cpt%use_opt_cond) THEN
                CALL SET_OPTIMAL_CONDUCTIVITY(run_data%siga, run_data%Anomaly,  mpi, run_data%work_bkg)
            ENDIF
        ELSE
            run_data%solver%SOLVE_EQUATION=.FALSE.
        ENDIF
        CALL LOAD_SOURCES_PARAMS(run_data%input_data, run_data%Sources, ierror)
        IF (ierror/=0) THEN;  success=.FALSE.; RETURN;  ENDIF

        CALL LOAD_SOURCES_DATA_VALUES(run_data%solver%INPUT_DIR, run_data%bkg%MainSphereRadius, run_data%Sources,&
             mpi, ierror)
        IF (ierror/=0) THEN;  success=.FALSE.; RETURN;  ENDIF

        run_data%fgmres_data=Load_FGMRES_Ctl(run_data%input_data)
    ENDSUBROUTINE

    FUNCTION LOAD_SOLVER_CTL(input_data,implemented) RESULT(solver_ctl)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (SOLVER_CTL_TYPE)::solver_ctl
        LOGICAL,INTENT(OUT),OPTIONAL::implemented
        
        solver_ctl%SOLVE_EQUATION=.TRUE.
        solver_ctl%SAVE_SOLUTION=.TRUE.

        solver_ctl%COMPUTE_EM_FIELD=.TRUE.
        solver_ctl%SAVE_SOLUTION=.TRUE.

        CALL SET_IF_DEFINED(input_data, "Problem type", &
            solver_ctl%PROBLEM, PROBLEM_GLOBAL_3D)

        IF (PRESENT(implemented))    THEN
            implemented=IS_IMPLEMENTED(trim(solver_ctl%PROBLEM))
            IF (.NOT. implemented) RETURN
        ENDIF

        CALL SET_IF_DEFINED(input_data, "Solve Equation", &
            solver_ctl%SOLVE_EQUATION)

        CALL SET_IF_DEFINED(input_data, "Save Solution", &
               solver_ctl%SAVE_SOLUTION)

        CALL SET_IF_DEFINED(input_data, "Input directory", &
            solver_ctl%INPUT_DIR, "")

        CALL SET_IF_DEFINED(input_data, "Output directory", &
            solver_ctl%OUTPUT_DIR, "")

        IF (solver_ctl%SAVE_SOLUTION) THEN
            IF (solver_ctl%OUTPUT_DIR /= "") &
                CALL MK_DIR(solver_ctl%OUTPUT_DIR)
        ENDIF

        CALL SET_IF_DEFINED(input_data, "Calculate EM fields", &
            solver_ctl%COMPUTE_EM_FIELD)

        CALL SET_IF_DEFINED(input_data, "Save EM fields", &
               solver_ctl%SAVE_EM_FIELDS)

        CALL SET_IF_DEFINED(input_data, "Calculate tensors only", &
            solver_ctl%ONLY_CALC_TENSORS)

    ENDFUNCTION
    
    SUBROUTINE SET_NEW_BACKGROUND(sigma, r, run_data, mpi, SphereRadius) 
        REAL(DP), INTENT(IN) :: sigma(:)
        REAL(DP), INTENT(IN) :: r(:)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(IN), OPTIONAL :: SphereRadius
        REAL(DP) :: Rm
        INTEGER :: N

        IF (PRESENT(SphereRadius)) THEN
            Rm=SphereRadius
        ELSE
            Rm=run_data%bkg%r(UBOUND(run_data%bkg%r,1))
        ENDIF
        IF (ALLOCATED(run_data%bkg%sigma)) DEALLOCATE(run_data%bkg%sigma)
        IF (ALLOCATED(run_data%bkg%r)) DEALLOCATE(run_data%bkg%r)
        IF (ALLOCATED(run_data%bkg%Layers)) DEALLOCATE(run_data%bkg%Layers)

        IF (ALLOCATED(run_data%work_bkg%sigma)) DEALLOCATE(run_data%work_bkg%sigma)
        IF (ALLOCATED(run_data%work_bkg%r)) DEALLOCATE(run_data%work_bkg%r)
        IF (ALLOCATED(run_data%work_bkg%Layers)) DEALLOCATE(run_data%work_bkg%Layers)

        run_data%bkg%Nl=-1
        run_data%bkg%normalized=.FALSE.

        run_data%work_bkg%Nl=-1
        run_data%work_bkg%normalized=.FALSE.
        N=SIZE(sigma)

        ALLOCATE(run_data%bkg%sigma(0:N-1))
        run_data%bkg%sigma=sigma
        ALLOCATE(run_data%bkg%r(N))
        run_data%bkg%r(N)=Rm
        run_data%bkg%r(1:N-1)=r

        run_data%work_bkg=run_data%bkg

        CALL ADD_TO_BKG(run_data%Anomaly, run_data%work_bkg)
        CALL SET_BKG_INDEXES(run_data%work_bkg, run_data%anomaly)

        IF (run_data%cpt%use_opt_cond) THEN
            CALL SET_OPTIMAL_CONDUCTIVITY(run_data%siga, run_data%Anomaly,&
                mpi, run_data%work_bkg)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_NEW_ANOMALOUS_CONDUCTIVITY(siga, run_data, mpi) 
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: N 
        IF (ALLOCATED(run_data%siga)) DEALLOCATE(run_data%siga)

        N=run_data%anomaly%Nphi_loc(2)-run_data%anomaly%Nphi_loc(1)

        ALLOCATE(run_data%siga(run_data%anomaly%Nr,run_data%anomaly%Ntheta, N))
        run_data%siga=siga
        IF (run_data%cpt%use_opt_cond) THEN
            CALL SET_OPTIMAL_CONDUCTIVITY(run_data%siga, run_data%Anomaly,&
                mpi, run_data%work_bkg)
        ENDIF
    ENDSUBROUTINE

    FUNCTION LOAD_BACKGROUND_DATA(input_data) RESULT(BKG)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (BACKGROUND_TYPE ) :: BKG

        REAL(DP) ::Sphere_Radius
        INTEGER::N,I

        REAL(Double_P),ALLOCATABLE::sg(:),t(:)
        Sphere_Radius=EARTH_MEAN_RADIUS

        CALL SET_IF_DEFINED(input_data, "Model Radius", Sphere_Radius)
        bkg%OUTSIDE_CONDUCTITY=OUTSIDE_CONDUCTITY
        CALL SET_IF_DEFINED(input_data, "Background.Space conductivity", bkg%OUTSIDE_CONDUCTITY )

        IF (IS_ABSOLUTE_INSULATOR .AND. bkg%OUTSIDE_CONDUCTITY /=R_ZERO) THEN
            CALL LOGGER("GEMMIE _ENFORCE_ ZERO conductivity and permittivity for the outspace!")
            CALL LOGGER("The value in Background.Space conductivty will be ignored !")
        ENDIF

        CALL FSON_GET(input_data, "Background.Conductivity", sg)
        N=SIZE(sg);
        ALLOCATE(BKG%sigma(0:N-1))
        BKG%sigma=sg(N: 1 :-1)
        ALLOCATE(BKG%r(N))
        BKG%r(N)=Sphere_Radius
        IF (N>1) THEN
            CALL FSON_GET(input_data, "Background.Thickness", t)
            IF ( (N-SIZE(t))/=1 )    THEN
                CALL LOGGER("INCONSISTENT BACKGROUND!")
                STOP
            ENDIF
            IF (t(1)<0) THEN
                BKG%r(N)=Sphere_Radius-t(1)
                t(1)=-t(1)
            ENDIF
            DO I=1,N 
                IF (t(I)>0) EXIT
                BKG%r(N)=BKG%r(N)-t(I)
                t(I)=-t(I)
            ENDDO
            DO I=N-1,1,-1
                BKG%r(I)=BKG%r(I+1)-t(N-I)
            ENDDO
            DEALLOCATE(t)
        ENDIF
        BKG%MainSphereRadius=BKG%r(N)
    ENDFUNCTION

    FUNCTION Load_Domain_Shape(input_data, domain_name, RE) RESULT(Domain)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER (len=*), INTENT(IN) :: domain_name
        REAL(DP), OPTIONAL, INTENT(IN) :: RE
        TYPE(DOMAIN_SHAPE_TYPE)::Domain

        TYPE(FSON_VALUE), POINTER :: ap
        INTEGER::I
        REAL(DP),ALLOCATABLE::thetas(:),d(:)
        REAL(DP)::Sphere_Radius,phi0
        REAL(DP)::dtheta,dphi
        TYPE(FSON_VALUE), POINTER :: check
        Sphere_Radius=EARTH_MEAN_RADIUS

        IF (PRESENT(RE)) Sphere_Radius=RE

        CALL SET_IF_DEFINED(input_data, "Model Radius", Sphere_Radius)
        CALL FSON_GET(input_data, domain_name, ap)
        
        CALL SET_IF_DEFINED(ap, "Radius of "//domain_name, Sphere_Radius)
        
        IF (PRESENT(RE)) THEN
            IF (Sphere_Radius>RE) THEN
                CALL LOGGER("The radius of "//domain_name//" MUST be not larger than Model Radius!")
                CALL FINALIZE_GEMMIE()
                STOP 18
            ENDIF
        ENDIF
        Domain%Globe=.TRUE.
        CALL SET_IF_DEFINED(ap, "Globe", Domain%Globe)

        CALL FSON_GET(ap, "Nphi", Domain%Nphi)
        CALL FSON_GET(ap, "Nr", Domain%Nr)
        

        Domain%Ntheta=-1
        CALL SET_IF_DEFINED(ap, "Ntheta",Domain%Ntheta)

        CALL FSON_GET(ap, "Thetas", check)
        IF (ASSOCIATED(check))    CALL FSON_GET(check, "",thetas)
        IF (Domain%Ntheta<0) THEN
            Domain%Ntheta=SIZE(thetas)-1
        ELSEIF (Domain%Ntheta>0) THEN
            ALLOCATE(Domain%thetas(0:Domain%Ntheta))
        ELSE
            CALL LOGGER("Something wrong with cells along theta")
            STOP
        ENDIF
        IF (Domain%Globe) THEN
            Domain%dphi=R_TWO*PI/Domain%Nphi
            Domain%PHI_TYPE=PHI_GLOBE
            IF (SIZE(thetas)==1) THEN
                dtheta=PI/Domain%Ntheta
                Domain%thetas(0)=R_ZERO
                DO I=1, Domain%Ntheta-1
                    Domain%thetas(I)=I*dtheta
                ENDDO
                Domain%thetas(Domain%Ntheta)=PI
            ELSEIF (Domain%Ntheta==SIZE(thetas)-1) THEN
                Domain%thetas=thetas
            ELSE 
                CALL LOGGER("Inconsistent data for theta")
                STOP
            ENDIF
        ELSE
            Domain%PHI_TYPE=PHI_LOC_SYMM
            CALL FSON_GET(ap, "dphi", dphi)
            CALL FSON_GET(ap, "Start phi", check)
            phi0=R_ZERO
            IF (ASSOCIATED(check))    CALL FSON_GET(check, "",phi0)
            Domain%dphi=DEG2RAD(dphi)
            Domain%phi0=DEG2RAD(phi0)

            IF (SIZE(thetas)==1) THEN
                dtheta=PI/Domain%Ntheta
                Domain%thetas(0)=R_ZERO
                DO I=1, Domain%Ntheta-1
                    Domain%thetas(I)=I*dtheta
                ENDDO
                Domain%thetas(Domain%Ntheta)=PI
            ELSEIF (Domain%Ntheta/=SIZE(thetas)-1) THEN
                CALL LOGGER("Inconsistent data for theta")
                STOP
            ELSE
                Domain%thetas=DEG2RAD(thetas)
            ENDIF    
        ENDIF
        IF (ALLOCATED(thetas)) DEALLOCATE(thetas)

        CALL FSON_GET(ap, "rdepths", d)
        ALLOCATE(Domain%r(0:Domain%Nr))
        DO I=0,Domain%Nr
            Domain%r(I)=Sphere_Radius-d(I+1)
        ENDDO
        Domain%r=Domain%r(Domain%Nr:0:-1)
        DEALLOCATE(d)
    ENDFUNCTION

    SUBROUTINE LOAD_SOURCES_PARAMS(input_data, Sources, ierror)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (SOURCE_DATA_TYPE), ALLOCATABLE, INTENT(INOUT) :: Sources(:)
        INTEGER, INTENT(INOUT) :: ierror
        TYPE(FSON_VALUE), POINTER :: src_path, p_src, check1

        REAL(DP)::f
        INTEGER:: Nsrc, I
        CHARACTER(len=:), ALLOCATABLE :: src_type_str
        ierror=0
        IF (ALLOCATED(Sources)) DEALLOCATE(Sources)
        
        CALL FSON_GET(input_data, "Sources", src_path)
        Nsrc=FSON_VALUE_COUNT(src_path)
        ALLOCATE(Sources(Nsrc))
        SOURCES_LOOP: DO I=1, Nsrc
            p_src=>FSON_VALUE_GET(src_path, I)
            CALL FSON_GET(p_src, "Frequency", check1)
            IF (ASSOCIATED(check1)) THEN
                CALL FSON_GET(check1, "",f)
                Sources(I)%freq=f
            ELSE
                CALL FSON_GET(p_src, "Period", check1)
                IF (ASSOCIATED(check1)) THEN
                    CALL FSON_GET(check1, "",f)
                    IF (f<TINY(R_ONE)) THEN
                        CALL LOGGER_ERROR("Period must be LARGER than zero!")
                        CALL FINALIZE_GEMMIE()
                        STOP
                    ENDIF
                    Sources(I)%freq=R_ONE/f
                ELSE
                    CALL LOGGER_ERROR("Something wrong with frequencies")
                    CALL FINALIZE_GEMMIE()
                    STOP
                ENDIF
            ENDIF
            CALL FSON_GET(p_src, "Type", src_type_str)

            SELECT CASE (src_type_str)
            CASE(SHS_SOURCE_NAME)
                Sources(I)%src_type=SHS_SOURCE 
            CASE (RHS_SOURCE_NAME)
                Sources(I)%src_type=RHS_SOURCE 
            CASE (INSIDE_ANOMALY_SOURCE_NAME)
                Sources(I)%src_type=INSIDE_ANOMALY_SOURCE 
            CASE (OUTSIDE_ANOMALY_SOURCE_NAME)
                Sources(I)%src_type=OUTSIDE_ANOMALY_SOURCE 
            CASE DEFAULT
                CALL PRINTF_LOG("Unsupported source type: "//src_type_str//" in the source ", I)
                ierror=I
                EXIT SOURCES_LOOP
            ENDSELECT 
            CALL FSON_GET(p_src, "File", Sources(I)%fname)
            CALL FSON_GET(p_src, "Output suffix", Sources(I)%output_suffix)
            
            CALL FSON_GET(p_src, "IE solution", check1)
            IF (ASSOCIATED(check1)) &
                CALL FSON_GET(check1, "", Sources(I)%guess_path)

            CALL SET_IF_DEFINED(p_src, "Dump tensors", Sources(I)%dump_tensors)

            CALL SET_IF_DEFINED(p_src, "Dump series", Sources(I)%dump_series)
            CALL SET_IF_DEFINED(p_src, "Dump scalars", Sources(I)%dump_scalars)

            Sources(I)%load_a2a_tensors=.FALSE.
            Sources(I)%tensors_before_fft=.TRUE.

            CALL FSON_GET(p_src, "A2A Tensor", check1)
            IF (ASSOCIATED(check1)) THEN
                Sources(I)%load_a2a_tensors=.TRUE.
                CALL SET_IF_DEFINED(check1, "Compute FFT", Sources(I)%tensors_before_fft)
                CALL FSON_GET(check1, "Path", Sources(I)%tensors_path)
                CALL SET_IF_DEFINED(check1, "Suffix", Sources(I)%tensors_tag, "")
            ELSE

            ENDIF
        ENDDO SOURCES_LOOP
        
    ENDSUBROUTINE

    SUBROUTINE SET_IF_DEFINED_STR(input_data, key, res, def_value)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        CHARACTER(len=*), INTENT(IN) :: key
        CHARACTER(len=:), ALLOCATABLE, INTENT(INOUT) :: res
        CHARACTER(len=*), INTENT(IN) :: def_value
        TYPE(FSON_VALUE), POINTER :: check

        IF (ALLOCATED(res)) DEALLOCATE(res)
        CALL FSON_GET(input_data, key, check)
        IF (ASSOCIATED(check)) THEN
            CALL FSON_GET(check, "", res)
        ELSE
            ALLOCATE(CHARACTER(len=LEN_TRIM(def_value))::res)
            res=def_value
        ENDIF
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

    FUNCTION LOAD_RECIEVERS(input_data) RESULT(recvs)
        TYPE (FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (RECIEVERS_DATA) :: recvs

        REAL(DP) :: Sphere_Radius
        TYPE(FSON_VALUE), POINTER :: tmp
        TYPE(DOMAIN_SHAPE_TYPE)::Anomaly
        
        Sphere_Radius=EARTH_MEAN_RADIUS
        CALL SET_IF_DEFINED(input_data, "Model Radius", Sphere_Radius)
        CALL SET_IF_DEFINED(input_data, "Recievers.Radius of Recievers Domain", Sphere_Radius)

        CALL FSON_GET(input_data, "Recievers.Depths", recvs%depths)

        ALLOCATE(recvs%r(SIZE(recvs%depths)))

        recvs%r=Sphere_Radius-recvs%depths

        CALL FSON_GET(input_data, "Recievers.Thetas", tmp)
        
        IF (ASSOCIATED(tmp)) THEN
            CALL FSON_GET(input_data, "Recievers.Thetas", recvs%thetas)
            recvs%thetas=DEG2RAD(recvs%thetas)
        ELSE
            Anomaly=Load_Domain_Shape(input_data, "Anomaly")
            ALLOCATE(recvs%thetas(Anomaly%Ntheta))
            recvs%thetas=GET_INTERVALS_CENTRES(Anomaly%thetas)
        ENDIF

    ENDFUNCTION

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
        DO I=1, NOT_IMPLEMENTED-1
            IF (TRIM(problem)==TRIM(PROBLEM_NAMES(I))) RETURN
        ENDDO
    ENDFUNCTION

    FUNCTION READ_COMPUTATIONAL_PARAMS(input_data) RESULT(cpt)
        TYPE(FSON_VALUE), POINTER,INTENT(IN) :: input_data
        TYPE (COMPUTATIONAL_PARAMETERS_TYPE) :: cpt
        TYPE(FSON_VALUE), POINTER :: cpt_ptr
        
        REAL(DP) :: T1, T2, HL
        CALL FSON_GET(input_data, "Computational Parameters", cpt_ptr)

        CALL FSON_GET(cpt_ptr, "N",cpt%Nterms_IE)
        cpt%Nterms_RC=cpt%Nterms_IE
        CALL SET_IF_DEFINED(cpt_ptr, "N_RC", cpt%Nterms_RC)

        CALL FSON_GET(cpt_ptr,"Ngauss_IE_phi", cpt%Ng_IE_phi)
        CALL FSON_GET(cpt_ptr,"Ngauss_IE_theta", cpt%Ng_IE_theta)
        CALL FSON_GET(cpt_ptr,"Ngauss_RC_phi", cpt%Ng_RC_phi)
        CALL FSON_GET(cpt_ptr,"Ngauss_RC_theta", cpt%Ng_RC_theta)

        CALL SET_IF_DEFINED(cpt_ptr, "Step pow", cpt%STEP_POW)
        CALL SET_IF_DEFINED(cpt_ptr, "Q accuracy", cpt%Q_THRESHOLD)
        CALL SET_IF_DEFINED(cpt_ptr, "Use optimal conductivity",cpt%use_opt_cond)
        CALL SET_IF_DEFINED(cpt_ptr, "Use only lateral components",cpt%use_only_lat)

        CALL FSON_GET(cpt_ptr,"T1", T1)
        CALL FSON_GET(cpt_ptr,"T2", T2)

        CALL SET_SN_THRESHOLD(T1, T2)
        HL=6.0_DP
        CALL SET_IF_DEFINED(cpt_ptr, "High lattitudes", HL)
        CALL SET_HIGH_LATTITUDES(HL)
    ENDFUNCTION

    SUBROUTINE SET_IF_DEFINED_NOT_STR(input_data, key, val)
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
   
    SUBROUTINE LOAD_ANOMALOUS_CONDUCTIVITY_BIN(input_data, anomaly, mpi, siga, IERROR, ERR_MSG)
        TYPE(FSON_VALUE), POINTER, INTENT(IN) :: input_data
        TYPE (DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: siga(:,:,:)
        INTEGER, INTENT(OUT) :: IERROR
        CHARACTER(len=*), INTENT(OUT) :: ERR_MSG

        CHARACTER(len=:), ALLOCATABLE::anomaly_sig
        INTEGER :: Nloc(0:mpi%comm_size-1)

        Nloc=GET_SUB_ARRAYS_LENGTHS(anomaly%Nphi, mpi%comm_size)
        IF (ALLOCATED(siga)) DEALLOCATE(siga)
        ALLOCATE(siga(anomaly%Nr,anomaly%Ntheta,Nloc(mpi%me)))
        CALL FSON_GET(input_data, "Anomaly.Conductivity",anomaly_sig)
        CALL LOGGER('Loading sigma from '//trim(anomaly_sig))
        CALL LOAD_ARRAY(trim(anomaly_sig), mpi, siga, IERROR, ERR_MSG)

    ENDSUBROUTINE


    SUBROUTINE LOAD_ANOMALOUS_CONDUCTIVITY(input_data, anomaly, mpi, siga)
        TYPE(FSON_VALUE), POINTER, INTENT(IN) :: input_data
        TYPE (MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: siga(:,:,:)

        TYPE (DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
        CHARACTER(len=:), ALLOCATABLE::anomaly_sig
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

    SUBROUTINE LOAD_SOURCES_DATA_VALUES(input_dir, RE, Sources, mpi,  ierror)
        CHARACTER(len=*), INTENT(IN) :: input_dir
        REAL(DP), INTENT(IN) :: RE
        TYPE (SOURCE_DATA_TYPE), INTENT(INOUT) :: Sources(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(OUT) :: ierror
        INTEGER :: I
        ierror=0
        SOURCES_LOOP: DO I=1, SIZE(Sources)
            SELECTCASE (Sources(I)%src_type)
                CASE(SHS_SOURCE) 
                    CALL LOAD_SHS_BASED_SRC(input_dir, Sources(I), mpi)
                CASE (RHS_SOURCE, INSIDE_ANOMALY_SOURCE)
                   ALLOCATE(Sources(I)%Currents_Data) 
                CASE (OUTSIDE_ANOMALY_SOURCE)
                   ALLOCATE(Sources(I)%Currents_Data)
                   CALL LOAD_SOURCE_DOMAIN_DATA(input_dir, Sources(I), mpi, RE)
                CASE DEFAULT
                    CALL PRINTF_LOG("Unsupported source type for source ", I)
                    ierror=I
                    EXIT SOURCES_LOOP
            ENDSELECT 
        ENDDO SOURCES_LOOP
    ENDSUBROUTINE


    SUBROUTINE LOAD_SHS_BASED_SRC(input_dir, Source, mpi)
        CHARACTER(len=*), INTENT(IN) :: input_dir
        TYPE (SOURCE_DATA_TYPE), INTENT(INOUT) :: Source
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER :: U
        INTEGER :: N, M
        INTEGER :: I, Nlines
        REAL(DP) :: x, y
        INTEGER :: ERR
        CHARACTER(len=2048)::ERR_MSG
        CHARACTER(len=LEN_TRIM(input_dir)+LEN_TRIM(Source%fname)+1) ::fname
        IF (mpi%master) THEN
            fname=GET_SOURCE_FILE_NAME(input_dir, Source)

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

            ALLOCATE(Source%shs_coeffs(-N:N, N))
            Source%shs_coeffs=C_ZERO
            REWIND( UNIT=U, IOSTAT=ERR, IOMSG=ERR_MSG) 
            READ (UNIT=U, FMT=*) !Skip header
            DO I=1, Nlines
                READ(UNIT=U, FMT=*, IOSTAT=ERR, IOMSG=ERR_MSG) N, M, x, y
                IF (ERR /= 0 ) CALL ERROR_STOP("In file "//trim(fname)//NEW_LINE('F')//trim(ERR_MSG))
                Source%shs_coeffs(M, N)= CMPLX(x,y, DP)*nT_to_Am
            ENDDO

            CLOSE(U)
            IF (mpi%comm_size/=1)   CALL BROADCAST_FROM_MASTER(N, mpi)
        ELSE
            IF (mpi%comm_size/=1) CALL BROADCAST_FROM_MASTER(N, mpi)
            ALLOCATE(Source%shs_coeffs(-N:N, N))
        ENDIF
        IF (mpi%comm_size/=1) CALL BROADCAST_FROM_MASTER(Source%shs_coeffs, mpi)
    ENDSUBROUTINE

    SUBROUTINE LOAD_SRC_INSIDE_ANOMALY(input_dir, Source, mpi, J_data, IERROR, ERR_MSG)
        CHARACTER(len=*), INTENT(IN) :: input_dir
        TYPE (SOURCE_DATA_TYPE), INTENT(IN) :: Source
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: J_data(:,:,:,:)
        INTEGER, INTENT(OUT) :: IERROR
        CHARACTER(len=*), INTENT(OUT) :: ERR_MSG
        CHARACTER(len=LEN_TRIM(input_dir)+LEN_TRIM(Source%fname)+1) ::fname
        COMPLEX(DP), ALLOCATABLE  :: J_tmp(:,:,:,:)
        IERROR=0
        IF (ALLOCATED(Source%Currents_Data)) THEN
            J_data=Source%Currents_Data%J_ext
            RETURN
        ENDIF

        fname=GET_SOURCE_FILE_NAME(input_dir, Source)
        ALLOCATE (J_tmp(SIZE(J_data,3), SIZE(J_data,1), SIZE(J_data,2),&
            SIZE(J_data,4)))

        CALL LOAD_ARRAY(fname, mpi, J_tmp, IERROR, ERR_MSG)
        J_data=RESHAPE(J_tmp, SHAPE(J_data), ORDER=[3, 1, 2, 4]);
        DEALLOCATE(J_tmp)
    ENDSUBROUTINE

    SUBROUTINE LOAD_SOURCE_DOMAIN_DATA(input_dir, Source, mpi, RE)
        CHARACTER(len=*), INTENT(IN) :: input_dir
        TYPE (SOURCE_DATA_TYPE), INTENT(INOUT) :: Source
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP), INTENT(IN) :: RE
        CHARACTER(len=LEN_TRIM(input_dir)+LEN_TRIM(Source%fname)+1) ::fname
        CHARACTER(len=:), ALLOCATABLE :: fname2
        TYPE(FSON_VALUE), POINTER :: source_data
        fname=GET_SOURCE_FILE_NAME(input_dir, Source)
        CALL PARSE_JSON(fname, mpi, source_data)
        Source%Currents_Data%Source_Domain=Load_Domain_Shape(source_data, "Source Domain", RE)
        CALL FSON_GET(source_data, "Source Domain.Data", fname2)
        IF (ALLOCATED(Source%Currents_Data%path)) DEALLOCATE(Source%Currents_Data%path)
        Source%Currents_Data%path=GET_SOURCE_FILE_NAME(input_dir, fname2)
        IF (ALLOCATED(Source%Currents_Data%J_ext)) DEALLOCATE(Source%Currents_Data%J_ext)
        CALL FSON_DESTROY(source_data)
    ENDSUBROUTINE

    SUBROUTINE LOAD_SRC_OUTSIDE_ANOMALY(Source, mpi, j_data, IERROR, ERR_MSG)
        TYPE (SOURCE_DATA_TYPE), INTENT(IN) :: Source
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: j_data(:,:,:,:)
        INTEGER, INTENT(OUT) :: IERROR
        CHARACTER(len=*), INTENT(OUT) :: ERR_MSG
        INTEGER :: Nphi_loc(2)
        COMPLEX(DP), ALLOCATABLE  :: j_tmp(:,:,:,:)
        IERROR=0
        IF (ALLOCATED(J_data)) RETURN
        ASSOCIATE(Domain=>Source%Currents_Data%Source_Domain)
            Nphi_loc=GET_SUB_ARRAY_INDEXES(Domain%Nphi,&
            mpi%me, mpi%comm_size)

            ALLOCATE (J_data(Domain%Nr, Domain%Ntheta,&
                &E_THETA:E_R, Nphi_loc(1): Nphi_loc(2)))

            IF (ALLOCATED(Source%Currents_Data%J_ext)) THEN
                J_data=Source%Currents_Data%J_ext
                RETURN
            ENDIF

            ALLOCATE (J_tmp(1:3, Domain%Nr, Domain%Ntheta,&
                 Nphi_loc(1): Nphi_loc(2)))
            CALL LOAD_ARRAY(Source%Currents_Data%path, mpi, J_tmp, IERROR, ERR_MSG)
            J_data=RESHAPE(J_tmp,SHAPE(J_data),ORDER=[3, 1, 2, 4]);
            DEALLOCATE(J_tmp)
        ENDASSOCIATE
    ENDSUBROUTINE

    FUNCTION GET_SOURCE_FILE_NAME1(input_dir, Source) RESULT(fname)
        CHARACTER(len=*), INTENT(IN) :: input_dir
        TYPE (SOURCE_DATA_TYPE), INTENT(IN) :: Source
        CHARACTER(len=LEN_TRIM(input_dir)+LEN_TRIM(Source%fname)+1) ::fname
        IF (input_dir /= "" .AND. Source%fname(1:1) /= "/") THEN
            fname=input_dir//"/"//Source%fname
        ELSE
            fname=Source%fname
        ENDIF
    ENDFUNCTION

    FUNCTION GET_SOURCE_FILE_NAME2(input_dir, path) RESULT(fname)
        CHARACTER(len=*), INTENT(IN) :: input_dir
        CHARACTER(len=*), INTENT(IN) :: path
        CHARACTER(len=LEN_TRIM(input_dir)+LEN_TRIM(path)+1) ::fname
        IF (input_dir /= "" .AND. path(1:1) /= "/") THEN
            fname=input_dir//"/"//path
        ELSE
            fname=path
        ENDIF
    ENDFUNCTION

END MODULE
