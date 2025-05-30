MODULE  SMOOTHERS_MODULE
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE LOGGER_MODULE
    USE MODEL_DATA_MODULE
    USE ARRAYS_UTILITIES
    USE FFT_MODULE
    USE FFT_CTL_MODULE
    USE MPI_UTILITIES_MODULE
    IMPLICIT NONE
    PRIVATE

    INTERFACE RM_HOT_SPOTS_BY_USE_SIG_REF
        MODULE PROCEDURE RM_HOT_SPOTS_BY_USE_SIG_REF_1
        MODULE PROCEDURE RM_HOT_SPOTS_BY_USE_SIG_REF_2
    ENDINTERFACE

    INTERFACE APPLY_GEOM_AVERAGING
        MODULE PROCEDURE APPLY_GEOM_AVERAGING_1
        MODULE PROCEDURE APPLY_GEOM_AVERAGING_2
    ENDINTERFACE


    TYPE SMOOTHER_DATA
        INTEGER :: N_xy=0, N_z=0
        REAL(DP) :: c_th
        REAL(DP), ALLOCATABLE ::  log_sig_ref(:,:,:)
        REAL(DP), ALLOCATABLE ::  log_sig_in(:,:,:)
        LOGICAL :: change_dir=.FALSE.
    ENDTYPE
    
    TYPE INT_AVERAGE_DATA
        INTEGER :: N_xy=0, N_z=0
        REAL(DP) :: a_x=-R_ONE, a_y=-R_ONE, a_z=-R_ONE
        REAL(DP), ALLOCATABLE ::  tmp(:), vd(:)
        INTEGER, POINTER :: mask(:, :, :)=>NULL()
        REAL(DP), ALLOCATABLE :: v_cell(:, :, :)
        INTEGER :: Ny1=-1, Ny2=-1
        TYPE(MPI_STATE_TYPE), POINTER :: mpi=>NULL()
    ENDTYPE
    
    TYPE FFT_FILTER_DATA
        REAL(DP) :: a_x=-R_ONE, a_y=-R_ONE, a_z=-R_ONE
        REAL(DP), ALLOCATABLE ::  tmp(:), vd(:)
        INTEGER, POINTER :: mask(:, :, :)=>NULL()
        REAL(DP), ALLOCATABLE :: v_cell(:, :, :)
        COMPLEX(DP), ALLOCATABLE :: filter(:, :, :)
        TYPE (FFT_CALCULATOR_3D_TYPE) :: calc_fft  
    ENDTYPE
    
    INTERFACE 
        FUNCTION W_FUNC_TYPE(prms, Ix, Jx, Iy, Jy, Iz, Jz) RESULT(RES)
            IMPORT DP, INT_AVERAGE_DATA
            TYPE (INT_AVERAGE_DATA), INTENT(IN) :: prms
            INTEGER, INTENT(IN) :: Ix, Jx, Iy, Jy, Iz, Jz
            REAL(DP) :: RES
        ENDFUNCTION
    ENDINTERFACE

    PUBLIC :: SMOOTHER_DATA
    PUBLIC :: RM_HOT_SPOTS_BY_USE_SIG_REF
    PUBLIC :: SET_LOG_REF_ARRAY
    PUBLIC :: APPLY_GEOM_AVERAGING

    PUBLIC :: INT_AVERAGE_DATA, WINDOW_AVERAGING_WRP, WINDOW_AVERAGING_T_WRP
    PUBLIC :: PREPARATIONS_FOR_WINDOW_AVERAGING
CONTAINS
    SUBROUTINE RM_HOT_SPOTS_BY_USE_SIG_REF_1(filter, m_data, sig_out, N_fix)
        TYPE(SMOOTHER_DATA), INTENT(IN) :: filter
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(INOUT) :: sig_out(:,:,:)
        INTEGER, INTENT(OUT) :: N_fix
        CALL RM_HOT_SPOTS_BY_USE_SIG_REF(&
            filter%N_xy,  filter%N_z,  filter%c_th, m_data, &
            filter%log_sig_in, filter%log_sig_ref, sig_out, N_fix)
    ENDSUBROUTINE

    SUBROUTINE RM_HOT_SPOTS_BY_USE_SIG_REF_2(N_xy, N_z, c_th, m_data, &
            log_sig_in, log_sig_ref, sig_out, N_fix, prnt)
        INTEGER, INTENT(IN) :: N_xy, N_z
        REAL(DP), INTENT(IN) :: c_th
        TYPE(MODEL_PARAMETRIZATION_TYPE),INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: log_sig_in(:,:,:)
        REAL(DP), INTENT(IN) ::  log_sig_ref(:,:,:)
        REAL(DP), INTENT(INOUT) :: sig_out(:,:,:)
        INTEGER, INTENT(OUT) :: N_fix
        LOGICAL, OPTIONAL, INTENT(IN) :: prnt
        INTEGER ::  K, L
        INTEGER :: Ix, Iy, Iz, N_a
        INTEGER :: Jx, Jy, Mx1, Mx2, My1, My2, Mz1, Mz2, Jz
        REAL(DP), ALLOCATABLE :: sig_tmp(:)
        REAL(DP), ALLOCATABLE :: sig_u(:)
        REAL(DP), ALLOCATABLE :: sig_l(:)
        INTEGER :: Nx, Ny, Nz

        INTEGER :: NN(SIZE(sig_out,1)), K_fix

        CALL PREPARE_WORK_ARRAYS(N_xy, N_z, m_data, log_sig_in, &
            sig_out, sig_u, sig_l, sig_tmp)

        N_a=0
        N_fix=0
        Nz=SIZE(sig_out,1)
        Nx=SIZE(sig_out,2)
        Ny=SIZE(sig_out,3)
        NN=0
        DO Iy=1, Ny
            CALL GET_FLT_BND(Iy, Ny, N_xy,  My1, My2)
            DO Ix=1, Nx
                CALL GET_FLT_BND(Ix, Nx, N_xy,  Mx1, Mx2)
                DO Iz=1, Nz
                    CALL GET_FLT_BND(Iz, Nz, N_z,  Mz1, Mz2)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF ( L > 0 ) THEN
                        N_a=N_a+1
                        K=0
                        K_fix=0
                        DO Jy= My1, My2
                            DO Jx=Mx1, Mx2
                                DO Jz=Mz1, Mz2
                                    K=K+1
                                    sig_tmp(K)=log_sig_in(Jz, Jx, Jy)&
                                        -log_sig_ref(Jz, Jx, Jy)
                                ENDDO
                            ENDDO
                        ENDDO 
                        IF (K>0) THEN
                            CALL UPDATE_CELL_MEDIAN(c_th, log_sig_in(Iz, Ix, Iy),&
                                log_sig_ref(Iz, Ix, Iy), sig_u(L), sig_l(L), &
                                sig_out(Iz, Ix, Iy), K_fix, sig_tmp(1:K))
                        ENDIF
                        NN(Iz)=NN(Iz)+K_fix
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        N_fix=SUM(NN)
        IF (PRESENT(prnt)) THEN
            IF (prnt) THEN
                DO Iz=1, Nz
                    CALL PRINTF_LOG('Fixed at layer', [Iz, NN(Iz)])
                ENDDO
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE PREPARE_WORK_ARRAYS(N_xy, N_z, m_data, log_sig_in, sig_out,&
            sig_u, sig_l, sig_tmp)
        INTEGER, INTENT(IN) :: N_xy, N_z
        TYPE(MODEL_PARAMETRIZATION_TYPE),INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: log_sig_in(:,:,:)
        REAL(DP), INTENT(INOUT) :: sig_out(:,:,:)
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: sig_tmp(:)
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: sig_u(:)
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: sig_l(:)
        REAL(DP), PARAMETER :: bnd_th=1e-2_DP
        INTEGER ::  Nflt

        Nflt=(2*N_xy+1)**2*(2*N_z+1)
        ALLOCATE(sig_tmp(Nflt))

        sig_out=EXP(log_sig_in)
        ALLOCATE(sig_u(SIZE(m_data%u_bnd_sig)))
        ALLOCATE(sig_l(SIZE(m_data%l_bnd_sig)))
        
        sig_u=LOG(m_data%u_bnd_sig)
        sig_l=LOG(m_data%l_bnd_sig)

        sig_u=sig_u-bnd_th
        sig_l=sig_l+bnd_th
    ENDSUBROUTINE

    SUBROUTINE GET_FLT_BND(I, L, Nflt,  M1, M2)
        INTEGER, INTENT(IN) :: I, L, Nflt
        INTEGER, INTENT(OUT) :: M1, M2
        M1=MAX(1, I-Nflt)
        M2=MIN(L, I+Nflt)
    ENDSUBROUTINE

    SUBROUTINE UPDATE_CELL_MEDIAN(c_th, sig_in, sig_ref, sig_u, sig_l, sig_out, N_fix, sig_tmp)
        REAL(DP), INTENT(IN) :: c_th
        REAL(DP), INTENT(IN) ::  sig_ref, sig_in, sig_u, sig_l
        REAL(DP), INTENT(INOUT) :: sig_out
        INTEGER, INTENT(INOUT)::  N_fix
        REAL(DP), INTENT(INOUT) :: sig_tmp(:)
        INTEGER ::  K
        REAL(DP) :: sig_med, sig_fix

        CALL SORT_ARRAY(sig_tmp)
        K=MAX(1, (SIZE(sig_tmp)+1)/2)
        sig_med=sig_tmp(K)+sig_ref
        IF (ABS(sig_med -sig_in) > c_th ) THEN
            IF (sig_in >= sig_med+c_th ) THEN
                sig_fix=sig_med+c_th
            ELSEIF (sig_in <= sig_med - c_th ) THEN
                sig_fix=sig_med-c_th
            ENDIF
            sig_fix=MIN(sig_fix, sig_u)
            sig_fix=MAX(sig_fix, sig_l)
            sig_fix=EXP(sig_fix)
            sig_out=sig_fix
            N_fix=N_fix+1
        ENDIF

    ENDSUBROUTINE
    SUBROUTINE APPLY_GEOM_AVERAGING_1(filter, m_data, sig_out)
        TYPE(SMOOTHER_DATA), INTENT(IN) :: filter
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(INOUT) :: sig_out(:,:,:)
        CALL APPLY_GEOM_AVERAGING_2(&
            filter%N_xy,  filter%N_z,   m_data, &
            filter%log_sig_in, filter%log_sig_ref, sig_out)
    ENDSUBROUTINE

    SUBROUTINE  WINDOW_AVERAGING_WRP(p, lsg, lsg_ref)
        CLASS(*), POINTER, INTENT(IN) :: p
        REAL(DP), INTENT(INOUT) :: lsg(:)
        REAL(DP), ALLOCATABLE, INTENT(IN), OPTIONAL :: lsg_ref(:)
        IF (PRESENT(lsg_ref)) THEN
            IF (ALLOCATED(lsg_ref))  lsg=lsg-lsg_ref
        ENDIF
        SELECTTYPE (p)
            TYPE IS (INT_AVERAGE_DATA)
                CALL WINDOW_AVERAGING(p , lsg, .FALSE.)
            TYPE IS (MPI_STATE_TYPE)
                CALL LOC_TRANSFORM(p , lsg)
            CLASS  DEFAULT
                CALL LOGGER_ERROR('Unsupported type')
                CALL LOGGER_ERROR('File '//__FILE__)
                CALL PRINTF_ERR('Line: ', __LINE__)
                STOP 5
        ENDSELECT
        IF (PRESENT(lsg_ref)) THEN
            IF (ALLOCATED(lsg_ref))  lsg=lsg+lsg_ref
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE  WINDOW_AVERAGING_T_WRP(p, lsg, lsg_ref)
        CLASS(*), POINTER, INTENT(IN) :: p
        REAL(DP), INTENT(INOUT) :: lsg(:)
        REAL(DP), ALLOCATABLE, INTENT(IN), OPTIONAL :: lsg_ref(:)
        IF (PRESENT(lsg_ref)) THEN
            IF (ALLOCATED(lsg_ref))  lsg=lsg-lsg_ref
        ENDIF
        SELECTTYPE (p)
            TYPE IS (INT_AVERAGE_DATA)
                CALL WINDOW_AVERAGING(p , lsg, .TRUE.)
            TYPE IS (MPI_STATE_TYPE)
                CALL LOC_TRANSFORM(p , lsg)
            CLASS  DEFAULT
                CALL LOGGER_ERROR('Unsupported type')
                CALL LOGGER_ERROR('File '//__FILE__)
                CALL PRINTF_ERR('Line: ', __LINE__)
                STOP 5
        ENDSELECT
        IF (PRESENT(lsg_ref)) THEN
            IF (ALLOCATED(lsg_ref))  lsg=lsg+lsg_ref
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE WINDOW_AVERAGING(prms, lsg, trans)
        TYPE (INT_AVERAGE_DATA), TARGET, INTENT(INOUT) :: prms
        REAL(DP), TARGET,  INTENT(INOUT) :: lsg(:)
        LOGICAL, INTENT(IN), OPTIONAL :: trans
        INTEGER ::   L, L2
        INTEGER :: Ix, Iy, Iz
        INTEGER :: Jx, Jy, Mx1, Mx2, My1, My2, Mz1, Mz2, Jz
        REAL(DP)  :: lsg0, v, v0, ee
        INTEGER :: Nx, Ny, Nz
        REAL(DP), POINTER :: plsg(:)
        PROCEDURE(W_FUNC_TYPE), POINTER :: W_func
            
        Nz=SIZE(prms%mask, 1)
        Nx=SIZE(prms%mask, 2)
        Ny=SIZE(prms%mask, 3)

        W_func=>CALC_CONST_W

        ee=prms%a_x*prms%N_xy**2
        ee=prms%a_y*prms%N_xy**2+ee 
        ee=prms%a_z*prms%N_z**2+ee

        IF (ee>EPSILON(R_ONE)) W_func=>CALC_GAUSS_W

        plsg=>lsg
        IF ( .NOT. ASSOCIATED(plsg, prms%vd)) THEN
            IF (ASSOCIATED(prms%mpi)) THEN
                CALL BROADCAST(lsg, prms%mpi)
            ENDIF
            IF (trans) lsg=lsg/prms%vd
        ENDIF


        prms%tmp=R_ZERO
        DO Iy=prms%Ny1, prms%Ny2
            CALL GET_FLT_BND(Iy, Ny, prms%N_xy,  My1, My2)
            DO Ix=1, Nx
                CALL GET_FLT_BND(Ix, Nx, prms%N_xy,  Mx1, Mx2)
                DO Iz=1, Nz
                    CALL GET_FLT_BND(Iz, Nz, prms%N_z,  Mz1, Mz2)
                    L=prms%mask(Iz, Ix, Iy)
                    IF ( L > 0 ) THEN
                        lsg0=R_ZERO
                        v0=prms%v_cell(Iz, Ix, Iy)
                        DO Jy= My1, My2
                            DO Jx=Mx1, Mx2
                                DO Jz=Mz1, Mz2
                                    L2=prms%mask(Jz, Jx, Jy)
                                    IF (L2 > 0) THEN
                                        v=MIN(v0, prms%v_cell(Jz, Jx, Jy))
                                        ee=W_func(prms, Ix, Jx, Iy, Jy, Iz, Jz)
                                        lsg0=lsg0+lsg(L2)*v*ee
                                    ENDIF
                                ENDDO
                            ENDDO
                        ENDDO
                        prms%tmp(L)=lsg0+prms%tmp(L)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO

        IF ( .NOT. ASSOCIATED(plsg, prms%vd)) THEN
            IF (ASSOCIATED(prms%mpi)) THEN
                CALL GET_ARRAY_SUM(prms%tmp, prms%mpi)
            ENDIF
            IF (trans) THEN 
                lsg=prms%tmp
            ELSE
                lsg=prms%tmp/prms%vd
            ENDIF
        ELSE
            prms%vd=prms%tmp
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE LOC_TRANSFORM(p_mpi, lsg)
        TYPE (MPI_STATE_TYPE), POINTER, INTENT(IN) :: p_mpi
        REAL(DP), TARGET,  INTENT(INOUT) :: lsg(:)
            
        IF (ASSOCIATED(p_mpi)) THEN
            CALL BROADCAST(lsg, p_mpi)
        ENDIF
    ENDSUBROUTINE
    

    FUNCTION CALC_GAUSS_W(prms, Ix, Jx, Iy, Jy, Iz, Jz) RESULT(RES)
        TYPE (INT_AVERAGE_DATA), INTENT(IN) :: prms
        INTEGER, INTENT(IN) :: Ix, Jx, Iy, Jy, Iz, Jz
        REAL(DP) :: RES
        RES = prms%a_x*(Jx-Ix)**2
        RES = prms%a_y*(Jy-Iy)**2 + RES
        RES = prms%a_z*(Jz-Iz)**2 + RES
        RES=EXP(-RES)
    ENDFUNCTION
    
    FUNCTION CALC_CONST_W(prms, Ix, Jx, Iy, Jy, Iz, Jz) RESULT(RES)
        TYPE (INT_AVERAGE_DATA), INTENT(IN) :: prms
        INTEGER, INTENT(IN) :: Ix, Jx, Iy, Jy, Iz, Jz
        REAL(DP) :: RES
        RES=R_ONE
    ENDFUNCTION
    
    SUBROUTINE PREPARATIONS_FOR_WINDOW_AVERAGING(prms, mpi_init)
        TYPE (INT_AVERAGE_DATA), TARGET, INTENT(INOUT) :: prms
        TYPE(MPI_STATE_TYPE), TARGET, INTENT(IN), OPTIONAL :: mpi_init
        INTEGER :: N, Ny2(2), N3(3)
        INTEGER :: Nx, Ny, Nz
       
        IF (PRESENT(mpi_init))  prms%mpi=>mpi_init

        IF (ASSOCIATED(prms%mpi)) THEN
            IF (prms%mpi%master) THEN
               N3=SHAPE(prms%Mask) 
            ENDIF
            CALL BROADCAST(N3, prms%mpi)
            IF (.NOT. ASSOCIATED(prms%mask)) THEN
                ALLOCATE(prms%mask(N3(1), N3(2), N3(3)))
                CALL BROADCAST(prms%mask, prms%mpi)
            ENDIF
            IF (.NOT. ALLOCATED(prms%v_cell)) THEN
                ALLOCATE(prms%v_cell(N3(1), N3(2), N3(3)))
            ENDIF
            CALL BROADCAST(prms%v_cell, prms%mpi)
        ELSE
            prms%mpi=>NULL()
        ENDIF 
          
        Nz=SIZE(prms%mask, 1)
        Nx=SIZE(prms%mask, 2)
        Ny=SIZE(prms%mask, 3)
        N=MAXVAL(prms%mask)

        IF ( .NOT. ALLOCATED(prms%vd)) ALLOCATE(prms%vd(N))
        IF ( .NOT. ALLOCATED(prms%tmp)) ALLOCATE(prms%tmp(N))
        prms%vd=R_ONE
        prms%tmp=R_ZERO
        
        IF (ASSOCIATED(prms%mpi)) THEN
            Ny2=GET_SUB_ARRAY_INDEXES(Ny, prms%mpi)
            prms%Ny1=Ny2(1)
            prms%Ny2=Ny2(2)
        ELSE
            prms%Ny1=1
            prms%Ny2=Ny
        ENDIF 

        CALL WINDOW_AVERAGING(prms, prms%vd, .TRUE.)

        IF (ASSOCIATED(prms%mpi)) THEN
            CALL GET_ARRAY_SUM(prms%vd, prms%mpi)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE UPDATE_CELL_GEOM_AV(sig_ref, sig_u, sig_l, sig_out, sig_tmp)
        REAL(DP), INTENT(IN) ::  sig_ref, sig_u, sig_l
        REAL(DP), INTENT(INOUT) :: sig_out
        REAL(DP), INTENT(INOUT) :: sig_tmp(:)
        REAL(DP) :: sig_mean, sig_fix

        sig_mean=SUM(sig_tmp)/SIZE(sig_tmp)
        sig_fix=sig_mean+sig_ref
        sig_fix=MIN(sig_fix, NEAREST(sig_u, -R_ONE))
        sig_fix=MAX(sig_fix, NEAREST(sig_l,  R_ONE))
        sig_fix=EXP(sig_fix)
        sig_out=sig_fix

    ENDSUBROUTINE

    SUBROUTINE SET_LOG_REF_ARRAY(m_data, m_ref, filter)
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: m_ref(:)
        TYPE(SMOOTHER_DATA), INTENT(INOUT) :: filter
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, filter%log_sig_ref)
        CALL CALC_LOG_SIGMA_REF(m_data, m_ref, filter%log_sig_ref)
    ENDSUBROUTINE
    
    SUBROUTINE APPLY_GEOM_AVERAGING_2(N_xy, N_z,  m_data, &
            log_sig_in, log_sig_ref, sig_out)
        INTEGER, INTENT(IN) :: N_xy, N_z
        TYPE(MODEL_PARAMETRIZATION_TYPE),INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: log_sig_in(:,:,:)
        REAL(DP), INTENT(IN) ::  log_sig_ref(:,:,:)
        REAL(DP), INTENT(INOUT) :: sig_out(:,:,:)
        INTEGER ::  K, L
        INTEGER :: Ix, Iy, Iz
        INTEGER :: Jx, Jy, Mx1, Mx2, My1, My2, Mz1, Mz2, Jz
        REAL(DP), ALLOCATABLE :: sig_tmp(:)
        REAL(DP), ALLOCATABLE :: sig_u(:)
        REAL(DP), ALLOCATABLE :: sig_l(:)
        INTEGER :: Nx, Ny, Nz

        CALL PREPARE_WORK_ARRAYS(N_xy, N_z, m_data, log_sig_in, &
            sig_out, sig_u, sig_l, sig_tmp)

        Nz=SIZE(sig_out,1)
        Nx=SIZE(sig_out,2)
        Ny=SIZE(sig_out,3)
        DO Iy=1, Ny
            CALL GET_FLT_BND(Iy, Ny, N_xy,  My1, My2)
            DO Ix=1, Nx
                CALL GET_FLT_BND(Ix, Nx, N_xy,  Mx1, Mx2)
                DO Iz=1, Nz
                    CALL GET_FLT_BND(Iz, Nz, N_z,  Mz1, Mz2)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF ( L > 0 ) THEN
                        K=0
                        DO Jy= My1, My2
                            DO Jx=Mx1, Mx2
                                DO Jz=Mz1, Mz2
                                    K=K+1
                                    sig_tmp(K)=log_sig_in(Jz, Jx, Jy)&
                                        -log_sig_ref(Jz, Jx, Jy)
                                ENDDO
                            ENDDO
                        ENDDO 
                        IF (K>0) THEN
                            CALL UPDATE_CELL_GEOM_AV(&
                                log_sig_ref(Iz, Ix, Iy), sig_u(L), sig_l(L), &
                                sig_out(Iz, Ix, Iy), sig_tmp(1:K))
                        ENDIF
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    SUBROUTINE FFT_FILTER_TRANSFORM(prms, lsg, trans)
        TYPE (FFT_FILTER_DATA), TARGET, INTENT(INOUT) :: prms
        REAL(DP), TARGET,  INTENT(INOUT) :: lsg(:)
        LOGICAL, INTENT(IN), OPTIONAL :: trans
        INTEGER ::   L
        INTEGER :: Ix, Iy, Iz
        INTEGER :: Nx, Ny, Nz
        REAL(DP), POINTER :: plsg(:)

        CALL LOGGER_ERROR('NOT IMPLEMENTED YET!')
        STOP 44
            
        Nz=SIZE(prms%mask, 1)
        Nx=SIZE(prms%mask, 2)
        Ny=SIZE(prms%mask, 3)

        plsg=>lsg
        IF ( .NOT. ASSOCIATED(plsg, prms%vd)) THEN
            IF (trans) lsg=lsg/prms%vd
        ENDIF

        prms%calc_fft%F=C_ZERO
        DO Iy=1, Ny
            DO Ix=1, Nx
                DO Iz=1, Nz
                    L=prms%mask(Iz, Ix, Iy)
                    IF ( L > 0 ) THEN
                        prms%calc_fft%F(Iz, Ix, Iy)=lsg(L)
                    ELSE
                        prms%calc_fft%F(Iz, Ix, Iy)=C_ZERO
                    ENDIF
                ENDDO
            ENDDO
        ENDDO

        CALL CALC_FFT(prms%calc_fft, FFT_FWD)
        prms%calc_fft%F=prms%calc_fft%F*prms%filter
        CALL CALC_FFT(prms%calc_fft, FFT_BWD)
        
        DO Iy=1, Ny
            DO Ix=1, Nx
                DO Iz=1, Nz
                    L=prms%mask(Iz, Ix, Iy)
                    IF ( L > 0 ) THEN
                        lsg(L)=REAL(prms%calc_fft%F(Iz, Ix, Iy), KIND=DP)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO

        IF ( .NOT. ASSOCIATED(plsg, prms%vd)) THEN
            IF (trans) THEN 
                lsg=prms%tmp
            ELSE
                lsg=prms%tmp/prms%vd
            ENDIF
        ELSE
            prms%vd=prms%tmp
        ENDIF
    ENDSUBROUTINE
ENDMODULE
