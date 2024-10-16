MODULE  SMOOTHERS_MODULE
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE LOGGER_MODULE
    USE MODEL_DATA_MODULE
    USE ARRAYS_UTILITIES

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
    
    INTERFACE APPLY_WINDOW_AVERAGING_TO_GRAD
        MODULE PROCEDURE APPLY_WINDOW_AVERAGING_TO_GRAD_1
        MODULE PROCEDURE APPLY_WINDOW_AVERAGING_TO_GRAD_2
    ENDINTERFACE

    TYPE SMOOTHER_DATA
        INTEGER :: N_xy=0, N_z=0
        REAL(DP) :: c_th
        REAL(DP), ALLOCATABLE ::  log_sig_ref(:,:,:)
        REAL(DP), ALLOCATABLE ::  log_sig_in(:,:,:)
        LOGICAL :: change_dir=.FALSE.
        LOGICAL :: med_flt=.TRUE.
    ENDTYPE

    PUBLIC :: SMOOTHER_DATA
    PUBLIC :: RM_HOT_SPOTS_BY_USE_SIG_REF
    PUBLIC :: SET_LOG_REF_ARRAY
    PUBLIC :: APPLY_GEOM_AVERAGING
    PUBLIC :: APPLY_SMOOTHER
    PUBLIC :: APPLY_WINDOW_AVERAGING_TO_GRAD
CONTAINS

    SUBROUTINE APPLY_SMOOTHER(filter, m_data, sig_out, N_fix)
        TYPE(SMOOTHER_DATA), INTENT(IN) :: filter
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(INOUT) :: sig_out(:,:,:)
        INTEGER, INTENT(OUT) :: N_fix
        IF (filter%med_flt) THEN
            CALL  RM_HOT_SPOTS_BY_USE_SIG_REF_1(filter, m_data, sig_out, N_fix)
        ELSE
            CALL APPLY_GEOM_AVERAGING(filter, m_data, sig_out)
            N_fix=-SIZE(sig_out)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE RM_HOT_SPOTS_BY_USE_SIG_REF_1(filter, m_data, sig_out, N_fix)
        TYPE(SMOOTHER_DATA), INTENT(IN) :: filter
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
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
        TYPE(MODEL_DOMAIN_TYPE),INTENT(IN) :: m_data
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
        TYPE(MODEL_DOMAIN_TYPE),INTENT(IN) :: m_data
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
        ALLOCATE(sig_u(SIZE(m_data%u_bnd)))
        ALLOCATE(sig_l(SIZE(m_data%l_bnd)))
        IF (m_data%sigma2m/=M_AS_LOG_SIGMA) THEN
            sig_u=LOG(m_data%u_bnd)
            sig_l=LOG(m_data%l_bnd)
        ELSE
            sig_u=m_data%u_bnd
            sig_l=m_data%l_bnd
        ENDIF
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
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(INOUT) :: sig_out(:,:,:)
        CALL APPLY_GEOM_AVERAGING_2(&
            filter%N_xy,  filter%N_z,   m_data, filter%c_th, &
            filter%log_sig_in, filter%log_sig_ref, sig_out)
    ENDSUBROUTINE
    
    SUBROUTINE APPLY_GEOM_AVERAGING_2(N_xy, N_z,  m_data, c_th, &
            log_sig_in, log_sig_ref, sig_out)
        INTEGER, INTENT(IN) :: N_xy, N_z
        TYPE(MODEL_DOMAIN_TYPE),INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: c_th
        REAL(DP), INTENT(IN) :: log_sig_in(:,:,:)
        REAL(DP), INTENT(IN) ::  log_sig_ref(:,:,:)
        REAL(DP), INTENT(INOUT) :: sig_out(:,:,:)
        INTEGER ::  K, L, L2
        INTEGER :: Ix, Iy, Iz
        INTEGER :: Jx, Jy, Mx1, Mx2, My1, My2, Mz1, Mz2, Jz
        REAL(DP), ALLOCATABLE :: sig_tmp(:)
        REAL(DP), ALLOCATABLE :: sig_u(:)
        REAL(DP), ALLOCATABLE :: sig_l(:)
        REAL(DP) :: V0, V1, Vall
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
                        V0=m_data%cell_volume(Iz, Ix, Iy)
                        Vall=R_ZERO
                        DO Jy= My1, My2
                            DO Jx=Mx1, Mx2
                                 DO Jz=Mz1, Mz2
                                     L2=m_data%mask(Jz, Jx, Jy)
                                     IF (L2  > 0) THEN
                                         V1=m_data%cell_volume(Jz, Jx, Jy)
                                         V1=MIN(V1, V0)
                                         K=K+1
                                         sig_tmp(K)=(log_sig_in(Jz, Jx, Jy)&
                                             -log_sig_ref(Jz, Jx, Jy))*V1
                                         Vall=Vall+V1
                                     ENDIF
                                ENDDO
                            ENDDO
                        ENDDO 
                        IF (K>0) THEN
                            CALL UPDATE_CELL_GEOM_AV(c_th, log_sig_in(Iz, Ix, Iy),&
                                log_sig_ref(Iz, Ix, Iy), sig_u(L), sig_l(L), &
                                 sig_tmp(1:K), Vall, sig_out(Iz, Ix, Iy))
                        ENDIF
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE UPDATE_CELL_GEOM_AV(c_th, sig_orig, sig_ref, sig_u, sig_l,  sig_tmp, Vall, sig_out)
        REAL(DP), INTENT(IN) :: c_th, sig_orig,  sig_ref, sig_u, sig_l
        REAL(DP), INTENT(IN) :: sig_tmp(:)
        REAL(DP), INTENT(IN) :: Vall
        REAL(DP), INTENT(INOUT) :: sig_out
        REAL(DP) :: sig_mean, sig_fix

        sig_mean=SUM(sig_tmp)/Vall
        sig_fix=sig_mean+sig_ref
        IF (ABS(sig_fix - sig_orig) < c_th) sig_fix=sig_orig
        sig_fix=MIN(sig_fix, NEAREST(sig_u, -R_ONE))
        sig_fix=MAX(sig_fix, NEAREST(sig_l,  R_ONE))
        sig_fix=EXP(sig_fix)
        sig_out=sig_fix

    ENDSUBROUTINE

    SUBROUTINE SET_LOG_REF_ARRAY(m_data, m_ref, filter)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: m_ref(:)
        TYPE(SMOOTHER_DATA), INTENT(INOUT) :: filter
        CALL ALLOCATE_SAME_SHAPE(m_data%siga, filter%log_sig_ref)
        CALL CALC_LOG_SIGMA_REF(m_data, m_ref, filter%log_sig_ref)
    ENDSUBROUTINE
    
    SUBROUTINE APPLY_WINDOW_AVERAGING_TO_GRAD_1(filter, m_data, grad)
        TYPE(SMOOTHER_DATA), INTENT(IN) :: filter
        TYPE(MODEL_DOMAIN_TYPE), INTENT(IN) :: m_data
        REAL(DP), INTENT(INOUT) :: grad(:)
        CALL APPLY_WINDOW_AVERAGING_TO_GRAD_2(filter%N_xy, &
           filter%N_z,  m_data, filter%c_th, grad)
    ENDSUBROUTINE
    
    SUBROUTINE APPLY_WINDOW_AVERAGING_TO_GRAD_2(N_xy, N_z,  m_data, c_th, grad)
        INTEGER, INTENT(IN) :: N_xy, N_z
        TYPE(MODEL_DOMAIN_TYPE),INTENT(IN) :: m_data
        REAL(DP), INTENT(IN) :: c_th
        REAL(DP), INTENT(INOUT) :: grad(:)
        REAL(DP), ALLOCATABLE :: grad0(:)
        INTEGER ::  K, L, L2
        INTEGER :: Ix, Iy, Iz
        INTEGER :: Jx, Jy, Mx1, Mx2, My1, My2, Mz1, Mz2, Jz
        REAL(DP) :: sg0, sg, g0,  lsg0, lsg, lsg2 
        REAL(DP) :: V0, V1, Vall
        INTEGER :: Nx, Ny, Nz


        Nz=SIZE(m_data%Mask, 1)
        Nx=SIZE(m_data%Mask, 2)
        Ny=SIZE(m_data%Mask, 3)
        ALLOCATE(grad0(SIZE(grad)))
        grad0=R_ZERO
        DO Iy=1, Ny
            CALL GET_FLT_BND(Iy, Ny, N_xy,  My1, My2)
            DO Ix=1, Nx
                CALL GET_FLT_BND(Ix, Nx, N_xy,  Mx1, Mx2)
                DO Iz=1, Nz
                    CALL GET_FLT_BND(Iz, Nz, N_z,  Mz1, Mz2)
                    L=m_data%mask(Iz, Ix, Iy)
                    IF ( L > 0 ) THEN
                        K=0
                        V0=m_data%cell_volume(Iz, Ix, Iy)
                        CALL M_TO_SIGMA(m_data, L, sg0)
                        lsg0=LOG(sg)
                        Vall=R_ZERO
                        g0=R_ZERO
                        lsg2=R_ZERO
                        DO Jy= My1, My2
                            DO Jx=Mx1, Mx2
                                 DO Jz=Mz1, Mz2
                                     L2=m_data%mask(Jz, Jx, Jy)
                                     IF (L2  > 0) THEN
                                         CALL M_TO_SIGMA(m_data, L2, sg)
                                         lsg=LOG(sg)
                                         V1=m_data%cell_volume(Jz, Jx, Jy)
                                         V1=MIN(V1, V0)
                                         K=K+1
                                         Vall=Vall+V1
                                         g0=g0+(grad(L2)*sg+lsg)*V1
                                         lsg2=lsg2+lsg*V1
                                     ENDIF
                                ENDDO
                            ENDDO
                        ENDDO
                        g0=g0/Vall
                        lsg2=lsg2/Vall
                        g0=(g0-lsg2)
                        sg0=EXP(lsg2)
                        IF (ABS(g0-grad(L)*sg0)>c_th) grad0(L)=g0/sg0
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        grad=grad0
    ENDSUBROUTINE
ENDMODULE
