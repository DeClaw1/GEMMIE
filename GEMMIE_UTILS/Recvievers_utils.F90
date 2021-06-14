MODULE RECIEVES_UTILS_MODULE
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE MODIFIED_FUNCTIONS_MODULE, ONLY: RAD2DEG
    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE
    USE CTL_TYPES_MODULE
    USE CARTESIAN_DATA_TYPES
    IMPLICIT NONE
    PRIVATE

    PUBLIC :: OBTAIN_PHI_RECV
    PUBLIC :: GET_OBS_COORDS_SPH, GET_OBS_COORDS_CART
    PUBLIC :: GET_INTERVALS_CENTRES
CONTAINS

    SUBROUTINE OBTAIN_PHI_RECV(run_data, phi_recv, I_src)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(INOUT) , ALLOCATABLE :: phi_recv(:)
        INTEGER, INTENT(IN), OPTIONAL :: I_src

        INTEGER:: I_phi,  Nphi_loc(2)
        REAL(DP) :: phi0, dphi
        IF (ALLOCATED(phi_recv)) DEALLOCATE(phi_recv)

        IF (ALLOCATED(run_data%sph_recvs%phis)) THEN
            Nphi_loc=run_data%sph_recvs%Nphi_loc
            ALLOCATE(phi_recv(Nphi_loc(1):Nphi_loc(2)))
            phi_recv=run_data%sph_recvs%phis(Nphi_loc(1):Nphi_loc(2))
        ELSE
            IF (run_data%solver%PROBLEM==PROBLEM_SPHERICAL_3D) THEN
                Nphi_loc=run_data%SPH_Anomaly%Nphi_loc
                phi0=run_data%SPH_Anomaly%phi0
                dphi=run_data%SPH_Anomaly%dphi
            ELSE
                Nphi_loc=run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain%Nphi_loc
                phi0=run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain%phi0
                dphi=run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain%dphi
            ENDIF 
            ALLOCATE(phi_recv(Nphi_loc(1):Nphi_loc(2)))
            DO I_phi=Nphi_loc(1), Nphi_loc(2)
                phi_recv(I_phi)=(I_phi-0.5_DP)*dphi+phi0
            ENDDO
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE GET_OBS_COORDS_SPH(run_data,I, thetas, phis, depths)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        REAL(DP), INTENT(INOUT) , ALLOCATABLE :: thetas(:), phis(:), depths(:)
        REAL(DP),  ALLOCATABLE :: phi_recv(:), thetas_recv(:)
        INTEGER :: Nt, Nr, Np_loc, It, Ip, Ir, N, J
        IF (ALLOCATED(thetas)) DEALLOCATE(thetas)
        IF (ALLOCATED(phis)) DEALLOCATE(phis)
        IF (ALLOCATED(depths)) DEALLOCATE(depths)

        CALL OBTAIN_PHI_RECV(run_data, phi_recv, I)
        Np_loc=SIZE(phi_recv)

        IF (ALLOCATED(run_data%sph_recvs%thetas)) THEN
            Nt=SIZE(run_data%sph_recvs%thetas)
            ALLOCATE(thetas_recv(Nt))
            thetas_recv=run_data%sph_recvs%thetas
        ELSEIF (run_data%sph_recvs%thetas_by_source) THEN
            Nt=run_data%Sources(I)%Currents_Data%SPH_Source_Domain%Ntheta
            ALLOCATE(thetas_recv(Nt))
            thetas_recv=GET_INTERVALS_CENTRES(run_data%Sources(I)%Currents_Data%SPH_Source_Domain%thetas)
        ELSE
            Nt=run_data%SPH_Anomaly%Ntheta
            ALLOCATE(thetas_recv(Nt))
            thetas_recv=GET_INTERVALS_CENTRES(run_data%SPH_Anomaly%thetas)
        ENDIF

        phi_recv=RAD2DEG(phi_recv)
        thetas_recv=RAD2DEG(thetas_recv)

        Nr=SIZE(run_data%sph_recvs%depths)
        N=Nt*Np_loc*Nr
        ALLOCATE(thetas(N), phis(N), depths(N))
        J=1
        DO Ip=LBOUND(phi_recv,1), UBOUND(phi_recv,1)
            DO It=1, Nt
                DO Ir=1, Nr
                    thetas(J)=thetas_recv(It)
                    phis(J)=phi_recv(Ip)
                    depths(J)=run_data%sph_recvs%depths(Ir)
                    J=J+1
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_OBS_COORDS_CART(run_data,I, x, y, depths)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        REAL(DP), INTENT(INOUT) , ALLOCATABLE :: x(:), y(:), depths(:)
        INTEGER :: Ny_loc(2), Nd, Nm, N, Nx
        INTEGER :: J, Ix, Iy, Iz, Im
        REAL(DP) :: dx, dy
        IF (ALLOCATED(x)) DEALLOCATE(x)
        IF (ALLOCATED(y)) DEALLOCATE(y)
        IF (ALLOCATED(depths)) DEALLOCATE(depths)
        IF (run_data%solver%PROBLEM_TYPE==PROBLEM_3D) THEN
            Ny_loc=run_data%CART_Anomaly%Ny_loc
            Nx=run_data%CART_Anomaly%Nx
            dx=run_data%CART_Anomaly%dx
            dy=run_data%CART_Anomaly%dy
        ELSE
            Ny_loc=run_data%Sources(I)%Currents_Data%Cart_Source_Domain%Ny_loc
            Nx=run_data%Sources(I)%Currents_Data%Cart_Source_Domain%Nx
            dx=run_data%Sources(I)%Currents_Data%Cart_Source_Domain%dx
            dy=run_data%Sources(I)%Currents_Data%Cart_Source_Domain%dy
        ENDIF
        Nd=SIZE(run_data%Cart_recvs%depths)
        Nm=SIZE(run_data%Cart_recvs%xshifts)
        N=Nd*Nm*Nx*(Ny_loc(2)-Ny_loc(1)+1)
        ALLOCATE(x(N), y(N), depths(N))
        J=1
        DO Iy=Ny_loc(1), Ny_loc(2)
            DO Ix=1,Nx
                DO Im=1, Nm
                    DO Iz=1, Nd
                        depths(J)=run_data%Cart_recvs%depths(Iz)
                        x(J)=dx*Ix-dx/R_TWO+run_data%Cart_recvs%xshifts(Im)
                        y(J)=dy*Iy-dy/R_TWO+run_data%Cart_recvs%yshifts(Im)
                        J=J+1
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    FUNCTION GET_INTERVALS_CENTRES(A) RESULT(RES)
        REAL(DP), INTENT(IN) :: A(0:)
        REAL(DP)             :: RES(1:SIZE(A)-1)
        RES=(A(0:SIZE(A)-2)+A(1:SIZE(A)-1))/R_TWO
    ENDFUNCTION
ENDMODULE
