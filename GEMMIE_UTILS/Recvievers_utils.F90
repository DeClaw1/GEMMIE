MODULE RECIEVERS_UTILS_MODULE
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

    REAL(DP), PARAMETER ::GROUND_LEVEL_THRESHOLD=1E-9_DP  !1 nanometer

    REAL(DP), PARAMETER :: RECV_DIST_TH2=1e-4_DP

    INTERFACE GET_RECV_POSITION
        MODULE PROCEDURE GET_COORDS_BY_GRID_ARRAY
        MODULE PROCEDURE GET_COORDS_BY_GRID_SITE
    ENDINTERFACE

    INTERFACE GET_RECV_GRID_POSITION
        MODULE PROCEDURE GET_GRID_COORDS_ARRAY
        MODULE PROCEDURE GET_GRID_COORDS_SITE
    ENDINTERFACE
    INTERFACE GET_INV_RAD_INTERP_COEFFS
        MODULE PROCEDURE GET_INV_RAD_INTERP_COEFFS_ARR
        MODULE PROCEDURE GET_INV_RAD_INTERP_COEFFS_XY
    ENDINTERFACE
    PUBLIC :: OBTAIN_PHI_RECV
    PUBLIC :: GET_OBS_COORDS_SPH, GET_OBS_COORDS_CART
    PUBLIC :: GET_INTERVALS_CENTRES
    PUBLIC :: GET_RECV_POSITION, GET_RECV_GRID_POSITION
    PUBLIC :: GET_INV_RAD_INTERP_COEFFS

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
                DO Iz=1, Nd
                    DO Im=1, Nm
                        depths(J)=run_data%Cart_recvs%depths(Iz)
                        x(J)=dx*Ix-dx/R_TWO+run_data%Cart_recvs%xshifts(Im)&
                            -run_data%CART_Anomaly%X_origin
                        y(J)=dy*Iy-dy/R_TWO+run_data%Cart_recvs%yshifts(Im)&
                            -run_data%CART_Anomaly%Y_origin
                        J=J+1
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_COORDS_BY_GRID_ARRAY(run_data, grid_coords, coords, I_src)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: grid_coords(3)
        REAL(DP), INTENT(OUT) :: coords(3)
        INTEGER, OPTIONAL, INTENT(IN) :: I_src
        REAL(DP) :: x, y, z
        INTEGER :: Ix, Iy, Iz

        Iz=grid_coords(1)
        Ix=grid_coords(2)
        Iy=grid_coords(3)

        IF (PRESENT(I_src)) THEN
            CALL GET_COORDS_BY_GRID_SITE(run_data, Ix, Iy, Iz, x, y, z, I_src)
        ELSE
            CALL GET_COORDS_BY_GRID_SITE(run_data, Ix, Iy, Iz, x, y, z)
        ENDIF

        coords(1)=x
        coords(2)=y
        coords(3)=z
    ENDSUBROUTINE

    SUBROUTINE GET_COORDS_BY_GRID_SITE(run_data, Ix, Iy, Iz, x, y, z, I_src)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: Ix, Iy, Iz
        REAL(DP), INTENT(OUT) :: x, y, z
        INTEGER, OPTIONAL, INTENT(IN) :: I_src
        IF (run_data%solver%SPHERICAL) THEN
        ELSE
            IF (PRESENT(I_src)) THEN
                CALL GET_COORDS_BY_GRID_CART(run_data, Ix, Iy, Iz, x, y, z, I_src)
            ELSE
                CALL GET_COORDS_BY_GRID_CART(run_data, Ix, Iy, Iz, x, y, z)
            ENDIF

        ENDIF
    ENDSUBROUTINE


    SUBROUTINE GET_COORDS_BY_GRID_CART(run_data, Ix, Iy, Iz, x, y, z, I_src)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: Ix, Iy, Iz
        REAL(DP), INTENT(OUT) :: x, y, z
        INTEGER, OPTIONAL, INTENT(IN) :: I_src
        INTEGER::  Nx, Ny, Id, Im, Nd
        REAL(DP) :: dx, dy
        IF (run_data%solver%PROBLEM_TYPE==PROBLEM_3D) THEN
            Nx=run_data%CART_Anomaly%Nx
            Ny=run_data%CART_Anomaly%Nx
            dx=run_data%CART_Anomaly%dx
            dy=run_data%CART_Anomaly%dy
        ELSE
            Nx=run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%Nx
            Ny=run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%Ny
            dx=run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%dx
            dy=run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%dy
        ENDIF
        Nd=SIZE(run_data%Cart_recvs%depths)
        Im=MODULO(Iz, Nd)
        Id=(Iz-Im)/Nd+1
        z=run_data%Cart_recvs%depths(Id)
        IF (ABS(z) < GROUND_LEVEL_THRESHOLD) z=R_ZERO
        x=dx*Ix-dx/R_TWO+run_data%Cart_recvs%xshifts(Im) &
            -run_data%CART_Anomaly%X_origin
        y=dy*Iy-dy/R_TWO+run_data%Cart_recvs%yshifts(Im) &
            -run_data%CART_Anomaly%Y_origin
    ENDSUBROUTINE

    SUBROUTINE GET_GRID_COORDS_ARRAY(run_data, coords, grid_coords, AT_THIS_PROC, I_src)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(IN) :: coords(3)
        INTEGER, INTENT(OUT) :: grid_coords(3)
        LOGICAL, OPTIONAL, INTENT(OUT) :: AT_THIS_PROC
        INTEGER, OPTIONAL, INTENT(IN) :: I_src
        REAL(DP) :: x, y, z
        INTEGER :: Ix, Iy, Iz
        LOGICAL :: tmp
        x=coords(1)
        y=coords(2)
        z=coords(3)
        IF (PRESENT(I_src)) THEN
            CALL GET_GRID_COORDS_SITE(run_data, x, y, z, Ix, Iy, Iz, tmp, I_src)
        ELSE
            CALL GET_GRID_COORDS_SITE(run_data, x, y, z, Ix, Iy, Iz, tmp)
        ENDIF
        grid_coords(1)=Iz
        grid_coords(2)=Ix
        grid_coords(3)=Iy
        IF (PRESENT(AT_THIS_PROC)) AT_THIS_PROC=tmp
    ENDSUBROUTINE

    SUBROUTINE GET_GRID_COORDS_SITE(run_data, x, y, z, Ix, Iy, Iz, AT_THIS_PROC, I_src)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(IN) :: x, y, z
        INTEGER, INTENT(OUT) :: Ix, Iy, Iz
        LOGICAL, OPTIONAL, INTENT(OUT) :: AT_THIS_PROC
        INTEGER, OPTIONAL, INTENT(IN) :: I_src
        LOGICAL :: tmp
        IF (run_data%solver%SPHERICAL) THEN
        ELSE
            IF (PRESENT(I_src)) THEN
                CALL GET_GRID_COORDS_CART(run_data, x, y, z, Ix, Iy, Iz, tmp, I_src)
            ELSE
                CALL GET_GRID_COORDS_CART(run_data, x, y, z, Ix, Iy, Iz, tmp)
            ENDIF

        ENDIF
        IF (PRESENT(AT_THIS_PROC)) AT_THIS_PROC=tmp
    ENDSUBROUTINE

    SUBROUTINE GET_GRID_COORDS_CART(run_data, x, y, z, Ix, Iy, Iz, AT_THIS_PROC, I_src)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(IN) :: x, y, z
        INTEGER, INTENT(OUT) :: Ix, Iy, Iz
        LOGICAL, INTENT(OUT) :: AT_THIS_PROC
        INTEGER, OPTIONAL, INTENT(IN) :: I_src
        INTEGER::  Nx, Ny, Id, Im, Ny_loc(2)
        REAL(DP) :: dx, dy
        REAL(DP) :: sz, sx, sy
        REAL(DP) :: x1, y1
        REAL(DP) :: x0, y0, z0
        LOGICAL :: chk
        IF (run_data%solver%PROBLEM_TYPE==PROBLEM_3D) THEN
            Ny_loc=run_data%CART_Anomaly%Ny_loc

            Nx=run_data%CART_Anomaly%Nx
            Ny=run_data%CART_Anomaly%Ny
            dx=run_data%CART_Anomaly%dx
            dy=run_data%CART_Anomaly%dy
        ELSE
            Ny_loc=run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%Ny_loc
            Nx=run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%Nx
            Ny=run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%Ny
            dx=run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%dx
            dy=run_data%Sources(I_src)%Currents_Data%Cart_Source_Domain%dy
        ENDIF
        Id=POS_SEARCH(z, run_data%Cart_recvs%depths)
        sz=ABS(z-run_data%Cart_recvs%depths(Id))

        x1=x + run_data%CART_Anomaly%X_origin
        y1=y + run_data%CART_Anomaly%Y_origin

        CALL POS_SEARCH_LAT(x1, y1,  dx, dy, Nx, Ny, &
            run_data%Cart_recvs%xshifts, run_data%Cart_recvs%yshifts,  Ix, Iy, Im)
        sx=(dx*Ix-dx/R_TWO+run_data%Cart_recvs%xshifts(Im)-x1)
        sy=(dy*Iy-dy/R_TWO+run_data%Cart_recvs%yshifts(Im)-y1)

        IF (sz**2+sy**2+sx**2 >EPSILON(R_ONE)) THEN
            chk=INSIDE_FRAME(x1, y1, dx, dy, Ix, Iy, &
                run_data%Cart_recvs%xshifts,&
                run_data%Cart_recvs%yshifts)
            !IF (chk) THEN
            !    PRINT*, 'Inside frame', x, y, Ix, Iy, SQRT(sx**2+sy**2)
            !ELSE
                !PRINT*, 'Outside frame. Min dist to cell:', &
                 !   MIN(x1-(Ix-1)*dx, y1-(Iy-1)*dy,  (Ix)*dx-x1, (Iy)*dy-y1), SQRT(sx**2+sy**2)
            IF  (.NOT. chk)   PRINT*, "OUT:",  SQRT(sx**2+sy**2)
           !ENDIF
        ENDIF

        Iz=Im+(Id-1)*SIZE(run_data%Cart_recvs%xshifts)
        AT_THIS_PROC= (Ny_loc(1) <= Iy .AND. Iy <= Ny_loc(2))

        CALL GET_COORDS_BY_GRID_SITE(run_data, Ix, Iy, Iz, x0, y0, z0)
        
        IF (ABS(x-x0)> dx .OR. ABS(y-y0)> dy ) THEN
            PRINT*, x, y, "||", x-x0, y-y0
           STOP 55

        ENDIF
    ENDSUBROUTINE

    FUNCTION INSIDE_FRAME(x, y, dx, dy, Ix, Iy, xs, ys) RESULT(RES)
        REAL(DP), INTENT(IN) :: x, y
        REAL(DP), INTENT(IN) :: dx, dy
        INTEGER, INTENT(IN) :: Ix, Iy
        REAL(DP), INTENT(IN) :: xs(:), ys(:)
        LOGICAL :: RES
        REAL(DP) :: xb(2), yb(2)
        REAL(DP) :: xss(2), yss(2)

        xss(1)=MINVAL(xs)
        xss(2)=MAXVAL(xs)

        yss(1)=MINVAL(ys)
        yss(2)=MAXVAL(ys)

        xb(1)=Ix*dx-dx*R_HALF+xss(1)
        xb(2)=Ix*dx-dx*R_HALF+xss(2)

        yb(1)=Iy*dy-dy*R_HALF+yss(1)
        yb(2)=Iy*dy-dy*R_HALF+yss(2)
        RES= x>=xb(1) .AND. x<=xb(2) .AND. y>=yb(1) .AND. y<=yb(2)
    ENDFUNCTION

    SUBROUTINE GET_INV_RAD_INTERP_COEFFS_ARR(run_data, coords, grid_coords,  interp_coeffs)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(IN) :: coords(3)
        INTEGER, INTENT(INOUT) :: grid_coords(3)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: interp_coeffs(:)
        CALL GET_INV_RAD_INTERP_COEFFS_XY(run_data, coords(1), coords(2), &
            grid_coords(2), grid_coords(3),  interp_coeffs)
        grid_coords(1)=(grid_coords(1)-1)/SIZE(interp_coeffs)+1
    ENDSUBROUTINE

    SUBROUTINE GET_INV_RAD_INTERP_COEFFS_XY(run_data, x, y, Ix, Iy,  interp_coeffs)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(IN) :: x, y
        INTEGER, INTENT(IN) :: Ix, Iy
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: interp_coeffs(:)

        REAL(DP) :: x1, y1, rc2, sr2
        REAL(DP) :: R2(SIZE(run_data%Cart_recvs%xshifts))
        INTEGER :: Imin
        IF (ALLOCATED(interp_coeffs)) DEALLOCATE(interp_coeffs)

        x1=x + run_data%CART_Anomaly%X_origin-(Ix-R_HALF)*run_data%CART_Anomaly%dx
        y1=y + run_data%CART_Anomaly%X_origin-(Iy-R_HALF)*run_data%CART_Anomaly%dy
        R2=(x1-run_data%Cart_recvs%xshifts)**2+(y1-run_data%Cart_recvs%yshifts)**2
        rc2=run_data%CART_Anomaly%dx**2+run_data%CART_Anomaly%dy**2

        ALLOCATE(interp_coeffs(SIZE(R2)))
        Imin=MINLOC(R2,1)
        IF (R2(Imin) <=rc2*RECV_DIST_TH2) THEN
            interp_coeffs=R_ZERO
            interp_coeffs(Imin)=R_ONE
        ELSE
            R2=R_ONE/R2
            sr2=SUM(R2)
            interp_coeffs=R2/sr2
        ENDIF
    ENDSUBROUTINE


    FUNCTION POS_SEARCH(x, A) RESULT(Ipos)
        REAL(DP), INTENT(IN) :: x
        REAL(DP), INTENT(IN) :: A(:)
        INTEGER :: Ipos
        REAL(DP) :: y, d
        INTEGER :: I
        y=HUGE(y)
        Ipos=-1
        DO I=1, SIZE(A)
            d=ABS(A(I)-x)
            IF (d<y) THEN
                y=d
                Ipos=I
            ENDIF
        ENDDO 
    ENDFUNCTION

    SUBROUTINE POS_SEARCH_LAT(x, y, dx, dy, Nx, Ny, xshifts, yshifts, I_pos_x, I_pos_y, I_pos_m)
        REAL(DP), INTENT(IN) :: x, dx, xshifts(:)
        REAL(DP), INTENT(IN) :: y, dy, yshifts(:)
        INTEGER, INTENT(IN) :: Nx, Ny
        INTEGER, INTENT(OUT) :: I_pos_x, I_pos_y, I_pos_m  
        REAL(DP) :: d_min, lx, ly, d
        INTEGER :: Ix, Im, Iy
        d_min=HUGE(d_min)
        DO Im=1, SIZE(xshifts)
            DO Ix=1, Nx
                lx=ABS(dx*Ix-dx/R_TWO+xshifts(Im)-x)
                DO Iy=1, Ny
                    ly=ABS(dy*Iy-dy/R_TWO+yshifts(Im)-y)
                    d=lx**2+ly**2
                    IF (d<d_min) THEN
                        d_min=d
                        I_pos_x=Ix
                        I_pos_y=Iy
                        I_pos_m=Im
                    ENDIF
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
