MODULE RECEIVERS_UTILS_MODULE
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE ANGULAR_UTILITIES_MODULE
    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE
    USE CTL_TYPES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE CONTAINERS_MODULE
    USE PROJECTIONS_MODULE
    USE FIELDS_PROJECTIONS_MODULE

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
    PUBLIC :: GET_OBS_COORDS_CART_LAT_ONLY
    PUBLIC :: GET_OBS_COORDS_SPH_FROM_CART
    PUBLIC :: GET_INTERVALS_CENTRES
    PUBLIC :: GET_RECV_POSITION, GET_RECV_GRID_POSITION
    PUBLIC :: GET_INV_RAD_INTERP_COEFFS
    PUBLIC :: GET_FIELD_AT_SITE_CART_ARRAY
    PUBLIC :: GET_FIELD_AT_SITE_SPH_ARRAY

    PUBLIC :: CHECK_GRID_COORDS_CART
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
        IF (.NOT. run_data%sph_recvs%site_wise) THEN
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
        ELSE
            N=Nt*Nr
            ALLOCATE(thetas(N), phis(N), depths(N))
            J=1
            DO It=1, Nt
                DO Ir=1, Nr
                    thetas(J)=thetas_recv(It)
                    phis(J)=phi_recv(It)
                    depths(J)=run_data%sph_recvs%depths(Ir)
                    J=J+1
                ENDDO
            ENDDO
        ENDIF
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
        IF (run_data%solver%PROBLEM_TYPE==PROBLEM_3D .OR. ALLOCATED(run_data%CART_Anomaly)) THEN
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
    
    SUBROUTINE GET_OBS_COORDS_CART_LAT_ONLY(run_data, x, y, I)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(INOUT) , ALLOCATABLE :: x(:,:,:,:), y(:,:,:,:)
        INTEGER, OPTIONAL, INTENT(IN) :: I
        INTEGER :: Ny_loc(2), Nd, Nm, N, Nx
        INTEGER :: Ix, Iy, Iz, Im
        REAL(DP) :: dx, dy
        IF (ALLOCATED(x)) DEALLOCATE(x)
        IF (ALLOCATED(y)) DEALLOCATE(y)
        IF (ALLOCATED(run_data%CART_Anomaly)) THEN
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
        ALLOCATE(x(Nm, Nx, Ny_loc(1):Ny_loc(2), Nd))
        ALLOCATE(y(Nm, Nx, Ny_loc(1):Ny_loc(2), Nd))
        DO Iy=Ny_loc(1), Ny_loc(2)
            DO Ix=1,Nx
                DO Iz=1, Nd
                    DO Im=1, Nm
                        x(Im, Ix, Iy, Iz)=dx*Ix-dx/R_TWO+run_data%Cart_recvs%xshifts(Im)&
                            -run_data%CART_Anomaly%X_origin
                        y(Im, Ix, Iy, Iz)=dy*Iy-dy/R_TWO+run_data%Cart_recvs%yshifts(Im)&
                            -run_data%CART_Anomaly%Y_origin
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_OBS_COORDS_SPH_FROM_CART(run_data, pr_data, theta, phi, I)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(PROJ_DATA_TYPE), INTENT(IN) :: pr_data
        REAL(DP), INTENT(INOUT), ALLOCATABLE :: theta(:,:,:,:), phi(:,:,:,:)
        INTEGER, OPTIONAL, INTENT(IN) :: I
        INTEGER :: Ny_loc(2), Nd, Nm, N, Nx
        INTEGER :: Ix, Iy, Iz, Im
        REAL(DP) :: dx, dy, x, y, theta0, phi0
        TYPE(PROJ_SUB ) :: PROJ
        CALL READ_PROJECTION_DATA(pr_data, PROJ)

        IF (ALLOCATED(theta)) DEALLOCATE(theta)
        IF (ALLOCATED(phi)) DEALLOCATE(phi)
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
        ALLOCATE(theta(Nm, Nx, Ny_loc(1):Ny_loc(2), Nd))
        ALLOCATE(phi(Nm, Nx, Ny_loc(1):Ny_loc(2), Nd))
        DO Iy=Ny_loc(1), Ny_loc(2)
            DO Ix=1,Nx
                DO Iz=1, Nd
                    DO Im=1, Nm
                        x=dx*Ix-dx/R_TWO+run_data%Cart_recvs%xshifts(Im)&
                            -run_data%CART_Anomaly%X_origin
                        y=dy*Iy-dy/R_TWO+run_data%Cart_recvs%yshifts(Im)&
                            -run_data%CART_Anomaly%Y_origin

                        CALL PROJ%CART_TO_SPH(x, y, theta0, phi0, PROJ%add_data)

                        theta(Im, Iz, Ix, Iy)=theta0
                        phi(Im, Iz, Ix, Iy)=phi0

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
        INTEGER::  Nx, Ny, Id, Im, Nm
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
        Nm=SIZE(run_data%Cart_recvs%xshifts)
        Im=MODULO(Iz, Nm)+1
        Id=(Iz-Im)/Nm+1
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
        REAL(DP) :: x0, y0, z0, dd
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
            dd=INSIDE_FRAME(x1, y1, dx, dy, Ix, Iy, &
                run_data%Cart_recvs%xshifts,&
                run_data%Cart_recvs%yshifts)
#ifdef print_if_out
            IF  (dd<R_ZERO)   PRINT*, "OUT:",  dd, x1, y1, (Ix-0.5)*dx, (Iy-0.5)*dy
#endif
        ENDIF

        Iz=Im+(Id-1)*SIZE(run_data%Cart_recvs%xshifts)
        AT_THIS_PROC= (Ny_loc(1) <= Iy .AND. Iy <= Ny_loc(2))
        CALL GET_COORDS_BY_GRID_SITE(run_data, Ix, Iy, Iz, x0, y0, z0)
        
        IF (ABS(x-x0)> dx .OR. ABS(y-y0)> dy ) THEN
            PRINT*, x, y, "||", x-x0, y-y0, dx, dy
           STOP 55

        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE CHECK_GRID_COORDS_CART(run_data, x, y, z, check_arr)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(IN) :: x, y, z
        REAL(DP), INTENT(OUT) :: check_arr(5)
        INTEGER :: Ix, Iy, Iz
        INTEGER::  Nx, Ny, Id, Im, Ny_loc(2)
        REAL(DP) :: dx, dy
        REAL(DP) :: sz, sx, sy
        REAL(DP) :: x1, y1
        REAL(DP) :: x0, y0, z0, dd

        Ny_loc=run_data%CART_Anomaly%Ny_loc

        Nx=run_data%CART_Anomaly%Nx
        Ny=run_data%CART_Anomaly%Ny
        dx=run_data%CART_Anomaly%dx
        dy=run_data%CART_Anomaly%dy

        Id=POS_SEARCH(z, run_data%Cart_recvs%depths)
        sz=ABS(z-run_data%Cart_recvs%depths(Id))

        x1=x + run_data%CART_Anomaly%X_origin
        y1=y + run_data%CART_Anomaly%Y_origin

        CALL POS_SEARCH_LAT(x1, y1,  dx, dy, Nx, Ny, &
            run_data%Cart_recvs%xshifts, run_data%Cart_recvs%yshifts,  Ix, Iy, Im)
        sx=(dx*Ix-dx/R_TWO+run_data%Cart_recvs%xshifts(Im)-x1)
        sy=(dy*Iy-dy/R_TWO+run_data%Cart_recvs%yshifts(Im)-y1)

        check_arr=R_ONE
        IF (sz**2+sy**2+sx**2 >EPSILON(R_ONE)) THEN
            dd=INSIDE_FRAME(x1, y1, dx, dy, Ix, Iy, &
                run_data%Cart_recvs%xshifts,&
                run_data%Cart_recvs%yshifts)
            check_arr(1)=dd
            check_arr(2)=x1
            check_arr(3)=(Ix-0.5)*dx
            check_arr(4)=y1
            check_arr(5)=(Iy-0.5)*dy
        ENDIF

        Iz=Im+(Id-1)*SIZE(run_data%Cart_recvs%xshifts)

        CALL GET_COORDS_BY_GRID_SITE(run_data, Ix, Iy, Iz, x0, y0, z0)
        
        IF (ABS(x-x0)> dx .OR. ABS(y-y0)> dy ) THEN
            PRINT*, x, y, "||", x-x0, y-y0, dx, dy
           STOP 55

        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_FIELD_AT_SITE(x, y, z, run_data, I_src, I_nested, fields, E, H)
        REAL(DP), INTENT(IN) :: x, y, z !theta, phi, r
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src, I_nested
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        COMPLEX(DP), INTENT(OUT) :: E(:), H(:)
        IF (run_data%solver%SPHERICAL) THEN
            CALL GET_FIELD_AT_SITE_SPH(x, y, z, run_data, I_src, I_nested, fields, E, H)
        ELSE
            CALL GET_FIELD_AT_SITE_CART(x, y, z, run_data, I_src, I_nested, fields, E, H)
        ENDIF
    ENDSUBROUTINE
#define  not_implemented
    SUBROUTINE GET_FIELD_AT_SITE_SPH(theta, phi, z, run_data, I_src, I_nested, fields, E, H)
        REAL(DP), INTENT(IN) :: theta, phi, z
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src, I_nested
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        COMPLEX(DP), INTENT(OUT) :: E(:), H(:)
        INTEGER ::  I_theta_nb(2), I_phi_nb(2)
        REAL(DP) :: theta_nb(2,2), phi_nb(2,2), coeffs(2,2)
        INTEGER ::  Iz
        INTEGER :: J, I
#ifndef not_implemented
        Iz=POS_SEARCH(z, run_data%sph_recvs%depths)

        DO J=1,2
            I_theta_nb(J)=POS_SEARCH_NB(theta, &
                run_data%sph_recvs%thetas, R_TWO*J-R_THREE)
            theta_nb(J,:)=run_data%sph_recvs%thetas(I_theta_nb(J))

            I_phi_nb(J)=POS_SEARCH_NB(phi, &
                run_data%sph_recvs%phis, R_TWO*J-R_THREE)
            phi_nb(:,J)=run_data%sph_recvs%phis(I_phi_nb(J))
        ENDDO


        E=C_ZERO
        H=C_ZERO
#ifndef _CRAYFTN
        CALL GET_INTERPOLATION_COEFFS_THETA(theta, phi, theta_nb, phi_nb, coeffs)

        IF (ALLOCATED(fields(I_src)%nested) .AND. I_nested>0) THEN
            DO J=1,2
                DO I=1,2
                    E=E+coeffs(I, J)*&
                        fields(I_src)%nested(I_nested)&
                        &%E_a_out(:,I_theta_nb(I), Iz, I_phi_nb(J))
                    H=H+coeffs(I, J)*&
                        fields(I_src)%nested(I_nested)&
                        &%H_a_out(:,I_theta_nb(I), Iz, I_phi_nb(J))
                ENDDO
            ENDDO
        ELSE
            DO J=1,2
                DO I=1,2
                    E=E+coeffs(I, J)*&
                        fields(I_src)&
                        &%E_a(:,I_theta_nb(I), Iz, I_phi_nb(J))
                    H=H+coeffs(I, J)*&
                        fields(I_src)&
                        &%H_a(:,I_theta_nb(I), Iz, I_phi_nb(J))
                ENDDO
            ENDDO
        ENDIF
#endif
#endif
    ENDSUBROUTINE


    SUBROUTINE GET_FIELD_AT_SITE_CART(x, y, z, run_data, I_src, I_nested, fields, E, H)
        REAL(DP), INTENT(IN) :: x, y, z !theta, phi, r
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src, I_nested
        TYPE (FIELDS_CONTAINER), INTENT(IN) :: fields(:)
        COMPLEX(DP), INTENT(OUT) :: E(:), H(:)
        INTEGER :: Ix_nb(2,2), Iy_nb(2,2), Im_nb(2,2)
        LOGICAL :: AT_THIS_PROC
        REAL(DP) :: x_nb(2,2), y_nb(2,2), coeffs(2,2)
        INTEGER :: Ix, Iy, Iz, Id
        INTEGER :: Jx, Jy

        CALL GET_GRID_COORDS_CART(run_data, x, y, z, Ix, Iy, Iz, AT_THIS_PROC, I_src)
        CALL GET_SITE_NEIGHBOURS(x, y, run_data%cart_anomaly,&
            run_data%cart_recvs,  Ix_nb, Iy_nb, Im_nb)
        DO Jy=1,2
            DO Jx=1,2
                x_nb(Jx, Jy)=run_data%CART_Anomaly%dx*(Ix_nb(Jx, Jy)-R_HALF)&
                    +run_data%Cart_recvs%xshifts(Im_nb(Jx, Jy)) &
                    -run_data%CART_Anomaly%X_origin
                y_nb(Jx, Jy)=run_data%CART_Anomaly%dy*(Ix_nb(Jx, Jy)-R_HALF)&
                    +run_data%Cart_recvs%yshifts(Im_nb(Jx, Jy)) &
                    -run_data%CART_Anomaly%Y_origin
            ENDDO
        ENDDO

        CALL GET_INTERPOLATION_COEFFS_CART(x, y, x_nb, y_nb, [1,1,1,1], coeffs)
        Id=Iz/SIZE(run_data%Cart_recvs%xshifts) ! INTEGER DIVISION!
        Im_nb=Im_nb+(Id)*SIZE(run_data%Cart_recvs%xshifts)

        E=C_ZERO
        H=C_ZERO
        IF (ALLOCATED(fields(I_src)%nested) .AND. I_nested>0) THEN
            DO Jy=1,2
                DO Jx=1,2
                    E=E+coeffs(Jx, Jy)*&
                        fields(I_src)%nested(I_nested)&
                        &%E_a_out(Im_nb(Jx, Jy),:, Ix_nb(Jx,Jy), Iy_nb(Jx, Jy))
                    H=H+coeffs(Jx, Jy)*&
                        fields(I_src)%nested(I_nested)&
                        &%H_a_out(Im_nb(Jx, Jy),:, Ix_nb(Jx,Jy), Iy_nb(Jx, Jy))
                ENDDO
            ENDDO
        ELSE
            DO Jy=1,2
                DO Jx=1,2
                    E=E+coeffs(Jx, Jy)*&
                        fields(I_src)%E_a(Im_nb(Jx, Jy),:, Ix_nb(Jx,Jy), Iy_nb(Jx, Jy))
                    H=H+coeffs(Jx, Jy)*&
                        fields(I_src)%H_a(Im_nb(Jx, Jy),:, Ix_nb(Jx,Jy), Iy_nb(Jx, Jy))
                ENDDO
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_INTERPOLATION_COEFFS_SPH(theta, phi, theta_nb, phi_nb, C)
        REAL(DP), INTENT(IN) :: theta, phi
        REAL(DP), INTENT(IN) :: theta_nb(4), phi_nb(4)
        REAL(DP), INTENT(OUT) :: C(4)
        REAL(DP) :: R2(4), s
        INTEGER :: I_min
        R2=SIN ((theta_nb-theta)/R_TWO)**2&
            +SIN(theta_nb)*SIN(theta)&
            *SIN((phi_nb-phi)/R_TWO)**2

        I_min=MINLOC(R2,1)
        IF (R2(I_min) <=1e-14_DP) THEN
            C=R_ZERO
            C(I_min)=R_ONE
        ELSE
            R2=R_ONE/R2
            s=SUM(R2)
            C=R2/s
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_INTERPOLATION_COEFFS_SPH_BI_LINEAR(theta, phi, theta_nb, phi_nb, C)
        REAL(DP), INTENT(IN) :: theta, phi
        REAL(DP), INTENT(IN) :: theta_nb(2, 2), phi_nb(2, 2)
        REAL(DP), INTENT(OUT) :: C(2,2)
        REAL(DP) :: Ct(2), Cp(2)
        Ct(1)=(theta_nb(2,1)-theta)/(theta_nb(2,1)-theta_nb(1,1)) 
        Ct(2)=(theta-theta_nb(1,1))/(theta_nb(2,1)-theta_nb(1,1)) 

        Cp(1)=(phi_nb(1,2)-phi)/(phi_nb(1,2)-phi_nb(1,1))
        Cp(2)=(phi-phi_nb(1,1))/(phi_nb(1,2)-phi_nb(1,1)) 

        C(1,1)=Ct(1)*Cp(1) 
        C(1,2)=Ct(1)*Cp(2) 
        C(2,1)=Ct(2)*Cp(1) 
        C(2,2)=Ct(2)*Cp(2) 
    ENDSUBROUTINE

    SUBROUTINE GET_INTERPOLATION_COEFFS_SPH_BI_LIN_SAME_THETA(phi, phi_nb, C)
        REAL(DP), INTENT(IN) :: phi
        REAL(DP), INTENT(IN) ::  phi_nb(2, 2)
        REAL(DP), INTENT(OUT) :: C(2,2)
        REAL(DP) :: Ct(2), Cp(2)
        Ct=0.5_DP

        Cp(1)=(phi_nb(1,2)-phi)/(phi_nb(1,2)-phi_nb(1,1))
        Cp(2)=(phi-phi_nb(1,1))/(phi_nb(1,2)-phi_nb(1,1)) 
        C(1,1)=Ct(1)*Cp(1) 
        C(1,2)=Ct(1)*Cp(2) 
        C(2,1)=Ct(2)*Cp(1) 
        C(2,2)=Ct(2)*Cp(2) 
    ENDSUBROUTINE

    SUBROUTINE GET_INTERPOLATION_COEFFS_SPH_BI_LIN_SAME_PHI(theta, theta_nb, C)
        REAL(DP), INTENT(IN) :: theta
        REAL(DP), INTENT(IN) :: theta_nb(2, 2)
        REAL(DP), INTENT(OUT) :: C(2,2)
        REAL(DP) :: Ct(2), Cp(2)
        Ct(1)=(theta_nb(2,1)-theta)/(theta_nb(2,1)-theta_nb(1,1)) 
        Ct(2)=(theta-theta_nb(1,1))/(theta_nb(2,1)-theta_nb(1,1)) 

        Cp=0.5_DP

        C(1,1)=Ct(1)*Cp(1) 
        C(1,2)=Ct(1)*Cp(2) 
        C(2,1)=Ct(2)*Cp(1) 
        C(2,2)=Ct(2)*Cp(2) 
    ENDSUBROUTINE


    SUBROUTINE GET_INTERPOLATION_COEFFS_CART(x, y, x_nb, y_nb, I_pos, C)
        REAL(DP), INTENT(IN) :: x, y
        REAL(DP), INTENT(IN) :: x_nb(4), y_nb(4)
        INTEGER, INTENT(IN) :: I_pos(4)
        REAL(DP), INTENT(OUT) :: C(4)
        REAL(DP) :: R2(SIZE(C)), s
        INTEGER :: I_min, I, J
        J=1
        DO I=1, 4
            IF (I_pos(I)>0) THEN 
                R2(J)=(x-x_nb(I))**2+(y-y_nb(I))**2
                J=J+1
            ENDIF
        ENDDO
        J=J-1
        I_min=MINLOC(R2(1:J),1)
        C=R_ZERO
        IF (R2(I_min) <=RECV_DIST_TH2) THEN
            C(I_min)=R_ONE
        ELSE
            R2(1:J)=R_ONE/R2(1:J)
            s=SUM(R2(1:J))
            J=1
            DO I=1, 4
                IF (I_pos(I)>0) THEN 
                    C(I)=R2(J)/s
                    J=J+1
                ENDIF
            ENDDO
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE GET_FIELD_AT_SITE_CART_ARRAY(x0, y0, z0, X, Y, Z, E, H, E0, H0)
        REAL(DP), INTENT(IN) :: x0, y0, z0
        REAL(DP), INTENT(IN) :: X(:), Y(:), Z(:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) :: E(:,:), H(:,:) !E(E_X:E_Z,:)
        COMPLEX(DP), INTENT(OUT) :: E0(:), H0(:)
        INTEGER :: NB(3), I_pos(2,2)
        REAL(DP) :: x_nb(2,2), y_nb(2,2), coeffs(2,2)
        INTEGER :: Jx, Jy
        NB(3)=0 !NO INTERPOLATION ALONG Z
        x_nb=HUGE(R_ONE)
        y_nb=HUGE(R_ONE)
        DO Jy=1,2
            NB(2)=2*Jy-3
            DO Jx=1,2
                NB(1)=2*Jx-3
                CALL POS_SEARCH_3D_CART(x0, y0, z0, X, Y, Z, NB, I_pos(Jx, Jy))
                IF (I_pos(Jx, Jy)>0) THEN
                    x_nb(Jx, Jy)=X(I_pos(Jx, Jy))
                    y_nb(Jx, Jy)=Y(I_pos(Jx, Jy))
                ENDIF
            ENDDO
        ENDDO
        CALL GET_INTERPOLATION_COEFFS_CART(x0, y0, x_nb, y_nb, I_pos, coeffs)
        E0=C_ZERO
        H0=C_ZERO
        IF (ALLOCATED(E)) THEN
            DO Jy=1,2
                DO Jx=1,2
                    E0=E0+coeffs(Jx,Jy)*E(:, I_pos(Jx, Jy))
                ENDDO
            ENDDO
        ELSE
            E0=HUGE(R_ONE)
        ENDIF
        IF (ALLOCATED(H)) THEN
            DO Jy=1,2
                DO Jx=1,2
                    H0=H0+coeffs(Jx,Jy)*H(:, I_pos(Jx, Jy))
                ENDDO
            ENDDO
        ELSE
            H0=HUGE(R_ONE)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_FIELD_AT_SITE_SPH_ARRAY(x0, y0, z0, X, Y, Z, E, H, E0, H0)
        REAL(DP), INTENT(IN) :: x0, y0, z0
        REAL(DP), INTENT(IN) :: X(:), Y(:), Z(:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) :: E(:,:), H(:,:) !E(E_THETA:E_R,:)
        COMPLEX(DP), INTENT(OUT) :: E0(:), H0(:)
        INTEGER :: NB(3), I_pos(2,2)
        REAL(DP) :: x_nb(2,2), y_nb(2,2), coeffs(2,2)
        INTEGER :: Jx, Jy
        NB(3)=0 !NO INTERPOLATION ALONG R
        DO Jy=1,2
            NB(2)=2*Jy-3
            DO Jx=1,2
                NB(1)=2*Jx-3
                CALL POS_SEARCH_3D_CART(x0, y0, z0, X, Y, Z, NB, I_pos(Jx, Jy))
                x_nb(Jx, Jy)=X(I_pos(Jx, Jy))
                y_nb(Jx, Jy)=Y(I_pos(Jx, Jy))
            ENDDO
        ENDDO
        IF (I_pos(1,1)==I_pos(1,2)) THEN
            IF (I_pos(2,1)==I_pos(1,1)) THEN
                coeffs=0.25_DP
            ELSE
                CALL GET_INTERPOLATION_COEFFS_SPH_BI_LIN_SAME_PHI(x0, x_nb, coeffs)
            ENDIF
        ELSEIF (I_pos(2,1)==I_pos(1,1)) THEN
            CALL GET_INTERPOLATION_COEFFS_SPH_BI_LIN_SAME_THETA(y0, y_nb, coeffs)
        ELSE
            CALL GET_INTERPOLATION_COEFFS_SPH_BI_LINEAR(x0, y0, x_nb, y_nb, coeffs)
        ENDIF

        E0=C_ZERO
        H0=C_ZERO
        IF (ALLOCATED(E)) THEN
            DO Jy=1,2
                DO Jx=1,2
                    E0=E0+coeffs(Jx,Jy)*E(:, I_pos(Jx, Jy))
                ENDDO
            ENDDO
        ELSE
            E0=HUGE(R_ONE)
        ENDIF
        IF (ALLOCATED(H)) THEN
            DO Jy=1,2
                DO Jx=1,2
                    H0=H0+coeffs(Jx,Jy)*H(:, I_pos(Jx, Jy))
                ENDDO
            ENDDO
        ELSE
            H0=HUGE(R_ONE)
        ENDIF
    ENDSUBROUTINE




    FUNCTION INSIDE_FRAME(x, y, dx, dy, Ix, Iy, xs, ys) RESULT(RES)
        REAL(DP), INTENT(IN) :: x, y
        REAL(DP), INTENT(IN) :: dx, dy
        INTEGER, INTENT(IN) :: Ix, Iy
        REAL(DP), INTENT(IN) :: xs(:), ys(:)
        REAL(DP) :: RES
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
        RES=MIN(x-xb(1), xb(2)-x, y-yb(1),yb(2)-y)
    ENDFUNCTION

    SUBROUTINE GET_INV_RAD_INTERP_COEFFS_ARR(run_data, coords, grid_coords,  interp_coeffs)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(IN) :: coords(3)
        INTEGER, INTENT(INOUT) :: grid_coords(3)
        REAL(DP),  INTENT(INOUT) :: interp_coeffs(:)
        CALL GET_INV_RAD_INTERP_COEFFS_XY(run_data, coords(1), coords(2), &
            grid_coords(2), grid_coords(3),  interp_coeffs)
        grid_coords(1)=(grid_coords(1)-1)/SIZE(interp_coeffs)+1
    ENDSUBROUTINE

    SUBROUTINE GET_INV_RAD_INTERP_COEFFS_XY(run_data, x, y, Ix, Iy,  interp_coeffs)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(IN) :: x, y
        INTEGER, INTENT(IN) :: Ix, Iy
        REAL(DP),  INTENT(INOUT) :: interp_coeffs(:)

        REAL(DP) :: x1, y1, rc2, sr2
        REAL(DP) :: R2(SIZE(run_data%Cart_recvs%xshifts))
        INTEGER :: Imin

        x1=x + run_data%CART_Anomaly%X_origin-(Ix-R_HALF)*run_data%CART_Anomaly%dx
        y1=y + run_data%CART_Anomaly%X_origin-(Iy-R_HALF)*run_data%CART_Anomaly%dy
        R2=(x1-run_data%Cart_recvs%xshifts)**2+(y1-run_data%Cart_recvs%yshifts)**2
        rc2=run_data%CART_Anomaly%dx**2+run_data%CART_Anomaly%dy**2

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

    FUNCTION POS_SEARCH_NB(x, A, nb) RESULT(Ipos)
        REAL(DP), INTENT(IN) :: x
        REAL(DP), INTENT(IN) :: A(:)
        REAL(DP), INTENT(IN) :: nb
        INTEGER :: Ipos
        REAL(DP) :: y, d
        INTEGER :: I
        y=HUGE(y)
        Ipos=-1
        DO I=1, SIZE(A)
            d=(A(I)-x)*nb
            IF (d<y .AND. d>=0) THEN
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

    SUBROUTINE GET_SITE_NEIGHBOURS(x, y, cart_anomaly, cart_recvs, &
            I_pos_x, I_pos_y, I_pos_m)
        REAL(DP), INTENT(IN) :: x, y
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: cart_anomaly
        TYPE(CART_RECEIVERS_TYPE), INTENT(IN) :: cart_recvs
        INTEGER, INTENT(OUT) :: I_pos_x(2,2), I_pos_y(2,2), I_pos_m(2,2)
        REAL(DP) :: NB(2), x1, y1
        INTEGER :: Ix, Iy
        x1=x + cart_anomaly%X_origin
        y1=y + cart_anomaly%Y_origin
        DO Iy=1,2
            NB(2)=R_TWO*Iy-R_THREE
            DO Ix=1,2
                NB(1)=R_TWO*Ix-R_THREE
                CALL POS_SEARCH_LAT_NB_CART(x1, y1, &
                    cart_anomaly%dx, cart_anomaly%dy, &
                    cart_anomaly%Nx, cart_anomaly%Ny, &
                    cart_recvs%xshifts, cart_recvs%yshifts, &
                    NB, I_pos_x(Ix, Iy), I_pos_y(Ix, Iy), I_pos_m(Ix, Iy))
            ENDDO
        ENDDO
    ENDSUBROUTINE
   
    


    SUBROUTINE POS_SEARCH_LAT_NB_CART(x, y, dx, dy, Nx, Ny, &
            xshifts, yshifts, NB, I_pos_x, I_pos_y, I_pos_m)
        REAL(DP), INTENT(IN) :: x, dx, xshifts(:)
        REAL(DP), INTENT(IN) :: y, dy, yshifts(:)
        INTEGER, INTENT(IN) :: Nx, Ny
        REAL(DP), INTENT(IN) :: NB(2)
        INTEGER, INTENT(OUT) :: I_pos_x, I_pos_y, I_pos_m  
        REAL(DP) :: d_min, lx, ly, d
        INTEGER :: Ix, Im, Iy
        d_min=HUGE(d_min)
        DO Im=1, SIZE(xshifts)
            DO Ix=1, Nx
                lx=(dx*Ix-dx/R_TWO+xshifts(Im)-x)*NB(1)
                DO Iy=1, Ny
                    ly=(dy*Iy-dy/R_TWO+yshifts(Im)-y)*NB(2)
                    d=lx**2+ly**2
                    IF (d<d_min .AND. lx>=0 .AND. ly>=0) THEN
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

    SUBROUTINE POS_SEARCH_3D_CART(x0, y0, z0, X, Y, Z, NB, I_pos)
        REAL(DP), INTENT(IN) :: x0, y0, z0
        REAL(DP), INTENT(IN) :: X(:), Y(:), Z(:)
        INTEGER, INTENT(IN) ::  NB(3)
        INTEGER, INTENT(OUT) :: I_pos
        REAL(DP) :: d_min, lx, ly, lz, d
        LOGICAL :: r_dir
        INTEGER :: I
        d_min=HUGE(d_min)
        I_pos=-1
        DO I=1, SIZE(X)
            lx=(x0-X(I))
            ly=(y0-Y(I))
            lz=(z0-Z(I))
            d=lx**2+ly**2+lz**2
            r_dir= lx*NB(1)>=0 .AND. ly*NB(2)>=0 .AND. lz*NB(3)>=0
            IF (d<d_min .AND. r_dir) THEN
                d_min=d
                I_pos=I
            ENDIF
        ENDDO 
    ENDSUBROUTINE
ENDMODULE
