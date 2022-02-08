PROGRAM SIMPLE_EARTH
    USE ISO_C_BINDING
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE LOGGER_MODULE
!    USE BATHYMETRY_TO_CONDUCTIVITY
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE CTL_TYPES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE PROJECTIONS_MODULE
    USE FIELDS_PROJECTIONS_MODULE
    USE MPI_UTILITIES_MODULE
    USE GAUSS_INTEGRATION_MODULE


    IMPLICIT NONE

    REAL(DP), PARAMETER :: R_EARTH=6378137.0_DP

    TYPE :: SIGMA_2D_TYPE
        REAL(DP), ALLOCATABLE :: sg_oc(:,:) 
        REAL(DP), ALLOCATABLE :: sg_sed(:,:) 
        REAL(DP), ALLOCATABLE :: oc_depth(:,:) 
        REAL(DP), ALLOCATABLE :: sed_thick(:,:) 
        REAL(DP) :: dtheta=-R_ONE, dphi=-R_ONE
    ENDTYPE


    CHARACTER (len=1024) :: arg, fin, file_out, oc_data
    LOGICAL :: rotate, ocean_only
    TYPE(PROJ_SUB):: PROJ
    REAL(DP), ALLOCATABLE :: siga(:,:,:)
    REAL(DP), ALLOCATABLE :: zz(:), sig_g(:)
    TYPE(FSON_VALUE), POINTER:: input_data
    TYPE (BACKGROUND_TYPE ) :: bkg
    TYPE(SPH_DOMAIN_SHAPE_TYPE) :: sph_anomaly
    TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_anomaly
    TYPE(MPI_STATE_TYPE):: mpi
    TYPE(PROJ_DATA_TYPE)  :: pr_data

    TYPE (SIGMA_2D_TYPE) :: sigma2d
    INTEGER :: N
    CALL INITTIMER
    CALL INITILIZE_LOGGER("Simple Earth ", .FALSE.)
    CALL INIT_WORK_WITH_HDF5()
    CALL GET_COMMAND_ARGUMENT(1, fin)
    CALL PARSE_JSON(fin, mpi, input_data)
    CALL GET_COMMAND_ARGUMENT(2, oc_data )
    CALL LOAD_SIGMA_2D_DATA(TRIM(oc_data), sigma2d)
    CALL GET_COMMAND_ARGUMENT(3, file_out)
    rotate=.FALSE.
    ocean_only=.FALSE.

    N=  COMMAND_ARGUMENT_COUNT()
    IF (N>3) THEN
        CALL GET_COMMAND_ARGUMENT(4, arg)
        rotate=TRIM(arg)=='--rotate'
    ENDIF
    IF (N>4) THEN
        CALL GET_COMMAND_ARGUMENT(5, arg)
        ocean_only=TRIM(arg)=='--ocean-only'
    ENDIF

    IF (rotate) THEN
        CALL ROTATE_SIGMA2D(sigma2d)
    ENDIF
    IF (ocean_only) THEN
        sigma2d%sed_thick=R_ZERO
    ENDIF


    IF (IS_SPHERICAL(input_data)) THEN
        bkg=LOAD_BACKGROUND_DATA_SPH(input_data)
        CALL LOAD_SPH_ANOMALY(input_data, mpi, sph_anomaly )
        CALL GET_SIG_BKG_SPH(sph_anomaly, bkg, zz, sig_g)
        ALLOCATE(siga(sph_anomaly%Nr, sph_anomaly%Ntheta, sph_anomaly%Nphi))
        CALL PRINTF_LOG( "Maximal depth of sediments in anomaly: ", &
            MAX_COND_DEPTH(sigma2d, &
            sph_anomaly%thetas([0, sph_anomaly%Ntheta]), &
            sph_anomaly%phis([0, sph_anomaly%Nphi])))
        CALL GET_CONDUCTIVITY_SPH(sph_anomaly, sigma2d, zz, sig_g, siga)
    ELSE
        CALL LOAD_CART_BKG_AND_ANOMALY(input_data, mpi, bkg,   cart_anomaly)
        CALL LOAD_PROJ_DATA(input_data, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)
        CALL GET_SIG_BKG_CART(cart_anomaly, bkg, sig_g)
        ALLOCATE(siga(cart_anomaly%Nz, cart_anomaly%Nx, cart_anomaly%Ny))
        CALL GET_CONDUCTIVITY_CART(cart_anomaly, PROJ, sigma2d, sig_g, siga)

    ENDIF
#ifdef old
    CALL GET_COMMAND_ARGUMENT(1, fin)
    CALL GET_CONDUCTIVITY (fin, rotate, siga, file_out)
#endif

    CALL STORE_CONDUCTIVITY(file_out, siga)
    CALL FINALIZE_WORK_WITH_HDF5()
    CALL LOGGER("DONE")
CONTAINS


    SUBROUTINE STORE_CONDUCTIVITY(fname, siga)
        CHARACTER (LEN = *), INTENT(IN) :: fname
        REAL(DP),  INTENT(IN) :: siga(:,:,:)
        CHARACTER (LEN = *), PARAMETER :: SIG_NAME =  "Conductivity"
        INTEGER(HID_T) :: file_id

        CALL CREATE_EMPTY_FILE(TRIM(fname))
        CALL OPEN_FILE_RW(TRIM(fname), file_id)
        CALL WRITE_ARRAY(siga, SIG_NAME, file_id) 
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE LOAD_SIGMA_2D_DATA(fname, sigma2d)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE (SIGMA_2D_TYPE), INTENT(INOUT) :: sigma2d


        CHARACTER (LEN = *), PARAMETER :: LAT_NAME="colatittude"
        CHARACTER (LEN = *), PARAMETER :: LON_NAME="longitude"
        CHARACTER (LEN = *), PARAMETER :: SIGMA_OC_NAME="ocean_conductivity"
        CHARACTER (LEN = *), PARAMETER :: SIGMA_SED_NAME="sediments_conductivity"   
        CHARACTER (LEN = *), PARAMETER :: SED_THICK_NAME="sediments_thickness"      
        CHARACTER (LEN = *), PARAMETER :: OC_DEPTH_NAME="topography"               

        INTEGER(HID_T) :: file_id
        INTEGER, ALLOCATABLE :: lat_dims(:), lon_dims(:)
        INTEGER :: lon_len, lat_len
        REAL(DP), ALLOCATABLE :: lat(:), lon(:)

        CALL OPEN_FILE_RD(TRIM(fname), file_id)
        CALL GET_DIMENSIONS(file_id, LON_NAME, lon_dims)
        CALL GET_DIMENSIONS(file_id, LAT_NAME, lat_dims)
        lon_len=lon_dims(1)
        lat_len=lat_dims(1)
        ALLOCATE(sigma2d%sg_oc(lat_len, lon_len))
        ALLOCATE(sigma2d%sg_sed(lat_len, lon_len))
        ALLOCATE(sigma2d%sed_thick(lat_len, lon_len))
        ALLOCATE(sigma2d%oc_depth(lat_len, lon_len))

        CALL READ_ARRAY(file_id, SIGMA_OC_NAME, sigma2d%sg_oc)
        CALL READ_ARRAY(file_id, SIGMA_SED_NAME, sigma2d%sg_sed)
        CALL READ_ARRAY(file_id, SED_THICK_NAME, sigma2d%sed_thick)
        CALL READ_ARRAY(file_id, OC_DEPTH_NAME, sigma2d%oc_depth)
        ALLOCATE(lat(lat_len))
        ALLOCATE(lon(lon_len))

        CALL READ_ARRAY(file_id, LAT_NAME, lat)
        CALL READ_ARRAY(file_id, LON_NAME, lon)

        sigma2d%dtheta=lat(2)-lat(1)
        sigma2d%dphi=lon(2)-lon(1)

        sigma2d%dphi=sigma2d%dphi/180.0_DP*PI
        sigma2d%dtheta=sigma2d%dtheta/180.0_DP*PI


        CALL FINALIZE_WORK_WITH_FILE(file_id)


    ENDSUBROUTINE

    SUBROUTINE ROTATE_SIGMA2D(sigma2d)
        TYPE (SIGMA_2D_TYPE), INTENT(INOUT) :: sigma2d
        INTEGER :: Nphi2
        Nphi2=SIZE(sigma2d%sg_oc,2)/2
        sigma2d%sg_oc=CSHIFT(sigma2d%sg_oc,Nphi2,2 )
        sigma2d%sg_sed=CSHIFT(sigma2d%sg_sed,Nphi2,2 )
        sigma2d%sed_thick=CSHIFT(sigma2d%sed_thick,Nphi2,2 )
        sigma2d%oc_depth=CSHIFT(sigma2d%oc_depth,Nphi2,2 )
    ENDSUBROUTINE


    SUBROUTINE GET_CONDUCTIVITY_SPH(Anomaly, sigma2d, zz, sg_g, siga)
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: zz(0:), sg_g(:)
        REAL(DP), INTENT(INOUT) :: siga(:,:,:)
        INTEGER :: Ir, Itheta, Iphi
        DO Iphi=1, Anomaly%Nphi
            DO Itheta=1, Anomaly%Ntheta
                DO Ir=1, Anomaly%Nr
                    siga(Ir, Itheta, Iphi) = &
                        GET_CONDUCTIVITY_FOR_SPHERICAL_CELL(sigma2d, &
                        sg_g(Ir), zz(Ir-1:Ir), &
                        Anomaly%thetas(Itheta-1:Itheta),&
                        Anomaly%phis(Iphi-1:Iphi))
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_CONDUCTIVITY_CART(Anomaly, PROJ, sigma2d,  sg_g, siga)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) ::  sg_g(:)
        REAL(DP), INTENT(INOUT) :: siga(:,:,:)
        INTEGER :: Iz, Ix, Iy
        DO Iy=1, Anomaly%Ny
            DO Ix=1, Anomaly%Nx
                DO Iz=1, Anomaly%Nz
                    siga(Iz, Ix, Iy) = &
                        GET_CONDUCTIVITY_FOR_CARTESIAN_CELL(sigma2d, PROJ, &
                        sg_g(Iz), Anomaly%z(Iz-1:Iz), &
                        Anomaly%dx, Anomaly%dy, &
                        Anomaly%X_origin, Anomaly%Y_origin, &
                        Ix, Iy)
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    FUNCTION GET_CONDUCTIVITY_FOR_CARTESIAN_CELL(sigma2d, PROJ, sg_g, zz, &
            dx, dy, X0, Y0, Ix, Iy) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        REAL(DP), INTENT(IN) :: zz(2), sg_g
        REAL(DP), INTENT(IN) :: dx, dy, X0, Y0
        INTEGER, INTENT(IN) :: Ix, Iy
        REAL(DP) :: RES
        INTEGER, PARAMETER :: Ngauss=8
        REAL(DP) :: xg(Ngauss), Wx(Ngauss)
        REAL(DP) ::  yg(Ngauss), Wy(Ngauss)
        INTEGER :: Iyg, Ixg
        CALL GET_GAUSS_WEIGHTS_NODES(dx*(Ix-1)-X0, dx*Ix-X0, xg, Wx)
        CALL GET_GAUSS_WEIGHTS_NODES(dy*(Iy-1)-Y0, dy*Iy-Y0, yg, Wy)
        Wx=Wx/dx
        Wy=Wy/dy
        RES=R_ZERO
        DO Iyg=1, Ngauss
            DO Ixg=1, Ngauss
                RES=RES+Wx(Ixg)*Wy(Iyg)*&
                    GET_VERTICAL_AV_COND_CART(sigma2d, PROJ, sg_g, zz,&
                    xg(Ixg), yg(Iyg))
            ENDDO
        ENDDO
    ENDFUNCTION


    FUNCTION GET_CONDUCTIVITY_FOR_SPHERICAL_CELL(sigma2d, sg_g, zz, &
            theta_bnd, phi_bnd) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: zz(2), sg_g
        REAL(DP), INTENT(IN) :: theta_bnd(2), phi_bnd(2)
        REAL(DP) :: RES
        INTEGER, PARAMETER :: Ngauss=8
        REAL(DP) :: phi_g(Ngauss), Wphi(Ngauss)
        REAL(DP) :: theta_g(Ngauss), Wtheta(Ngauss)
        INTEGER :: Iphi, Itheta
        CALL GET_GAUSS_WEIGHTS_NODES(theta_bnd, theta_g, Wtheta)
        CALL GET_GAUSS_WEIGHTS_NODES(phi_bnd, phi_g, Wphi)
        Wtheta=Wtheta/(theta_bnd(2)-theta_bnd(1))
        Wphi=Wphi/(phi_bnd(2)-phi_bnd(1))
        RES=R_ZERO
        DO Itheta=1, Ngauss
            DO Iphi=1, Ngauss
                RES=RES+Wtheta(Itheta)*Wphi(Iphi)*&
                    GET_VERTICAL_AV_COND_SPH(sigma2d, sg_g, zz,&
                    theta_g(Itheta), phi_g(Iphi))
            ENDDO
        ENDDO
       
    ENDFUNCTION

    FUNCTION GET_VERTICAL_AV_COND_CART(sigma2d, PROJ, sg_g, zz, x,y) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        REAL(DP), INTENT(IN) :: zz(2), sg_g
        REAL(DP), INTENT(IN) :: x, y
        REAL(DP) :: RES
        REAL(DP) :: theta, phi
        CALL PROJ%CART_TO_SPH(x, y, theta, phi, PROJ%add_data)
        RES=GET_VERTICAL_AV_COND_SPH(sigma2d, sg_g, zz, theta, phi)
    ENDFUNCTION

    FUNCTION GET_VERTICAL_AV_COND_SPH(sigma2d, sg_g, zz, theta, phi) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: zz(2), sg_g
        REAL(DP), INTENT(IN) :: theta, phi
        REAL(DP) :: RES
        INTEGER  :: Itheta, Iphi
        Itheta=FLOOR(theta/sigma2d%dtheta)+1
        Iphi=FLOOR(phi/sigma2d%dphi)+1
        RES=VERTICAL_AVERAGED_CONDUCTIVITY(sigma2d, &
            sg_g, zz, Itheta, Iphi)
    ENDFUNCTION

    FUNCTION VERTICAL_AVERAGED_CONDUCTIVITY(sigma2d,sg_g, zz, Itheta, Iphi) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: zz(2), sg_g
        INTEGER, INTENT(IN) :: Itheta, Iphi
        REAL(DP) :: RES
        INTEGER, PARAMETER :: Ngauss=8
        REAL(DP) :: zg(Ngauss), Wz(Ngauss)
        INTEGER :: I
        CALL GET_GAUSS_WEIGHTS_NODES(zz, zg, Wz)
        Wz=Wz/(zz(2)-zz(1))
        RES=R_ZERO
        DO I=1, Ngauss
            RES=RES+Wz(I)*GET_CONDUCTIVITY_AT_DEPTH(sigma2d, zg(I), sg_g, Itheta, Iphi)
        ENDDO
    ENDFUNCTION


    FUNCTION MAX_COND_DEPTH(sigma2d, theta_bnd, phi_bnd) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP) :: theta_bnd(2), phi_bnd(2)
        REAL(DP) :: RES
        INTEGER :: Jphi(2), Jtheta(2), Iphi, Itheta
        REAL(DP) :: sed_depth

        RES=R_ZERO
        Jtheta=FLOOR(theta_bnd/sigma2d%dtheta)+1
        Jphi=FLOOR(phi_bnd/sigma2d%dphi)+1
        DO Iphi=Jphi(1), Jphi(2)
            DO Itheta=Jtheta(1), Jtheta(2)
                sed_depth=sigma2d%oc_depth(Itheta, Iphi)+ &
                    sigma2d%sed_thick(Itheta, Iphi)
                RES=MAX(RES,sed_depth)
            ENDDO
        ENDDO
    ENDFUNCTION

    FUNCTION GET_CONDUCTIVITY_AT_DEPTH(sigma2d, z, sg_g, Itheta, Iphi) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: z, sg_g
        INTEGER, INTENT(IN) :: Itheta, Iphi
        REAL(DP) :: RES
        REAL(DP) :: sed_depth
        RES=sg_g
        IF (z<=R_ZERO) RETURN
        IF (sigma2d%sg_oc(Itheta, Iphi)<R_ZERO) RETURN
        IF (z<=sigma2d%oc_depth(Itheta, Iphi)) THEN
            RES=sigma2d%sg_oc(Itheta, Iphi)
            RETURN
        ENDIF
        sed_depth=sigma2d%oc_depth(Itheta, Iphi)+ &
            sigma2d%sed_thick(Itheta, Iphi)

        IF (sigma2d%sg_sed(Itheta, Iphi) >R_ZERO) THEN
            IF (z<sed_depth) RES=sigma2d%sg_sed(Itheta, Iphi)
        ENDIF 

    ENDFUNCTION

    ELEMENTAL FUNCTION RADIAL_INTEGRAL_MOD(d1, d2) RESULT(RES)
        REAL(DP), INTENT(IN) :: d1, d2
        REAL(DP) :: RES
        RES=0.0_DP
        IF (d1>d2) RETURN
        RES=((d2-d1)*(d2**2+d1*d2-3*R_EARTH*d2+d1**2-3.0_DP*R_EARTH*d1+3.0_DP*R_EARTH**2))/3.0_DP
    ENDFUNCTION


    SUBROUTINE CSHIFT_HALF3D(A)
        REAL(DP), INTENT(INOUT) :: A(:,:,:)
        REAL(DP) ::  TMP(SIZE(A, 3))
        INTEGER :: I1, I2

        DO I2=1, SIZE(A,2)
            DO I1=1, SIZE(A,1)
                TMP=A(I1, I2, :)
                TMP=CSHIFT(TMP,SIZE(TMP)/2)
                A(I1,I2, :)=TMP 
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_SIG_BKG_SPH(Anomaly, bkg, zz, sigb)
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN):: Anomaly
        TYPE (BACKGROUND_TYPE ), INTENT(IN) :: bkg
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: zz(:)
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: sigb(:)
        INTEGER :: Ir, Ibkg
        REAL(DP) :: r0
        IF (ALLOCATED(sigb)) DEALLOCATE(sigb)
        ALLOCATE(sigb(1:Anomaly%Nr))
        IF (ALLOCATED(zz)) DEALLOCATE(zz)
        ALLOCATE(zz(0:Anomaly%Nr))
        DO Ir=0, Anomaly%Nr
            zz(Ir)=Anomaly%Domain_Radius-Anomaly%r(Anomaly%Nr-Ir)
        ENDDO

        Ibkg=bkg%Nl

        DO Ir=1, Anomaly%Nr
            r0=Anomaly%Domain_Radius-SUM(zz(Ir-1:Ir))/R_TWO
            DO WHILE (r0<bkg%r(Ibkg))
                Ibkg=Ibkg-1
            ENDDO
            sigb(Ir)=bkg%sigma(Ibkg)
        ENDDO
        
    ENDSUBROUTINE



    SUBROUTINE GET_SIG_BKG_CART(Anomaly, bkg, sigb)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE (BACKGROUND_TYPE ), INTENT(IN) :: bkg
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: sigb(:)
        INTEGER :: Iz, Ibkg
        REAL(DP) :: z0

        Ibkg=1
       
        IF (ALLOCATED(sigb)) DEALLOCATE(sigb)
        ALLOCATE(sigb(1:Anomaly%Nz))
        DO Iz=1, Anomaly%Nz
            z0=SUM(Anomaly%z(Iz-1:Iz))/R_TWO
            IF (z0<bkg%r(Ibkg)) THEN

                sigb(Iz)=bkg%sigma(Ibkg-1)
            ELSEIF(z0>bkg%r(bkg%Nl-1)) THEN
                sigb(Iz)=bkg%sigma(bkg%Nl-1)
            ELSE
                DO WHILE (z0>bkg%r(Ibkg))
                    Ibkg=Ibkg+1
                ENDDO
                sigb(Iz)=bkg%sigma(Ibkg-1)
            ENDIF
        ENDDO
        
    ENDSUBROUTINE

ENDPROGRAM 

