PROGRAM SIMPLE_EARTH
    USE ISO_C_BINDING
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE LOGGER_MODULE
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE CTL_TYPES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE PROJECTIONS_MODULE
    USE FIELDS_PROJECTIONS_MODULE
    USE MPI_UTILITIES_MODULE
    USE GAUSS_INTEGRATION_MODULE

#ifdef USE_OPENMP
    USE OMP_LIB
#endif

    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER ::  model_data="--model"
    CHARACTER(len=*), PARAMETER ::  cond_data="--conductivity"
    CHARACTER(len=*), PARAMETER ::  bat_data="--bathymetry"
    CHARACTER(len=*), PARAMETER ::  sed_data="--sed_thickness"

    CHARACTER(len=*), PARAMETER ::  out_nm="--output"
    CHARACTER(len=*), PARAMETER ::  rot="--rotate"
    CHARACTER(len=*), PARAMETER ::  oc_only="--ocean-only"
    CHARACTER(len=*), PARAMETER ::  land3d="--3D-landmass"
    CHARACTER(len=*), PARAMETER ::  land_un="--uniform-landmass"

    CHARACTER(len=*), PARAMETER ::  log_av="--log-av"

    REAL(DP), PARAMETER :: R_EARTH=6371200_DP

    INTEGER, PARAMETER :: Ngauss=8
    INTEGER, PARAMETER :: Ngauss_vert=32

    TYPE Landmass_3D
        TYPE(SPH_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: domain_sph
        TYPE(CART_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: domain_cart
        REAL(DP), ALLOCATABLE :: XC(:), YC(:) !For non-uniform regular Cartesian grid
        REAL(DP), ALLOCATABLE :: siga(:,:,:)
    ENDTYPE

    TYPE :: SIGMA_2D_TYPE
        REAL(DP), ALLOCATABLE :: sg_oc_globe(:,:) 
        REAL(DP), ALLOCATABLE :: sg_sed_globe(:,:) 
        REAL(DP), ALLOCATABLE :: oc_depth(:,:) 
        REAL(DP), ALLOCATABLE :: sed_thick(:,:) 
        REAL(DP) :: depth_theta0, depth_dtheta
        REAL(DP) :: depth_phi0, depth_dphi
        REAL(DP) :: sed_theta0, sed_dtheta
        REAL(DP) :: sed_phi0, sed_dphi
        TYPE(Landmass_3D), ALLOCATABLE :: landmass
        REAL(DP)  :: sig_uniform=-R_ONE
    ENDTYPE

    TYPE INPUT_DATA
        CHARACTER(len=:), ALLOCATABLE :: mod_file
        CHARACTER(len=:), ALLOCATABLE :: cond_file
        CHARACTER(len=:), ALLOCATABLE :: topo_file
        CHARACTER(len=:), ALLOCATABLE :: thick_file
        CHARACTER(len=:), ALLOCATABLE :: land_data
        CHARACTER(len=:), ALLOCATABLE :: fout
        LOGICAL :: rotate=.FALSE.
        LOGICAL :: ocean_only=.FALSE.
        LOGICAL :: log_av=.FALSE.
        REAL(DP) :: un_sig=-R_ONE
    ENDTYPE


    INTEGER, PARAMETER :: I_TOPO=1
    INTEGER, PARAMETER :: I_SED_THICK=2
    INTEGER, PARAMETER :: I_OC_SG=3
    INTEGER, PARAMETER :: I_SED_SG=4



    TYPE(PROJ_SUB):: PROJ
    REAL(DP), ALLOCATABLE :: siga(:,:,:)
    REAL(DP), ALLOCATABLE :: zz(:), sig_g(:)
    TYPE(FSON_VALUE), POINTER:: model_json, land_json
    TYPE(INPUT_DATA) :: input
    TYPE (BACKGROUND_TYPE ) :: bkg
    TYPE(SPH_DOMAIN_SHAPE_TYPE) :: sph_anomaly
    TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_anomaly
    TYPE(MPI_STATE_TYPE):: mpi
    TYPE(PROJ_DATA_TYPE)  :: pr_data

    TYPE (SIGMA_2D_TYPE) :: sigma2d
    REAL(DP) :: max_depth

    REAL(DP), ALLOCATABLE :: xc(:), yc(:)
    INTEGER :: Nx_out, Ny_out
    CALL INITTIMER
    CALL INITILIZE_LOGGER("Simple Earth ", .FALSE.)
    CALL INIT_WORK_WITH_HDF5()
    CALL PARSE_INPUT(input)

    CALL PARSE_JSON(input%mod_file, mpi, model_json)
    IF (ALLOCATED(input%cond_file)) THEN
        CALL LOAD_SIGMA_2D_DATA(input%cond_file, sigma2d)
    ENDIF

    IF (ALLOCATED(input%topo_file)) THEN
        CALL UPDATE_BATHYMETRY(input%topo_file, sigma2d)
        CALL LOGGER("Bathymetry is based on "//input%topo_file)
    ENDIF 

    IF (ALLOCATED(input%thick_file)) THEN
        CALL UPDATE_SED_THICKNESS(input%thick_file, sigma2d)
        CALL LOGGER("Sediments thickness is based on "//input%thick_file)
    ENDIF 

    IF (input%rotate) THEN
        CALL ROTATE_SIGMA2D(sigma2d)
    ENDIF

    IF (input%ocean_only) THEN
        sigma2d%sed_thick=R_ZERO
        CALL LOGGER("Ocean only")
    ELSE
        CALL LOGGER("Ocean & Sediments")
    ENDIF

    IF (ALLOCATED(input%land_data)) THEN
        CALL LOGGER("Use 3D conductivity for landmass from  "//input%land_data)
        ALLOCATE(sigma2d%landmass)
        CALL PARSE_JSON(input%land_data, mpi, land_json)
        IF (IS_SPHERICAL(land_json)) THEN
            ALLOCATE(sigma2d%landmass%domain_sph)
            CALL EXTRACT_ANOMALY(land_json, mpi, &
                sigma2d%landmass%domain_sph , &
                sigma2d%landmass%siga )
            sigma2d%landmass%domain_sph%r=sigma2d%landmass%domain_sph%Domain_Radius &
                - sigma2d%landmass%domain_sph%r
            sigma2d%landmass%domain_sph%r=-sigma2d%landmass%domain_sph%r
        ELSE
            ALLOCATE(sigma2d%landmass%domain_cart)
            CALL EXTRACT_ANOMALY(land_json, mpi, &
                sigma2d%landmass%domain_cart , &
                sigma2d%landmass%siga )
            CALL LOAD_REGULAR_GRID_CART(land_json, "Anomaly",  &
                sigma2d%landmass%xc, sigma2d%landmass%yc)
        ENDIF
    ELSE
        sigma2d%sig_uniform=input%un_sig
    ENDIF 


    max_depth=R_ZERO
#ifdef USE_OPENMP
    CALL PRINTF_LOG("NUMBER OF OPENMP THREADS: ", OMP_GET_MAX_THREADS())
#endif
    IF (IS_SPHERICAL(model_json)) THEN
        CALL LOAD_BACKGROUND_DATA_SPH(model_json, bkg)
        CALL EXTRACT_ANOMALY(model_json, mpi, sph_anomaly )
        CALL GET_SIG_BKG_SPH(sph_anomaly, bkg, zz, sig_g)
        ALLOCATE(siga(sph_anomaly%Nr, sph_anomaly%Ntheta, sph_anomaly%Nphi))
        CALL GET_CONDUCTIVITY_SPH(sph_anomaly, sigma2d, zz,  sig_g, &
           input%log_av, siga, max_depth)
    ELSE
        CALL LOAD_CART_BKG_AND_ANOMALY(model_json, mpi, bkg,   cart_anomaly)
        CALL LOAD_PROJ_DATA(model_json, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)
        CALL GET_SIG_BKG_CART(cart_anomaly, bkg, sig_g)
        CALL LOAD_REGULAR_GRID_CART(model_json, "Anomaly",  xc, yc)
        IF ( ALLOCATED(xc)) THEN
            Nx_out=SIZE(xc)-1
            Ny_out=SIZE(yc)-1
        ELSE
            Nx_out=cart_anomaly%Nx
            Ny_out=cart_anomaly%Ny
        ENDIF

        ALLOCATE(siga(cart_anomaly%Nz, Nx_out, Ny_out))
        CALL FILL_BY_SIG_BKG_CART(cart_anomaly, bkg, siga)

        IF (ALLOCATED(sigma2d%landmass)) THEN
            IF (ALLOCATED(sigma2d%landmass%domain_cart)) THEN
                IF (ALLOCATED(sigma2d%landmass%xc)) THEN
                    IF (ALLOCATED(xc)) THEN
                        CALL PROJECT_CONDUCTIVITY_CART_TO_CART(sigma2d%landmass%xc, sigma2d%landmass%yc, &
                            sigma2d%landmass%domain_cart%z, sigma2d%landmass%siga, xc, yc, cart_anomaly%z, siga )
                    ELSE
                        CALL PROJECT_CONDUCTIVITY_CART_TO_CART(sigma2d%landmass%xc, sigma2d%landmass%yc, &
                            sigma2d%landmass%domain_cart%z, sigma2d%landmass%siga, cart_anomaly, siga )
                    ENDIF
                ELSE
                    IF (ALLOCATED(xc)) THEN
                        CALL PROJECT_CONDUCTIVITY_CART_TO_CART(sigma2d%landmass%domain_cart, &
                             sigma2d%landmass%siga, xc, yc, cart_anomaly%z, siga )
                    ELSE
                        CALL PROJECT_CONDUCTIVITY_CART_TO_CART(sigma2d%landmass%domain_cart, &
                             sigma2d%landmass%siga, cart_anomaly, siga )
                    ENDIF
                ENDIF
            ENDIF
        ENDIF
        IF (ALLOCATED(xc)) THEN
            CALL GET_CONDUCTIVITY_CART_NUN(xc, yc, cart_anomaly%z, PROJ, sigma2d, input%log_av, siga, max_depth)
        ELSE
            CALL GET_CONDUCTIVITY_CART(cart_anomaly, PROJ, sigma2d, input%log_av, siga, max_depth)
        ENDIF

    ENDIF
    IF (input%ocean_only) THEN
        CALL PRINTF_LOG( "Maximal  depth of ocean in anomaly: ", max_depth)
    ELSE
        CALL PRINTF_LOG( "Maximal depth of sediments in anomaly: ", max_depth)
    ENDIF
    CALL STORE_CONDUCTIVITY(input%fout, siga)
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
        ALLOCATE(sigma2d%sg_oc_globe(lat_len, lon_len))
        ALLOCATE(sigma2d%sg_sed_globe(lat_len, lon_len))
        ALLOCATE(sigma2d%sed_thick(lat_len, lon_len))
        ALLOCATE(sigma2d%oc_depth(lat_len, lon_len))

        CALL READ_ARRAY(file_id, SIGMA_OC_NAME, sigma2d%sg_oc_globe)
        CALL READ_ARRAY(file_id, SIGMA_SED_NAME, sigma2d%sg_sed_globe)
        CALL READ_ARRAY(file_id, SED_THICK_NAME, sigma2d%sed_thick)
        CALL READ_ARRAY(file_id, OC_DEPTH_NAME, sigma2d%oc_depth)

        sigma2d%depth_theta0=R_ZERO
        sigma2d%depth_dtheta=PI/lat_len

        sigma2d%depth_phi0=R_ZERO
        sigma2d%depth_dphi=R_TWO*PI/lon_len

        sigma2d%sed_theta0=R_ZERO
        sigma2d%sed_dtheta=PI/lat_len

        sigma2d%sed_phi0=R_ZERO
        sigma2d%sed_dphi=R_TWO*PI/lon_len

        CALL FINALIZE_WORK_WITH_FILE(file_id)


    ENDSUBROUTINE

    SUBROUTINE UPDATE_BATHYMETRY(fname, sigma2d)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE (SIGMA_2D_TYPE), INTENT(INOUT) :: sigma2d
        CHARACTER (LEN = *), PARAMETER :: OC_DEPTH_NAME="topography"               
        CHARACTER (LEN = *), PARAMETER :: OC_THETA_NAME="Theta"               
        CHARACTER (LEN = *), PARAMETER :: OC_PHI_NAME="Phi"               

        INTEGER(HID_T) :: file_id
        INTEGER, ALLOCATABLE :: dims(:)
        REAL(DP), ALLOCATABLE :: tmp(:)

        CALL OPEN_FILE_RD(TRIM(fname), file_id)
        CALL GET_DIMENSIONS(file_id, OC_DEPTH_NAME, dims)
        IF (ALLOCATED(sigma2d%oc_depth)) DEALLOCATE(sigma2d%oc_depth)
        ALLOCATE(sigma2d%oc_depth(dims(1), dims(2)))
        CALL READ_ARRAY(file_id, OC_DEPTH_NAME, sigma2d%oc_depth)
        IF (OBJECT_EXISTS(file_id, OC_THETA_NAME)) THEN
            ALLOCATE(tmp(dims(1)))
            CALL READ_ARRAY(file_id, OC_THETA_NAME, tmp)
            sigma2d%depth_dtheta=tmp(2)-tmp(1)
            sigma2d%depth_theta0=tmp(1)-sigma2d%depth_dtheta/R_TWO
            sigma2d%depth_dtheta=sigma2d%depth_dtheta/180.0_DP*PI
            sigma2d%depth_theta0=sigma2d%depth_theta0/180.0_DP*PI
        ELSE
            sigma2d%depth_dtheta=PI/dims(1)
            sigma2d%depth_theta0=R_ZERO
        ENDIF

        IF (OBJECT_EXISTS(file_id, OC_PHI_NAME)) THEN
            IF (ALLOCATED(tmp)) DEALLOCATE(tmp)
            ALLOCATE(tmp(dims(2)))
            CALL READ_ARRAY(file_id, OC_PHI_NAME, tmp)
            sigma2d%depth_dphi=tmp(2)-tmp(1)
            sigma2d%depth_phi0=tmp(1)-sigma2d%depth_dphi/R_TWO
            sigma2d%depth_dphi=sigma2d%depth_dphi/180.0_DP*PI
            sigma2d%depth_phi0=sigma2d%depth_phi0/180.0_DP*PI
        ELSE
            sigma2d%depth_dphi=R_TWO*PI/dims(2)
            sigma2d%depth_phi0=R_ZERO
        ENDIF

        CALL FINALIZE_WORK_WITH_FILE(file_id)

    ENDSUBROUTINE

    SUBROUTINE UPDATE_SED_THICKNESS(fname, sigma2d)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE (SIGMA_2D_TYPE), INTENT(INOUT) :: sigma2d
        CHARACTER (LEN = *), PARAMETER :: SED_THICK_NAME="sediments_thickness"      
        CHARACTER (LEN = *), PARAMETER :: OC_THETA_NAME="Theta"               
        CHARACTER (LEN = *), PARAMETER :: OC_PHI_NAME="Phi"               

        INTEGER(HID_T) :: file_id
        INTEGER, ALLOCATABLE :: dims(:)
        REAL(DP), ALLOCATABLE :: tmp(:)

        CALL OPEN_FILE_RD(TRIM(fname), file_id)
        CALL GET_DIMENSIONS(file_id, SED_THICK_NAME, dims)
        IF (ALLOCATED(sigma2d%sed_thick)) DEALLOCATE(sigma2d%sed_thick)
        ALLOCATE(sigma2d%sed_thick(dims(1), dims(2)))
        CALL READ_ARRAY(file_id, SED_THICK_NAME, sigma2d%sed_thick)

        IF (OBJECT_EXISTS(file_id, OC_THETA_NAME)) THEN
            ALLOCATE(tmp(dims(1)))
            CALL READ_ARRAY(file_id, OC_THETA_NAME, tmp)
            sigma2d%sed_dtheta=tmp(2)-tmp(1)
            sigma2d%sed_theta0=tmp(1)-sigma2d%sed_dtheta/R_TWO
            sigma2d%sed_dtheta=sigma2d%sed_dtheta/180.0_DP*PI
            sigma2d%sed_theta0=sigma2d%sed_theta0/180.0_DP*PI
        ELSE
            sigma2d%sed_dtheta=PI/dims(1)
            sigma2d%sed_theta0=R_ZERO
        ENDIF

        IF (OBJECT_EXISTS(file_id, OC_PHI_NAME)) THEN
            IF (ALLOCATED(tmp)) DEALLOCATE(tmp)
            ALLOCATE(tmp(dims(2)))
            CALL READ_ARRAY(file_id, OC_PHI_NAME, tmp)
            sigma2d%sed_dphi=tmp(2)-tmp(1)
            sigma2d%sed_phi0=tmp(1)-sigma2d%sed_dphi/R_TWO
            sigma2d%sed_dphi=sigma2d%sed_dphi/180.0_DP*PI
            sigma2d%sed_phi0=sigma2d%sed_phi0/180.0_DP*PI
        ELSE
            sigma2d%sed_dphi=R_TWO*PI/dims(2)
            sigma2d%sed_phi0=R_ZERO
        ENDIF

        CALL FINALIZE_WORK_WITH_FILE(file_id)

    ENDSUBROUTINE

    SUBROUTINE ROTATE_SIGMA2D(sigma2d)
        TYPE (SIGMA_2D_TYPE), INTENT(INOUT) :: sigma2d
        REAL(DP) :: lphi
        CALL ROTATE_HALF(sigma2d%sg_oc_globe)
        CALL ROTATE_HALF(sigma2d%sg_sed_globe)
        lphi=sigma2d%depth_dphi*SIZE(sigma2d%oc_depth,2)
        IF (ABS(lphi/PI/R_TWO-R_ONE)<1e-10_DP) THEN
            CALL LOGGER('sigma2d%oc_depth is rotated')
            CALL ROTATE_HALF(sigma2d%oc_depth)
        ENDIF
        lphi=sigma2d%sed_dphi*SIZE(sigma2d%sed_thick,2)
        IF (ABS(lphi/PI/R_TWO-R_ONE)<1e-10_DP) THEN
          CALL LOGGER('sigma2d%sed_thick is rotated')
          CALL ROTATE_HALF(sigma2d%sed_thick)
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE ROTATE_HALF(A)
        REAL(DP), INTENT(INOUT) :: A(:,:)
        A=CSHIFT(A, SIZE(A,2)/2, 2)
    ENDSUBROUTINE


    SUBROUTINE GET_CONDUCTIVITY_SPH(Anomaly, sigma2d, zz, sg_g, log_av, siga, max_depth)
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: zz(0:), sg_g(:)
        LOGICAL, INTENT(IN) :: log_av
        REAL(DP), INTENT(INOUT) :: siga(:,:,:)
        REAL(DP), INTENT(INOUT) :: max_depth
        INTEGER :: Ir, Itheta, Iphi
!        !$OMP PARALLEL PRIVATE(Ir, Itheta, Iphi), DEFAULT(SHARED) 
 !       !$OMP DO REDUCTION(MAX:max_depth) 
        DO Iphi=1, Anomaly%Nphi
            DO Itheta=1, Anomaly%Ntheta
                DO Ir=1, Anomaly%Nr
                    siga(Ir, Itheta, Iphi) = &
                        GET_CONDUCTIVITY_FOR_SPHERICAL_CELL(sigma2d, &
                        sg_g(Ir), zz(Ir-1:Ir),  &
                        Anomaly%thetas(Itheta-1:Itheta),&
                        Anomaly%phis(Iphi-1:Iphi), log_av,max_depth)
                ENDDO
            ENDDO
        ENDDO
  !      !$OMP ENDDO
   !     !$OMP ENDPARALLEL
    ENDSUBROUTINE

    SUBROUTINE GET_CONDUCTIVITY_CART(Anomaly, PROJ, sigma2d, log_av,  siga, max_depth)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        LOGICAL, INTENT(IN) :: log_av
        REAL(DP), INTENT(INOUT) :: siga(:,:,:)
        REAL(DP), INTENT(INOUT) :: max_depth
        INTEGER :: Iz, Ix, Iy
        REAL(DP) :: sg0
        !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(&
        !$OMP & Ix, Iy, Iz, sg0)
        !$OMP DO SCHEDULE(DYNAMIC) COLLAPSE(3) REDUCTION(MAX:max_depth) 
        DO Iy=1, Anomaly%Ny
            DO Ix=1, Anomaly%Nx
                DO Iz=1, Anomaly%Nz
                    sg0=siga(Iz, Ix, Iy)
                    siga(Iz, Ix, Iy) = &
                        GET_CONDUCTIVITY_FOR_CARTESIAN_CELL(sigma2d, PROJ, &
                        sg0, Anomaly%z(Iz-1:Iz), &
                        Anomaly%dx, Anomaly%dy, &
                        Anomaly%X_origin, Anomaly%Y_origin, &
                        Ix, Iy, log_av, max_depth)
                ENDDO
            ENDDO
        ENDDO
        !$OMP ENDDO
        !$OMP ENDPARALLEL
    ENDSUBROUTINE

    SUBROUTINE GET_CONDUCTIVITY_CART_NUN(xc, yc, zc, PROJ, sigma2d, log_av, siga, max_depth)
        REAL(DP), INTENT(IN) :: xc(0:), yc(0:), zc(0:)
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        LOGICAL, INTENT(IN) :: log_av
        REAL(DP), INTENT(INOUT) :: siga(:,:,:)
        REAL(DP), INTENT(INOUT) :: max_depth
        INTEGER :: Iz, Ix, Iy
        REAL(DP) :: sg0
        !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(&
        !$OMP & Ix, Iy, Iz, sg0)
        !$OMP DO SCHEDULE(DYNAMIC) COLLAPSE(3) REDUCTION(MAX:max_depth)
        DO Iy=1, SIZE(yc)-1
            DO Ix=1, SIZE(xc)-1
                DO Iz=1, SIZE(zc)-1
                    sg0=siga(Iz, Ix, Iy)
                    siga(Iz, Ix, Iy) = &
                        GET_CONDUCTIVITY_FOR_CARTESIAN_CELL_NUN(sigma2d, PROJ, &
                        sg0, zc(Iz-1:Iz), &
                        xc, yc, &
                        Ix, Iy, log_av, max_depth)
                ENDDO
            ENDDO
        ENDDO
        !$OMP ENDDO
        !$OMP ENDPARALLEL
    ENDSUBROUTINE

    FUNCTION GET_CONDUCTIVITY_FOR_CARTESIAN_CELL(sigma2d, PROJ, sg_g, zz, &
            dx, dy, X0, Y0, Ix, Iy, log_av, max_depth) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        REAL(DP), INTENT(IN) :: zz(2), sg_g
        REAL(DP), INTENT(IN) :: dx, dy, X0, Y0
        INTEGER, INTENT(IN) :: Ix, Iy
        LOGICAL, INTENT(IN) :: log_av
        REAL(DP), INTENT(INOUT) :: max_depth
        REAL(DP) :: RES
        REAL(DP) :: xg(Ngauss), Wx(Ngauss)
        REAL(DP) ::  yg(Ngauss), Wy(Ngauss)
        REAL(DP) :: v_av
        INTEGER :: Iyg, Ixg
        CALL GET_GAUSS_WEIGHTS_NODES(dx*(Ix-1)-X0, dx*Ix-X0, xg, Wx)
        CALL GET_GAUSS_WEIGHTS_NODES(dy*(Iy-1)-Y0, dy*Iy-Y0, yg, Wy)
        Wx=Wx/dx
        Wy=Wy/dy
        RES=R_ZERO
        IF (log_av) THEN
            DO Iyg=1, Ngauss
                DO Ixg=1, Ngauss
                    v_av=GET_VERTICAL_AV_COND_CART(sigma2d, PROJ, sg_g, zz,&
                        xg(Ixg), yg(Iyg), max_depth)
                    v_av=LOG(v_av)
                    RES=RES+Wx(Ixg)*Wy(Iyg)*v_av
                ENDDO
            ENDDO
            RES=EXP(RES)
        ELSE
            DO Iyg=1, Ngauss
                DO Ixg=1, Ngauss
                    v_av=GET_VERTICAL_AV_COND_CART(sigma2d, PROJ, sg_g, zz,&
                        xg(Ixg), yg(Iyg), max_depth)
                    RES=RES+Wx(Ixg)*Wy(Iyg)*v_av
                ENDDO
            ENDDO
        ENDIF
    ENDFUNCTION

    FUNCTION GET_CONDUCTIVITY_FOR_CARTESIAN_CELL_NUN(sigma2d, PROJ, sg_g, zz, &
            xc, yc,  Ix, Iy, log_av, max_depth) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        REAL(DP), INTENT(IN) :: zz(2), sg_g
        REAL(DP), INTENT(IN) :: xc(0:), yc(0:)
        INTEGER, INTENT(IN) :: Ix, Iy
        LOGICAL, INTENT(IN) :: log_av
        REAL(DP), INTENT(INOUT) :: max_depth
        REAL(DP) :: RES
        REAL(DP) :: xg(Ngauss), Wx(Ngauss)
        REAL(DP) ::  yg(Ngauss), Wy(Ngauss)
        REAL(DP) :: v_av
        INTEGER :: Iyg, Ixg
        CALL GET_GAUSS_WEIGHTS_NODES(xc(Ix-1), xc(Ix), xg, Wx)
        CALL GET_GAUSS_WEIGHTS_NODES(yc(Iy-1), yc(Iy), yg, Wy)

        Wx=Wx/(xc(Ix)-xc(Ix-1))
        Wy=Wy/(yc(Iy)-yc(Iy-1))

        RES=R_ZERO
        IF (log_av) THEN
            DO Iyg=1, Ngauss
                DO Ixg=1, Ngauss
                    v_av= GET_VERTICAL_AV_COND_CART(sigma2d, PROJ, sg_g, zz,&
                        xg(Ixg), yg(Iyg), max_depth)
                    v_av=LOG(v_av)
                    RES=RES+Wx(Ixg)*Wy(Iyg)*v_av
                ENDDO
            ENDDO
            RES=EXP(RES)
        ELSE
            DO Iyg=1, Ngauss
                DO Ixg=1, Ngauss
                    v_av= GET_VERTICAL_AV_COND_CART(sigma2d, PROJ, sg_g, zz,&
                        xg(Ixg), yg(Iyg), max_depth)
                    RES=RES+Wx(Ixg)*Wy(Iyg)*v_av
                ENDDO
            ENDDO
        ENDIF
    ENDFUNCTION

    FUNCTION GET_CONDUCTIVITY_FOR_SPHERICAL_CELL(sigma2d, sg_g, zz,  &
            theta_bnd, phi_bnd, log_av, max_depth) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: zz(2), sg_g
        REAL(DP), INTENT(IN) :: theta_bnd(2), phi_bnd(2)
        LOGICAL, INTENT(IN) :: log_av
        REAL(DP), INTENT(INOUT) :: max_depth
        REAL(DP) :: RES, v_av
        REAL(DP) :: phi_g(Ngauss), Wphi(Ngauss)
        REAL(DP) :: theta_g(Ngauss), Wtheta(Ngauss)
        INTEGER :: Iphi, Itheta
        CALL GET_GAUSS_WEIGHTS_NODES(theta_bnd, theta_g, Wtheta)
        CALL GET_GAUSS_WEIGHTS_NODES(phi_bnd, phi_g, Wphi)
        Wtheta=Wtheta/(theta_bnd(2)-theta_bnd(1))
        Wphi=Wphi/(phi_bnd(2)-phi_bnd(1))
        RES=R_ZERO
        IF (log_av) THEN
            DO Itheta=1, Ngauss
                DO Iphi=1, Ngauss
                    v_av=GET_VERTICAL_AV_COND_SPH(sigma2d, sg_g, zz,&
                        theta_g(Itheta), phi_g(Iphi), max_depth)
                    v_av=LOG(v_av)
                    RES=RES+Wtheta(Itheta)*Wphi(Iphi)*v_av
                ENDDO
            ENDDO
            RES=EXP(RES)
        ELSE
            DO Itheta=1, Ngauss
                DO Iphi=1, Ngauss
                    v_av=GET_VERTICAL_AV_COND_SPH(sigma2d, sg_g, zz,&
                        theta_g(Itheta), phi_g(Iphi), max_depth)

                    RES=RES+Wtheta(Itheta)*Wphi(Iphi)*v_av
                ENDDO
            ENDDO
        ENDIF
    ENDFUNCTION

    FUNCTION GET_VERTICAL_AV_COND_CART(sigma2d, PROJ, sg_g, zz, x,y, max_depth) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        REAL(DP), INTENT(IN) :: zz(2), sg_g
        REAL(DP), INTENT(IN) :: x, y
        REAL(DP), INTENT(INOUT) :: max_depth
        REAL(DP) :: RES
        REAL(DP) :: theta, phi
        CALL PROJ%CART_TO_SPH(x, y, theta, phi, PROJ%add_data)
        RES=GET_VERTICAL_AV_COND_SPH(sigma2d, sg_g, zz, theta, phi, max_depth)
    ENDFUNCTION

    FUNCTION GET_VERTICAL_AV_COND_SPH(sigma2d, sg_g, zz, theta, phi, max_depth) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: zz(2), sg_g
        REAL(DP), INTENT(IN) :: theta, phi
        REAL(DP), INTENT(INOUT) :: max_depth
        REAL(DP) :: RES
        INTEGER  :: IND(2,4)
        INTEGER :: I_lat(2), Nr
        REAL(DP) :: z_max
        IF (ALLOCATED(sigma2d%oc_depth)) THEN
            CALL GET_SIGMA_INDECIES(sigma2d, theta, phi, IND)
        ELSE
            IND=-1
        ENDIF
        I_lat=1
        IF (.NOT. ALLOCATED(sigma2d%landmass)) THEN
            IF (sigma2d%sig_uniform<R_ZERO) THEN
                RES=VERTICAL_AVERAGED_CONDUCTIVITY(sigma2d, &
                    sg_g, zz, IND, max_depth)
            ELSE
                RES=VERTICAL_AVERAGED_CONDUCTIVITY(sigma2d, &
                    sigma2d%sig_uniform, zz, IND, max_depth)
            ENDIF
        ELSEIF (ALLOCATED(sigma2d%landmass%domain_sph)) THEN
            I_lat=GET_LANDMASS_SIGMA_3D_LAT_IND(sigma2d%landmass, theta, phi)
            Nr=sigma2d%landmass%domain_sph%Nr
            z_max=sigma2d%landmass%domain_sph%r(0)
            IF (ALL(I_lat>0) .AND. (zz(2) <=-z_max*1.000001_DP)) THEN 
                RES=VERTICAL_AVERAGED_CONDUCTIVITY_3D(sigma2d, zz, &
                    sigma2d%landmass%siga(:,I_lat(1), I_lat(2)), &
                    sigma2d%landmass%domain_sph%r,&
                    IND, max_depth)
            ELSEIF (sigma2d%sig_uniform<R_ZERO) THEN
                RES=VERTICAL_AVERAGED_CONDUCTIVITY(sigma2d, &
                    sg_g, zz, IND, max_depth)
            ELSE
                RES=VERTICAL_AVERAGED_CONDUCTIVITY(sigma2d, &
                    sigma2d%sig_uniform, zz, IND, max_depth)
            ENDIF
        ELSE
                RES=VERTICAL_AVERAGED_CONDUCTIVITY(sigma2d, &
                    sg_g, zz, IND, max_depth)
        ENDIF
    ENDFUNCTION

    SUBROUTINE GET_SIGMA_INDECIES(sigma2d, theta, phi, ind)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: theta, phi
        INTEGER, INTENT(OUT) :: ind(2,4)
        REAL(DP) :: theta0, phi0
        REAL(DP) :: dtheta, dphi

        theta0=theta-sigma2d%depth_theta0
        phi0=phi-sigma2d%depth_phi0

        ind(1, I_TOPO)=FLOOR(theta0/sigma2d%depth_dtheta)+1
        ind(2, I_TOPO)=FLOOR(phi0/sigma2d%depth_dphi)+1

        theta0=theta-sigma2d%sed_theta0
        phi0=phi-sigma2d%sed_phi0

        ind(1, I_SED_THICK)=FLOOR(theta0/sigma2d%sed_dtheta)+1
        ind(2, I_SED_THICK)=FLOOR(phi0/sigma2d%sed_dphi)+1


        dtheta=PI/SIZE(sigma2d%sg_oc_globe,1)
        dphi=PI/SIZE(sigma2d%sg_oc_globe,2)*R_TWO
        ind(1, I_OC_SG)=FLOOR(theta/dtheta)+1
        ind(2, I_OC_SG)=FLOOR(phi/dphi)+1


        dtheta=PI/SIZE(sigma2d%sg_sed_globe,1)
        dphi=PI/SIZE(sigma2d%sg_sed_globe,2)*R_TWO
        ind(1, I_SED_SG)=FLOOR(theta/dtheta)+1
        ind(2, I_SED_SG)=FLOOR(phi/dphi)+1
        IF (sigma2d%oc_depth(IND(1, I_TOPO), IND(2, I_TOPO)) >0) THEN
            CALL FIX_INDECIES_FOR_COND(sigma2d%sg_oc_globe, IND(:, I_OC_SG), &
                sigma2d%oc_depth(IND(1, I_TOPO), IND(2, I_TOPO)) > 20.0_DP, 10    )
            IF (sigma2d%sed_thick(IND(1, I_SED_THICK), IND(2, I_SED_THICK)) >0) THEN
                CALL FIX_INDECIES_FOR_COND(sigma2d%sg_sed_globe, IND(:, I_SED_SG), .FALSE., 1)
            ENDIF
        ENDIF
    ENDSUBROUTINE

    FUNCTION GET_LANDMASS_SIGMA_3D_LAT_IND(land3d, theta, phi) RESULT(RES)
        TYPE(Landmass_3D), INTENT(IN) :: land3d
        REAL(DP), INTENT(IN) :: theta, phi
        INTEGER :: RES(2)
        INTEGER :: Itheta, Iphi
        REAL(DP) ::  phi0

        phi0=phi-land3D%domain_sph%phi0
        Iphi=FLOOR(phi0/land3d%domain_sph%dphi)+1
        IF (Iphi>land3d%domain_sph%Nphi) Iphi=-Iphi

        !Itheta=GET_I_THETA_LIN_SEARCH(land3D%domain_sph%thetas, theta)
        Itheta=BIN_SEARCH_INTERVAL(land3D%domain_sph%thetas, theta)
        !Itheta=Itheta+1
        
        RES(1)=Itheta
        RES(2)=Iphi        

    ENDFUNCTION



    SUBROUTINE FIX_INDECIES_FOR_COND(sg, ind, neg_stop, l_area)
        REAL(DP), INTENT(IN) :: sg(:,:)
        INTEGER, INTENT(INOUT) :: ind(2)
        LOGICAL, INTENT(IN) :: neg_stop
        INTEGER, INTENT(IN) :: l_area
        INTEGER :: tmp(2), I, J, ind2(2)
        REAL(DP) :: d, d0
        IF (sg(ind(1), ind(2))>0) RETURN
        tmp=ind
        d=HUGE(R_ONE)
        DO I=-l_area,l_area
            DO J=-l_area,l_area
                ind2(1)=MAX(MIN(tmp(1)+I, SIZE(sg,1)),1)
                ind2(2)=MODULO(tmp(2)+J+SIZE(sg,2)-1, SIZE(sg,2))+1
                IF (sg(ind2(1), ind2(2))>0 ) THEN
                    d0=I**2+J**2
                    IF (d>d0) THEN
                        d=d0
                        ind=ind2
                    ENDIF
                ENDIF
            ENDDO
        ENDDO
        IF (sg(ind(1), ind(2))<0 .AND. neg_stop ) THEN
            PRINT*, "Inconsistent distributions", tmp, ind, d   
        !    STOP 3
        ENDIF
    ENDSUBROUTINE


    FUNCTION VERTICAL_AVERAGED_CONDUCTIVITY(sigma2d,sg_g, zz, IND, max_depth) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: zz(2), sg_g
        INTEGER, INTENT(IN) :: IND(2,4)
        REAL(DP), INTENT(INOUT) :: max_depth
        REAL(DP) :: RES
        REAL(DP) :: zg(Ngauss_vert), Wz(Ngauss_vert)
        REAL(DP) :: zero_depth
        REAL(DP), PARAMETER  :: DEPTH_TH=6.0_DP
        INTEGER :: I
        CALL GET_GAUSS_WEIGHTS_NODES(zz, zg, Wz)
        Wz=Wz/(zz(2)-zz(1))
        RES=R_ZERO
        zero_depth=MIN(DEPTH_TH, ABS(zz(2)-zz(1))/10.0_DP)
        DO I=1, Ngauss_vert
            RES=RES+Wz(I)*GET_CONDUCTIVITY_AT_DEPTH(sigma2d, zg(I), sg_g, IND,&
               zero_depth, max_depth)
        ENDDO
    ENDFUNCTION

    FUNCTION VERTICAL_AVERAGED_CONDUCTIVITY_3D(sigma2d,zz , sg_g, z_bnd, IND, max_depth) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: zz(2), sg_g(:), z_bnd(:)
        INTEGER, INTENT(IN) :: IND(2,4)
        REAL(DP), INTENT(INOUT) :: max_depth
        REAL(DP) :: RES
        REAL(DP) :: zg(Ngauss_vert), Wz(Ngauss_vert)
        REAL(DP) :: zero_depth
        REAL(DP), PARAMETER  :: DEPTH_TH=6.0_DP
        INTEGER :: I, Ir
        CALL GET_GAUSS_WEIGHTS_NODES(zz, zg, Wz)
        Wz=Wz/(zz(2)-zz(1))

        RES=R_ZERO
        zero_depth=MIN(DEPTH_TH, ABS(zz(2)-zz(1))/10.0_DP)
        DO I=1, Ngauss_vert
            !Ir=GET_I_THETA_LIN_SEARCH(z_bnd, -zg(I))+1
            Ir=BIN_SEARCH_INTERVAL(z_bnd, -zg(I))
            RES=RES+Wz(I)*GET_CONDUCTIVITY_AT_DEPTH(sigma2d, zg(I), sg_g(Ir), IND,&
               zero_depth, max_depth)
        ENDDO
    ENDFUNCTION



    FUNCTION GET_CONDUCTIVITY_AT_DEPTH(sigma2d, z, sg_g, IND, zero_depth, max_depth) RESULT(RES)
        TYPE (SIGMA_2D_TYPE), INTENT(IN) :: sigma2d
        REAL(DP), INTENT(IN) :: z, sg_g
        INTEGER, INTENT(IN) :: IND(2,4)
        REAL(DP), INTENT(IN) :: zero_depth
        REAL(DP), INTENT(OUT) :: max_depth
        REAL(DP) :: RES
        REAL(DP) :: sed_depth, sea_depth
        RES=sg_g
         
        IF (z<=R_ZERO) RETURN
        IF (ALL(IND < 0)) RETURN
        sea_depth=sigma2d%oc_depth(IND(1, I_TOPO), IND(2, I_TOPO))
        max_depth=MAX(max_depth, sea_depth)
        IF ( sea_depth<=zero_depth .AND. &
            sigma2d%sed_thick(IND(1, I_SED_THICK), &
            IND(2, I_SED_THICK)) <=zero_depth  ) RETURN

        IF (z<= sea_depth) THEN
            RES=sigma2d%sg_oc_globe(IND(1, I_OC_SG), IND(2, I_OC_SG))
            IF (RES<0) RES=sg_g
            RETURN
        ENDIF

        sed_depth=sea_depth+ &
            sigma2d%sed_thick(IND(1, I_SED_THICK), IND(2, I_SED_THICK))

        IF (sigma2d%sg_sed_globe(IND(1, I_SED_SG), IND(2, I_SED_SG)) >R_ZERO) THEN
            IF (z<sed_depth) RES=sigma2d%sg_sed_globe(IND(1, I_SED_SG), IND(2, I_SED_SG))
        ENDIF 
         max_depth=MAX(max_depth, sed_depth)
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

    SUBROUTINE FILL_BY_SIG_BKG_CART(Anomaly, bkg, siga)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE (BACKGROUND_TYPE ), INTENT(IN) :: bkg
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: siga(:,:,:)
        INTEGER :: Iz, Ibkg
        REAL(DP) :: z0

        Ibkg=1
       
        DO Iz=1, Anomaly%Nz
            z0=SUM(Anomaly%z(Iz-1:Iz))/R_TWO
            IF (z0<bkg%r(Ibkg)) THEN

                siga(Iz,:,:)=bkg%sigma(Ibkg-1)
            ELSEIF(z0>bkg%r(bkg%Nl-1)) THEN
                siga(Iz,:,:)=bkg%sigma(bkg%Nl-1)
            ELSE
                DO WHILE (z0>bkg%r(Ibkg))
                    Ibkg=Ibkg+1
                ENDDO
                siga(Iz,:,:)=bkg%sigma(Ibkg-1)
            ENDIF
        ENDDO
        
    ENDSUBROUTINE

    SUBROUTINE PARSE_INPUT(input)
        TYPE(INPUT_DATA), INTENT(INOUT) :: input
        INTEGER :: I,  N
        CHARACTER(len=1024) :: arg
        N=COMMAND_ARGUMENT_COUNT()
        I=1
        DO WHILE( I<=N)
            CALL GET_COMMAND_ARGUMENT(I, arg)
            SELECTCASE (TRIM(arg))
                CASE(model_data)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%mod_file)
                    input%mod_file=TRIM(arg)
                CASE(cond_data)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%cond_file)
                    input%cond_file=TRIM(arg)
                CASE(bat_data)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%topo_file)
                    input%topo_file=TRIM(arg)
                CASE(sed_data)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%thick_file)
                    input%thick_file=TRIM(arg)
                CASE(land3d)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%land_data)
                    input%land_data=TRIM(arg)
                CASE(out_nm)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%fout)
                    input%fout=TRIM(arg)
                CASE (rot)
                    input%rotate=.TRUE.
                CASE (oc_only)
                    input%ocean_only=.TRUE.
                CASE (log_av)
                    input%log_av=.TRUE.
                CASE (land_un)
                    I=I+1
                    CALL GET_COMMAND_ARGUMENT(I, arg)
                    READ(arg, *) input%un_sig
                CASE DEFAULT
                    CALL LOGGER("The unknown flag: "//TRIM(arg)//" will be ignored")
            ENDSELECT
            I=I+1
        ENDDO
    ENDSUBROUTINE
ENDPROGRAM 

