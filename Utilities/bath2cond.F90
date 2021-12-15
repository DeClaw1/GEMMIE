MODULE BATHYMETRY_TO_CONDUCTIVITY
    USE ISO_C_BINDING
    USE ISO_FORTRAN_ENV
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE LOGGER_MODULE
    IMPLICIT NONE

    PRIVATE 
    REAL(DP), PARAMETER :: R_EARTH=6378137.0_DP

    REAL(DP), PARAMETER :: SED_DEPTH_1=7000.0_DP
    REAL(DP), PARAMETER :: LAYER_DEPTH_1=10000.0_DP

    TYPE COND_DATA
        REAL(DP):: sigma_land, sigma_ocean, sigma_sed1, sigma_sed2, sigma_deep_land
    ENDTYPE

    TYPE BATH2COND_DATA
        TYPE(COND_DATA) :: sigma
        REAL(DP), ALLOCATABLE ::z_ocean(:,:)
        REAL(DP), ALLOCATABLE :: z_sed(:,:)
        REAL(DP), ALLOCATABLE :: lat(:), lon(:) 
        INTEGER ::  K_scale
    ENDTYPE

    INTERFACE GET_CONDUCTIVITY
        MODULE PROCEDURE GET_CONDUCTIVITY_ALL
        MODULE PROCEDURE GET_CONDUCTIVITY_PRELOAD
    ENDINTERFACE

    PUBLIC :: GET_CONDUCTIVITY, PREPARE_FOR_TRANSFORMATION
    PUBLIC :: BATH2COND_DATA
CONTAINS

    SUBROUTINE GET_CONDUCTIVITY_ALL (fin, rotate, Sig_out, file_out)
        CHARACTER(len=*), INTENT(IN) :: fin
        LOGICAL, INTENT(IN) :: rotate
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: Sig_out(:,:,:)
        CHARACTER (LEN = *), INTENT(OUT) :: file_out
        
        CHARACTER (LEN = 2048) :: file_etopo, file_sediments
        REAL(DP), ALLOCATABLE ::z_ocean(:,:)
        REAL(DP), ALLOCATABLE :: z_sed(:,:)
        INTEGER :: J_lat, J_lon
        INTEGER ::  K_scale
        REAL(DP), ALLOCATABLE :: lat(:), lon(:) 
        REAL(DP), ALLOCATABLE :: Sig(:,:,:)
        INTEGER :: Nd, Id 
        INTEGER :: lon_len, lat_len
        INTEGER :: lon_len_out, lat_len_out
        REAL(DP), ALLOCATABLE :: depths(:)
        LOGICAL ::  add_sed=.FALSE.
        TYPE(COND_DATA) :: sigma
        IF (ALLOCATED(Sig_out)) DEALLOCATE(Sig_out)

        CALL READ_INPUT(fin, file_etopo, file_sediments, file_out, K_scale, &
            add_sed, sigma, depths)
        Nd=UBOUND(depths,1)

        IF (add_sed) THEN
            CALL GET_SEDIMENTS(file_sediments, z_sed)
        ENDIF

        CALL GET_BATHIMETRY(file_etopo, z_ocean, lat, lon)
        
        lon_len=SIZE(lon)-1
        lat_len=SIZE(lat)-1
        lon_len_out=lon_len/K_scale
        lat_len_out=lat_len/K_scale

        ALLOCATE(Sig_out(Nd, lat_len_out, lon_len_out))
        DO Id=1, Nd
            PRINT*, depths(Id-1: Id)
            CALL CALCULATE_CONDUCTIVITY (K_scale, depths(Id-1:Id), sigma, lat, lon, &
                z_ocean, z_sed, sig)
            DO J_lon=1, SIZE(Sig_out,3)
                DO J_lat=1, SIZE(Sig_out,2)
                    Sig_out(Id, J_lat, J_lon)=Sig(1, J_lon, SIZE(Sig, 3)-J_lat+1)
                ENDDO
            ENDDO
        ENDDO

        DEALLOCATE(sig)
        IF (ALLOCATED(z_sed)) DEALLOCATE(z_sed)
        IF (ALLOCATED(z_ocean)) DEALLOCATE(z_ocean)

        IF (rotate) THEN
            CALL CSHIFT_HALF3D(Sig_out)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE GET_CONDUCTIVITY_PRELOAD (depths, tr_data, rotate, Sig_out)
        TYPE(BATH2COND_DATA), INTENT(IN) :: tr_data
        REAL(DP), INTENT(IN) :: depths(2)
        LOGICAL, INTENT(IN) :: rotate
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: sig_out(:,:,:)
        INTEGER :: J_lat, J_lon
        REAL(DP), ALLOCATABLE :: Sig(:,:,:)
        INTEGER :: lon_len, lat_len
        INTEGER :: lon_len_out, lat_len_out
        IF (ALLOCATED(Sig_out)) DEALLOCATE(Sig_out)

        
        lon_len=SIZE(tr_data%lon)-1
        lat_len=SIZE(tr_data%lat)-1
        lon_len_out=lon_len/tr_data%K_scale
        lat_len_out=lat_len/tr_data%K_scale

        ALLOCATE(Sig_out(1, lat_len_out, lon_len_out))
        CALL CALCULATE_CONDUCTIVITY (tr_data%K_scale, depths, tr_data%sigma,&
            tr_data%lat, tr_data%lon, tr_data%z_ocean, tr_data%z_sed, sig)
        DO J_lon=1, lon_len_out
            DO J_lat=1, lat_len_out
                Sig_out(1, J_lat, J_lon)=Sig(1, J_lon, lat_len_out-J_lat+1)
            ENDDO
        ENDDO

        DEALLOCATE(sig)

        IF (rotate) THEN
            Sig_out=CSHIFT(Sig_out,SIZE(Sig_out,3)/2, 3)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE PREPARE_FOR_TRANSFORMATION(fin, tr_data, depths, file_out)
        CHARACTER(len=*), INTENT(IN) :: fin
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: depths(:)
        CHARACTER(len=*), INTENT(OUT) :: file_out
        TYPE(BATH2COND_DATA), INTENT(INOUT) :: tr_data

        CHARACTER (LEN = 2048) :: file_etopo, file_sediments
        LOGICAL :: add_sed
        CALL READ_INPUT(fin, file_etopo, file_sediments, file_out, tr_data%K_scale, &
            add_sed, tr_data%sigma, depths)
        IF (add_sed) THEN
            CALL GET_SEDIMENTS(file_sediments, tr_data%z_sed)
        ENDIF
        CALL GET_BATHIMETRY(file_etopo, tr_data%z_ocean, tr_data%lat, tr_data%lon)
    ENDSUBROUTINE

    SUBROUTINE READ_INPUT(fin, file_etopo, file_sediments, file_out, K_scale, add_sed, sigma, depths)
        CHARACTER(len=*), INTENT(IN) :: fin
        CHARACTER (LEN = 2048), INTENT(OUT) :: file_etopo, file_sediments
        CHARACTER (LEN = 2048), INTENT(OUT) :: file_out
        INTEGER, INTENT(OUT) ::  K_scale
        LOGICAL, INTENT(OUT) :: add_sed
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: depths(:)
        TYPE(COND_DATA), INTENT(OUT) :: sigma
        INTEGER :: Nd
        CHARACTER(len=20) :: add_sed_c
        INTEGER :: U
        U=OPEN_FOR_READ(TRIM(fin))
        READ (U, *) file_etopo
        READ (U, *) file_sediments
        READ (U, *) file_out
        READ (U, *) add_sed_c
        READ (U, *) K_scale
        READ (U, *) sigma%sigma_land, sigma%sigma_deep_land
        READ (U, *) sigma%sigma_ocean
        READ (U, *) sigma%sigma_sed1, sigma%sigma_sed2
        IF (trim(add_sed_c)/="sediments") THEN
            PRINT*,  "NO SEDIMENTS"
            sigma%sigma_sed1=sigma%sigma_deep_land
            sigma%sigma_sed2=sigma%sigma_deep_land
            add_sed=.FALSE.
        ELSE
            add_sed=.TRUE.
        ENDIF
        
        IF (.NOT. ALLOCATED(depths)) THEN
            READ (U, *) Nd
            ALLOCATE(depths(0:Nd))
            depths(0)=0.0_DP
            READ (U, *) depths(1:Nd)
        ENDIF

    ENDSUBROUTINE


    SUBROUTINE CALCULATE_CONDUCTIVITY (K_scale, depths, sigma_data, lat, lon, &
            z_ocean, z_sed, sig, max_depth)
        INTEGER, INTENT(IN) :: K_scale
        REAL(DP), INTENT(IN) :: depths(0:)
        TYPE(COND_DATA), INTENT(IN) :: sigma_data
        REAL(DP), INTENT(IN) :: lat(:), lon(:)
        REAL(DP), INTENT(IN) ::z_ocean(:,:)
        REAL(DP), ALLOCATABLE, INTENT(IN) :: z_sed(:,:)
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: sig(:,:,:)
        REAL(DP), OPTIONAL, INTENT(OUT) :: max_depth
        INTEGER :: I_lat, I_lon, I1, I2, I_lat_sed, I_lon_sed
        INTEGER :: J_lat, J_lon
        INTEGER :: lon_len, lat_len
        INTEGER :: lon_len_sed, lat_len_sed
        INTEGER :: lon_len_out, lat_len_out
        INTEGER ::  K_sed, K_sed2
        REAL(DP), ALLOCATABLE :: lat_out(:)
        REAL(DP) :: d1, d2, d_sed_loc
        REAL(DP) :: sq_etopo, s_loc, sq_output
        REAL(DP) :: dphi_etopo, dphi_output
        REAL(DP) :: dtheta_etopo, dtheta_output
        REAL(DP) :: sin_dtheta_etopo2, sin_dtheta_out2
        INTEGER :: Nd, Id
        REAL(DP), ALLOCATABLE ::  vdepths(:), zc(:)
        REAL(DP) :: max_d
        LOGICAL :: add_sed 
        Nd=UBOUND(depths,1)
        ALLOCATE(vdepths(1:Nd), zc(1:Nd))

        add_sed= ALLOCATED(z_sed)
        IF (add_sed) THEN
            lon_len_sed=SIZE(z_sed,1)
            lat_len_sed=SIZE(z_sed,2)
        ENDIF

        lon_len=SIZE(lon)-1
        lat_len=SIZE(lat)-1

        lon_len_out=lon_len/K_scale
        lat_len_out=lat_len/K_scale

        IF (add_sed) THEN
            K_sed=lon_len/lon_len_sed
            K_sed2=lon_len_out/lon_len_sed
        ENDIF

        ALLOCATE(lat_out(lat_len_out+1))
        lat_out=lat(1::K_scale)
        lat_out(lat_len_out+1)=PI  

        dphi_etopo=2.0_DP*PI/lon_len
        dphi_output=dphi_etopo*K_scale

        dtheta_etopo=PI/lat_len
        dtheta_output=dtheta_etopo*K_scale

        sin_dtheta_etopo2=SIN(dtheta_etopo/2.0_DP)
        sin_dtheta_out2=SIN(dtheta_output/2.0_DP)

        I_lat=1
        I_lon=1
        
        IF (add_sed) THEN
            d_sed_loc=0
            DO I_lat=1, lat_len
                I_lat_sed=(I_lat-1)/K_sed+1
                DO I_lon=1, lon_len
                    I_lon_sed=(I_lon-1)/K_sed+1
                    IF (z_ocean(I_lon, I_lat) >1) THEN
                        d_sed_loc=MAX(z_sed(I_lon_sed, I_lat_sed)+z_ocean(I_lon, I_lat),d_sed_loc)
                    ENDIF
                ENDDO
            ENDDO
            max_d=d_sed_loc
        ELSE
            max_d=MAXVAL(z_ocean)
        ENDIF

        IF (PRESENT(max_depth)) max_depth=max_d

        zc=(depths(1:Nd)+depths(0:Nd-1))/2.0_DP
        vdepths=RADIAL_INTEGRAL_MOD(depths(0:Nd-1), depths(1:Nd))

        IF (ALLOCATED(Sig)) DEALLOCATE(Sig)
        ALLOCATE(Sig(Nd,lon_len_out, lat_len_out))
        Sig=0.0_DP
        d_sed_loc=0.0_DP
        DO J_lat=1, lat_len_out
            DO J_lon=1, lon_len_out
                DO I1=1, K_scale
                    I_lat=(J_lat-1)*K_scale+I1
                    IF (add_sed)  I_lat_sed=(I_lat-1)/K_sed+1
                    sq_etopo=dphi_etopo*2.0_DP*sin_dtheta_etopo2*SIN(SUM(lat(I_lat:I_lat+1))/2.0_DP)
                    DO I2=1, K_scale
                        I_lon=(J_lon-1)*K_scale+I2
                        IF (add_sed)  THEN
                            I_lon_sed=(I_lon-1)/K_sed+1
                            IF (z_ocean(I_lon, I_lat) <1) THEN
                                d_sed_loc=0.0_DP !No sediments beneath land
                            ELSE
                                d_sed_loc=z_sed(I_lon_sed, I_lat_sed)+z_ocean(I_lon, I_lat)
                            ENDIF
                        ENDIF
                        DO Id=1, Nd
                            s_loc=0.0_DP
                            IF (depths(Id)<=z_ocean(I_lon, I_lat)) THEN
                                s_loc=sigma_data%sigma_ocean
                            ELSEIF (depths(Id-1)>= d_sed_loc) THEN
                                IF (depths(Id) <=LAYER_DEPTH_1) THEN
                                    s_loc=sigma_data%sigma_land
                                ELSE
                                    s_loc=sigma_data%sigma_deep_land
                                ENDIF
                            ELSE
                                s_loc=sigma_data%sigma_ocean*RADIAL_INTEGRAL_MOD(depths(Id-1),z_ocean(I_lon, I_lat))
                                IF (add_sed) THEN
                                    d1=MAX(depths(Id-1), z_ocean(I_lon, I_lat))
                                    d2=MIN(depths(Id), d_sed_loc, SED_DEPTH_1)
                                    s_loc=sigma_data%sigma_sed1*RADIAL_INTEGRAL_MOD(d1, d2)+s_loc

                                    d1=MAX(depths(Id-1), d2)
                                    d2=MIN(depths(Id), d_sed_loc)
                                    s_loc=sigma_data%sigma_sed2*RADIAL_INTEGRAL_MOD(d1, d2) +s_loc

                                    d1=MAX(depths(Id-1), d2)
                                    d2=MIN(depths(Id), LAYER_DEPTH_1)
                                    s_loc=sigma_data%sigma_land*RADIAL_INTEGRAL_MOD(d1, d2)+s_loc

                                    d1=MAX(depths(Id-1), d2)
                                    s_loc=sigma_data%sigma_deep_land*RADIAL_INTEGRAL_MOD(d1, depths(Id)) +s_loc
                                ELSE
                                    d1=MAX(depths(Id-1), z_ocean(I_lon, I_lat))
                                    d2=MIN(depths(Id), LAYER_DEPTH_1)
                                    s_loc=sigma_data%sigma_land*RADIAL_INTEGRAL_MOD(d1, d2)+s_loc
                                    d1=MAX(depths(Id-1), d2)
                                    s_loc=sigma_data%sigma_deep_land*RADIAL_INTEGRAL_MOD(d1, depths(Id)) +s_loc
                                ENDIF

                                s_loc=s_loc/vdepths(Id)
                            ENDIF

                            s_loc=s_loc*sq_etopo
                            Sig(Id, J_lon, J_lat)=s_loc+Sig(Id, J_lon, J_lat)
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO

        DO J_lat=1, lat_len_out
            sq_output=dphi_output*2.0_DP*sin_dtheta_out2*SIN(SUM(lat_out(J_lat:J_lat+1))/2.0_DP)
            DO J_lon=1, lon_len_out
                Sig(:, J_lon, J_lat)=Sig(:, J_lon, J_lat)/sq_output
            ENDDO
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE GET_SEDIMENTS(fname, sed_thick)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: sed_thick(:,:)

        CHARACTER (LEN = *), PARAMETER :: LON_NAME_SED = "lon"
        CHARACTER (LEN = *), PARAMETER :: LAT_NAME_SED = "lat"
        CHARACTER (LEN = *), PARAMETER :: DEPTHS_NAME = "z"
        REAL(DP), ALLOCATABLE  :: z_tmp(:,:)
        REAL(DP), ALLOCATABLE  :: lat1(:)
        INTEGER(HID_T) :: file_id
        INTEGER, ALLOCATABLE :: lat_dims(:), lon_dims(:)
        INTEGER :: lon_len, lat_len
        INTEGER(8) :: KK

        CALL OPEN_FILE_RD(TRIM(fname), file_id)
        CALL GET_DIMENSIONS(file_id, LON_NAME_SED, lon_dims)
        CALL GET_DIMENSIONS(file_id, LAT_NAME_SED, lat_dims)
        lon_len=lon_dims(1)
        lat_len=lat_dims(1)


        ALLOCATE(z_tmp(lon_len, lat_len), lat1(lat_len))
        ALLOCATE(sed_thick(lon_len-1, lat_len-1))
        z_tmp=0
        CALL READ_ARRAY(file_id, DEPTHS_NAME, z_tmp)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
        
        sed_thick=0.0_DP
        sed_thick=sed_thick+z_tmp(1:lon_len-1, 1:lat_len-1)
        sed_thick=sed_thick+z_tmp(1:lon_len-1, 2:lat_len)
        sed_thick=sed_thick+z_tmp(2:lon_len, 1:lat_len-1)
        sed_thick=sed_thick+z_tmp(2:lon_len, 2:lat_len)
        sed_thick=sed_thick/4.0_DP

    ENDSUBROUTINE

    SUBROUTINE GET_BATHIMETRY(fname, z_real, lat, lon)
        CHARACTER (LEN = *), INTENT(IN) :: fname
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: z_real(:,:)
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: lat(:), lon(:)

        CHARACTER (LEN = *), PARAMETER :: LON_NAME = "x"
        CHARACTER (LEN = *), PARAMETER :: LAT_NAME = "y"
        CHARACTER (LEN = *), PARAMETER :: DEPTHS_NAME = "z"


        INTEGER(HID_T) :: file_id
        INTEGER, ALLOCATABLE :: lat_dims(:), lon_dims(:)
        INTEGER :: lon_len, lat_len
        REAL(DP) :: dtheta

        CALL OPEN_FILE_RD(TRIM(fname), file_id)
        CALL GET_DIMENSIONS(file_id, LON_NAME, lon_dims)
        CALL GET_DIMENSIONS(file_id, LAT_NAME, lat_dims)
        lon_len=lon_dims(1)
        lat_len=lat_dims(1)
        ALLOCATE(z_real(lon_len, lat_len))
        ALLOCATE(lat(lat_len+1), lon(lon_len+1))
        CALL READ_ARRAY(file_id, LON_NAME, lon(1:lon_len)) 
        CALL READ_ARRAY(file_id, LAT_NAME, lat(1:lat_len)) 

        dtheta=lat(2)-lat(1)
        lat(lat_len+1)=0
        lat=lat-dtheta/2.0_DP
        lat(lat_len+1)=90.0_DP 
        lat=lat+90.0_DP
        lat=lat/180.0_DP*PI
        lat(lat_len+1)=PI 

        CALL READ_ARRAY(file_id, DEPTHS_NAME, z_real)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
        WHERE (z_real>0)
            z_real=0.0_DP
        ELSEWHERE
            z_real=-z_real
        ENDWHERE
    ENDSUBROUTINE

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

ENDMODULE

