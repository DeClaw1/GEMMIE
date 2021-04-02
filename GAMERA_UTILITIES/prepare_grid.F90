PROGRAM PREPARE_GRID
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE HDF5_IO_UTILITIES_MODULE     
    USE LOGGER_MODULE
    USE TIMER_MODULE
    USE HDF5
    IMPLICIT NONE



    INTEGER :: Ntheta, Nphi, Nr
    REAL(DP), ALLOCATABLE :: X(:,:,:), Y(:,:,:), Z(:,:,:), R(:)
    REAL(DP), ALLOCATABLE :: X2(:,:,:)
    REAL(DP), ALLOCATABLE :: Xcc(:,:,:), Ycc(:,:,:), Zcc(:,:,:), Rcc(:), h(:)
    REAL(DP) :: RE, dt
    CHARACTER(len=1024) :: fname
    INTEGER(HID_T) :: file_id        ! File identifier 
    CHARACTER(LEN=*), PARAMETER :: coords_name = "CoordinatesID" 
    CHARACTER(LEN=*), PARAMETER :: coords_val = "GEO" 
    INTEGER :: h5_error
    REAL(DP), ALLOCATABLE :: Br(:,:,:)
    
    CALL INITTIMER()
    CALL INITILIZE_LOGGER("Grid generator started at ", .FALSE.,  fname="Prepare grid")

    READ*, fname
    READ*, Ntheta, Nphi, Nr
    ALLOCATE( Xcc(Ntheta, Nphi, Nr), Ycc(Ntheta, Nphi, Nr), Zcc(Ntheta, Nphi, Nr))
    ALLOCATE( X(Ntheta+1, Nphi+1, Nr+1), Y(Ntheta+1, Nphi+1, Nr+1), Z(Ntheta+1, Nphi+1, Nr+1), X2(Ntheta+1, Nphi+1, Nr+1))
    ALLOCATE(Rcc(Nr), R(Nr+1), h(Nr))
    READ*, RE
    READ*, h
    Rcc=RE+h
    CALL GENERATE_GRID_SITES_GAUSS(Nphi, Ntheta, Rcc, RE , X, Y, Z, Xcc, Ycc, Zcc)
    CALL h5open_f(h5_error) 
    CALL h5fcreate_f (fname, H5F_ACC_TRUNC_F, file_id, h5_error)
    CALL ADD_ATTRIBUTE(file_id, coords_name, coords_val)
    CALL ADD_ATTRIBUTE(file_id, "Re", RE)
    CALL ADD_ATTRIBUTE(file_id, "Latitude grid", "Gauss-Legendre nodes")
    CALL ADD_ATTRIBUTE(file_id, "Longitude grid", "Uniform")


    CALL WRITE_ARRAY(Xcc, "Xcc", file_id)
    CALL WRITE_ARRAY(Ycc, "Ycc", file_id)
    CALL WRITE_ARRAY(Zcc, "Zcc", file_id)

    CALL WRITE_ARRAY(X, "X", file_id)
    CALL WRITE_ARRAY(Y, "Y", file_id)
    CALL WRITE_ARRAY(Z, "Z", file_id)

    CALL ADD_ATTRIBUTE(file_id, "Xcc", "Units", "Re")
    CALL ADD_ATTRIBUTE(file_id, "Ycc", "Units", "Re")
    CALL ADD_ATTRIBUTE(file_id, "Zcc", "Units", "Re")

    CALL ADD_ATTRIBUTE(file_id, "X", "Units", "Re")
    CALL ADD_ATTRIBUTE(file_id, "Y", "Units", "Re")
    CALL ADD_ATTRIBUTE(file_id, "Z", "Units", "Re")

    CALL h5fclose_f(file_id, h5_error)
    CALL h5close_f(h5_error)
    CALL LOGGER("MAALI") 
    CONTAINS

    SUBROUTINE GENERATE_GRID_SITES_GAUSS(Nphi, Ntheta, Rcc, RE , X, Y, Z, Xcc, Ycc, Zcc)
        INTEGER, INTENT(IN) :: Nphi, Ntheta
        REAL(DP), INTENT(IN) :: Rcc(:), RE
        REAL(DP), INTENT(OUT) :: X(0:,0:,0:), Y(0:,0:,0:), Z(0:,0:,0:)
        REAL(DP), INTENT(OUT) :: Xcc(1:,1:,1:), Ycc(1:,1:,1:), Zcc(1:,1:,1:)
        INTEGER :: Iphi, Itheta, Ir
        REAL(DP) :: sin_phi_cc(Nphi), cos_phi_cc(Nphi), sin_theta_cc(Ntheta), cos_theta_cc(Ntheta)
        REAL(DP) :: sin_phi(0:Nphi), cos_phi(0:Nphi), sin_theta(0:Ntheta), cos_theta(0:Ntheta)
        REAL(DP) :: W(Ntheta), theta_cc(Ntheta), theta(0:Ntheta)
        REAL(DP) :: dphi,  R(0:SIZE(Rcc))

        dphi=2*PI/Nphi
        CALL GET_GAUSS_WEIGHTS_NODES(cos_theta_cc,W) 
        sin_theta_cc=SQRT((R_ONE-cos_theta_cc)*(R_ONE+cos_theta_cc))
        theta_cc=ACOS(cos_theta_cc(Ntheta:1:-1))
        CALL CREATE_INTERVALS_BY_CENTRES(theta_cc, theta)
        CALL CREATE_INTERVALS_BY_CENTRES(Rcc, R)

        theta=theta(Ntheta:0:-1)
        theta_cc=theta_cc(Ntheta:1:-1)
        cos_theta=COS(theta)
        sin_theta=SIN(theta)

        DO Iphi=0, Nphi
            sin_phi(Iphi)=SIN(dphi*Iphi)
            cos_phi(Iphi)=COS(dphi*Iphi)
        ENDDO

        DO Iphi=0, Nphi-1
            sin_phi_cc(Iphi+1)=SIN(dphi*Iphi+dphi/R_TWO)
            cos_phi_cc(Iphi+1)=COS(dphi*Iphi+dphi/R_TWO)
        ENDDO

        DO Ir=0, SIZE(Rcc)
            DO Iphi=0, Nphi
                DO Itheta=0, Ntheta
                    X(Itheta, Iphi, Ir)=R(Ir)*sin_theta(Itheta)*cos_phi(Iphi)/RE
                    Y(Itheta, Iphi, Ir)=R(Ir)*sin_theta(Itheta)*sin_phi(Iphi)/RE
                    Z(Itheta, Iphi, Ir)=R(Ir)*cos_theta(Itheta)/RE
                ENDDO
            ENDDO
        ENDDO

        DO Ir=1, SIZE(Rcc)
            DO Iphi=1, Nphi
                DO Itheta=1, Ntheta
                    Xcc(Itheta, Iphi, Ir)=Rcc(Ir)*sin_theta_cc(Itheta)*cos_phi_cc(Iphi)/RE
                    Ycc(Itheta, Iphi, Ir)=Rcc(Ir)*sin_theta_cc(Itheta)*sin_phi_cc(Iphi)/RE
                    Zcc(Itheta, Iphi, Ir)=Rcc(Ir)*cos_theta_cc(Itheta)/RE
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CREATE_INTERVALS_BY_CENTRES(Y, X)
        REAL(DP), INTENT(IN) :: Y(:)
        REAL(DP), INTENT(OUT) :: X(0:)
        INTEGER :: I, N
        REAL(DP) :: d(SIZE(Y)), s
        N=SIZE(Y)
        X(0)=SUM(Y)/N
        s=R_ONE
        DO I=1, N
            X(0)=X(0)+s*Y(I)
            s=-s
        ENDDO

        d(1)=(Y(1)-X(0))*R_TWO
        DO I=2, N
            d(I)=R_TWO*(Y(I)-Y(I-1))-d(I-1)
        ENDDO
        DO I=1, N
            X(I)=X(I-1)+d(I)
        ENDDO
    ENDSUBROUTINE


ENDPROGRAM       
                 
