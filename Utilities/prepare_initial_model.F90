PROGRAM PREPARE_INITIAL_MODEL
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE MODEL_DATA_MODULE
    USE MASK_MODULE
    USE CARTESIAN_OPERATORS_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE RESPONSES_IO
    IMPLICIT NONE

    INTEGER, PARAMETER :: MASK_FROM_FILE=-1
    INTEGER, PARAMETER :: TRIVIAL_MASK=0
    INTEGER, PARAMETER :: VORONOI_MASK=1

    CHARACTER(len=*), PARAMETER :: flag_use_file_input="--input"
    CHARACTER(len=*), PARAMETER :: flag_triv_mask="--trivial-mask"
    CHARACTER(len=*), PARAMETER :: flag_voronoi_mask="--voronoi-mask"
    CHARACTER(len=*), PARAMETER :: flag_fix_val="--fix-val-above"
    

    CHARACTER(len = 4096):: siga_nm, mask_nm
    TYPE(FSON_VALUE), POINTER  :: input_data
    CHARACTER(len=1024) ::fout_name
    LOGICAL :: use_log
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER(HID_T) :: file_id
    TYPE(MODEL_DOMAIN_TYPE)  :: m_data
    REAL(DP), ALLOCATABLE :: siga(:,:,:)
    INTEGER::N , Nx, Ny, Nz,  L
    INTEGER :: Lsig, Lmask
    INTEGER :: mask_type
    CHARACTER(len=128) ::arg

    INTEGER :: Nvr, Narg, Nshift
    REAL(DP) :: dx, dy
    REAL(DP), ALLOCATABLE :: X(:), Y(:)

    REAL(DP) :: sig_th =-R_ONE
    LOGICAL :: fix_val
    TYPE (CART_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: anomaly
    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INITILIZE_LOGGER("Initial model generator ", .FALSE., mpi%me)
    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    N=COMMAND_ARGUMENT_COUNT()

    CALL GET_COMMAND_ARGUMENT(1, arg)
    IF (TRIM(arg)==flag_use_file_input) THEN
        CALL GET_COMMAND_ARGUMENT(2, arg)
        CALL PARSE_JSON(arg, mpi, input_data)
        ALLOCATE(anomaly)
        CALL NO_ANOMALY(input_data, siga, anomaly)
        Nz=SIZE(siga, 1)
        Nx=SIZE(siga, 2)
        Ny=SIZE(siga, 3)
        Nshift=3
    ELSE

        READ(arg, *) Nx

        CALL GET_COMMAND_ARGUMENT(2, arg)
        READ(arg, *) Ny

        CALL GET_COMMAND_ARGUMENT(3, arg)
        READ(arg, *) Nz

        ALLOCATE(siga(Nz, Nx, Ny))
        Nshift=4
    ENDIF
    ALLOCATE(m_data%mask(Nz, Nx, Ny))

    CALL GET_COMMAND_ARGUMENT(Nshift, arg)
    READ(arg, *) m_data%sigma0

    CALL GET_COMMAND_ARGUMENT(Nshift+1, siga_nm)
    Lsig=LEN_TRIM(siga_nm)

    CALL GET_COMMAND_ARGUMENT(Nshift+2, fout_name)

    CALL INIT_WORK_WITH_HDF5()
    IF (N>=7) THEN
        CALL GET_COMMAND_ARGUMENT(Nshift+3, mask_nm)
        Lmask=LEN_TRIM(mask_nm)
        IF (TRIM(mask_nm)==flag_triv_mask) THEN
            mask_type=TRIVIAL_MASK
        ELSEIF (TRIM(mask_nm)==flag_voronoi_mask) THEN 
            mask_type=VORONOI_MASK
            Narg=Nshift+3
            CALL GET_INPUT_FOR_VORONOI_MASK(Narg, anomaly, X, Y, dx, dy, Nvr)
        ELSE
            mask_type=MASK_FROM_FILE
        ENDIF
    ELSE
        mask_type=TRIVIAL_MASK
    ENDIF

    fix_val=.FALSE.
    IF (Narg < N) THEN
        CALL GET_COMMAND_ARGUMENT(Narg, arg)
        IF (arg==flag_fix_val) THEN
            CALL GET_COMMAND_ARGUMENT(Narg+1, arg)
            READ(arg, *) sig_th
            fix_val=.TRUE.
        ENDIF
    ENDIF

    IF (TRIM(siga_nm)/="--layers") THEN
        CALL LOAD_SIGA(TRIM(siga_nm), siga)
    ENDIF

    IF (mask_type==MASK_FROM_FILE) THEN
        CALL LOAD_MASK(TRIM(mask_nm), m_data%mask)
    ELSEIF (mask_type==TRIVIAL_MASK) THEN
        CALL GENERATE_TRIIVAL_MASK(m_data%mask)
    ELSEIF (mask_type==VORONOI_MASK) THEN
        !CALL FIND_SHIFTS2(dx, dy, Nx, Ny, X, Y)
        CALL GENERATE_VORONOI_MASK(X, Y, dx, dy, m_data%mask, Nvr)
    ENDIF
    
    PRINT*, MINVAL(m_data%mask), MAXVAL(m_data%mask)
    IF (fix_val) THEN
        CALL FREEZE_VALUES_ABOVE_TH(siga, m_data%mask, sig_th)
        PRINT*, MINVAL(m_data%mask), MAXVAL(m_data%mask)
    ENDIF

    CALL CALCULATE_M_VALS(siga, m_data)
    CALL SAVE_MODEL_DATA(TRIM(fout_name), m_data, siga, mpi)
    CALL FINALIZE_WORK_WITH_HDF5()

    CALL LOGGER("MAALI")

CONTAINS 

    SUBROUTINE LOAD_SIGA(siga_nm, siga)
        CHARACTER(len=*), INTENT(IN) :: siga_nm
        REAL(DP), INTENT(INOUT) :: siga(:,:,:)
        INTEGER (HID_T) :: file_id
        INTEGER :: FT
        INTEGER :: U
        INTEGER :: IERROR
        CHARACTER(len=1024)::ERR_MSG

        FT=GET_FILE_TYPE(TRIM(siga_nm))
        SELECTCASE( FT)
            CASE(1)
                CALL LOGGER("According to the suffix conductivity is in the HDF5 format")
                CALL OPEN_FILE_RD(TRIM(siga_nm), file_id)
                CALL READ_ARRAY(file_id, "Conductivity", siga)
                CALL FINALIZE_WORK_WITH_FILE(file_id)
            CASE(2)
                CALL LOGGER("According to the suffix conductivity is in the GEMMIE binary format")
                CALL LOAD_ARRAY(TRIM(siga_nm), siga, IERROR, ERR_MSG)
            CASE(3)
                CALL LOGGER("According to the suffix conductivity is in the plain text format")
                U=OPEN_FOR_READ(TRIM(siga_nm))
                READ(U, *) siga
                CLOSE(U)
            CASE DEFAULT
                CALL LOGGER_ERROR("Unknown type for the file with conductivity")
                CALL LOGGER_ERROR("Have to stop")
                CALL FINALIZE_WORK_WITH_HDF5()
                CALL FINALIZE_GEMMIE()
                STOP 2
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE NO_ANOMALY(input_data, siga, anomaly)
        TYPE(FSON_VALUE), POINTER, INTENT(IN) :: input_data
        REAL(DP), ALLOCATABLE, INTENT(INOUT) :: siga(:,:,:)
        TYPE (CART_DOMAIN_SHAPE_TYPE), INTENT(OUT) :: anomaly
        TYPE (BACKGROUND_TYPE ) :: bkg

        CALL LOAD_CART_BKG_AND_ANOMALY(input_data, mpi, bkg,  anomaly)
        CALL GET_SIGA_FOR_AS_NO_ANOMALY(bkg, anomaly, siga)

    ENDSUBROUTINE

    SUBROUTINE LOAD_MASK(mask_nm, mask)
        CHARACTER(len=*), INTENT(IN) :: mask_nm
        INTEGER, INTENT(INOUT) :: mask(:,:,:)
        INTEGER (HID_T) :: file_id
        INTEGER :: FT
        INTEGER :: U
        INTEGER :: IERROR
        CHARACTER(len=1024)::ERR_MSG

        FT=GET_FILE_TYPE(TRIM(mask_nm))
        SELECTCASE( FT)
            CASE(1)
                CALL LOGGER("According to the suffix mask is in the HDF5 format")
                CALL OPEN_FILE_RD(TRIM(mask_nm), file_id, mpi)
                CALL READ_ARRAY(file_id, MASK_NAME, mask)
                CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
            CASE(2)
                CALL LOGGER("According to the suffix mask is in the GEMMIE binary format")
                CALL LOAD_ARRAY(TRIM(mask_nm), mask, IERROR, ERR_MSG)
            CASE(3)
                CALL LOGGER("According to suffix mask is in the plain text format")
                U=OPEN_FOR_READ(TRIM(mask_nm))
                READ(U, *) mask
                CLOSE(U)
            CASE DEFAULT
                CALL LOGGER_ERROR("Unknown type for the file with mask")
                CALL LOGGER_ERROR("Have to stop")
                CALL FINALIZE_WORK_WITH_HDF5()
                CALL FINALIZE_GEMMIE()
                STOP 2
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_M_VALS(siga, m_data)
        REAL(DP), INTENT(INOUT) :: siga(:,:,:)
        TYPE(MODEL_DOMAIN_TYPE), INTENT(INOUT) :: m_data
        IF (ALLOCATED(m_data%m)) DEALLOCATE(m_data%m) 
        L=MAXVAL(m_data%mask)
        ALLOCATE(m_data%m(1:L))
        CALL Calc_M_by_Sigma(siga, m_data%mask, m_data%sigma0, m_data%m)
        CALL Sigma_By_M(m_data, siga)
    ENDSUBROUTINE

    SUBROUTINE FREEZE_VALUES_ABOVE_TH(siga, mask, sig_th)
        REAL(DP), INTENT(IN) :: siga(:,:,:)
        INTEGER, INTENT(INOUT) :: mask(:,:,:)
        REAL(DP), INTENT(IN) :: sig_th
        INTEGER :: Iz, Ix, Iy
        DO Iy=1, SIZE(siga,3)
            DO Ix= 1, SIZE(siga, 2)
                DO Iz=1, SIZE(siga,1)
                    IF (siga(Iz, Ix, Iy)>sig_th) THEN
                        mask(Iz, Ix, Iy)=-1
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        CALL FINALIZE_MASK_FIX(mask)
    ENDSUBROUTINE


    FUNCTION GET_FILE_TYPE (fname) RESULT(RES)
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER :: RES
        INTEGER :: L
        RES=-1
        L=LEN_TRIM(fname)

        IF (fname(L-2:L)==".h5") THEN
            RES=1
        ELSEIF (fname(L-3:L)==".bin") THEN
            RES=2
        ELSEIF (fname(L-3:L)==".dat") THEN
            RES=3
        ELSE
            CALL LOGGER_ERROR("Unsupported suffix of file: "//TRIM(fname))
            CALL LOGGER_ERROR("Supported suffixes are: .h5, .bin, .dat")
        ENDIF
    ENDFUNCTION

    SUBROUTINE GET_INPUT_FOR_VORONOI_MASK(Nshift, anomaly, X, Y, dx, dy, Nvr)
        INTEGER, INTENT(INOUT) :: Nshift
        TYPE(CART_DOMAIN_SHAPE_TYPE), ALLOCATABLE, INTENT(IN) :: anomaly
        REAL(DP), ALLOCATABLE,  INTENT(OUT) ::X(:), Y(:)
        REAL(DP), INTENT(OUT) :: dx, dy
        INTEGER, INTENT(OUT) :: Nvr
        REAL(DP), ALLOCATABLE :: coords(:,:)
        REAL(DP) :: x0, y0
        CHARACTER(len=1024) ::str
        INTEGER :: Narg
        IF (ALLOCATED(anomaly)) THEN
            dx=anomaly%dx
            dy=anomaly%dy
            Nshift=Nshift+1
        ELSE
            CALL GET_COMMAND_ARGUMENT(Nshift +1, str)
            READ(str, *) dx
            CALL GET_COMMAND_ARGUMENT(Nshift +2, str)
            READ(str, *) dy
            Nshift=Nshift+3
        ENDIF
        CALL GET_COMMAND_ARGUMENT(Nshift , str)
        CALL GET_COORDS_FOR_ALL_STATIONS(TRIM(str), coords)
        ALLOCATE(X(SIZE(coords,2)), Y(SIZE(coords,2)))
        X=coords(1,:)
        Y=coords(2,:)
        Narg=COMMAND_ARGUMENT_COUNT()
        Nvr=1
        IF (ALLOCATED(anomaly)) THEN
            X=X+anomaly%X_origin
            Y=Y+anomaly%Y_origin
            IF (Narg>Nshift) THEN
                CALL GET_COMMAND_ARGUMENT(Nshift +1, str)
                READ(str, *) Nvr
                Nshift=Nshift+2
            ENDIF
        ELSEIF (Narg>Nshift+1) THEN
            CALL GET_COMMAND_ARGUMENT(Nshift +1, str)
            READ(str, *) x0
            CALL GET_COMMAND_ARGUMENT(Nshift +2, str)
            READ(str, *) y0
            X=X+x0
            Y=Y+y0
            IF (Narg>Nshift+2) THEN
                CALL GET_COMMAND_ARGUMENT(Nshift +3, str)
                READ(str, *) Nvr
                Nshift=Nshift+4
            ENDIF
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE FIND_SHIFTS(dx, dy, Nx, Ny, X, Y)
        REAL(DP), INTENT(IN) :: dx, dy
        INTEGER, INTENT(IN) :: Nx, Ny
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        INTEGER, PARAMETER :: Ndd=10
        INTEGER, PARAMETER :: L_shift=3
        REAL(DP) :: ddx, ddy
        REAL(DP) :: xs(Ndd), ys(Ndd)
        INTEGER :: I, J, Ix, Iy, NN
        INTEGER :: Ix_shift(L_shift), Iy_shift(L_shift)
        REAL(DP) :: x0(L_shift, Nx), y0(L_shift, Ny)
        REAL(DP) :: xc( Nx), yc( Ny)
        REAL(DP) :: R, R0
        REAL(DP) :: xs_res(L_shift), ys_res(L_shift)
        ddx=dx/Ndd
        ddy=dy/Ndd
        DO I=1, Ndd
            xs(I)=-dx/R_TWO+ddx/R_TWO +(I-1)*ddx
            ys(I)=-dy/R_TWO+ddy/R_TWO +(I-1)*ddy
        ENDDO

        DO I=1, Nx
            xc(I)=dx/R_TWO+(I-R_ONE)*dx
        ENDDO
        DO I=1, Ny
            yc(I)=dy/R_TWO+(I-R_ONE)*dy
        ENDDO
        NN=Ndd**L_shift
        R=HUGE(1)
        DO Ix=1, NN
            CALL LIN_IND_TO_ARR(Ix, Ndd, Ix_shift)
            DO J=1,L_shift
                x0(J,:)=xc+xs(Ix_shift(J))
            ENDDO
            DO Iy=1, NN
                CALL LIN_IND_TO_ARR(Iy, Ndd, Iy_shift)
                DO J=1,L_shift
                    y0(J,:)=yc+ys(Iy_shift(J))
                ENDDO       
               R0=GET_MAX_MIN_DIST2(X, Y, x0, y0)
               IF (R0<R)  THEN
                   R=R0
                   xs_res=xs(Ix_shift)
                   ys_res=ys(Iy_shift)
               ENDIF
            ENDDO
        ENDDO
        R=SQRT(R)
        PRINT*, R
        DO I=1, L_shift
            PRINT*, '{"X shift":', xs_res(I), ', "Y shift": ', ys_res(I), ' }, '
        ENDDO

    ENDSUBROUTINE
   
    PURE SUBROUTINE LIN_IND_TO_ARR(L, L_max, L_arr)
        INTEGER, INTENT(IN) :: L, L_max
        INTEGER, INTENT(INOUT) :: L_arr(:)
        INTEGER :: I, L1
        L1=L
        DO I=1, SIZE(L_arr)
            L_arr(I)=MODULO(L1, L_max)+1
            L1=L1/L_max
        ENDDO
    ENDSUBROUTINE


    PURE FUNCTION GET_MAX_MIN_DIST(X, Y, x0, y0) RESULT(RES)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: x0(:,:), y0(:,:)
        REAL(DP) :: RES
        INTEGER :: Ix0, Iy0, Ixy
        REAL(DP) :: R2
        R2=HUGE(R_ONE)
        RES=-R_ONE
        DO Ixy=1, SIZE(X)
            R2=HUGE(R_ONE)
            DO Ix0=1, SIZE(x0,2)
                DO Iy0=1, SIZE(y0,2)
                    CALL SET_MIN_ABS(R2, MINVAL( (X(Ixy)-x0(:,Ix0))**2+ (Y(Ixy)-y0(:, Iy0))**2))
                ENDDO
            ENDDO
            CALL SET_MAX_ABS(RES,R2)
        ENDDO
        RES=SQRT(RES)
    ENDFUNCTION

    PURE FUNCTION GET_MAX_MIN_DIST2(X, Y, x0, y0) RESULT(RES)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: x0(:,:), y0(:,:)
        REAL(DP) :: RES
        INTEGER ::  Ixy
        REAL(DP) :: R2
        REAL(DP) :: Lx(SIZE(x0,1)), Ly(SIZE(y0,1))
        R2=HUGE(R_ONE)
        RES=-R_ONE
        DO Ixy=1, SIZE(X)
            Lx=MIN_DIST_1D(X(Ixy), x0)
            Ly=MIN_DIST_1D(Y(Ixy), y0)
            R2=MINVAL( Lx**2+Ly**2)
            CALL SET_MAX_ABS(RES,R2)
        ENDDO
    ENDFUNCTION

    PURE FUNCTION MIN_DIST_1D(X, x0) RESULT(RES)
        REAL(DP), INTENT(IN) :: X
        REAL(DP), INTENT(IN) :: x0(:,:)
        REAL(DP) :: RES(SIZE(x0,1))
        INTEGER :: I
        DO I=1, SIZE(x0,1)
            RES(I)=MINVAL(ABS(x0(I,:)-X))
        ENDDO
    ENDFUNCTION


    PURE SUBROUTINE SET_MIN_ABS(X_min, X)
        REAL(DP), INTENT(INOUT) :: X_min
        REAL(DP), INTENT(IN) :: X
        X_min=MIN(X_min, X)
    ENDSUBROUTINE

    PURE SUBROUTINE SET_MAX_ABS(X_max, X)
        REAL(DP), INTENT(INOUT) :: X_max
        REAL(DP), INTENT(IN) :: X
        X_max=MAX(X_max, X)
    ENDSUBROUTINE

    SUBROUTINE FIND_SHIFTS2(dx, dy, Nx, Ny, X, Y)
        REAL(DP), INTENT(IN) :: dx, dy
        INTEGER, INTENT(IN) :: Nx, Ny
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        INTEGER, PARAMETER :: Ndd=20
        INTEGER, PARAMETER :: L_shift=3
        REAL(DP)  ::XX(SIZE(X)), YY(SIZE(Y))
        REAL(DP) :: ddx, ddy
        REAL(DP) :: xs(Ndd), ys(Ndd)
        INTEGER :: I, J, Ix, Iy, NN
        INTEGER :: Ix_shift(L_shift), Iy_shift(L_shift)
        REAL(DP) :: x0(L_shift), y0(L_shift)
        REAL(DP) :: R, R0
        REAL(DP) :: dxy2
        REAL(DP) :: xs_res(L_shift), ys_res(L_shift)
        CALL LOGGER("START")
        dxy2=dy**2/dx**2
        XX=X/dx
        YY=Y/dy
        XX=XX-FLOOR(XX);
        YY=YY-FLOOR(YY);
        ddx=R_ONE/Ndd
        ddy=R_ONE/Ndd
        DO I=1, Ndd
            xs(I)=R_HALF/Ndd +(I-1)*ddx
            ys(I)=R_HALF/Ndd +(I-1)*ddy
        ENDDO

        NN=Ndd**L_shift
        R=HUGE(1)
        DO Ix=1, NN
            CALL LIN_IND_TO_ARR(Ix, Ndd, Ix_shift)
            IF ( ANY( Ix_shift(2:)-Ix_shift(1:L_shift-1)<0)) CYCLE
            x0=xs(Ix_shift)
            DO Iy=1, NN
                CALL LIN_IND_TO_ARR(Iy, Ndd, Iy_shift)
                y0=ys(Iy_shift)
                R0=GET_MAX_MIN_DIST_U(XX, YY, x0, y0, dxy2)
               IF (R0<R)  THEN
                   R=R0
                   xs_res=xs(Ix_shift)*dx-dx/R_TWO
                   ys_res=ys(Iy_shift)*dy-dy/R_TWO
               ENDIF
            ENDDO
        ENDDO
        R=SQRT(R)*dx
        PRINT*, R
        DO I=1, L_shift
            PRINT*, '{"X shift":', xs_res(I), ', "Y shift": ', ys_res(I), ' }, '
        ENDDO
        CALL LOGGER("DONE")
    ENDSUBROUTINE
    PURE FUNCTION GET_MAX_MIN_DIST_U(X, Y, xs, ys, dxy2) RESULT(RES)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: xs(:), ys(:)
        REAL(DP), INTENT(IN) ::  dxy2
        REAL(DP) :: RES
        REAL(DP) :: wx(SIZE(xs)), wy(SIZE(ys)), r2
        INTEGER :: I
        RES=R_ZERO
        DO I=1, SIZE(X)
            wx=DIST2(X(I), xs)
            wy=DIST2(Y(I), ys)
            r2=MINVAL(wx+wy*dxy2)
            RES=MAX(RES, r2)
        ENDDO
    ENDFUNCTION

    PURE FUNCTION GET_MAX_MIN_DIST_U2(X, Y, xs, ys, dx2, dy2) RESULT(RES)
        REAL(DP), INTENT(IN) :: X(:), Y(:)
        REAL(DP), INTENT(IN) :: xs(:), ys(:)
        REAL(DP), INTENT(IN) :: dx2, dy2
        REAL(DP) :: RES
        REAL(DP) :: wx, wy, r2, S
        INTEGER :: I, J
        INTEGER, PARAMETER :: POW=2
        RES=R_ZERO
        DO I=1, SIZE(X)
            wx=X(I)-xs(1)
            wx=wx-NINT(wx)
            wy=Y(I)-ys(1)
            wy=wy-NINT(wy)
            r2=wx**2*dx2+wy**2*dy2
            r2=r2**POW
            S=r2
            DO J=2, SIZE(xs)
                wx=X(I)-xs(J)
                wx=wx-NINT(wx)
                wy=Y(I)-ys(J)
                wy=wy-NINT(wy)
                r2=wx**2*dx2+wy**2*dy2
                r2=r2**POW
                S=(r2*S)/(r2+S)
            ENDDO
            RES=RES+S**POW
        ENDDO
    ENDFUNCTION
    ELEMENTAL FUNCTION DIST2(x,y) RESULT(RES)
        REAL(DP), INTENT(IN) :: x, y
        REAL(DP) :: RES
        REAL(DP) ::d, x1,x2,x3
        d=x-y
        x2=d**2
        x1=(d+R_ONE)**2
        x3=(d-R_ONE)**2
        RES=MIN(x1,x2,x3)
    ENDFUNCTION
ENDPROGRAM
