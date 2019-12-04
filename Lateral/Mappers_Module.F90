MODULE  MAPPERS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE MODIFIED_FUNCTIONS_MODULE

    USE Lateral_Integration_Utilities
    USE MPI_UTILITIES_MODULE
    IMPLICIT NONE
    INTERFACE COS_DIST_2_SIN
        MODULE PROCEDURE COS_DIST_2_SIN_SC
        MODULE PROCEDURE COS_DIST_2_SIN_VEC
    ENDINTERFACE
    REAL(DP), PUBLIC, PARAMETER:: GAMMA_CHANGE_DEG=60!R_TWO*ASIN(X_CHANGE)/PI*180.0_DP
    REAL(DP), PUBLIC, PARAMETER::X_CHANGE=SIN(GAMMA_CHANGE_DEG/180.0_DP*PI/R_TWO)
    REAL(DP), PUBLIC, PARAMETER::Y_CHANGE=R_ONE-R_TWO*X_CHANGE**2

    REAL(DP), PARAMETER :: QUADRATURE_SWITCHES(0:5)=[-R_ONE, 0.01_DP, 0.036_DP,&
        0.08_DP, 0.14_DP, 2.0_DP]

    TYPE LOCAL_MAPPER
#ifdef naive
        INTEGER(C_INT16_T), ALLOCATABLE :: int_kind(:,:,:,:)
#else
        INTEGER(C_INT16_T), ALLOCATABLE :: int_kind(:,:,:)
#endif
        INTEGER :: counters(1:SIZE(QUADRATURE_SWITCHES))=0
    ENDTYPE

    !#define old_mapper
    TYPE TABLE_STRUCTURE
        TYPE(LOCAL_MAPPER) :: L_MAP
        INTEGER, ALLOCATABLE :: MAPPER(:,:,:)
        REAL(DP) :: g(2)
        REAL(DP) :: lg(2)
        REAL(DP) :: X_CHANGE=X_CHANGE
        REAL(DP) :: min_x0, max_x, min_y1, min_y2, max_y
        REAL(DP) :: min_y0
        REAL(DP) :: min_step_y1
        INTEGER  :: N_corr
        REAL(DP) :: x_corr 
        INTEGER :: My
        INTEGER :: Nx, Ny0, Ny1, Ny2
        INTEGER ::  Ly1, Ly2
        REAL(DP), ALLOCATABLE :: Y0(:), Y1(:), Y2(:)
#ifdef old_mapper
        REAL(DP), ALLOCATABLE :: dist(:,:,:)
#else
#ifdef naive
        REAL(DP), ALLOCATABLE :: dist(:,:,:,:)
#else
        REAL(DP), ALLOCATABLE :: dist(:,:,:)
#endif
#endif
        INTEGER :: N
        INTEGER :: N_int0(2)
        INTEGER :: N_int1(2)
        INTEGER :: N_int2(2)
        REAL(DP), ALLOCATABLE :: C_Y0(:,:,:), C_Y1(:,:,:), C_Y2(:,:,:)
        !coefficients to transfrom series to function
    ENDTYPE
CONTAINS

    SUBROUTINE PREPARE_MAPPER(GRID, DISTANCES,  TABLE,  counts) 
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        REAL(DP), INTENT(IN) :: DISTANCES(2,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        TYPE(TABLE_STRUCTURE), INTENT(INOUT) :: TABLE
        INTEGER,INTENT(OUT) :: counts(3)
        INTEGER  :: Iphi,Itheta_r,Itheta_s
        REAL(DP) :: M(2), Q(2)
        INTEGER :: II(2)
        counts=0
        TABLE%max_x=TABLE%X_CHANGE
        DO Iphi=1,GRID%Nphi
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1,GRID%Ntheta
                    M=DISTANCES(:,Itheta_s,Itheta_r,Iphi)
                    IF (MINVAL(M)>Y_CHANGE) THEN 
                        Q=R_ZERO
                    ELSE
                        Q=SQRT((R_ONE-M)/R_TWO)
                    ENDIF
                    IF (MINVAL(Q)>TABLE%X_CHANGE) THEN
                        II=GET_POSITION_LOG_DIST_ALL(Q, TABLE)
                        IF (II(1)==II(2) .OR. II(1)==TABLE%Ny1-1) THEN
                            TABLE%MAPPER(Itheta_s,Itheta_r,Iphi)=II(1)+1
                            counts(2)=counts(2)+1
                        ELSEIF (ABS(II(1)-II(2))==1 ) THEN
                            TABLE%MAPPER(Itheta_s,Itheta_r,Iphi)=-(II(1)+1)
                            counts(3)=counts(3)+1
                        ELSE
                            PRINT*,"ERROR!!", Iphi, Itheta_r, Itheta_s, II, M
                            PRINT*, R_TWO*RAD2DEG(ASIN(Q))
                            STOP 10
                        ENDIF
                    ELSE
                        TABLE%MAPPER(Itheta_s,Itheta_r,Iphi)=0
                        TABLE%max_x=MAX(TABLE%max_x, MAXVAL(Q))
                        counts(1)=counts(1)+1
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE OBTAIN_DISTANCES(GRID, DISTANCES, D_MAX) 
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        REAL(DP), INTENT(OUT) :: DISTANCES(2,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        REAL(DP), INTENT(OUT) :: D_max
        INTEGER  :: Iphi,Itheta_r,Itheta_s
        REAL(DP) :: M(2) ,D
        D_max=R_TWO
        DO Iphi=0,GRID%Nphi-1
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1,GRID%Ntheta
                    M=MINMAX_COS(GRID,Iphi,Itheta_r,Itheta_s)
                    DISTANCES(:,Itheta_s, Itheta_r, Iphi+1)=M
                    IF (M(2) <=Y_CHANGE .AND. MINVAL(M)>=0 ) THEN
                        D=COS_DIST(M)
                        D_MAX=MIN(D_MAX,D)
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

#ifndef old_mapper
    SUBROUTINE PREPARE_DISTRIBUTED_MAPPER(GRID, TABLE, mpi_pos) 
        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID
        TYPE(TABLE_STRUCTURE), INTENT(INOUT) :: TABLE
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        INTEGER  :: Iphi, Itheta_r, Itheta_s, Itheta2
        INTEGER  :: I, J
        REAL(DP) :: M(2) , D, D_min, max_x
        D_min=R_TWO
        TABLE%max_x=TABLE%X_CHANGE

#ifdef naive
        ALLOCATE(TABLE%DIST(2, GRID%Ntheta_loc(1): GRID%Ntheta_loc(2),&
            GRID%Ntheta, GRID%Nphi_loc))
        DO Iphi=1, GRID%Nphi
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=GRID%Ntheta_loc(1), GRID%Ntheta_loc(2)
#else
        ALLOCATE(TABLE%DIST(2, 1:GRID%Ntheta2,&
             GRID%Nphi_loc(1):GRID%Nphi_loc(2)))
        DO Iphi=GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                DO Itheta_s=1, GRID%Ntheta
                    DO Itheta_r=1, Itheta_s
                        Itheta2=Itheta_r+(Itheta_s*(Itheta_s-1))/2
#endif
                    M=MINMAX_COS(GRID, Iphi - 1, Itheta_r, Itheta_s)
                    IF (M(2) <=Y_CHANGE .AND. MINVAL(M)>=0 ) THEN
                        D=COS_DIST(M)
                        D_min=MIN(D_min, D)
                    ENDIF
                    M(1)=COS_DIST_2_SIN(M(1))
                    M(2)=COS_DIST_2_SIN(M(2))
#ifdef naive
                    TABLE%DIST(:,Itheta_s,Itheta_r,Iphi)=M
#else
                    TABLE%DIST(:,Itheta2, Iphi)=M
#endif
                    IF (M(1)<=TABLE%X_CHANGE) THEN
                        TABLE%max_x=MAX(TABLE%max_x, M(2))
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        CALL GET_MIN(D_min, mpi_pos%comm)
        CALL GET_MAX(TABLE%max_x, mpi_pos%comm)
        TABLE%min_step_y1=GET_SIN_STEP(D_min)

        TABLE%min_y1=TABLE%X_CHANGE
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_DISTRIBUTED_MAPPER(GRID, TABLE, mpi_pos) 
        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID
        TYPE(TABLE_STRUCTURE), INTENT(INOUT) :: TABLE
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        INTEGER  :: Iphi, Itheta_r, Itheta_s, Itheta2
        INTEGER  ::  I, J, II(2)
        REAL(DP) :: M(2) 
        INTEGER :: N_num_group(1:6), group_pos(1:6), group_shift(1:6)
        INTEGER :: group_distrib(1:6, 0:mpi_pos%comm_size-1)
        INTEGER(C_INT64_T), ALLOCATABLE :: cells(:)
        PRINT*, mpi_pos%me, TABLE%max_x
        N_num_group=0
#ifdef naive
        ALLOCATE(TABLE%L_MAP%int_kind(2, GRID%Ntheta_loc(1): GRID%Ntheta_loc(2),&
            GRID%Ntheta, GRID%Nphi))
        DO Iphi=1, GRID%Nphi
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=GRID%Ntheta_loc(1), GRID%Ntheta_loc(2)
                        M= TABLE%DIST(:,Itheta_s,Itheta_r,Iphi)
#else
        ALLOCATE(TABLE%L_MAP%int_kind(2, 1: GRID%Ntheta2,&
             GRID%Nphi_loc(1):GRID%Nphi_loc(2)))
        DO Iphi=GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                DO Itheta_s=1, GRID%Ntheta
                    DO Itheta_r=1, Itheta_s
                        Itheta2=Itheta_r+(Itheta_s*(Itheta_s-1))/2
                        M=TABLE%DIST(:, Itheta2, Iphi)
#endif
                    IF (M(1)>TABLE%X_CHANGE) THEN
                        II=GET_POSITION_LOG_DIST_ALL(M, TABLE)
                        IF (II(1)==II(2) .OR. II(1)==TABLE%Ny1-1) THEN
#ifdef naive
                            TABLE%L_MAP%int_kind(2,Itheta_s,Itheta_r,Iphi)=II(1)+1
                            TABLE%L_MAP%int_kind(1,Itheta_s,Itheta_r,Iphi)=1
#else
                            TABLE%L_MAP%int_kind(2, Itheta2, Iphi)=II(1)+1
                            TABLE%L_MAP%int_kind(1, Itheta2, Iphi)=1
#endif
                        ELSEIF (ABS(II(1)-II(2))==1 ) THEN
#ifdef naive
                            TABLE%L_MAP%int_kind(2,Itheta_s,Itheta_r,Iphi)=II(1)+1
                            TABLE%L_MAP%int_kind(1,Itheta_s,Itheta_r,Iphi)=2
#else
                            TABLE%L_MAP%int_kind(2, Itheta2, Iphi)=II(1)+1
                            TABLE%L_MAP%int_kind(1, Itheta2, Iphi)=2
#endif
                        ELSE
                            PRINT*,"ERROR!!", Iphi, Itheta_r, Itheta_s, II, M
                            PRINT*, R_TWO*RAD2DEG(ASIN(M))
                            STOP 10
                        ENDIF
                        TABLE%L_MAP%counters(SIZE(QUADRATURE_SWITCHES))=&
                            TABLE%L_MAP%counters(SIZE(QUADRATURE_SWITCHES))+1
                    ELSE
                        I=CHOOSE_QUADRATURE_ORDER(M(1))
                        TABLE%L_MAP%counters(I)=&
                            TABLE%L_MAP%counters(I)+1
#ifdef naive
                        TABLE%L_MAP%int_kind(2,Itheta_s,Itheta_r,Iphi)=I
                        TABLE%L_MAP%int_kind(1,Itheta_s,Itheta_r,Iphi)=0
#else
                        TABLE%L_MAP%int_kind(2, Itheta2, Iphi)=I
                        TABLE%L_MAP%int_kind(1, Itheta2, Iphi)=0
#endif
                    ENDIF
                ENDDO
            ENDDO
        ENDDO
        DEALLOCATE(TABLE%DIST)
        PRINT*, mpi_pos%me, TABLE%L_MAP%counters, SUM(TABLE%L_MAP%counters)
    CONTAINS

        FUNCTION CHOOSE_QUADRATURE_ORDER(d) RESULT(RES)
            REAL(DP),INTENT(IN)::d
            INTEGER::RES
            INTEGER::RES1
        !    RES1=MINLOC(DIM(QUADRATURE_SWITCHES, d), 1, BACK=.TRUE.)
            RES=MAXLOC(-DIM(d, QUADRATURE_SWITCHES), 1)-1
            
        !    IF (RES /= RES1 ) THEN
        !        PRINT*, RES, RES1
        !        PRINT*, d
        !        STOP
        !    ENDIF
        ENDFUNCTION
    ENDSUBROUTINE


    SUBROUTINE PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi_pos, Ikind, cells, shifts )
        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        INTEGER, INTENT(IN) :: Ikind(2)
        INTEGER(C_INT64_T), ALLOCATABLE, INTENT(OUT) :: cells(:)

        INTEGER, INTENT(OUT), OPTIONAL ::shifts(0: mpi_pos%comm_size)
        INTEGER(C_INT64_T), ALLOCATABLE :: cells_loc(:)

        INTEGER:: Iphi, Itheta_s, Itheta_r, KK, Itheta2
        INTEGER  ::  I_int(2), int_kind2(2)

        INTEGER :: check(5)

        IF (ALLOCATED(cells_loc)) DEALLOCATE(cells_loc)
        IF (Ikind(1)==0 ) THEN 
            ALLOCATE(cells_loc(TABLE%L_MAP%counters(Ikind(2))))
        ELSE
            ALLOCATE(cells_loc(TABLE%L_MAP%counters(SIZE(TABLE%L_MAP%counters))))
        ENDIF

        KK=0
        ASSOCIATE(int_kind=>TABLE%L_MAP%int_kind)
#ifdef naive
            DO Iphi=1,GRID%Nphi
                DO Itheta_r=1,GRID%Ntheta
                    DO Itheta_s=GRID%Ntheta_loc(1), GRID%Ntheta_loc(2)
                        int_kind2=INT(int_kind(:, Itheta_s,&
                            Itheta_r, Iphi))
#else
            DO Iphi=GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                    DO Itheta_s=1, GRID%Ntheta
                        DO Itheta_r=1, Itheta_s
                            Itheta2=Itheta_r+(Itheta_s*(Itheta_s-1))/2
                        int_kind2=INT(int_kind(:, Itheta2, Iphi))
#endif
                        IF ( (Ikind (1) == 0  .AND. ALL( int_kind2 == Ikind) )  .OR. &
                            (Ikind(1) > 0 .AND. int_kind2(1)>0) ) THEN
                            KK=KK+1
                            cells_loc(KK)=PACK_CELL_DATA_TO_INT_64(GRID, Iphi, Itheta_s, Itheta_r, &
                                & int_kind2(1), int_kind2(2))

                        ENDIF  

                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE

        IF (PRESENT(shifts) ) THEN 
            CALL REDISTRIBUTE_TO_QUASI_UNIFORM(cells_loc, SIZE(cells_loc), mpi_pos, cells, shifts)
        ELSE
            CALL REDISTRIBUTE_TO_QUASI_UNIFORM(cells_loc, SIZE(cells_loc), mpi_pos, cells)
        ENDIF


    ENDSUBROUTINE   

    SUBROUTINE PROCESS_OUTPUT_OF_INTEGRATION(GRID, TABLE, mpi_pos, &
            &Ikind, tensors_in, shifts, G )
        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        INTEGER, INTENT(IN) :: Ikind(2)
        COMPLEX(DP), INTENT(IN) :: tensors_in(:,:)
        INTEGER, INTENT(IN) ::shifts(0: mpi_pos%comm_size)
#ifdef naive
        COMPLEX(DP), INTENT(INOUT) :: G(6, GRID%Ntheta, GRID%Ntheta, GRID%Nphi)
#else
        COMPLEX(DP), INTENT(INOUT) :: G(6, GRID%Ntheta, GRID%Ntheta, GRID%Nphi)
#endif

        INTEGER:: Iphi, Itheta_s, Itheta_r, KK, Itheta2
        INTEGER  :: Itheta_s_lim(2), I_int(2), int_kind2(2)

#ifdef naive
        COMPLEX(DP) :: tensors_out(6, shifts(mpi_pos%me+1)-shifts(mpi_pos%me))
#else
        COMPLEX(DP) :: tensors_out(9, shifts(mpi_pos%me+1)-shifts(mpi_pos%me))
#endif
        CALL REDISTRIBUTE_FROM_QUASI_UNIFORM( tensors_in, &
            & shifts, mpi_pos, tensors_out)

        KK=0
        ASSOCIATE(int_kind=>TABLE%L_MAP%int_kind)
#ifdef naive
            DO Iphi=1,GRID%Nphi
                DO Itheta_r=1,GRID%Ntheta
                    DO Itheta_s=GRID%Ntheta_loc(1), GRID%Ntheta_loc(2)
                        int_kind2=INT(int_kind(:, Itheta_s,&
                            Itheta_r, Iphi))
#else
            DO Iphi=GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                    DO Itheta_s=1, GRID%Ntheta
                        DO Itheta_r=1, Itheta_s
                            Itheta2=Itheta_r+(Itheta_s*(Itheta_s-1))/2
                            int_kind2=INT(int_kind(:, Itheta2, Iphi))
#endif
                        IF ( (Ikind (1) == 0  .AND. ALL( int_kind2 == Ikind) )  .OR. &
                            (Ikind(1) > 0 .AND. int_kind2(1) > 0) ) THEN
                            KK=KK+1
#ifdef naive
                            G(:, Itheta_s, Itheta_r, Iphi) = tensors_out(:, KK)
#else
                            G(1:6, Itheta_r, Itheta_s, Iphi) = tensors_out(1:6, KK)
                            G([1,2,6], Itheta_s, Itheta_r, Iphi) = &
                                        tensors_out([1,2,6], KK)
                            G(3:5, Itheta_s, Itheta_r, Iphi) = &
                                        tensors_out(7:9, KK)
#endif
                        ENDIF   
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE


    ENDSUBROUTINE     
#endif
    FUNCTION MINMAX_COS(GRID,Iphi,Itheta_r,Itheta_s) RESULT(RES)
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        INTEGER,INTENT(IN)::Iphi,Itheta_r,Itheta_s
        REAL(DP)::RES(2)
        REAL(DP)::TMP(0:1,0:1)
        INTEGER::Is,Ir,I
        I=MAX(0,Iphi-1)
        DO Ir=0,1
            DO Is=0,1
                TMP(Is,Ir)=GRID%CosTheta(Itheta_r-Ir)*GRID%CosTheta(Itheta_s-Is)+&
                    GRID%SinTheta(Itheta_r-Ir)*GRID%SinTheta(Itheta_s-Is)*&
                    GRID%CosPhi(I)

            ENDDO
        ENDDO
        RES(1)=MAXVAL(TMP)
        DO Ir=0,1
            DO Is=0,1
                TMP(Is,Ir)=GRID%CosTheta(Itheta_r-Ir)*GRID%CosTheta(Itheta_s-Is)+&
                    GRID%SinTheta(Itheta_r-Ir)*GRID%SinTheta(Itheta_s-Is)*&
                    GRID%CosPhi(Iphi+1)
            ENDDO
        ENDDO
        RES(2)=MINVAL(TMP)
    ENDFUNCTION

    FUNCTION COS_DIST(M) RESULT(RES)
        REAL(DP), INTENT(IN) ::M(2)
        REAL(DP) ::RES
        RES=PRODUCT(M)+PRODUCT(SQRT(R_ONE-M**2))
    ENDFUNCTION

    FUNCTION COS_DIST_2_SIN_VEC(DIST) RESULT(RES)
        REAL(DP), INTENT(IN):: DIST(:,:,:,:)
        REAL(DP) :: RES(SIZE(DIST,2),SIZE(DIST,3), SIZE(DIST,4))
        RES=DIST(1,:,:,:)
        RES=DIM(R_ONE,RES)/R_TWO
        WHERE (RES>EPSILON(R_ONE))
            RES=SQRT(RES)
        ELSEWHERE
            RES=R_ZERO
        ENDWHERE
    ENDFUNCTION

    FUNCTION COS_DIST_2_SIN_SC(d) RESULT(RES)
        REAL(DP), INTENT(IN):: d
        REAL(DP) :: RES
        RES=DIM(R_ONE, d)/R_TWO
        IF (RES > EPSILON(R_ONE)) THEN
            RES=SQRT(RES)
        ELSE
            RES=R_ZERO
        ENDIF
    ENDFUNCTION

    FUNCTION GET_POSITION_LOG_DIST_ALL(x,TABLE) RESULT(RES)
        REAL(DP), INTENT(IN) :: x(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER ::RES(SIZE(x))
        WHERE(x<TABLE%min_y1)
            RES=GET_POSITION_LOG_DIST(x,TABLE%min_y0,TABLE%g(1), TABLE%lg(1))
        ELSEWHERE
            RES=GET_POSITION_LOG_DIST(x-TABLE%min_y1,TABLE%min_step_y1, TABLE%g(2), TABLE%lg(2))
        ENDWHERE
    ENDFUNCTION



    FUNCTION GET_SIN_STEP(d) RESULT(RES)
        REAL(DP), INTENT(IN)::d
        REAL(DP) ::RES
        RES=SQRT(R_TWO)*SQRT(R_ONE-d)
    ENDFUNCTION

    PURE FUNCTION GET_POSITION_LOG_DIST(x, x0,  q, log_q) RESULT(RES)
        REAL(DP),INTENT(IN)::x(:), x0,  q, log_q 
        INTEGER::RES(SIZE(x))
        REAL(DP)::a(SIZE(x))
        a=x*(q-R_ONE)/x0+R_ONE
        RES=FLOOR((LOG(a)/log_q))
    ENDFUNCTION
END MODULE  MAPPERS_MODULE
