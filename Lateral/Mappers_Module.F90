MODULE  MAPPERS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE MODIFIED_FUNCTIONS_MODULE

    USE Lateral_Integration_Utilities
    USE MPI_UTILITIES_MODULE

    USE TIMER_MODULE
    IMPLICIT NONE
    PRIVATE 
    INTERFACE COS_DIST_2_SIN
        MODULE PROCEDURE COS_DIST_2_SIN_SC
    ENDINTERFACE

    REAL(DP), PARAMETER :: MIN_ANGLE_DIST_DEG=0.25_DP
    REAL(DP), PARAMETER :: MIN_DIST_SIN=SIN(MIN_ANGLE_DIST_DEG/360.0_DP*PI)
    INTEGER, PUBLIC, PARAMETER:: CHUNK_SIZE_SCALE = 30
    INTEGER, PARAMETER  :: N_QS=5
    REAL(DP), PUBLIC, PARAMETER :: POL_CRITERIA=1.0_DP!0.5_DP

    TYPE LOCAL_MAPPER
        INTEGER(C_INT16_T), ALLOCATABLE:: int_kind(:,:)
        INTEGER(C_INT16_T), ALLOCATABLE:: coords(:,:) !coords([Iphi, Itheta_s, Itheta_r, Ikind],Ngrid_loc)
        INTEGER, ALLOCATABLE :: kind_shifts(:)
        !INTEGER:: counters(1:N_QS)=0
        INTEGER, ALLOCATABLE :: counters(:)
        INTEGER:: max_chunk_size = -1
    ENDTYPE

    TYPE TABLE_STRUCTURE
        TYPE(LOCAL_MAPPER):: L_MAP
        !INTEGER, ALLOCATABLE:: MAPPER(:,:,:)
        REAL(DP):: g!(1)
        REAL(DP):: lg!(1)
        REAL(DP):: max_x
        REAL(DP):: min_y0
        REAL(DP):: min_step_y1=-R_ONE
        REAL(DP):: min_pol_dist=R_TWO
        REAL(DP):: min_pol_diam=R_TWO
        REAL(DP) :: max_cell_diam
        INTEGER ::  Ny=-1
        REAL(DP), ALLOCATABLE:: Y(:)
        REAL(DP), ALLOCATABLE:: Y22(:)
        REAL(DP), ALLOCATABLE:: alpha(:)
        REAL(DP), ALLOCATABLE:: dist(:,:,:)
       ! INTEGER:: N
        INTEGER:: N_int0(2)
    ENDTYPE

    TYPE(TIMER_COUNTER), PUBLIC :: T_UNPACK(2)

    PUBLIC:: TABLE_STRUCTURE,  LOCAL_MAPPER
    PUBLIC:: PREPARE_DISTRIBUTED_MAPPER, FINALIZE_DISTRIBUTED_MAPPER
    PUBLIC:: FINALIZE_DISTRIBUTED_MAPPER_A2A
    PUBLIC:: FINALIZE_DISTRIBUTED_MAPPER_S2O

    PUBLIC:: SET_MAX_CHUNK_SIZE
    PUBLIC:: PREPARE_INPUT_FOR_INTEGRATION
    PUBLIC:: PREPARE_INPUT_FOR_INTEGRATION_2
    PUBLIC:: REPACK_OUTPUT_OF_DOUBLE_INTEGRATION
    PUBLIC:: REPACK_OUTPUT_OF_DOUBLE_INTEGRATION_2
    PUBLIC:: REPACK_OUTPUT_OF_SINGLE_INTEGRATION

    PUBLIC:: DEG2RAD
CONTAINS


   SUBROUTINE PREPARE_DISTRIBUTED_MAPPER(GRID, TABLE, mpi) 
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        TYPE(TABLE_STRUCTURE), INTENT(INOUT):: TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER  :: Iphi, Itheta_r, Itheta_s, Itheta2
        REAL(DP):: M(2),  D_min, D_max
        D_min = R_TWO
        D_max = R_TWO
        TABLE%max_x = MIN_DIST_SIN 
        TABLE%max_cell_diam=SQRT(GRID%dphi**2+MAXVAL(GRID%dtheta)**2)

        IF (GRID%Nphi_loc(1) <= GRID%Nphi_loc(2)) THEN
            ALLOCATE(TABLE%DIST(2, 1:GRID%Ntheta2, &
                GRID%Nphi_loc(1):GRID%Nphi_loc(2) ))
            IF (GRID%Ntheta_obs<0) THEN
                DO Iphi = GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                    DO Itheta_s = 1, GRID%Ntheta
                        DO Itheta_r = 1, Itheta_s
                            Itheta2 = Itheta_r+(Itheta_s*(Itheta_s-1))/2
                            M = MINMAX_COS_CELL_CELL(GRID, Iphi-1, Itheta_r, Itheta_s)
                            CALL UPDATE_DISTANCES(M, Itheta2, Iphi, TABLE,  D_max, D_min)
                        ENDDO
                    ENDDO
                ENDDO
            ELSE
                DO Iphi = GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                    DO Itheta_s = 1, GRID%Ntheta
                        DO Itheta_r = 1, GRID%Ntheta_obs
                            Itheta2 = Itheta_r+(GRID%Ntheta_obs*(Itheta_s-1))
                            M = MINMAX_COS_CELL_SITE(GRID, Iphi-1, Itheta_r, Itheta_s)
                            CALL UPDATE_DISTANCES(M, Itheta2, Iphi, TABLE,  D_max, D_min)
                        ENDDO
                    ENDDO
                ENDDO
            ENDIF
        ENDIF
        CALL FINALIZE_DISTANCES(D_min,  mpi, TABLE)
    ENDSUBROUTINE

   PURE SUBROUTINE  UPDATE_DISTANCES(M, Itheta, Iphi, TABLE,  D_max, D_min)
        REAL(DP), INTENT(IN) :: M(2)
        INTEGER, INTENT(IN) :: Itheta, Iphi
        TYPE(TABLE_STRUCTURE), INTENT(INOUT):: TABLE
        REAL(DP), INTENT(INOUT) :: D_max, D_min
        REAL(DP) :: D, M1(2)

        D_max = MIN(D_max, M(1), M(2))
        IF ( MINVAL(M)>=0 ) THEN
            D = COS_DIST(M)
            D_min = MIN(D_min, D)
        ENDIF

        M1(1)=COS_DIST_2_SIN(M(1))
        M1(2)=COS_DIST_2_SIN(M(2))
        TABLE%DIST(:,Itheta, Iphi)=M1
        TABLE%max_x = MAX(TABLE%max_x, M1(2))
    ENDSUBROUTINE

    FUNCTION FIND_POLY_SUITABLE_MIN_DIST(TABLE) RESULT(RES)
        TYPE(TABLE_STRUCTURE), INTENT(INOUT):: TABLE
        REAL(DP) :: RES(2)
        INTEGER:: Itheta, Iphi, K
        REAL(DP) :: d
        RES=R_TWO
        K=0
        DO Iphi=LBOUND(TABLE%dist,3), UBOUND(TABLE%DIST, 3)
            DO Itheta=LBOUND(TABLE%dist,2), UBOUND(TABLE%DIST,2)
                d=MIN(TABLE%max_cell_diam,&
                    ASIN(TABLE%DIST(2, Itheta, Iphi))-ASIN(TABLE%DIST(1, Itheta, Iphi)))
                IF ( d < ASIN(TABLE%DIST(1, Itheta, Iphi))*POL_CRITERIA)  THEN
                    RES(1)=MIN(RES(1), TABLE%DIST(1, Itheta, Iphi))
                    RES(2)=MIN(RES(2), d)
                ELSE
                    K=K+1
                ENDIF
            ENDDO
        ENDDO
        PRINT*, "KK", K
    ENDFUNCTION

    SUBROUTINE FINALIZE_DISTANCES(D_min, mpi, TABLE)
        REAL(DP), INTENT(INOUT) :: D_min 
        TYPE(TABLE_STRUCTURE), INTENT(INOUT):: TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        REAL(DP), PARAMETER :: MAGICK_SCALE=0.1_DP
        REAL(DP) :: pol_min_dist(2)

        !pol_min_dist=FIND_POLY_SUITABLE_MIN_DIST(TABLE)
        !CALL GET_MIN(pol_min_dist(1), mpi%comm)
        !CALL GET_MIN(pol_min_dist(2), mpi%comm)
        !TABLE%min_pol_dist=ASIN(pol_min_dist(1))*R_TWO
        !TABLE%min_pol_diam=ASIN(pol_min_dist(2))*R_TWO
        CALL GET_MIN(D_min, mpi%comm)

        CALL GET_MAX(TABLE%max_x, mpi%comm)
        IF (D_min < R_ONE ) THEN
            TABLE%min_step_y1 = GET_SIN_STEP(D_min)
        ELSE
            TABLE%min_step_y1 = TABLE%max_x *MAGICK_SCALE
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE FINALIZE_DISTRIBUTED_MAPPER_A2A(GRID, QS, TABLE)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        REAL(DP), INTENT(IN) :: QS(0:)
        TYPE(TABLE_STRUCTURE), INTENT(INOUT):: TABLE
        CALL FINALIZE_DISTRIBUTED_MAPPER(GRID, QS, TABLE) 
        CALL PACK_CELLS_WRT_KIND(GRID, TABLE%L_MAP)
        DEALLOCATE(TABLE%L_MAP%int_kind)
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_DISTRIBUTED_MAPPER_S2O(GRID, QS, TABLE, N_theta_loc)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        REAL(DP), INTENT(IN) :: QS(0:)
        TYPE(TABLE_STRUCTURE), INTENT(INOUT):: TABLE
        INTEGER, INTENT(IN) :: N_theta_loc(2)

        IF (ALLOCATED(TABLE%DIST)) THEN
            CALL FINALIZE_DISTRIBUTED_MAPPER(GRID, QS, TABLE)
        ENDIF 

        CALL PACK_CELLS_WRT_KIND2(GRID, TABLE%L_MAP, N_theta_loc)
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_DISTRIBUTED_MAPPER(GRID, QS, TABLE) 
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        REAL(DP), INTENT(IN) :: QS(0:)
        TYPE(TABLE_STRUCTURE), INTENT(INOUT):: TABLE
        INTEGER  :: Iphi, Itheta_r, Itheta_s, Itheta2
        REAL(DP):: M(2) 
        INTEGER:: KK
       KK=0 
        IF (ALLOCATED(TABLE%L_MAP%counters)) DEALLOCATE(TABLE%L_MAP%counters)
        IF (ALLOCATED(TABLE%L_MAP%int_kind)) DEALLOCATE(TABLE%L_MAP%int_kind)
        ALLOCATE(TABLE%L_MAP%counters(SIZE(QS)))
        TABLE%L_MAP%counters=0
        IF (GRID%Nphi_loc(1) <= GRID%Nphi_loc(2)) THEN
            ALLOCATE(TABLE%L_MAP%int_kind( 1: GRID%Ntheta2, &
                GRID%Nphi_loc(1):GRID%Nphi_loc(2)))
            DO Iphi = GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                Itheta2=0
                DO Itheta_s = 1, GRID%Ntheta
                    DO Itheta_r = 1, GET_NTHETA_R_MAX(GRID, Itheta_s)
                        Itheta2 = Itheta2+1
                        M = TABLE%DIST(:, Itheta2, Iphi)
                        CALL SET_KIND_BY_DIST2(M, Itheta2, Iphi, QS, TABLE)
                        KK=KK+1
                    ENDDO
                ENDDO
            ENDDO
            DEALLOCATE(TABLE%DIST)
        ENDIF
        
    ENDSUBROUTINE

    SUBROUTINE PACK_CELLS_WRT_KIND(GRID, L_MAP)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        TYPE(LOCAL_MAPPER), INTENT(INOUT):: L_MAP
        INTEGER :: II(SIZE(L_MAP%counters))
        INTEGER :: I
        INTEGER  :: Iphi, Itheta_r, Itheta_s, Itheta2
        INTEGER :: I_kind, N
        N=SIZE(L_MAP%counters)
        ALLOCATE(L_MAP%coords(4, SUM(L_MAP%counters)))
        ALLOCATE(L_MAP%kind_shifts(N+1))
        II(1)=1
        DO I=2, N
            II(I)=II(I-1)+L_MAP%counters(I-1)
        ENDDO
        L_MAP%kind_shifts(1:N)=II
        L_MAP%kind_shifts(N+1)=II(N)+L_MAP%counters(N)

        L_MAP%coords=-1
        DO Iphi = GRID%Nphi_loc(1), GRID%Nphi_loc(2)
            Itheta2=0
            DO Itheta_s = 1, GRID%Ntheta
                DO Itheta_r = 1, GET_NTHETA_R_MAX(GRID, Itheta_s)
                    Itheta2 = Itheta2+1
                    I_kind=L_MAP%int_kind(Itheta2, Iphi)

                    L_map%coords(:, II(I_kind))=&
                        PACK_CELL_DATA_TO_INT_64_2(Iphi, Itheta_s, Itheta_r, I_kind)
                    II(I_kind)=II(I_kind)+1
                ENDDO
            ENDDO
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE PACK_CELLS_WRT_KIND2(GRID, L_MAP, N_theta_loc)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        TYPE(LOCAL_MAPPER), INTENT(INOUT):: L_MAP
        INTEGER, INTENT(IN) :: N_theta_loc(2)
        INTEGER :: II(SIZE(L_MAP%counters))
        INTEGER :: I
        INTEGER  :: Iphi, Itheta_r, Itheta_s, Itheta2
        INTEGER :: I_kind, N
        N=SIZE(L_MAP%counters)
        ALLOCATE(L_MAP%kind_shifts(N+1))
        L_MAP%counters=0

        DO Iphi = GRID%Nphi_loc(1), GRID%Nphi_loc(2)
            Itheta2=0
            DO Itheta_s = 1, GRID%Ntheta
                DO Itheta_r = 1, GET_NTHETA_R_MAX(GRID, Itheta_s)
                    Itheta2 = Itheta2+1
                    I_kind=L_MAP%int_kind(Itheta2, Iphi)
                    IF (Itheta_r>=N_theta_loc(1) .AND. Itheta_r <=N_theta_loc(2)) THEN
                        L_MAP%counters(I_kind)=L_MAP%counters(I_kind)+1
                    ENDIF
                ENDDO
            ENDDO
        ENDDO

        IF (ALLOCATED(L_MAP%coords)) DEALLOCATE(L_MAP%coords)
        IF (ALLOCATED(L_MAP%kind_shifts)) DEALLOCATE(L_MAP%kind_shifts)

        ALLOCATE(L_MAP%coords(4, SUM(L_MAP%counters)))
        ALLOCATE(L_MAP%kind_shifts(N+1))
        II(1)=1
        DO I=2, N
            II(I)=II(I-1)+L_MAP%counters(I-1)
        ENDDO
        L_MAP%kind_shifts(1:N)=II
        L_MAP%kind_shifts(N+1)=II(N)+L_MAP%counters(N)

        L_MAP%coords=-1
        DO Iphi = GRID%Nphi_loc(1), GRID%Nphi_loc(2)
            Itheta2=0
            DO Itheta_s = 1, GRID%Ntheta
                DO Itheta_r = 1, GET_NTHETA_R_MAX(GRID, Itheta_s)
                    Itheta2 = Itheta2+1
                    I_kind=L_MAP%int_kind(Itheta2, Iphi)
                    IF (Itheta_r>=N_theta_loc(1) .AND. Itheta_r <=N_theta_loc(2)) THEN
                        L_map%coords(:, II(I_kind))=&
                            PACK_CELL_DATA_TO_INT_64_2(Iphi, Itheta_s, Itheta_r, I_kind)
                        II(I_kind)=II(I_kind)+1
                    ENDIF
                ENDDO
            ENDDO
        ENDDO

    ENDSUBROUTINE

    FUNCTION GET_NTHETA_R_MAX(GRID, Itheta_s) RESULT(RES)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        INTEGER, INTENT(IN) :: Itheta_s
        INTEGER:: RES
        RES=Itheta_s
        IF (GRID%Ntheta_obs>0) RES=GRID%Ntheta_obs
    ENDFUNCTION

    SUBROUTINE SET_KIND_BY_DIST(M, Itheta, Iphi, QS, TABLE)
        REAL(DP), INTENT(IN) :: M(2)
        INTEGER, INTENT(IN) :: Itheta, Iphi
        REAL(DP), INTENT(IN) :: QS(0:)
        TYPE(TABLE_STRUCTURE), INTENT(INOUT):: TABLE
        INTEGER ::  I
        I = CHOOSE_QUADRATURE_ORDER(M(1), QS)
        TABLE%L_MAP%counters(I)=&
            TABLE%L_MAP%counters(I)+1
        TABLE%L_MAP%int_kind( Itheta, Iphi)=INT(I, C_INT16_T)
    CONTAINS

        FUNCTION CHOOSE_QUADRATURE_ORDER(d, Q) RESULT(RES)
            REAL(DP), INTENT(IN):: d
            REAL(DP), INTENT(IN) :: Q(0:)
            INTEGER:: RES
            RES = MAXLOC(-DIM(d, Q), 1)-1
        ENDFUNCTION
    ENDSUBROUTINE

    SUBROUTINE SET_KIND_BY_DIST2(M, Itheta, Iphi, QS, TABLE)
        REAL(DP), INTENT(IN) :: M(2)
        INTEGER, INTENT(IN) :: Itheta, Iphi
        REAL(DP), INTENT(IN) :: QS(:)
        TYPE(TABLE_STRUCTURE), INTENT(INOUT):: TABLE
        INTEGER ::  I
        IF (M(1) < QS(SIZE(QS))) THEN
            I=SIZE(QS)
        ELSE
            I=1
            DO WHILE (M(1)<=QS(I) .AND. I<SIZE(QS))
                I=I+1
            ENDDO
            I=I-1
        ENDIF
        I=SIZE(QS)-I+1
        TABLE%L_MAP%counters(I)=&
            TABLE%L_MAP%counters(I)+1
        TABLE%L_MAP%int_kind(Itheta, Iphi)=INT(I, C_INT16_T)
    CONTAINS

        FUNCTION CHOOSE_QUADRATURE_ORDER(d, Q) RESULT(RES)
            REAL(DP), INTENT(IN):: d
            REAL(DP), INTENT(IN) :: Q(0:)
            INTEGER:: RES
            RES = MAXLOC(-DIM(d, Q), 1)-1
        ENDFUNCTION
    ENDSUBROUTINE

    SUBROUTINE SET_MAX_CHUNK_SIZE(Nr, GRID, TABLE)
        INTEGER, INTENT(IN):: Nr
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        TYPE(TABLE_STRUCTURE), INTENT(INOUT):: TABLE
        INTEGER :: mchunk
        mchunk=(CHUNK_SIZE_SCALE*6*GRID%Ntheta*GRID%Nphi_loc_max)/(13*Nr+5)
        TABLE%L_MAP%max_chunk_size=MAX(mchunk, 1)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi, I_kind, chunk_start, cells, len_out, shifts )
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        TYPE(TABLE_STRUCTURE), INTENT(IN):: TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: I_kind
        INTEGER, INTENT(IN) ::  chunk_start
        INTEGER(C_INT64_T), INTENT(INOUT):: cells(:)
        INTEGER, INTENT(OUT):: len_out

        INTEGER, INTENT(OUT):: shifts(0: mpi%comm_size)
        INTEGER(C_INT64_T)   :: cells_loc(chunk_start:chunk_start+&
            TABLE%L_MAP%max_chunk_size-1)

        INTEGER:: Iphi, Itheta_s, Itheta_r, KK, Itheta2
        INTEGER  ::  int_kind2
        INTEGER:: counter_size
        KK = 0

        counter_size = TABLE%L_MAP%counters(I_kind)

        IF (chunk_start <= counter_size) THEN 
            ASSOCIATE(int_kind=>TABLE%L_MAP%int_kind)
                Itheta2=0
                THETA_SOURCES: DO Itheta_s = 1, GRID%Ntheta
                    DO Itheta_r = 1, GET_NTHETA_R_MAX(GRID, Itheta_s)
                        Itheta2 = Itheta2+1
                        DO Iphi = GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                            int_kind2 = INT(int_kind(Itheta2, Iphi))
                            IF ( int_kind2 == I_kind  ) THEN
                                KK = KK+1
                                IF (KK == chunk_start+TABLE%L_MAP%max_chunk_size) THEN
                                    KK = KK-1
                                    EXIT THETA_SOURCES
                                ELSEIF (KK >= chunk_start) THEN 
                                    cells_loc(KK)=PACK_CELL_DATA_TO_INT_64(GRID, Iphi, Itheta_s, Itheta_r, &
                                        & 0, int_kind2)
                                ENDIF
                            ENDIF  
                        ENDDO
                    ENDDO
                ENDDO THETA_SOURCES
            ENDASSOCIATE
            CALL REDISTRIBUTE_TO_QUASI_UNIFORM(cells_loc, &
                & SIZE(cells_loc(:KK)), mpi, cells, len_out, shifts)
        ELSE
            CALL REDISTRIBUTE_TO_QUASI_UNIFORM(cells_loc, 0, mpi, cells, len_out,  shifts)
        ENDIF
    ENDSUBROUTINE  

    SUBROUTINE PREPARE_INPUT_FOR_INTEGRATION_2(TABLE, mpi, I_kind, chunk_start, &
           chunk_end, shifts, cells, len_out, DEPLETED )
        TYPE(TABLE_STRUCTURE), INTENT(IN):: TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN) :: I_kind
        INTEGER, INTENT(INOUT) ::  chunk_start
        INTEGER, INTENT(INOUT):: chunk_end 
        INTEGER, INTENT(INOUT):: shifts(0:mpi%comm_size) 

        INTEGER(C_INT16_T), INTENT(INOUT):: cells(4,TABLE%L_MAP%max_chunk_size)
        INTEGER, INTENT(OUT):: len_out
        LOGICAL, INTENT(OUT) :: DEPLETED

        INTEGER :: chunk_size

        ASSOCIATE(coords=>TABLE%L_MAP%coords, kind_shifts=>TABLE%L_MAP%kind_shifts)

            chunk_size=MIN(TABLE%L_MAP%max_chunk_size, kind_shifts(I_kind+1)-chunk_start)
            IF (chunk_size > 0 ) THEN
                chunk_end=chunk_start+chunk_size-1

                CALL REDISTRIBUTE_TO_QUASI_UNIFORM(coords(:, chunk_start:chunk_end), &
                    & chunk_size, mpi, shifts, cells, len_out, DEPLETED)
            ELSE
                chunk_end=chunk_start-1

                CALL REDISTRIBUTE_TO_QUASI_UNIFORM(coords, &
                    & 0, mpi, shifts, cells, len_out, DEPLETED)
            ENDIF
            IF (DEPLETED) chunk_start=kind_shifts(I_kind+1)
        ENDASSOCIATE
    ENDSUBROUTINE  

    SUBROUTINE REPACK_OUTPUT_OF_DOUBLE_INTEGRATION(Nr, pack_shifts, GRID, TABLE, mpi, &
            &I_kind, chunk_start,  tensors_in, shifts, G1_out, G2_out, REQUESTS_SENDER, N_req  )
        INTEGER, INTENT(IN):: Nr
        INTEGER, INTENT(IN):: pack_shifts(A2A_TT:A2A_PR_T)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        TYPE(TABLE_STRUCTURE), INTENT(IN):: TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN):: I_kind
        INTEGER, INTENT(INOUT):: chunk_start
        COMPLEX(DP), INTENT(IN):: tensors_in(:,:)
        INTEGER, INTENT(IN):: shifts(0: mpi%comm_size)
        COMPLEX(DP), INTENT(INOUT):: G1_out( 1:, &
            GRID%Nphi_loc(1):, P_A2A_TT :  )

        COMPLEX(DP), INTENT(INOUT):: G2_out(1:,&
            1:, GRID%Nphi_loc(1) : , P_A2A_TP: )

        INTEGER(MPI_CTL_KIND), INTENT(INOUT) :: REQUESTS_SENDER(mpi%comm_size)
        INTEGER, INTENT(INOUT) :: N_req


        INTEGER:: Iphi, Itheta_s, Itheta_r, KK, Itheta2
        INTEGER  :: Ir_s, Ir_r
        INTEGER ::  J_r, J_s, Jlin, L
        INTEGER:: int_kind2
        COMPLEX(DP):: tensors_out(SIZE(tensors_in, 1), &
            & chunk_start: chunk_start+shifts(mpi%me+1)-shifts(mpi%me) - 1)
        INTEGER:: counter_size
        LOGICAL:: DEPLETED

        IF (shifts(mpi%comm_size) <=0 ) THEN
            chunk_start = -1
            RETURN 
        ENDIF
        CALL REDISTRIBUTE_FROM_QUASI_UNIFORM( tensors_in, &
            & shifts, mpi, tensors_out, N_req, REQUESTS_SENDER)

        counter_size = TABLE%L_MAP%counters(I_kind)
        KK = 0
        IF (chunk_start <= counter_size) THEN 
            ASSOCIATE(int_kind=>TABLE%L_MAP%int_kind)
                THETA_SOURCES: DO Itheta_s = 1, GRID%Ntheta
                    DO Itheta_r = 1, Itheta_s
                        Itheta2 = Itheta_r+(Itheta_s*(Itheta_s-1))/2 
                        DO Iphi = GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                            int_kind2 = INT(int_kind(Itheta2, Iphi))
                            IF (  int_kind2 == I_kind ) THEN
                                KK = KK+1
                                IF (KK == chunk_start+TABLE%L_MAP%max_chunk_size) THEN
                                    KK = KK-1
                                    EXIT THETA_SOURCES
                                ELSEIF (KK >= chunk_start) THEN
                                    DO Ir_s = 1, Nr
                                        DO Ir_r = 1, Ir_s

                                            L = Ir_r+(Ir_s*(Ir_s-1))/2

                                            J_s = Itheta_s+GRID%Ntheta*(Ir_s-1)
                                            J_r = Itheta_r+GRID%Ntheta*(Ir_r-1)

                                            Jlin = J_r+(J_s*(J_s-1))/2

                                            G1_out(Jlin, Iphi, P_A2A_TT)=tensors_out(L+pack_shifts(A2A_TT), KK)
                                            G1_out(Jlin, Iphi, P_A2A_PP)=tensors_out(L+pack_shifts(A2A_PP), KK)
                                            G1_out(Jlin, Iphi, P_A2A_RR)=tensors_out(L+pack_shifts(A2A_RR), KK)


                                            J_s = Itheta_s+GRID%Ntheta*(Ir_r-1)
                                            J_r = Itheta_r+GRID%Ntheta*(Ir_s-1)

                                            IF (J_r <= J_s) THEN
                                                Jlin = J_r+(J_s*(J_s-1))/2

                                                G1_out(Jlin, Iphi, P_A2A_TT)=tensors_out(L+pack_shifts(A2A_TT), KK)
                                                G1_out(Jlin, Iphi, P_A2A_PP)=tensors_out(L+pack_shifts(A2A_PP), KK)
                                                G1_out(Jlin, Iphi, P_A2A_RR)=tensors_out(L+pack_shifts(A2A_RR), KK)
                                            ENDIF


                                            J_s = Itheta_r+GRID%Ntheta*(Ir_s-1)
                                            J_r = Itheta_s+GRID%Ntheta*(Ir_r-1)

                                            IF (J_r <= J_s) THEN
                                                Jlin = J_r+(J_s*(J_s-1))/2

                                                G1_out(Jlin, Iphi, P_A2A_TT)=tensors_out(L+pack_shifts(A2A_TT), KK)
                                                G1_out(Jlin, Iphi, P_A2A_PP)=tensors_out(L+pack_shifts(A2A_PP), KK)
                                                G1_out(Jlin, Iphi, P_A2A_RR)=tensors_out(L+pack_shifts(A2A_RR), KK)
                                            ENDIF


                                        ENDDO

                                        DO Ir_r = 1, Ir_s

                                            L = Ir_r+(Ir_s*(Ir_s-1))/2

                                            J_s = Itheta_s+GRID%Ntheta*(Ir_s-1)
                                            J_r = Itheta_r+GRID%Ntheta*(Ir_r-1)

                                            G2_out(J_s, J_r, Iphi, P_A2A_TP)=tensors_out(L+pack_shifts(A2A_TP), KK)

                                            J_s = Itheta_s+GRID%Ntheta*(Ir_r-1)
                                            J_r = Itheta_r+GRID%Ntheta*(Ir_s-1)

                                            G2_out(J_s, J_r, Iphi, P_A2A_TP)=tensors_out(L+pack_shifts(A2A_TP), KK)

                                            J_s = Itheta_r+GRID%Ntheta*(Ir_s-1)
                                            J_r = Itheta_s+GRID%Ntheta*(Ir_r-1)

                                            G2_out(J_s, J_r, Iphi, P_A2A_TP)=tensors_out(L+pack_shifts(A2A_TP_T), KK)

                                            J_s = Itheta_r+GRID%Ntheta*(Ir_r-1)
                                            J_r = Itheta_s+GRID%Ntheta*(Ir_s-1)

                                            G2_out(J_s, J_r, Iphi, P_A2A_TP)=tensors_out(L+pack_shifts(A2A_TP_T), KK)

                                        ENDDO

                                        DO Ir_r = 1, Nr

                                            J_s = Itheta_s+GRID%Ntheta*(Ir_s-1)
                                            J_r = Itheta_r+GRID%Ntheta*(Ir_r-1)

                                            L = Ir_r+Nr*(Ir_s-1)
                                            G2_out(J_s, J_r, Iphi, P_A2A_TR)=tensors_out(L+pack_shifts(A2A_TR), KK)
                                            G2_out(J_s, J_r, Iphi, P_A2A_PR)=tensors_out(L+pack_shifts(A2A_PR), KK)
                                            J_s = Itheta_r+GRID%Ntheta*(Ir_s-1)
                                            J_r = Itheta_s+GRID%Ntheta*(Ir_r-1)
                                            G2_out(J_s, J_r, Iphi, P_A2A_TR)=tensors_out(L+pack_shifts(A2A_TR_T), KK)
                                            G2_out(J_s, J_r, Iphi, P_A2A_PR)=tensors_out(L+pack_shifts(A2A_PR_T), KK)

                                        ENDDO
                                    ENDDO
                                ENDIF 
                            ENDIF 
                        ENDDO
                    ENDDO
                ENDDO THETA_SOURCES
            ENDASSOCIATE
            chunk_start = KK+1
        ENDIF
        DEPLETED = chunk_start > counter_size
        CALL GET_AND(DEPLETED, mpi%comm)
        IF (DEPLETED) chunk_start = -1
    ENDSUBROUTINE    

    SUBROUTINE REPACK_OUTPUT_OF_DOUBLE_INTEGRATION_2(Nr, pack_shifts, GRID, TABLE, mpi, &
            &I_kind,  tensors_in, shifts, chunk_start, chunk_end, G1_out, G2_out, REQUESTS_SENDER, N_req  )
        INTEGER, INTENT(IN):: Nr
        INTEGER, INTENT(IN):: pack_shifts(A2A_TT:A2A_PR_T)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        TYPE(TABLE_STRUCTURE), INTENT(IN):: TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN):: I_kind
        COMPLEX(DP), INTENT(IN):: tensors_in(:,:)
        INTEGER, INTENT(IN) :: shifts(0: mpi%comm_size)

        INTEGER, INTENT(INOUT):: chunk_start, chunk_end
        COMPLEX(DP), INTENT(INOUT):: G1_out( 1:, &
            GRID%Nphi_loc(1):, P_A2A_TT :  )

        COMPLEX(DP), INTENT(INOUT):: G2_out(1:,&
            1:, GRID%Nphi_loc(1) : , P_A2A_TP: )

        INTEGER(MPI_CTL_KIND), INTENT(INOUT) :: REQUESTS_SENDER(mpi%comm_size)
        INTEGER, INTENT(INOUT) :: N_req


        INTEGER:: Iphi, Itheta_s, Itheta_r
        INTEGER  :: Ir_s, Ir_r
        INTEGER ::  J_r, J_s, Jlin, L
        
        COMPLEX(DP):: tensors_out(SIZE(tensors_in, 1), &
            & chunk_start: chunk_end)

        INTEGER:: I_chunk, J_kind

        CALL REDISTRIBUTE_FROM_QUASI_UNIFORM( tensors_in, &
            & shifts, mpi, tensors_out, N_req, REQUESTS_SENDER)
        
        DO I_chunk=chunk_start, chunk_end

            CALL UNPACK_GRID_COORDS_2(TABLE%L_MAP%coords(:, I_chunk), Iphi, Itheta_s,&
                Itheta_r, J_kind)

            IF (I_kind /= J_kind ) THEN
                PRINT*, mpi%me, "|| problems with I_kind", I_kind, J_kind
                STOP 17
            ENDIF

            DO Ir_s = 1, Nr
                DO Ir_r = 1, Ir_s

                    L = Ir_r+(Ir_s*(Ir_s-1))/2

                    J_s = Itheta_s+GRID%Ntheta*(Ir_s-1)
                    J_r = Itheta_r+GRID%Ntheta*(Ir_r-1)

                    Jlin = J_r+(J_s*(J_s-1))/2

                    G1_out(Jlin, Iphi, P_A2A_TT)=tensors_out(L+pack_shifts(A2A_TT), I_chunk)
                    G1_out(Jlin, Iphi, P_A2A_PP)=tensors_out(L+pack_shifts(A2A_PP), I_chunk)
                    G1_out(Jlin, Iphi, P_A2A_RR)=tensors_out(L+pack_shifts(A2A_RR), I_chunk)


                    J_s = Itheta_s+GRID%Ntheta*(Ir_r-1)
                    J_r = Itheta_r+GRID%Ntheta*(Ir_s-1)

                    IF (J_r <= J_s) THEN
                        Jlin = J_r+(J_s*(J_s-1))/2

                        G1_out(Jlin, Iphi, P_A2A_TT)=tensors_out(L+pack_shifts(A2A_TT), I_chunk)
                        G1_out(Jlin, Iphi, P_A2A_PP)=tensors_out(L+pack_shifts(A2A_PP), I_chunk)
                        G1_out(Jlin, Iphi, P_A2A_RR)=tensors_out(L+pack_shifts(A2A_RR), I_chunk)
                    ENDIF


                    J_s = Itheta_r+GRID%Ntheta*(Ir_s-1)
                    J_r = Itheta_s+GRID%Ntheta*(Ir_r-1)

                    IF (J_r <= J_s) THEN
                        Jlin = J_r+(J_s*(J_s-1))/2

                        G1_out(Jlin, Iphi, P_A2A_TT)=tensors_out(L+pack_shifts(A2A_TT), I_chunk)
                        G1_out(Jlin, Iphi, P_A2A_PP)=tensors_out(L+pack_shifts(A2A_PP), I_chunk)
                        G1_out(Jlin, Iphi, P_A2A_RR)=tensors_out(L+pack_shifts(A2A_RR), I_chunk)
                    ENDIF


                ENDDO

                DO Ir_r = 1, Ir_s

                    L = Ir_r+(Ir_s*(Ir_s-1))/2

                    J_s = Itheta_s+GRID%Ntheta*(Ir_s-1)
                    J_r = Itheta_r+GRID%Ntheta*(Ir_r-1)

                    G2_out(J_s, J_r, Iphi, P_A2A_TP)=tensors_out(L+pack_shifts(A2A_TP), I_chunk)

                    J_s = Itheta_s+GRID%Ntheta*(Ir_r-1)
                    J_r = Itheta_r+GRID%Ntheta*(Ir_s-1)

                    G2_out(J_s, J_r, Iphi, P_A2A_TP)=tensors_out(L+pack_shifts(A2A_TP), I_chunk)

                    J_s = Itheta_r+GRID%Ntheta*(Ir_s-1)
                    J_r = Itheta_s+GRID%Ntheta*(Ir_r-1)

                    G2_out(J_s, J_r, Iphi, P_A2A_TP)=tensors_out(L+pack_shifts(A2A_TP_T), I_chunk)

                    J_s = Itheta_r+GRID%Ntheta*(Ir_r-1)
                    J_r = Itheta_s+GRID%Ntheta*(Ir_s-1)

                    G2_out(J_s, J_r, Iphi, P_A2A_TP)=tensors_out(L+pack_shifts(A2A_TP_T), I_chunk)

                ENDDO

                DO Ir_r = 1, Nr

                    J_s = Itheta_s+GRID%Ntheta*(Ir_s-1)
                    J_r = Itheta_r+GRID%Ntheta*(Ir_r-1)

                    L = Ir_r+Nr*(Ir_s-1)
                    G2_out(J_s, J_r, Iphi, P_A2A_TR)=tensors_out(L+pack_shifts(A2A_TR), I_chunk)
                    G2_out(J_s, J_r, Iphi, P_A2A_PR)=tensors_out(L+pack_shifts(A2A_PR), I_chunk)
                    J_s = Itheta_r+GRID%Ntheta*(Ir_s-1)
                    J_r = Itheta_s+GRID%Ntheta*(Ir_r-1)
                    G2_out(J_s, J_r, Iphi, P_A2A_TR)=tensors_out(L+pack_shifts(A2A_TR_T), I_chunk)
                    G2_out(J_s, J_r, Iphi, P_A2A_PR)=tensors_out(L+pack_shifts(A2A_PR_T), I_chunk)

                ENDDO
            ENDDO
        ENDDO

        IF (chunk_start<=chunk_end) chunk_start=chunk_end+1

    ENDSUBROUTINE    

    SUBROUTINE REPACK_OUTPUT_OF_SINGLE_INTEGRATION(GRID, TABLE, mpi, &
            &I_kind, chunk_start,  tensors_in, shifts, Nr, G_E_out, G_H_out )
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        TYPE(TABLE_STRUCTURE), INTENT(IN):: TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN):: I_kind
        INTEGER, INTENT(INOUT):: chunk_start
        COMPLEX(DP), INTENT(IN):: tensors_in(:,:)
        INTEGER, INTENT(IN):: shifts(0: mpi%comm_size)
        INTEGER, INTENT(IN) :: Nr
        COMPLEX(DP), INTENT(INOUT):: G_E_out( 1:Nr, 1: GRID%Ntheta2, &
            GRID%Nphi_loc(1):GRID%Nphi_loc(2), S2O_E_TT:S2O_E_RR)

        COMPLEX(DP), INTENT(INOUT):: G_H_out(1:Nr, 1:GRID%Ntheta2,&
            GRID%Nphi_loc(1) : GRID%Nphi_loc(2), S2O_H_TT: S2O_H_RP)

        INTEGER:: Iphi, Itheta_s, Itheta_r, KK, Itheta2, Itheta_t
        INTEGER  :: Ir_s,  Jcmp
        INTEGER:: int_kind2
        COMPLEX(DP):: tensors_out(SIZE(tensors_in, 1), &
            & chunk_start: chunk_start+shifts(mpi%me+1)-shifts(mpi%me) - 1)
        INTEGER:: counter_size
        LOGICAL:: DEPLETED
        INTEGER(MPI_CTL_KIND) :: REQUESTS_SENDER(mpi%comm_size)
        INTEGER :: N_req

        IF (shifts(mpi%comm_size) <=0 ) THEN
            chunk_start = -1
            RETURN 
        ENDIF
        CALL REDISTRIBUTE_FROM_QUASI_UNIFORM( tensors_in, &
            & shifts, mpi, tensors_out, N_req, REQUESTS_SENDER)

        counter_size = TABLE%L_MAP%counters(I_kind)
        KK = 0
        IF (chunk_start <= counter_size) THEN 
            ASSOCIATE(int_kind=>TABLE%L_MAP%int_kind)
                THETA_SOURCES: DO Itheta_s = 1, GRID%Ntheta
                    DO Itheta_r = 1, GRID%Ntheta_obs

                        Itheta2 = Itheta_r+GRID%Ntheta_obs*(Itheta_s-1)
                        Itheta_t= Itheta_s+GRID%Ntheta*(Itheta_r-1)
                        DO Iphi = GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                            int_kind2 = INT(int_kind(Itheta2, Iphi))
                            IF (  int_kind2 == I_kind  ) THEN
                                KK = KK+1
                                IF (KK == chunk_start+TABLE%L_MAP%max_chunk_size) THEN
                                    KK = KK-1
                                    EXIT THETA_SOURCES
                                ELSEIF (KK >= chunk_start) THEN
                                    DO Jcmp=S2O_E_TT, S2O_E_RR
                                        DO Ir_s=1, Nr
                                            G_E_out(Ir_s, Itheta_t, Iphi, Jcmp )=tensors_out(Ir_s+Nr*(Jcmp-1), KK)
                                        ENDDO
                                    ENDDO
                                    DO Jcmp=S2O_H_TT, S2O_H_RP
                                        DO Ir_s=1, Nr
                                            G_H_out(Ir_s, Itheta_t, Iphi, Jcmp )=tensors_out(Ir_s+Nr*(S2O_E_RR+Jcmp-1), KK)
                                        ENDDO
                                    ENDDO
                                ENDIF 
                            ENDIF 
                        ENDDO
                    ENDDO
                ENDDO THETA_SOURCES
            ENDASSOCIATE
            chunk_start = KK+1
        ENDIF
        DEPLETED = chunk_start > counter_size
        CALL GET_AND(DEPLETED, mpi%comm)
        IF (DEPLETED) chunk_start = -1
        CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)
    ENDSUBROUTINE    

    SUBROUTINE REPACK_OUTPUT_OF_SINGLE_INTEGRATION_2(GRID, TABLE, mpi, &
            &I_kind, chunk_start,  tensors_in, shifts, Nr, G_E_out, G_H_out )
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        TYPE(TABLE_STRUCTURE), INTENT(IN):: TABLE
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        INTEGER, INTENT(IN):: I_kind
        INTEGER, INTENT(INOUT):: chunk_start
        COMPLEX(DP), INTENT(IN):: tensors_in(:,:)
        INTEGER, INTENT(IN):: shifts(0: mpi%comm_size)
        INTEGER, INTENT(IN) :: Nr
        COMPLEX(DP), INTENT(INOUT):: G_E_out( 1:Nr, 1: GRID%Ntheta2, &
            GRID%Nphi_loc(1):GRID%Nphi_loc(2), S2O_E_TT:S2O_E_RR)

        COMPLEX(DP), INTENT(INOUT):: G_H_out(1:Nr, 1:GRID%Ntheta2,&
            GRID%Nphi_loc(1) : GRID%Nphi_loc(2), S2O_H_TT: S2O_H_RP)

        INTEGER:: Iphi, Itheta_s, Itheta_r, KK, Itheta2, Itheta_t
        INTEGER  :: Ir_s,  Jcmp
        INTEGER:: int_kind2
        COMPLEX(DP):: tensors_out(SIZE(tensors_in, 1), &
            & chunk_start: chunk_start+shifts(mpi%me+1)-shifts(mpi%me) - 1)
        INTEGER:: counter_size
        LOGICAL:: DEPLETED
        INTEGER(MPI_CTL_KIND) :: REQUESTS_SENDER(mpi%comm_size)
        INTEGER :: N_req

        IF (shifts(mpi%comm_size) <=0 ) THEN
            chunk_start = -1
            RETURN 
        ENDIF
        CALL REDISTRIBUTE_FROM_QUASI_UNIFORM( tensors_in, &
            & shifts, mpi, tensors_out, N_req, REQUESTS_SENDER)

        counter_size = TABLE%L_MAP%counters(I_kind)
        KK = 0
        IF (chunk_start <= counter_size) THEN 
            ASSOCIATE(int_kind=>TABLE%L_MAP%int_kind)
                THETA_SOURCES: DO Itheta_s = 1, GRID%Ntheta
                    DO Itheta_r = 1, GRID%Ntheta_obs

                        Itheta2 = Itheta_r+GRID%Ntheta_obs*(Itheta_s-1)
                        Itheta_t= Itheta_s+GRID%Ntheta*(Itheta_r-1)
                        DO Iphi = GRID%Nphi_loc(1), GRID%Nphi_loc(2)
                            int_kind2 = INT(int_kind(Itheta2, Iphi))
                            IF (  int_kind2 == I_kind  ) THEN
                                KK = KK+1
                                IF (KK == chunk_start+TABLE%L_MAP%max_chunk_size) THEN
                                    KK = KK-1
                                    EXIT THETA_SOURCES
                                ELSEIF (KK >= chunk_start) THEN
                                    DO Jcmp=S2O_E_TT, S2O_E_RR
                                        DO Ir_s=1, Nr
                                            G_E_out(Ir_s, Itheta_t, Iphi, Jcmp )=tensors_out(Ir_s+Nr*(Jcmp-1), KK)
                                        ENDDO
                                    ENDDO
                                    DO Jcmp=S2O_H_TT, S2O_H_RP
                                        DO Ir_s=1, Nr
                                            G_H_out(Ir_s, Itheta_t, Iphi, Jcmp )=tensors_out(Ir_s+Nr*(S2O_E_RR+Jcmp-1), KK)
                                        ENDDO
                                    ENDDO
                                ENDIF 
                            ENDIF 
                        ENDDO
                    ENDDO
                ENDDO THETA_SOURCES
            ENDASSOCIATE
            chunk_start = KK+1
        ENDIF
        DEPLETED = chunk_start > counter_size
        CALL GET_AND(DEPLETED, mpi%comm)
        IF (DEPLETED) chunk_start = -1
        CALL WAIT_SENDERS(mpi, REQUESTS_SENDER, N_req)
    ENDSUBROUTINE     



   PURE FUNCTION MINMAX_COS_CELL_CELL(GRID, Iphi, Itheta_r, Itheta_s) RESULT(RES)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        INTEGER, INTENT(IN):: Iphi, Itheta_r, Itheta_s
        REAL(DP):: RES(2)
        REAL(DP):: TMP(0:1, 0:1)
        INTEGER:: Is, Ir, I
        I = MAX(0, Iphi-1)
        DO Ir = 0, 1
            DO Is = 0, 1
                TMP(Is, Ir)=GRID%CosTheta(Itheta_r-Ir)*GRID%CosTheta(Itheta_s-Is)+&
                    GRID%SinTheta(Itheta_r-Ir)*GRID%SinTheta(Itheta_s-Is)*&
                    GRID%CosPhi(I)

            ENDDO
        ENDDO
        RES(1)=MAXVAL(TMP)
        DO Ir = 0, 1
            DO Is = 0, 1
                TMP(Is, Ir)=GRID%CosTheta(Itheta_r-Ir)*GRID%CosTheta(Itheta_s-Is)+&
                    GRID%SinTheta(Itheta_r-Ir)*GRID%SinTheta(Itheta_s-Is)*&
                    GRID%CosPhi(Iphi+1)
            ENDDO
        ENDDO
        RES(2)=MINVAL(TMP)
    ENDFUNCTION

   PURE FUNCTION MINMAX_COS_CELL_SITE(GRID, Iphi, Itheta_r, Itheta_s) RESULT(RES)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN):: GRID
        INTEGER, INTENT(IN):: Iphi, Itheta_r, Itheta_s
        REAL(DP):: RES(2)
        REAL(DP):: TMP(0:1,2)
        INTEGER:: Is,  I
       
        I = MAX(0, Iphi-1)
        DO Is = 0, 1
            TMP(Is,1)=GRID%CosTheta_obs(Itheta_r)*GRID%CosTheta(Itheta_s-Is)+&
                GRID%SinTheta_obs(Itheta_r)*GRID%SinTheta(Itheta_s-Is)*&
                GRID%CosPhi(I)

        ENDDO

        DO Is = 0, 1
            TMP(Is,2)=GRID%CosTheta_obs(Itheta_r)*GRID%CosTheta(Itheta_s-Is)+&
                GRID%SinTheta_obs(Itheta_r)*GRID%SinTheta(Itheta_s-Is)*&
                GRID%CosPhi(Iphi+1)
        ENDDO

        RES(2)=MINVAL(TMP)
        IF (Iphi==0) THEN
            IF (GRID%CosTheta_obs(Itheta_r) <= GRID%CosTheta(Itheta_s-1) .AND. &
                GRID%CosTheta_obs(Itheta_r) >= GRID%CosTheta(Itheta_s)) THEN
                RES(1)=R_ONE
            ELSE
                RES(1)=MAXVAL(TMP(:,1))
            ENDIF
        ELSEIF (GRID%CosTheta_obs(Itheta_r) <= GRID%CosTheta(Itheta_s-1) .AND. &
                GRID%CosTheta_obs(Itheta_r) >= GRID%CosTheta(Itheta_s)) THEN
                RES(1)=GRID%CosTheta_obs(Itheta_r)**2+ GRID%SinTheta_obs(Itheta_r)**2&
                    *GRID%CosPhi_C(Iphi)
        ELSE
            RES(1)=MAXVAL(TMP)
        ENDIF
    ENDFUNCTION


   PURE FUNCTION COS_DIST(M) RESULT(RES)
        REAL(DP), INTENT(IN):: M(2)
        REAL(DP):: RES
        REAL(DP) :: M2(2)
        
        M2=M**2
        M2=R_ONE-M2
        M2(1)=MAX(R_ZERO,M2(1))
        RES = MULT_OR_ZERO(M(1), M(2))+PRODUCT(SQRT(M2))
        RES = MIN(RES, R_ONE)
    ENDFUNCTION


   PURE  FUNCTION COS_DIST_2_SIN_SC(d) RESULT(RES)
        REAL(DP), INTENT(IN):: d
        REAL(DP):: RES
        RES = DIM(R_ONE, d)/R_TWO
        IF (RES > EPSILON(R_ONE)) THEN
            RES = SQRT(RES)
            RES = MIN(RES, R_ONE)
        ELSE
            RES = R_ZERO
        ENDIF
    ENDFUNCTION




   PURE FUNCTION GET_SIN_STEP(d) RESULT(RES)
        REAL(DP), INTENT(IN):: d
        REAL(DP):: RES
        RES = SQRT(R_TWO)*SQRT(R_ONE-d)
    ENDFUNCTION

END MODULE  MAPPERS_MODULE
