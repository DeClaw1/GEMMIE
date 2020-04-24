MODULE  A2A_OPERATOR_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE TIMER_MODULE
    USE LOGGER_MODULE
    
    USE INTEGRAL_OPERATORS_MODULE
 
    USE SERIES_ASYMPTOTICS    
    USE MPI_UTILITIES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE Lateral_Integration_Utilities
    USE TABLE_FUNCTIONS
    USE MAPPERS_MODULE
    USE LATERAL_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    USE IO_UTILITIES
    USE FFT_Module
    USE CTL_TYPES
    IMPLICIT NONE
    PRIVATE 


    INTERFACE SET_ANOMALOUS_CONDUCTIVITY
        MODULE PROCEDURE SET_ANOMALOUS_CONDUCTIVITY_A2A
    ENDINTERFACE

    INTERFACE PREPARE_OPERATOR
        MODULE PROCEDURE PREPARE_OPERATOR_A2A
    ENDINTERFACE

    PUBLIC :: OPERATOR_D2D_MATCH
    PUBLIC :: PREPARE_OPERATOR
    PUBLIC :: CALCULATE_A2A
    PUBLIC :: BARRIER 
    PUBLIC :: SET_ANOMALOUS_CONDUCTIVITY

    PUBLIC :: PRINT_IE_FOR_CMP, DUMP_TENSOR_COMPONENT
    PUBLIC :: PRINT_IE_FOR_CMP2

CONTAINS
!#define dump_series
SUBROUTINE PREPARE_OPERATOR_A2A(bkg, anomaly, cpt,  comm, A2A_OP)
    TYPE(BACKGROUND_TYPE), INTENT(IN) :: bkg
    TYPE(DOMAIN_SHAPE_TYPE), INTENT(IN) :: anomaly
    TYPE(COMPUTATIONAL_PARAMETERS_TYPE), INTENT(IN) :: cpt
    INTEGER (MPI_CTL_KIND), INTENT(IN) :: comm
    TYPE (OPERATOR_D2D_MATCH), INTENT(OUT) :: A2A_OP
    INTEGER :: Nr,  Nt
    CALL PREPARE_OPERATOR(bkg, anomaly, cpt,  comm, A2A_OP%IE_OP)
    
    Nt=A2A_OP%IE_OP%GRID_LAT%Ntheta
    Nr=A2A_OP%IE_OP%Domain%Nr
    A2A_OP%IE_OP%TENSOR_TYPE=IE_KERNEL
    
    A2A_OP%IE_OP%TN_rr=5*((Nr*(Nr+1))/2)+4*Nr**2
    IF (ALLOCATED(A2A_OP%sq_sigb)) DEALLOCATE(A2A_OP%sq_sigb)
    IF (ALLOCATED(A2A_OP%siga))   DEALLOCATE(A2A_OP%siga)

    ALLOCATE(A2A_OP%sq_sigb(Nr))
    ALLOCATE(A2A_OP%sq_v_r(Nr))
    ALLOCATE(A2A_OP%sq_v_lat(Nt))

#ifndef dump_series

    CALL PREPARE_TABLES_FOR_GREENS_SCALARS(A2A_OP%IE_OP)
    A2A_OP%L=((Nr*Nt+1)*(Nr*Nt))/2
    A2A_OP%Ns=Nr*Nt
    A2A_OP%Ns2=A2A_OP%Ns**2
    IF (ALLOCATED(A2A_OP%G_lin)) DEALLOCATE(A2A_OP%G_lin)
    IF (ALLOCATED(A2A_OP%G_sq))  DEALLOCATE(A2A_OP%G_sq)

    A2A_OP%sq_v_lat=SQRT(A2A_OP%IE_OP%GRID_LAT%elem_sq)
#endif
ENDSUBROUTINE

!#define dump_scalar
    SUBROUTINE CALCULATE_A2A(freq, A2A_OP, siga)
        REAL(DP), INTENT(IN) :: freq
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        REAL(DP), INTENT(IN), OPTIONAL :: siga(:,:,:)

        INTEGER:: Ir_s , Ir_r, I
        COMPLEX(DP) :: Src_proxy_top(3,2, A2A_OP%IE_OP%Nterms_loc(1):A2A_OP%IE_OP%Nterms_loc(2))
        COMPLEX(DP) :: Src_proxy_bot(3,2, A2A_OP%IE_OP%Nterms_loc(1):A2A_OP%IE_OP%Nterms_loc(2))

        ASSOCIATE(bkg=>A2A_OP%IE_OP%bkg, Anomaly=>A2A_OP%IE_OP%Domain,&
                Nterms=>A2A_OP%IE_OP%Nterms, mpi=>A2A_OP%IE_OP%mpi,&
                IE_OP=>A2A_OP%IE_OP, GR_TABLE=>A2A_OP%IE_OP%GR_TABLE, &
                SERIES=>A2A_OP%IE_OP%SERIES, N_sc_loc=>A2A_OP%IE_OP%Nterms_loc)
            IF (PRESENT(siga)) THEN
                CALL SET_OPTIMAL_CONDUCTIVITY(siga, Anomaly,  mpi, BKG)
            ENDIF

            CALL SET_MODEL_RADIUS(bkg)

            CALL SET_FREQUENCY(freq, bkg)
            CALL VALIDATE_FOR_INTEGRATION(Anomaly, bkg)
            IF (PRESENT(siga)) THEN
                CALL SET_ANOMALOUS_CONDUCTIVITY(siga, A2A_OP)
            ELSEIF (ALLOCATED(A2A_OP%siga)) THEN
                DEALLOCATE(A2A_OP%siga)
            ENDIF

            CALL PREPARE_SPECTRAL_OPERATOR(IE_OP)


            DO Ir_s=1, Anomaly%Nr
                A2A_OP%sq_sigb(Ir_s)=SQRT(IE_OP%rad_op%Layers(Ir_s)%Spherical_Layer%sigma)
                A2A_OP%sq_v_r(Ir_s)=SQRT(GET_LAYER_VR(IE_OP%rad_op%Layers(Ir_s)%Spherical_Layer))
            ENDDO

            CALL LOGGER("SERIES CALCULATION STARTED")
            CALL ALLOCATE_SERIES_A2A(A2A_OP)
           
            CALL DOUBLE_INTEGRATE_RADIAL(bkg, IE_OP%rad_op, N_sc_loc, A2A_OP%IE_OP%SERIES) 
            CALL GATHER_SERIES(A2A_OP%IE_OP)
            CALL LOGGER("SERIES WERE OBTAINED")
#ifdef dump_series
                CALL DUMP_SERIES_A2A_1(A2A_OP)
#endif
!            CALL TEST_SERIES(A2A_OP%IE_OP%SERIES)

!            CALL FINALIZE_GEMMIE()
!            STOP "TEST"

            CALL SERIES_TO_TABLE_FUNC(A2A_OP%IE_OP%SERIES, Anomaly%Nr,Anomaly%Nr, GR_TABLE, mpi)
            CALL DEALLOCATE_SERIES(A2A_OP)

            CALL LOGGER("SCALARS WERE OBTAINED")
            CALL SET_QS_BY_LAT_CMPS(GR_TABLE)
            CALL FINALIZE_DISTRIBUTED_MAPPER(IE_OP%GRID_LAT, IE_OP%GR_TABLE%QUADRATURE_SWITCHES, IE_OP%GR_TABLE%TABLE)
            IF (mpi%master) THEN
                PRINT*, IE_OP%GR_TABLE%TABLE%L_MAP%counters
                PRINT*, R_TWO*(ASIN(IE_OP%GR_TABLE%QUADRATURE_SWITCHES))/PI*180
            ENDIF
            CALL LOGGER("MAPPER WAS FINALIZED")
                CALL DUMP_SCALARS_A2A_1(A2A_OP)
                CALL LOGGER("SCALARS WERE DUMPED")
#ifdef dump_scalar
                CALL FINALIZE_GEMMIE()

                STOP
#endif

            CALL INTEGRATE_A2A_COMPONENTS_LATERALLY(A2A_OP)
            CALL LOGGER("INTEGRATION IS DONE")

!#define test_fft
#ifdef test_fft
            CALL CALC_FFT_A2A(A2A_OP)
!             CALL DUMP_BEFORE_AFTER_FFT(A2A_OP)

            CALL LOGGER("FFT IS DONE")
#endif

#define gather_g
#ifdef gather_g
            CALL GATHER_TENSOR(A2A_OP)

#endif
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE SET_ANOMALOUS_CONDUCTIVITY_A2A(siga, IE_OP )
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: IE_OP
        REAL(DP), INTENT(IN) :: siga(:,:,:)

        IF (ALLOCATED(IE_OP%siga))   DEALLOCATE(IE_OP%siga)
        ASSOCIATE(Nr=>IE_OP%IE_OP%Domain%Nr,&
                Nt=>IE_OP%IE_OP%Domain%Ntheta, &
                Nphi_a=>IE_OP%IE_OP%Domain%Nphi_loc,&
                w=>IE_OP%IE_OP%BKG%w)
            ALLOCATE(IE_OP%siga(Nr, Nt, &
                Nphi_a(1): Nphi_a(2)))

            IE_OP%siga=siga-C_IONE*w*EPS0
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_SERIES_A2A(mpi, SC_COEFFS)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT)  :: SC_COEFFS(:,1:)
        INTEGER :: I

        DO I=1, N_A2A_SCALARS
            CALL GATHER_ARRAY(SC_COEFFS(:,I), mpi)
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_SERIES_A2A( A2A_OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER :: Nr1, Nr2 
        ASSOCIATE(Nterms=>A2A_OP%IE_OP%Nterms, &
                SERIES=>A2A_OP%IE_OP%SERIES,  Nr=>A2A_OP%IE_OP%Domain%Nr)
            Nr1=(Nr*(Nr+1))/2
            Nr2=Nr**2
            PRINT*, NR, Nr1, Nr2
            ALLOCATE(A2A_OP%IE_OP%SERIES(IE_LP:IE_RR))
            
            CALL ALLOCATE_SERIES(Nterms, Nr1, A2A_OP%IE_OP%SERIES(IE_LP))
            CALL ALLOCATE_SERIES(Nterms, Nr1, A2A_OP%IE_OP%SERIES(IE_LT))
            CALL ALLOCATE_SERIES(Nterms, Nr2, A2A_OP%IE_OP%SERIES(IE_LR))
            CALL ALLOCATE_SERIES(Nterms, Nr1, A2A_OP%IE_OP%SERIES(IE_RR))
            
        ENDASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE DUMP_SERIES(SC_COEFFS, mpi)
        COMPLEX(DP), INTENT(IN) :: SC_COEFFS(:,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        IF (mpi%me==0) THEN 
            
            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_LT), "S_LT.dat")

            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_LP), "S_LP.dat")
            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_LR), "S_LR.dat")
            CALL DUMP_ARRAY_CHARACTER(SC_COEFFS(:,IE_RR), "S_RR.dat")
        ENDIF
        CALL FINALIZE_GEMMIE()
        STOP "DUMP SERIES"
    ENDSUBROUTINE

    SUBROUTINE DUMP_SERIES_A2A_1(A2A_OP) 
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER :: K
        ASSOCIATE( SERIES=>A2A_OP%IE_OP%SERIES,&
                mpi=>A2A_OP%IE_OP%mpi)
            IF (mpi%master) THEN
                K=2
                K=MIN(K, SERIES(IE_LP)%Nrr) 
                CALL DUMP_ARRAY_CHARACTER(SERIES(IE_LT)%S(:,K), "S_LT.dat")

                CALL DUMP_ARRAY_CHARACTER(SERIES(IE_LP)%S(:,K), "S_LP.dat")
                CALL DUMP_ARRAY_CHARACTER(SERIES(IE_RR)%S(:,K), "S_RR.dat")

                !PRINT*, "IE_LR", SERIES(IE_LR)%S(1,:)
                K=2
                K=MIN(K, SERIES(IE_LR)%Nrr) 
                CALL DUMP_ARRAY_CHARACTER(SERIES(IE_LR)%S(:,K), "S_LR.dat")
                IF (SERIES(IE_LR)%Nrr>2) &
                    CALL DUMP_ARRAY_CHARACTER(SERIES(IE_LR)%S(:,3), "S_LR2.dat")

            ENDIF
        ENDASSOCIATE
        CALL FINALIZE_GEMMIE()
        STOP "DUMP SERIES"
    ENDSUBROUTINE

    SUBROUTINE DUMP_SCALARS_A2A_1(A2A_OP) 
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        ASSOCIATE( GR_TABLE=>A2A_OP%IE_OP%GR_TABLE,&
                mpi=>A2A_OP%IE_OP%mpi)
            IF (mpi%master) THEN 
                CALL DUMP_SCALAR(GR_TABLE,IE_LT,"Q_1"//"GT.dat",1)
                CALL DUMP_SCALAR(GR_TABLE,IE_LR,"Q_1"//"GLR.dat",1)
                CALL DUMP_SCALAR(GR_TABLE,IE_LP,"Q_1"//"GP.dat",1)
                CALL DUMP_SCALAR(GR_TABLE,IE_RR,"Q_1"//"GRR.dat",1)
                IF (GR_TABLE%TF(1)%Nrr>1) THEN
                    CALL DUMP_SCALAR(GR_TABLE,IE_LT,"Q_2"//"GT.dat",2)
                    CALL DUMP_SCALAR(GR_TABLE,IE_LR,"Q_2"//"GLR.dat",2)
                    CALL DUMP_SCALAR(GR_TABLE,IE_LP,"Q_2"//"GP.dat",2)
                    CALL DUMP_SCALAR(GR_TABLE,IE_RR,"Q_2"//"GRR.dat",2)
                ENDIF
                IF (GR_TABLE%TF(1)%Nrr>2) THEN
                    CALL DUMP_SCALAR(GR_TABLE,IE_LT,"Q_3"//"GT.dat",3)
                    CALL DUMP_SCALAR(GR_TABLE,IE_LR,"Q_3"//"GLR.dat",3)
                    CALL DUMP_SCALAR(GR_TABLE,IE_LP,"Q_3"//"GP.dat",3)
                    CALL DUMP_SCALAR(GR_TABLE,IE_RR,"Q_3"//"GRR.dat",3)
                ENDIF
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_A2A_COMPONENTS_LATERALLY(A2A_OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        INTEGER(C_INT64_T) :: cells(A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        COMPLEX(DP) :: tensor_elems(A2A_OP%IE_OP%TN_rr,&
                A2A_OP%IE_OP%GR_TABLE%TABLE%L_MAP%max_chunk_size)
        INTEGER :: shifts(0: A2A_OP%IE_OP%mpi%comm_size)

        INTEGER :: Iphi, Itheta_r, Itheta_s
        INTEGER ::  J , KK,   I2, Ikind, K_chunk, L_chunk
        INTEGER :: pack_shifts(A2A_TT:A2A_PR_T)
        TYPE (CACHED_DTHETA_SINES_ARRAY) :: H_SIN_DTHETA
        TYPE (CACHED_DTHETA_SINES_ARRAY) :: H_SIN_DTHETA2
        INTEGER :: tot_counter(0:2)
        ASSOCIATE(Nr=>A2A_OP%IE_OP%Domain%Nr,  &
                Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, &
                Ntheta=>A2A_OP%IE_OP%GRID_LAT%Ntheta,&
                GRID=>A2A_OP%IE_OP%GRID_LAT,&
                INT_GRID=>A2A_OP%IE_OP%INT_GRID_LAT,&
                INT_GRID2=>A2A_OP%IE_OP%INT_GRID_LAT2,&
                GR_TABLE=>A2A_OP%IE_OP%GR_TABLE,&
                TABLE=>A2A_OP%IE_OP%GR_TABLE%TABLE,&
                mpi=>A2A_OP%IE_OP%mpi )


            IF (Nphi_op(1) <= Nphi_op(2)) THEN
                ALLOCATE(A2A_OP%G_lin(A2A_OP%L,  &
                    Nphi_op(1):Nphi_op(2),  P_A2A_TT:P_A2A_RR))

                A2A_OP%G_lin=C_ZERO
                ALLOCATE(A2A_OP%G_sq(A2A_OP%Ns, A2A_OP%Ns, &
                    Nphi_op(1):Nphi_op(2), P_A2A_TP:P_A2A_PR))
                A2A_OP%G_sq=C_ZERO
            ENDIF


            H_SIN_DTHETA=INIT_CACHED_DTHETA_SINES_ARRAY(MAX(GRID%Ntheta2, &
                MIN_SIN_DTHETA_CACHE_SIZE), SIN_DTHETA_MIN_NODES_N)
            H_SIN_DTHETA2=INIT_CACHED_DTHETA_SINES_ARRAY(MAX(GRID%Ntheta2, &
                MIN_SIN_DTHETA_CACHE_SIZE), SIN_DTHETA_MIN_NODES_N)

            pack_shifts=PREPARE_PACK_SHIFTS(Nr)

            DO Ikind=1, SIZE(TABLE%L_MAP%counters)
                K_chunk=1
                CHUNKS_N: DO WHILE (K_chunk>0) 
                    CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi,&
                        [0, Ikind], K_chunk, cells, L_chunk, shifts)
                    IF (shifts(mpi%comm_size) <=0 ) EXIT CHUNKS_N
                    !$OMP  PARALLEL DEFAULT(SHARED), PRIVATE(KK, Iphi, Itheta_s, Itheta_r, I2, J) 
                    !$OMP  DO SCHEDULE(GUIDED) 
                    DO KK=1, L_chunk
                        CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                            Itheta_r, I2, J)

                        tensor_elems(:,KK) = INTEGRATE_G_COMPONENTS_DOUBLE(&
                            &NR, GR_TABLE%TF,TABLE,Iphi-1,GRID%dphi,&
                            &GRID%thetas(Itheta_s-1:Itheta_s),&
                            &GRID%thetas(Itheta_r-1:Itheta_r),&
                            Itheta_s, Itheta_r,&
                            INT_GRID(J),&
                            INT_GRID2(J),&
                            H_SIN_DTHETA, H_SIN_DTHETA2)

                    ENDDO
                    !$OMP END DO
                    !$OMP END PARALLEL 
                    CALL REPACK_OUTPUT_OF_DOUBLE_INTEGRATION(Nr, pack_shifts, GRID, TABLE, mpi, &
                        & [0, Ikind], K_chunk, tensor_elems, shifts,  A2A_OP%G_lin, A2A_OP%G_sq)
                ENDDO CHUNKS_N
            ENDDO

            tot_counter(0)=H_SIN_DTHETA%collisions
            tot_counter(1)=H_SIN_DTHETA%calcs
            tot_counter(2)=H_SIN_DTHETA%calls
            CALL GET_ARRAY_SUM(tot_counter, mpi%comm)
            IF (mpi%master) THEN 
                PRINT *, "%Hashed sines:",  tot_counter,  tot_counter(0)/REAL(tot_counter(1))
            ENDIF

        ENDASSOCIATE
    ENDSUBROUTINE


    FUNCTION GET_LAYER_VR(Layer) RESULT(RES)
        TYPE(SPHERICAL_LAYER_TYPE), INTENT(IN) :: Layer
        REAL(DP) :: RES
        RES=(Layer%r2**3*Layer%s*(Layer%s**2-3.0_DP*Layer%s+3.0_DP))/3e0_DP
    ENDFUNCTION

    SUBROUTINE CALC_FFT_A2A(A2A_OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        ASSOCIATE(G_lin=>A2A_OP%G_lin, G_sq=>A2A_OP%G_sq, &
                IE_OP=>A2A_OP%IE_OP, FFT_calc=>A2A_OP%IE_OP%FFT_calc )
        IF (IE_OP%GRID_LAT%Nphi_loc(1) <= IE_OP%GRID_LAT%Nphi_loc(2)) THEN
            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                FFT_calc, FFT_FWD, SET_SYMM, G_lin(:,:,P_A2A_TT)) 

            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                FFT_calc, FFT_FWD, SET_SYMM, G_lin(:,:,P_A2A_PP)) 

            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                FFT_calc, FFT_FWD, SET_SYMM, G_lin(:,:,P_A2A_RR))

            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                FFT_calc, FFT_FWD, SET_ASYM, G_sq(:,:,:,P_A2A_TP)) 

            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                FFT_calc, FFT_FWD, SET_SYMM, G_sq(:,:,:,P_A2A_TR))

            CALL CALC_FFT_FOR_LARGE_ARRAY( &
                FFT_calc, FFT_FWD, SET_ASYM, G_sq(:,:,:,P_A2A_PR))
        ELSE
            CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%L, &
                FFT_calc, FFT_FWD, SET_SYMM) 

            CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%L,&
                FFT_calc, FFT_FWD, SET_SYMM) 

            CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%L,&
                FFT_calc, FFT_FWD, SET_SYMM)

            CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%Ns2, &
                FFT_calc, FFT_FWD, SET_ASYM) 

            CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%Ns2, &
                FFT_calc, FFT_FWD, SET_SYMM)

            CALL CALC_FFT_FOR_LARGE_ARRAY(A2A_OP%Ns2, &
                FFT_calc, FFT_FWD, SET_ASYM) 
        ENDIF
    ENDASSOCIATE
    ENDSUBROUTINE



    SUBROUTINE GATHER_TENSOR(A2A_OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        COMPLEX(DP) :: G1(A2A_OP%L,  A2A_OP%IE_OP%GRID_LAT%Nphi, 3)
        COMPLEX(DP) :: G2(A2A_OP%Ns, A2A_OP%Ns,  A2A_OP%IE_OP%GRID_LAT%Nphi, 3)
        INTEGER :: Ir1, Ir2, It1, It2, Iphi, Itt
        INTEGER :: J1, J2, J
        REAL(DP) :: v_mult
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                G_lin=>A2A_OP%G_lin, G_sq=>A2A_OP%G_sq)
            IF (Nphi_op(1) <= Nphi_op(2)) THEN
                G1(:,IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2), : )=G_lin
                G2(:,:,IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2),: )=G_sq
            ENDIF
            CALL GATHER_ARRAY(G1(:,:,1), IE_OP%mpi)
            CALL GATHER_ARRAY(G1(:,:,2), IE_OP%mpi)
            CALL GATHER_ARRAY(G1(:,:,3), IE_OP%mpi)

            CALL GATHER_ARRAY(G2(:,:,:,1), IE_OP%mpi)
            CALL GATHER_ARRAY(G2(:,:,:,2), IE_OP%mpi)
            CALL GATHER_ARRAY(G2(:,:,:,3), IE_OP%mpi)

            IF (ALLOCATED(A2A_OP%G)) DEALLOCATE(A2A_OP%G)
            ALLOCATE(A2A_OP%G(IE_OP%Domain%Nr, IE_OP%Domain%Nr,&
                IE_OP%GRID_LAT%Ntheta, IE_OP%GRID_LAT%Ntheta, 6, IE_OP%GRID_LAT%Nphi))
            DO Iphi=1, IE_OP%GRID_LAT%Nphi
                DO It1=1, IE_OP%GRID_LAT%Ntheta
                    DO It2=1, It1
                        Itt=It2+(It1*(It1-1))/2
                        DO Ir1=1, IE_OP%Domain%Nr
                            DO Ir2=1, IE_OP%Domain%Nr
                                J1=It1+(Ir1-1)*IE_OP%GRID_LAT%Ntheta
                                J2=It2+(Ir2-1)*IE_OP%GRID_LAT%Ntheta

                                v_mult=A2A_OP%sq_v_r(Ir1)*A2A_OP%sq_v_r(Ir1)*&
                                    A2A_OP%sq_v_lat(It1)*A2A_OP%sq_v_lat(It2)/&
                                    IE_OP%rad_op%Layers(Ir1)%Spherical_Layer%r2/&
                                    IE_OP%rad_op%Layers(Ir1)%Spherical_Layer%s/&
                                    A2A_OP%IE_OP%bkg%ProblemRadius

            !                    v_mult=R_ONE

                                J=MIN(J1,J2)+((MAX(J1,J2)*(MAX(J1,J2)-1)))/2
                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_TT, Iphi) = G1(J, Iphi, P_A2A_TT)/v_mult
                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_PP, Iphi) = G1(J, Iphi, P_A2A_PP)/v_mult
                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_RR, Iphi) = G1(J, Iphi, P_A2A_RR)/v_mult

                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_TP, Iphi) = G2(J1, J2, Iphi, P_A2A_TP)/v_mult
                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_TR, Iphi) = G2(J1, J2, Iphi, P_A2A_TR)/v_mult
                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_PR, Iphi) = G2(J1, J2, Iphi, P_A2A_PR)/v_mult
                            ENDDO
                        ENDDO

                    ENDDO
                    DO It2=It1+1, IE_OP%GRID_LAT%Ntheta
                        Itt=It1+(It2*(It2-1))/2
                        DO Ir1=1, IE_OP%Domain%Nr
                            DO Ir2=1, IE_OP%Domain%Nr
                                
                                J1=It1+(Ir1-1)*IE_OP%GRID_LAT%Ntheta
                                J2=It2+(Ir2-1)*IE_OP%GRID_LAT%Ntheta

                                v_mult=A2A_OP%sq_v_r(Ir1)*A2A_OP%sq_v_r(Ir1)*&
                                    A2A_OP%sq_v_lat(It1)*A2A_OP%sq_v_lat(It2)/&
                                    IE_OP%rad_op%Layers(Ir1)%Spherical_Layer%r2/&
                                    IE_OP%rad_op%Layers(Ir1)%Spherical_Layer%s/&
                                    A2A_OP%IE_OP%bkg%ProblemRadius

!                                v_mult=R_ONE

                                J=MIN(J1,J2)+((MAX(J1,J2)*(MAX(J1,J2)-1)))/2
                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_TT, Iphi) = G1(J, Iphi, P_A2A_TT)/v_mult
                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_PP, Iphi) = G1(J, Iphi, P_A2A_PP)/v_mult
                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_RR, Iphi) = G1(J, Iphi, P_A2A_RR)/v_mult

                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_TP, Iphi) = G2(J1, J2, Iphi, P_A2A_TP)/v_mult
                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_TR, Iphi) = G2(J1, J2, Iphi, P_A2A_TR)/v_mult
                                A2A_OP%G(Ir2, Ir1, It1, It2, A2A_PR, Iphi) = G2(J1, J2, Iphi, P_A2A_PR)/v_mult
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE
    
    FUNCTION AT_THIS_PROC(I, bnd) RESULT(RES)
        INTEGER, INTENT(IN):: I
        INTEGER, INTENT(IN) :: bnd(2)
        LOGICAL :: RES
        RES= I>=bnd(1) .AND. I<=bnd(2)
    ENDFUNCTION

    SUBROUTINE PRINT_IE_FOR_CMP(A2A_OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        REAL(DP) :: v_mult
        INTEGER :: Itheta1, Itheta2
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                G_lin=>A2A_OP%G_lin, G_sq=>A2A_OP%G_sq, G=>A2A_OP%G)
        IF (AT_THIS_PROC(1, Nphi_op)) THEN
            
            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                Itheta1=IE_OP%GRID_LAT%Ntheta/2
            ELSE
                Itheta1=1
            ENDIF
            v_mult=A2A_OP%sq_v_r(1)**2*A2A_OP%sq_v_lat(Itheta1)**2/&
                IE_OP%rad_op%Layers(1)%Spherical_Layer%r2/&
                IE_OP%rad_op%Layers(1)%Spherical_Layer%s

            Itheta2=Itheta1+(Itheta1*(Itheta1-1))/2

            PRINT*, "=======================MATCH======================="
            PRINT*, "G_TT:",   G_lin(Itheta2,1 ,P_A2A_TT)/v_mult
            PRINT*, "G_PP:",   G_lin(Itheta2, 1 ,P_A2A_PP)/v_mult
            PRINT*, "G_RR:",   G_lin(Itheta2, 1 ,P_A2A_RR)/v_mult
            PRINT*, "G_TP:",   G_sq(Itheta1, Itheta1,  1 ,P_A2A_TP)/v_mult
            PRINT*, "G_TR:",   G_sq(Itheta1, Itheta1,  1 ,P_A2A_TR)/v_mult
            PRINT*, "G_PR:",   G_sq(Itheta1, Itheta1,  1 ,P_A2A_PR)/v_mult
            PRINT*, "=====================   ========================="
            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                Itheta2=Itheta1+(Itheta1*(Itheta1+1))/2
            PRINT*, "======================= NEXT THETA======================="
            PRINT*, "G_TT:",   G_lin(Itheta2,1 ,P_A2A_TT)/v_mult
            PRINT*, "G_PP:",   G_lin(Itheta2, 1 ,P_A2A_PP)/v_mult
            PRINT*, "G_RR:",   G_lin(Itheta2, 1 ,P_A2A_RR)/v_mult
            PRINT*, "G_TP:",   G_sq(Itheta1, Itheta1+1,  1 ,P_A2A_TP)/v_mult
            PRINT*, "G_TR:",   G_sq(Itheta1, Itheta1+1,  1 ,P_A2A_TR)/v_mult
            PRINT*, "G_PR:",   G_sq(Itheta1, Itheta1+1,  1 ,P_A2A_PR)/v_mult
            PRINT*, "=====================   ========================="
        ENDIF
        ENDIF
        CALL SLEEP(1)        
        CALL BARRIER(IE_OP)
        IF (AT_THIS_PROC(2, IE_OP%GRID_LAT%Nphi_loc)) THEN
            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                Itheta1=IE_OP%GRID_LAT%Ntheta/2
            ELSE
                Itheta1=1
            ENDIF
            v_mult=A2A_OP%sq_v_r(1)**2*A2A_OP%sq_v_lat(Itheta1)**2/&
                IE_OP%rad_op%Layers(1)%Spherical_Layer%r2/&
                IE_OP%rad_op%Layers(1)%Spherical_Layer%s
            Itheta2=Itheta1+(Itheta1*(Itheta1-1))/2
            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                Itheta2=Itheta1+(Itheta1*(Itheta1+1))/2
            PRINT*, "======================= NEXT DIAG======================="
                PRINT*, "G_TT:",   G_lin(Itheta2,2 ,P_A2A_TT)/v_mult
                PRINT*, "G_PP:",   G_lin(Itheta2, 2 ,P_A2A_PP)/v_mult
                PRINT*, "G_RR:",   G_lin(Itheta2, 2 ,P_A2A_RR)/v_mult
                PRINT*, "G_TP:",   G_sq(Itheta1, Itheta1+1,  2 ,P_A2A_TP)/v_mult
                PRINT*, "G_TR:",   G_sq(Itheta1, Itheta1+1,  2 ,P_A2A_TR)/v_mult
                PRINT*, "G_PR:",   G_sq(Itheta1, Itheta1+1,  2 ,P_A2A_PR)/v_mult
            PRINT*, "=====================   ========================="
            ENDIF
        ENDIF
    ENDASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE DUMP_TENSOR_COMPONENT(A2A_OP, I_cmp,  fname)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: I_cmp
        INTEGER :: N_dims(5) 
        CHARACTER(len=*), INTENT(IN):: fname
        IF (A2A_OP%IE_OP%mpi%me == 0) THEN 
            N_dims(1)=SIZE(A2A_OP%G,1)
            N_dims(2)=SIZE(A2A_OP%G,2)
            N_dims(3)=SIZE(A2A_OP%G,3)
            N_dims(4)=SIZE(A2A_OP%G,4)
            N_dims(5)=SIZE(A2A_OP%G,6)
            CALL DUMP_ARRAY_COMPLEX(N_dims, A2A_OP%G(:, :, :,:, I_cmp, :), fname)
        ENDIF
    ENDSUBROUTINE

#ifdef old
    SUBROUTINE DUMP_BEFORE_AFTER_FFT(A2A_OP)
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP

        CALL PRINT_IE_FOR_CMP2(A2A_OP, 1)
        CALL SLEEP(1)
        CALL BARRIER(A2A_OP)
        CALL PRINT_IE_FOR_CMP2(A2A_OP, 20)
        CALL SLEEP(1)
        CALL BARRIER(A2A_OP)
        CALL PRINT_IE_FOR_CMP2(A2A_OP, A2A_OP%IE_OP%GRID_LAT%Nphi)
        CALL SLEEP(1)
        CALL BARRIER(A2A_OP)
        CALL PRINT_IE_FOR_CMP2(A2A_OP, A2A_OP%IE_OP%GRID_LAT%Nphi-1)

        CALL SLEEP(1)
        CALL BARRIER(A2A_OP)
        CALL GATHER_TENSOR(A2A_OP)

        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_TT, "G_THETA_THETA_NO_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_PP, "G_PHI_PHI_NO_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_RR, "G_R_R_NO_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_TP, "G_THETA_PHI_NO_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_TR, "G_THETA_R_NO_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_PR, "G_PHI_R_NO_FFT.bin")
                                          
        CALL CALC_FFT_A2A(A2A_OP)

        CALL PRINT_IE_FOR_CMP2(A2A_OP, 1)
        CALL PRINT_IE_FOR_CMP2(A2A_OP, 20)
        CALL PRINT_IE_FOR_CMP2(A2A_OP, A2A_OP%IE_OP%GRID_LAT%Nphi)

        CALL LOGGER("FFT IS DONE")
        CALL GATHER_TENSOR(A2A_OP)

        
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_TT, "G_THETA_THETA_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_PP, "G_PHI_PHI_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_RR, "G_R_R_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_TP, "G_THETA_PHI_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_TR, "G_THETA_R_FFT.bin")
        CALL DUMP_TENSOR_COMPONENT(A2A_OP, A2A_PR, "G_PHI_R_FFT.bin")
        
        CALL LOGGER("DUMP FFT BEFORE AFTER IS DONE")
        CALL FINALIZE_GEMMIE()
        STOP 
    ENDSUBROUTINE
#endif
    SUBROUTINE PRINT_IE_FOR_CMP2(A2A_OP, Iphi)
        TYPE (OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        INTEGER, INTENT(IN) :: Iphi
        REAL(DP) :: v_mult
        INTEGER :: Itheta1, Itheta2, It2
        ASSOCIATE(Nphi_op=>A2A_OP%IE_OP%GRID_LAT%Nphi_loc, IE_OP=>A2A_OP%IE_OP,&
                G_lin=>A2A_OP%G_lin, G_sq=>A2A_OP%G_sq, G=>A2A_OP%G)
        IF (AT_THIS_PROC(Iphi, Nphi_op)) THEN
            
            Itheta1=1
            It2=1
            v_mult=1

            v_mult=A2A_OP%sq_v_r(1)**2*A2A_OP%sq_v_lat(Itheta1)*A2A_OP%sq_v_lat(It2)/&
                IE_OP%rad_op%Layers(1)%Spherical_Layer%r2/&
                IE_OP%rad_op%Layers(1)%Spherical_Layer%s

            Itheta2=Itheta1+(It2*(It2-1))/2

            PRINT*, "=======================AT Iphi=", Iphi
            PRINT*, "======================= THETA:", Itheta1,  " ======================="
            PRINT*, "G_TT:",   G_lin(Itheta2, Iphi ,P_A2A_TT)/v_mult
            PRINT*, "G_PP:",   G_lin(Itheta2, Iphi ,P_A2A_PP)/v_mult
            PRINT*, "G_RR:",   G_lin(Itheta2, Iphi ,P_A2A_RR)/v_mult
            PRINT*, "G_TP:",   G_sq(Itheta1, It2,  Iphi ,P_A2A_TP)/v_mult
            PRINT*, "G_TR:",   G_sq(Itheta1, It2,  Iphi ,P_A2A_TR)/v_mult
            PRINT*, "G_PR:",   G_sq(Itheta1, It2,  Iphi ,P_A2A_PR)/v_mult
            PRINT*, "=====================   ========================="
#define ttt
#ifdef ttt
            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                It2=IE_OP%GRID_LAT%Ntheta/2
                
                v_mult=A2A_OP%sq_v_r(1)**2*A2A_OP%sq_v_lat(Itheta1)*A2A_OP%sq_v_lat(It2)/&
                    IE_OP%rad_op%Layers(1)%Spherical_Layer%r2/&
                    IE_OP%rad_op%Layers(1)%Spherical_Layer%s

                Itheta2=Itheta1+(It2*(It2-1))/2
                PRINT*, "======================= THETA:", It2,  " ======================="
                PRINT*, "G_TT:",   G_lin(Itheta2, Iphi ,P_A2A_TT)/v_mult
                PRINT*, "G_PP:",   G_lin(Itheta2, Iphi ,P_A2A_PP)/v_mult
                PRINT*, "G_RR:",   G_lin(Itheta2, Iphi ,P_A2A_RR)/v_mult
                PRINT*, "G_TP:",   G_sq(Itheta1, It2,  Iphi ,P_A2A_TP)/v_mult
                PRINT*, "G_TR:",   G_sq(Itheta1, It2,  Iphi ,P_A2A_TR)/v_mult
                PRINT*, "G_PR:",   G_sq(Itheta1, It2,  Iphi ,P_A2A_PR)/v_mult
                PRINT*, "=====================   ========================="
            ENDIF

            IF (IE_OP%GRID_LAT%Ntheta>1) THEN 
                It2=IE_OP%GRID_LAT%Ntheta
                
                v_mult=A2A_OP%sq_v_r(1)**2*A2A_OP%sq_v_lat(Itheta1)*A2A_OP%sq_v_lat(It2)/&
                    IE_OP%rad_op%Layers(1)%Spherical_Layer%r2/&
                    IE_OP%rad_op%Layers(1)%Spherical_Layer%s

                Itheta2=Itheta1+(It2*(It2-1))/2
                PRINT*, "======================= THETA:", It2,  " ======================="
                PRINT*, "G_TT:",   G_lin(Itheta2, Iphi ,P_A2A_TT)/v_mult
                PRINT*, "G_PP:",   G_lin(Itheta2, Iphi ,P_A2A_PP)/v_mult
                PRINT*, "G_RR:",   G_lin(Itheta2, Iphi ,P_A2A_RR)/v_mult
                PRINT*, "G_TP:",   G_sq(Itheta1, It2,  Iphi ,P_A2A_TP)/v_mult
                PRINT*, "G_TR:",   G_sq(Itheta1, It2,  Iphi ,P_A2A_TR)/v_mult
                PRINT*, "G_PR:",   G_sq(Itheta1, It2,  Iphi ,P_A2A_PR)/v_mult
                PRINT*, "=====================   ========================="
            ENDIF
#endif
        ENDIF
    ENDASSOCIATE
    ENDSUBROUTINE
ENDMODULE 
