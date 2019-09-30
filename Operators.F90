MODULE  OPERATORS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE

    USE RADIAL_DATA_TYPES_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE ANALYTICAL_INTEGRATION_MODULE
    USE Lateral_Integration_Utilities
    USE TABLE_FUNCTIONS
    USE EXPAND_GREEN_SCALARS_MODULE, ONLY: SINGULARITY_GPP_COEFFS=>EXPAND_LOG_COS,&
                                           ASSYMP_COS_EXPAND
    USE DOUBLE_LATERAL_INTEGRATION_MODULE

    USE SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    IMPLICIT NONE
      TYPE OPERATOR_A2A
          INTEGER:: Nterms !Number of terms in series
          TYPE(ANOMALY_SHAPE_TYPE)::anomaly
          TYPE(GRID_TRIGONOMETRY) :: GRID_LAT
          TYPE(INTEGRATION_NODES_GRID), ALLOCATABLE :: INT_GRID_LAT(:)
          TYPE (GREEN_SCALARS_TABLE_TYPE) ::GR_TABLE
          COMPLEX(DP),ALLOCATABLE :: SC_COEFFS(:,:) !SC_COEFFS(Nterms,4)
          COMPLEX(DP), ALLOCATABLE ::G(:,:,:,:,:,:)
          TYPE(MPI_POSITION_TYPE)::mpi
      ENDTYPE
      INTEGER, PARAMETER ::    IE_LP=1
      INTEGER, PARAMETER ::    IE_LT=2
      INTEGER, PARAMETER ::    IE_LR=3
      INTEGER, PARAMETER ::    IE_RR=4

      INTEGER, PARAMETER ::    IE_LT_LAT_F(*)=[1, 2]!, 3, 4]
      INTEGER, PARAMETER ::    IE_LP_LAT_F(*)=[1, 2]!, 3, 4]
      INTEGER, PARAMETER ::    IE_LR_LAT_F(3)=[5, 6, 7]
      INTEGER, PARAMETER ::    IE_RR_LAT_F(1)=[8]
CONTAINS
      SUBROUTINE PREPARE_OPERATOR_A2A(anomaly,Ng_s,Ng_r, Nterms,IE_OP)
          TYPE(ANOMALY_SHAPE_TYPE), INTENT(IN)::anomaly
          INTEGER, INTENT(IN) :: Ng_s, Ng_r
          INTEGER, INTENT(IN) :: Nterms
          TYPE (OPERATOR_A2A), INTENT(OUT) :: IE_OP
          REAL(DP)::s
          INTEGER::Nt, Nr, Nphi
          Nt=SIZE(anomaly%thetas)-1
          Nr=SIZE(anomaly%r)-1
            
          IF (Anomaly%GLOBE) THEN
                Nphi=Anomaly%Nphi/2
            ELSE
                Nphi=Anomaly%Nphi
            ENDIF

          IE_OP%Anomaly=anomaly
          s=MINVAL(R_ONE-anomaly%r(0:Nr-1)/anomaly%r(1:Nr))
          IE_OP%GRID_LAT=LOAD_GRID_TRIGONOMETRY(anomaly%dphi,anomaly%thetas,Nphi)

          ALLOCATE(IE_OP%INT_GRID_LAT(1))
          IE_OP%INT_GRID_LAT(1)%WN_phi=PREPARE_PHI_WEIGHTS_NODES(anomaly%dphi,0,Nphi-1,Ng_s,Ng_r)
          IE_OP%INT_GRID_LAT(1)%WN_theta=PREPARE_THETA_WEIGHTS_NODES(anomaly%thetas,0, Nphi-1,0,Nt-1,Ng_s,Ng_r)

          IE_OP%Nterms=Nterms-10
#ifndef MPI 
          IE_OP%GR_TABLE=PREPARE_GREENS_SCALARS_TABLE(IE_OP%GRID_LAT,s,IE_OP%Nterms, 0, -1,4)
#else
#endif
          ALLOCATE(IE_OP%G(Nr,Nr,Nt,Nt,6,Nphi))
          ALLOCATE(IE_OP%SC_COEFFS(IE_OP%Nterms,4))
          ! CREATE FFT PLANS ....
      ENDSUBROUTINE

      SUBROUTINE CALCULATE_A2A(anomaly,bkg,IE_OP)
          TYPE(BACKGROUND_TYPE), INTENT(IN)::BKG
          TYPE(RADIAL_ANOMALY_TYPE), INTENT(IN) ::Anomaly
          TYPE (OPERATOR_A2A), INTENT(INOUT) :: IE_OP
          COMPLEX(DP) :: G(IE_OP%GRID_LAT%Ntheta,&
              IE_OP%GRID_LAT%Ntheta, IE_OP%GRID_LAT%Nphi)
          INTEGER::I,Ir1,Ir2,J
          COMPLEX(DP)::GpA
          REAL(DP)::r0
          COMPLEX(DP)::sigma0
          PROCEDURE(REAL_FUNC),POINTER :: FUNC_ZERO=>REAL_ZERO_CONST
          PROCEDURE(REAL_FUNC),POINTER :: DERIV_GPP=>SINGULARITY_GPP
          PROCEDURE(ASSYMP_COS_EXPAND), POINTER :: COEFFS_GPP=>SINGULARITY_GPP_COEFFS


          r0=bkg%Layers(bkg%Nl-1)%r2
          sigma0=bkg%Layers(bkg%Nl-1)%c_sigma
          DO Ir1=1,IE_OP%Anomaly%Nr
              DO Ir2=1,IE_OP%Anomaly%Nr
                  IF (Ir1==Ir2) THEN 
                      GpA=G_LAT_P_ASSYMPTOTIC(r0,Anomaly%Layers(Ir1)%Spherical_Layer%s,sigma0)
                      GpA=GpA/PI4
                      IE_OP%SC_COEFFS=INTEGRATE_MATCH_SINGULAR_PART_ALL(Anomaly%Layers(Ir1),IE_OP%Nterms)
                      IE_OP%SC_COEFFS=IE_OP%SC_COEFFS+&
                          INTEGRATE_MATCH_SMOOTH_PART2(bkg,Anomaly%Layers(Ir1),IE_OP%Nterms)
                  ELSE
                      GpA=C_ZERO
                  ENDIF
                  FORALL (I=1:IE_OP%Nterms)
                      IE_OP%SC_COEFFS(I,IE_LP) = IE_OP%SC_COEFFS(I,IE_LP)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                      IE_OP%SC_COEFFS(I,IE_LT) = IE_OP%SC_COEFFS(I,IE_LT)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                      IE_OP%SC_COEFFS(I,IE_LR) = IE_OP%SC_COEFFS(I,IE_LR)*(C_TWO*I+C_ONE)/PI4
                      IE_OP%SC_COEFFS(I,IE_RR) = IE_OP%SC_COEFFS(I,IE_RR)*(C_TWO*I+C_ONE)/PI4
                  ENDFORALL
                CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LT),&
                      IE_OP%GR_TABLE, IE_LT, IE_LT_LAT_F )

                  CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LP),&
                      IE_OP%GR_TABLE, IE_LP, IE_LP_LAT_F,&
                      GpA, COEFFS_GPP, DERIV_GPP,FUNC_ZERO)
                  !CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_LR),&
                  !    IE_OP%GR_TABLE, IE_LR, IE_LR_LAT_F 

                  !CALL SERIES_TO_TABLE_FUNC(IE_OP%SC_COEFFS(:,IE_RR),&
                  !    IE_OP%GR_TABLE, IE_RR, IE_LP_LAT_F,&
#define test_ie
#ifndef test_ie
                  CALL INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE(&
#else
                      CALL INTEGRATE_TENSOR_COMPONENTS_LATERALLY_SINGLE2(&
#endif
                              IE_OP%GRID_LAT,&
                              IE_OP%INT_GRID_LAT,&
                              IE_OP%GR_TABLE%TABLE,&
                              IE_OP%GR_TABLE%TF,&
                              32,1,&
                              G&
                      )

                          IE_OP%G(Ir2,Ir1,:,:,1,:)=G
                      ENDDO
                  ENDDO

              ENDSUBROUTINE

              PURE FUNCTION SINGULARITY_GPP(x) RESULT(RES)
                  REAL(DP),INTENT(IN)::x
                  REAL(DP)::RES
                  RES=-R_TWO/x
              ENDFUNCTION
END MODULE  OPERATORS_MODULE
