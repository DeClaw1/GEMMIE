
    ELEMENTAL FUNCTION INTEGRATION_FOR_SMALL_KR_G_LAT_P(Layer,n) RESULT(RES)
            TYPE (ANOMALY_LAYER_TYPE),INTENT(IN)::Layer
            INTEGER,INTENT(IN)::n
            COMPLEX(DP)::RES
            INCLUDE "include/Radial/Double/COEFFS_G_LAT_P_KR_15_INC.F90"
            COMPLEX(DP)::COEFFS(0:N_COEFF_LAT_P)
            COMPLEX(DP)::A,B,C,U,U2
            REAL(DP)::T,ss
            ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                &s=>Layer%Spherical_Layer%s,&
                &r=>Layer%Spherical_Layer%r2,&
                &sn=>Layer%sn(n),&
                &k2=>Layer%Spherical_Layer%k2)
                T=R_ONE/n
                ss=s
                U=z*T
                INCLUDE "include/Radial/Double/call_COEFFS_G_LAT_P_KR_15_INC.F90"
                U2=U*U
                C=COMPUTE_POLYNOMIAL(COEFFS,U2)
                RES=C_IONE*C*r**Z_POW_LAT_P*k2**((Z_POW_LAT_P-CORR_K2_LAT_P)/2)

            ENDASSOCIATE
    ENDFUNCTION
