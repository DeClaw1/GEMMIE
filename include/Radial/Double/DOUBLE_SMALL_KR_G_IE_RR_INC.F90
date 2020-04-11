
    PURE FUNCTION INTEGRATION_FOR_SMALL_KR_G_IE_RR(Layer,n) RESULT(RES)
            TYPE (OPERATOR_LAYER_TYPE),INTENT(IN)::Layer
            INTEGER,INTENT(IN)::n
            COMPLEX(DP)::RES
            INCLUDE "include/Radial/Double/COEFFS_G_IE_RR_KR_15_INC.F90"
            !INCLUDE "include/Radial/Double/COEFFS_G_IE_RR_KR_15_INC.F90.01"
            COMPLEX(DP)::COEFFS(0:N_COEFF_IE_RR)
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
                INCLUDE "include/Radial/Double/call_COEFFS_G_IE_RR_KR_15_INC.F90"
                U2=U*U
                C=COMPUTE_POLYNOMIAL(COEFFS,U2)
                RES=C*r**Z_POW_IE_RR*k2**((Z_POW_IE_RR-CORR_K2_IE_RR)/2)

            ENDASSOCIATE
    ENDFUNCTION
