
    ELEMENTAL FUNCTION INTEGRATE_FOR_G_LAT_Z_SMALL_SN(Layer,n) RESULT(RES)
            TYPE (ANOMALY_LAYER_TYPE),INTENT(IN)::Layer
            INTEGER,INTENT(IN)::n
            COMPLEX(DP)::RES
            INCLUDE 'include/Radial/Double/COEFFS_G_LAT_Z_S_15_INC.F90'
            COMPLEX(DP)::U,V,ck,cl,cs,R(4),A
            ASSOCIATE(s=>Layer%Spherical_Layer%s,&
                &z=>Layer%Spherical_Layer%z2,&
                &Rj=>Layer%Spherical_Layer%Rj2(n),&
                &Rh=>Layer%Spherical_Layer%Rh2(n))
                cs=s
                U=s*z
                V=s*n

                R(1)=COMPUTE_POLYNOMIAL(EXPAND_S_LAT_Z_A1,cs,V,U)
                R(2)=COMPUTE_POLYNOMIAL(EXPAND_S_LAT_Z_A2,cs,V,U)
                R(3)=COMPUTE_POLYNOMIAL(EXPAND_S_LAT_Z_A3,cs,V,U)
                R(4)=COMPUTE_POLYNOMIAL(EXPAND_S_LAT_Z_A4,cs,V,U)

                R(1)=R(1)*z
                R(2)=R(2)*Rj*z*z
                R(3)=R(3)*Rh
                R(4)=R(4)*Rj*Rh*z
                
                A=C_IONE/(z*z*Rj-Rh)
                A=A*z**(R_pow_LAT_Z-2)
                A=A*s**(s_pow_LAT_Z)

                RES=A*SUM(R)
                  ENDASSOCIATE
    ENDFUNCTION
