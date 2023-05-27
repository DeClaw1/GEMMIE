MODULE PSI_COEFFS_MODULE 
IMPLICIT NONE 
INTEGER,PARAMETER,PRIVATE :: DP=SELECTED_REAL_KIND(15) 
INTEGER,PARAMETER :: N_NORM= 2 




REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_2_0(1:3)=[ -3.0_DP , 3.0_DP , & 
                                              & -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_2_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_2_1(1:3)=[ 3.0_DP , 3.0_DP , & 
                                              & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_2_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_2_0(1:1)=[ -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_2_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_2_1(1:1)=[ 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_2_1 = 0 


REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_2_0(1:2)=[ -0.3333333333333333_DP , -0.3333333333333333_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_2_0 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_2_1(1:3)=[ 0.1333333333333333_DP , 0.4_DP , & 
                                               & 0.4_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_2_1 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_2_0(1:4)=[ -0.3333333333333333_DP , 0.6666666666666666_DP , & 
                                                 & -1.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_2_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_2_1(1:1)=[ 0.1333333333333333_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_2_1 = 4 




REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_3_0(1:4)=[ -15.0_DP , 15.0_DP , & 
                                              & -6.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_3_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_3_1(1:4)=[ 15.0_DP , 15.0_DP , & 
                                              & 6.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_3_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_3_0(1:2)=[ -1.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_3_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_3_1(1:2)=[ 1.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_3_1 = 0 


REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_3_0(1:3)=[ -3.5_DP , -10.5_DP , & 
                                               & -15.75_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_3_0 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_3_1(1:4)=[ 1.0_DP , 6.0_DP , & 
                                               & 15.0_DP , 15.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_3_1 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_3_0(1:5)=[ -3.5_DP , 7.0_DP , & 
                                                 & -15.75_DP , 26.25_DP , & 
                                                 & -26.25_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_3_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_3_1(1:2)=[ 1.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_3_1 = 4 




REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_4_0(1:5)=[ -105.0_DP , 105.0_DP , & 
                                              & -45.0_DP , 10.0_DP , & 
                                              & -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_4_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_4_1(1:5)=[ 105.0_DP , 105.0_DP , & 
                                              & 45.0_DP , 10.0_DP , & 
                                              & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_4_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_4_0(1:3)=[ -3.0_DP , 3.0_DP , & 
                                                & -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_4_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_4_1(1:3)=[ 3.0_DP , 3.0_DP , & 
                                                & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_4_1 = 0 


REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_4_0(1:4)=[ -0.04761904761904762_DP , -0.2857142857142857_DP , & 
                                               & -0.9047619047619048_DP , -1.095238095238095_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_4_0 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_4_1(1:5)=[ 0.01058201058201058_DP , 0.1058201058201058_DP , & 
                                               & 0.4761904761904762_DP , 1.111111111111111_DP , & 
                                               & 1.111111111111111_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_4_1 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_4_0(1:6)=[ -0.04761904761904762_DP , 0.04761904761904762_DP , & 
                                                 & -0.2380952380952381_DP , 0.5714285714285714_DP , & 
                                                 & -1.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_4_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_4_1(1:3)=[ 0.01058201058201058_DP , 0.03174603174603174_DP , & 
                                                 & 0.03174603174603174_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_4_1 = 4 




REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_5_0(1:6)=[ -945.0_DP , 945.0_DP , & 
                                              & -420.0_DP , 105.0_DP , & 
                                              & -15.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_5_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_5_1(1:6)=[ 945.0_DP , 945.0_DP , & 
                                              & 420.0_DP , 105.0_DP , & 
                                              & 15.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_5_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_5_0(1:4)=[ -15.0_DP , 15.0_DP , & 
                                                & -6.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_5_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_5_1(1:4)=[ 15.0_DP , 15.0_DP , & 
                                                & 6.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_5_1 = 0 


REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_5_0(1:5)=[ -0.3666666666666666_DP , -3.666666666666667_DP , & 
                                               & -19.25_DP , -52.25_DP , & 
                                               & -63.25_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_5_0 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_5_1(1:6)=[ 0.06666666666666667_DP , 1.0_DP , & 
                                               & 7.0_DP , 28.0_DP , & 
                                               & 63.0_DP , 63.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_5_1 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_5_0(1:7)=[ -0.3666666666666666_DP , -0.3666666666666666_DP , & 
                                                 & -2.75_DP , 5.5_DP , & 
                                                 & -13.75_DP , 24.75_DP , & 
                                                 & -24.75_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_5_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_5_1(1:4)=[ 0.06666666666666667_DP , 0.4_DP , & 
                                                 & 1.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_5_1 = 4 




REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_6_0(1:7)=[ -10395.0_DP , 10395.0_DP , & 
                                              & -4725.0_DP , 1260.0_DP , & 
                                              & -210.0_DP , 21.0_DP , & 
                                              & -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_6_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_6_1(1:7)=[ 10395.0_DP , 10395.0_DP , & 
                                              & 4725.0_DP , 1260.0_DP , & 
                                              & 210.0_DP , 21.0_DP , & 
                                              & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_6_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_6_0(1:5)=[ -105.0_DP , 105.0_DP , & 
                                                & -45.0_DP , 10.0_DP , & 
                                                & -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_6_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_6_1(1:5)=[ 105.0_DP , 105.0_DP , & 
                                                & 45.0_DP , 10.0_DP , & 
                                                & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_6_1 = 0 


REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_6_0(1:6)=[ -0.00404040404040404_DP , -0.06060606060606061_DP , & 
                                               & -0.4727272727272727_DP , -2.133333333333333_DP , & 
                                               & -5.545454545454546_DP , -6.454545454545454_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_6_0 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_6_1(1:7)=[ 6.216006216006216e-4_DP , 0.01305361305361305_DP , & 
                                               & 0.1305361305361305_DP , 0.7832167832167832_DP , & 
                                               & 2.937062937062937_DP , 6.461538461538462_DP , & 
                                               & 6.461538461538462_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_6_1 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_6_0(1:8)=[ -0.00404040404040404_DP , -0.01616161616161616_DP , & 
                                                 & -0.07272727272727272_DP , 0.0_DP , & 
                                                 & -0.2121212121212121_DP , 0.5454545454545454_DP , & 
                                                 & -1.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_6_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_6_1(1:5)=[ 6.216006216006216e-4_DP , 0.006216006216006216_DP , & 
                                                 & 0.02797202797202797_DP , 0.06526806526806526_DP , & 
                                                 & 0.06526806526806526_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_6_1 = 4 




REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_7_0(1:8)=[ -135135.0_DP , 135135.0_DP , & 
                                              & -62370.0_DP , 17325.0_DP , & 
                                              & -3150.0_DP , 378.0_DP , & 
                                              & -28.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_7_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_7_1(1:8)=[ 135135.0_DP , 135135.0_DP , & 
                                              & 62370.0_DP , 17325.0_DP , & 
                                              & 3150.0_DP , 378.0_DP , & 
                                              & 28.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_7_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_7_0(1:6)=[ -945.0_DP , 945.0_DP , & 
                                                & -420.0_DP , 105.0_DP , & 
                                                & -15.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_7_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_7_1(1:6)=[ 945.0_DP , 945.0_DP , & 
                                                & 420.0_DP , 105.0_DP , & 
                                                & 15.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_7_1 = 0 


REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_7_0(1:7)=[ -0.007936507936507936_DP , -0.1666666666666667_DP , & 
                                               & -1.805555555555556_DP , -11.94444444444444_DP , & 
                                               & -50.25_DP , -125.0833333333333_DP , & 
                                               & -143.0416666666667_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_7_0 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_7_1(1:8)=[ 0.001058201058201058_DP , 0.02962962962962963_DP , & 
                                               & 0.4_DP , 3.333333333333333_DP , & 
                                               & 18.33333333333333_DP , 66.0_DP , & 
                                               & 143.0_DP , 143.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_7_1 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_7_0(1:9)=[ -0.007936507936507936_DP , -0.06349206349206349_DP , & 
                                                 & -0.3611111111111111_DP , -0.75_DP , & 
                                                 & -1.5_DP , 1.666666666666667_DP , & 
                                                 & -4.375_DP , 8.125_DP , & 
                                                 & -8.125_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_7_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_7_1(1:6)=[ 0.001058201058201058_DP , 0.01587301587301587_DP , & 
                                                 & 0.1111111111111111_DP , 0.4444444444444444_DP , & 
                                                 & 1.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_7_1 = 4 




REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_8_0(1:9)=[ -2027025.0_DP , 2027025.0_DP , & 
                                              & -945945.0_DP , 270270.0_DP , & 
                                              & -51975.0_DP , 6930.0_DP , & 
                                              & -630.0_DP , 36.0_DP , & 
                                              & -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_8_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_8_1(1:9)=[ 2027025.0_DP , 2027025.0_DP , & 
                                              & 945945.0_DP , 270270.0_DP , & 
                                              & 51975.0_DP , 6930.0_DP , & 
                                              & 630.0_DP , 36.0_DP , & 
                                              & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_8_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_8_0(1:7)=[ -10395.0_DP , 10395.0_DP , & 
                                                & -4725.0_DP , 1260.0_DP , & 
                                                & -210.0_DP , 21.0_DP , & 
                                                & -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_8_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_8_1(1:7)=[ 10395.0_DP , 10395.0_DP , & 
                                                & 4725.0_DP , 1260.0_DP , & 
                                                & 210.0_DP , 21.0_DP , & 
                                                & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_8_1 = 0 


REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_8_0(1:8)=[ -2.116402116402117e-4_DP , -0.005925925925925926_DP , & 
                                               & -0.08507936507936507_DP , -0.7682539682539683_DP , & 
                                               & -4.644444444444445_DP , -18.53333333333333_DP , & 
                                               & -44.86666666666667_DP , -50.46666666666667_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_8_0 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_8_1(1:9)=[ 2.489884842826019e-5_DP , 8.963585434173669e-4_DP , & 
                                               & 0.01568627450980392_DP , 0.1725490196078431_DP , & 
                                               & 1.294117647058824_DP , 6.729411764705882_DP , & 
                                               & 23.55294117647059_DP , 50.47058823529412_DP , & 
                                               & 50.47058823529412_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_8_1 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_8_0(1:10)=[ -2.116402116402117e-4_DP , -0.002751322751322751_DP , & 
                                                  & -0.02158730158730159_DP , -0.08888888888888889_DP , & 
                                                  & -0.2444444444444444_DP , -0.2_DP , & 
                                                  & -0.2_DP , 0.5333333333333333_DP , & 
                                                  & -1.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_8_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_8_1(1:7)=[ 2.489884842826019e-5_DP , 5.228758169934641e-4_DP , & 
                                                 & 0.00522875816993464_DP , 0.03137254901960784_DP , & 
                                                 & 0.1176470588235294_DP , 0.2588235294117647_DP , & 
                                                 & 0.2588235294117647_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_8_1 = 4 




REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_9_0(1:10)=[ -3.4459425e+7_DP , 3.4459425e+7_DP , & 
                                               & -1.62162e+7_DP , 4729725.0_DP , & 
                                               & -945945.0_DP , 135135.0_DP , & 
                                               & -13860.0_DP , 990.0_DP , & 
                                               & -45.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_9_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_9_1(1:10)=[ 3.4459425e+7_DP , 3.4459425e+7_DP , & 
                                               & 1.62162e+7_DP , 4729725.0_DP , & 
                                               & 945945.0_DP , 135135.0_DP , & 
                                               & 13860.0_DP , 990.0_DP , & 
                                               & 45.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_9_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_9_0(1:8)=[ -135135.0_DP , 135135.0_DP , & 
                                                & -62370.0_DP , 17325.0_DP , & 
                                                & -3150.0_DP , 378.0_DP , & 
                                                & -28.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_9_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_9_1(1:8)=[ 135135.0_DP , 135135.0_DP , & 
                                                & 62370.0_DP , 17325.0_DP , & 
                                                & 3150.0_DP , 378.0_DP , & 
                                                & 28.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_9_1 = 0 


REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_9_0(1:9)=[ -7.03000703000703e-5_DP , -0.002530802530802531_DP , & 
                                               & -0.04650349650349651_DP , -0.546969696969697_DP , & 
                                               & -4.441558441558442_DP , -25.20679320679321_DP , & 
                                               & -96.93131868131869_DP , -229.4947552447553_DP , & 
                                               & -255.0052447552447_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_9_0 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_9_1(1:10)=[ 7.4000074000074e-6_DP , 3.33000333000333e-4_DP , & 
                                                & 0.007326007326007326_DP , 0.1025641025641026_DP , & 
                                                & 1.0_DP , 7.0_DP , & 
                                                & 35.0_DP , 120.0_DP , & 
                                                & 255.0_DP , 255.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_9_1 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_9_0(1:11)=[ -7.03000703000703e-5_DP , -0.001335701335701336_DP , & 
                                                  & -0.01423576423576424_DP , -0.08984348984348985_DP , & 
                                                  & -0.3758241758241758_DP , -0.8769230769230769_DP , & 
                                                  & -1.096153846153846_DP , 0.3321678321678322_DP , & 
                                                  & -0.8968531468531469_DP , 1.694055944055944_DP , & 
                                                  & -1.694055944055944_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_9_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_9_1(1:8)=[ 7.4000074000074e-6_DP , 2.072002072002072e-4_DP , & 
                                                 & 0.002797202797202797_DP , 0.02331002331002331_DP , & 
                                                 & 0.1282051282051282_DP , 0.4615384615384616_DP , & 
                                                 & 1.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_9_1 = 4 




REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_10_0(1:11)=[ -6.54729075e+8_DP , 6.54729075e+8_DP , & 
                                                & -3.10134825e+8_DP , 9.18918e+7_DP , & 
                                                & -1.89189e+7_DP , 2837835.0_DP , & 
                                                & -315315.0_DP , 25740.0_DP , & 
                                                & -1485.0_DP , 55.0_DP , & 
                                                & -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_10_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_10_1(1:11)=[ 6.54729075e+8_DP , 6.54729075e+8_DP , & 
                                                & 3.10134825e+8_DP , 9.18918e+7_DP , & 
                                                & 1.89189e+7_DP , 2837835.0_DP , & 
                                                & 315315.0_DP , 25740.0_DP , & 
                                                & 1485.0_DP , 55.0_DP , & 
                                                & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_10_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_10_0(1:9)=[ -2027025.0_DP , 2027025.0_DP , & 
                                                 & -945945.0_DP , 270270.0_DP , & 
                                                 & -51975.0_DP , 6930.0_DP , & 
                                                 & -630.0_DP , 36.0_DP , & 
                                                 & -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_10_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_10_1(1:9)=[ 2027025.0_DP , 2027025.0_DP , & 
                                                 & 945945.0_DP , 270270.0_DP , & 
                                                 & 51975.0_DP , 6930.0_DP , & 
                                                 & 630.0_DP , 36.0_DP , & 
                                                 & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_10_1 = 0 


REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_10_0(1:10)=[ -5.180005180005179e-6_DP , -2.331002331002331e-4_DP , & 
                                                 & -0.005335405335405335_DP , -0.07904687904687904_DP , & 
                                                 & -0.8248251748251748_DP , -6.225757575757576_DP , & 
                                                 & -33.76515151515152_DP , -126.1888111888112_DP , & 
                                                 & -293.6381118881119_DP , -322.9982517482517_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_10_0 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_10_1(1:11)=[ 4.9333382666716e-7_DP , 2.71333604666938e-5_DP , & 
                                                 & 7.326007326007326e-4_DP , 0.0126984126984127_DP , & 
                                                 & 0.1555555555555556_DP , 1.4_DP , & 
                                                 & 9.333333333333334_DP , 45.33333333333334_DP , & 
                                                 & 153.0_DP , 323.0_DP , & 
                                                 & 323.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_10_1 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_10_0(1:12)=[ -5.180005180005179e-6_DP , -1.346801346801347e-4_DP , & 
                                                   & -0.001890701890701891_DP , -0.01655011655011655_DP , & 
                                                   & -0.09848484848484848_DP , -0.3818181818181818_DP , & 
                                                   & -0.9181818181818182_DP , -0.9615384615384616_DP , & 
                                                   & -0.1346153846153846_DP , 0.3671328671328671_DP , & 
                                                   & -0.6975524475524476_DP , 0.6975524475524476_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_10_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_10_1(1:9)=[ 4.9333382666716e-7_DP , 1.776001776001776e-5_DP , & 
                                                  & 3.108003108003108e-4_DP , 0.003418803418803419_DP , & 
                                                  & 0.02564102564102564_DP , 0.1333333333333333_DP , & 
                                                  & 0.4666666666666667_DP , 1.0_DP , & 
                                                  & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_10_1 = 4 
!!!!!!!!!!!               HIGH ORDER !!!!!!!!! 


REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_32_0(1:33)=[ -1.122755752855714e+44_DP , 1.122755752855714e+44_DP , & 
                                                & -5.524671164845576e+43_DP , 1.782151988659863e+43_DP , & 
                                                & -4.23626292386361e+42_DP , 7.907690791212071e+41_DP , & 
                                                & -1.206257917303536e+41_DP , 1.544960879305022e+40_DP , & 
                                                & -1.694036051869542e+39_DP , 1.613367668447182e+38_DP , & 
                                                & -1.349362049974007e+37_DP , 9.995274444251903e+35_DP , & 
                                                & -6.600652934883333e+34_DP , 3.905711795788955e+33_DP , & 
                                                & -2.078670143417091e+32_DP , 9.977616688402035e+30_DP , & 
                                                & -4.327027645480475e+29_DP , 1.696873586462931e+28_DP , & 
                                                & -6.017282221499756e+26_DP , 1.927733434805414e+25_DP , & 
                                                & -5.569007700548972e+23_DP , 1.446495506636097e+22_DP , & 
                                                & -3.363943038688597e+20_DP , 6.964685380307655e+18_DP , & 
                                                & -1.274027813470912e+17_DP , 2.03844450155346e+15_DP , & 
                                                & -2.814420416346e+13_DP , 3.2917197852e+11_DP , & 
                                                & -3.1773357e+9_DP , 2.43474e+7_DP , & 
                                                & -139128.0_DP , 528.0_DP , & 
                                                & -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_32_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_32_1(1:33)=[ 1.122755752855714e+44_DP , 1.122755752855714e+44_DP , & 
                                                & 5.524671164845576e+43_DP , 1.782151988659863e+43_DP , & 
                                                & 4.23626292386361e+42_DP , 7.907690791212071e+41_DP , & 
                                                & 1.206257917303536e+41_DP , 1.544960879305022e+40_DP , & 
                                                & 1.694036051869542e+39_DP , 1.613367668447182e+38_DP , & 
                                                & 1.349362049974007e+37_DP , 9.995274444251903e+35_DP , & 
                                                & 6.600652934883333e+34_DP , 3.905711795788955e+33_DP , & 
                                                & 2.078670143417091e+32_DP , 9.977616688402035e+30_DP , & 
                                                & 4.327027645480475e+29_DP , 1.696873586462931e+28_DP , & 
                                                & 6.017282221499756e+26_DP , 1.927733434805414e+25_DP , & 
                                                & 5.569007700548972e+23_DP , 1.446495506636097e+22_DP , & 
                                                & 3.363943038688597e+20_DP , 6.964685380307655e+18_DP , & 
                                                & 1.274027813470912e+17_DP , 2.03844450155346e+15_DP , & 
                                                & 2.814420416346e+13_DP , 3.2917197852e+11_DP , & 
                                                & 3.1773357e+9_DP , 2.43474e+7_DP , & 
                                                & 139128.0_DP , 528.0_DP , & 
                                                & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_32_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_32_0(1:31)=[ -2.921560637147317e+40_DP , 2.921560637147317e+40_DP , & 
                                                  & -1.436021330123257e+40_DP , 4.621677844074852e+39_DP , & 
                                                  & -1.094607910438781e+39_DP , 2.03284326224345e+38_DP , & 
                                                  & -3.080065548853712e+37_DP , 3.911194347750745e+36_DP , & 
                                                  & -4.243276886710715e+35_DP , 3.989405619984432e+34_DP , & 
                                                  & -3.285392863516592e+33_DP , 2.389376628012066e+32_DP , & 
                                                  & -1.544154963681267e+31_DP , 8.90858632893039e+29_DP , & 
                                                  & -4.603220899447314e+28_DP , 2.134827083801652e+27_DP , & 
                                                  & -8.895112849173552e+25_DP , 3.329721387391169e+24_DP , & 
                                                  & -1.118511060363959e+23_DP , 3.363943038688597e+21_DP , & 
                                                  & -9.025213030627944e+19_DP , 2.148860245387606e+18_DP , & 
                                                  & -4.508098416897075e+16_DP , 8.25281174718e+14_DP , & 
                                                  & -1.30111896915e+13_DP , 1.7348252922e+11_DP , & 
                                                  & -1.90640142e+9_DP , 1.661352e+7_DP , & 
                                                  & -107880.0_DP , 465.0_DP , & 
                                                  & -1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_32_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_32_1(1:31)=[ 2.921560637147317e+40_DP , 2.921560637147317e+40_DP , & 
                                                  & 1.436021330123257e+40_DP , 4.621677844074852e+39_DP , & 
                                                  & 1.094607910438781e+39_DP , 2.03284326224345e+38_DP , & 
                                                  & 3.080065548853712e+37_DP , 3.911194347750745e+36_DP , & 
                                                  & 4.243276886710715e+35_DP , 3.989405619984432e+34_DP , & 
                                                  & 3.285392863516592e+33_DP , 2.389376628012066e+32_DP , & 
                                                  & 1.544154963681267e+31_DP , 8.90858632893039e+29_DP , & 
                                                  & 4.603220899447314e+28_DP , 2.134827083801652e+27_DP , & 
                                                  & 8.895112849173552e+25_DP , 3.329721387391169e+24_DP , & 
                                                  & 1.118511060363959e+23_DP , 3.363943038688597e+21_DP , & 
                                                  & 9.025213030627944e+19_DP , 2.148860245387606e+18_DP , & 
                                                  & 4.508098416897075e+16_DP , 8.25281174718e+14_DP , & 
                                                  & 1.30111896915e+13_DP , 1.7348252922e+11_DP , & 
                                                  & 1.90640142e+9_DP , 1.661352e+7_DP , & 
                                                  & 107880.0_DP , 465.0_DP , & 
                                                  & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_32_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_32_0(1:32)=[ -1.112419149777901e-39_DP , -5.517598982898387e-37_DP , & 
                                                 & -1.370945360186285e-34_DP , -2.2689212456232e-32_DP , & 
                                                 & -2.806537895789205e-30_DP , -2.760652441886425e-28_DP , & 
                                                 & -2.243859832401398e-26_DP , -1.546259857015107e-24_DP , & 
                                                 & -9.198943876018706e-23_DP , -4.787246543261488e-21_DP , & 
                                                 & -2.200723988906572e-19_DP , -9.001896801784951e-18_DP , & 
                                                 & -3.293975185363052e-16_DP , -1.082413458539222e-14_DP , & 
                                                 & -3.202367073368796e-13_DP , -8.54266946080904e-12_DP , & 
                                                 & -2.05571856575802e-10_DP , -4.460332813918688e-9_DP , & 
                                                 & -8.713093217407514e-8_DP , -1.528647130258214e-6_DP , & 
                                                 & -2.40002563639356e-5_DP , -3.355709111123762e-4_DP , & 
                                                 & -0.004151717743042593_DP , -0.0450734622826956_DP , & 
                                                 & -0.4247549831418528_DP , -3.424920865122526_DP , & 
                                                 & -23.17708273327619_DP , -128.1264104957658_DP , & 
                                                 & -556.0709819884535_DP , -1778.02170963365_DP , & 
                                                 & -3726.545454545455_DP , -3843.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_32_0 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_32_1(1:33)=[ 3.422828153162771e-41_DP , 1.807253264869943e-38_DP , & 
                                                 & 4.7621123529323e-36_DP , 8.333696617631526e-34_DP , & 
                                                 & 1.087547408600914e-31_DP , 1.126699115310547e-29_DP , & 
                                                 & 9.633277435905178e-28_DP , 6.977245228577036e-26_DP , & 
                                                 & 4.360778267860647e-24_DP , 2.38389211976382e-22_DP , & 
                                                 & 1.151419893845925e-20_DP , 4.951105543537478e-19_DP , & 
                                                 & 1.906175634261929e-17_DP , 6.59830027244514e-16_DP , & 
                                                 & 2.059612299327519e-14_DP , 5.808106684103603e-13_DP , & 
                                                 & 1.481067204446419e-11_DP , 3.415166730252918e-10_DP , & 
                                                 & 7.114930688026913e-9_DP , 1.336858029276636e-7_DP , & 
                                                 & 2.259290069477514e-6_DP , 3.421210676637378e-5_DP , & 
                                                 & 4.618634413460462e-4_DP , 0.005522280276963595_DP , & 
                                                 & 0.05798394290811775_DP , 0.5288135593220339_DP , & 
                                                 & 4.128813559322034_DP , 27.06666666666667_DP , & 
                                                 & 145.0_DP , 610.0_DP , & 
                                                 & 1891.0_DP , 3843.0_DP , & 
                                                 & 3843.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_32_1 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_32_0(1:34)=[ -1.112419149777901e-39_DP , -4.81677491853831e-37_DP , & 
                                                   & -1.045762994323209e-34_DP , -1.512760113141251e-32_DP , & 
                                                   & -1.635183357914029e-30_DP , -1.404625635823514e-28_DP , & 
                                                   & -9.95907357992579e-27_DP , -5.977464863583052e-25_DP , & 
                                                   & -3.091247013906846e-23_DP , -1.395073196547628e-21_DP , & 
                                                   & -5.545455655932351e-20_DP , -1.95471158252193e-18_DP , & 
                                                   & -6.139155415974018e-17_DP , -1.723443403711859e-15_DP , & 
                                                   & -4.332489274443197e-14_DP , -9.758581125864828e-13_DP , & 
                                                   & -1.968317556866634e-11_DP , -3.549000146219049e-10_DP , & 
                                                   & -5.703280554424477e-9_DP , -8.133110462804912e-8_DP , & 
                                                   & -1.023063284825964e-6_DP , -1.126145641249322e-5_DP , & 
                                                   & -1.073354053452826e-4_DP , -8.734427882977162e-4_DP , & 
                                                   & -0.005953490850321965_DP , -0.03309163243414898_DP , & 
                                                   & -0.1441753437110672_DP , -0.4621269614945155_DP , & 
                                                   & -0.9696969696970529_DP , -0.9999999999996079_DP , & 
                                                   & -1.499349996877552e-12_DP , 4.36174544546197e-12_DP , & 
                                                   & -8.587186345753254e-12_DP , 8.587186345753254e-12_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_32_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_32_1(1:31)=[ 3.422828153162771e-41_DP , 1.591615091220689e-38_DP , & 
                                                   & 3.692547011631998e-36_DP , 5.686522397913276e-34_DP , & 
                                                   & 6.525284451605484e-32_DP , 5.938008850960991e-30_DP , & 
                                                   & 4.453506638220744e-28_DP , 2.824795639100014e-26_DP , & 
                                                   & 1.543044617858383e-24_DP , 7.355179345124958e-23_DP , & 
                                                   & 3.089175324952483e-21_DP , 1.151419893845925e-19_DP , & 
                                                   & 3.828471147037701e-18_DP , 1.13970641069507e-16_DP , & 
                                                   & 3.044644268571114e-15_DP , 7.307146244570675e-14_DP , & 
                                                   & 1.575603408985551e-12_DP , 3.049256009154391e-11_DP , & 
                                                   & 5.285377082534278e-10_DP , 8.17842559086883e-9_DP , & 
                                                   & 1.124533518744464e-7_DP , 1.365504987046849e-6_DP , & 
                                                   & 1.452400758949831e-5_DP , 1.338734612597235e-4_DP , & 
                                                   & 0.001054253507420323_DP , 0.00695807314897413_DP , & 
                                                   & 0.03746654772524532_DP , 0.1581920903954802_DP , & 
                                                   & 0.4915254237288136_DP , 1.0_DP , & 
                                                   & 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_32_1 = 4 

REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_33_0(1:34)=[ -7.297912393562141e+45_DP , 7.297912393562141e+45_DP , & 
                                                & -3.592818409138285e+45_DP , 1.160180944617571e+45_DP , & 
                                                & -2.762335582422788e+44_DP , 5.168240767113604e+43_DP , & 
                                                & -7.90769079121207e+42_DP , 1.016703101727266e+42_DP , & 
                                                & -1.120096637496141e+41_DP , 1.072889499517376e+40_DP , & 
                                                & -9.034858943304221e+38_DP , 6.746810249870036e+37_DP , & 
                                                & -4.497873499913357e+36_DP , 2.69103542729859e+35_DP , & 
                                                & -1.450692952721612e+34_DP , 7.067478487618107e+32_DP , & 
                                                & -3.118005215125636e+31_DP , 1.247202086050254e+30_DP , & 
                                                & -4.524996230567817e+28_DP , 1.488485602160466e+27_DP , & 
                                                & -4.433786900052451e+25_DP , 1.19335879297478e+24_DP , & 
                                                & -2.892991013272194e+22_DP , 6.289110898417812e+20_DP , & 
                                                & -1.21881994155384e+19_DP , 2.089405614092297e+17_DP , & 
                                                & -3.1360684639284e+15_DP , 4.065273934722e+13_DP , & 
                                                & -4.4673339942e+11_DP , 4.0538421e+9_DP , & 
                                                & -2.921688e+7_DP , 157080.0_DP , & 
                                                & -561.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_33_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_E_33_1(1:34)=[ 7.297912393562141e+45_DP , 7.297912393562141e+45_DP , & 
                                                & 3.592818409138285e+45_DP , 1.160180944617571e+45_DP , & 
                                                & 2.762335582422788e+44_DP , 5.168240767113604e+43_DP , & 
                                                & 7.90769079121207e+42_DP , 1.016703101727266e+42_DP , & 
                                                & 1.120096637496141e+41_DP , 1.072889499517376e+40_DP , & 
                                                & 9.034858943304221e+38_DP , 6.746810249870036e+37_DP , & 
                                                & 4.497873499913357e+36_DP , 2.69103542729859e+35_DP , & 
                                                & 1.450692952721612e+34_DP , 7.067478487618107e+32_DP , & 
                                                & 3.118005215125636e+31_DP , 1.247202086050254e+30_DP , & 
                                                & 4.524996230567817e+28_DP , 1.488485602160466e+27_DP , & 
                                                & 4.433786900052451e+25_DP , 1.19335879297478e+24_DP , & 
                                                & 2.892991013272194e+22_DP , 6.289110898417812e+20_DP , & 
                                                & 1.21881994155384e+19_DP , 2.089405614092297e+17_DP , & 
                                                & 3.1360684639284e+15_DP , 4.065273934722e+13_DP , & 
                                                & 4.4673339942e+11_DP , 4.0538421e+9_DP , & 
                                                & 2.921688e+7_DP , 157080.0_DP , & 
                                                & 561.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_E_33_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_33_0(1:32)=[ -1.782151988659864e+42_DP , 1.782151988659864e+42_DP , & 
                                                  & -8.764681911441949e+41_DP , 2.82417528257574e+41_DP , & 
                                                  & -6.701432873908534e+40_DP , 1.24785301790021e+40_DP , & 
                                                  & -1.897320378093887e+39_DP , 2.420051502670774e+38_DP , & 
                                                  & -2.640056184731753e+37_DP , 2.498818611062976e+36_DP , & 
                                                  & -2.074490922391904e+35_DP , 1.523227600357693e+34_DP , & 
                                                  & -9.955735950050275e+32_DP , 5.820276401567854e+31_DP , & 
                                                  & -3.054372455633276e+30_DP , 1.442342548493491e+29_DP , & 
                                                  & -6.137627865929751e+27_DP , 2.35458869536947e+26_DP , & 
                                                  & -8.139318946956191e+24_DP , 2.53136713661317e+23_DP , & 
                                                  & -7.064280381246054e+21_DP , 1.762065401217837e+20_DP , & 
                                                  & -3.907018627977465e+18_DP , 7.644166880825475e+16_DP , & 
                                                  & -1.3066951933035e+15_DP , 1.925656074342e+13_DP , & 
                                                  & -2.4020657892e+11_DP , 2.4712611e+9_DP , & 
                                                  & -2.017356e+7_DP , 122760.0_DP , & 
                                                  & -496.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_33_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_E_33_1(1:32)=[ 1.782151988659864e+42_DP , 1.782151988659864e+42_DP , & 
                                                  & 8.764681911441949e+41_DP , 2.82417528257574e+41_DP , & 
                                                  & 6.701432873908534e+40_DP , 1.24785301790021e+40_DP , & 
                                                  & 1.897320378093887e+39_DP , 2.420051502670774e+38_DP , & 
                                                  & 2.640056184731753e+37_DP , 2.498818611062976e+36_DP , & 
                                                  & 2.074490922391904e+35_DP , 1.523227600357693e+34_DP , & 
                                                  & 9.955735950050275e+32_DP , 5.820276401567854e+31_DP , & 
                                                  & 3.054372455633276e+30_DP , 1.442342548493491e+29_DP , & 
                                                  & 6.137627865929751e+27_DP , 2.35458869536947e+26_DP , & 
                                                  & 8.139318946956191e+24_DP , 2.53136713661317e+23_DP , & 
                                                  & 7.064280381246054e+21_DP , 1.762065401217837e+20_DP , & 
                                                  & 3.907018627977465e+18_DP , 7.644166880825475e+16_DP , & 
                                                  & 1.3066951933035e+15_DP , 1.925656074342e+13_DP , & 
                                                  & 2.4020657892e+11_DP , 2.4712611e+9_DP , & 
                                                  & 2.017356e+7_DP , 122760.0_DP , & 
                                                  & 496.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_E_33_1 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_33_0(1:33)=[ -1.879749887392669e-41_DP , -9.925079405433296e-39_DP , & 
                                                 & -2.624873344005686e-36_DP , -4.624296098166795e-34_DP , & 
                                                 & -6.090353769524398e-32_DP , -6.381256507011926e-30_DP , & 
                                                 & -5.527892647679608e-28_DP , -4.062865146943379e-26_DP , & 
                                                 & -2.58025946897468e-24_DP , -1.435004310480868e-22_DP , & 
                                                 & -7.058696553711988e-21_DP , -3.094031638580395e-19_DP , & 
                                                 & -1.215300408175551e-17_DP , -4.295193991181032e-16_DP , & 
                                                 & -1.369837106304371e-14_DP , -3.949381626328459e-13_DP , & 
                                                 & -1.030239330710326e-11_DP , -2.431558100113138e-10_DP , & 
                                                 & -5.18774861626145e-9_DP , -9.987187862202481e-8_DP , & 
                                                 & -1.730150765083402e-6_DP , -2.686842370095406e-5_DP , & 
                                                 & -3.721486592883433e-4_DP , -0.004567169018597281_DP , & 
                                                 & -0.04924293438724638_DP , -0.4613449789039644_DP , & 
                                                 & -3.701807655039453_DP , -24.94979047344596_DP , & 
                                                 & -137.4746767047297_DP , -595.0971867007672_DP , & 
                                                 & -1899.049872122762_DP , -3974.558823529412_DP , & 
                                                 & -4095.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_33_0 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_NUM_SE_33_1(1:34)=[ 5.611193693709461e-43_DP , 3.147879662171008e-40_DP , & 
                                                 & 8.814063054078821e-38_DP , 1.639415728058661e-35_DP , & 
                                                 & 2.274689322681392e-33_DP , 2.506707633594893e-31_DP , & 
                                                 & 2.281103946571353e-29_DP , 1.759708758783615e-27_DP , & 
                                                 & 1.172405960539584e-25_DP , 6.839034769814237e-24_DP , & 
                                                 & 3.528941941224147e-22_DP , 1.623313292963108e-20_DP , & 
                                                 & 6.69616733347282e-19_DP , 2.487883709282594e-17_DP , & 
                                                 & 8.352181024020136e-16_DP , 2.539063031302121e-14_DP , & 
                                                 & 6.998292480026471e-13_DP , 1.749573120006618e-11_DP , & 
                                                 & 3.965699072015001e-10_DP , 8.140119147820265e-9_DP , & 
                                                 & 1.509992101920659e-7_DP , 2.523843941781673e-6_DP , & 
                                                 & 3.78576591267251e-5_DP , 5.069634352622316e-4_DP , & 
                                                 & 0.006020190793739002_DP , 0.06285079188663517_DP , & 
                                                 & 0.5704918032786885_DP , 4.437158469945355_DP , & 
                                                 & 29.0_DP , 155.0_DP , & 
                                                 & 651.0_DP , 2016.0_DP , & 
                                                 & 4095.0_DP , 4095.0_DP ] 
INTEGER,PARAMETER::PSI_POW_NUM_SE_33_1 = 2 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_33_0(1:35)=[ -1.879749887392669e-41_DP , -8.703241978628059e-39_DP , & 
                                                   & -2.020063817737095e-36_DP , -3.124166869845265e-34_DP , & 
                                                   & -3.611473381032932e-32_DP , -3.319275222181404e-30_DP , & 
                                                   & -2.519791085612914e-28_DP , -1.620735406401168e-26_DP , & 
                                                   & -8.992012755075537e-25_DP , -4.359383650366627e-23_DP , & 
                                                   & -1.864462908281848e-21_DP , -7.084174607751013e-20_DP , & 
                                                   & -2.403475387208576e-18_DP , -7.306988797278396e-17_DP , & 
                                                   & -1.995034548790835e-15_DP , -4.897088684011467e-14_DP , & 
                                                   & -1.080678988347375e-12_DP , -2.14173678968363e-11_DP , & 
                                                   & -3.80378782530739e-10_DP , -6.034060176788965e-9_DP , & 
                                                   & -8.5100451374293e-8_DP , -1.060431879457227e-6_DP , & 
                                                   & -1.158001209444099e-5_DP , -1.096345392888655e-4_DP , & 
                                                   & -8.871997672087848e-4_DP , -0.006019759212194184_DP , & 
                                                   & -0.03333775532704539_DP , -0.1448333003907187_DP , & 
                                                   & -0.4632440289016576_DP , -0.9705882352940938_DP , & 
                                                   & -1.000000000000113_DP , 4.307086119655819e-13_DP , & 
                                                   & -1.254122134840959e-12_DP , 2.470240568626131e-12_DP , & 
                                                   & -2.470240568626131e-12_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_33_0 = 0 
REAL(DP),PARAMETER::PSI_COEFFS_DENOM_SE_33_1(1:32)=[ 5.611193693709461e-43_DP , 2.783152072079892e-40_DP , & 
                                                   & 6.888301378397734e-38_DP , 1.131977526516694e-35_DP , & 
                                                   & 1.386672469982951e-33_DP , 1.347845640823428e-31_DP , & 
                                                   & 1.080522922060115e-29_DP , 7.332119828265065e-28_DP , & 
                                                   & 4.289290099535062e-26_DP , 2.192303828651254e-24_DP , & 
                                                   & 9.887290267217156e-23_DP , 3.963904552584332e-21_DP , & 
                                                   & 1.420399131342719e-19_DP , 4.567129514625051e-18_DP , & 
                                                   & 1.321205323873676e-16_DP , 3.443941877564047e-15_DP , & 
                                                   & 8.093263412275511e-14_DP , 1.713867546128932e-12_DP , & 
                                                   & 3.265869824012353e-11_DP , 5.586356277915868e-10_DP , & 
                                                   & 8.547125105211278e-9_DP , 1.164037038138298e-7_DP , & 
                                                   & 1.402135523212041e-6_DP , 1.481386661480547e-5_DP , & 
                                                   & 1.357937773023835e-4_DP , 0.001064623214050687_DP , & 
                                                   & 0.007001944984717977_DP , 0.03760303788089284_DP , & 
                                                   & 0.1584699453551913_DP , 0.4918032786885246_DP , & 
                                                   & 1.0_DP , 1.0_DP ] 
INTEGER,PARAMETER::PSI_POW_DENOM_SE_33_1 = 4 
END MODULE 
