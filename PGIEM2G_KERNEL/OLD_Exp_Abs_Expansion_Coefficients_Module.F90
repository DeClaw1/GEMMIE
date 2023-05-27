MODULE EXP_ABS_EXPANSION_COEFFICIENTS_MODULE 
IMPLICIT NONE 
INTEGER, PRIVATE, PARAMETER ::DP = SELECTED_REAL_KIND(15) 
REAL(DP),PARAMETER::THRESHOLD_0_A_8=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_A_8=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_A_8=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_A_8=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_A_8=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_A_8=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_A_8=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_B_8=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_B_8=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_B_8=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_B_8=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_B_8=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_B_8=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_B_8=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_C_8=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_C_8=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_C_8=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_C_8=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_C_8=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_C_8=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_C_8=125.0_DP 

REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_A_8(0:20)=[ 4.4434208e-18_DP , -3.0038715e-17_DP , & 
                                    & 1.7729249e-16_DP , -8.7744669e-16_DP , & 
                                    & 3.3685573e-15_DP , -8.1292855e-15_DP , & 
                                    & 0.0_DP , 7.1537712e-14_DP , & 
                                    & 0.0_DP , -1.7911943e-12_DP , & 
                                    & 0.0_DP , 7.0833591e-11_DP , & 
                                    & 0.0_DP , -3.7187635e-9_DP , & 
                                    & 0.0_DP , 2.3906337e-7_DP , & 
                                    & 0.0_DP , -1.814491e-5_DP , & 
                                    & 0.0_DP , 0.0016511868_DP , & 
                                    & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_A_8(0:20)=[ -8.1644645e-38_DP , 5.2592849e-36_DP , & 
                                    & -3.1777395e-34_DP , 1.8323116e-32_DP , & 
                                    & -1.0173959e-30_DP , 5.4656098e-29_DP , & 
                                    & -2.846427e-27_DP , 1.4367151e-25_DP , & 
                                    & -7.0104096e-24_DP , 3.2881528e-22_DP , & 
                                    & -1.466367e-20_DP , 6.083857e-19_DP , & 
                                    & -2.2348426e-17_DP , 6.2242154e-16_DP , & 
                                    & -1.894789e-15_DP , -1.5809243e-12_DP , & 
                                    & 1.7284474e-10_DP , -1.3786797e-8_DP , & 
                                    & 9.6647506e-7_DP , -6.3011046e-5_DP , & 
                                    & 0.0039171656_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_A_8(0:20)=[ -7.5535905e-44_DP , 6.8597492e-42_DP , & 
                                    & -6.0715257e-40_DP , 5.1893614e-38_DP , & 
                                    & -4.2141769e-36_DP , 3.1473717e-34_DP , & 
                                    & -1.9908216e-32_DP , 7.468726e-31_DP , & 
                                    & 5.8166702e-29_DP , -1.9915378e-26_DP , & 
                                    & 3.4790426e-24_DP , -5.0400623e-22_DP , & 
                                    & 6.6700748e-20_DP , -8.3641754e-18_DP , & 
                                    & 1.01171e-15_DP , -1.1923249e-13_DP , & 
                                    & 1.3776717e-11_DP , -1.567132e-9_DP , & 
                                    & 1.7600625e-7_DP , -1.9557987e-5_DP , & 
                                    & 0.0021536574_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_A_8(0:18)=[ -1.4803621e-25_DP , 0.0_DP , & 
                                   & 1.5420439e-22_DP , 0.0_DP , & 
                                   & -8.6492847e-20_DP , 0.0_DP , & 
                                   & 3.5102617e-17_DP , 0.0_DP , & 
                                   & -1.1719624e-14_DP , 0.0_DP , & 
                                   & 3.4879832e-12_DP , 0.0_DP , & 
                                   & -9.9090432e-10_DP , 0.0_DP , & 
                                   & 2.94912e-7_DP , 0.0_DP , & 
                                   & -1.28e-4_DP , 0.0018823529_DP , & 
                                   & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_B_8(0:20)=[ 8.8868416e-18_DP , -4.5058073e-17_DP , & 
                                    & 1.7729249e-16_DP , -4.3872334e-16_DP , & 
                                    & 0.0_DP , 4.0646427e-15_DP , & 
                                    & 0.0_DP , -1.0730657e-13_DP , & 
                                    & 0.0_DP , 4.4779856e-12_DP , & 
                                    & 0.0_DP , -2.4791757e-10_DP , & 
                                    & 0.0_DP , 1.6734436e-8_DP , & 
                                    & 0.0_DP , -1.3148485e-6_DP , & 
                                    & 0.0_DP , 1.1794191e-4_DP , & 
                                    & 0.0_DP , -0.012383901_DP , & 
                                    & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_B_8(0:20)=[ 4.3837282e-37_DP , -3.2933395e-35_DP , & 
                                    & 2.1803864e-33_DP , -1.3383672e-31_DP , & 
                                    & 7.7873243e-30_DP , -4.3428641e-28_DP , & 
                                    & 2.3342464e-26_DP , -1.2117567e-24_DP , & 
                                    & 6.071406e-23_DP , -2.9251611e-21_DP , & 
                                    & 1.3441521e-19_DP , -5.7952675e-18_DP , & 
                                    & 2.2628048e-16_DP , -7.270582e-15_DP , & 
                                    & 1.1839771e-13_DP , 8.4108652e-12_DP , & 
                                    & -1.234684e-9_DP , 1.0689866e-7_DP , & 
                                    & -7.7993352e-6_DP , 5.209066e-4_DP , & 
                                    & -0.032912601_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_B_8(0:20)=[ 7.0500212e-43_DP , -6.5246281e-41_DP , & 
                                    & 5.9096092e-39_DP , -5.2049051e-37_DP , & 
                                    & 4.4109572e-35_DP , -3.5287101e-33_DP , & 
                                    & 2.5596109e-31_DP , -1.505606e-29_DP , & 
                                    & 3.6913379e-28_DP , 8.4688466e-26_DP , & 
                                    & -2.1390586e-23_DP , 3.5035431e-21_DP , & 
                                    & -4.936058e-19_DP , 6.4319088e-17_DP , & 
                                    & -7.9860111e-15_DP , 9.5929166e-13_DP , & 
                                    & -1.1246842e-10_DP , 1.2941701e-8_DP , & 
                                    & -1.4671136e-6_DP , 1.6428553e-4_DP , & 
                                    & -0.018207159_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_B_8(0:18)=[ 2.5166156e-24_DP , 0.0_DP , & 
                                   & -2.4672702e-21_DP , 0.0_DP , & 
                                   & 1.2973927e-18_DP , 0.0_DP , & 
                                   & -4.9143663e-16_DP , 0.0_DP , & 
                                   & 1.5235511e-13_DP , 0.0_DP , & 
                                   & -4.1855798e-11_DP , 0.0_DP , & 
                                   & 1.0899948e-8_DP , 0.0_DP , & 
                                   & -2.94912e-6_DP , 0.0_DP , & 
                                   & 0.001152_DP , -0.016_DP , & 
                                   & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_C_8(0:20)=[ 1.7729249e-16_DP , -8.7744669e-16_DP , & 
                                    & 3.3685573e-15_DP , -8.1292855e-15_DP , & 
                                    & 0.0_DP , 7.1537712e-14_DP , & 
                                    & 0.0_DP , -1.7911943e-12_DP , & 
                                    & 0.0_DP , 7.0833591e-11_DP , & 
                                    & 0.0_DP , -3.7187635e-9_DP , & 
                                    & 0.0_DP , 2.3906337e-7_DP , & 
                                    & 0.0_DP , -1.814491e-5_DP , & 
                                    & 0.0_DP , 0.0016511868_DP , & 
                                    & 0.0_DP , -0.23529412_DP , & 
                                    & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_C_8(0:20)=[ 4.042928e-36_DP , -3.0606703e-34_DP , & 
                                    & 2.0480812e-32_DP , -1.275702e-30_DP , & 
                                    & 7.5693107e-29_DP , -4.3309398e-27_DP , & 
                                    & 2.4067415e-25_DP , -1.3046894e-23_DP , & 
                                    & 6.9183438e-22_DP , -3.5943096e-20_DP , & 
                                    & 1.8309694e-18_DP , -9.1456768e-17_DP , & 
                                    & 4.4763009e-15_DP , -2.1434934e-13_DP , & 
                                    & 1.0015342e-11_DP , -4.5463373e-10_DP , & 
                                    & 1.9907189e-8_DP , -8.3053364e-7_DP , & 
                                    & 3.2248656e-5_DP , -0.001105169_DP , & 
                                    & -1.9717918_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_C_8(0:20)=[ 9.4382188e-42_DP , -9.3940835e-40_DP , & 
                                    & 9.3020227e-38_DP , -9.1620619e-36_DP , & 
                                    & 8.9744957e-34_DP , -8.7398866e-32_DP , & 
                                    & 8.4590632e-30_DP , -8.1331168e-28_DP , & 
                                    & 7.7633963e-26_DP , -7.3515016e-24_DP , & 
                                    & 6.8992762e-22_DP , -6.4087974e-20_DP , & 
                                    & 5.8823666e-18_DP , -5.3224969e-16_DP , & 
                                    & 4.7319002e-14_DP , -4.1134736e-12_DP , & 
                                    & 3.4702839e-10_DP , -2.8055513e-8_DP , & 
                                    & 2.1226327e-6_DP , -1.4250039e-4_DP , & 
                                    & -1.9928376_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_C_8(0:16)=[ -2.3130659e-21_DP , 0.0_DP , & 
                                   & 2.4094436e-18_DP , 0.0_DP , & 
                                   & -1.3514507e-15_DP , 0.0_DP , & 
                                   & 5.4847838e-13_DP , 0.0_DP , & 
                                   & -1.8311912e-10_DP , 0.0_DP , & 
                                   & 5.4499738e-8_DP , 0.0_DP , & 
                                   & -1.548288e-5_DP , 0.0_DP , & 
                                   & 0.004608_DP , 0.0_DP , & 
                                   & -2.0_DP ] 
REAL(DP),PARAMETER::THRESHOLD_0_A_9=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_A_9=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_A_9=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_A_9=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_A_9=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_A_9=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_A_9=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_B_9=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_B_9=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_B_9=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_B_9=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_B_9=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_B_9=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_B_9=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_C_9=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_C_9=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_C_9=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_C_9=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_C_9=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_C_9=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_C_9=125.0_DP 

REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_A_9(0:20)=[ -4.4434208e-19_DP , 2.3106704e-18_DP , & 
                                    & -9.3311836e-18_DP , 2.3714775e-17_DP , & 
                                    & 0.0_DP , -2.322653e-16_DP , & 
                                    & 0.0_DP , 6.5034284e-15_DP , & 
                                    & 0.0_DP , -2.889023e-13_DP , & 
                                    & 0.0_DP , 1.7097763e-11_DP , & 
                                    & 0.0_DP , -1.2395878e-9_DP , & 
                                    & 0.0_DP , 1.0518788e-7_DP , & 
                                    & 0.0_DP , -1.0255819e-5_DP , & 
                                    & 0.0_DP , 0.0011794191_DP , & 
                                    & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_A_9(0:20)=[ -2.1619909e-38_DP , 2.2432487e-36_DP , & 
                                    & -1.708384e-34_DP , 1.1389946e-32_DP , & 
                                    & -7.0155841e-31_DP , 4.0851987e-29_DP , & 
                                    & -2.2742329e-27_DP , 1.216811e-25_DP , & 
                                    & -6.2662762e-24_DP , 3.1000283e-22_DP , & 
                                    & -1.4644399e-20_DP , 6.5216326e-19_DP , & 
                                    & -2.6644087e-17_DP , 9.3328885e-16_DP , & 
                                    & -2.167102e-14_DP , -4.1281697e-13_DP , & 
                                    & 1.0719051e-10_DP , -1.0227627e-8_DP , & 
                                    & 7.7876429e-7_DP , -5.3318554e-5_DP , & 
                                    & 0.0034245565_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_A_9(0:20)=[ -7.8220096e-44_DP , 7.3572501e-42_DP , & 
                                    & -6.7889457e-40_DP , 6.1161925e-38_DP , & 
                                    & -5.3387338e-36_DP , 4.4569698e-34_DP , & 
                                    & -3.4719637e-32_DP , 2.3854428e-30_DP , & 
                                    & -1.1997947e-28_DP , -8.1940525e-28_DP , & 
                                    & 1.4560839e-24_DP , -2.9183345e-22_DP , & 
                                    & 4.4637918e-20_DP , -6.0869819e-18_DP , & 
                                    & 7.7818883e-16_DP , -9.5419865e-14_DP , & 
                                    & 1.1360282e-11_DP , -1.3229354e-9_DP , & 
                                    & 1.5141399e-7_DP , -1.7088278e-5_DP , & 
                                    & 0.0019061573_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_A_9(0:20)=[ 2.7380778e-27_DP , 0.0_DP , & 
                                   & -2.5166156e-24_DP , 0.0_DP , & 
                                   & 1.2336351e-21_DP , 0.0_DP , & 
                                   & -4.3246424e-19_DP , 0.0_DP , & 
                                   & 1.2285916e-16_DP , 0.0_DP , & 
                                   & -3.0471021e-14_DP , 0.0_DP , & 
                                   & 6.9759664e-12_DP , 0.0_DP , & 
                                   & -1.5571354e-9_DP , 0.0_DP , & 
                                   & 3.6864e-7_DP , 0.0_DP , & 
                                   & -1.28e-4_DP , 0.0016842105_DP , & 
                                   & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_B_9(0:20)=[ -4.4434208e-19_DP , 1.1553352e-18_DP , & 
                                    & 0.0_DP , -1.1857388e-17_DP , & 
                                    & 0.0_DP , 3.4839795e-16_DP , & 
                                    & 0.0_DP , -1.6258571e-14_DP , & 
                                    & 0.0_DP , 1.011158e-12_DP , & 
                                    & 0.0_DP , -7.6939935e-11_DP , & 
                                    & 0.0_DP , 6.8177331e-9_DP , & 
                                    & 0.0_DP , -6.8372124e-7_DP , & 
                                    & 0.0_DP , 7.6918639e-5_DP , & 
                                    & 0.0_DP , -0.010025063_DP , & 
                                    & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_B_9(0:20)=[ -2.7594553e-38_DP , -9.6883299e-36_DP , & 
                                    & 1.0655431e-33_DP , -8.2572251e-32_DP , & 
                                    & 5.5422854e-30_DP , -3.4190134e-28_DP , & 
                                    & 1.9867961e-26_DP , -1.1001843e-24_DP , & 
                                    & 5.8345187e-23_DP , -2.9648928e-21_DP , & 
                                    & 1.4382838e-19_DP , -6.5958346e-18_DP , & 
                                    & 2.7995717e-16_DP , -1.0461906e-14_DP , & 
                                    & 2.9335167e-13_DP , -5.6734271e-13_DP , & 
                                    & -8.0193569e-10_DP , 8.7426251e-8_DP , & 
                                    & -6.9971863e-6_DP , 4.9214592e-4_DP , & 
                                    & -0.032153972_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_B_9(0:20)=[ 7.8117971e-43_DP , -7.4541471e-41_DP , & 
                                    & 6.9893876e-39_DP , -6.4158607e-37_DP , & 
                                    & 5.732637e-35_DP , -4.9395325e-33_DP , & 
                                    & 4.0371201e-31_DP , -3.0267353e-29_DP , & 
                                    & 1.9104762e-27_DP , -6.9119766e-26_DP , & 
                                    & -6.2750085e-24_DP , 2.0412925e-21_DP , & 
                                    & -3.5451464e-19_DP , 5.1333568e-17_DP , & 
                                    & -6.7995766e-15_DP , 8.5368577e-13_DP , & 
                                    & -1.0337694e-10_DP , 1.2194072e-8_DP , & 
                                    & -1.4097522e-6_DP , 1.6039177e-4_DP , & 
                                    & -0.018009829_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_B_9(0:20)=[ -5.2023479e-26_DP , 0.0_DP , & 
                                   & 4.5299082e-23_DP , 0.0_DP , & 
                                   & -2.0971797e-20_DP , 0.0_DP , & 
                                   & 6.9194278e-18_DP , 0.0_DP , & 
                                   & -1.8428874e-15_DP , 0.0_DP , & 
                                   & 4.265943e-13_DP , 0.0_DP , & 
                                   & -9.0687563e-11_DP , 0.0_DP , & 
                                   & 1.8685624e-8_DP , 0.0_DP , & 
                                   & -4.05504e-6_DP , 0.0_DP , & 
                                   & 0.00128_DP , -0.016_DP , & 
                                   & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_C_9(0:20)=[ -9.3311836e-18_DP , 2.3714775e-17_DP , & 
                                    & 0.0_DP , -2.322653e-16_DP , & 
                                    & 0.0_DP , 6.5034284e-15_DP , & 
                                    & 0.0_DP , -2.889023e-13_DP , & 
                                    & 0.0_DP , 1.7097763e-11_DP , & 
                                    & 0.0_DP , -1.2395878e-9_DP , & 
                                    & 0.0_DP , 1.0518788e-7_DP , & 
                                    & 0.0_DP , -1.0255819e-5_DP , & 
                                    & 0.0_DP , 0.0011794191_DP , & 
                                    & 0.0_DP , -0.21052632_DP , & 
                                    & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_C_9(0:20)=[ -5.6329889e-37_DP , -8.5771949e-35_DP , & 
                                    & 1.0340195e-32_DP , -8.2898881e-31_DP , & 
                                    & 5.7069807e-29_DP , -3.6122167e-27_DP , & 
                                    & 2.16252e-25_DP , -1.2422025e-23_DP , & 
                                    & 6.9019346e-22_DP , -3.7269599e-20_DP , & 
                                    & 1.9612406e-18_DP , -1.007117e-16_DP , & 
                                    & 5.0476469e-15_DP , -2.4669687e-13_DP , & 
                                    & 1.1731261e-11_DP , -5.4061823e-10_DP , & 
                                    & 2.3977892e-8_DP , -1.0111915e-6_DP , & 
                                    & 3.9611863e-5_DP , -0.0013670487_DP , & 
                                    & -1.9649245_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_C_9(0:20)=[ 1.0354494e-41_DP , -1.044487e-39_DP , & 
                                    & 1.0470559e-37_DP , -1.0430529e-35_DP , & 
                                    & 1.0324207e-33_DP , -1.0151482e-31_DP , & 
                                    & 9.9127119e-30_DP , -9.6087238e-28_DP , & 
                                    & 9.2408102e-26_DP , -8.8107238e-24_DP , & 
                                    & 8.3206675e-22_DP , -7.773282e-20_DP , & 
                                    & 7.17163e-18_DP , -6.5191776e-16_DP , & 
                                    & 5.8197718e-14_DP , -5.0776169e-12_DP , & 
                                    & 4.2972467e-10_DP , -3.4834948e-8_DP , & 
                                    & 2.6414631e-6_DP , -1.7764872e-4_DP , & 
                                    & -1.991059_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_C_9(0:18)=[ 4.2782466e-23_DP , 0.0_DP , & 
                                   & -3.932212e-20_DP , 0.0_DP , & 
                                   & 1.9275549e-17_DP , 0.0_DP , & 
                                   & -6.7572537e-15_DP , 0.0_DP , & 
                                   & 1.9196743e-12_DP , 0.0_DP , & 
                                   & -4.7610971e-10_DP , 0.0_DP , & 
                                   & 1.0899948e-7_DP , 0.0_DP , & 
                                   & -2.433024e-5_DP , 0.0_DP , & 
                                   & 0.00576_DP , 0.0_DP , & 
                                   & -2.0_DP ] 
REAL(DP),PARAMETER::THRESHOLD_0_A_32=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_A_32=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_A_32=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_A_32=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_A_32=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_A_32=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_A_32=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_B_32=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_B_32=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_B_32=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_B_32=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_B_32=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_B_32=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_B_32=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_C_32=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_C_32=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_C_32=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_C_32=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_C_32=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_C_32=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_C_32=125.0_DP 

REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_A_32(0:19)=[ -9.1404279e-33_DP , 0.0_DP , & 
                                     & 9.2005623e-30_DP , 0.0_DP , & 
                                     & -9.500663e-27_DP , 0.0_DP , & 
                                     & 1.0055502e-23_DP , 0.0_DP , & 
                                     & -1.0907512e-20_DP , 0.0_DP , & 
                                     & 1.2140061e-17_DP , 0.0_DP , & 
                                     & -1.3910487e-14_DP , 0.0_DP , & 
                                     & 1.6537581e-11_DP , 0.0_DP , & 
                                     & -2.0782778e-8_DP , 0.0_DP , & 
                                     & 2.9158238e-5_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_A_32(0:20)=[ 6.9380975e-40_DP , -3.5202922e-38_DP , & 
                                     & 1.00432e-36_DP , 2.9910786e-35_DP , & 
                                     & -6.911822e-33_DP , 6.0114758e-31_DP , & 
                                     & -3.5863136e-29_DP , 1.4169522e-27_DP , & 
                                     & -9.4008825e-27_DP , -4.4827378e-24_DP , & 
                                     & 5.0338303e-22_DP , -3.5117395e-20_DP , & 
                                     & 1.7051456e-18_DP , -4.0428116e-17_DP , & 
                                     & -2.5448947e-15_DP , 4.3436202e-13_DP , & 
                                     & -3.6033222e-11_DP , 2.0646681e-9_DP , & 
                                     & -6.9131457e-8_DP , -1.7707348e-6_DP , & 
                                     & 5.6002238e-4_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_A_32(0:20)=[ 4.1934257e-45_DP , -5.9533172e-43_DP , & 
                                     & 7.3214466e-41_DP , -8.0793063e-39_DP , & 
                                     & 8.0386243e-37_DP , -7.0664126e-35_DP , & 
                                     & 5.1084503e-33_DP , -2.2087122e-31_DP , & 
                                     & -1.4776694e-29_DP , 5.6800134e-27_DP , & 
                                     & -1.0017818e-24_DP , 1.4017394e-22_DP , & 
                                     & -1.7139274e-20_DP , 1.8815225e-18_DP , & 
                                     & -1.8492699e-16_DP , 1.568359e-14_DP , & 
                                     & -1.001344e-12_DP , 1.2667594e-11_DP , & 
                                     & 1.0576008e-8_DP , -2.5314035e-6_DP , & 
                                     & 4.2517679e-4_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_A_32(0:66)=[ -1.0128374e-50_DP , 0.0_DP , & 
                                    & 2.5119974e-48_DP , 0.0_DP , & 
                                    & -3.166143e-46_DP , 0.0_DP , & 
                                    & 2.7048105e-44_DP , 0.0_DP , & 
                                    & -1.7624637e-42_DP , 0.0_DP , & 
                                    & 9.3463985e-41_DP , 0.0_DP , & 
                                    & -4.2031893e-39_DP , 0.0_DP , & 
                                    & 1.6493245e-37_DP , 0.0_DP , & 
                                    & -5.7668043e-36_DP , 0.0_DP , & 
                                    & 1.8258626e-34_DP , 0.0_DP , & 
                                    & -5.3023787e-33_DP , 0.0_DP , & 
                                    & 1.4272122e-31_DP , 0.0_DP , & 
                                    & -3.5918392e-30_DP , 0.0_DP , & 
                                    & 8.5150186e-29_DP , 0.0_DP , & 
                                    & -1.913768e-27_DP , 0.0_DP , & 
                                    & 4.1009314e-26_DP , 0.0_DP , & 
                                    & -8.420763e-25_DP , 0.0_DP , & 
                                    & 1.6644456e-23_DP , 0.0_DP , & 
                                    & -3.1801127e-22_DP , 0.0_DP , & 
                                    & 5.8958358e-21_DP , 0.0_DP , & 
                                    & -1.0645259e-19_DP , 0.0_DP , & 
                                    & 1.8783983e-18_DP , 0.0_DP , & 
                                    & -3.250274e-17_DP , 0.0_DP , & 
                                    & 5.5340014e-16_DP , 0.0_DP , & 
                                    & -9.3043872e-15_DP , 0.0_DP , & 
                                    & 1.5507312e-13_DP , 0.0_DP , & 
                                    & -2.5733762e-12_DP , 0.0_DP , & 
                                    & 4.2752794e-11_DP , 0.0_DP , & 
                                    & -7.1644403e-10_DP , 0.0_DP , & 
                                    & 1.2254448e-8_DP , 0.0_DP , & 
                                    & -2.1882942e-7_DP , 0.0_DP , & 
                                    & 4.325376e-6_DP , 0.0_DP , & 
                                    & -1.28e-4_DP , 4.9230769e-4_DP , & 
                                    & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_B_32(0:19)=[ 2.0565963e-31_DP , 0.0_DP , & 
                                     & -2.1621321e-28_DP , 0.0_DP , & 
                                     & 2.3276624e-25_DP , 0.0_DP , & 
                                     & -2.5641529e-22_DP , 0.0_DP , & 
                                     & 2.8904907e-19_DP , 0.0_DP , & 
                                     & -3.3385168e-16_DP , 0.0_DP , & 
                                     & 3.9644887e-13_DP , 0.0_DP , & 
                                     & -4.8785865e-10_DP , 0.0_DP , & 
                                     & 6.3387474e-7_DP , 0.0_DP , & 
                                     & -9.184845e-4_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_B_32(0:20)=[ -2.0312561e-38_DP , 1.1389706e-36_DP , & 
                                     & -3.9820748e-35_DP , -2.5095946e-34_DP , & 
                                     & 1.7859581e-31_DP , -1.7492845e-29_DP , & 
                                     & 1.1220088e-27_DP , -4.8684379e-26_DP , & 
                                     & 7.0493241e-25_DP , 1.1597229e-22_DP , & 
                                     & -1.4824095e-20_DP , 1.0915741e-18_DP , & 
                                     & -5.564549e-17_DP , 1.4932304e-15_DP , & 
                                     & 6.6727025e-14_DP , -1.3195414e-11_DP , & 
                                     & 1.1352919e-9_DP , -6.6575699e-8_DP , & 
                                     & 2.2979253e-6_DP , 5.2321574e-5_DP , & 
                                     & -0.017964985_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_B_32(0:20)=[ -1.1605084e-43_DP , 1.758839e-41_DP , & 
                                     & -2.2494979e-39_DP , 2.5575672e-37_DP , & 
                                     & -2.6160109e-35_DP , 2.374361e-33_DP , & 
                                     & -1.8070935e-31_DP , 9.2081313e-30_DP , & 
                                     & 2.4062776e-28_DP , -1.5938637e-25_DP , & 
                                     & 3.0172115e-23_DP , -4.3556742e-21_DP , & 
                                     & 5.4297794e-19_DP , -6.0479101e-17_DP , & 
                                     & 6.0214156e-15_DP , -5.1814399e-13_DP , & 
                                     & 3.3961218e-11_DP , -5.8663043e-10_DP , & 
                                     & -3.259561e-7_DP , 8.079681e-5_DP , & 
                                     & -0.013732227_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_B_32(0:66)=[ 6.5834429e-49_DP , 0.0_DP , & 
                                    & -1.6076784e-46_DP , 0.0_DP , & 
                                    & 1.9946701e-44_DP , 0.0_DP , & 
                                    & -1.6769825e-42_DP , 0.0_DP , & 
                                    & 1.0751029e-40_DP , 0.0_DP , & 
                                    & -5.6078391e-39_DP , 0.0_DP , & 
                                    & 2.4798817e-37_DP , 0.0_DP , & 
                                    & -9.5660821e-36_DP , 0.0_DP , & 
                                    & 3.2870785e-34_DP , 0.0_DP , & 
                                    & -1.022483e-32_DP , 0.0_DP , & 
                                    & 2.9163083e-31_DP , 0.0_DP , & 
                                    & -7.7069457e-30_DP , 0.0_DP , & 
                                    & 1.9036748e-28_DP , 0.0_DP , & 
                                    & -4.4278097e-27_DP , 0.0_DP , & 
                                    & 9.7602168e-26_DP , 0.0_DP , & 
                                    & -2.0504657e-24_DP , 0.0_DP , & 
                                    & 4.1261739e-23_DP , 0.0_DP , & 
                                    & -7.9893387e-22_DP , 0.0_DP , & 
                                    & 1.494653e-20_DP , 0.0_DP , & 
                                    & -2.7120845e-19_DP , 0.0_DP , & 
                                    & 4.7903666e-18_DP , 0.0_DP , & 
                                    & -8.2649527e-17_DP , 0.0_DP , & 
                                    & 1.3976178e-15_DP , 0.0_DP , & 
                                    & -2.3242806e-14_DP , 0.0_DP , & 
                                    & 3.8147988e-13_DP , 0.0_DP , & 
                                    & -6.2029248e-12_DP , 0.0_DP , & 
                                    & 1.0036167e-10_DP , 0.0_DP , & 
                                    & -1.6246062e-9_DP , 0.0_DP , & 
                                    & 2.6508429e-8_DP , 0.0_DP , & 
                                    & -4.4116012e-7_DP , 0.0_DP , & 
                                    & 7.6590298e-6_DP , 0.0_DP , & 
                                    & -1.4706278e-4_DP , 0.0_DP , & 
                                    & 0.004224_DP , -0.016_DP , & 
                                    & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_C_32(0:19)=[ 9.2005623e-30_DP , 0.0_DP , & 
                                     & -9.500663e-27_DP , 0.0_DP , & 
                                     & 1.0055502e-23_DP , 0.0_DP , & 
                                     & -1.0907512e-20_DP , 0.0_DP , & 
                                     & 1.2140061e-17_DP , 0.0_DP , & 
                                     & -1.3910487e-14_DP , 0.0_DP , & 
                                     & 1.6537581e-11_DP , 0.0_DP , & 
                                     & -2.0782778e-8_DP , 0.0_DP , & 
                                     & 2.9158238e-5_DP , 0.0_DP , & 
                                     & -0.061538462_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_C_32(0:20)=[ -7.8144783e-37_DP , 4.2335481e-35_DP , & 
                                     & -1.4099434e-33_DP , -1.5257651e-32_DP , & 
                                     & 6.9720669e-30_DP , -6.6649248e-28_DP , & 
                                     & 4.2636496e-26_DP , -1.8804456e-24_DP , & 
                                     & 3.1607036e-23_DP , 4.0140633e-21_DP , & 
                                     & -5.4813632e-19_DP , 4.2292956e-17_DP , & 
                                     & -2.3248423e-15_DP , 7.8802263e-14_DP , & 
                                     & 1.0407434e-12_DP , -4.5274907e-10_DP , & 
                                     & 4.7252296e-8_DP , -3.5222103e-6_DP , & 
                                     & 2.1012026e-4_DP , -0.0099630601_DP , & 
                                     & -1.6768671_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_C_32(0:20)=[ -3.9176216e-42_DP , 6.1026961e-40_DP , & 
                                     & -7.9854181e-38_DP , 9.3152963e-36_DP , & 
                                     & -9.8575063e-34_DP , 9.4177571e-32_DP , & 
                                     & -7.866436e-30_DP , 5.1596237e-28_DP , & 
                                     & -1.3546006e-26_DP , -3.3822778e-24_DP , & 
                                     & 8.7769634e-22_DP , -1.4459286e-19_DP , & 
                                     & 1.9984774e-17_DP , -2.4865833e-15_DP , & 
                                     & 2.8610401e-13_DP , -3.0765312e-11_DP , & 
                                     & 3.0960864e-9_DP , -2.8952598e-7_DP , & 
                                     & 2.4656169e-5_DP , -0.0018171391_DP , & 
                                     & -1.9020783_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_C_32(0:64)=[ -1.5825584e-46_DP , 0.0_DP , & 
                                    & 3.924996e-44_DP , 0.0_DP , & 
                                    & -4.9470984e-42_DP , 0.0_DP , & 
                                    & 4.2262664e-40_DP , 0.0_DP , & 
                                    & -2.7538496e-38_DP , 0.0_DP , & 
                                    & 1.4603748e-36_DP , 0.0_DP , & 
                                    & -6.5674833e-35_DP , 0.0_DP , & 
                                    & 2.5770695e-33_DP , 0.0_DP , & 
                                    & -9.0106318e-32_DP , 0.0_DP , & 
                                    & 2.8529103e-30_DP , 0.0_DP , & 
                                    & -8.2849667e-29_DP , 0.0_DP , & 
                                    & 2.230019e-27_DP , 0.0_DP , & 
                                    & -5.6122487e-26_DP , 0.0_DP , & 
                                    & 1.3304717e-24_DP , 0.0_DP , & 
                                    & -2.9902625e-23_DP , 0.0_DP , & 
                                    & 6.4077053e-22_DP , 0.0_DP , & 
                                    & -1.3157442e-20_DP , 0.0_DP , & 
                                    & 2.6006962e-19_DP , 0.0_DP , & 
                                    & -4.9689262e-18_DP , 0.0_DP , & 
                                    & 9.2122434e-17_DP , 0.0_DP , & 
                                    & -1.6633217e-15_DP , 0.0_DP , & 
                                    & 2.9349974e-14_DP , 0.0_DP , & 
                                    & -5.0785531e-13_DP , 0.0_DP , & 
                                    & 8.6468772e-12_DP , 0.0_DP , & 
                                    & -1.4538105e-10_DP , 0.0_DP , & 
                                    & 2.4230175e-9_DP , 0.0_DP , & 
                                    & -4.0209003e-8_DP , 0.0_DP , & 
                                    & 6.6801241e-7_DP , 0.0_DP , & 
                                    & -1.1194438e-5_DP , 0.0_DP , & 
                                    & 1.9147574e-4_DP , 0.0_DP , & 
                                    & -0.0034192097_DP , 0.0_DP , & 
                                    & 0.067584_DP , 0.0_DP , & 
                                    & -2.0_DP ] 
REAL(DP),PARAMETER::THRESHOLD_0_A_33=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_A_33=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_A_33=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_A_33=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_A_33=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_A_33=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_A_33=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_B_33=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_B_33=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_B_33=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_B_33=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_B_33=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_B_33=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_B_33=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_C_33=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_C_33=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_C_33=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_C_33=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_C_33=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_C_33=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_C_33=125.0_DP 

REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_A_33(0:19)=[ -4.7278075e-33_DP , 0.0_DP , & 
                                     & 5.0873697e-30_DP , 0.0_DP , & 
                                     & -5.6088251e-27_DP , 0.0_DP , & 
                                     & 6.3312418e-24_DP , 0.0_DP , & 
                                     & -7.317698e-21_DP , 0.0_DP , & 
                                     & 8.6714721e-18_DP , 0.0_DP , & 
                                     & -1.057197e-14_DP , 0.0_DP , & 
                                     & 1.336599e-11_DP , 0.0_DP , & 
                                     & -1.7855627e-8_DP , 0.0_DP , & 
                                     & 2.6622739e-5_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_A_33(0:20)=[ 5.315624e-40_DP , -3.2293145e-38_DP , & 
                                     & 1.2827905e-36_DP , -7.6775592e-36_DP , & 
                                     & -4.1745916e-33_DP , 4.6175135e-31_DP , & 
                                     & -3.1589403e-29_DP , 1.4750783e-27_DP , & 
                                     & -2.9608321e-26_DP , -2.711134e-24_DP , & 
                                     & 3.9922196e-22_DP , -3.0944925e-20_DP , & 
                                     & 1.6475815e-18_DP , -4.860658e-17_DP , & 
                                     & -1.5735371e-15_DP , 3.6798478e-13_DP , & 
                                     & -3.2813611e-11_DP , 1.9678045e-9_DP , & 
                                     & -6.9871731e-8_DP , -1.415304e-6_DP , & 
                                     & 5.2942257e-4_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_A_33(0:20)=[ 2.8810732e-45_DP , -4.7056236e-43_DP , & 
                                     & 6.2710049e-41_DP , -7.3457826e-39_DP , & 
                                     & 7.7152438e-37_DP , -7.2086278e-35_DP , & 
                                     & 5.7261966e-33_DP , -3.2633257e-31_DP , & 
                                     & -7.1278977e-31_DP , 4.0459252e-27_DP , & 
                                     & -8.3070189e-25_DP , 1.2392273e-22_DP , & 
                                     & -1.5756399e-20_DP , 1.7808443e-18_DP , & 
                                     & -1.7958679e-16_DP , 1.5671782e-14_DP , & 
                                     & -1.052199e-12_DP , 2.2452683e-11_DP , & 
                                     & 9.2168056e-9_DP , -2.3686519e-6_DP , & 
                                     & 4.0737235e-4_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_A_33(0:68)=[ 2.7387122e-51_DP , 0.0_DP , & 
                                    & -6.5834429e-49_DP , 0.0_DP , & 
                                    & 8.0383918e-47_DP , 0.0_DP , & 
                                    & -6.6489003e-45_DP , 0.0_DP , & 
                                    & 4.1924563e-43_DP , 0.0_DP , & 
                                    & -2.1502057e-41_DP , 0.0_DP , & 
                                    & 9.3463985e-40_DP , 0.0_DP , & 
                                    & -3.5426881e-38_DP , 0.0_DP , & 
                                    & 1.1957603e-36_DP , 0.0_DP , & 
                                    & -3.6523094e-35_DP , 0.0_DP , & 
                                    & 1.022483e-33_DP , 0.0_DP , & 
                                    & -2.6511893e-32_DP , 0.0_DP , & 
                                    & 6.4224548e-31_DP , 0.0_DP , & 
                                    & -1.4643652e-29_DP , 0.0_DP , & 
                                    & 3.1627212e-28_DP , 0.0_DP , & 
                                    & -6.5068112e-27_DP , 0.0_DP , & 
                                    & 1.2815411e-25_DP , 0.0_DP , & 
                                    & -2.4271611e-24_DP , 0.0_DP , & 
                                    & 4.4385215e-23_DP , 0.0_DP , & 
                                    & -7.8665947e-22_DP , 0.0_DP , & 
                                    & 1.3560422e-20_DP , 0.0_DP , & 
                                    & -2.2811269e-19_DP , 0.0_DP , & 
                                    & 3.7567967e-18_DP , 0.0_DP , & 
                                    & -6.0765992e-17_DP , 0.0_DP , & 
                                    & 9.6845024e-16_DP , 0.0_DP , & 
                                    & -1.5259195e-14_DP , 0.0_DP , & 
                                    & 2.3857403e-13_DP , 0.0_DP , & 
                                    & -3.717099e-12_DP , 0.0_DP , & 
                                    & 5.8021649e-11_DP , 0.0_DP , & 
                                    & -9.1408376e-10_DP , 0.0_DP , & 
                                    & 1.4705337e-8_DP , 0.0_DP , & 
                                    & -2.4706548e-7_DP , 0.0_DP , & 
                                    & 4.595712e-6_DP , 0.0_DP , & 
                                    & -1.28e-4_DP , 4.7761194e-4_DP , & 
                                    & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_B_33(0:19)=[ 1.1110348e-31_DP , 0.0_DP , & 
                                     & -1.2464056e-28_DP , 0.0_DP , & 
                                     & 1.4302504e-25_DP , 0.0_DP , & 
                                     & -1.6777791e-22_DP , 0.0_DP , & 
                                     & 2.012367e-19_DP , 0.0_DP , & 
                                     & -2.4713696e-16_DP , 0.0_DP , & 
                                     & 3.1187311e-13_DP , 0.0_DP , & 
                                     & -4.0766271e-10_DP , 0.0_DP , & 
                                     & 5.6245224e-7_DP , 0.0_DP , & 
                                     & -8.6523902e-4_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_B_33(0:20)=[ -1.530212e-38_DP , 1.0246701e-36_DP , & 
                                     & -4.6126216e-35_DP , 7.6535593e-34_DP , & 
                                     & 1.0110183e-31_DP , -1.3444496e-29_DP , & 
                                     & 9.9448123e-28_DP , -5.0145865e-26_DP , & 
                                     & 1.2788251e-24_DP , 6.5673688e-23_DP , & 
                                     & -1.1923777e-20_DP , 9.8173584e-19_DP , & 
                                     & -5.4742473e-17_DP , 1.7634104e-15_DP , & 
                                     & 3.8699962e-14_DP , -1.1459566e-11_DP , & 
                                     & 1.06322e-9_DP , -6.5267203e-8_DP , & 
                                     & 2.3834807e-6_DP , 4.2503793e-5_DP , & 
                                     & -0.017506327_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_B_33(0:20)=[ -7.6981067e-44_DP , 1.3939289e-41_DP , & 
                                     & -1.9520754e-39_DP , 2.3641072e-37_DP , & 
                                     & -2.5532025e-35_DP , 2.4554196e-33_DP , & 
                                     & -2.0294582e-31_DP , 1.2656151e-29_DP , & 
                                     & -1.9287084e-28_DP , -1.1169062e-25_DP , & 
                                     & 2.5484912e-23_DP , -3.9471488e-21_DP , & 
                                     & 5.127008e-19_DP , -5.8837466e-17_DP , & 
                                     & 6.0108991e-15_DP , -5.3186537e-13_DP , & 
                                     & 3.6536114e-11_DP , -9.176993e-10_DP , & 
                                     & -2.9156988e-7_DP , 7.7902867e-5_DP , & 
                                     & -0.01356172_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_B_33(0:68)=[ -1.8349372e-49_DP , 0.0_DP , & 
                                    & 4.3450723e-47_DP , 0.0_DP , & 
                                    & -5.2249547e-45_DP , 0.0_DP , & 
                                    & 4.2552962e-43_DP , 0.0_DP , & 
                                    & -2.6412475e-41_DP , 0.0_DP , & 
                                    & 1.3331276e-39_DP , 0.0_DP , & 
                                    & -5.7013031e-38_DP , 0.0_DP , & 
                                    & 2.1256129e-36_DP , 0.0_DP , & 
                                    & -7.0549855e-35_DP , 0.0_DP , & 
                                    & 2.1183395e-33_DP , 0.0_DP , & 
                                    & -5.8281533e-32_DP , 0.0_DP , & 
                                    & 1.484666e-30_DP , 0.0_DP , & 
                                    & -3.5323501e-29_DP , 0.0_DP , & 
                                    & 7.9075721e-28_DP , 0.0_DP , & 
                                    & -1.6762422e-26_DP , 0.0_DP , & 
                                    & 3.3835418e-25_DP , 0.0_DP , & 
                                    & -6.5358594e-24_DP , 0.0_DP , & 
                                    & 1.2135806e-22_DP , 0.0_DP , & 
                                    & -2.1748755e-21_DP , 0.0_DP , & 
                                    & 3.7759655e-20_DP , 0.0_DP , & 
                                    & -6.3733985e-19_DP , 0.0_DP , & 
                                    & 1.0493184e-17_DP , 0.0_DP , & 
                                    & -1.6905585e-16_DP , 0.0_DP , & 
                                    & 2.6737036e-15_DP , 0.0_DP , & 
                                    & -4.1643361e-14_DP , 0.0_DP , & 
                                    & 6.4088619e-13_DP , 0.0_DP , & 
                                    & -9.7815353e-12_DP , 0.0_DP , & 
                                    & 1.4868396e-10_DP , 0.0_DP , & 
                                    & -2.2628443e-9_DP , 0.0_DP , & 
                                    & 3.4735183e-8_DP , 0.0_DP , & 
                                    & -5.4409748e-7_DP , 0.0_DP , & 
                                    & 8.8943572e-6_DP , 0.0_DP , & 
                                    & -1.6084992e-4_DP , 0.0_DP , & 
                                    & 0.004352_DP , -0.016_DP , & 
                                    & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_C_33(0:19)=[ 5.0873697e-30_DP , 0.0_DP , & 
                                     & -5.6088251e-27_DP , 0.0_DP , & 
                                     & 6.3312418e-24_DP , 0.0_DP , & 
                                     & -7.317698e-21_DP , 0.0_DP , & 
                                     & 8.6714721e-18_DP , 0.0_DP , & 
                                     & -1.057197e-14_DP , 0.0_DP , & 
                                     & 1.336599e-11_DP , 0.0_DP , & 
                                     & -1.7855627e-8_DP , 0.0_DP , & 
                                     & 2.6622739e-5_DP , 0.0_DP , & 
                                     & -0.059701493_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_C_33(0:20)=[ -6.1761802e-37_DP , 3.9868629e-35_DP , & 
                                     & -1.7353713e-33_DP , 2.5098293e-32_DP , & 
                                     & 4.1492537e-30_DP , -5.2948362e-28_DP , & 
                                     & 3.8925999e-26_DP , -1.9842704e-24_DP , & 
                                     & 5.4087761e-23_DP , 2.1994364e-21_DP , & 
                                     & -4.4885603e-19_DP , 3.8789262e-17_DP , & 
                                     & -2.3152412e-15_DP , 8.9114615e-14_DP , & 
                                     & 5.1023527e-14_DP , -3.935947e-10_DP , & 
                                     & 4.487469e-8_DP , -3.4829659e-6_DP , & 
                                     & 2.1321284e-4_DP , -0.010297496_DP , & 
                                     & -1.6615182_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_C_33(0:20)=[ -2.5916913e-42_DP , 4.906035e-40_DP , & 
                                     & -7.0531662e-38_DP , 8.7607715e-36_DP , & 
                                     & -9.758152e-34_DP , 9.8043969e-32_DP , & 
                                     & -8.7173373e-30_DP , 6.4004163e-28_DP , & 
                                     & -2.8644737e-26_DP , -1.7583947e-24_DP , & 
                                     & 7.2112809e-22_DP , -1.3120823e-19_DP , & 
                                     & 1.901808e-17_DP , -2.4371329e-15_DP , & 
                                     & 2.8628947e-13_DP , -3.1269298e-11_DP , & 
                                     & 3.1853524e-9_DP , -3.0076395e-7_DP , & 
                                     & 2.5810026e-5_DP , -0.0019135415_DP , & 
                                     & -1.8964257_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_C_33(0:66)=[ 4.2792379e-47_DP , 0.0_DP , & 
                                    & -1.0286629e-44_DP , 0.0_DP , & 
                                    & 1.2559987e-42_DP , 0.0_DP , & 
                                    & -1.0388907e-40_DP , 0.0_DP , & 
                                    & 6.550713e-39_DP , 0.0_DP , & 
                                    & -3.3596965e-37_DP , 0.0_DP , & 
                                    & 1.4603748e-35_DP , 0.0_DP , & 
                                    & -5.5354502e-34_DP , 0.0_DP , & 
                                    & 1.8683754e-32_DP , 0.0_DP , & 
                                    & -5.7067335e-31_DP , 0.0_DP , & 
                                    & 1.5976297e-29_DP , 0.0_DP , & 
                                    & -4.1424833e-28_DP , 0.0_DP , & 
                                    & 1.0035086e-26_DP , 0.0_DP , & 
                                    & -2.2880706e-25_DP , 0.0_DP , & 
                                    & 4.9417519e-24_DP , 0.0_DP , & 
                                    & -1.0166892e-22_DP , 0.0_DP , & 
                                    & 2.0024079e-21_DP , 0.0_DP , & 
                                    & -3.7924392e-20_DP , 0.0_DP , & 
                                    & 6.9351899e-19_DP , 0.0_DP , & 
                                    & -1.2291554e-17_DP , 0.0_DP , & 
                                    & 2.118816e-16_DP , 0.0_DP , & 
                                    & -3.5642608e-15_DP , 0.0_DP , & 
                                    & 5.8699948e-14_DP , 0.0_DP , & 
                                    & -9.4946862e-13_DP , 0.0_DP , & 
                                    & 1.5132035e-11_DP , 0.0_DP , & 
                                    & -2.3842492e-10_DP , 0.0_DP , & 
                                    & 3.7277192e-9_DP , 0.0_DP , & 
                                    & -5.8079671e-8_DP , 0.0_DP , & 
                                    & 9.0658827e-7_DP , 0.0_DP , & 
                                    & -1.4282559e-5_DP , 0.0_DP , & 
                                    & 2.2977089e-4_DP , 0.0_DP , & 
                                    & -0.0038603981_DP , 0.0_DP , & 
                                    & 0.071808_DP , 0.0_DP , & 
                                    & -2.0_DP ] 
REAL(DP),PARAMETER::THRESHOLD_0_A_128=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_A_128=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_A_128=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_A_128=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_A_128=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_A_128=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_A_128=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_B_128=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_B_128=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_B_128=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_B_128=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_B_128=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_B_128=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_B_128=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_C_128=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_C_128=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_C_128=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_C_128=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_C_128=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_C_128=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_C_128=125.0_DP 

REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_A_128(0:19)=[ -1.8629844e-45_DP , 0.0_DP , & 
                                      & 3.2185016e-41_DP , 0.0_DP , & 
                                      & -5.5994828e-37_DP , 0.0_DP , & 
                                      & 9.8241806e-33_DP , 0.0_DP , & 
                                      & -1.7417932e-28_DP , 0.0_DP , & 
                                      & 3.130715e-24_DP , 0.0_DP , & 
                                      & -5.7352089e-20_DP , 0.0_DP , & 
                                      & 1.0812507e-15_DP , 0.0_DP , & 
                                      & -2.1412982e-11_DP , 0.0_DP , & 
                                      & 4.7132114e-7_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_A_128(0:20)=[ 3.2153926e-48_DP , -2.5820487e-46_DP , & 
                                      & -3.746475e-44_DP , 9.014081e-42_DP , & 
                                      & -1.7863551e-40_DP , -1.6270565e-37_DP , & 
                                      & 2.0408661e-35_DP , 1.1838537e-33_DP , & 
                                      & -5.3785674e-31_DP , 3.1628542e-29_DP , & 
                                      & 7.7752438e-27_DP , -1.466843e-24_DP , & 
                                      & -8.8618938e-24_DP , 3.1894852e-20_DP , & 
                                      & -3.182277e-18_DP , -3.538598e-16_DP , & 
                                      & 1.0850621e-13_DP , -3.7178104e-12_DP , & 
                                      & -2.1642793e-9_DP , 3.3918029e-7_DP , & 
                                      & 2.1187888e-5_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_A_128(0:20)=[ 9.1693595e-50_DP , -1.6734937e-47_DP , & 
                                      & 8.7993589e-46_DP , 2.867189e-43_DP , & 
                                      & -8.3626245e-41_DP , 9.1676646e-39_DP , & 
                                      & 4.6654894e-37_DP , -3.5576779e-34_DP , & 
                                      & 6.0366901e-32_DP , -2.3593142e-30_DP , & 
                                      & -1.2434438e-27_DP , 3.2752026e-25_DP , & 
                                      & -3.228592e-23_DP , -2.857475e-21_DP , & 
                                      & 1.5657732e-18_DP , -2.4651946e-16_DP , & 
                                      & 4.5440769e-15_DP , 6.8323061e-12_DP , & 
                                      & -1.6565348e-9_DP , 1.3517458e-7_DP , & 
                                      & 3.2811849e-5_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_A_128(0:258)=[ -8.4925409e-36_DP , 0.0_DP , & 
                                      & 5.2037628e-34_DP , 0.0_DP , & 
                                      & -1.6005916e-32_DP , 0.0_DP , & 
                                      & 3.2951289e-31_DP , 0.0_DP , & 
                                      & -5.10802e-30_DP , 0.0_DP , & 
                                      & 6.3599953e-29_DP , 0.0_DP , & 
                                      & -6.6255337e-28_DP , 0.0_DP , & 
                                      & 5.9399994e-27_DP , 0.0_DP , & 
                                      & -4.6785946e-26_DP , 0.0_DP , & 
                                      & 3.2889297e-25_DP , 0.0_DP , & 
                                      & -2.0893263e-24_DP , 0.0_DP , & 
                                      & 1.2115537e-23_DP , 0.0_DP , & 
                                      & -6.4665893e-23_DP , 0.0_DP , & 
                                      & 3.199176e-22_DP , 0.0_DP , & 
                                      & -1.4757616e-21_DP , 0.0_DP , & 
                                      & 6.3802632e-21_DP , 0.0_DP , & 
                                      & -2.5968539e-20_DP , 0.0_DP , & 
                                      & 9.9896561e-20_DP , 0.0_DP , & 
                                      & -3.6446922e-19_DP , 0.0_DP , & 
                                      & 1.2651118e-18_DP , 0.0_DP , & 
                                      & -4.1895496e-18_DP , 0.0_DP , & 
                                      & 1.3270013e-17_DP , 0.0_DP , & 
                                      & -4.0293501e-17_DP , 0.0_DP , & 
                                      & 1.1753433e-16_DP , 0.0_DP , & 
                                      & -3.2998228e-16_DP , 0.0_DP , & 
                                      & 8.9325538e-16_DP , 0.0_DP , & 
                                      & -2.3351979e-15_DP , 0.0_DP , & 
                                      & 5.9045425e-15_DP , 0.0_DP , & 
                                      & -1.4459993e-14_DP , 0.0_DP , & 
                                      & 3.4342521e-14_DP , 0.0_DP , & 
                                      & -7.9196147e-14_DP , 0.0_DP , & 
                                      & 1.7753149e-13_DP , 0.0_DP , & 
                                      & -3.8726421e-13_DP , 0.0_DP , & 
                                      & 8.228739e-13_DP , 0.0_DP , & 
                                      & -1.7047525e-12_DP , 0.0_DP , & 
                                      & 3.4464865e-12_DP , 0.0_DP , & 
                                      & -6.8052338e-12_DP , 0.0_DP , & 
                                      & 1.3134254e-11_DP , 0.0_DP , & 
                                      & -2.4796508e-11_DP , 0.0_DP , & 
                                      & 4.5825681e-11_DP , 0.0_DP , & 
                                      & -8.2957559e-11_DP , 0.0_DP , & 
                                      & 1.4720176e-10_DP , 0.0_DP , & 
                                      & -2.5618189e-10_DP , 0.0_DP , & 
                                      & 4.375408e-10_DP , 0.0_DP , & 
                                      & -7.3378448e-10_DP , 0.0_DP , & 
                                      & 1.2090186e-9_DP , 0.0_DP , & 
                                      & -1.958109e-9_DP , 0.0_DP , & 
                                      & 3.1188607e-9_DP , 0.0_DP , & 
                                      & -4.8878472e-9_DP , 0.0_DP , & 
                                      & 7.5405165e-9_DP , 0.0_DP , & 
                                      & -1.1456137e-8_DP , 0.0_DP , & 
                                      & 1.714801e-8_DP , 0.0_DP , & 
                                      & -2.5299145e-8_DP , 0.0_DP , & 
                                      & 3.6803276e-8_DP , 0.0_DP , & 
                                      & -5.2810672e-8_DP , 0.0_DP , & 
                                      & 7.4777689e-8_DP , 0.0_DP , & 
                                      & -1.0451842e-7_DP , 0.0_DP , & 
                                      & 1.4425619e-7_DP , 0.0_DP , & 
                                      & -1.9667205e-7_DP , 0.0_DP , & 
                                      & 2.6494682e-7_DP , 0.0_DP , & 
                                      & -3.5279286e-7_DP , 0.0_DP , & 
                                      & 4.6447147e-7_DP , 0.0_DP , & 
                                      & -6.0479184e-7_DP , 0.0_DP , & 
                                      & 7.7908762e-7_DP , 0.0_DP , & 
                                      & -9.9316794e-7_DP , 0.0_DP , & 
                                      & 1.2532404e-6_DP , 0.0_DP , & 
                                      & -1.5658049e-6_DP , 0.0_DP , & 
                                      & 1.9375184e-6_DP , 0.0_DP , & 
                                      & -2.3750327e-6_DP , 0.0_DP , & 
                                      & 2.8848084e-6_DP , 0.0_DP , & 
                                      & -3.4729097e-6_DP , 0.0_DP , & 
                                      & 4.1447885e-6_DP , 0.0_DP , & 
                                      & -4.905063e-6_DP , 0.0_DP , & 
                                      & 5.7573015e-6_DP , 0.0_DP , & 
                                      & -6.7038205e-6_DP , 0.0_DP , & 
                                      & 7.7455049e-6_DP , 0.0_DP , & 
                                      & -8.8816602e-6_DP , 0.0_DP , & 
                                      & 1.0109905e-5_DP , 0.0_DP , & 
                                      & -1.1426106e-5_DP , 0.0_DP , & 
                                      & 1.2824369e-5_DP , 0.0_DP , & 
                                      & -1.4297072e-5_DP , 0.0_DP , & 
                                      & 1.5834964e-5_DP , 0.0_DP , & 
                                      & -1.74273e-5_DP , 0.0_DP , & 
                                      & 1.9062033e-5_DP , 0.0_DP , & 
                                      & -2.0726042e-5_DP , 0.0_DP , & 
                                      & 2.2405386e-5_DP , 0.0_DP , & 
                                      & -2.4085598e-5_DP , 0.0_DP , & 
                                      & 2.5751971e-5_DP , 0.0_DP , & 
                                      & -2.7389869e-5_DP , 0.0_DP , & 
                                      & 2.8985019e-5_DP , 0.0_DP , & 
                                      & -3.0523794e-5_DP , 0.0_DP , & 
                                      & 3.1993473e-5_DP , 0.0_DP , & 
                                      & -3.3382473e-5_DP , 0.0_DP , & 
                                      & 3.4680542e-5_DP , 0.0_DP , & 
                                      & -3.5878923e-5_DP , 0.0_DP , & 
                                      & 3.6970465e-5_DP , 0.0_DP , & 
                                      & -3.7949705e-5_DP , 0.0_DP , & 
                                      & 3.8812904e-5_DP , 0.0_DP , & 
                                      & -3.9558045e-5_DP , 0.0_DP , & 
                                      & 4.0184799e-5_DP , 0.0_DP , & 
                                      & -4.0694463e-5_DP , 0.0_DP , & 
                                      & 4.1089864e-5_DP , 0.0_DP , & 
                                      & -4.1375262e-5_DP , 0.0_DP , & 
                                      & 4.1556217e-5_DP , 0.0_DP , & 
                                      & -4.1639469e-5_DP , 0.0_DP , & 
                                      & 4.1632808e-5_DP , 0.0_DP , & 
                                      & -4.1544949e-5_DP , 0.0_DP , & 
                                      & 4.1385427e-5_DP , 0.0_DP , & 
                                      & -4.1164503e-5_DP , 0.0_DP , & 
                                      & 4.0893104e-5_DP , 0.0_DP , & 
                                      & -4.0582795e-5_DP , 0.0_DP , & 
                                      & 4.0245803e-5_DP , 0.0_DP , & 
                                      & -3.9895102e-5_DP , 0.0_DP , & 
                                      & 3.9544579e-5_DP , 0.0_DP , & 
                                      & -3.9209324e-5_DP , 0.0_DP , & 
                                      & 3.8906078e-5_DP , 0.0_DP , & 
                                      & -3.8653936e-5_DP , 0.0_DP , & 
                                      & 3.847541e-5_DP , 0.0_DP , & 
                                      & -3.8398111e-5_DP , 0.0_DP , & 
                                      & 3.8457428e-5_DP , 0.0_DP , & 
                                      & -3.8700986e-5_DP , 0.0_DP , & 
                                      & 3.9196429e-5_DP , 0.0_DP , & 
                                      & -4.0045859e-5_DP , 0.0_DP , & 
                                      & 4.1414869e-5_DP , 0.0_DP , & 
                                      & -4.3597389e-5_DP , 0.0_DP , & 
                                      & 4.7183321e-5_DP , 0.0_DP , & 
                                      & -5.359792e-5_DP , 0.0_DP , & 
                                      & 6.7633152e-5_DP , 0.0_DP , & 
                                      & -1.28e-4_DP , 1.2451362e-4_DP , & 
                                      & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_B_128(0:19)=[ 2.2076365e-43_DP , 0.0_DP , & 
                                      & -3.8461094e-39_DP , 0.0_DP , & 
                                      & 6.7473768e-35_DP , 0.0_DP , & 
                                      & -1.1936379e-30_DP , 0.0_DP , & 
                                      & 2.1336967e-26_DP , 0.0_DP , & 
                                      & -3.866433e-22_DP , 0.0_DP , & 
                                      & 7.1403351e-18_DP , 0.0_DP , & 
                                      & -1.3569697e-13_DP , 0.0_DP , & 
                                      & 2.7087422e-9_DP , 0.0_DP , & 
                                      & -6.0093445e-5_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_B_128(0:20)=[ -3.8133176e-46_DP , 3.2204973e-44_DP , & 
                                      & 4.335658e-42_DP , -1.0940418e-39_DP , & 
                                      & 2.5267246e-38_DP , 1.9534576e-35_DP , & 
                                      & -2.5304626e-33_DP , -1.366952e-31_DP , & 
                                      & 6.6003275e-29_DP , -4.0358534e-27_DP , & 
                                      & -9.4765714e-25_DP , 1.8309892e-22_DP , & 
                                      & 7.6883516e-22_DP , -3.9726814e-18_DP , & 
                                      & 4.0336623e-16_DP , 4.3932063e-14_DP , & 
                                      & -1.3716015e-11_DP , 4.8115364e-10_DP , & 
                                      & 2.7458464e-7_DP , -4.33537e-5_DP , & 
                                      & -0.0027035702_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_B_128(0:20)=[ -1.0898141e-47_DP , 2.0747837e-45_DP , & 
                                      & -1.2061056e-43_DP , -3.3470966e-41_DP , & 
                                      & 1.027886e-38_DP , -1.1716046e-36_DP , & 
                                      & -4.9576673e-35_DP , 4.355237e-32_DP , & 
                                      & -7.596011e-30_DP , 3.2523614e-28_DP , & 
                                      & 1.5164596e-25_DP , -4.1070474e-23_DP , & 
                                      & 4.1508382e-21_DP , 3.4284127e-19_DP , & 
                                      & -1.9672177e-16_DP , 3.1407924e-14_DP , & 
                                      & -6.3418356e-13_DP , -8.6337791e-10_DP , & 
                                      & 2.1140476e-7_DP , -1.7400412e-5_DP , & 
                                      & -0.0041931579_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_B_128(0:258)=[ 2.182583e-33_DP , 0.0_DP , & 
                                      & -1.3321633e-31_DP , 0.0_DP , & 
                                      & 4.0815086e-30_DP , 0.0_DP , & 
                                      & -8.3696274e-29_DP , 0.0_DP , & 
                                      & 1.292329e-27_DP , 0.0_DP , & 
                                      & -1.6027188e-26_DP , 0.0_DP , & 
                                      & 1.663009e-25_DP , 0.0_DP , & 
                                      & -1.4849998e-24_DP , 0.0_DP , & 
                                      & 1.1649701e-23_DP , 0.0_DP , & 
                                      & -8.1565457e-23_DP , 0.0_DP , & 
                                      & 5.160636e-22_DP , 0.0_DP , & 
                                      & -2.980422e-21_DP , 0.0_DP , & 
                                      & 1.5843144e-20_DP , 0.0_DP , & 
                                      & -7.8059895e-20_DP , 0.0_DP , & 
                                      & 3.5861007e-19_DP , 0.0_DP , & 
                                      & -1.5440237e-18_DP , 0.0_DP , & 
                                      & 6.2584179e-18_DP , 0.0_DP , & 
                                      & -2.3975175e-17_DP , 0.0_DP , & 
                                      & 8.7108143e-17_DP , 0.0_DP , & 
                                      & -3.010966e-16_DP , 0.0_DP , & 
                                      & 9.9292325e-16_DP , 0.0_DP , & 
                                      & -3.1317231e-15_DP , 0.0_DP , & 
                                      & 9.4689728e-15_DP , 0.0_DP , & 
                                      & -2.7503034e-14_DP , 0.0_DP , & 
                                      & 7.6885871e-14_DP , 0.0_DP , & 
                                      & -2.0723525e-13_DP , 0.0_DP , & 
                                      & 5.3943072e-13_DP , 0.0_DP , & 
                                      & -1.3580448e-12_DP , 0.0_DP , & 
                                      & 3.3113384e-12_DP , 0.0_DP , & 
                                      & -7.8300949e-12_DP , 0.0_DP , & 
                                      & 1.7977525e-11_DP , 0.0_DP , & 
                                      & -4.0122118e-11_DP , 0.0_DP , & 
                                      & 8.7134447e-11_DP , 0.0_DP , & 
                                      & -1.8432375e-10_DP , 0.0_DP , & 
                                      & 3.801598e-10_DP , 0.0_DP , & 
                                      & -7.6512e-10_DP , 0.0_DP , & 
                                      & 1.5039567e-9_DP , 0.0_DP , & 
                                      & -2.8895358e-9_DP , 0.0_DP , & 
                                      & 5.4304353e-9_DP , 0.0_DP , & 
                                      & -9.9899985e-9_DP , 0.0_DP , & 
                                      & 1.800179e-8_DP , 0.0_DP , & 
                                      & -3.179558e-8_DP , 0.0_DP , & 
                                      & 5.5079106e-8_DP , 0.0_DP , & 
                                      & -9.3633732e-8_DP , 0.0_DP , & 
                                      & 1.5629609e-7_DP , 0.0_DP , & 
                                      & -2.5631194e-7_DP , 0.0_DP , & 
                                      & 4.13161e-7_DP , 0.0_DP , & 
                                      & -6.5496075e-7_DP , 0.0_DP , & 
                                      & 1.0215601e-6_DP , 0.0_DP , & 
                                      & -1.5684274e-6_DP , 0.0_DP , & 
                                      & 2.3714204e-6_DP , 0.0_DP , & 
                                      & -3.5324901e-6_DP , 0.0_DP , & 
                                      & 5.1863247e-6_DP , 0.0_DP , & 
                                      & -7.5078682e-6_DP , 0.0_DP , & 
                                      & 1.0720566e-5_DP , 0.0_DP , & 
                                      & -1.5105093e-5_DP , 0.0_DP , & 
                                      & 2.1008202e-5_DP , 0.0_DP , & 
                                      & -2.8851239e-5_DP , 0.0_DP , & 
                                      & 3.9137739e-5_DP , 0.0_DP , & 
                                      & -5.2459471e-5_DP , 0.0_DP , & 
                                      & 6.9500193e-5_DP , 0.0_DP , & 
                                      & -9.1036408e-5_DP , 0.0_DP , & 
                                      & 1.1793441e-4_DP , 0.0_DP , & 
                                      & -1.51143e-4_DP , 0.0_DP , & 
                                      & 1.9168141e-4_DP , 0.0_DP , & 
                                      & -2.4062215e-4_DP , 0.0_DP , & 
                                      & 2.9906873e-4_DP , 0.0_DP , & 
                                      & -3.6812849e-4_DP , 0.0_DP , & 
                                      & 4.4888119e-4_DP , 0.0_DP , & 
                                      & -5.4234398e-4_DP , 0.0_DP , & 
                                      & 6.4943412e-4_DP , 0.0_DP , & 
                                      & -7.7093067e-4_DP , 0.0_DP , & 
                                      & 9.0743665e-4_DP , 0.0_DP , & 
                                      & -0.0010593435_DP , 0.0_DP , & 
                                      & 0.0012267992_DP , 0.0_DP , & 
                                      & -0.0014096819_DP , 0.0_DP , & 
                                      & 0.0016075805_DP , 0.0_DP , & 
                                      & -0.0018197829_DP , 0.0_DP , & 
                                      & 0.002045273_DP , 0.0_DP , & 
                                      & -0.0022827376_DP , 0.0_DP , & 
                                      & 0.0025305818_DP , 0.0_DP , & 
                                      & -0.0027869536_DP , 0.0_DP , & 
                                      & 0.0030497775_DP , 0.0_DP , & 
                                      & -0.0033167938_DP , 0.0_DP , & 
                                      & 0.0035856052_DP , 0.0_DP , & 
                                      & -0.0038537265_DP , 0.0_DP , & 
                                      & 0.0041186372_DP , 0.0_DP , & 
                                      & -0.0043778351_DP , 0.0_DP , & 
                                      & 0.0046288879_DP , 0.0_DP , & 
                                      & -0.0048694832_DP , 0.0_DP , & 
                                      & 0.0050974736_DP , 0.0_DP , & 
                                      & -0.0053109165_DP , 0.0_DP , & 
                                      & 0.005508108_DP , 0.0_DP , & 
                                      & -0.0056876089_DP , 0.0_DP , & 
                                      & 0.0058482644_DP , 0.0_DP , & 
                                      & -0.0059892153_DP , 0.0_DP , & 
                                      & 0.0061099026_DP , 0.0_DP , & 
                                      & -0.0062100647_DP , 0.0_DP , & 
                                      & 0.0062897292_DP , 0.0_DP , & 
                                      & -0.0063491983_DP , 0.0_DP , & 
                                      & 0.0063890306_DP , 0.0_DP , & 
                                      & -0.0064100189_DP , 0.0_DP , & 
                                      & 0.0064131656_DP , 0.0_DP , & 
                                      & -0.0063996574_DP , 0.0_DP , & 
                                      & 0.0063708388_DP , 0.0_DP , & 
                                      & -0.0063281868_DP , 0.0_DP , & 
                                      & 0.0062732873_DP , 0.0_DP , & 
                                      & -0.0062078141_DP , 0.0_DP , & 
                                      & 0.006133511_DP , 0.0_DP , & 
                                      & -0.0060521794_DP , 0.0_DP , & 
                                      & 0.0059656709_DP , 0.0_DP , & 
                                      & -0.0058758873_DP , 0.0_DP , & 
                                      & 0.0057847898_DP , 0.0_DP , & 
                                      & -0.0056944194_DP , 0.0_DP , & 
                                      & 0.0056069333_DP , 0.0_DP , & 
                                      & -0.0055246631_DP , 0.0_DP , & 
                                      & 0.005450205_DP , 0.0_DP , & 
                                      & -0.0053865574_DP , 0.0_DP , & 
                                      & 0.0053373374_DP , 0.0_DP , & 
                                      & -0.005307125_DP , 0.0_DP , & 
                                      & 0.0053020351_DP , 0.0_DP , & 
                                      & -0.0053307143_DP , 0.0_DP , & 
                                      & 0.0054061909_DP , 0.0_DP , & 
                                      & -0.0055495924_DP , 0.0_DP , & 
                                      & 0.0057984527_DP , 0.0_DP , & 
                                      & -0.0062281984_DP , 0.0_DP , & 
                                      & 0.0070213276_DP , 0.0_DP , & 
                                      & -0.0087923098_DP , 0.0_DP , & 
                                      & 0.016512_DP , -0.016_DP , & 
                                      & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_C_128(0:19)=[ 3.2185016e-41_DP , 0.0_DP , & 
                                      & -5.5994828e-37_DP , 0.0_DP , & 
                                      & 9.8241806e-33_DP , 0.0_DP , & 
                                      & -1.7417932e-28_DP , 0.0_DP , & 
                                      & 3.130715e-24_DP , 0.0_DP , & 
                                      & -5.7352089e-20_DP , 0.0_DP , & 
                                      & 1.0812507e-15_DP , 0.0_DP , & 
                                      & -2.1412982e-11_DP , 0.0_DP , & 
                                      & 4.7132114e-7_DP , 0.0_DP , & 
                                      & -0.015564202_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_C_128(0:20)=[ -5.5246756e-44_DP , 4.6220938e-42_DP , & 
                                      & 6.2911071e-40_DP , -1.58034e-37_DP , & 
                                      & 3.6915071e-36_DP , 2.8179557e-33_DP , & 
                                      & -3.6844971e-31_DP , -1.9197498e-29_DP , & 
                                      & 9.5934561e-27_DP , -6.1024724e-25_DP , & 
                                      & -1.3610808e-22_DP , 2.7341555e-20_DP , & 
                                      & -1.4946587e-20_DP , -5.9235037e-16_DP , & 
                                      & 6.5164535e-14_DP , 6.2481608e-12_DP , & 
                                      & -2.2647948e-9_DP , 1.1345783e-7_DP , & 
                                      & 4.9695218e-5_DP , -0.012597463_DP , & 
                                      & -0.7252404_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_C_128(0:20)=[ -1.5501156e-45_DP , 2.953567e-43_DP , & 
                                      & -1.7483107e-41_DP , -4.6903955e-39_DP , & 
                                      & 1.4638194e-36_DP , -1.7078135e-34_DP , & 
                                      & -6.1211669e-33_DP , 6.1563881e-30_DP , & 
                                      & -1.1116376e-27_DP , 5.5238365e-26_DP , & 
                                      & 2.0783694e-23_DP , -6.0394565e-21_DP , & 
                                      & 6.71419e-19_DP , 3.8060435e-17_DP , & 
                                      & -2.9102082e-14_DP , 5.2759269e-12_DP , & 
                                      & -2.4463277e-10_DP , -1.2780931e-7_DP , & 
                                      & 4.3281417e-5_DP , -0.0076500868_DP , & 
                                      & -1.2283017_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_C_128(0:256)=[ -1.3269595e-31_DP , 0.0_DP , & 
                                      & 8.1308793e-30_DP , 0.0_DP , & 
                                      & -2.5009244e-28_DP , 0.0_DP , & 
                                      & 5.1486389e-27_DP , 0.0_DP , & 
                                      & -7.9812812e-26_DP , 0.0_DP , & 
                                      & 9.9374926e-25_DP , 0.0_DP , & 
                                      & -1.0352396e-23_DP , 0.0_DP , & 
                                      & 9.281249e-23_DP , 0.0_DP , & 
                                      & -7.3103041e-22_DP , 0.0_DP , & 
                                      & 5.1389527e-21_DP , 0.0_DP , & 
                                      & -3.2645724e-20_DP , 0.0_DP , & 
                                      & 1.8930526e-19_DP , 0.0_DP , & 
                                      & -1.0104046e-18_DP , 0.0_DP , & 
                                      & 4.9987125e-18_DP , 0.0_DP , & 
                                      & -2.3058775e-17_DP , 0.0_DP , & 
                                      & 9.9691613e-17_DP , 0.0_DP , & 
                                      & -4.0575842e-16_DP , 0.0_DP , & 
                                      & 1.5608838e-15_DP , 0.0_DP , & 
                                      & -5.6948316e-15_DP , 0.0_DP , & 
                                      & 1.9767371e-14_DP , 0.0_DP , & 
                                      & -6.5461712e-14_DP , 0.0_DP , & 
                                      & 2.0734396e-13_DP , 0.0_DP , & 
                                      & -6.2958596e-13_DP , 0.0_DP , & 
                                      & 1.8364739e-12_DP , 0.0_DP , & 
                                      & -5.1559731e-12_DP , 0.0_DP , & 
                                      & 1.3957115e-11_DP , 0.0_DP , & 
                                      & -3.6487468e-11_DP , 0.0_DP , & 
                                      & 9.2258476e-11_DP , 0.0_DP , & 
                                      & -2.2593739e-10_DP , 0.0_DP , & 
                                      & 5.366019e-10_DP , 0.0_DP , & 
                                      & -1.2374398e-9_DP , 0.0_DP , & 
                                      & 2.7739296e-9_DP , 0.0_DP , & 
                                      & -6.0510032e-9_DP , 0.0_DP , & 
                                      & 1.2857405e-8_DP , 0.0_DP , & 
                                      & -2.6636757e-8_DP , 0.0_DP , & 
                                      & 5.3851351e-8_DP , 0.0_DP , & 
                                      & -1.0633178e-7_DP , 0.0_DP , & 
                                      & 2.0522271e-7_DP , 0.0_DP , & 
                                      & -3.8744544e-7_DP , 0.0_DP , & 
                                      & 7.1602627e-7_DP , 0.0_DP , & 
                                      & -1.2962119e-6_DP , 0.0_DP , & 
                                      & 2.3000275e-6_DP , 0.0_DP , & 
                                      & -4.002842e-6_DP , 0.0_DP , & 
                                      & 6.836575e-6_DP , 0.0_DP , & 
                                      & -1.1465382e-5_DP , 0.0_DP , & 
                                      & 1.8890916e-5_DP , 0.0_DP , & 
                                      & -3.0595453e-5_DP , 0.0_DP , & 
                                      & 4.8732199e-5_DP , 0.0_DP , & 
                                      & -7.6372613e-5_DP , 0.0_DP , & 
                                      & 1.1782057e-4_DP , 0.0_DP , & 
                                      & -1.7900214e-4_DP , 0.0_DP , & 
                                      & 2.6793766e-4_DP , 0.0_DP , & 
                                      & -3.9529914e-4_DP , 0.0_DP , & 
                                      & 5.7505118e-4_DP , 0.0_DP , & 
                                      & -8.2516675e-4_DP , 0.0_DP , & 
                                      & 0.0011684014_DP , 0.0_DP , & 
                                      & -0.0016331003_DP , 0.0_DP , & 
                                      & 0.002254003_DP , 0.0_DP , & 
                                      & -0.0030730008_DP , 0.0_DP , & 
                                      & 0.0041397941_DP , 0.0_DP , & 
                                      & -0.0055123884_DP , 0.0_DP , & 
                                      & 0.0072573667_DP , 0.0_DP , & 
                                      & -0.0094498725_DP , 0.0_DP , & 
                                      & 0.012173244_DP , 0.0_DP , & 
                                      & -0.015518249_DP , 0.0_DP , & 
                                      & 0.019581881_DP , 0.0_DP , & 
                                      & -0.024465701_DP , 0.0_DP , & 
                                      & 0.030273725_DP , 0.0_DP , & 
                                      & -0.037109887_DP , 0.0_DP , & 
                                      & 0.045075131_DP , 0.0_DP , & 
                                      & -0.054264215_DP , 0.0_DP , & 
                                      & 0.064762321_DP , 0.0_DP , & 
                                      & -0.076641609_DP , 0.0_DP , & 
                                      & 0.089957836_DP , 0.0_DP , & 
                                      & -0.1047472_DP , 0.0_DP , & 
                                      & 0.12102351_DP , 0.0_DP , & 
                                      & -0.13877594_DP , 0.0_DP , & 
                                      & 0.15796726_DP , 0.0_DP , & 
                                      & -0.17853291_DP , 0.0_DP , & 
                                      & 0.20038076_DP , 0.0_DP , & 
                                      & -0.22339175_DP , 0.0_DP , & 
                                      & 0.24742131_DP , 0.0_DP , & 
                                      & -0.27230156_DP , 0.0_DP , & 
                                      & 0.29784427_DP , 0.0_DP , & 
                                      & -0.3238444_DP , 0.0_DP , & 
                                      & 0.35008416_DP , 0.0_DP , & 
                                      & -0.37633746_DP , 0.0_DP , & 
                                      & 0.40237455_DP , 0.0_DP , & 
                                      & -0.4279667_DP , 0.0_DP , & 
                                      & 0.45289092_DP , 0.0_DP , & 
                                      & -0.47693428_DP , 0.0_DP , & 
                                      & 0.49989802_DP , 0.0_DP , & 
                                      & -0.52160114_DP , 0.0_DP , & 
                                      & 0.54188347_DP , 0.0_DP , & 
                                      & -0.56060817_DP , 0.0_DP , & 
                                      & 0.57766351_DP , 0.0_DP , & 
                                      & -0.59296415_DP , 0.0_DP , & 
                                      & 0.60645163_DP , 0.0_DP , & 
                                      & -0.61809446_DP , 0.0_DP , & 
                                      & 0.62788749_DP , 0.0_DP , & 
                                      & -0.63585098_DP , 0.0_DP , & 
                                      & 0.64202913_DP , 0.0_DP , & 
                                      & -0.64648847_DP , 0.0_DP , & 
                                      & 0.64931589_DP , 0.0_DP , & 
                                      & -0.6506167_DP , 0.0_DP , & 
                                      & 0.65051262_DP , 0.0_DP , & 
                                      & -0.64913983_DP , 0.0_DP , & 
                                      & 0.6466473_DP , 0.0_DP , & 
                                      & -0.64319536_DP , 0.0_DP , & 
                                      & 0.63895475_DP , 0.0_DP , & 
                                      & -0.63410617_DP , 0.0_DP , & 
                                      & 0.62884068_DP , 0.0_DP , & 
                                      & -0.62336097_DP , 0.0_DP , & 
                                      & 0.61788405_DP , 0.0_DP , & 
                                      & -0.61264568_DP , 0.0_DP , & 
                                      & 0.60790748_DP , 0.0_DP , & 
                                      & -0.60396775_DP , 0.0_DP , & 
                                      & 0.60117828_DP , 0.0_DP , & 
                                      & -0.59997049_DP , 0.0_DP , & 
                                      & 0.60089731_DP , 0.0_DP , & 
                                      & -0.60470291_DP , 0.0_DP , & 
                                      & 0.6124442_DP , 0.0_DP , & 
                                      & -0.62571654_DP , 0.0_DP , & 
                                      & 0.64710732_DP , 0.0_DP , & 
                                      & -0.6812092_DP , 0.0_DP , & 
                                      & 0.73723939_DP , 0.0_DP , & 
                                      & -0.8374675_DP , 0.0_DP , & 
                                      & 1.056768_DP , 0.0_DP , & 
                                      & -2.0_DP ] 
REAL(DP),PARAMETER::THRESHOLD_0_A_129=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_A_129=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_A_129=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_A_129=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_A_129=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_A_129=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_A_129=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_B_129=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_B_129=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_B_129=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_B_129=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_B_129=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_B_129=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_B_129=125.0_DP 

REAL(DP),PARAMETER::THRESHOLD_0_C_129=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_0_C_129=0.0_DP 

REAL(DP),PARAMETER::THRESHOLD_1_C_129=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_1_C_129=50.0_DP 

REAL(DP),PARAMETER::THRESHOLD_2_C_129=25.0_DP 

REAL(DP),PARAMETER::BASE_SITE_2_C_129=100.0_DP 

REAL(DP),PARAMETER::BASE_SITE_3_C_129=125.0_DP 

REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_A_129(0:19)=[ -1.5825351e-45_DP , 0.0_DP , & 
                                      & 2.7769743e-41_DP , 0.0_DP , & 
                                      & -4.9071831e-37_DP , 0.0_DP , & 
                                      & 8.7446004e-33_DP , 0.0_DP , & 
                                      & -1.5746839e-28_DP , 0.0_DP , & 
                                      & 2.8746714e-24_DP , 0.0_DP , & 
                                      & -5.3485656e-20_DP , 0.0_DP , & 
                                      & 1.0241281e-15_DP , 0.0_DP , & 
                                      & -2.05988e-11_DP , 0.0_DP , & 
                                      & 4.6048617e-7_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_A_129(0:20)=[ 2.7312907e-48_DP , -2.406496e-46_DP , & 
                                      & -3.036942e-44_DP , 7.9978921e-42_DP , & 
                                      & -2.0772718e-40_DP , -1.4146535e-37_DP , & 
                                      & 1.8857752e-35_DP , 9.5307682e-34_DP , & 
                                      & -4.8759577e-31_DP , 3.0864444e-29_DP , & 
                                      & 6.9568105e-27_DP , -1.3742611e-24_DP , & 
                                      & -3.4300478e-24_DP , 2.9763052e-20_DP , & 
                                      & -3.0719907e-18_DP , -3.2808502e-16_DP , & 
                                      & 1.0421989e-13_DP , -3.7382177e-12_DP , & 
                                      & -2.0939257e-9_DP , 3.3301453e-7_DP , & 
                                      & 2.0732652e-5_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_A_129(0:20)=[ 7.7995216e-50_DP , -1.5432107e-47_DP , & 
                                      & 9.7317311e-46_DP , 2.3534376e-43_DP , & 
                                      & -7.5934077e-41_DP , 8.9625588e-39_DP , & 
                                      & 3.1280842e-37_DP , -3.2066913e-34_DP , & 
                                      & 5.7385632e-32_DP , -2.6543728e-30_DP , & 
                                      & -1.1124893e-27_DP , 3.0949233e-25_DP , & 
                                      & -3.2015745e-23_DP , -2.4721721e-21_DP , & 
                                      & 1.4856167e-18_DP , -2.4040459e-16_DP , & 
                                      & 5.2597326e-15_DP , 6.5576119e-12_DP , & 
                                      & -1.6212855e-9_DP , 1.3457886e-7_DP , & 
                                      & 3.22033e-5_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_A_129(0:260)=[ 3.5899125e-35_DP , 0.0_DP , & 
                                      & -2.182583e-33_DP , 0.0_DP , & 
                                      & 6.6608164e-32_DP , 0.0_DP , & 
                                      & -1.3605029e-30_DP , 0.0_DP , & 
                                      & 2.0924069e-29_DP , 0.0_DP , & 
                                      & -2.5846581e-28_DP , 0.0_DP , & 
                                      & 2.671198e-27_DP , 0.0_DP , & 
                                      & -2.3757271e-26_DP , 0.0_DP , & 
                                      & 1.8562498e-25_DP , 0.0_DP , & 
                                      & -1.2944112e-24_DP , 0.0_DP , & 
                                      & 8.1565457e-24_DP , 0.0_DP , & 
                                      & -4.6914873e-23_DP , 0.0_DP , & 
                                      & 2.483685e-22_DP , 0.0_DP , & 
                                      & -1.2187034e-21_DP , 0.0_DP , & 
                                      & 5.5757068e-21_DP , 0.0_DP , & 
                                      & -2.3907338e-20_DP , 0.0_DP , & 
                                      & 9.6501481e-20_DP , 0.0_DP , & 
                                      & -3.6814223e-19_DP , 0.0_DP , & 
                                      & 1.3319541e-18_DP , 0.0_DP , & 
                                      & -4.5846391e-18_DP , 0.0_DP , & 
                                      & 1.505483e-17_DP , 0.0_DP , & 
                                      & -4.728206e-17_DP , 0.0_DP , & 
                                      & 1.4235105e-16_DP , 0.0_DP , & 
                                      & -4.1169447e-16_DP , 0.0_DP , & 
                                      & 1.1459597e-15_DP , 0.0_DP , & 
                                      & -3.0754348e-15_DP , 0.0_DP , & 
                                      & 7.9705864e-15_DP , 0.0_DP , & 
                                      & -1.9978916e-14_DP , 0.0_DP , & 
                                      & 4.8501599e-14_DP , 0.0_DP , & 
                                      & -1.1418408e-13_DP , 0.0_DP , & 
                                      & 2.6100316e-13_DP , 0.0_DP , & 
                                      & -5.7992018e-13_DP , 0.0_DP , & 
                                      & 1.2538162e-12_DP , 0.0_DP , & 
                                      & -2.6404378e-12_DP , 0.0_DP , & 
                                      & 5.4212869e-12_DP , 0.0_DP , & 
                                      & -1.0861709e-11_DP , 0.0_DP , & 
                                      & 2.1253333e-11_DP , 0.0_DP , & 
                                      & -4.0647477e-11_DP , 0.0_DP , & 
                                      & 7.6040416e-11_DP , 0.0_DP , & 
                                      & -1.3924193e-10_DP , 0.0_DP , & 
                                      & 2.4974996e-10_DP , 0.0_DP , & 
                                      & -4.3906806e-10_DP , 0.0_DP , & 
                                      & 7.5703762e-10_DP , 0.0_DP , & 
                                      & -1.2809094e-9_DP , 0.0_DP , & 
                                      & 2.1280394e-9_DP , 0.0_DP , & 
                                      & -3.4732465e-9_DP , 0.0_DP , & 
                                      & 5.5719988e-9_DP , 0.0_DP , & 
                                      & -8.7906596e-9_DP , 0.0_DP , & 
                                      & 1.3645016e-8_DP , 0.0_DP , & 
                                      & -2.0848165e-8_DP , 0.0_DP , & 
                                      & 3.1368549e-8_DP , 0.0_DP , & 
                                      & -4.6498439e-8_DP , 0.0_DP , & 
                                      & 6.7932502e-8_DP , 0.0_DP , & 
                                      & -9.7855184e-8_DP , 0.0_DP , & 
                                      & 1.390346e-7_DP , 0.0_DP , & 
                                      & -1.9491939e-7_DP , 0.0_DP , & 
                                      & 2.6973381e-7_DP , 0.0_DP , & 
                                      & -3.6856496e-7_DP , 0.0_DP , & 
                                      & 4.9743515e-7_DP , 0.0_DP , & 
                                      & -6.633515e-7_DP , 0.0_DP , & 
                                      & 8.7432451e-7_DP , 0.0_DP , & 
                                      & -1.1393474e-6_DP , 0.0_DP , & 
                                      & 1.4683292e-6_DP , 0.0_DP , & 
                                      & -1.8719747e-6_DP , 0.0_DP , & 
                                      & 2.3616094e-6_DP , 0.0_DP , & 
                                      & -2.9489448e-6_DP , 0.0_DP , & 
                                      & 3.6457902e-6_DP , 0.0_DP , & 
                                      & -4.4637124e-6_DP , 0.0_DP , & 
                                      & 5.4136543e-6_DP , 0.0_DP , & 
                                      & -6.5055245e-6_DP , 0.0_DP , & 
                                      & 7.7477711e-6_DP , 0.0_DP , & 
                                      & -9.1469595e-6_DP , 0.0_DP , & 
                                      & 1.070737e-5_DP , 0.0_DP , & 
                                      & -1.2430639e-5_DP , 0.0_DP , & 
                                      & 1.4315452e-5_DP , 0.0_DP , & 
                                      & -1.6357322e-5_DP , 0.0_DP , & 
                                      & 1.8548446e-5_DP , 0.0_DP , & 
                                      & -2.0877669e-5_DP , 0.0_DP , & 
                                      & 2.333055e-5_DP , 0.0_DP , & 
                                      & -2.5889532e-5_DP , 0.0_DP , & 
                                      & 2.853422e-5_DP , 0.0_DP , & 
                                      & -3.124175e-5_DP , 0.0_DP , & 
                                      & 3.3987239e-5_DP , 0.0_DP , & 
                                      & -3.6744307e-5_DP , 0.0_DP , & 
                                      & 3.9485641e-5_DP , 0.0_DP , & 
                                      & -4.2183591e-5_DP , 0.0_DP , & 
                                      & 4.4810773e-5_DP , 0.0_DP , & 
                                      & -4.7340658e-5_DP , 0.0_DP , & 
                                      & 4.9748126e-5_DP , 0.0_DP , & 
                                      & -5.2009976e-5_DP , 0.0_DP , & 
                                      & 5.4105369e-5_DP , 0.0_DP , & 
                                      & -5.6016193e-5_DP , 0.0_DP , & 
                                      & 5.7727354e-5_DP , 0.0_DP , & 
                                      & -5.9226968e-5_DP , 0.0_DP , & 
                                      & 6.0506478e-5_DP , 0.0_DP , & 
                                      & -6.1560678e-5_DP , 0.0_DP , & 
                                      & 6.238766e-5_DP , 0.0_DP , & 
                                      & -6.2988686e-5_DP , 0.0_DP , & 
                                      & 6.3368007e-5_DP , 0.0_DP , & 
                                      & -6.3532618e-5_DP , 0.0_DP , & 
                                      & 6.3491983e-5_DP , 0.0_DP , & 
                                      & -6.3257729e-5_DP , 0.0_DP , & 
                                      & 6.2843322e-5_DP , 0.0_DP , & 
                                      & -6.2263743e-5_DP , 0.0_DP , & 
                                      & 6.1535167e-5_DP , 0.0_DP , & 
                                      & -6.0674655e-5_DP , 0.0_DP , & 
                                      & 5.9699875e-5_DP , 0.0_DP , & 
                                      & -5.8628854e-5_DP , 0.0_DP , & 
                                      & 5.747976e-5_DP , 0.0_DP , & 
                                      & -5.6270743e-5_DP , 0.0_DP , & 
                                      & 5.5019813e-5_DP , 0.0_DP , & 
                                      & -5.3744783e-5_DP , 0.0_DP , & 
                                      & 5.246328e-5_DP , 0.0_DP , & 
                                      & -5.119283e-5_DP , 0.0_DP , & 
                                      & 4.9951047e-5_DP , 0.0_DP , & 
                                      & -4.8755941e-5_DP , 0.0_DP , & 
                                      & 4.7626406e-5_DP , 0.0_DP , & 
                                      & -4.6582948e-5_DP , 0.0_DP , & 
                                      & 4.5648791e-5_DP , 0.0_DP , & 
                                      & -4.4851575e-5_DP , 0.0_DP , & 
                                      & 4.4226042e-5_DP , 0.0_DP , & 
                                      & -4.3818472e-5_DP , 0.0_DP , & 
                                      & 4.369438e-5_DP , 0.0_DP , & 
                                      & -4.3952772e-5_DP , 0.0_DP , & 
                                      & 4.4754777e-5_DP , 0.0_DP , & 
                                      & -4.6387622e-5_DP , 0.0_DP , & 
                                      & 4.9430146e-5_DP , 0.0_DP , & 
                                      & -5.5286044e-5_DP , 0.0_DP , & 
                                      & 6.868992e-5_DP , 0.0_DP , & 
                                      & -1.28e-4_DP , 1.2355212e-4_DP , & 
                                      & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_B_129(0:19)=[ 1.8911295e-43_DP , 0.0_DP , & 
                                      & -3.346254e-39_DP , 0.0_DP , & 
                                      & 5.9622275e-35_DP , 0.0_DP , & 
                                      & -1.0712135e-30_DP , 0.0_DP , & 
                                      & 1.9447346e-26_DP , 0.0_DP , & 
                                      & -3.5789659e-22_DP , 0.0_DP , & 
                                      & 6.7124499e-18_DP , 0.0_DP , & 
                                      & -1.295522e-13_DP , 0.0_DP , & 
                                      & 2.626347e-9_DP , 0.0_DP , & 
                                      & -5.9172473e-5_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_B_129(0:20)=[ -3.2607252e-46_DP , 3.0123272e-44_DP , & 
                                      & 3.5300219e-42_DP , -9.7741223e-40_DP , & 
                                      & 2.8534092e-38_DP , 1.7104949e-35_DP , & 
                                      & -2.3536953e-33_DP , -1.101517e-31_DP , & 
                                      & 6.028403e-29_DP , -3.9580375e-27_DP , & 
                                      & -8.5415678e-25_DP , 1.7283471e-22_DP , & 
                                      & 1.1954723e-22_DP , -3.735949e-18_DP , & 
                                      & 3.9227936e-16_DP , 4.1041956e-14_DP , & 
                                      & -1.3276936e-11_DP , 4.8704475e-10_DP , & 
                                      & 2.6774213e-7_DP , -4.2897064e-5_DP , & 
                                      & -0.0026661868_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_B_129(0:20)=[ -9.3026195e-48_DP , 1.922132e-45_DP , & 
                                      & -1.3144127e-43_DP , -2.7483067e-41_DP , & 
                                      & 9.3880655e-39_DP , -1.1496982e-36_DP , & 
                                      & -3.1440708e-35_DP , 3.9500934e-32_DP , & 
                                      & -7.2668677e-30_DP , 3.6224642e-28_DP , & 
                                      & 1.3648877e-25_DP , -3.908804e-23_DP , & 
                                      & 4.1412396e-21_DP , 2.974513e-19_DP , & 
                                      & -1.8805297e-16_DP , 3.0856866e-14_DP , & 
                                      & -7.2808719e-13_DP , -8.3504357e-10_DP , & 
                                      & 2.0850819e-7_DP , -1.7455512e-5_DP , & 
                                      & -0.0041474967_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_B_129(0:260)=[ -9.2978734e-33_DP , 0.0_DP , & 
                                      & 5.6310641e-31_DP , 0.0_DP , & 
                                      & -1.7118298e-29_DP , 0.0_DP , & 
                                      & 3.4828873e-28_DP , 0.0_DP , & 
                                      & -5.3356375e-27_DP , 0.0_DP , & 
                                      & 6.5650316e-26_DP , 0.0_DP , & 
                                      & -6.758131e-25_DP , 0.0_DP , & 
                                      & 5.9868323e-24_DP , 0.0_DP , & 
                                      & -4.659187e-23_DP , 0.0_DP , & 
                                      & 3.2360279e-22_DP , 0.0_DP , & 
                                      & -2.0309799e-21_DP , 0.0_DP , & 
                                      & 1.1634888e-20_DP , 0.0_DP , & 
                                      & -6.1347019e-20_DP , 0.0_DP , & 
                                      & 2.9980103e-19_DP , 0.0_DP , & 
                                      & -1.3660482e-18_DP , 0.0_DP , & 
                                      & 5.8333904e-18_DP , 0.0_DP , & 
                                      & -2.344986e-17_DP , 0.0_DP , & 
                                      & 8.909042e-17_DP , 0.0_DP , & 
                                      & -3.2100095e-16_DP , 0.0_DP , & 
                                      & 1.1003134e-15_DP , 0.0_DP , & 
                                      & -3.5981043e-15_DP , 0.0_DP , & 
                                      & 1.125313e-14_DP , 0.0_DP , & 
                                      & -3.3737199e-14_DP , 0.0_DP , & 
                                      & 9.7159895e-14_DP , 0.0_DP , & 
                                      & -2.6930054e-13_DP , 0.0_DP , & 
                                      & 7.1965175e-13_DP , 0.0_DP , & 
                                      & -1.8571466e-12_DP , 0.0_DP , & 
                                      & 4.6351084e-12_DP , 0.0_DP , & 
                                      & -1.1203869e-11_DP , 0.0_DP , & 
                                      & 2.6262339e-11_DP , 0.0_DP , & 
                                      & -5.9769724e-11_DP , 0.0_DP , & 
                                      & 1.322218e-10_DP , 0.0_DP , & 
                                      & -2.8461627e-10_DP , 0.0_DP , & 
                                      & 5.9673894e-10_DP , 0.0_DP , & 
                                      & -1.2197895e-9_DP , 0.0_DP , & 
                                      & 2.4330227e-9_DP , 0.0_DP , & 
                                      & -4.7394933e-9_DP , 0.0_DP , & 
                                      & 9.02374e-9_DP , 0.0_DP , & 
                                      & -1.6804932e-8_DP , 0.0_DP , & 
                                      & 3.0633225e-8_DP , 0.0_DP , & 
                                      & -5.4695242e-8_DP , 0.0_DP , & 
                                      & 9.5716837e-8_DP , 0.0_DP , & 
                                      & -1.6427716e-7_DP , 0.0_DP , & 
                                      & 2.7667644e-7_DP , 0.0_DP , & 
                                      & -4.5752846e-7_DP , 0.0_DP , & 
                                      & 7.4327476e-7_DP , 0.0_DP , & 
                                      & -1.1868357e-6_DP , 0.0_DP , & 
                                      & 1.8636198e-6_DP , 0.0_DP , & 
                                      & -2.8790983e-6_DP , 0.0_DP , & 
                                      & 4.3781146e-6_DP , 0.0_DP , & 
                                      & -6.5560266e-6_DP , 0.0_DP , & 
                                      & 9.6716753e-6_DP , 0.0_DP , & 
                                      & -1.4062028e-5_DP , 0.0_DP , & 
                                      & 2.0158168e-5_DP , 0.0_DP , & 
                                      & -2.8502092e-5_DP , 0.0_DP , & 
                                      & 3.9763555e-5_DP , 0.0_DP , & 
                                      & -5.4755963e-5_DP , 0.0_DP , & 
                                      & 7.4450121e-5_DP , 0.0_DP , & 
                                      & -9.9984465e-5_DP , 0.0_DP , & 
                                      & 1.326703e-4_DP , 0.0_DP , & 
                                      & -1.7399058e-4_DP , 0.0_DP , & 
                                      & 2.2559079e-4_DP , 0.0_DP , & 
                                      & -2.8926084e-4_DP , 0.0_DP , & 
                                      & 3.6690705e-4_DP , 0.0_DP , & 
                                      & -4.6051383e-4_DP , 0.0_DP , & 
                                      & 5.7209529e-4_DP , 0.0_DP , & 
                                      & -7.0363751e-4_DP , 0.0_DP , & 
                                      & 8.5703277e-4_DP , 0.0_DP , & 
                                      & -0.001034008_DP , 0.0_DP , & 
                                      & 0.0012360496_DP , 0.0_DP , & 
                                      & -0.0014643287_DP , 0.0_DP , & 
                                      & 0.0017196284_DP , 0.0_DP , & 
                                      & -0.0020022783_DP , 0.0_DP , & 
                                      & 0.0023120989_DP , 0.0_DP , & 
                                      & -0.0026483587_DP , 0.0_DP , & 
                                      & 0.0030097473_DP , 0.0_DP , & 
                                      & -0.0033943656_DP , 0.0_DP , & 
                                      & 0.0037997357_DP , 0.0_DP , & 
                                      & -0.0042228295_DP , 0.0_DP , & 
                                      & 0.0046601157_DP , 0.0_DP , & 
                                      & -0.0051076254_DP , 0.0_DP , & 
                                      & 0.0055610315_DP , 0.0_DP , & 
                                      & -0.0060157414_DP , 0.0_DP , & 
                                      & 0.006466998_DP , 0.0_DP , & 
                                      & -0.0069099871_DP , 0.0_DP , & 
                                      & 0.0073399448_DP , 0.0_DP , & 
                                      & -0.0077522637_DP , 0.0_DP , & 
                                      & 0.0081425931_DP , 0.0_DP , & 
                                      & -0.0085069295_DP , 0.0_DP , & 
                                      & 0.008841696_DP , 0.0_DP , & 
                                      & -0.0091438073_DP , 0.0_DP , & 
                                      & 0.0094107205_DP , 0.0_DP , & 
                                      & -0.0096404681_DP , 0.0_DP , & 
                                      & 0.0098316766_DP , 0.0_DP , & 
                                      & -0.0099835689_DP , 0.0_DP , & 
                                      & 0.010095951_DP , 0.0_DP , & 
                                      & -0.010169189_DP , 0.0_DP , & 
                                      & 0.010204167_DP , 0.0_DP , & 
                                      & -0.010202249_DP , 0.0_DP , & 
                                      & 0.010165219_DP , 0.0_DP , & 
                                      & -0.010095225_DP , 0.0_DP , & 
                                      & 0.0099947212_DP , 0.0_DP , & 
                                      & -0.0098664016_DP , 0.0_DP , & 
                                      & 0.009713144_DP , 0.0_DP , & 
                                      & -0.0095379509_DP , 0.0_DP , & 
                                      & 0.0093438969_DP , 0.0_DP , & 
                                      & -0.0091340809_DP , 0.0_DP , & 
                                      & 0.0089115858_DP , 0.0_DP , & 
                                      & -0.0086794438_DP , 0.0_DP , & 
                                      & 0.0084406114_DP , 0.0_DP , & 
                                      & -0.0081979521_DP , 0.0_DP , & 
                                      & 0.0079542278_DP , 0.0_DP , & 
                                      & -0.0077121021_DP , 0.0_DP , & 
                                      & 0.0074741532_DP , 0.0_DP , & 
                                      & -0.0072429018_DP , 0.0_DP , & 
                                      & 0.0070208556_DP , 0.0_DP , & 
                                      & -0.0068105761_DP , 0.0_DP , & 
                                      & 0.0066147787_DP , 0.0_DP , & 
                                      & -0.0064364796_DP , 0.0_DP , & 
                                      & 0.0062792205_DP , 0.0_DP , & 
                                      & -0.0061474198_DP , 0.0_DP , & 
                                      & 0.0060469491_DP , 0.0_DP , & 
                                      & -0.00598613_DP , 0.0_DP , & 
                                      & 0.005977577_DP , 0.0_DP , & 
                                      & -0.0060418949_DP , 0.0_DP , & 
                                      & 0.0062159413_DP , 0.0_DP , & 
                                      & -0.0065742094_DP , 0.0_DP , & 
                                      & 0.0072977578_DP , 0.0_DP , & 
                                      & -0.0089983795_DP , 0.0_DP , & 
                                      & 0.01664_DP , -0.016_DP , & 
                                      & 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_0_C_129(0:19)=[ 2.7769743e-41_DP , 0.0_DP , & 
                                      & -4.9071831e-37_DP , 0.0_DP , & 
                                      & 8.7446004e-33_DP , 0.0_DP , & 
                                      & -1.5746839e-28_DP , 0.0_DP , & 
                                      & 2.8746714e-24_DP , 0.0_DP , & 
                                      & -5.3485656e-20_DP , 0.0_DP , & 
                                      & 1.0241281e-15_DP , 0.0_DP , & 
                                      & -2.05988e-11_DP , 0.0_DP , & 
                                      & 4.6048617e-7_DP , 0.0_DP , & 
                                      & -0.015444015_DP , 0.0_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_1_C_129(0:20)=[ -4.7606153e-44_DP , 4.3593261e-42_DP , & 
                                      & 5.1613848e-40_DP , -1.4224334e-37_DP , & 
                                      & 4.1918995e-36_DP , 2.4851887e-33_DP , & 
                                      & -3.4514371e-31_DP , -1.5512441e-29_DP , & 
                                      & 8.8242654e-27_DP , -6.0141896e-25_DP , & 
                                      & -1.2346413e-22_DP , 2.5984394e-20_DP , & 
                                      & -1.0426062e-19_DP , -5.6087646e-16_DP , & 
                                      & 6.3731409e-14_DP , 5.8635585e-12_DP , & 
                                      & -2.2071978e-9_DP , 1.1427642e-7_DP , & 
                                      & 4.8799291e-5_DP , -0.012538214_DP , & 
                                      & -0.72036914_DP ] 
REAL(DP),PARAMETER::& 
&MAX_MATCH_ORDER_COEFFS_2_C_129(0:20)=[ -1.3332961e-45_DP , 2.7565731e-43_DP , & 
                                      & -1.9133595e-41_DP , -3.8708191e-39_DP , & 
                                      & 1.3459794e-36_DP , -1.6848186e-34_DP , & 
                                      & -3.6201099e-33_DP , 5.6160623e-30_DP , & 
                                      & -1.0695075e-27_DP , 6.0450745e-26_DP , & 
                                      & 1.8757829e-23_DP , -5.7803977e-21_DP , & 
                                      & 6.7102489e-19_DP , 3.1997034e-17_DP , & 
                                      & -2.7965019e-14_DP , 5.2055125e-12_DP , & 
                                      & -2.5716581e-10_DP , -1.2410213e-7_DP , & 
                                      & 4.2906216e-5_DP , -0.0076575669_DP , & 
                                      & -1.2223685_DP ] 
REAL(DP),PARAMETER::& 
MAX_MATCH_ORDER_COEFFS_3_C_129(0:258)=[ 5.6092383e-31_DP , 0.0_DP , & 
                                      & -3.4102859e-29_DP , 0.0_DP , & 
                                      & 1.0407526e-27_DP , 0.0_DP , & 
                                      & -2.1257857e-26_DP , 0.0_DP , & 
                                      & 3.2693857e-25_DP , 0.0_DP , & 
                                      & -4.0385283e-24_DP , 0.0_DP , & 
                                      & 4.1737469e-23_DP , 0.0_DP , & 
                                      & -3.7120736e-22_DP , 0.0_DP , & 
                                      & 2.9003903e-21_DP , 0.0_DP , & 
                                      & -2.0225175e-20_DP , 0.0_DP , & 
                                      & 1.2744603e-19_DP , 0.0_DP , & 
                                      & -7.3304489e-19_DP , 0.0_DP , & 
                                      & 3.8807578e-18_DP , 0.0_DP , & 
                                      & -1.904224e-17_DP , 0.0_DP , & 
                                      & 8.7120418e-17_DP , 0.0_DP , & 
                                      & -3.7355215e-16_DP , 0.0_DP , & 
                                      & 1.5078356e-15_DP , 0.0_DP , & 
                                      & -5.7522223e-15_DP , 0.0_DP , & 
                                      & 2.0811783e-14_DP , 0.0_DP , & 
                                      & -7.1634986e-14_DP , 0.0_DP , & 
                                      & 2.3523172e-13_DP , 0.0_DP , & 
                                      & -7.3878218e-13_DP , 0.0_DP , & 
                                      & 2.2242352e-12_DP , 0.0_DP , & 
                                      & -6.4327261e-12_DP , 0.0_DP , & 
                                      & 1.7905621e-11_DP , 0.0_DP , & 
                                      & -4.8053669e-11_DP , 0.0_DP , & 
                                      & 1.2454041e-10_DP , 0.0_DP , & 
                                      & -3.1217056e-10_DP , 0.0_DP , & 
                                      & 7.5783748e-10_DP , 0.0_DP , & 
                                      & -1.7841263e-9_DP , 0.0_DP , & 
                                      & 4.0781744e-9_DP , 0.0_DP , & 
                                      & -9.0612528e-9_DP , 0.0_DP , & 
                                      & 1.9590878e-8_DP , 0.0_DP , & 
                                      & -4.125684e-8_DP , 0.0_DP , & 
                                      & 8.4707607e-8_DP , 0.0_DP , & 
                                      & -1.697142e-7_DP , 0.0_DP , & 
                                      & 3.3208333e-7_DP , 0.0_DP , & 
                                      & -6.3511683e-7_DP , 0.0_DP , & 
                                      & 1.1881315e-6_DP , 0.0_DP , & 
                                      & -2.1756552e-6_DP , 0.0_DP , & 
                                      & 3.9023432e-6_DP , 0.0_DP , & 
                                      & -6.8604384e-6_DP , 0.0_DP , & 
                                      & 1.1828713e-5_DP , 0.0_DP , & 
                                      & -2.001421e-5_DP , 0.0_DP , & 
                                      & 3.3250615e-5_DP , 0.0_DP , & 
                                      & -5.4269477e-5_DP , 0.0_DP , & 
                                      & 8.7062481e-5_DP , 0.0_DP , & 
                                      & -1.3735406e-4_DP , 0.0_DP , & 
                                      & 2.1320337e-4_DP , 0.0_DP , & 
                                      & -3.2575257e-4_DP , 0.0_DP , & 
                                      & 4.9013357e-4_DP , 0.0_DP , & 
                                      & -7.2653811e-4_DP , 0.0_DP , & 
                                      & 0.0010614453_DP , 0.0_DP , & 
                                      & -0.0015289872_DP , 0.0_DP , & 
                                      & 0.0021724156_DP , 0.0_DP , & 
                                      & -0.0030456155_DP , 0.0_DP , & 
                                      & 0.0042145908_DP , 0.0_DP , & 
                                      & -0.0057588274_DP , 0.0_DP , & 
                                      & 0.0077724242_DP , 0.0_DP , & 
                                      & -0.010364867_DP , 0.0_DP , & 
                                      & 0.01366132_DP , 0.0_DP , & 
                                      & -0.017802303_DP , 0.0_DP , & 
                                      & 0.022942643_DP , 0.0_DP , & 
                                      & -0.029249605_DP , 0.0_DP , & 
                                      & 0.036900146_DP , 0.0_DP , & 
                                      & -0.046077263_DP , 0.0_DP , & 
                                      & 0.056965472_DP , 0.0_DP , & 
                                      & -0.069745506_DP , 0.0_DP , & 
                                      & 0.084588349_DP , 0.0_DP , & 
                                      & -0.10164882_DP , 0.0_DP , & 
                                      & 0.12105892_DP , 0.0_DP , & 
                                      & -0.14292124_DP , 0.0_DP , & 
                                      & 0.16730266_DP , 0.0_DP , & 
                                      & -0.19422874_DP , 0.0_DP , & 
                                      & 0.22367894_DP , 0.0_DP , & 
                                      & -0.25558316_DP , 0.0_DP , & 
                                      & 0.28981947_DP , 0.0_DP , & 
                                      & -0.32621358_DP , 0.0_DP , & 
                                      & 0.36453984_DP , 0.0_DP , & 
                                      & -0.40452393_DP , 0.0_DP , & 
                                      & 0.44584719_DP , 0.0_DP , & 
                                      & -0.48815235_DP , 0.0_DP , & 
                                      & 0.53105062_DP , 0.0_DP , & 
                                      & -0.5741298_DP , 0.0_DP , & 
                                      & 0.61696313_DP , 0.0_DP , & 
                                      & -0.6591186_DP , 0.0_DP , & 
                                      & 0.70016833_DP , 0.0_DP , & 
                                      & -0.73969777_DP , 0.0_DP , & 
                                      & 0.77731446_DP , 0.0_DP , & 
                                      & -0.81265588_DP , 0.0_DP , & 
                                      & 0.84539639_DP , 0.0_DP , & 
                                      & -0.87525302_DP , 0.0_DP , & 
                                      & 0.9019899_DP , 0.0_DP , & 
                                      & -0.92542137_DP , 0.0_DP , & 
                                      & 0.94541372_DP , 0.0_DP , & 
                                      & -0.9618856_DP , 0.0_DP , & 
                                      & 0.97480718_DP , 0.0_DP , & 
                                      & -0.98419822_DP , 0.0_DP , & 
                                      & 0.99012511_DP , 0.0_DP , & 
                                      & -0.99269716_DP , 0.0_DP , & 
                                      & 0.99206224_DP , 0.0_DP , & 
                                      & -0.98840201_DP , 0.0_DP , & 
                                      & 0.98192691_DP , 0.0_DP , & 
                                      & -0.97287099_DP , 0.0_DP , & 
                                      & 0.96148699_DP , 0.0_DP , & 
                                      & -0.94804148_DP , 0.0_DP , & 
                                      & 0.93281055_DP , 0.0_DP , & 
                                      & -0.91607584_DP , 0.0_DP , & 
                                      & 0.89812125_DP , 0.0_DP , & 
                                      & -0.87923036_DP , 0.0_DP , & 
                                      & 0.85968457_DP , 0.0_DP , & 
                                      & -0.83976223_DP , 0.0_DP , & 
                                      & 0.81973874_DP , 0.0_DP , & 
                                      & -0.79988797_DP , 0.0_DP , & 
                                      & 0.78048511_DP , 0.0_DP , & 
                                      & -0.76181158_DP , 0.0_DP , & 
                                      & 0.7441626_DP , 0.0_DP , & 
                                      & -0.72785857_DP , 0.0_DP , & 
                                      & 0.71326237_DP , 0.0_DP , & 
                                      & -0.70080586_DP , 0.0_DP , & 
                                      & 0.69103191_DP , 0.0_DP , & 
                                      & -0.68466362_DP , 0.0_DP , & 
                                      & 0.68272468_DP , 0.0_DP , & 
                                      & -0.68676206_DP , 0.0_DP , & 
                                      & 0.6992934_DP , 0.0_DP , & 
                                      & -0.72480659_DP , 0.0_DP , & 
                                      & 0.77234603_DP , 0.0_DP , & 
                                      & -0.86384443_DP , 0.0_DP , & 
                                      & 1.07328_DP , 0.0_DP , & 
                                      & -2.0_DP ] 
ENDMODULE  
