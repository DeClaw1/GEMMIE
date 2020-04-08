
ASSOCIATE(CORR=>A_CORR( IE_LP )%CORR_SMALL) 
    
    CORR(0,ASYMP_TYPE_1) = 3.333333333333333E-1_DP*r3*s&
        &*(1.E+0_DP*s*(s-3.E+0_DP)+3.E+0_DP)

    CORR(0,ASYMP_TYPE_2) = 5.E-1_DP*r3*(1.E+0_DP*s*(1.E&
        &+0_DP*s*(s-3.E+0_DP)+3.E+0_DP)-2.E+0_DP)
    CORR(1,ASYMP_TYPE_2) = 1.E+0_DP*r3*(1.E+0_DP*s&
        &*(s-2.E+0_DP)+1.E+0_DP)

    CORR(0,ASYMP_TYPE_3) = 8.333333333333333E-2_DP*r3*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(1.6999999999999998E+1_DP*s-5.1E&
        &+1_DP)+5.1E+1_DP)-1.8E+1_DP)
    CORR(1,ASYMP_TYPE_3) = 2.5E-1_DP*r3*(1.E+0_DP*s*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(4.E+0_DP*z**2-1.E+0_DP*s*z**2)-5.E+0_DP*z*&
        &*2+6.E+0_DP)+2.E+0_DP*z**2-1.2E+1_DP)+6.E+0_DP)
    A_CORR( IE_LP )%ASYMP_TYPE=MIN( A_CORR( IE_LP )%ASYMP_TYPE,  ASYMP_TYPE_1 ) 
    A_CORR( IE_LP )%s=s 
ENDASSOCIATE 

ASSOCIATE(CORR=>A_CORR( IE_LR )%CORR_SMALL) 



    CORR(0,ASYMP_TYPE_1) = 1.6666666666666666E-1_DP*r3*s&
        &*(1.E+0_DP*s*(3.E+0_DP-1.E+0_DP*s)-3.E+0_DP)

    CORR(0,ASYMP_TYPE_2) = 2.5E-1_DP*r3*(1.E+0_DP*s*(1.E&
        &+0_DP*s*(3.E+0_DP-1.E+0_DP*s)-3.E+0_DP)+2.E+0_DP)
    CORR(1,ASYMP_TYPE_2) = 5.E-1_DP*r3*(1.E+0_DP*s&
        &*(2.E+0_DP-1.E+0_DP*s)-1.E+0_DP)

    CORR(0,ASYMP_TYPE_3) = 8.333333333333333E-3_DP*r3*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.8E+2_DP*z&
        &**2-3.6E+1_DP*s*z**2)-3.6E+2_DP*z**2-8.5E+1_DP)+3.6E+2_DP*z*&
        &*2+2.55E+2_DP)-1.8E+2_DP*z**2-2.55E+2_DP)+9.E+1_DP)
    CORR(1,ASYMP_TYPE_3) = 1.25E-1_DP*r3*(1.E+0_DP*s*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(3.E+0_DP*s*z**2-1.2E+1_DP*z**2)+1.5E+1_DP&
        &*z**2-6.E+0_DP)-6.E+0_DP*z**2+1.2E+1_DP)-6.E+0_DP)
    A_CORR( IE_LR )%ASYMP_TYPE=MIN( A_CORR( IE_LR )%ASYMP_TYPE,  ASYMP_TYPE_1 ) 
    A_CORR( IE_LR )%s=s 
ENDASSOCIATE 

ASSOCIATE(CORR=>A_CORR( IE_LT )%CORR_SMALL) 

    CORR(0,ASYMP_TYPE_3) = 2.E-1_DP*r5*s*(1.E+0_DP*s*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(5.E+0_DP-1.E+0_DP*s)-1.E+1_DP)+1.E+1_DP)-5.E&
        &+0_DP)
    A_CORR( IE_LT )%ASYMP_TYPE=MIN( A_CORR( IE_LT )%ASYMP_TYPE,  ASYMP_TYPE_3 ) 
    A_CORR( IE_LT )%s=s 
ENDASSOCIATE 

ASSOCIATE(CORR=>A_CORR( IE_RR )%CORR_SMALL) 


    CORR(0,ASYMP_TYPE_0) = 5.E-1_DP*r3*(1.E+0_DP*s*(1.E&
        &+0_DP*s*(3.E+0_DP-1.E+0_DP*s)-3.E+0_DP)+2.E+0_DP)
    CORR(1,ASYMP_TYPE_0) = 1.E+0_DP*r3*(1.E+0_DP*s&
        &*(2.E+0_DP-1.E+0_DP*s)-1.E+0_DP)

    CORR(0,ASYMP_TYPE_1) = 1.6666666666666666E-2_DP*r3*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(6.E+1_DP*z&
        &**2-1.2E+1_DP*s*z**2)-1.2E+2_DP*z**2-2.5E+1_DP)+1.2E+2_DP*z*&
        &*2+7.5E+1_DP)-6.E+1_DP*z**2-7.5E+1_DP)-3.E+1_DP)
    CORR(1,ASYMP_TYPE_1) = 2.5E-1_DP*r3*(1.E+0_DP*s*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*z**2-4.E+0_DP*z**2)+5.E+0_DP*z*&
        &*2+2.E+0_DP)-2.E+0_DP*z**2-4.E+0_DP)+2.E+0_DP)

    CORR(0,ASYMP_TYPE_2) = 1.25E-1_DP*r3*(1.E+0_DP*s*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(3.E+1_DP*z**2-6.E+0_DP*s*z&
        &**2)-6.E+1_DP*z**2-7.E+0_DP)+6.E+1_DP*z*&
        &*2+2.1000000000000002E+1_DP)-3.E+1_DP*z**2-2.1000000000000002E+1_DP)+1.2E+1_DP*z&
        &**2+1.3999999999999999E+1_DP)
    CORR(1,ASYMP_TYPE_2) = 3.125E-2_DP*r3*(1.E+0_DP*s*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(6.E+0_DP*z*&
        &*4-1.E+0_DP*s*z**4)+1.E+0_DP*z**2*((-1.3E+1_DP*z**2)-2.4E&
        &+1_DP))+1.E+0_DP*z**2*(1.2E+1_DP*z**2+9.6E+1_DP))+1.E+0_DP*z**2&
        &*((-4.E+0_DP*z**2)-1.68E+2_DP)-5.599999999999999E+1_DP)+1.44E+2_DP*z&
        &**2+1.1199999999999999E+2_DP)-4.8E+1_DP*z**2-5.599999999999999E+1_DP)

    CORR(0,ASYMP_TYPE_3) = 5.952380952380953E-4_DP*r3*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E&
        &+0_DP*s*(1.6799999999999998E+3_DP*z**4-2.4E+2_DP*s*z**4)+1.E+0_DP*z&
        &**2*((-5.04E+3_DP*z**2)-6.594E+3_DP))+1.E+0_DP*z**2*(8.4E&
        &+3_DP*z**2+3.297E+4_DP))+1.E+0_DP*z**2*((-8.4E+3_DP*z&
        &**2)-6.594E+4_DP)-4.445E+3_DP)+1.E+0_DP*z**2*(5.04E+3_DP*z**2&
        &+6.594E+4_DP)+1.3335E+4_DP)+1.E+0_DP*z**2*((-1.6799999999999998E+3_DP&
        &*z**2)-3.297E+4_DP)-1.3335E+4_DP)+3.78E+3_DP*z**2+4.41E+3_DP)
    CORR(1,ASYMP_TYPE_3) = 2.6041666666666663E-3_DP*r3*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*z**6-8.E+0_DP*z**6)+1.E+0_DP*z&
        &**4*(2.5E+1_DP*z**2+6.599999999999999E+1_DP))+1.E+0_DP*z*&
        &*4*((-3.8E+1_DP*z**2)-3.96E+2_DP))+1.E+0_DP*z**2*(1.E+0_DP*z&
        &**2*(2.7999999999999997E+1_DP*z**2+1.026E+3_DP)+6.96E+2_DP))+1.E+0_DP&
        &*z**2*(1.E+0_DP*z**2*((-8.E+0_DP*z**2)-1.464E&
        &+3_DP)-2.784E+3_DP))+1.E+0_DP*z**2*(1.1040000000000001E+3_DP*z*&
        &*2+2.616E+3_DP)-1.008E+3_DP)+1.E+0_DP*z**2*(3.36E+2_DP-3.36E+2_DP*z*&
        &*2)+2.016E+3_DP)-8.640000000000001E+2_DP*z**2-1.008E+3_DP)
    A_CORR( IE_RR )%ASYMP_TYPE=MIN( A_CORR( IE_RR )%ASYMP_TYPE,  ASYMP_TYPE_0 ) 
    A_CORR( IE_RR )%s=s 
ENDASSOCIATE 
