ASSOCIATE(CORR=>A_CORR( RC_E_LP )%CORR) 
    A_CORR( RC_E_LP )%ASYMP_TYPE= ASYMP_TYPE_1 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = -5.E-1_DP*(a-1.E+0_DP)
    CORR(1,ASYMP_POW_1) = 5.E-1_DP*(a-1.E&
        &+0_DP)*(b+1.E+0_DP)*(1.E+0_DP*s*(s-2.E+0_DP)+1.E+0_DP)
    CORR(2,ASYMP_POW_1) = 5.E-1_DP*(a-1.E+0_DP)*b*(s-1.E+0_DP)
    A_CORR( RC_E_LP )%s=s 
    A_CORR( RC_E_LP )%A=CORR(0, ASYMP_POW_1) 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_E_LR )%CORR) 
    A_CORR( RC_E_LR )%ASYMP_TYPE= ASYMP_TYPE_1_2 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 1.E+0_DP-1.E+0_DP*a
    CORR(1,ASYMP_POW_0) = -1.E&
        &+0_DP*(a-1.E+0_DP)*(b-1.E+0_DP)*(1.E+0_DP*s*(s-2.E+0_DP)+1.E+0_DP)
    CORR(2,ASYMP_POW_0) = -1.E+0_DP*(a-1.E+0_DP)*b*(s-1.E+0_DP)
    CORR(0,ASYMP_POW_1) = 2.5E-1_DP*(a-1.E+0_DP)*(a+4.E+0_DP)
    CORR(1,ASYMP_POW_1) = 1.25E-1_DP&
        &*(a-1.E+0_DP)*(1.E+0_DP*s*(s-2.E+0_DP)+1.E+0_DP)*(1.E+0_DP*s&
        &*(1.E+0_DP*(b-1.E+0_DP)*s-2.E+0_DP*b+2.E+0_DP)*z**2+1.E+0_DP*b&
        &*((-2.E+0_DP*b)+2.E+0_DP*a-6.E+0_DP)-2.E+0_DP*a-8.E+0_DP)
    CORR(2,ASYMP_POW_1) = 2.5E-1_DP&
        &*(a-1.E+0_DP)*b*(s-1.E+0_DP)*(1.E+0_DP*s*(s-2.E+0_DP)*z**2-1.E+0_DP*b+a-3.E+0_DP)
    A_CORR( RC_E_LR )%s=s 
    A_CORR( RC_E_LR )%A=CORR(0, ASYMP_POW_0) 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_E_LT )%CORR) 
    A_CORR( RC_E_LT )%ASYMP_TYPE= ASYMP_TYPE_0 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = 0.0E+0_DP
    A_CORR( RC_E_LT )%s=s 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_E_RL )%CORR) 
    A_CORR( RC_E_RL )%ASYMP_TYPE= ASYMP_TYPE_1_2 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = (-1.E+0_DP*a)-1.E+0_DP
    CORR(1,ASYMP_POW_0) = 1.E+0_DP*(a+1.E&
        &+0_DP)*(b+1.E+0_DP)*(1.E+0_DP*s*(s-2.E+0_DP)+1.E+0_DP)
    CORR(2,ASYMP_POW_0) = 1.E+0_DP*(a+1.E+0_DP)*b*(s-1.E+0_DP)
    CORR(0,ASYMP_POW_1) = 2.5E-1_DP*(a+1.E+0_DP)*(a+2.E+0_DP)
    CORR(1,ASYMP_POW_1) = -1.25E-1_DP*(a&
        &+1.E+0_DP)*(1.E+0_DP*s*(s-2.E+0_DP)+1.E+0_DP)*(1.E+0_DP*s&
        &*(1.E+0_DP*(b+1.E+0_DP)*s-2.E+0_DP*b-2.E+0_DP)*z**2+1.E+0_DP*b&
        &*((-2.E+0_DP*b)+2.E+0_DP*a-6.E+0_DP)+2.E+0_DP*a+4.E+0_DP)
    CORR(2,ASYMP_POW_1) = -2.5E-1_DP*(a&
        &+1.E+0_DP)*b*(s-1.E+0_DP)*(1.E+0_DP*s*(s-2.E+0_DP)*z**2-1.E+0_DP*b+a-3.E+0_DP)
    A_CORR( RC_E_RL )%s=s 
    A_CORR( RC_E_RL )%A=CORR(0, ASYMP_POW_0) 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_E_RR )%CORR) 
    A_CORR( RC_E_RR )%ASYMP_TYPE= ASYMP_TYPE_1_2_3 
    CORR(0,ASYMP_POW_p1) = -5.E-1_DP*(a+1.E+0_DP)
    CORR(1,ASYMP_POW_p1) = -5.E-1_DP&
        &*(a+1.E+0_DP)*(b-1.E+0_DP)*(1.E+0_DP*s*(s-2.E+0_DP)+1.E+0_DP)
    CORR(2,ASYMP_POW_p1) = -5.E-1_DP*(a+1.E+0_DP)*b*(s-1.E+0_DP)
    CORR(0,ASYMP_POW_0) = 5.E-1_DP*(a+1.E+0_DP)*(a+3.E+0_DP)
    CORR(1,ASYMP_POW_0) = 2.5E-1_DP*(a&
        &+1.E+0_DP)*(1.E+0_DP*s*(s-2.E+0_DP)+1.E+0_DP)*(1.E+0_DP*s&
        &*(1.E+0_DP*(b-1.E+0_DP)*s-2.E+0_DP*b+2.E+0_DP)*z**2+1.E+0_DP*b&
        &*((-2.E+0_DP*b)+2.E+0_DP*a-8.E+0_DP)-2.E+0_DP*a-6.E+0_DP)
    CORR(2,ASYMP_POW_0) = 5.E-1_DP*(a&
        &+1.E+0_DP)*b*(s-1.E+0_DP)*(1.E+0_DP*s*(s-2.E+0_DP)*z**2-1.E+0_DP*b+a-4.E+0_DP)
    CORR(0,ASYMP_POW_1) = -1.25E-1_DP*(a&
        &+1.E+0_DP)*(1.E+0_DP*z*(4.E+0_DP*z+a)+1.E+0_DP*a*(a+3.E+0_DP)+8.E+0_DP)
    CORR(1,ASYMP_POW_1) = -1.5625E-2_DP*(a&
        &+1.E+0_DP)*(1.E+0_DP*s*(s-2.E+0_DP)+1.E+0_DP)*(1.E+0_DP*z*(1.E+0_DP&
        &*z*(1.E+0_DP*s**2*(1.E+0_DP*s*(1.E+0_DP*(b-1.E+0_DP)&
        &*s-4.E+0_DP*b+4.E+0_DP)+4.E+0_DP*b-4.E+0_DP)*z**2+1.E+0_DP*s&
        &*(1.E+0_DP*(1.E+0_DP*b*((-4.E+0_DP*b)+4.E+0_DP*a+8.E&
        &+0_DP)-4.E+0_DP*a-3.6E+1_DP)*s+1.E+0_DP*b*(8.E+0_DP*b-8.E+0_DP*a-1.6E&
        &+1_DP)+8.E+0_DP*a+7.2E+1_DP)+3.2E+1_DP*b-3.2E+1_DP)+1.E+0_DP&
        &*b*(8.E+0_DP*b+8.E+0_DP*a+8.E+0_DP)-8.E+0_DP*a)+1.E+0_DP*b&
        &*(1.E+0_DP*b*(8.E+0_DP*b-8.E+0_DP*a+3.2E+1_DP)+1.E+0_DP&
        &*a*(8.E+0_DP*a-3.2E+1_DP)+8.800000000000001E+1_DP)+1.E&
        &+0_DP*a*((-8.E+0_DP*a)-2.4E+1_DP)-6.4E+1_DP)
    CORR(2,ASYMP_POW_1) = -6.25E-2_DP*(a&
        &+1.E+0_DP)*b*(s-1.E+0_DP)*(1.E+0_DP*z*(1.E+0_DP*z*(1.E+0_DP*s*&
        &*2*(1.E+0_DP*s*(s-4.E+0_DP)+4.E+0_DP)*z**2+1.E+0_DP*s*(1.E&
        &+0_DP*((-2.E+0_DP*b)+2.E+0_DP*a-8.E+0_DP)*s+4.E+0_DP*b-4.E&
        &+0_DP*a+1.6E+1_DP)+8.E+0_DP)+2.E+0_DP*b+2.E+0_DP*a+2.E+0_DP)+1.E&
        &+0_DP*b*(2.E+0_DP*b-2.E+0_DP*a+8.E+0_DP)+1.E+0_DP&
        &*a*(2.E+0_DP*a-8.E+0_DP)+2.2000000000000003E+1_DP)
    A_CORR( RC_E_RR )%s=s 
    A_CORR( RC_E_RR )%A=CORR(0, ASYMP_POW_p1) 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_H_LP )%CORR) 
    A_CORR( RC_H_LP )%ASYMP_TYPE= ASYMP_TYPE_0 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = 0.0E+0_DP
    A_CORR( RC_H_LP )%s=s 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_H_LR )%CORR) 
    A_CORR( RC_H_LR )%ASYMP_TYPE= ASYMP_TYPE_1 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = -5.E-1_DP*(a+1.E+0_DP)*r
    CORR(1,ASYMP_POW_1) = -5.E-1_DP*(a&
        &+1.E+0_DP)*(b-1.E+0_DP)*r*(1.E+0_DP*s*(s-2.E+0_DP)+1.E+0_DP)
    CORR(2,ASYMP_POW_1) = -5.E-1_DP*(a+1.E+0_DP)*b*r*(s-1.E+0_DP)
    A_CORR( RC_H_LR )%s=s 
    A_CORR( RC_H_LR )%A=CORR(0, ASYMP_POW_1) 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_H_LT )%CORR) 
    A_CORR( RC_H_LT )%ASYMP_TYPE= ASYMP_TYPE_0 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = 0.0E+0_DP
    A_CORR( RC_H_LT )%s=s 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_H_RL )%CORR) 
    A_CORR( RC_H_RL )%ASYMP_TYPE= ASYMP_TYPE_1 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = -5.E-1_DP*r
    CORR(1,ASYMP_POW_1) = -5.E-1_DP*r*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(s-3.E+0_DP)+3.E+0_DP)-1.E+0_DP)
    A_CORR( RC_H_RL )%s=s 
    A_CORR( RC_H_RL )%A=CORR(0, ASYMP_POW_1) 
ENDASSOCIATE 
