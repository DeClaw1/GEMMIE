ASSOCIATE(CORR=>A_CORR( RC_E_LP )) 
    A_CORR( RC_E_LP )%ASYMP_TYPE= ASYMP_TYPE_1 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = 5.E-1_DP*(1.E+0_DP-1.E+0_DP*a)
    CORR(1,ASYMP_POW_1) = 5.E-1_DP*(1.E&
        &+0_DP*s*(1.E+0_DP*(1.E+0_DP*(a-1.E+0_DP)*b+a-1.E+0_DP)*s&
        &+1.E+0_DP*(2.E+0_DP-2.E+0_DP*a)*b-2.E+0_DP*a+2.E+0_DP)+1.E+0_DP*(a-1.E+0_DP)*b+a-1.E+0_DP)
    CORR(2,ASYMP_POW_1) = 5.E-1_DP*(1.E+0_DP&
        &*(a-1.E+0_DP)*b*s+1.E+0_DP*(1.E+0_DP-1.E+0_DP*a)*b)
    A_CORR( RC_E_LP )%s=s 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_E_LR ) )
    A_CORR( RC_E_LR )%ASYMP_TYPE= ASYMP_TYPE_1_2 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 1.E+0_DP-1.E+0_DP*a
    CORR(1,ASYMP_POW_0) = 1.E+0_DP*s&
        &*(1.E+0_DP*(1.E+0_DP*(1.E+0_DP-1.E+0_DP*a)*b+a-1.E+0_DP)*s&
        &+1.E+0_DP*(2.E+0_DP*a-2.E+0_DP)*b-2.E+0_DP*a+2.E+0_DP)+1.E+0_DP&
        &*(1.E+0_DP-1.E+0_DP*a)*b+a-1.E+0_DP
    CORR(2,ASYMP_POW_0) = 1.E+0_DP*(1.E+0_DP-1.E&
        &+0_DP*a)*b*s+1.E+0_DP*(a-1.E+0_DP)*b
    CORR(0,ASYMP_POW_1) = 2.5E-1_DP*(1.E+0_DP*a*(a+3.E+0_DP)-4.E+0&
        &_DP)
    CORR(1,ASYMP_POW_1) = 1.25E-1_DP*(1.E+0_DP&
        &*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*(1.E+0_DP*(a-1.E&
        &+0_DP)*b-1.E+0_DP*a+1.E+0_DP)*s*z**2+1.E+0_DP*(1.E+0_DP*(4.E&
        &+0_DP-4.E+0_DP*a)*b+4.E+0_DP*a-4.E+0_DP)*z**2)+1.E+0_DP&
        &*(1.E+0_DP*(5.E+0_DP*a-5.E+0_DP)*b-5.E+0_DP*a+5.E+0_DP)*z**2+1.E&
        &+0_DP*b*(1.E+0_DP*(2.E+0_DP-2.E+0_DP*a)*b+1.E+0_DP*a*(2.E&
        &+0_DP*a-8.E+0_DP)+6.E+0_DP)+1.E+0_DP*a*((-2.E+0_DP*a)-6.E+0_DP)&
        &+8.E+0_DP)+1.E+0_DP*(1.E+0_DP*(2.E+0_DP-2.E+0_DP*a)*b+2.E+0_DP*a-2.E&
        &+0_DP)*z**2+1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a-4.E+0_DP)&
        &*b+1.E+0_DP*a*(1.6E+1_DP-4.E+0_DP*a)-1.2E+1_DP)+1.E+0_DP&
        &*a*(4.E+0_DP*a+1.2E+1_DP)-1.6E+1_DP)+1.E+0_DP*b*(1.E+0_DP*(2.E&
        &+0_DP-2.E+0_DP*a)*b+1.E+0_DP*a*(2.E+0_DP*a-8.E+0_DP)+6.E&
        &+0_DP)+1.E+0_DP*a*((-2.E+0_DP*a)-6.E+0_DP)+8.E+0_DP)
    CORR(2,ASYMP_POW_1) = 2.5E-1_DP*(1.E+0_DP&
        &*s*(1.E+0_DP*s*(1.E+0_DP*(a-1.E+0_DP)*b*s*z**2+1.E+0_DP&
        &*(3.E+0_DP-3.E+0_DP*a)*b*z**2)+1.E+0_DP*(2.E+0_DP*a-2.E+0_DP)*b*z*&
        &*2+1.E+0_DP*b*(1.E+0_DP*(1.E+0_DP-1.E+0_DP*a)*b+1.E&
        &+0_DP*a*(a-4.E+0_DP)+3.E+0_DP))+1.E+0_DP*b*(1.E+0_DP*(a-1.E+0_DP)&
        &*b+1.E+0_DP*a*(4.E+0_DP-1.E+0_DP*a)-3.E+0_DP))
    A_CORR( RC_E_LR )%s=s 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_E_LT ) 
    A_CORR( RC_E_LT )%ASYMP_TYPE= ASYMP_TYPE_0 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = 0.0E+0_DP
    A_CORR( RC_E_LT )%s=s 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_E_RL ) 
    A_CORR( RC_E_RL )%ASYMP_TYPE= ASYMP_TYPE_1_2 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = (-1.E+0_DP*a)-1.E+0_DP
    CORR(1,ASYMP_POW_0) = 1.E+0_DP*s*(1.E&
        &+0_DP*(1.E+0_DP*(a+1.E+0_DP)*b+a+1.E+0_DP)*s+1.E+0_DP&
        &*((-2.E+0_DP*a)-2.E+0_DP)*b-2.E+0_DP*a-2.E+0_DP)+1.E+0_DP*(a+1.E+0_DP)*b+a+1.E+0_DP
    CORR(2,ASYMP_POW_0) = 1.E+0_DP*(a+1.E&
        &+0_DP)*b*s+1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b
    CORR(0,ASYMP_POW_1) = 2.5E-1_DP*(1.E+0_DP*a*(a+3.E+0_DP)+2.E+0&
        &_DP)
    CORR(1,ASYMP_POW_1) = 1.25E-1_DP*(1.E+0_DP&
        &*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*(1.E+0_DP&
        &*((-1.E+0_DP*a)-1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*s*z**2+1.E+0_DP*(1.E&
        &+0_DP*(4.E+0_DP*a+4.E+0_DP)*b+4.E+0_DP*a+4.E+0_DP)*z**2)&
        &+1.E+0_DP*(1.E+0_DP*((-5.E+0_DP*a)-5.E+0_DP)*b-5.E+0_DP*a-5.E+0_DP)*z*&
        &*2+1.E+0_DP*b*(1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)*b+1.E&
        &+0_DP*a*(4.E+0_DP-2.E+0_DP*a)+6.E+0_DP)+1.E+0_DP*a&
        &*((-2.E+0_DP*a)-6.E+0_DP)-4.E+0_DP)+1.E+0_DP*(1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)&
        &*b+2.E+0_DP*a+2.E+0_DP)*z**2+1.E+0_DP*b*(1.E+0_DP*((-4.E&
        &+0_DP*a)-4.E+0_DP)*b+1.E+0_DP*a*(4.E+0_DP*a-8.E+0_DP)-1.2E&
        &+1_DP)+1.E+0_DP*a*(4.E+0_DP*a+1.2E+1_DP)+8.E+0_DP)+1.E+0_DP*b&
        &*(1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)*b+1.E+0_DP*a*(4.E+0_DP-2.E&
        &+0_DP*a)+6.E+0_DP)+1.E+0_DP*a*((-2.E+0_DP*a)-6.E+0_DP)-4.E+0_DP)
    CORR(2,ASYMP_POW_1) = 2.5E-1_DP*(1.E+0_DP&
        &*s*(1.E+0_DP*s*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b*s*z**2&
        &+1.E+0_DP*(3.E+0_DP*a+3.E+0_DP)*b*z**2)+1.E+0_DP*((-2.E+0_DP*a)-2.E&
        &+0_DP)*b*z**2+1.E+0_DP*b*(1.E+0_DP*(a+1.E+0_DP)*b&
        &+1.E+0_DP*a*(2.E+0_DP-1.E+0_DP*a)+3.E+0_DP))+1.E+0_DP*b&
        &*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b+1.E+0_DP*a*(a-2.E+0_DP)-3.E+0_DP))
    A_CORR( RC_E_RL )%s=s 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_E_RR ) 
    A_CORR( RC_E_RR )%ASYMP_TYPE= ASYMP_TYPE_1_2_3 
    CORR(0,ASYMP_POW_p1) = 5.E-1_DP*((-1.E+0_DP*a)-1.E+0_DP)*r**2
    CORR(1,ASYMP_POW_p1) = 5.E-1_DP*(1.E&
        &+0_DP*s*(1.E+0_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b+a+1.E+0_DP)*r&
        &**2*s+1.E+0_DP*(1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)*b-2.E+0_DP&
        &*a-2.E+0_DP)*r**2)+1.E+0_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b+a+1.E+0_DP)*r**2&
        &)
    CORR(2,ASYMP_POW_p1) = 5.E-1_DP&
        &*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b*r**2*s+1.E+0_DP*(a+1.E+0_DP)*b*r**2)
    CORR(0,ASYMP_POW_0) = 5.E-1_DP*(1.E+0_DP&
        &*a*(a+4.E+0_DP)+3.E+0_DP)*r**2
    CORR(1,ASYMP_POW_0) = 2.5E-1_DP*(1.E+0_DP&
        &*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*(1.E+0_DP*(a&
        &+1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*r**2*s*z**2+1.E+0_DP*(1.E+0_DP&
        &*((-4.E+0_DP*a)-4.E+0_DP)*b+4.E+0_DP*a+4.E+0_DP)*r**2*z**2)&
        &+1.E+0_DP*(1.E+0_DP*(5.E+0_DP*a+5.E+0_DP)*b-5.E+0_DP*a-5.E+0_DP)*r**2*z&
        &**2+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)&
        &*b+1.E+0_DP*a*(2.E+0_DP*a-6.E+0_DP)-8.E+0_DP)+1.E&
        &+0_DP*a*((-2.E+0_DP*a)-8.E+0_DP)-6.E+0_DP)*r**2)+1.E+0_DP&
        &*(1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)*b+2.E+0_DP*a+2.E+0_DP)*r**2*z**2&
        &+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a+4.E+0_DP)*b&
        &+1.E+0_DP*a*(1.2E+1_DP-4.E+0_DP*a)+1.6E+1_DP)+1.E+0_DP*a*(4.E&
        &+0_DP*a+1.6E+1_DP)+1.2E+1_DP)*r**2)+1.E+0_DP*(1.E+0_DP*b&
        &*(1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)*b+1.E+0_DP*a*(2.E+0_DP*a-6.E&
        &+0_DP)-8.E+0_DP)+1.E+0_DP*a*((-2.E+0_DP*a)-8.E+0_DP)-6.E+0_DP)*r**2)
    CORR(2,ASYMP_POW_0) = 5.E-1_DP*(1.E+0_DP&
        &*s*(1.E+0_DP*s*(1.E+0_DP*(a+1.E+0_DP)*b*r**2*s*z**2&
        &+1.E+0_DP*((-3.E+0_DP*a)-3.E+0_DP)*b*r**2*z**2)+1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)*b*r&
        &**2*z**2+1.E+0_DP*b*(1.E+0_DP*((-1.E+0_DP*a)-1.E&
        &+0_DP)*b+1.E+0_DP*a*(a-3.E+0_DP)-4.E+0_DP)*r**2)+1.E+0_DP*b&
        &*(1.E+0_DP*(a+1.E+0_DP)*b+1.E+0_DP*a*(3.E+0_DP-1.E+0_DP*a)+4.E+0_DP)*r**2)
    CORR(0,ASYMP_POW_1) = 3.125E-2_DP*(1.E+0_DP*r&
        &**2*(1.E+0_DP*a*(1.E+0_DP*a*((-4.E+0_DP&
        &*z12)-4.E+0_DP*a-1.6E+1_DP)-4.E+0_DP*z12-4.4000000000000006E+1_DP)-3.2E+1_DP)+1.E&
        &+0_DP*z**2*(1.E+0_DP*(a+1.E+0_DP)*r**2*z**2&
        &+1.E+0_DP*((-1.6E+1_DP*a)-1.6E+1_DP)*r**2))
    CORR(1,ASYMP_POW_1) = 3.125E-2_DP*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*r**2*(1.E+0_DP*b*(1.E+0_DP*b&
        &*(1.E+0_DP*a*((-4.E+0_DP*z12)+4.E+0_DP*a-1.2E+1_DP)-4.E+0_DP&
        &*z12+1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)*b-1.6E+1_DP)+1.E+0_DP&
        &*a*(1.E+0_DP*a*((-4.E+0_DP*z12)-4.E+0_DP&
        &*a+1.2E+1_DP)-8.E+0_DP*z12-2.7999999999999997E+1_DP)-4.E+0_DP*z12-4.4000000000000006E&
        &+1_DP)+1.E+0_DP*a*(1.E+0_DP*a*(4.E+0_DP*z12+4.E+0_DP*a&
        &+1.6E+1_DP)+4.E+0_DP*z12+4.4000000000000006E+1_DP)+3.2E+1_DP)+1.E+0_DP*s&
        &*(1.E+0_DP*z**2*(1.E+0_DP*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)&
        &*b+4.E+0_DP*a+4.E+0_DP)*r**2*z**2+1.E+0_DP*(1.E+0_DP&
        &*b*(1.E+0_DP*((-8.E+0_DP*a)-8.E+0_DP)*b+1.E+0_DP*a*(8.E+0_DP&
        &*a+2.4E+1_DP)+1.6E+1_DP)+1.E+0_DP*a*((-8.E+0_DP*a)-8.E+1_DP)-7.2E+1_DP)&
        &*r**2)+1.E+0_DP*s*z**2*(1.E+0_DP*(1.E+0_DP*(a&
        &+1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*r**2*z**2+1.E+0_DP*(1.E+0_DP*b*(1.E&
        &+0_DP*(2.E+0_DP*a+2.E+0_DP)*b+1.E+0_DP*a*((-2.E&
        &+0_DP*a)-6.E+0_DP)-4.E+0_DP)+1.E+0_DP*a*(2.E+0_DP*a+2.E+1_DP)+1.8E+1_DP)*r**2))&
        &+1.E+0_DP*z**2*(1.E+0_DP*(1.E+0_DP*(6.E+0_DP*a&
        &+6.E+0_DP)*b-6.E+0_DP*a-6.E+0_DP)*r**2*z**2+1.E+0_DP*(1.E+0_DP*b*(1.E&
        &+0_DP*(1.E+1_DP*a+1.E+1_DP)*b+1.E&
        &+0_DP*a*((-1.E+1_DP*a)-4.5999999999999996E+1_DP)-3.6E+1_DP)+1.E+0_DP*a&
        &*(1.E+1_DP*a+1.1599999999999999E+2_DP)+1.0600000000000001E+2_DP)*r**2))+1.E+0_DP*r*&
        &*2*(1.E+0_DP*b*(1.E+0_DP*a*(1.E+0_DP*a*(8.E+0_DP*z12&
        &+8.E+0_DP*a-2.4E+1_DP)+1.6E+1_DP*z12+5.599999999999999E+1_DP)+1.E&
        &+0_DP*b*(1.E+0_DP*a*(8.E+0_DP*z12-8.E+0_DP*a+2.4E+1_DP)+8.E&
        &+0_DP*z12+1.E+0_DP*(8.E+0_DP*a+8.E+0_DP)*b+3.2E&
        &+1_DP)+8.E+0_DP*z12+8.800000000000001E+1_DP)+1.E+0_DP*a*(1.E+0_DP&
        &*a*((-8.E+0_DP*z12)-8.E+0_DP*a-3.2E+1_DP)-8.E&
        &+0_DP*z12-8.800000000000001E+1_DP)-6.4E+1_DP)+1.E+0_DP*z**2*(1.E+0_DP*(1.E+0_DP&
        &*((-4.E+0_DP*a)-4.E+0_DP)*b+4.E+0_DP*a+4.E+0_DP)*r**2*z**2+1.E+0_DP&
        &*(1.E+0_DP*b*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)*b+1.E&
        &+0_DP*a*(4.E+0_DP*a+4.4000000000000006E+1_DP)+4.E+1_DP)+1.E&
        &+0_DP*a*((-4.E+0_DP*a)-7.2E+1_DP)-6.799999999999999E+1_DP)*r**2))+1.E+0_DP*r&
        &**2*(1.E+0_DP*b*(1.E+0_DP*b*(1.E+0_DP*a*((-4.E&
        &+0_DP*z12)+4.E+0_DP*a-1.2E+1_DP)-4.E+0_DP*z12+1.E+0_DP*((-4.E&
        &+0_DP*a)-4.E+0_DP)*b-1.6E+1_DP)+1.E+0_DP*a*(1.E+0_DP*a*((-4.E&
        &+0_DP*z12)-4.E+0_DP*a+1.2E&
        &+1_DP)-8.E+0_DP*z12-2.7999999999999997E+1_DP)-4.E+0_DP*z12-4.4000000000000006E+1_DP)+1.E+0_DP*a*(1.E+0_DP&
        &*a*(4.E+0_DP*z12+4.E+0_DP*a+1.6E+1_DP)+4.E&
        &+0_DP*z12+4.4000000000000006E+1_DP)+3.2E+1_DP)+1.E+0_DP*z**2*(1.E+0_DP*(1.E&
        &+0_DP*(a+1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*r**2*z**2+1.E&
        &+0_DP*(1.E+0_DP*((-1.6E+1_DP*a)-1.6E+1_DP)*b+1.6E+1_DP*a+1.6E+1_DP)*r**2))
    CORR(2,ASYMP_POW_1) = 3.125E-2_DP*(1.E+0_DP*s&
        &*(1.E+0_DP*b*r**2*(1.E+0_DP*b*(1.E+0_DP*a*((-4.E&
        &+0_DP*z12)+4.E+0_DP*a-1.2E+1_DP)-4.E+0_DP*z12+1.E+0_DP&
        &*((-4.E+0_DP*a)-4.E+0_DP)*b-1.6E+1_DP)+1.E+0_DP*a*(1.E+0_DP*a*((-4.E&
        &+0_DP*z12)-4.E+0_DP*a+1.2E&
        &+1_DP)-8.E+0_DP*z12-2.7999999999999997E+1_DP)-4.E+0_DP*z12-4.4000000000000006E+1_DP)+1.E+0_DP*s*(1.E&
        &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)*b*r**2*s*z&
        &**4+1.E+0_DP*(1.E+1_DP*a+1.E+1_DP)*b*r**2*z**4)+1.E+0_DP*z&
        &**2*(1.E+0_DP*((-1.6E+1_DP*a)-1.6E+1_DP)*b*r**2*z**2+1.E&
        &+0_DP*b*(1.E+0_DP*(4.E+0_DP*a+4.E+0_DP)*b+1.E+0_DP*a*(1.2E&
        &+1_DP-4.E+0_DP*a)+1.6E+1_DP)*r**2))+1.E+0_DP*z**2*(1.E+0_DP*(8.E+0_DP*a+8.E&
        &+0_DP)*b*r**2*z**2+1.E+0_DP*b*(1.E+0_DP*((-1.2E&
        &+1_DP*a)-1.2E+1_DP)*b+1.E+0_DP*a*(1.2E+1_DP*a-3.6E+1_DP)-4.8E+1_DP)*r**2))&
        &+1.E+0_DP*z**2*(1.E+0_DP*(a+1.E+0_DP)*b*r**2*z**2+1.E&
        &+0_DP*b*(1.E+0_DP*(8.E+0_DP*a+8.E+0_DP)*b+1.E+0_DP*a&
        &*(8.E+0_DP-8.E+0_DP*a)+1.6E+1_DP)*r**2))+1.E+0_DP*b*r**2*(1.E+0_DP*a&
        &*(1.E+0_DP*a*(4.E+0_DP*z12+4.E+0_DP*a-1.2E&
        &+1_DP)+8.E+0_DP*z12+2.7999999999999997E+1_DP)+1.E+0_DP*b*(1.E+0_DP*a*(4.E&
        &+0_DP*z12-4.E+0_DP*a+1.2E+1_DP)+4.E+0_DP*z12+1.E+0_DP*(4.E+0_DP*a&
        &+4.E+0_DP)*b+1.6E+1_DP)+4.E+0_DP*z12+4.4000000000000006E+1_DP)+1.E&
        &+0_DP*z**2*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b*r**2*z**2&
        &+1.E+0_DP*(1.6E+1_DP*a+1.6E+1_DP)*b*r**2))
    A_CORR( RC_E_RR )%s=s 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_H_LP ) 
    A_CORR( RC_H_LP )%ASYMP_TYPE= ASYMP_TYPE_0 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = 0.0E+0_DP
    A_CORR( RC_H_LP )%s=s 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_H_LR ) 
    A_CORR( RC_H_LR )%ASYMP_TYPE= ASYMP_TYPE_1 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = 5.E-1_DP*((-1.E+0_DP*a)-1.E+0_DP)*r
    CORR(1,ASYMP_POW_1) = 5.E-1_DP*(1.E&
        &+0_DP*s*(1.E+0_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b+a+1.E+0_DP)&
        &*r*s+1.E+0_DP*(1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)*b-2.E&
        &+0_DP*a-2.E+0_DP)*r)+1.E+0_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b+a+1.E+0_DP)*r)
    CORR(2,ASYMP_POW_1) = 5.E-1_DP&
        &*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b*r*s+1.E+0_DP*(a+1.E+0_DP)*b*r)
    A_CORR( RC_H_LR )%s=s 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_H_LT ) 
    A_CORR( RC_H_LT )%ASYMP_TYPE= ASYMP_TYPE_0 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = 0.0E+0_DP
    A_CORR( RC_H_LT )%s=s 
ENDASSOCIATE 
ASSOCIATE(CORR=>A_CORR( RC_H_RL ) 
    A_CORR( RC_H_RL )%ASYMP_TYPE= ASYMP_TYPE_1 
    CORR(0,ASYMP_POW_p1) = 0.0E+0_DP
    CORR(0,ASYMP_POW_0) = 0.0E+0_DP
    CORR(0,ASYMP_POW_1) = -5.E-1_DP*r
    CORR(1,ASYMP_POW_1) = 5.E-1_DP*(1.E+0_DP&
        &*s*(1.E+0_DP*s*(3.E+0_DP*r-1.E+0_DP*r*s)-3.E+0_DP*r)+r)
    A_CORR( RC_H_RL )%s=s 
ENDASSOCIATE 
