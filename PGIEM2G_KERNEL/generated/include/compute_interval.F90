#define _QQ CONCAT(QQ,_INTP)

                ELSEIF (ABS(y)<=W_THRESHOLD(_INTP)) THEN
                        FMUL = CALC_FMUL(y,_HPOW,F(FL1))
                        y = y - W_THRESHOLD(_INTP - 1 )
#if MAX_HOR_ORDER > 5 
                        CALL COMPUTE_POLYNOMIAL_HORNER(_QQ,QQ_WL(_INTP),y,FMUL,P)
#else
                        CALL COMPUTE_POLYNOMIAL_TAYLOR(_QQ,QQ_WL(_INTP),y,FMUL,P)
#endif
#undef _QQ
