        FUNCTION _FUNC (X) RESULT(RES)
                _TYPE(DP),INTENT(IN)::X
                _TYPE(DP)::RES(0:1)
                _TYPE(DP)::y
                y=_POINT3/X
                IF (REAL(X-_POINT0) <= _THRESHOLD0) THEN
                        y=X- _POINT0
                        RES(0)=COMPUTE_POLYNOMIAL(_ARR0_0,y)
                        RES(1)=COMPUTE_POLYNOMIAL(_ARR0_1,y)
                ELSEIF (REAL(x-_POINT1)<=_THRESHOLD1) THEN
                        y=X- _POINT1
                        RES(0)=COMPUTE_POLYNOMIAL(_ARR1_0,y)
                        RES(1)=COMPUTE_POLYNOMIAL(_ARR1_1,y)
                ELSEIF (REAL(y-_POINT2)<=_THRESHOLD2) THEN
                        y=y-_POINT2
                        RES(0)=COMPUTE_POLYNOMIAL(_ARR2_0,y)
                        RES(1)=COMPUTE_POLYNOMIAL(_ARR2_1,y)
                ELSE
                        RES(0)=COMPUTE_POLYNOMIAL(_ARR3_0,y)
                        RES(1)=COMPUTE_POLYNOMIAL(_ARR3_1,y)
                ENDIF
        ENDFUNCTION
