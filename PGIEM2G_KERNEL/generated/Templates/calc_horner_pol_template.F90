
	SUBROUTINE _SUBNAME1(A,N,X,P)
		! coefficients are stored in  REVERSE order
		INTEGER,INTENT(IN)::N
		_ARR_TYPE(_KIND),INTENT(IN)::A(1:)
		_ARG_TYPE(_KIND),INTENT(IN)::X
		_RES_TYPE(_KIND),INTENT(OUT)::P
        	_RES_TYPE(_KIND)::b,r,y
		INTEGER::I,J
		y=X
		r=A(1)
		DO I=2,N
			r=r*y+A(I)
		ENDDO
		P=r
	ENDSUBROUTINE

	SUBROUTINE _SUBNAME1_VEC(A,N,X,P)
		! coefficients are stored in  REVERSE order
		INTEGER,INTENT(IN)::N
		_ARR_TYPE(_KIND),INTENT(IN)::A(1:,1:)
		_ARG_TYPE(_KIND),INTENT(IN)::X
		_RES_TYPE(_KIND),INTENT(OUT)::P(SIZE(A,1))
        	_RES_TYPE(_KIND),DIMENSION(SIZE(A,1))::r,y
		INTEGER::I,J
		y=X
		r=A(:,1)
		DO I=2,N
			r=r*y+A(:,I)
		ENDDO
		P=r
	ENDSUBROUTINE

	SUBROUTINE _SUBNAME2(A,N,X,F,P)
		! coefficients are stored in  REVERSE order
		INTEGER,INTENT(IN)::N
		_ARR_TYPE(_KIND),INTENT(IN)::A(1:)
		_ARG_TYPE(_KIND),INTENT(IN)::X
		_ARR_TYPE(_KIND),INTENT(IN)::F
		_RES_TYPE(_KIND),INTENT(OUT)::P
        	_RES_TYPE(_KIND)::b,r,y
		INTEGER::I,J
		y=X
		r=A(1)*F
		DO I=2,N
                        b=A(I)*F
			r=r*y+b
		ENDDO
		P=r
	ENDSUBROUTINE

    FUNCTION _FUNCNAME(A,X) RESULT(P)
        ! coefficients are stored in  REVERSE order
        _ARR_TYPE(_KIND),INTENT(IN)::A(1:)
        _ARG_TYPE(_KIND),INTENT(IN)::X
        _RES_TYPE(_KIND)::P
        _RES_TYPE(_KIND)::b,r,y
        INTEGER::M,I,J
        y=X
        r=A(1)
        M=SIZE(A)
        DO I=2,M
            r=r*y+A(I)
        ENDDO
        P=r
    ENDFUNCTION

	FUNCTION _FUNCNAME_VEC(A,X) RESULT(P)
		! coefficients are stored in  REVERSE order
		_ARR_TYPE(_KIND),INTENT(IN)::A(1:,1:)
		_ARG_TYPE(_KIND),INTENT(IN)::X
		_RES_TYPE(_KIND)::P(SIZE(A,1))
        	_RES_TYPE(_KIND),DIMENSION(SIZE(A,1))::y,r
		INTEGER::M,I,J
		y=X
		r=A(:,1)
                M=SIZE(A,2)
		DO I=2,M
			r=r*y+A(:,I)
		ENDDO
		P=r
        ENDFUNCTION

	SUBROUTINE _SUBNAME3(A,N,X,F,P,C)
		! coefficients are stored in  REVERSE order
		! a_0 assumed zero 
		INTEGER,INTENT(IN)::N
		_ARR_TYPE(_KIND),INTENT(IN)::A(1:)
		_ARG_TYPE(_KIND),INTENT(IN)::X
		_RES_TYPE(_KIND),INTENT(IN)::F
		_RES_TYPE(_KIND),INTENT(INOUT)::P,C
		_RES_TYPE(_KIND)::b,r,y,t,q,w
		INTEGER::M,I,J
		y=X
		r=A(1)*F
		DO I=2,N
			r=r*y+A(I)*F
        ENDDO
        w=r
        q=P+w
        IF (ABS(P) >=ABS(w)) THEN
            C=C+(P-q)+w
        ELSE
            C=C+(w-q)+P
        ENDIF
        P=q
	ENDSUBROUTINE
    SUBROUTINE _SUBNAME3_ZERO(A,N,X,F,P,C)
        ! coefficients are stored in  REVERSE order
        ! a_0 assumed zero 
        INTEGER,INTENT(IN)::N
        _ARR_TYPE(_KIND),INTENT(IN)::A(1:)
        _ARG_TYPE(_KIND),INTENT(IN)::X
        _RES_TYPE(_KIND),INTENT(IN)::F
        _RES_TYPE(_KIND),INTENT(INOUT)::P, C
        _RES_TYPE(_KIND)::r, y, t, q, w
        INTEGER::M, I 
        y=X
        r=A(1)*F
        DO I=2,N
            r=r*y+A(I)*F
        ENDDO
        w=r*y
        q=P+w
        IF (ABS(P) >=ABS(w)) THEN
            C=C+(P-q)+w
        ELSE
            C=C+(w-q)+P
        ENDIF
        P=q
    ENDSUBROUTINE
