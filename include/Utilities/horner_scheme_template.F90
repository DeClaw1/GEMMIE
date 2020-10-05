
#define _FUNCNAME1 CONCAT(_FUNCNAME,1)
#define _FUNCNAME2 CONCAT(_FUNCNAME,2)
#define _FUNCNAME3 CONCAT(_FUNCNAME,3)
#define _FUNCNAME4 CONCAT(_FUNCNAME,4)
#define _FUNCNAME5 CONCAT(_FUNCNAME,5)
#define _FUNCNAME6 CONCAT(_FUNCNAME,6)
#define _FUNCNAME7 CONCAT(_FUNCNAME,7)

PURE    FUNCTION _FUNCNAME1(A,X) RESULT(P)
!$acc routine seq
    ! coefficients are stored in  REVERSE order
    _ARR_TYPE(_KIND),INTENT(IN)::A(1:)
    _ARG_TYPE(_KIND),INTENT(IN)::X
    _RES_TYPE(_KIND)::P
    _RES_TYPE(_KIND)::b,r,y
    INTEGER::M,I
    y=X
    r=A(1)
    M=SIZE(A)
    DO I=2,M
        r=MULT_OR_ZERO(r,y)+A(I)
    ENDDO
    P=r
ENDFUNCTION

PURE FUNCTION _FUNCNAME2(A,X1,X2) RESULT(P)
!$acc routine seq
    ! coefficients are stored in  REVERSE order
    _ARR_TYPE(_KIND),INTENT(IN)::A(1:,1:)
    _ARG_TYPE(_KIND),INTENT(IN)::X1,X2
    _RES_TYPE(_KIND)::P
    _RES_TYPE(_KIND)::b,r,y
    INTEGER::M,I
    y=X2
    b=COMPUTE_POLYNOMIAL(A(:,1),X1)
    r=b
    M=SIZE(A,2)
    DO I=2,M
        b=COMPUTE_POLYNOMIAL(A(:,I),X1)
        r=MULT_OR_ZERO(r,y)+b
    ENDDO
    P=r
ENDFUNCTION

PURE    FUNCTION _FUNCNAME3(A,X1,X2,X3) RESULT(P)
!$acc routine seq
    ! coefficients are stored in  REVERSE order
    _ARR_TYPE(_KIND),INTENT(IN)::A(1:,1:,1:)
    _ARG_TYPE(_KIND),INTENT(IN)::X1,X2,X3
    _RES_TYPE(_KIND)::P
    _RES_TYPE(_KIND)::b,r,y
    INTEGER::M,I
    y=X3
    b=COMPUTE_POLYNOMIAL(A(:,:,1),X1,X2)
    r=b
    M=SIZE(A,3)
    DO I=2,M
        b=COMPUTE_POLYNOMIAL(A(:,:,I),X1,X2)
        r=MULT_OR_ZERO(r,y)+b
    ENDDO
    P=r
ENDFUNCTION

PURE    FUNCTION _FUNCNAME4(A,X1,X2,X3,X4) RESULT(P)
!$acc routine seq
    ! coefficients are stored in  REVERSE order
    _ARR_TYPE(_KIND),INTENT(IN)::A(1:,1:,1:,1:)
    _ARG_TYPE(_KIND),INTENT(IN)::X1,X2,X3,X4
    _RES_TYPE(_KIND)::P
    _RES_TYPE(_KIND)::b,r,y
    INTEGER::M,I
    y=X4
    b=COMPUTE_POLYNOMIAL(A(:,:,:,1),X1,X2,X3)
    r=b
    M=SIZE(A,4)
    DO I=2,M
        b=COMPUTE_POLYNOMIAL(A(:,:,:,I),X1,X2,X3)
        r=MULT_OR_ZERO(r,y)+b
    ENDDO
    P=r
ENDFUNCTION

PURE    FUNCTION _FUNCNAME5(A,X1,X2,X3,X4,X5) RESULT(P)
!$acc routine seq
    ! coefficients are stored in  REVERSE order
    _ARR_TYPE(_KIND),INTENT(IN)::A(1:,1:,1:,1:,1:)
    _ARG_TYPE(_KIND),INTENT(IN)::X1,X2,X3,X4,X5
    _RES_TYPE(_KIND)::P
    _RES_TYPE(_KIND)::b,r,y
    INTEGER::M,I
    y=X5
    b=COMPUTE_POLYNOMIAL(A(:,:,:,:,1),X1,X2,X3,X4)
    r=b
    M=SIZE(A,5)
    DO I=2,M
        b=COMPUTE_POLYNOMIAL(A(:,:,:,:,I),X1,X2,X3,X4)
        r=MULT_OR_ZERO(r,y)+b
    ENDDO
    P=r
ENDFUNCTION
PURE    FUNCTION _FUNCNAME6(A,X1,X2,X3,X4,X5,X6) RESULT(P)
!$acc routine seq
    ! coefficients are stored in  REVERSE order
    _ARR_TYPE(_KIND),INTENT(IN)::A(1:,1:,1:,1:,1:,1:)
    _ARG_TYPE(_KIND),INTENT(IN)::X1,X2,X3,X4,X5,X6
    _RES_TYPE(_KIND)::P
    _RES_TYPE(_KIND)::b,r,y
    INTEGER::M,I
    y=X6
    b=COMPUTE_POLYNOMIAL(A(:,:,:,:,:,1),X1,X2,X3,X4,X5)
    r=b
    M=SIZE(A,6)
    DO I=2,M
        b=COMPUTE_POLYNOMIAL(A(:,:,:,:,:,I),X1,X2,X3,X4,X5)
        r=MULT_OR_ZERO(r,y)+b
    ENDDO
    P=r
ENDFUNCTION
PURE    FUNCTION _FUNCNAME7(A,X1,X2,X3,X4,X5,X6,X7) RESULT(P)
!$acc routine seq
    ! coefficients are stored in  REVERSE order
    _ARR_TYPE(_KIND),INTENT(IN)::A(1:,1:,1:,1:,1:,1:,1:)
    _ARG_TYPE(_KIND),INTENT(IN)::X1,X2,X3,X4,X5,X6,X7
    _RES_TYPE(_KIND)::P
    _RES_TYPE(_KIND)::b,r,y
    INTEGER::M,I
    y=X7
    b=COMPUTE_POLYNOMIAL(A(:,:,:,:,:,:,1),X1,X2,X3,X4,X5,X6)
    r=b
    M=SIZE(A,7)
    DO I=2,M
        b=COMPUTE_POLYNOMIAL(A(:,:,:,:,:,:,I),X1,X2,X3,X4,X5,X6)
        r=MULT_OR_ZERO(r,y)+b
    ENDDO
    P=r
ENDFUNCTION
#undef _FUNCNAME1
#undef _FUNCNAME2
#undef _FUNCNAME3
#undef _FUNCNAME4
#undef _FUNCNAME5
#undef _FUNCNAME6
#undef _FUNCNAME7
