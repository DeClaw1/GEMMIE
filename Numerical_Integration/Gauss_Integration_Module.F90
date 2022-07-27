MODULE GAUSS_INTEGRATION_MODULE
    USE GAUSS_LEGENDRE_QUADRATURES_MODULE
    IMPLICIT NONE
    PRIVATE
    INTEGER, PRIVATE :: JJ
    !INTEGER, PARAMETER::NODES_NUMBER(27)=[(JJ, JJ = 2,20), 32, 64, 96, 100, 128, 256, 512, 1024]
    INTEGER, PARAMETER::NODES_NUMBER(26)=[1, (JJ, JJ = 2,20), 32, 64,  128, 256, 512, 1024]
     

    INTEGER, PARAMETER :: MAX_GAUSS_QUADRATURE_ORDER=NODES_NUMBER(SIZE(NODES_NUMBER))

    INTERFACE GET_GAUSS_WEIGHTS_NODES
        MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_0
        MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_1D
        MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_1D_ARR
        MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_2D
        MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_2D_NOT_MATCH
        MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_3D
        MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_4D
    ENDINTERFACE



    PUBLIC:: GET_GAUSS_WEIGHTS_NODES, GET_GAUSS_NODES_NUMBER
    PUBLIC:: GET_GAUSS_WEIGHTS_NODES_2D_POLAR
    PUBLIC:: GET_GAUSS_WEIGHTS_NODES_1D_POLAR
    PUBLIC:: GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC
    PUBLIC:: GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X
    PUBLIC:: GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_Y
    PUBLIC:: GET_GAUSS_WEIGHTS_NODES_WRT_DIFF

    PUBLIC:: NODES_NUMBER, MAX_GAUSS_QUADRATURE_ORDER
CONTAINS
  PURE FUNCTION GET_GAUSS_NODES_NUMBER(N) RESULT(RES)
        INTEGER,INTENT(IN)::N
        INTEGER::RES
        RES=MINVAL(PACK(NODES_NUMBER,2*NODES_NUMBER-1>=N))
    ENDFUNCTION

   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_1D_ARR(xx,X,W)
         
        REAL(DP),INTENT(IN)::xx(2)
        REAL(DP),INTENT(OUT)::X(:),W(:)
        CALL GET_GAUSS_WEIGHTS_NODES_1D(xx(1), xx(2), X, W)

    ENDSUBROUTINE

   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_1D(x1,x2,X,W)
         
        REAL(DP),INTENT(IN)::x1,x2
        REAL(DP),INTENT(OUT)::X(:),W(:)
        REAL(DP)::l
        CALL GET_GAUSS_WEIGHTS_NODES(X,W)
        l=x2-x1
        W=W*l/2.0_DP
        X=x1+(X+1.0_DP)*0.5_DP*l
    ENDSUBROUTINE

   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_2D(x1,x2,y1,y2,X,Y,W)
         
        REAL(DP),INTENT(IN)::x1,x2,y1,y2
        REAL(DP),INTENT(OUT)::X(:,:),Y(:,:),W(:,:)
        REAL(DP)::X0(SIZE(X,1)),WX0(SIZE(W,1))
        REAL(DP)::Y0(SIZE(Y,2)),WY0(SIZE(W,2))
        INTEGER::I,N
        REAL(DP)::lx,ly,p
        CALL GET_GAUSS_WEIGHTS_NODES(X0,WX0)
        CALL GET_GAUSS_WEIGHTS_NODES(Y0,WY0)
        lx=(x2-x1)*0.5_DP
        ly=(y2-y1)*0.5_DP
        DO I=1,SIZE(Y,2)
            W(:,I)=WX0*WY0(I)*lx*ly
        ENDDO

        DO I=1,SIZE(X,2)
            X(:,I)=x1+(X0+1.0_DP)*lx
        ENDDO

        DO I=1,SIZE(X,1)
            Y(I,:)=y1+(Y0+1.0_DP)*ly
        ENDDO
    ENDSUBROUTINE


   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_2D_NOT_MATCH(x1,x2,X,Y,W)
         
        REAL(DP),INTENT(IN)::x1,x2
        REAL(DP),INTENT(OUT)::X(:,:),Y(:,:),W(:,:)
        REAL(DP)::X0(SIZE(X,1)),WX(SIZE(W,1))
        REAL(DP)::Y0(SIZE(X,1)/2),WY(SIZE(W,1)/2)
        INTEGER::I,N
        REAL(DP)::lx,ly,p
        CALL GET_GAUSS_WEIGHTS_NODES(x1,x2,X0,WX)
        N=SIZE(X,1)
        DO I=1,N
            CALL GET_GAUSS_WEIGHTS_NODES(x1,X0(I),Y0,WY)
            X(:,I)=X0(I)
            Y(:N/2,I)=Y0
            W(:N/2,I)=WX(I)*WY
            CALL GET_GAUSS_WEIGHTS_NODES(X0(I),x2,Y0,WY)
            Y(N/2+1:,I)=Y0
            W(N/2+1:,I)=WX(I)*WY
        ENDDO
    ENDSUBROUTINE

   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_3D(x1p,x2p,x3p,X,W)
         
        REAL(DP),INTENT(IN)::x1p(2),x2p(2),x3p(2)
        REAL(DP),INTENT(OUT)::X(:,:,:,:),W(:,:,:)
        REAL(DP)::X0(SIZE(X,1)),W0(SIZE(W,1))
        INTEGER::I,J,N
        REAL(DP)::l(3),p
        CALL GET_GAUSS_WEIGHTS_NODES(X0,W0)
        l(1)=(x1p(2)-x1p(1))*0.5_DP
        l(2)=(x2p(2)-x2p(1))*0.5_DP
        l(3)=(x3p(2)-x3p(1))*0.5_DP
        p=PRODUCT(l)
        N=SIZE(W,1)
        DO I=1,N
            DO J=1,N
                W(:,J,I)=W0*W0(J)*W0(I)*p
            ENDDO
        ENDDO

        DO I=1,N
            DO J=1,N
                X(:,J,I,1)=x1p(1)+(X0+1.0_DP)*l(1)
                X(J,:,I,2)=x2p(1)+(X0+1.0_DP)*l(2)
                X(J,I,:,3)=x3p(1)+(X0+1.0_DP)*l(3)
            ENDDO
        ENDDO
    ENDSUBROUTINE

   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_4D(x1p,x2p,x3p,x4p,X,W)
         
        REAL(DP),INTENT(IN)::x1p(2),x2p(2),x3p(2),x4p(2)
        REAL(DP),INTENT(OUT)::X(:,:,:,:,:),W(:,:,:,:)
        REAL(DP)::X0(SIZE(X,1)),W0(SIZE(W,1))
        INTEGER::I,J,K,N
        REAL(DP)::l(4),p
        CALL GET_GAUSS_WEIGHTS_NODES(X0,W0)
        l(1)=(x1p(2)-x1p(1))*0.5_DP
        l(2)=(x2p(2)-x2p(1))*0.5_DP
        l(3)=(x3p(2)-x3p(1))*0.5_DP
        l(4)=(x4p(2)-x4p(1))*0.5_DP
        p=PRODUCT(l)
        N=SIZE(W,1)
        DO I=1,N
            DO J=1,N
                DO K=1,N
                    W(:,K,J,I)=W0*W0(K)*W0(J)*W0(I)*p
                ENDDO
            ENDDO
        ENDDO

        DO I=1,N
            DO J=1,N
                DO K=1,N
                    X(:,K,J,I,1)=x1p(1)+(X0+1.0_DP)*l(1)
                    X(K,:,J,I,2)=x2p(1)+(X0+1.0_DP)*l(2)
                    X(K,J,:,I,3)=x3p(1)+(X0+1.0_DP)*l(3)
                    X(K,J,I,:,4)=x4p(1)+(X0+1.0_DP)*l(4)
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_2D_POLAR(x0,y0,x1,x2,y1,y2,Nphi,Nrho,X,Y,W)
         
        REAL(DP),INTENT(IN)::x0,y0,x1,x2,y1,y2
        INTEGER,INTENT(IN)::Nphi,Nrho
        REAL(DP),INTENT(OUT)::X(Nrho,Nphi,4),Y(Nrho,Nphi,4),W(Nrho,Nphi,4)
        REAL(DP),PARAMETER::PI=3.1415926535897932384626433832795029_DP
        REAL(DP)::Phi(Nphi),Rho(Nrho), Wphi(Nphi),Wrho(Nrho)
        INTEGER::I,N
        REAL(DP)::lx,ly,p
        REAL(DP)::alpha1, alpha2,  rho_max

        alpha1=ATAN2_SMOOTH(y2-y0,x2-x0)
        alpha2=ATAN2_SMOOTH(y2-y0,x1-x0)
        CALL GET_GAUSS_WEIGHTS_NODES(alpha1,alpha2,Phi,Wphi)
        DO I=1, Nphi
            rho_max=(y2-y0)/SIN(Phi(I))
            CALL GET_GAUSS_WEIGHTS_NODES(0.0_DP,rho_max,Rho,Wrho)
            X(:,I,1)=x0+Rho*COS(Phi(I))
            Y(:,I,1)=y0+Rho*SIN(Phi(I))
            W(:,I,1)=Wrho*Wphi(I)*Rho
        ENDDO

        alpha1=alpha2
        alpha2=ATAN2_SMOOTH(y1-y0,x1-x0)
        CALL GET_GAUSS_WEIGHTS_NODES(alpha1,alpha2,Phi,Wphi)
        DO I=1, Nphi
            rho_max=-(x0-x1)/COS(Phi(I))
            CALL GET_GAUSS_WEIGHTS_NODES(0.0_DP,rho_max,Rho,Wrho)
            X(:,I,2)=x0+Rho*COS(Phi(I))
            Y(:,I,2)=y0+Rho*SIN(Phi(I))
            W(:,I,2)=Wrho*Wphi(I)*Rho
        ENDDO

        alpha1=alpha2
        alpha2=ATAN2_SMOOTH(y1-y0,x2-x0)
        CALL GET_GAUSS_WEIGHTS_NODES(alpha1,alpha2,Phi,Wphi)
        DO I=1, Nphi
            rho_max=-(y0-y1)/SIN(Phi(I))
            CALL GET_GAUSS_WEIGHTS_NODES(0.0_DP,rho_max,Rho,Wrho)
            X(:,I,3)=x0+Rho*COS(Phi(I))
            Y(:,I,3)=y0+Rho*SIN(Phi(I))
            W(:,I,3)=Wrho*Wphi(I)*Rho
        ENDDO

        alpha1=alpha2
        alpha2=ATAN2_SMOOTH(y2-y0,x2-x0)+PI*2.0_DP
        CALL GET_GAUSS_WEIGHTS_NODES(alpha1,alpha2,Phi,Wphi)
        DO I=1, Nphi
            rho_max=(x2-x0)/COS(Phi(I))
            CALL GET_GAUSS_WEIGHTS_NODES(0.0_DP,rho_max,Rho,Wrho)
            X(:,I,4)=x0+Rho*COS(Phi(I))
            Y(:,I,4)=y0+Rho*SIN(Phi(I))
            W(:,I,4)=Wrho*Wphi(I)*Rho
        ENDDO
    ENDSUBROUTINE
    
   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(x0,y0,c,x1,x2,y1,y2,Nphi,Nrho,X,Y,W)
         
        REAL(DP),INTENT(IN)::x0,y0,x1,x2,y1,y2,c
        INTEGER,INTENT(IN)::Nphi,Nrho
        REAL(DP),INTENT(OUT)::X(Nrho,Nphi,4),Y(Nrho,Nphi,4),W(Nrho,Nphi,4)
        CALL GET_GAUSS_WEIGHTS_NODES_2D_POLAR(x0,y0,x1,x2,y0+c*(y1-y0),y0+c*(y2-y0),Nphi,Nrho,X,Y,W)

        Y=y0+(Y-y0)/c
        W=W/c
    ENDSUBROUTINE
    
   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_1D_POLAR(x0,y0,x1,x2,y2,Nphi,X,W)
         
        REAL(DP),INTENT(IN)::x0,y0,x1,x2,y2
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(OUT)::X(Nphi),W(Nphi)
        REAL(DP)::Phi(Nphi), Wphi(Nphi)
        INTEGER::I,N
        REAL(DP)::lx,ly,p
        REAL(DP)::alpha(2),alpha1, alpha2,  rho_max
        alpha1=ATAN2_SMOOTH(y2-y0,x2-x0)
        alpha2=ATAN2_SMOOTH(y2-y0,x1-x0)
        alpha(1)=MIN(alpha1,alpha2)
        alpha(2)=MAX(alpha1,alpha2)
        CALL GET_GAUSS_WEIGHTS_NODES(alpha(1),alpha(2),Phi,Wphi)
        X=x0+(y2-y0)/TAN(Phi)
        W=Wphi*ABS(y2-y0)*2.0_DP/(1.0_DP-COS(2.0_DP*Phi))
    ENDSUBROUTINE

   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_X(x0,y0,c,x1,x2,y2,Nphi,X,W)
         
        REAL(DP),INTENT(IN)::x0,y0,x1,x2,y2,c
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(OUT)::X(Nphi),W(Nphi)
        CALL GET_GAUSS_WEIGHTS_NODES_1D_POLAR(x0,y0,x1,x2,y0+c*(y2-y0),Nphi,X,W)
    ENDSUBROUTINE
    
   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_1D_ELLIPTIC_Y(x0,y0,c,x1,x2,y2,Nphi,X,W)
         
        REAL(DP),INTENT(IN)::x0,y0,x1,x2,y2,c
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(OUT)::X(Nphi),W(Nphi)
        CALL GET_GAUSS_WEIGHTS_NODES_1D_POLAR(x0,y0,x0+c*(x1-x0),x0+c*(x2-x0),y2,Nphi,X,W)
        X=x0+(X-x0)/c
        W=W/c
    ENDSUBROUTINE

   PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_WRT_DIFF(x1, x2 , y1, y2, X, W)
         
        REAL(DP),INTENT(IN)::x1, x2, y1, y2
        REAL(DP),INTENT(OUT)::X(:), W(:)
        REAL(DP):: u1, u2
        u1=x1-y2
        u2=x2-y1
        CALL GET_GAUSS_WEIGHTS_NODES(u1, u2, X, W)
        W=W*WEIGHTS_BY_INTEGRATION_ALONG_SUM(x1, x2, y1, y2, X)/2.0_DP
    ENDSUBROUTINE

    PURE FUNCTION WEIGHTS_BY_INTEGRATION_ALONG_SUM(x1, x2, y1, y2, u) RESULT(RES)
         
        REAL(DP), INTENT(IN) :: x1, x2, y1, y2
        REAL(DP), INTENT(IN) :: u(:)
        REAL(DP) :: RES(SIZE(u))
        REAL(DP) :: v1, v2
        INTEGER :: I
        DO I=1, SIZE(u)
            v2=MIN(u(I)+2.0_DP*y2, 2.0_DP*x2-u(I), y2 + x2)
            v1=MAX(u(I)+2.0_DP*y1, 2.0_DP*x1-u(I), x1 + y1)

            RES(I)=MAX(v2-v1, 0.0_DP)
        ENDDO
    ENDFUNCTION

    
    PURE FUNCTION ATAN2_SMOOTH(y,x) RESULT(RES)
         
        REAL(DP),INTENT(IN)::y,x
        REAL(DP)::RES
        REAL(DP), PARAMETER::DOUBLE_PI=6.2831853071795864769252867665590058_DP
        RES=ATAN2(y,x)
        IF (RES<0) RES=RES+DOUBLE_PI
    ENDFUNCTION

    PURE SUBROUTINE GET_GAUSS_WEIGHTS_NODES_0(X,W) 
         
        REAL(DP),INTENT(OUT)::X(:)
        REAL(DP),INTENT(OUT)::W(:)
        INTEGER::M
        M=SIZE(X,1)
        SELECT CASE (M)
        CASE(1)
            X=0.0_DP
            W=2.0_DP
        CASE(2)
            CALL LOAD_NODES(x2,X)
            CALL LOAD_WEIGHTS(w2,W)
        CASE(3)
            CALL LOAD_NODES(x3,X)
            CALL LOAD_WEIGHTS(w3,W)
        CASE(4)
            CALL LOAD_NODES(x4,X)
            CALL LOAD_WEIGHTS(w4,W)
        CASE(5)
            CALL LOAD_NODES(x5,X)
            CALL LOAD_WEIGHTS(w5,W)
        CASE(6)
            CALL LOAD_NODES(x6,X)
            CALL LOAD_WEIGHTS(w6,W)
        CASE(7)
            CALL LOAD_NODES(x7,X)
            CALL LOAD_WEIGHTS(w7,W)
        CASE(8)
            CALL LOAD_NODES(x8,X)
            CALL LOAD_WEIGHTS(w8,W)
        CASE(9)
            CALL LOAD_NODES(x9,X)
            CALL LOAD_WEIGHTS(w9,W)
        CASE(10)
            CALL LOAD_NODES(x10,X)
            CALL LOAD_WEIGHTS(w10,W)
        CASE(11)
            CALL LOAD_NODES(x11,X)
            CALL LOAD_WEIGHTS(w11,W)
        CASE(12)
            CALL LOAD_NODES(x12,X)
            CALL LOAD_WEIGHTS(w12,W)
        CASE(13)
            CALL LOAD_NODES(x13,X)
            CALL LOAD_WEIGHTS(w13,W)
        CASE(14)
            CALL LOAD_NODES(x14,X)
            CALL LOAD_WEIGHTS(w14,W)
        CASE(15)
            CALL LOAD_NODES(x15,X)
            CALL LOAD_WEIGHTS(w15,W)
        CASE(16)
            CALL LOAD_NODES(x16,X)
            CALL LOAD_WEIGHTS(w16,W)
        CASE(17)
            CALL LOAD_NODES(x17,X)
            CALL LOAD_WEIGHTS(w17,W)
        CASE(18)
            CALL LOAD_NODES(x18,X)
            CALL LOAD_WEIGHTS(w18,W)
        CASE(19)
            CALL LOAD_NODES(x19,X)
            CALL LOAD_WEIGHTS(w19,W)
        CASE(20)
            CALL LOAD_NODES(x20,X)
            CALL LOAD_WEIGHTS(w20,W)
        CASE(32)
            CALL LOAD_NODES(x32,X)
            CALL LOAD_WEIGHTS(w32,W)
        CASE(64)
            CALL LOAD_NODES(x64,X)
            CALL LOAD_WEIGHTS(w64,W)
        CASE(96)
            CALL LOAD_NODES(x96,X)
            CALL LOAD_WEIGHTS(w96,W)
        CASE(100)
            CALL LOAD_NODES(x100,X)
            CALL LOAD_WEIGHTS(w100,W)
        CASE(128)
            CALL LOAD_NODES(x128,X)
            CALL LOAD_WEIGHTS(w128,W)
        CASE(256)
            CALL LOAD_NODES(x256,X)
            CALL LOAD_WEIGHTS(w256,W)
        CASE(512)
            CALL LOAD_NODES(x512,X)
            CALL LOAD_WEIGHTS(w512,W)
        CASE(1024)
            CALL LOAD_NODES(x1024,X)
            CALL LOAD_WEIGHTS(w1024,W)
        CASE DEFAULT

!#ifdef __GFORTRAN__
!            STOP
!#endif
        ENDSELECT
    ENDSUBROUTINE
   PURE SUBROUTINE LOAD_NODES(X,Xout)
         
        REAL(DP),INTENT(IN)::X(1:)
        REAL(DP),INTENT(OUT)::Xout(1:)
        INTEGER::N,M
        N=SIZE(Xout)/2
        M=SIZE(X)
        Xout(1:N)=-X(M:M-N+1:-1)
        Xout(N+1:)=X
    ENDSUBROUTINE
   PURE SUBROUTINE LOAD_WEIGHTS(W,Wout)
         
        REAL(DP),INTENT(IN)::W(1:)
        REAL(DP),INTENT(OUT)::Wout(1:)
        INTEGER::N,M
        N=SIZE(Wout)/2
        M=SIZE(W)
        Wout(1:N)=W(M:M-N+1:-1)
        Wout(N+1:)=W
    ENDSUBROUTINE

ENDMODULE
