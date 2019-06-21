MODULE GAUSS_INTEGRATION_MODULE
	USE GAUSS_LEGENDRE_QUADRATURES_MODULE
	IMPLICIT NONE
	PRIVATE
	INTEGER::I
	INTEGER,PARAMETER::NODES_NUMBER(27)=[(I,I=2,20),32,64,96,100,128,256,512,1024]

	INTERFACE GET_GAUSS_WEIGHTS_NODES
		MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_0
		MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_1D
		MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_2D
		MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_3D
		MODULE PROCEDURE GET_GAUSS_WEIGHTS_NODES_4D
	ENDINTERFACE



	PUBLIC:: GET_GAUSS_WEIGHTS_NODES, GET_GAUSS_NODES_NUMBER
	PUBLIC::NODES_NUMBER
	CONTAINS
	FUNCTION GET_GAUSS_NODES_NUMBER(N) RESULT(RES)
		INTEGER,INTENT(IN)::N
		INTEGER::RES
		RES=MINVAL(PACK(NODES_NUMBER,2*NODES_NUMBER-1>=N))
	ENDFUNCTION
	
	SUBROUTINE GET_GAUSS_WEIGHTS_NODES_1D(x1,x2,X,W)
		REAL(DP),INTENT(IN)::x1,x2
		REAL(DP),INTENT(OUT)::X(:),W(:)
		REAL(DP)::l
		CALL GET_GAUSS_WEIGHTS_NODES(X,W)
		l=x2-x1
		W=W*l/2.0_DP
		X=x1+(X+1.0_DP)*0.5_DP*l
	ENDSUBROUTINE

	SUBROUTINE GET_GAUSS_WEIGHTS_NODES_2D(x1,x2,y1,y2,X,Y,W)
		REAL(DP),INTENT(IN)::x1,x2,y1,y2
		REAL(DP),INTENT(OUT)::X(:,:),Y(:,:),W(:,:)
		REAL(DP)::X0(SIZE(X,1)),W0(SIZE(W,1))
		INTEGER::I,N
		REAL(DP)::lx,ly,p
		CALL GET_GAUSS_WEIGHTS_NODES(X0,W0)
		lx=(x2-x1)*0.5_DP
		ly=(y2-y1)*0.5_DP
		N=SIZE(X,1)
		DO I=1,N
			W(:,I)=W0*W0(I)*lx*ly
		ENDDO

		DO I=1,N
			X(:,I)=x1+(X0+1.0_DP)*lx
			Y(I,:)=y1+(X0+1.0_DP)*ly
		ENDDO
	ENDSUBROUTINE
	
	SUBROUTINE GET_GAUSS_WEIGHTS_NODES_3D(x1p,x2p,x3p,X,W)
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

	SUBROUTINE GET_GAUSS_WEIGHTS_NODES_4D(x1p,x2p,x3p,x4p,X,W)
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

	SUBROUTINE GET_GAUSS_WEIGHTS_NODES_0(X,W) 
			REAL(DP),INTENT(OUT)::X(:)
			REAL(DP),INTENT(OUT)::W(:)
			INTEGER::M
			M=SIZE(X,1)
			SELECT CASE (M)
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
					STOP
			ENDSELECT
      ENDSUBROUTINE
      SUBROUTINE LOAD_NODES(X,Xout)
		REAL(DP),INTENT(IN)::X(1:)
		REAL(DP),INTENT(OUT)::Xout(1:)
		INTEGER::N,M
		N=SIZE(Xout)/2
		M=SIZE(X)
		Xout(1:N)=-X(M:M-N+1:-1)
		Xout(N+1:)=X
      ENDSUBROUTINE
      SUBROUTINE LOAD_WEIGHTS(W,Wout)
		REAL(DP),INTENT(IN)::W(1:)
		REAL(DP),INTENT(OUT)::Wout(1:)
		INTEGER::N,M
		N=SIZE(Wout)/2
		M=SIZE(W)
		Wout(1:N)=W(M:M-N+1:-1)
		Wout(N+1:)=W
      ENDSUBROUTINE
ENDMODULE
