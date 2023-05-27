MODULE CYCLIC_CONVOLUTION_UTILITIES
#ifdef OLD_CONVOLUTION
    USE HANKEL_TRANSFORM_UTILITIES
    IMPLICIT NONE
#ifdef LONGTRANSFORM
    INTEGER,PARAMETER::Log2N=11
    INTEGER,PARAMETER::NI=2**(Log2N/2+1)+2
    INTEGER, PARAMETER::N2=-N/2
    REAL(DP),PARAMETER::y_step=1e-1_dp
    REAL(DP),PARAMETER::xi=-4.82205425726955430357775925664462079e-0002_dp
    INTEGER,PARAMETER::MPART(2)=(/N/2-128,N/2+128/)
#else
    INTEGER,PARAMETER::Log2N=10
    INTEGER,PARAMETER::NI=2**(Log2N/2+1)+2
    INTEGER, PARAMETER::N2=-N/2
    REAL(dp),PARAMETER::y_step=1e-1_dp*2e0_dp
    REAL(dp),PARAMETER::xi=-4.82205425726955430357&
            &775925664462079e-0002_dp*2e0_dp
    INTEGER,PARAMETER::MPART(2)=(/N/2-64,N/2+64/)
#endif
    REAL(dp),PARAMETER::q=y_step/2.0_dp
    REAL(dp),PARAMETER::p=q+xi
    COMPLEX(DP2),TARGET::F1(0:N-1)
    INTEGER::INDS(0:N-1)
    COMPLEX(DP2),TARGET::W_fwd(0:N-1),W_bwd(0:N-1)
CONTAINS
    SUBROUTINE InitializeConvolution(s,px,py,f,l,lms,norms) !NOT THREAD SAFETY!
        REAL(RealParm2),INTENT(IN)::s
        INTEGER,INTENT(IN)::px,py
        INTEGER,INTENT(IN)::f,l
        REAL(RealParm2),INTENT(OUT)::lms(f:l)
        REAL(RealParm2),OPTIONAL,INTENT(OUT)::norms
        COMPLEX(dp)::f11(0:N-1),f21(0:N-1),tmp
        REAL(QP)::theta
        REAL(QP)::y1,y2
        INTEGER::I,J,K,I2
        COMPLEX(QP)::Q_fwd(0:N-1),bwd,fwd
        COMPLEX(QP),TARGET::FF(0:N-1)
        INDS=bit_reverse((/(I,I=0,N-1)/));
        I2=0
        DO I=0,Log2N-1
            K=2**I
            DO J=0,K-1
                theta=-PI_QUAD/K*J
                fwd=EXP(theta*(0e0_QP,1e0_QP))
                bwd=CONJG(fwd)
                Q_fwd(I2)=fwd
                W_fwd(I2)=fwd
                W_bwd(I2)=bwd
                I2=I2+1
            ENDDO
        ENDDO

        lms=xi+(/((J+N2)*y_step,J=f,l)/)
        lms=EXP(lms)/s
        lambda_shift=LOG(s) 
        DO I=0,N-1,2
            y1=(I+N2)*y_step+q!+lambda_shift
            FF(INDS(I))=inputfunction(y1)
            y1=y1+y_step
            FF(INDS(I+1))=-inputfunction(y1)

        ENDDO
        CALL FFT_16(FF,Q_fwd)
        f1=1.0_QP/FF    
        !        CALL SET_OUTPUT_FUNCS_INT2(MAX(px,py))
        !        CALL SET_OUTPUT_FUNCS_INT1(MAX(px,py))
        IF (PRESENT(norms)) norms=1
        FILTER_BEGIN=0
        FILTER_END=N-1
    END SUBROUTINE
    FUNCTION inputfunction(t) RESULT (R)
        REAL(QP),INTENT(IN)::t
        REAL(QP)::R
        REAL(QP)::y,y2,y4
        y=EXP(-t);
        y2=y*y;
        y4=y2*y2
        R=8.0_qp*EXP(-y2)*(y4-4.0_qp*y2+2.0_qp)*y;
    END FUNCTION

    ELEMENTAL  FUNCTION bit_reverse(I) RESULT(R)
        INTEGER, INTENT(in) :: I
        INTEGER ::R 
        INTEGER :: J, temp
        temp = I
        DO J = Log2N, 2, -1
            temp = ISHFTC(temp, -1,J)
        END DO
        R = temp
    END FUNCTION bit_reverse
    SUBROUTINE FFT_16(x,wp)!x MUST be after bit reverse, wp -array of coefficients for forward or backward FT
        COMPLEX(QP), DIMENSION(0:N-1), INTENT(INOUT) :: x
        COMPLEX(QP),INTENT(IN)::wp(0:N-1)
        COMPLEX(QP) :: temp
        INTEGER :: I,J,J2,I2,Istep,Ip,Iq,Lstep
        I2=0
        DO I=0,Log2N-1
            J2=2**I
            Lstep = 2 * J2
            DO J = 0, J2-1
                DO Ip=J, N-1, Lstep
                    Iq=Ip+J2
                    temp = wp(I2)*x(Iq)
                    x(Iq) = x(Ip) - temp
                    x(Ip) = x(Ip) + temp
                END DO
                I2=I2+1
            END DO
        END DO
    END SUBROUTINE
    SUBROUTINE FFT_16_MANY(x,Np,wp)!x MUST be after bit reverse, wp -array of coefficients for forward or backward FT
        INTEGER,INTENT(IN)::Np
        COMPLEX(DP2), DIMENSION(6,Np,0:N-1), INTENT(INOUT) :: x
        COMPLEX(DP2),INTENT(IN)::wp(0:N-1)
        COMPLEX(DP2) :: temp(6,Np)
        INTEGER :: I,J,J2,I2,Istep,Ip,Iq,Lstep
        I2=0
        J2=1
        DO I=0,Log2N-1
            Lstep = 2 * J2
            DO J = 0, J2-1
                DO Ip=J, N-1, Lstep
                    Iq=Ip+J2
                    temp = wp(I2)*x(:,:,Iq)
                    x(:,:,Iq) = x(:,:,Ip) - temp
                    x(:,:,Ip) = x(:,:,Ip) + temp
                END DO
                I2=I2+1
            END DO
            J2=Lstep
        END DO
    END SUBROUTINE FFT_16_MANY

    SUBROUTINE FFT_16_6(x,wp)!x MUST be after bit reverse, wp -array of coefficients for forward or backward FT
        COMPLEX(dp), DIMENSION(6,0:N-1), INTENT(inout) :: x
        COMPLEX(dp),INTENT(IN)::wp(0:N-1)
        COMPLEX(dp) ::  temp(6)
        INTEGER :: I,J,J2,I2,Istep,Ip,Iq,Lstep
        I2=0
        J2=1
        DO I=0,Log2N-1
            Lstep = 2 * J2
            DO J = 0, J2-1
                DO Ip=J, N-1, Lstep
                    Iq=Ip+J2
                    temp = wp(I2)*x(:,Iq)
                    x(:,Iq) = x(:,Ip) - temp
                    x(:,Ip) = x(:,Ip) + temp
                END DO
                I2=I2+1
            END DO
            J2=Lstep
        END DO
    END SUBROUTINE FFT_16_6
#endif
ENDMODULE
