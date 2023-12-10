!Copyright (c) 2016 Mikhail Kruglyakov 
!This file is part of GIEM2G.
!
!GIEM2G is free software: you can redistribute it and/or modify
!it under the terms of the GNU General Public License as published by
!the Free Software Foundation, either version 2 of the License.
!
!GIEM2G is distributed in the hope that it will be useful,
!but WITHOUT ANY WARRANTY; without even the implied warranty of
!MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!GNU General Public License for more details.
!
!You should have received a copy of the GNU General Public License
!along with GIEM2G.  If not, see <http://www.gnu.org/licenses/>.
!
!
!


MODULE VOLUME_HANKEL_TRANSFORMS_POLYNOMIAL
    USE HANKEL_TRANSFORM_UTILITIES
#ifndef OLD_CONVOLUTION
    USE LINEAR_CONVOLUTION_UTILITIES
#else
    USE CYCLIC_CONVOLUTION_UTILITIES
#endif
    USE INTEGRAL_CODES_UTILITIES
#ifndef MAX_HOR_ORDER
#define MAX_HOR_ORDER 5
#endif

#if MAX_HOR_ORDER>-1 
    USE SUBROUTINES_FOR_DOUBLE_INTEGRATION_NP_0 
    USE SUBROUTINES_FOR_SINGLE_INTEGRATION_NP_0 
#endif 

#if MAX_HOR_ORDER>0 
    USE SUBROUTINES_FOR_DOUBLE_INTEGRATION_NP_1 
    USE SUBROUTINES_FOR_SINGLE_INTEGRATION_NP_1 
#endif 

#if MAX_HOR_ORDER>1 
    USE SUBROUTINES_FOR_DOUBLE_INTEGRATION_NP_2 
    USE SUBROUTINES_FOR_SINGLE_INTEGRATION_NP_2 
#endif 

#if MAX_HOR_ORDER>2 
    USE SUBROUTINES_FOR_DOUBLE_INTEGRATION_NP_3 
    USE SUBROUTINES_FOR_SINGLE_INTEGRATION_NP_3 
#endif 

#if MAX_HOR_ORDER>3 
    USE SUBROUTINES_FOR_DOUBLE_INTEGRATION_NP_4 
    USE SUBROUTINES_FOR_SINGLE_INTEGRATION_NP_4 
#endif 

#if MAX_HOR_ORDER>4 
    USE SUBROUTINES_FOR_DOUBLE_INTEGRATION_NP_5 
    USE SUBROUTINES_FOR_SINGLE_INTEGRATION_NP_5 
#endif 

    IMPLICIT NONE

    PRIVATE

    REAL(DP),PARAMETER::THRESHOLD_MERF=0.47694_DP
    INTEGER,PARAMETER::JX=1
    INTEGER,PARAMETER::JY=2

    INTEGER,PARAMETER::D0=1
    INTEGER,PARAMETER::D1=2
    INTEGER,PARAMETER::D2=3





    TYPE WORK_DATA_TYPE
        INTEGER::Px,Py,Npx,Npy,Npxy
        INTEGER::lx,ly
        INTEGER::PxMax,PyMax
        REAL(dp)::sx,sy
        REAL(dp),DIMENSION(0:N-1)::X,Y
        REAL(dp),DIMENSION(6,0:N-1)::XFUNCS,YFUNCS
        REAL(dp)::explt(0:N-1)
        REAL(dp)::explt2(0:N-1)
        REAL(dp)::explt3(0:N-1)
        INTEGER::SMALLEST_INDEX,LARGEST_INDEX
    END TYPE



    INTERFACE 
        SUBROUTINE OUTPUT_FUNCTION_INT1(s,X,MFUNCS,N1,N2, RES) 
            IMPORT DP,N
            REAL(DP),INTENT(IN)::s
            REAL(DP),INTENT(IN)::X(0:N-1) 
            REAL(DP),INTENT(IN)::MFUNCS(6,0:N-1) 
            INTEGER,INTENT(IN)::N1,N2
            REAL(DP),INTENT(INOUT)::RES(0:N-1) 
        ENDSUBROUTINE
        SUBROUTINE OUTPUT_FUNCTION_INT2(l,X,MFUNCS,N1,N2, RES) 
            IMPORT DP,N
            INTEGER,INTENT(IN)::l
            REAL(DP),INTENT(IN)::X(0:N-1) 
            REAL(DP),INTENT(IN)::MFUNCS(6,0:N-1) 
            INTEGER,INTENT(IN)::N1,N2
            REAL(DP),INTENT(INOUT)::RES(0:N-1) 
        ENDSUBROUTINE


        SUBROUTINE COMPUTE_ALL_WEIGHTS(WDT,RES)
            IMPORT WORK_DATA_TYPE,DP2,N,IE_DXX,IE_D0
            TYPE(WORK_DATA_TYPE),INTENT(IN)::WDT
#ifndef OLD_CONVOLUTION
            REAL(DP2),INTENT(OUT)::RES(IE_DXX:IE_D0,0:WDT%Npxy-1,0:N-1)
#else
            COMPLEX(DP2),INTENT(OUT)::RES(IE_DXX:IE_D0,0:WDT%Npxy-1,0:N-1)
#endif
        ENDSUBROUTINE
    ENDINTERFACE

    INTERFACE CALC_ALONG_ONE_DIRECTION
        MODULE PROCEDURE CALC_ALONG_ONE_DIRECTION_INT1,CALC_ALONG_ONE_DIRECTION_INT2
    ENDINTERFACE



    TYPE OUTPUT_POINTERS_INT1
        PROCEDURE (OUTPUT_FUNCTION_INT1),NOPASS,POINTER::F0
        PROCEDURE (OUTPUT_FUNCTION_INT1),NOPASS,POINTER::F2
        PROCEDURE (OUTPUT_FUNCTION_INT1),NOPASS,POINTER::F4

        PROCEDURE (OUTPUT_FUNCTION_INT1),NOPASS,POINTER::D1F0
        PROCEDURE (OUTPUT_FUNCTION_INT1),NOPASS,POINTER::D1F2
        PROCEDURE (OUTPUT_FUNCTION_INT1),NOPASS,POINTER::D1F4

        PROCEDURE (OUTPUT_FUNCTION_INT1),NOPASS,POINTER::D2F0
        PROCEDURE (OUTPUT_FUNCTION_INT1),NOPASS,POINTER::D2F2
        PROCEDURE (OUTPUT_FUNCTION_INT1),NOPASS,POINTER::D2F4
    ENDTYPE

    TYPE OUTPUT_POINTERS_INT2
        PROCEDURE (OUTPUT_FUNCTION_INT2),NOPASS,POINTER::F0
        PROCEDURE (OUTPUT_FUNCTION_INT2),NOPASS,POINTER::F2
        PROCEDURE (OUTPUT_FUNCTION_INT2),NOPASS,POINTER::F4

        PROCEDURE (OUTPUT_FUNCTION_INT2),NOPASS,POINTER::D1F0
        PROCEDURE (OUTPUT_FUNCTION_INT2),NOPASS,POINTER::D1F2
        PROCEDURE (OUTPUT_FUNCTION_INT2),NOPASS,POINTER::D1F4

        PROCEDURE (OUTPUT_FUNCTION_INT2),NOPASS,POINTER::D2F0
        PROCEDURE (OUTPUT_FUNCTION_INT2),NOPASS,POINTER::D2F2
        PROCEDURE (OUTPUT_FUNCTION_INT2),NOPASS,POINTER::D2F4
    ENDTYPE
    TYPE (OUTPUT_POINTERS_INT1),ALLOCATABLE::OUTPUT_FUNCS_INT1(:)
    TYPE (OUTPUT_POINTERS_INT2),ALLOCATABLE::OUTPUT_FUNCS_INT2(:)

    PUBLIC ::VHTransformInit
    PUBLIC ::VBTransformWeightsAllDoubleInt
    PUBLIC ::VBTransformWeightsAllSingleInt
    PUBLIC :: NFIRST,NLAST,RC_FIRST,RC_LAST
#ifdef GURU_INTERFACE_ENABLE
#ifndef OLD_CONVOLUTION
    PUBLIC ::SHIFT_INPUT
    PUBLIC ::GET_FILTER_BOUNDS,SET_FILTER_BOUNDS
#endif
#endif
CONTAINS
    SUBROUTINE VHTransformInit(s,px,py,f,l,lms,norms) !NOT THREAD SAFETY!
        REAL(RealParm2),INTENT(IN)::s
        INTEGER,INTENT(IN)::px,py
        INTEGER,INTENT(IN)::f,l
        REAL(RealParm2),INTENT(OUT)::lms(f:l)
        REAL(RealParm2),INTENT(OUT)::norms
        REAL(DP)::step,r,s1
        CALL InitializeConvolution(s,px,py,f,l,lms,norms)
        CALL SET_OUTPUT_FUNCS_INT2(MAX(px,py))
        CALL SET_OUTPUT_FUNCS_INT1(MAX(px,py))
    ENDSUBROUTINE

    SUBROUTINE VBTransformWeightsAllDoubleInt(nx,ny,hx,hy,px,py,Npx,Npy,WT)
        INTEGER,INTENT(IN)::nx,ny
        INTEGER,INTENT(IN)::px,py,Npx,Npy
        REAL(RealParm),INTENT(IN)::hx,hy
        REAL(RealParm),INTENT(OUT)::WT(IE_DXX:IE_D0,Npx*Npy,Nfirst:Nlast)
        TYPE (WORK_DATA_TYPE)::WDT
        PROCEDURE(COMPUTE_ALL_WEIGHTS),POINTER::WEIGHTS_CALCULATOR
        REAL(dp)::rho,phi,alpha,beta
        REAL(dp)::xq,yq,hxq,hyq
        REAL(RealParm)::rp(IE_DXX:IE_D0),w
        INTEGER::I,J    
        xq=nx*hx+hx/2.0_dp;
        yq=ny*hy+hy/2.0_dp;
        hxq=hx;
        hyq=hy;
        rho=SQRT(xq*xq+yq*yq);

        rp(IE_D0)=rho*rho*rho
        rp(IE_DX)=rho*rho
        rp(IE_DY)=rho*rho
        rp(IE_DXY)=rho
        rp(IE_DXX)=rho
        rp(IE_DYY)=rho
        WDT%Px=px
        WDT%Py=py
        WDT%PxMax=px
        WDT%PyMax=py
        WDT%Npx=Npx
        WDT%Npy=Npy
        WDT%Npxy=Npx*Npy

        CALL CALC_EXP_LT(LOG(rho)-lambda_shift,WDT)
        CALL  PrepareFuncMultipliersDoubleInt(nx,ny,hxq,hyq,WDT)
        WEIGHTS_CALCULATOR=>COMPUTE_ALL_WEIGHTS_DOUBLE_INT
        CALL CALCULATE_WEIGHTS(WDT,WEIGHTS_CALCULATOR,NFIRST,NLAST,WT)
        DO J=1,Npx*Npy
            DO I=NFIRST,NLAST
                WT(:,J,I)=WT(:,J,I)*rp/hx/hy
            ENDDO
        ENDDO
    END SUBROUTINE

    SUBROUTINE VBTransformWeightsAllSingleInt(nx,ny,hx,hy,x_shift,y_shift,px,py,WT)
        INTEGER,INTENT(IN)::nx,ny
        INTEGER,INTENT(IN)::px,py
        REAL(RealParm),INTENT(IN)::hx,hy,x_shift,y_shift
        REAL(RealParm),INTENT(OUT)::WT(IE_DXX:IE_D0,(px+1)*(py+1),RC_FIRST:RC_LAST)
        TYPE (WORK_DATA_TYPE)::WDT
        PROCEDURE(COMPUTE_ALL_WEIGHTS),POINTER::WEIGHTS_CALCULATOR
        REAL(dp)::rho,phi,alpha,beta,rmin
        REAL(dp)::xq,yq,hxq,hyq,sxq,syq
        REAL(RealParm)::rp(IE_DXX:IE_D0),w
        INTEGER::I,J    
        LOGICAL:: rt
        xq=nx*hx-(hx/2.0_dp-x_shift)
        yq=ny*hy-(hy/2.0_dp-y_shift)
        hxq=hx;
        hyq=hy;
        rho=SQRT(xq*xq+yq*yq)
        sxq=(-x_shift/hx+0.5_dp)
        syq=(-y_shift/hy+0.5_dp)
        rmin=SQRT(hx*hx+hy*hy)/4
        rt=.FALSE.
#ifdef change
        IF (rho<rmin) THEN
            rt=.TRUE.
            xq=nx*hx-(-x_shift)
            yq=ny*hy-(-y_shift)
            hxq=hx;
            hyq=hy;
            rho=SQRT(xq*xq+yq*yq)
            sxq=(-x_shift/hx)
            syq=(-y_shift/hy)
        ENDIF
#endif
        rp(IE_D0)=rho
        rp(IE_DX)=1.0_REALPARM
        rp(IE_DY)=1.0_REALPARM
        rp(IE_DXY)=1.0_REALPARM/rho
        rp(IE_DXX)=1.0_REALPARM/rho
        rp(IE_DYY)=1.0_REALPARM/rho

        WDT%Px=px
        WDT%Py=py
        WDT%Npx=px+1
        WDT%Npy=py+1
        WDT%Npxy=(px+1)*(py+1)
        WDT%PxMax=px
        WDT%PyMax=py

        CALL CALC_EXP_LT(LOG(rho)-lambda_shift,WDT)
        CALL  PrepareFuncMultipliersSingleInt(nx,ny,hxq,hyq,sxq,syq,rt,WDT)
        WEIGHTS_CALCULATOR=>COMPUTE_ALL_WEIGHTS_SINGLE_INT
        CALL CALCULATE_WEIGHTS(WDT,WEIGHTS_CALCULATOR,RC_FIRST,RC_LAST,WT)
        DO J=1,(px+1)*(py+1)
            DO I=RC_FIRST,RC_LAST
                WT(:,J,I)=WT(:,J,I)*rp
            ENDDO
        ENDDO
    END SUBROUTINE
    !---------------------------------------------------------------------------------!
    SUBROUTINE SET_OUTPUT_FUNCS_INT2(Np)
        INTEGER,INTENT(IN)::Np
        INTEGER::M
        M=((Np+1)*(Np+2))/2
        IF (ALLOCATED(OUTPUT_FUNCS_INT2)) DEALLOCATE(OUTPUT_FUNCS_INT2) 

        ALLOCATE(OUTPUT_FUNCS_INT2(0:M-1))
#include "function_pointers_double_int.F90"
    ENDSUBROUTINE

    SUBROUTINE SET_OUTPUT_FUNCS_INT1(Np)
        INTEGER,INTENT(IN)::Np
        IF (ALLOCATED(OUTPUT_FUNCS_INT1)) DEALLOCATE(OUTPUT_FUNCS_INT1) 
        ALLOCATE(OUTPUT_FUNCS_INT1(0:Np))
#include    "function_pointers_single_int.F90"
    ENDSUBROUTINE

#ifndef OLD_CONVOLUTION
    SUBROUTINE CALC_EXP_LT(s,WDT)
        REAL(dp),INTENT(IN)::s
        TYPE (WORK_DATA_TYPE),INTENT(INOUT)::WDT
        INTEGER::I
        REAL(dp)::y2,w,w2
        DO I=0,N-1
            w=YBASE(I+1)*EXP(s)
            w2=w*w
            WDT%explt(I)=w
            WDT%explt2(I)=w2
            WDT%explt3(I)=w*w2
        ENDDO
    END SUBROUTINE
#else
    SUBROUTINE CALC_EXP_LT(s,WDT)
        REAL(dp),INTENT(IN)::s
        TYPE (WORK_DATA_TYPE),INTENT(INOUT)::WDT
        INTEGER::I
        REAL(dp)::y2,w,w2
        DO I=0,N-1,2
            y2=(I+N2)*y_step+p+s
            w=EXP(y2)
            w2=w*w
            WDT%explt(I)=w
            WDT%explt2(I)=w2
            WDT%explt3(I)=w*w2
            y2=y2+y_step
            w=EXP(y2)
            w2=w*w
            WDT%explt(I+1)=w
            WDT%explt2(I+1)=w2
            WDT%explt3(I+1)=w2*w
        ENDDO
    END SUBROUTINE
#endif

    SUBROUTINE PrepareFuncMultipliersDoubleInt(nx,ny,dx,dy,WDT)
        INTEGER,INTENT(IN)::nx,ny
        REAL(dp),INTENT(IN)::dx,dy
        TYPE (WORK_DATA_TYPE),INTENT(INOUT)::WDT
        REAL(DP2)::alpha,alpha2,w,h(2),h2(2),fx(6),fy(6)
        REAL(DP2)::a(2,6),n2(2),m(2),h2n2(2),h2n(2),hn(2)
        INTEGER::I
        alpha=dy/dx
        alpha2=alpha*alpha
        m(1)=nx
        m(2)=ny
        n2=m*m
        w=sqrt((nx+0.5_dp2)*(nx+0.5_dp2)+alpha2*(ny+0.5_dp2)*(ny+0.5_dp2))
        WDT%lx=nx
        WDT%ly=ny
        fx=0
        fy=0
#ifndef OLD_CONVOLUTION
        WDT%LARGEST_INDEX=-FILTER_END
        WDT%SMALLEST_INDEX=MAX(N/2+NFIRST-FILTER_END,0,FILTER_BEGIN)
#else
        WDT%LARGEST_INDEX=N-1
        WDT%SMALLEST_INDEX=0
#endif
        DO I=0,N-1
            h(1)=WDT%explt(I)/w
            h(2)=h(1)*alpha
            h2=h*h
            h2n2=h2*n2
            h2n=h2*m
            hn=h*m
            a(:,1)=-(m-1)**2*h2/4.0_dp2
            a(:,2)=-(m+1)**2*h2/4.0_dp2
            a(:,3)=-h2n2/4.0_dp2
            a(:,4)=hn/2.0_dp2
            a(:,5)=(m-1)/2.0_dp2*h
            a(:,6)=(m+1)/2.0_dp2*h

            fx(1:3)=MEXP_ZERO(a(1,1:3),nx)
            fx(4:6)=MERF_ZERO(a(1,4:6),nx)

            fy(1:3)=MEXP_ZERO(a(2,1:3),ny)
            fy(4:6)=MERF_ZERO(a(2,4:6),ny)

            WDT%X(I)=h(1)
            WDT%XFUNCS(:,I)=fx

            WDT%Y(I)=h(2)
            WDT%YFUNCS(:,I)=fy
#ifndef OLD_CONVOLUTION
            IF ((MAX(MAXVAL(fx(1:3)),MAXVAL(fy(1:3))))<EPSILON(alpha)**2 ) THEN
                WDT%LARGEST_INDEX=MIN(I,FILTER_END)
                EXIT
            ENDIF
#endif
        ENDDO
#ifndef OLD_CONVOLUTION
        IF (WDT%LARGEST_INDEX<0) WDT%LARGEST_INDEX=FILTER_END
#endif
    ENDSUBROUTINE

    SUBROUTINE PrepareFuncMultipliersSingleInt(nx,ny,dx,dy,sx,sy,rt,WDT)
        INTEGER,INTENT(IN)::nx,ny
        REAL(dp),INTENT(IN)::dx,dy,sx,sy
        LOGICAL,INTENT(IN)::rt
        TYPE (WORK_DATA_TYPE),INTENT(INOUT)::WDT
        REAL(DP2)::alpha,alpha2,w,h(2),h2(2),fx(6),fy(6)
        REAL(DP2)::a(2,6),n2(2),m(2)
        REAL(DP2),DIMENSION(2)::h2s2,h2ns,h2s,h2n2,h2n,hs,hn,s,s2
        INTEGER::I
        alpha=dy/dx
        alpha2=alpha*alpha
        fx=0
        fy=0
        m(1)=nx
        m(2)=ny
        n2=m*m
        w=SQRT((nx-sx)*(nx-sx)+alpha2*(ny-sy)*(ny-sy))
        WDT%lx=nx
        WDT%ly=ny
        IF (rt) THEN
            WDT%sx=sx-nx+0.5
            WDT%sy=sy-ny+0.5
            s(1)=sx+0.5
            s(2)=sy+0.5
        ELSE
            WDT%sx=sx-nx
            WDT%sy=sy-ny
            s(1)=sx
            s(2)=sy
        ENDIF
        s2=s*s
#ifndef OLD_CONVOLUTION
        WDT%LARGEST_INDEX=-FILTER_END
        WDT%SMALLEST_INDEX=MAX(N/2+RC_FIRST-FILTER_END,0,FILTER_BEGIN)
#else
        WDT%LARGEST_INDEX=N-1
        WDT%SMALLEST_INDEX=0
#endif

        DO I=0,N-1
            h(1)=WDT%explt(I)/w
            h(2)=h(1)*alpha
            h2=h*h
            h2n2=h2*n2
            h2n=h2*m
            hn=h*m
            h2s2=h2*s2
            h2ns=h2*m*s
            h2s=h2*s

            a(:,1)=-(h2s2-2.0_dp*(h2ns+h2s-h2n)+h2+h2n2)/4.0_dp
            a(:,2)=-(h2s2-2.0_dp*h2ns+h2n2)/4.0_dp

            a(:,3)=h*(s-m)/2.0_dp
            a(:,4)=h*(s-m-1.0_dp)/2.0_dp

            fx(1:2)=EXP(a(1,1:2))
            fx(3:4)=MERF(a(1,3:4))
            fy(1:2)=EXP(a(2,1:2))

            fy(3:4)=MERF(a(2,3:4))


            WDT%X(I)=h(1)
            WDT%XFUNCS(1:4,I)=fx(1:4)

            WDT%Y(I)=h(2)
            WDT%YFUNCS(1:4,I)=fy(1:4)
#ifndef OLD_CONVOLUTION
            IF (MAX(MAXVAL(ABS(fx)),MAXVAL(ABS(fy)))<EPSILON(alpha)**2 ) THEN
                WDT%LARGEST_INDEX=MIN(I,FILTER_END)
                EXIT
            ENDIF
#endif
        ENDDO
#ifndef OLD_CONVOLUTION
        IF (WDT%LARGEST_INDEX<0) WDT%LARGEST_INDEX=FILTER_END
        WDT%LARGEST_INDEX=MIN(WDT%LARGEST_INDEX,N/2+RC_LAST-FILTER_BEGIN+1)
#endif
    ENDSUBROUTINE
#ifndef OLD_CONVOLUTION
    SUBROUTINE CALCULATE_WEIGHTS(WDT,COMPUTE,f,l,WT)
        TYPE (WORK_DATA_TYPE),INTENT(IN)::WDT
        PROCEDURE(COMPUTE_ALL_WEIGHTS),POINTER,INTENT(IN)::COMPUTE
        INTEGER,INTENT(IN)::f,l
        REAL(REALPARM2),INTENT(OUT)::WT(6,WDT%Npxy,f:l)
        REAL(DP2)::g(6,WDT%Npxy,0:N-1)
        INTEGER::I,J,Np,I1
        Np=WDT%Npxy
        CALL COMPUTE(WDT,g)
        WT=FINAL_CONVOLUTION(g,INPUT_FUNC,f,l,WDT%SMALLEST_INDEX,WDT%LARGEST_INDEX);
    END SUBROUTINE
#else
    SUBROUTINE CALCULATE_WEIGHTS(WDT,COMPUTE,f,l,WT)
        TYPE (WORK_DATA_TYPE),INTENT(IN)::WDT
        PROCEDURE(COMPUTE_ALL_WEIGHTS),POINTER,INTENT(IN)::COMPUTE
        INTEGER,INTENT(IN)::f,l
        REAL(REALPARM2),INTENT(OUT)::WT(6,WDT%Npxy,f:l)
        COMPLEX(DP2)::g11(6,WDT%Npxy,0:N-1)
        COMPLEX(DP2)::h(6,WDT%Npxy,0:N-1)
        REAL(DP2)::MH(6)
        INTEGER::I,J,Np,I1
        Np=WDT%Npxy
        CALL COMPUTE(WDT,g11)

        CALL FFT_16_MANY(g11,Np,W_fwd)
        DO J=0,N-1,2
            h(:,:,INDS(J))=g11(:,:,J)*f1(J)
            h(:,:,INDS(J+1))=-g11(:,:,J+1)*f1(J+1)
        ENDDO
        CALL FFT_16_MANY(h,Np,W_bwd)
        DO J=1,N,2
            h(:,:,J-1)=h(:,:,J-1)/N
            h(:,:,J)=-h(:,:,J)/N
        ENDDO

        DO I=1,Np
            MH=MAXVAL(ABS(h(:,I,f:l)),2)
            MH=MH*1e-12_DP2
            DO J=f,l
                DO I1=1,6
                    IF (ABS(h(I1,I,J))<MH(I1)) h(I1,I,J)=0e0_DP2
                ENDDO
            ENDDO
        ENDDO
        WT=REAL(h(:,:,f:l),KIND=REALPARM2);
    END SUBROUTINE
#endif

    !#define test

    !#define RM_FAR


#ifndef OLD_DOUBLE_INT
    SUBROUTINE COMPUTE_ALL_WEIGHTS_DOUBLE_INT(WDT,RES)
        TYPE(WORK_DATA_TYPE),INTENT(IN)::WDT
#ifndef OLD_CONVOLUTION
        REAL(DP2),INTENT(OUT)::RES(IE_DXX:IE_D0,0:WDT%Npxy-1,0:N-1)
#else
        COMPLEX(DP2),INTENT(OUT)::RES(IE_DXX:IE_D0,0:WDT%Npxy-1,0:N-1)
#endif
        REAL(DP)::XRES(3,3,0:N-1,0:WDT%Npx-1),YRES(3,3,0:N-1,0:WDT%Npy-1)
        REAL(DP)::R(IE_DXX:IE_D0,0:N-1) 
        INTEGER::I,Jx,Jy,Jxy
        INTEGER::Ix1,Ix2,Iy1,Iy2,xstart,ystart,xb,yb
        INTEGER::MaxPy,MaxPx
        MaxPx=WDT%Px
        MaxPy=WDT%Py
        Jxy=0
        Jy=0
        Jx=0

        DO Iy1=0,WDT%Py
            DO Iy2=0,MIN(Iy1,WDT%PyMax)
                CALL CALC_ALONG_ONE_DIRECTION(OUTPUT_FUNCS_INT2(Jy),&
                    &WDT%ly, WDT%Y, WDT%YFUNCS, WDT%SMALLEST_INDEX, WDT%LARGEST_INDEX,&
                    &YRES(:,:,:,Jy))
                Jy=Jy+1
            ENDDO
        ENDDO

        DO Ix1=0,WDT%Px
            DO Ix2=0,MIN(Ix1,WDT%PxMax)
                CALL CALC_ALONG_ONE_DIRECTION(OUTPUT_FUNCS_INT2(Jx),&
                    &WDT%lx,WDT%X,WDT%XFUNCS,WDT%SMALLEST_INDEX, WDT%LARGEST_INDEX,&
                    &XRES(:,:,:,Jx))
                Jx=Jx+1
            ENDDO
        ENDDO

        Jy=0
        Jx=0

        DO Iy1=0,WDT%Py
            DO Iy2=0,MIN(Iy1,WDT%PyMax)
                DO Ix1=0,WDT%Px
                    xb=MOD(Ix1,2)
                    DO Ix2=xb,MIN(Ix1,WDT%PxMax),2
                        Jx=Ix2+(Ix1*(Ix1+1))/2
                        CALL COMPUTE_CELL_INT2(WDT, &
                            &XRES(:,:,:,Jx), &
                            &YRES(:,:,:,Jy), R)
#ifndef OLD_CONVOLUTION
                        DO I=1,N
                            RES(:, Jxy, I-1)=R(:, I-1)
                        ENDDO
#else
                        DO I=1,N-1,2
                            RES(:,Jxy,INDS(I-1))=R(:,I-1)
                            RES(:,Jxy,INDS(I))=-R(:,I)
                        ENDDO
#endif
                        Jxy=Jxy+1
                    ENDDO
                ENDDO
                DO Ix1=1,WDT%Px
                    xb=MOD(Ix1+1,2)
                    DO Ix2=xb,MIN(Ix1,WDT%PxMax),2
                        Jx=Ix2+(Ix1*(Ix1+1))/2
                        CALL COMPUTE_CELL_INT2(WDT,&
                            &XRES(:,:,:,Jx),&
                            &YRES(:,:,:,Jy),R)
#ifndef OLD_CONVOLUTION
                        DO I=1,N
                            RES(:,Jxy,I-1)=R(:,I-1)
                        ENDDO
#else
                        DO I=1,N-1,2
                            RES(:,Jxy,INDS(I-1))=R(:,I-1)
                            RES(:,Jxy,INDS(I))=-R(:,I)
                        ENDDO
#endif
                        Jxy=Jxy+1
                    ENDDO
                ENDDO
                Jy=Jy+1
            ENDDO
        ENDDO

    ENDSUBROUTINE

#else
    SUBROUTINE COMPUTE_ALL_WEIGHTS_DOUBLE_INT(WDT,RES)
        TYPE(WORK_DATA_TYPE),INTENT(IN)::WDT
#ifndef OLD_CONVOLUTION
        REAL(DP2),INTENT(OUT)::RES(IE_DXX:IE_D0,0:WDT%Npxy-1,0:N-1)
#else
        COMPLEX(DP2),INTENT(OUT)::RES(IE_DXX:IE_D0,0:WDT%Npxy-1,0:N-1)
#endif
        REAL(DP)::XRES(3,3,0:N-1),YRES(3,3,0:N-1)
        REAL(DP)::R(IE_DXX:IE_D0,0:N-1) 
        INTEGER::I,Jx,Jy,Jxy
        INTEGER::Ix1,Ix2,Iy1,Iy2,xstart,ystart,xb,yb
        INTEGER::MaxPy,MaxPx
        Jxy=0
        Jy=0
        MaxPx=WDT%Px
        MaxPy=WDT%Py
#ifdef RM_FAR
        RES=0
        IF (WDT%ly>1) MaxPy=7
        IF (WDT%lx>1) MaxPx=7
#endif
        DO Iy1=0,WDT%Py
            DO Iy2=0,MIN(Iy1,WDT%PyMax)
#ifdef test
                IF ( Iy1==WDT%Py .AND. Iy2==Iy1) THEN
#endif

#ifdef RM_FAR              
                    IF (Iy1<=MaxPy .OR. Iy1<=MaxPy) THEN
#endif
                        CALL CALC_ALONG_ONE_DIRECTION(OUTPUT_FUNCS_INT2(Jy),WDT%ly,WDT%Y,WDT%YFUNCS,YRES)
#ifdef RM_FAR              
                    ELSE
                        YRES=0
                    ENDIF
#endif
#ifdef test
                    CALL PRINT_FUNC11(WDT%Y,YRES,Iy1,WDT%ly,WDT%lx)
                ENDIF
#endif
                DO Ix1=0,WDT%Px
                    xb=MOD(Ix1,2)
                    DO Ix2=xb,MIN(Ix1,WDT%PxMax),2
                        Jx=Ix2+(Ix1*(Ix1+1))/2
#ifdef test
                        IF ( Iy1==WDT%Py .AND. Iy2==Iy1) THEN
#endif
#ifdef RM_FAR              
                            IF (Ix1<=MaxPx .OR. Ix2<=MaxPx) THEN
#endif
                                CALL CALC_ALONG_ONE_DIRECTION(OUTPUT_FUNCS_INT2(Jx),WDT%lx,WDT%X,WDT%XFUNCS,XRES)
#ifdef RM_FAR              
                            ELSE
                                XRES=0
                            ENDIF
#endif
                            CALL COMPUTE_CELL_INT2(WDT,XRES,YRES,R)
#ifdef test
                        ENDIF
#endif
#ifndef OLD_CONVOLUTION
                        DO I=1,N
                            RES(:,Jxy,I-1)=R(:,I-1)
                        ENDDO
#else
                        DO I=1,N-1,2
                            RES(:,Jxy,INDS(I-1))=R(:,I-1)
                            RES(:,Jxy,INDS(I))=-R(:,I)
                        ENDDO
#endif
                        Jxy=Jxy+1
                    ENDDO
                ENDDO
                DO Ix1=1,WDT%Px
                    xb=MOD(Ix1+1,2)
                    DO Ix2=xb,MIN(Ix1,WDT%PxMax),2
                        Jx=Ix2+(Ix1*(Ix1+1))/2
#ifdef RM_FAR              
                        IF (Ix1<=MaxPx .OR. Ix2<=MaxPx) THEN
#endif
                            CALL CALC_ALONG_ONE_DIRECTION(OUTPUT_FUNCS_INT2(Jx),WDT%lx,WDT%X,WDT%XFUNCS,XRES)
#ifdef RM_FAR              
                        ELSE
                            XRES=0
                        ENDIF
#endif
                        CALL COMPUTE_CELL_INT2(WDT,XRES,YRES,R)
#ifndef OLD_CONVOLUTION
                        DO I=1,N
                            RES(:,Jxy,I-1)=R(:,I-1)
                        ENDDO
#else
                        DO I=1,N-1,2
                            RES(:,Jxy,INDS(I-1))=R(:,I-1)
                            RES(:,Jxy,INDS(I))=-R(:,I)
                        ENDDO
#endif
                        Jxy=Jxy+1
                    ENDDO
                ENDDO
                Jy=Jy+1
            ENDDO
        ENDDO
    ENDSUBROUTINE
#endif
    SUBROUTINE COMPUTE_ALL_WEIGHTS_SINGLE_INT(WDT,RES)
        TYPE(WORK_DATA_TYPE),INTENT(IN)::WDT
#ifndef OLD_CONVOLUTION
        REAL(DP2),INTENT(OUT)::RES(IE_DXX:IE_D0,0:WDT%Npxy-1,0:N-1)
#else
        COMPLEX(DP2),INTENT(OUT)::RES(IE_DXX:IE_D0,0:WDT%Npxy-1,0:N-1)
#endif
        REAL(DP)::XRES(3,3,0:N-1,0:WDT%Px),YRES(3,3,0:N-1,0:WDT%Py)
        REAL(DP)::R(IE_DXX:IE_D0,0:N-1) 
        INTEGER::I,Jx,Jy,Jxy
        Jxy=0
        YRES=0
        XRES=0
        DO Jy=0,WDT%Py
            CALL CALC_ALONG_ONE_DIRECTION(OUTPUT_FUNCS_INT1(Jy),WDT%ly,WDT%sy,WDT%Y,WDT%YFUNCS,&
                WDT%SMALLEST_INDEX, WDT%LARGEST_INDEX, YRES(:,:,:,Jy))
        ENDDO
        DO Jx=0,WDT%Px
            CALL CALC_ALONG_ONE_DIRECTION(OUTPUT_FUNCS_INT1(Jx),WDT%lx,WDT%sx,WDT%X,WDT%XFUNCS,&
                WDT%SMALLEST_INDEX, WDT%LARGEST_INDEX, XRES(:,:,:,Jx))
        ENDDO       
        DO Jy=0,WDT%Py
            DO Jx=0,WDT%Px
                CALL COMPUTE_CELL_INT1(WDT,XRES(:,:,:,Jx),YRES(:,:,:,Jy),R)
                !                CALL PRINT_FUNC4(WDT%explt,R,WDT%lx,WDT%ly,1,1,Jy,0)
#ifndef OLD_CONVOLUTION
                DO I=1,N
                    RES(:,Jxy,I-1)=R(:,I-1)
                ENDDO
#else
                DO I=1,N-1,2
                    RES(:,Jxy,INDS(I-1))=R(:,I-1)
                    RES(:,Jxy,INDS(I))=-R(:,I)
                ENDDO
#endif
                Jxy=Jxy+1
            ENDDO
        ENDDO
    ENDSUBROUTINE



    SUBROUTINE COMPUTE_CELL_INT2(WDT,XRES,YRES,RES)
        TYPE(WORK_DATA_TYPE),INTENT(IN)::WDT
        REAL(DP),INTENT(IN)::XRES(3,3,0:N-1),YRES(3,3,0:N-1)
        REAL(DP),INTENT(INOUT)::RES(IE_DXX:IE_D0,0:N-1) 
        REAL(DP)::XTMP(3,3),YTMP(3,3),w,e1,e2,e3
        INTEGER::I

        DO I=0,N-1
            XTMP=XRES(:,:,I)
            YTMP=YRES(:,:,I)
            e1=WDT%explt(I)*4.0_dp
            e2=WDT%explt2(I)*4.0_dp
            e3=WDT%explt3(I)*4.0_dp


            w=COMBINE_XY(XTMP,YTMP,D0,D0)
            RES(IE_D0,I)=w/e3

            w=COMBINE_XY(XTMP,YTMP,D1,D0)
            RES(IE_DX,I)=w/e2

            w=COMBINE_XY(XTMP,YTMP,D0,D1)
            RES(IE_DY,I)=w/e2

            w=COMBINE_XY(XTMP,YTMP,D1,D1)
            RES(IE_DXY,I)=w/e1

            w=COMBINE_XY(XTMP,YTMP,D2,D0)
            RES(IE_DXX,I)=w/e1

            w=COMBINE_XY(XTMP,YTMP,D0,D2)
            RES(IE_DYY,I)=w/e1
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE COMPUTE_CELL_INT1(WDT,XRES,YRES,RES)
        TYPE(WORK_DATA_TYPE),INTENT(IN)::WDT
        REAL(DP),INTENT(IN)::XRES(3,3,0:N-1),YRES(3,3,0:N-1)
        REAL(DP),INTENT(INOUT)::RES(IE_DXX:IE_D0,0:N-1) 
        REAL(DP)::XTMP(3,3),YTMP(3,3),w,e1,e2
        INTEGER::I
        DO I=0,N-1
            XTMP=XRES(:,:,I)
            YTMP=YRES(:,:,I)
            e1=WDT%explt(I)


            w=COMBINE_XY(XTMP,YTMP,D0,D0)
            RES(IE_D0,I)=w/e1/4.0_dp

            w=COMBINE_XY(XTMP,YTMP,D1,D0)
            RES(IE_DX,I)=w/4.0_dp

            w=COMBINE_XY(XTMP,YTMP,D0,D1)
            RES(IE_DY,I)=w/4.0_dp

            w=COMBINE_XY(XTMP,YTMP,D1,D1)
            RES(IE_DXY,I)=w*e1/4.0_dp

            w=COMBINE_XY(XTMP,YTMP,D2,D0)
            RES(IE_DXX,I)=w*e1/4.0_dp

            w=COMBINE_XY(XTMP,YTMP,D0,D2)
            RES(IE_DYY,I)=w*e1/4.0_dp
        ENDDO

    ENDSUBROUTINE


    FUNCTION COMBINE_XY(X,Y,DX,DY) RESULT(RES)
        REAL(DP),INTENT(IN)::X(1:3,D0:D2)
        REAL(DP),INTENT(IN)::Y(1:3,D0:D2)
        INTEGER,INTENT(IN)::DX,DY
        REAL(DP)::RES
        RES=X(1,DX)*Y(3,DY)+2.0_DP*X(2,DX)*Y(2,DY)+&
            &X(3,DX)*Y(1,DY)
    ENDFUNCTION

    SUBROUTINE CALC_ALONG_ONE_DIRECTION_INT2(CALC_FOR,l,X,FUNCS,N1,N2,RES)
        TYPE(OUTPUT_POINTERS_INT2),INTENT(IN)::CALC_FOR
        INTEGER,INTENT(IN)  :: l
        REAL(DP),INTENT(IN) :: X(0:N-1) 
        REAL(DP),INTENT(IN) :: FUNCS(6,0:N-1) 
        INTEGER, INTENT(IN) :: N1,N2
        REAL(DP),INTENT(INOUT)::RES(3,3,0:N-1) 
        REAL(DP)::R(0:N-1) 
        CALL CALC_FOR%F0(l,X,FUNCS,N1,N2,R) 
        RES(1,1,:)=R

        CALL CALC_FOR%F2(l,X,FUNCS,N1,N2,R) 
        RES(2,1,:)=R

        CALL CALC_FOR%F4(l,X,FUNCS,N1,N2,R) 
        RES(3,1,:)=R

        CALL CALC_FOR%D1F0(l,X,FUNCS,N1,N2,R) 
        RES(1,2,:)=R

        CALL CALC_FOR%D1F2(l,X,FUNCS,N1,N2,R) 
        RES(2,2,:)=R

        CALL CALC_FOR%D1F4(l,X,FUNCS,N1,N2,R) 
        RES(3,2,:)=R

        CALL CALC_FOR%D2F0(l,X,FUNCS,N1,N2,R) 
        RES(1,3,:)=R

        CALL CALC_FOR%D2F2(l,X,FUNCS,N1,N2,R) 
        RES(2,3,:)=R

        CALL CALC_FOR%D2F4(l,X,FUNCS,N1,N2,R) 
        RES(3,3,:)=R

    ENDSUBROUTINE

    SUBROUTINE CALC_ALONG_ONE_DIRECTION_INT1(CALC_FOR,l,s,X,FUNCS, N1,N2, RES)
        TYPE(OUTPUT_POINTERS_INT1),INTENT(IN)::CALC_FOR
        INTEGER,INTENT(IN)::l
        REAL(DP),INTENT(IN)::s 
        REAL(DP),INTENT(IN)::X(0:N-1) 
        REAL(DP),INTENT(IN)::FUNCS(6,0:N-1) 
        INTEGER, INTENT(IN) :: N1,N2
        REAL(DP),INTENT(INOUT)::RES(3,3,0:N-1) 
        REAL(DP)::R(0:N-1) 

        CALL CALC_FOR%F0(s,X,FUNCS,N1,N2,R) 
        RES(1,1,:)=R       
        CALL CALC_FOR%F2(s,X,FUNCS,N1,N2,R) 
        RES(2,1,:)=R       
        CALL CALC_FOR%F4(s,X,FUNCS,N1,N2,R) 
        RES(3,1,:)=R

        CALL CALC_FOR%D1F0(s,X,FUNCS,N1,N2,R) 
        RES(1,2,:)=R
        CALL CALC_FOR%D1F2(s,X,FUNCS,N1,N2,R) 
        RES(2,2,:)=R
        CALL CALC_FOR%D1F4(s,X,FUNCS,N1,N2,R) 
        RES(3,2,:)=R

        CALL CALC_FOR%D2F0(s,X,FUNCS,N1,N2,R) 
        RES(1,3,:)=R
        CALL CALC_FOR%D2F2(s,X,FUNCS,N1,N2,R) 
        RES(2,3,:)=R
        CALL CALC_FOR%D2F4(s,X,FUNCS,N1,N2,R) 
        RES(3,3,:)=R

    ENDSUBROUTINE


    FUNCTION  MERF(X) RESULT (RES)
        REAL(DP2),INTENT(IN)::X(:)
        REAL(DP2)::RES(SIZE(X))
        REAL(DP2)::MX
        REAL(DP2)::Y(SIZE(X)),R(SIZE(X))
        Y=X
        MX=MAXVAL(ABS(Y))
        IF (MX<THRESHOLD_MERF)     THEN
            R=ERF(Y)
        ELSEIF (MINVAL(Y)>0) THEN
            R=-ERFC(Y)
        ELSE
            R=ERFC(-Y)
        ENDIF
        RES=R
    ENDFUNCTION

    FUNCTION  MEXP_ZERO(X,l) RESULT (RES)
        REAL(DP2),INTENT(IN)::X(1:)
        INTEGER,INTENT(IN)::l
        REAL(DP2)::RES(SIZE(X))
        REAL(DP2)::Y(SIZE(X)),R(SIZE(X))
        INTEGER,PARAMETER::POS(-1:1)=(/2,3,1/)
        INTEGER::I
        Y=X
        R=EXP(Y)      
        IF (ABS(l)<2) R(POS(l))=1.0_DP2
        !R(1)=R(1)-R(3)
        !R(2)=R(2)-R(3)  
        !RES(1)=R(1)
        !RES(2)=R(2)
        !RES(3)=0.0_DP2
        RES=R
    ENDFUNCTION
    FUNCTION  MERF_ZERO(X,l) RESULT (RES)
        REAL(DP2),INTENT(IN)::X(1:)
        INTEGER,INTENT(IN)::l
        REAL(DP2)::RES(SIZE(X))
        REAL(DP2)::MX
        REAL(DP2)::Y(SIZE(X)),R(SIZE(X))
        INTEGER,PARAMETER::POS(-1:1)=(/3,1,2/)
        INTEGER::I
        Y=X
        MX=MAXVAL(ABS(Y))
        IF (MX<THRESHOLD_MERF)     THEN
            R=ERF(Y)
            !                 IF (ABS(l)<2)  R(POS(l))=0.0_QP
        ELSEIF (MINVAL(Y)>0) THEN
            R=-ERFC(Y)
            !                 IF (ABS(l)<2) R(POS(l))=-1.0_QP
        ELSE
            R=ERFC(-Y)
            !                 IF (ABS(l)<2) RES(POS(l))=1.0_QP
        ENDIF
        R(2)=R(2)-R(1)
        R(3)=R(3)-R(1)  
        RES(1)=0.0_DP2
        RES(2)=R(2)
        RES(3)=R(3)
    ENDFUNCTION
    !===================================================================================!
    SUBROUTINE PRINT_FUNC1(X,F,tag1,tag2)
        REAL(DP),INTENT(IN)::X(0:N-1),F(3,3,0:N-1) 
        INTEGER,INTENT(IN)::tag1,tag2
        INTEGER::FD,I
        CHARACTER(len=24)::fn
        FD=89
        WRITE (fn,"(I4.4, A, I4.4, A, I2.2)") tag1,"_",tag2,"_O_",DP
        OPEN(UNIT = fd,STATUS='replace',FILE='funcs_test_'//trim(fn)//'.dat')
        DO I=0,N-1
            WRITE (UNIT =fd,FMT="(10ES20.10E4)") X(I),  F(:,:,I)
        ENDDO
        CLOSE(FD)
    ENDSUBROUTINE

    SUBROUTINE PRINT_FUNC11(X,F,tag1,ly,lx)
        REAL(DP),INTENT(IN)::X(0:N-1),F(3,3,0:N-1) 
        INTEGER,INTENT(IN)::tag1,ly,lx
        INTEGER::FD,I
        CHARACTER(len=24)::fn
        FD=89
        WRITE (fn,"(I4.4, A, I4.4, A, I2.2)") tag1,"_",ly,"_",lx
        OPEN(UNIT = fd,STATUS='replace',FILE='funcs_test_'//trim(fn)//'.dat')
        DO I=0,N-1
            WRITE (UNIT =fd,FMT="(10ES20.10E4)") X(I),  F(:,:,I)
        ENDDO
        CLOSE(FD)
    ENDSUBROUTINE
    SUBROUTINE PRINT_FUNC(X,F,tag1,tag2)
        REAL(DP),INTENT(IN)::X(0:N-1),F(IE_DXX:IE_D0,0:N-1) 
        INTEGER,INTENT(IN)::tag1,tag2
        INTEGER::FD,I
        CHARACTER(len=24)::fn
        FD=89
        WRITE (fn,"(I4.4, A, I4.4, A, I2.2)") tag1,"_",tag2,"_O_",DP
        OPEN(UNIT = fd,STATUS='replace',FILE='funcs_test_'//trim(fn)//'.dat')
        DO I=0,N-1
            WRITE (UNIT =fd,FMT="(7ES20.10E4)") X(I),  F(:,I)
        ENDDO
        CLOSE(FD)
    ENDSUBROUTINE

    SUBROUTINE PRINT_FUNC41(X,F,Jx,Jy,Ix1,Ix2,Iy1,Iy2)
        REAL(DP),INTENT(IN)::X(0:N-1),F(IE_DXX:IE_D0,0:N-1) 
        INTEGER,INTENT(IN)::Jx,Jy
        INTEGER,INTENT(IN)::Ix1,Ix2,Iy1,Iy2
        INTEGER::FD,I
        CHARACTER(len=24)::fn
        FD=89
        WRITE (fn,"(I4.4, A, I4.4, A, I1.1,A,I1.1,A,I1.1,A,I1.1,A)") Jx,"_",Jy,"_P_",&
            &Ix1,"_",Ix2,"_",Iy1,"_",Iy2,"_Q"
        OPEN(UNIT = fd,STATUS='replace',FILE='funcs_test_'//trim(fn)//'.dat')
        DO I=0,N-1
            WRITE (UNIT =fd,FMT="(7ES20.10E4)") X(I),  F(:,I)
        ENDDO
        CLOSE(FD)
    ENDSUBROUTINE

    SUBROUTINE PRINT_FUNC4(X,F,Jx,Jy,Ix1,Ix2,Iy1,Iy2)
        REAL(DP),INTENT(IN)::X(0:N-1),F(IE_DXX:IE_D0,0:N-1) 
        INTEGER,INTENT(IN)::Jx,Jy
        INTEGER,INTENT(IN)::Ix1,Ix2,Iy1,Iy2
        INTEGER::FD,I
        CHARACTER(len=24)::fn
        FD=89
        IF ((Jx==0).AND.(Jy==64)) THEN
            WRITE (fn,"(I4.4, A, I4.4, A, I1.1,A,I1.1,A,I1.1,A,I1.1,A)") Jx,"_",Jy,"_P_",&
                &Ix1,"_",Ix2,"_",Iy1,"_",Iy2,"_Q"
            OPEN(UNIT = fd,STATUS='replace',FILE='funcs_test_'//trim(fn)//'.dat')
            DO I=0,N-1
                WRITE (UNIT =fd,FMT="(7ES20.10E4)") X(I),  F(:,I)
            ENDDO
            CLOSE(FD)
        ENDIF
    ENDSUBROUTINE
ENDMODULE
