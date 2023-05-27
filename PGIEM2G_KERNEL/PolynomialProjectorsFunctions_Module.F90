MODULE PROJECTION_FUNCTIONS_MODULE 
 USE CONST_MODULE,DP=>REALPARM  
IMPLICIT NONE  
PRIVATE 
INTERFACE 
	FUNCTION CoeffFunc(p,s) RESULT(R) 
		IMPORT DP 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
	ENDFUNCTION 
ENDINTERFACE  

	TYPE ProjectionCoeff_ARRAY 
		PROCEDURE(CoeffFunc), NOPASS,POINTER:: P 
	ENDTYPE  

	TYPE(ProjectionCoeff_ARRAY)::ProjectionCoeff(0:15,0:15) 

PUBLIC:: ProjectionCoeff 
PUBLIC:: INITILIZE_PROJECTORS 

CONTAINS  
	SUBROUTINE INITILIZE_PROJECTORS() 
		ProjectionCoeff(0,0)%P=>ProjectionCoeff_0_To_0 
		ProjectionCoeff(1,0)%P=>ProjectionCoeff_1_To_0 
		ProjectionCoeff(2,0)%P=>ProjectionCoeff_2_To_0 
		ProjectionCoeff(3,0)%P=>ProjectionCoeff_3_To_0 
		ProjectionCoeff(4,0)%P=>ProjectionCoeff_4_To_0 
		ProjectionCoeff(5,0)%P=>ProjectionCoeff_5_To_0 
		ProjectionCoeff(6,0)%P=>ProjectionCoeff_6_To_0 
		ProjectionCoeff(7,0)%P=>ProjectionCoeff_7_To_0 
		ProjectionCoeff(8,0)%P=>ProjectionCoeff_8_To_0 
		ProjectionCoeff(9,0)%P=>ProjectionCoeff_9_To_0 
		ProjectionCoeff(10,0)%P=>ProjectionCoeff_10_To_0 
		ProjectionCoeff(11,0)%P=>ProjectionCoeff_11_To_0 
		ProjectionCoeff(12,0)%P=>ProjectionCoeff_12_To_0 
		ProjectionCoeff(13,0)%P=>ProjectionCoeff_13_To_0 
		ProjectionCoeff(14,0)%P=>ProjectionCoeff_14_To_0 
		ProjectionCoeff(15,0)%P=>ProjectionCoeff_15_To_0 
		ProjectionCoeff(0,1)%P=>ProjectionCoeff_0_To_1 
		ProjectionCoeff(1,1)%P=>ProjectionCoeff_1_To_1 
		ProjectionCoeff(2,1)%P=>ProjectionCoeff_2_To_1 
		ProjectionCoeff(3,1)%P=>ProjectionCoeff_3_To_1 
		ProjectionCoeff(4,1)%P=>ProjectionCoeff_4_To_1 
		ProjectionCoeff(5,1)%P=>ProjectionCoeff_5_To_1 
		ProjectionCoeff(6,1)%P=>ProjectionCoeff_6_To_1 
		ProjectionCoeff(7,1)%P=>ProjectionCoeff_7_To_1 
		ProjectionCoeff(8,1)%P=>ProjectionCoeff_8_To_1 
		ProjectionCoeff(9,1)%P=>ProjectionCoeff_9_To_1 
		ProjectionCoeff(10,1)%P=>ProjectionCoeff_10_To_1 
		ProjectionCoeff(11,1)%P=>ProjectionCoeff_11_To_1 
		ProjectionCoeff(12,1)%P=>ProjectionCoeff_12_To_1 
		ProjectionCoeff(13,1)%P=>ProjectionCoeff_13_To_1 
		ProjectionCoeff(14,1)%P=>ProjectionCoeff_14_To_1 
		ProjectionCoeff(15,1)%P=>ProjectionCoeff_15_To_1 
		ProjectionCoeff(0,2)%P=>ProjectionCoeff_0_To_2 
		ProjectionCoeff(1,2)%P=>ProjectionCoeff_1_To_2 
		ProjectionCoeff(2,2)%P=>ProjectionCoeff_2_To_2 
		ProjectionCoeff(3,2)%P=>ProjectionCoeff_3_To_2 
		ProjectionCoeff(4,2)%P=>ProjectionCoeff_4_To_2 
		ProjectionCoeff(5,2)%P=>ProjectionCoeff_5_To_2 
		ProjectionCoeff(6,2)%P=>ProjectionCoeff_6_To_2 
		ProjectionCoeff(7,2)%P=>ProjectionCoeff_7_To_2 
		ProjectionCoeff(8,2)%P=>ProjectionCoeff_8_To_2 
		ProjectionCoeff(9,2)%P=>ProjectionCoeff_9_To_2 
		ProjectionCoeff(10,2)%P=>ProjectionCoeff_10_To_2 
		ProjectionCoeff(11,2)%P=>ProjectionCoeff_11_To_2 
		ProjectionCoeff(12,2)%P=>ProjectionCoeff_12_To_2 
		ProjectionCoeff(13,2)%P=>ProjectionCoeff_13_To_2 
		ProjectionCoeff(14,2)%P=>ProjectionCoeff_14_To_2 
		ProjectionCoeff(15,2)%P=>ProjectionCoeff_15_To_2 
		ProjectionCoeff(0,3)%P=>ProjectionCoeff_0_To_3 
		ProjectionCoeff(1,3)%P=>ProjectionCoeff_1_To_3 
		ProjectionCoeff(2,3)%P=>ProjectionCoeff_2_To_3 
		ProjectionCoeff(3,3)%P=>ProjectionCoeff_3_To_3 
		ProjectionCoeff(4,3)%P=>ProjectionCoeff_4_To_3 
		ProjectionCoeff(5,3)%P=>ProjectionCoeff_5_To_3 
		ProjectionCoeff(6,3)%P=>ProjectionCoeff_6_To_3 
		ProjectionCoeff(7,3)%P=>ProjectionCoeff_7_To_3 
		ProjectionCoeff(8,3)%P=>ProjectionCoeff_8_To_3 
		ProjectionCoeff(9,3)%P=>ProjectionCoeff_9_To_3 
		ProjectionCoeff(10,3)%P=>ProjectionCoeff_10_To_3 
		ProjectionCoeff(11,3)%P=>ProjectionCoeff_11_To_3 
		ProjectionCoeff(12,3)%P=>ProjectionCoeff_12_To_3 
		ProjectionCoeff(13,3)%P=>ProjectionCoeff_13_To_3 
		ProjectionCoeff(14,3)%P=>ProjectionCoeff_14_To_3 
		ProjectionCoeff(15,3)%P=>ProjectionCoeff_15_To_3 
		ProjectionCoeff(0,4)%P=>ProjectionCoeff_0_To_4 
		ProjectionCoeff(1,4)%P=>ProjectionCoeff_1_To_4 
		ProjectionCoeff(2,4)%P=>ProjectionCoeff_2_To_4 
		ProjectionCoeff(3,4)%P=>ProjectionCoeff_3_To_4 
		ProjectionCoeff(4,4)%P=>ProjectionCoeff_4_To_4 
		ProjectionCoeff(5,4)%P=>ProjectionCoeff_5_To_4 
		ProjectionCoeff(6,4)%P=>ProjectionCoeff_6_To_4 
		ProjectionCoeff(7,4)%P=>ProjectionCoeff_7_To_4 
		ProjectionCoeff(8,4)%P=>ProjectionCoeff_8_To_4 
		ProjectionCoeff(9,4)%P=>ProjectionCoeff_9_To_4 
		ProjectionCoeff(10,4)%P=>ProjectionCoeff_10_To_4 
		ProjectionCoeff(11,4)%P=>ProjectionCoeff_11_To_4 
		ProjectionCoeff(12,4)%P=>ProjectionCoeff_12_To_4 
		ProjectionCoeff(13,4)%P=>ProjectionCoeff_13_To_4 
		ProjectionCoeff(14,4)%P=>ProjectionCoeff_14_To_4 
		ProjectionCoeff(15,4)%P=>ProjectionCoeff_15_To_4 
		ProjectionCoeff(0,5)%P=>ProjectionCoeff_0_To_5 
		ProjectionCoeff(1,5)%P=>ProjectionCoeff_1_To_5 
		ProjectionCoeff(2,5)%P=>ProjectionCoeff_2_To_5 
		ProjectionCoeff(3,5)%P=>ProjectionCoeff_3_To_5 
		ProjectionCoeff(4,5)%P=>ProjectionCoeff_4_To_5 
		ProjectionCoeff(5,5)%P=>ProjectionCoeff_5_To_5 
		ProjectionCoeff(6,5)%P=>ProjectionCoeff_6_To_5 
		ProjectionCoeff(7,5)%P=>ProjectionCoeff_7_To_5 
		ProjectionCoeff(8,5)%P=>ProjectionCoeff_8_To_5 
		ProjectionCoeff(9,5)%P=>ProjectionCoeff_9_To_5 
		ProjectionCoeff(10,5)%P=>ProjectionCoeff_10_To_5 
		ProjectionCoeff(11,5)%P=>ProjectionCoeff_11_To_5 
		ProjectionCoeff(12,5)%P=>ProjectionCoeff_12_To_5 
		ProjectionCoeff(13,5)%P=>ProjectionCoeff_13_To_5 
		ProjectionCoeff(14,5)%P=>ProjectionCoeff_14_To_5 
		ProjectionCoeff(15,5)%P=>ProjectionCoeff_15_To_5 
		ProjectionCoeff(0,6)%P=>ProjectionCoeff_0_To_6 
		ProjectionCoeff(1,6)%P=>ProjectionCoeff_1_To_6 
		ProjectionCoeff(2,6)%P=>ProjectionCoeff_2_To_6 
		ProjectionCoeff(3,6)%P=>ProjectionCoeff_3_To_6 
		ProjectionCoeff(4,6)%P=>ProjectionCoeff_4_To_6 
		ProjectionCoeff(5,6)%P=>ProjectionCoeff_5_To_6 
		ProjectionCoeff(6,6)%P=>ProjectionCoeff_6_To_6 
		ProjectionCoeff(7,6)%P=>ProjectionCoeff_7_To_6 
		ProjectionCoeff(8,6)%P=>ProjectionCoeff_8_To_6 
		ProjectionCoeff(9,6)%P=>ProjectionCoeff_9_To_6 
		ProjectionCoeff(10,6)%P=>ProjectionCoeff_10_To_6 
		ProjectionCoeff(11,6)%P=>ProjectionCoeff_11_To_6 
		ProjectionCoeff(12,6)%P=>ProjectionCoeff_12_To_6 
		ProjectionCoeff(13,6)%P=>ProjectionCoeff_13_To_6 
		ProjectionCoeff(14,6)%P=>ProjectionCoeff_14_To_6 
		ProjectionCoeff(15,6)%P=>ProjectionCoeff_15_To_6 
		ProjectionCoeff(0,7)%P=>ProjectionCoeff_0_To_7 
		ProjectionCoeff(1,7)%P=>ProjectionCoeff_1_To_7 
		ProjectionCoeff(2,7)%P=>ProjectionCoeff_2_To_7 
		ProjectionCoeff(3,7)%P=>ProjectionCoeff_3_To_7 
		ProjectionCoeff(4,7)%P=>ProjectionCoeff_4_To_7 
		ProjectionCoeff(5,7)%P=>ProjectionCoeff_5_To_7 
		ProjectionCoeff(6,7)%P=>ProjectionCoeff_6_To_7 
		ProjectionCoeff(7,7)%P=>ProjectionCoeff_7_To_7 
		ProjectionCoeff(8,7)%P=>ProjectionCoeff_8_To_7 
		ProjectionCoeff(9,7)%P=>ProjectionCoeff_9_To_7 
		ProjectionCoeff(10,7)%P=>ProjectionCoeff_10_To_7 
		ProjectionCoeff(11,7)%P=>ProjectionCoeff_11_To_7 
		ProjectionCoeff(12,7)%P=>ProjectionCoeff_12_To_7 
		ProjectionCoeff(13,7)%P=>ProjectionCoeff_13_To_7 
		ProjectionCoeff(14,7)%P=>ProjectionCoeff_14_To_7 
		ProjectionCoeff(15,7)%P=>ProjectionCoeff_15_To_7 
		ProjectionCoeff(0,8)%P=>ProjectionCoeff_0_To_8 
		ProjectionCoeff(1,8)%P=>ProjectionCoeff_1_To_8 
		ProjectionCoeff(2,8)%P=>ProjectionCoeff_2_To_8 
		ProjectionCoeff(3,8)%P=>ProjectionCoeff_3_To_8 
		ProjectionCoeff(4,8)%P=>ProjectionCoeff_4_To_8 
		ProjectionCoeff(5,8)%P=>ProjectionCoeff_5_To_8 
		ProjectionCoeff(6,8)%P=>ProjectionCoeff_6_To_8 
		ProjectionCoeff(7,8)%P=>ProjectionCoeff_7_To_8 
		ProjectionCoeff(8,8)%P=>ProjectionCoeff_8_To_8 
		ProjectionCoeff(9,8)%P=>ProjectionCoeff_9_To_8 
		ProjectionCoeff(10,8)%P=>ProjectionCoeff_10_To_8 
		ProjectionCoeff(11,8)%P=>ProjectionCoeff_11_To_8 
		ProjectionCoeff(12,8)%P=>ProjectionCoeff_12_To_8 
		ProjectionCoeff(13,8)%P=>ProjectionCoeff_13_To_8 
		ProjectionCoeff(14,8)%P=>ProjectionCoeff_14_To_8 
		ProjectionCoeff(15,8)%P=>ProjectionCoeff_15_To_8 
		ProjectionCoeff(0,9)%P=>ProjectionCoeff_0_To_9 
		ProjectionCoeff(1,9)%P=>ProjectionCoeff_1_To_9 
		ProjectionCoeff(2,9)%P=>ProjectionCoeff_2_To_9 
		ProjectionCoeff(3,9)%P=>ProjectionCoeff_3_To_9 
		ProjectionCoeff(4,9)%P=>ProjectionCoeff_4_To_9 
		ProjectionCoeff(5,9)%P=>ProjectionCoeff_5_To_9 
		ProjectionCoeff(6,9)%P=>ProjectionCoeff_6_To_9 
		ProjectionCoeff(7,9)%P=>ProjectionCoeff_7_To_9 
		ProjectionCoeff(8,9)%P=>ProjectionCoeff_8_To_9 
		ProjectionCoeff(9,9)%P=>ProjectionCoeff_9_To_9 
		ProjectionCoeff(10,9)%P=>ProjectionCoeff_10_To_9 
		ProjectionCoeff(11,9)%P=>ProjectionCoeff_11_To_9 
		ProjectionCoeff(12,9)%P=>ProjectionCoeff_12_To_9 
		ProjectionCoeff(13,9)%P=>ProjectionCoeff_13_To_9 
		ProjectionCoeff(14,9)%P=>ProjectionCoeff_14_To_9 
		ProjectionCoeff(15,9)%P=>ProjectionCoeff_15_To_9 
		ProjectionCoeff(0,10)%P=>ProjectionCoeff_0_To_10 
		ProjectionCoeff(1,10)%P=>ProjectionCoeff_1_To_10 
		ProjectionCoeff(2,10)%P=>ProjectionCoeff_2_To_10 
		ProjectionCoeff(3,10)%P=>ProjectionCoeff_3_To_10 
		ProjectionCoeff(4,10)%P=>ProjectionCoeff_4_To_10 
		ProjectionCoeff(5,10)%P=>ProjectionCoeff_5_To_10 
		ProjectionCoeff(6,10)%P=>ProjectionCoeff_6_To_10 
		ProjectionCoeff(7,10)%P=>ProjectionCoeff_7_To_10 
		ProjectionCoeff(8,10)%P=>ProjectionCoeff_8_To_10 
		ProjectionCoeff(9,10)%P=>ProjectionCoeff_9_To_10 
		ProjectionCoeff(10,10)%P=>ProjectionCoeff_10_To_10 
		ProjectionCoeff(11,10)%P=>ProjectionCoeff_11_To_10 
		ProjectionCoeff(12,10)%P=>ProjectionCoeff_12_To_10 
		ProjectionCoeff(13,10)%P=>ProjectionCoeff_13_To_10 
		ProjectionCoeff(14,10)%P=>ProjectionCoeff_14_To_10 
		ProjectionCoeff(15,10)%P=>ProjectionCoeff_15_To_10 
		ProjectionCoeff(0,11)%P=>ProjectionCoeff_0_To_11 
		ProjectionCoeff(1,11)%P=>ProjectionCoeff_1_To_11 
		ProjectionCoeff(2,11)%P=>ProjectionCoeff_2_To_11 
		ProjectionCoeff(3,11)%P=>ProjectionCoeff_3_To_11 
		ProjectionCoeff(4,11)%P=>ProjectionCoeff_4_To_11 
		ProjectionCoeff(5,11)%P=>ProjectionCoeff_5_To_11 
		ProjectionCoeff(6,11)%P=>ProjectionCoeff_6_To_11 
		ProjectionCoeff(7,11)%P=>ProjectionCoeff_7_To_11 
		ProjectionCoeff(8,11)%P=>ProjectionCoeff_8_To_11 
		ProjectionCoeff(9,11)%P=>ProjectionCoeff_9_To_11 
		ProjectionCoeff(10,11)%P=>ProjectionCoeff_10_To_11 
		ProjectionCoeff(11,11)%P=>ProjectionCoeff_11_To_11 
		ProjectionCoeff(12,11)%P=>ProjectionCoeff_12_To_11 
		ProjectionCoeff(13,11)%P=>ProjectionCoeff_13_To_11 
		ProjectionCoeff(14,11)%P=>ProjectionCoeff_14_To_11 
		ProjectionCoeff(15,11)%P=>ProjectionCoeff_15_To_11 
		ProjectionCoeff(0,12)%P=>ProjectionCoeff_0_To_12 
		ProjectionCoeff(1,12)%P=>ProjectionCoeff_1_To_12 
		ProjectionCoeff(2,12)%P=>ProjectionCoeff_2_To_12 
		ProjectionCoeff(3,12)%P=>ProjectionCoeff_3_To_12 
		ProjectionCoeff(4,12)%P=>ProjectionCoeff_4_To_12 
		ProjectionCoeff(5,12)%P=>ProjectionCoeff_5_To_12 
		ProjectionCoeff(6,12)%P=>ProjectionCoeff_6_To_12 
		ProjectionCoeff(7,12)%P=>ProjectionCoeff_7_To_12 
		ProjectionCoeff(8,12)%P=>ProjectionCoeff_8_To_12 
		ProjectionCoeff(9,12)%P=>ProjectionCoeff_9_To_12 
		ProjectionCoeff(10,12)%P=>ProjectionCoeff_10_To_12 
		ProjectionCoeff(11,12)%P=>ProjectionCoeff_11_To_12 
		ProjectionCoeff(12,12)%P=>ProjectionCoeff_12_To_12 
		ProjectionCoeff(13,12)%P=>ProjectionCoeff_13_To_12 
		ProjectionCoeff(14,12)%P=>ProjectionCoeff_14_To_12 
		ProjectionCoeff(15,12)%P=>ProjectionCoeff_15_To_12 
		ProjectionCoeff(0,13)%P=>ProjectionCoeff_0_To_13 
		ProjectionCoeff(1,13)%P=>ProjectionCoeff_1_To_13 
		ProjectionCoeff(2,13)%P=>ProjectionCoeff_2_To_13 
		ProjectionCoeff(3,13)%P=>ProjectionCoeff_3_To_13 
		ProjectionCoeff(4,13)%P=>ProjectionCoeff_4_To_13 
		ProjectionCoeff(5,13)%P=>ProjectionCoeff_5_To_13 
		ProjectionCoeff(6,13)%P=>ProjectionCoeff_6_To_13 
		ProjectionCoeff(7,13)%P=>ProjectionCoeff_7_To_13 
		ProjectionCoeff(8,13)%P=>ProjectionCoeff_8_To_13 
		ProjectionCoeff(9,13)%P=>ProjectionCoeff_9_To_13 
		ProjectionCoeff(10,13)%P=>ProjectionCoeff_10_To_13 
		ProjectionCoeff(11,13)%P=>ProjectionCoeff_11_To_13 
		ProjectionCoeff(12,13)%P=>ProjectionCoeff_12_To_13 
		ProjectionCoeff(13,13)%P=>ProjectionCoeff_13_To_13 
		ProjectionCoeff(14,13)%P=>ProjectionCoeff_14_To_13 
		ProjectionCoeff(15,13)%P=>ProjectionCoeff_15_To_13 
		ProjectionCoeff(0,14)%P=>ProjectionCoeff_0_To_14 
		ProjectionCoeff(1,14)%P=>ProjectionCoeff_1_To_14 
		ProjectionCoeff(2,14)%P=>ProjectionCoeff_2_To_14 
		ProjectionCoeff(3,14)%P=>ProjectionCoeff_3_To_14 
		ProjectionCoeff(4,14)%P=>ProjectionCoeff_4_To_14 
		ProjectionCoeff(5,14)%P=>ProjectionCoeff_5_To_14 
		ProjectionCoeff(6,14)%P=>ProjectionCoeff_6_To_14 
		ProjectionCoeff(7,14)%P=>ProjectionCoeff_7_To_14 
		ProjectionCoeff(8,14)%P=>ProjectionCoeff_8_To_14 
		ProjectionCoeff(9,14)%P=>ProjectionCoeff_9_To_14 
		ProjectionCoeff(10,14)%P=>ProjectionCoeff_10_To_14 
		ProjectionCoeff(11,14)%P=>ProjectionCoeff_11_To_14 
		ProjectionCoeff(12,14)%P=>ProjectionCoeff_12_To_14 
		ProjectionCoeff(13,14)%P=>ProjectionCoeff_13_To_14 
		ProjectionCoeff(14,14)%P=>ProjectionCoeff_14_To_14 
		ProjectionCoeff(15,14)%P=>ProjectionCoeff_15_To_14 
		ProjectionCoeff(0,15)%P=>ProjectionCoeff_0_To_15 
		ProjectionCoeff(1,15)%P=>ProjectionCoeff_1_To_15 
		ProjectionCoeff(2,15)%P=>ProjectionCoeff_2_To_15 
		ProjectionCoeff(3,15)%P=>ProjectionCoeff_3_To_15 
		ProjectionCoeff(4,15)%P=>ProjectionCoeff_4_To_15 
		ProjectionCoeff(5,15)%P=>ProjectionCoeff_5_To_15 
		ProjectionCoeff(6,15)%P=>ProjectionCoeff_6_To_15 
		ProjectionCoeff(7,15)%P=>ProjectionCoeff_7_To_15 
		ProjectionCoeff(8,15)%P=>ProjectionCoeff_8_To_15 
		ProjectionCoeff(9,15)%P=>ProjectionCoeff_9_To_15 
		ProjectionCoeff(10,15)%P=>ProjectionCoeff_10_To_15 
		ProjectionCoeff(11,15)%P=>ProjectionCoeff_11_To_15 
		ProjectionCoeff(12,15)%P=>ProjectionCoeff_12_To_15 
		ProjectionCoeff(13,15)%P=>ProjectionCoeff_13_To_15 
		ProjectionCoeff(14,15)%P=>ProjectionCoeff_14_To_15 
		ProjectionCoeff(15,15)%P=>ProjectionCoeff_15_To_15 
	ENDSUBROUTINE 

	FUNCTION ProjectionCoeff_0_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_0(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(6.E+0_DP*s+3.E+0_DP)-3.E+0_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_1(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(s*(3.E+1_DP*s+3.E+1_DP)+1.E+1_DP)-3.E+1_DP*s-1.5&
&E+1_DP)+5.E+0_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(1.E+1_DP*s+5.E+0_DP)-5.E+0_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_2(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(s*(s*(1.3999999999999999E+2_DP*s+2.1000000000000&
&002E+2_DP)+1.3999999999999999E+2_DP)+3.5E+1_DP)+s*((-2.1000000&
&000000002E+2_DP*s)-2.1000000000000002E+2_DP)-7.E+1_DP)+8.40000&
&0000000001E+1_DP*s+4.2000000000000004E+1_DP)-7.E+0_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(s*(7.E+1_DP*s+7.E+1_DP)+2.1000000000000002E+1_DP&
&)-7.E+1_DP*s-3.5E+1_DP)+1.3999999999999999E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(1.3999999999999999E+1_DP*s+7.E+0_DP)-7.E+0_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_3(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(s*(s*(s*(6.3E+2_DP*s+1.26E+3_DP)+1.26E+3_DP&
&)+6.3E+2_DP)+1.26E+2_DP)+s*(s*((-1.26E+3_DP*s)-1.89E+3_DP)-1.&
&26E+3_DP)-3.15E+2_DP)+s*(8.1E+2_DP*s+8.1E+2_DP)+2.7E+2_DP)-1&
&.8E+2_DP*s-9.E+1_DP)+9.E+0_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(s*(s*(4.2E+2_DP*s+6.3E+2_DP)+3.7799999999999&
&995E+2_DP)+8.400000000000001E+1_DP)+s*((-6.3E+2_DP*s)-6.3E+2_DP&
&)-1.89E+2_DP)+2.7E+2_DP*s+1.35E+2_DP)-3.E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(s*(1.26E+2_DP*s+1.26E+2_DP)+3.6E+1_DP)-1.26E+2&
&_DP*s-6.3E+1_DP)+2.7E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(1.8E+1_DP*s+9.E+0_DP)-9.E+0_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_4(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(2.772E+3_DP*s+6.93E+3_DP)+9.2&
&4E+3_DP)+6.93E+3_DP)+2.772E+3_DP)+4.62E+2_DP)+s*(s*(s*((-6.93&
&E+3_DP*s)-1.386E+4_DP)-1.386E+4_DP)-6.93E+3_DP)-1.386E+3_DP)&
&+s*(s*(6.16E+3_DP*s+9.24E+3_DP)+6.16E+3_DP)+1.54E+3_DP)+s*((-&
&2.31E+3_DP*s)-2.31E+3_DP)-7.7E+2_DP)+3.3E+2_DP*s+1.6499999999&
&999998E+2_DP)-1.1000000000000001E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(p*(s*(s*(s*(2.31E+3_DP*s+4.62E+3_DP)+4.158E+&
&3_DP)+1.8480000000000002E+3_DP)+3.3E+2_DP)+s*(s*((-4.62E+3_DP&
&*s)-6.93E+3_DP)-4.158E+3_DP)-9.24E+2_DP)+s*(3.08E+3_DP*s+3.08&
&E+3_DP)+9.24E+2_DP)-7.7E+2_DP*s-3.85E+2_DP)+5.5E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(p*(s*(s*(9.24E+2_DP*s+1.386E+3_DP)+7.92E+2_DP)&
&+1.6499999999999998E+2_DP)+s*((-1.386E+3_DP*s)-1.386E+3_DP)-3.&
&96E+2_DP)+6.16E+2_DP*s+3.08E+2_DP)-7.7E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(p*(s*(1.98E+2_DP*s+1.98E+2_DP)+5.5E+1_DP)-1.98E+2&
&_DP*s-9.9E+1_DP)+4.4000000000000006E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5*(p*(2.2000000000000003E+1_DP*s+1.1000000000000001E+1_DP&
&)-1.1000000000000001E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**6
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_5(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(1.2012E+4_DP*s+3.6036E+4&
&_DP)+6.006E+4_DP)+6.006E+4_DP)+3.6036E+4_DP)+1.2012E+4_DP)+1&
&.716E+3_DP)+s*(s*(s*(s*((-3.6036E+4_DP*s)-9.009E+4_DP)-1.2012E&
&+5_DP)-9.009E+4_DP)-3.6036E+4_DP)-6.006E+3_DP)+s*(s*(s*(4.095&
&E+4_DP*s+8.19E+4_DP)+8.19E+4_DP)+4.095E+4_DP)+8.19E+3_DP)+s*&
&(s*((-2.184E+4_DP*s)-3.276E+4_DP)-2.184E+4_DP)-5.46E+3_DP)+s*&
&(5.46E+3_DP*s+5.46E+3_DP)+1.82E+3_DP)-5.46E+2_DP*s-2.73E+2_DP&
&)+1.3E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(p*(p*(s*(s*(s*(s*(1.2012E+4_DP*s+3.003E+4_DP&
&)+3.6036E+4_DP)+2.4024E+4_DP)+8.58E+3_DP)+1.2869999999999998E+&
&3_DP)+s*(s*(s*((-3.003E+4_DP*s)-6.006E+4_DP)-5.405399999999999&
&E+4_DP)-2.4024E+4_DP)-4.29E+3_DP)+s*(s*(2.73E+4_DP*s+4.095E+4&
&_DP)+2.457E+4_DP)+5.46E+3_DP)+s*((-1.092E+4_DP*s)-1.092E+4_DP&
&)-3.276E+3_DP)+1.82E+3_DP*s+9.1E+2_DP)-9.099999999999999E+1_DP&
&)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(p*(p*(s*(s*(s*(6.006E+3_DP*s+1.2012E+4_DP)+1.02&
&95999999999998E+4_DP)+4.29E+3_DP)+7.15E+2_DP)+s*(s*((-1.2012E+&
&4_DP*s)-1.8018E+4_DP)-1.0295999999999998E+4_DP)-2.145E+3_DP)+&
&s*(8.19E+3_DP*s+8.19E+3_DP)+2.34E+3_DP)-2.184E+3_DP*s-1.092E+&
&3_DP)+1.82E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(p*(p*(s*(s*(1.716E+3_DP*s+2.5739999999999996E+3_DP&
&)+1.43E+3_DP)+2.8600000000000003E+2_DP)+s*((-2.5739999999999996&
&E+3_DP*s)-2.5739999999999996E+3_DP)-7.15E+2_DP)+1.169999999999&
&9999E+3_DP*s+5.85E+2_DP)-1.56E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5*(p*(p*(s*(2.8600000000000003E+2_DP*s+2.8600000000000003&
&E+2_DP)+7.8E+1_DP)-2.8600000000000003E+2_DP*s-1.43000000000000&
&02E+2_DP)+6.5E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**6*(p*(2.6E+1_DP*s+1.3E+1_DP)-1.3E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**7
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_6(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(5.148E+4_DP*s+1.80&
&18E+5_DP)+3.6036E+5_DP)+4.5045E+5_DP)+3.6036E+5_DP)+1.8018E+5&
&_DP)+5.148E+4_DP)+6.435E+3_DP)+s*(s*(s*(s*(s*((-1.8018E+5_DP*&
&s)-5.4054E+5_DP)-9.009E+5_DP)-9.009E+5_DP)-5.4054E+5_DP)-1.80&
&18E+5_DP)-2.574E+4_DP)+s*(s*(s*(s*(2.4948E+5_DP*s+6.237E+5_DP&
&)+8.316E+5_DP)+6.237E+5_DP)+2.4948E+5_DP)+4.158E+4_DP)+s*(s*(&
&s*((-1.7325E+5_DP*s)-3.465E+5_DP)-3.465E+5_DP)-1.7325E+5_DP)-&
&3.465E+4_DP)+s*(s*(6.3E+4_DP*s+9.45E+4_DP)+6.3E+4_DP)+1.575E+&
&4_DP)+s*((-1.1339999999999999E+4_DP*s)-1.1339999999999999E+4_DP&
&)-3.78E+3_DP)+8.4E+2_DP*s+4.2E+2_DP)-1.5E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(6.006E+4_DP*s+1.8018E&
&+5_DP)+2.7027E+5_DP)+2.4024E+5_DP)+1.2869999999999998E+5_DP)+&
&3.861E+4_DP)+5.005E+3_DP)+s*(s*(s*(s*((-1.8018E+5_DP*s)-4.5045&
&E+5_DP)-5.4054E+5_DP)-3.6036E+5_DP)-1.2869999999999998E+5_DP)&
&-1.9305E+4_DP)+s*(s*(s*(2.0790000000000003E+5_DP*s+4.158E+5_DP&
&)+3.7422E+5_DP)+1.6632E+5_DP)+2.97E+4_DP)+s*(s*((-1.155E+5_DP&
&*s)-1.7325E+5_DP)-1.0395000000000001E+5_DP)-2.31E+4_DP)+s*(3.1&
&5E+4_DP*s+3.15E+4_DP)+9.45E+3_DP)-3.78E+3_DP*s-1.89E+3_DP)+1&
&.3999999999999999E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(p*(p*(p*(s*(s*(s*(s*(3.6036E+4_DP*s+9.009E+4_DP&
&)+1.0296000000000001E+5_DP)+6.435E+4_DP)+2.145E+4_DP)+3.003E+3&
&_DP)+s*(s*(s*((-9.009E+4_DP*s)-1.8018E+5_DP)-1.5444E+5_DP)-6.&
&435E+4_DP)-1.0725E+4_DP)+s*(s*(8.316E+4_DP*s+1.2474E+5_DP)+7.&
&128E+4_DP)+1.4850000000000002E+4_DP)+s*((-3.465E+4_DP*s)-3.465&
&E+4_DP)-9.9E+3_DP)+6.3E+3_DP*s+3.15E+3_DP)-3.7799999999999995&
&E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(p*(p*(p*(s*(s*(s*(1.2869999999999998E+4_DP*s+2.574E&
&+4_DP)+2.145E+4_DP)+8.58E+3_DP)+1.365E+3_DP)+s*(s*((-2.574E+4&
&_DP*s)-3.861E+4_DP)-2.145E+4_DP)-4.29E+3_DP)+s*(1.782E+4_DP*&
&s+1.782E+4_DP)+4.95E+3_DP)-4.95E+3_DP*s-2.475E+3_DP)+4.5E+2_DP&
&)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5*(p*(p*(p*(s*(s*(2.86E+3_DP*s+4.29E+3_DP)+2.34E+3_DP)+&
&4.55E+2_DP)+s*((-4.29E+3_DP*s)-4.29E+3_DP)-1.1699999999999999E&
&+3_DP)+1.98E+3_DP*s+9.9E+2_DP)-2.75E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**6*(p*(p*(s*(3.9E+2_DP*s+3.9E+2_DP)+1.0500000000000001E+2&
&_DP)-3.9E+2_DP*s-1.95E+2_DP)+9.E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**7*(p*(3.E+1_DP*s+1.5E+1_DP)-1.5E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**8
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_7(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(2.18789999999&
&99998E+5_DP*s+8.7516E+5_DP)+2.04204E+6_DP)+3.06306E+6_DP)+3.0&
&6306E+6_DP)+2.04204E+6_DP)+8.7516E+5_DP)+2.1878999999999998E+5&
&_DP)+2.431E+4_DP)+s*(s*(s*(s*(s*(s*((-8.7516E+5_DP*s)-3.06306E&
&+6_DP)-6.12612E+6_DP)-7.65765E+6_DP)-6.12612E+6_DP)-3.06306E+&
&6_DP)-8.7516E+5_DP)-1.0939499999999999E+5_DP)+s*(s*(s*(s*(s*(1&
&.4294279999999998E+6_DP*s+4.288284E+6_DP)+7.14714E+6_DP)+7.147&
&14E+6_DP)+4.288284E+6_DP)+1.4294279999999998E+6_DP)+2.04204E+5&
&_DP)+s*(s*(s*(s*((-1.2252239999999999E+6_DP*s)-3.06306E+6_DP)-&
&4.08408E+6_DP)-3.06306E+6_DP)-1.2252239999999999E+6_DP)-2.0420&
&4E+5_DP)+s*(s*(s*(5.8905E+5_DP*s+1.1781E+6_DP)+1.1781E+6_DP)+&
&5.8905E+5_DP)+1.1781E+5_DP)+s*(s*((-1.5708E+5_DP*s)-2.3562E+5_DP&
&)-1.5708E+5_DP)-3.927E+4_DP)+s*(2.142E+4_DP*s+2.142E+4_DP)&
&+7.14E+3_DP)-1.224E+3_DP*s-6.12E+2_DP)+1.6999999999999998E+1_DP&
&)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(2.9172E+5_DP*s+&
&1.02102E+6_DP)+1.837836E+6_DP)+2.04204E+6_DP)+1.4586E+6_DP)+6&
&.5637E+5_DP)+1.7017E+5_DP)+1.9448E+4_DP)+s*(s*(s*(s*(s*((-1.02&
&102E+6_DP*s)-3.06306E+6_DP)-4.59459E+6_DP)-4.08408E+6_DP)-2.1&
&879E+6_DP)-6.5637E+5_DP)-8.5085E+4_DP)+s*(s*(s*(s*(1.429427999&
&9999998E+6_DP*s+3.57357E+6_DP)+4.288284E+6_DP)+2.8588559999999&
&996E+6_DP)+1.02102E+6_DP)+1.5315299999999998E+5_DP)+s*(s*(s*((&
&-1.02102E+6_DP*s)-2.04204E+6_DP)-1.837836E+6_DP)-8.16816000000&
&0001E+5_DP)-1.4586E+5_DP)+s*(s*(3.927E+5_DP*s+5.8905E+5_DP)+3&
&.5343E+5_DP)+7.854E+4_DP)+s*((-7.854E+4_DP*s)-7.854E+4_DP)-2.&
&3561999999999997E+4_DP)+7.14E+3_DP*s+3.57E+3_DP)-2.04000000000&
&00001E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(2.04204E+5_DP*s+6.126&
&119999999999E+5_DP)+8.7516E+5_DP)+7.293E+5_DP)+3.6465E+5_DP)+&
&1.02102E+5_DP)+1.2375999999999998E+4_DP)+s*(s*(s*(s*((-6.126119&
&999999999E+5_DP*s)-1.53153E+6_DP)-1.7503200000000002E+6_DP)-1.&
&0939499999999999E+6_DP)-3.6465E+5_DP)-5.1051E+4_DP)+s*(s*(s*(7&
&.14714E+5_DP*s+1.4294279999999998E+6_DP)+1.2252239999999999E+6_DP&
&)+5.1051E+5_DP)+8.5085E+4_DP)+s*(s*((-4.0840800000000005E+5_DP&
&*s)-6.126119999999999E+5_DP)-3.5006400000000004E+5_DP)-7.293&
&E+4_DP)+s*(1.1781E+5_DP*s+1.1781E+5_DP)+3.366E+4_DP)-1.5708E+&
&4_DP*s-7.854E+3_DP)+7.140000000000001E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(p*(p*(p*(p*(s*(s*(s*(s*(8.7516E+4_DP*s+2.1878999999&
&999998E+5_DP)+2.431E+5_DP)+1.4586E+5_DP)+4.641E+4_DP)+6.18799&
&9999999999E+3_DP)+s*(s*(s*((-2.1878999999999998E+5_DP*s)-4.3758&
&E+5_DP)-3.6465E+5_DP)-1.4586E+5_DP)-2.3205E+4_DP)+s*(s*(2.042&
&04E+5_DP*s+3.0630599999999997E+5_DP)+1.7017E+5_DP)+3.403400000&
&0000003E+4_DP)+s*((-8.7516E+4_DP*s)-8.7516E+4_DP)-2.431E+4_DP&
&)+1.683E+4_DP*s+8.415E+3_DP)-1.1220000000000001E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5*(p*(p*(p*(p*(s*(s*(s*(2.431E+4_DP*s+4.862E+4_DP)+3.978&
&E+4_DP)+1.547E+4_DP)+2.38E+3_DP)+s*(s*((-4.862E+4_DP*s)-7.293&
&E+4_DP)-3.978E+4_DP)-7.735E+3_DP)+s*(3.4034000000000003E+4_DP&
&*s+3.4034000000000003E+4_DP)+9.282E+3_DP)-9.723999999999999E+3_DP&
&*s-4.8619999999999997E+3_DP)+9.35E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**6*(p*(p*(p*(s*(s*(4.42E+3_DP*s+6.63E+3_DP)+3.57E+3_DP)+&
&6.8E+2_DP)+s*((-6.63E+3_DP*s)-6.63E+3_DP)-1.785E+3_DP)+3.0939&
&999999999995E+3_DP*s+1.547E+3_DP)-4.42E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**7*(p*(p*(s*(5.1E+2_DP*s+5.1E+2_DP)+1.3599999999999998E+2&
&_DP)-5.1E+2_DP*s-2.55E+2_DP)+1.19E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**8*(p*(3.3999999999999997E+1_DP*s+1.6999999999999998E+1_DP&
&)-1.6999999999999998E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**9
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_8(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(9.2378E&
&+5_DP*s+4.15701E+6_DP)+1.108536E+7_DP)+1.939938E+7_DP)+2.3279&
&256E+7_DP)+1.939938E+7_DP)+1.108536E+7_DP)+4.15701E+6_DP)+9.2&
&378E+5_DP)+9.237799999999999E+4_DP)+s*(s*(s*(s*(s*(s*(s*((-4.15&
&701E+6_DP*s)-1.662804E+7_DP)-3.879876E+7_DP)-5.819814E+7_DP)-&
&5.819814E+7_DP)-3.879876E+7_DP)-1.662804E+7_DP)-4.15701E+6_DP&
&)-4.6189E+5_DP)+s*(s*(s*(s*(s*(s*(7.82496E+6_DP*s+2.738736E+7_DP&
&)+5.477472E+7_DP)+6.84684E+7_DP)+5.477472E+7_DP)+2.738736E+7&
&_DP)+7.82496E+6_DP)+9.7812E+5_DP)+s*(s*(s*(s*(s*((-7.98798E+6_DP&
&*s)-2.396394E+7_DP)-3.99399E+7_DP)-3.99399E+7_DP)-2.396394E&
&+7_DP)-7.98798E+6_DP)-1.1411400000000001E+6_DP)+s*(s*(s*(s*(4.&
&792788E+6_DP*s+1.198197E+7_DP)+1.597596E+7_DP)+1.198197E+7_DP&
&)+4.792788E+6_DP)+7.98798E+5_DP)+s*(s*(s*((-1.7117100000000002E&
&+6_DP*s)-3.42342E+6_DP)-3.42342E+6_DP)-1.7117100000000002E+6_DP&
&)-3.42342E+5_DP)+s*(s*(3.5112E+5_DP*s+5.2668E+5_DP)+3.5112E+&
&5_DP)+8.778E+4_DP)+s*((-3.762E+4_DP*s)-3.762E+4_DP)-1.254E+4_DP&
&)+1.7099999999999999E+3_DP*s+8.55E+2_DP)-1.9E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(1.38567E+6&
&_DP*s+5.54268E+6_DP)+1.1639627999999999E+7_DP)+1.5519504E+7_DP&
&)+1.38567E+7_DP)+8.31402E+6_DP)+3.23323E+6_DP)+7.390239999999&
&999E+5_DP)+7.558199999999999E+4_DP)+s*(s*(s*(s*(s*(s*((-5.54268&
&E+6_DP*s)-1.939938E+7_DP)-3.4918884E+7_DP)-3.879876E+7_DP)-2.&
&77134E+7_DP)-1.2471030000000001E+7_DP)-3.23323E+6_DP)-3.695119&
&9999999995E+5_DP)+s*(s*(s*(s*(s*(9.12912E+6_DP*s+2.738736E+7_DP&
&)+4.108104E+7_DP)+3.651648E+7_DP)+1.95624E+7_DP)+5.86872E+6_DP&
&)+7.6076E+5_DP)+s*(s*(s*(s*((-7.98798E+6_DP*s)-1.996995E+7_DP&
&)-2.396394E+7_DP)-1.597596E+7_DP)-5.7057E+6_DP)-8.55855E+5_DP&
&)+s*(s*(s*(3.99399E+6_DP*s+7.98798E+6_DP)+7.189182E+6_DP)+3.1&
&95192E+6_DP)+5.7057E+5_DP)+s*(s*((-1.1411400000000001E+6_DP*s)&
&-1.7117100000000002E+6_DP)-1.027026E+6_DP)-2.2822800000000001E+&
&5_DP)+s*(1.7556E+5_DP*s+1.7556E+5_DP)+5.2668E+4_DP)-1.254E+4_DP&
&*s-6.27E+3_DP)+2.85E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(1.108536E+6_DP*&
&s+3.879876E+6_DP)+6.651216E+6_DP)+6.92835E+6_DP)+4.6189E+6_DP&
&)+1.939938E+6_DP)+4.7028800000000004E+5_DP)+5.0388E+4_DP)+s*(s&
&*(s*(s*(s*((-3.879876E+6_DP*s)-1.1639627999999999E+7_DP)-1.6628&
&04E+7_DP)-1.38567E+7_DP)-6.92835E+6_DP)-1.939938E+6_DP)-2.351&
&4400000000002E+5_DP)+s*(s*(s*(s*(5.477472E+6_DP*s+1.369368E+7_DP&
&)+1.564992E+7_DP)+9.7812E+6_DP)+3.2604E+6_DP)+4.56456E+5_DP&
&)+s*(s*(s*((-3.99399E+6_DP*s)-7.98798E+6_DP)-6.84684E+6_DP)-2.&
&85285E+6_DP)-4.75475E+5_DP)+s*(s*(1.597596E+6_DP*s+2.396394E+6&
&_DP)+1.369368E+6_DP)+2.85285E+5_DP)+s*((-3.42342E+5_DP*s)-3.4&
&2342E+5_DP)-9.781200000000001E+4_DP)+3.5112E+4_DP*s+1.7556E+4_DP&
&)-1.254E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(5.54268E+5_DP*s+1.662&
&804E+6_DP)+2.30945E+6_DP)+1.84756E+6_DP)+8.8179E+5_DP)+2.3514&
&400000000002E+5_DP)+2.7132E+4_DP)+s*(s*(s*(s*((-1.662804E+6_DP&
&*s)-4.15701E+6_DP)-4.6189E+6_DP)-2.77134E+6_DP)-8.8179E+5_DP)&
&-1.1757200000000001E+5_DP)+s*(s*(s*(1.95624E+6_DP*s+3.91248E+6_DP&
&)+3.2604E+6_DP)+1.30416E+6_DP)+2.0748000000000003E+5_DP)+s*&
&(s*((-1.1411400000000001E+6_DP*s)-1.7117100000000002E+6_DP)-9.5&
&095E+5_DP)-1.9019E+5_DP)+s*(3.42342E+5_DP*s+3.42342E+5_DP)+9.&
&5095E+4_DP)-4.8906000000000005E+4_DP*s-2.4453000000000003E+4_DP&
&)+2.508E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5*(p*(p*(p*(p*(p*(s*(s*(s*(s*(1.8475599999999998E+5_DP*s+&
&4.6189E+5_DP)+5.0388E+5_DP)+2.9393E+5_DP)+9.044E+4_DP)+1.1628&
&000000000001E+4_DP)+s*(s*(s*((-4.6189E+5_DP*s)-9.2378E+5_DP)-7&
&.5582E+5_DP)-2.9393E+5_DP)-4.522E+4_DP)+s*(s*(4.3472E+5_DP*s+&
&6.5208E+5_DP)+3.5568E+5_DP)+6.916E+4_DP)+s*((-1.9019E+5_DP*s)&
&-1.9019E+5_DP)-5.187E+4_DP)+3.8038E+4_DP*s+1.9019E+4_DP)-2.71&
&7E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**6*(p*(p*(p*(p*(s*(s*(s*(4.199E+4_DP*s+8.398E+4_DP)+6.783&
&E+4_DP)+2.584E+4_DP)+3.876E+3_DP)+s*(s*((-8.398E+4_DP*s)-1.25&
&97E+5_DP)-6.783E+4_DP)-1.292E+4_DP)+s*(5.928E+4_DP*s+5.928E+4&
&_DP)+1.5960000000000002E+4_DP)-1.729E+4_DP*s-8.645E+3_DP)+1.7&
&29E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**7*(p*(p*(p*(s*(s*(6.46E+3_DP*s+9.69E+3_DP)+5.16799999999&
&9999E+3_DP)+9.690000000000001E+2_DP)+s*((-9.69E+3_DP*s)-9.69E+&
&3_DP)-2.5839999999999996E+3_DP)+4.56E+3_DP*s+2.28E+3_DP)-6.65&
&E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**8*(p*(p*(s*(6.459999999999999E+2_DP*s+6.459999999999999E+&
&2_DP)+1.71E+2_DP)-6.459999999999999E+2_DP*s-3.2299999999999995&
&E+2_DP)+1.52E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**9*(p*(3.8E+1_DP*s+1.9E+1_DP)-1.9E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**10
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_9(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(s*(3&
&.879876E+6_DP*s+1.939938E+7_DP)+5.819814E+7_DP)+1.163962799999&
&9999E+8_DP)+1.62954792E+8_DP)+1.62954792E+8_DP)+1.163962799999&
&9999E+8_DP)+5.819814E+7_DP)+1.939938E+7_DP)+3.879876E+6_DP)+3&
&.52716E+5_DP)+s*(s*(s*(s*(s*(s*(s*(s*((-1.939938E+7_DP*s)-8.729&
&721E+7_DP)-2.3279255999999998E+8_DP)-4.0738698E+8_DP)-4.888643&
&76E+8_DP)-4.0738698E+8_DP)-2.3279255999999998E+8_DP)-8.729721E&
&+7_DP)-1.939938E+7_DP)-1.939938E+6_DP)+s*(s*(s*(s*(s*(s*(s*(4.&
&135131E+7_DP*s+1.6540524E+8_DP)+3.8594556E+8_DP)+5.7891834E+8_DP&
&)+5.7891834E+8_DP)+3.8594556E+8_DP)+1.6540524E+8_DP)+4.1351&
&31E+7_DP)+4.59459E+6_DP)+s*(s*(s*(s*(s*(s*((-4.900896E+7_DP*s)&
&-1.7153136E+8_DP)-3.4306272E+8_DP)-4.288284E+8_DP)-3.4306272E+&
&8_DP)-1.7153136E+8_DP)-4.900896E+7_DP)-6.12612E+6_DP)+s*(s*(s&
&*(s*(s*(3.531528E+7_DP*s+1.0594584E+8_DP)+1.765764E+8_DP)+1.76&
&5764E+8_DP)+1.0594584E+8_DP)+3.531528E+7_DP)+5.04504E+6_DP)+s&
&*(s*(s*(s*((-1.5891876E+7_DP*s)-3.972969E+7_DP)-5.297292E+7_DP&
&)-3.972969E+7_DP)-1.5891876E+7_DP)-2.6486459999999995E+6_DP)+s&
&*(s*(s*(4.41441E+6_DP*s+8.82882E+6_DP)+8.82882E+6_DP)+4.41441E&
&+6_DP)+8.82882E+5_DP)+s*(s*((-7.2072E+5_DP*s)-1.08108000000000&
&01E+6_DP)-7.2072E+5_DP)-1.8018E+5_DP)+s*(6.237E+4_DP*s+6.237E&
&+4_DP)+2.079E+4_DP)-2.31E+3_DP*s-1.155E+3_DP)+2.1000000000000&
&002E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(6.46&
&646E+6_DP*s+2.909907E+7_DP)+6.9837768E+7_DP)+1.086365280000000&
&1E+8_DP)+1.1639627999999999E+8_DP)+8.729721E+7_DP)+4.526522E+7&
&_DP)+1.5519504E+7_DP)+3.174444E+6_DP)+2.9393E+5_DP)+s*(s*(s*(&
&s*(s*(s*(s*((-2.909907E+7_DP*s)-1.1639627999999999E+8_DP)-2.444&
&32188E+8_DP)-3.25909584E+8_DP)-2.909907E+8_DP)-1.7459442E+8_DP&
&)-6.789783E+7_DP)-1.5519504E+7_DP)-1.587222E+6_DP)+s*(s*(s*(s&
&*(s*(s*(5.513508E+7_DP*s+1.9297278E+8_DP)+3.4735100399999996E+8&
&_DP)+3.8594556E+8_DP)+2.756754E+8_DP)+1.2405393E+8_DP)+3.2162&
&13E+7_DP)+3.6756720000000004E+6_DP)+s*(s*(s*(s*(s*((-5.717712E+&
&7_DP*s)-1.7153136E+8_DP)-2.5729704E+8_DP)-2.2870848000000002E+&
&8_DP)-1.225224E+8_DP)-3.675672E+7_DP)-4.76476E+6_DP)+s*(s*(s*&
&(s*(3.531528E+7_DP*s+8.82882E+7_DP)+1.0594584E+8_DP)+7.063056E&
&+7_DP)+2.52252E+7_DP)+3.78378E+6_DP)+s*(s*(s*((-1.324323E+7_DP&
&*s)-2.648646E+7_DP)-2.3837814E+7_DP)-1.0594583999999999E+7_DP&
&)-1.89189E+6_DP)+s*(s*(2.94294E+6_DP*s+4.41441E+6_DP)+2.648645&
&9999999995E+6_DP)+5.88588E+5_DP)+s*((-3.6036E+5_DP*s)-3.6036E+&
&5_DP)-1.0810799999999998E+5_DP)+2.079E+4_DP*s+1.03950000000000&
&01E+4_DP)-3.85E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(5.819814E+&
&6_DP*s+2.3279256E+7_DP)+4.6558512E+7_DP)+5.819814E+7_DP)+4.84&
&9845E+7_DP)+2.7159132E+7_DP)+9.876048000000001E+6_DP)+2.116296&
&E+6_DP)+2.0349E+5_DP)+s*(s*(s*(s*(s*(s*((-2.3279256E+7_DP*s)-8&
&.147739599999999E+7_DP)-1.39675536E+8_DP)-1.4549535E+8_DP)-9.6&
&9969E+7_DP)-4.0738697999999995E+7_DP)-9.876048000000001E+6_DP)&
&-1.0581480000000001E+6_DP)+s*(s*(s*(s*(s*(3.8594556E+7_DP*s+1.1&
&578366800000002E+8_DP)+1.6540524E+8_DP)+1.378377E+8_DP)+6.8918&
&85E+7_DP)+1.9297278E+7_DP)+2.339064E+6_DP)+s*(s*(s*(s*((-3.430&
&6272000000004E+7_DP*s)-8.576568E+7_DP)-9.801792E+7_DP)-6.12612&
&E+7_DP)-2.04204E+7_DP)-2.8588559999999996E+6_DP)+s*(s*(s*(1.76&
&5764E+7_DP*s+3.531528E+7_DP)+3.027024E+7_DP)+1.261260000000000&
&2E+7_DP)+2.1021E+6_DP)+s*(s*((-5.297291999999999E+6_DP*s)-7.94&
&5938E+6_DP)-4.540536E+6_DP)-9.45945E+5_DP)+s*(8.82882E+5_DP*s&
&+8.82882E+5_DP)+2.5225200000000003E+5_DP)-7.2072E+4_DP*s-3.603&
&6E+4_DP)+2.079E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(3.325608E+6_DP*&
&s+1.1639627999999999E+7_DP)+1.939938E+7_DP)+1.939938E+7_DP)+1.&
&2345060000000001E+7_DP)+4.9380240000000003E+6_DP)+1.13954399999&
&99998E+6_DP)+1.1628000000000001E+5_DP)+s*(s*(s*(s*(s*((-1.16396&
&27999999999E+7_DP*s)-3.4918884E+7_DP)-4.849845E+7_DP)-3.879876&
&E+7_DP)-1.851759E+7_DP)-4.9380240000000003E+6_DP)-5.69772E+5_DP&
&)+s*(s*(s*(s*(1.6540523999999998E+7_DP*s+4.135131E+7_DP)+4.59&
&459E+7_DP)+2.756754E+7_DP)+8.77149E+6_DP)+1.1695320000000001E+&
&6_DP)+s*(s*(s*((-1.225224E+7_DP*s)-2.450448E+7_DP)-2.04204E+7_DP&
&)-8.16816E+6_DP)-1.29948E+6_DP)+s*(s*(5.04504E+6_DP*s+7.567&
&56E+6_DP)+4.2042E+6_DP)+8.4084E+5_DP)+s*((-1.1351339999999999E&
&+6_DP*s)-1.1351339999999999E+6_DP)-3.15315E+5_DP)+1.2612600000&
&000002E+5_DP*s+6.3063E+4_DP)-5.147999999999999E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(1.2932919999999998E+6_DP&
&*s+3.879876E+6_DP)+5.29074E+6_DP)+4.11502E+6_DP)+1.89924E+6&
&_DP)+4.88376E+5_DP)+5.4264E+4_DP)+s*(s*(s*(s*((-3.879876E+6_DP&
&*s)-9.69969E+6_DP)-1.0581480000000001E+7_DP)-6.17253E+6_DP)-1&
&.89924E+6_DP)-2.44188E+5_DP)+s*(s*(s*(4.59459E+6_DP*s+9.18918E&
&+6_DP)+7.51842E+6_DP)+2.92383E+6_DP)+4.4982E+5_DP)+s*(s*((-2.&
&72272E+6_DP*s)-4.08408E+6_DP)-2.22768E+6_DP)-4.3316E+5_DP)+s*&
&(8.4084E+5_DP*s+8.4084E+5_DP)+2.2932000000000002E+5_DP)-1.2612&
&600000000002E+5_DP*s-6.3063E+4_DP)+7.007000000000001E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**6*(p*(p*(p*(p*(p*(s*(s*(s*(s*(3.52716E+5_DP*s+8.8179E+5_DP&
&)+9.4962E+5_DP)+5.4264E+5_DP)+1.62792E+5_DP)+2.0349E+4_DP)+&
&s*(s*(s*((-8.8179E+5_DP*s)-1.76358E+6_DP)-1.4244300000000001E+6&
&_DP)-5.4264E+5_DP)-8.1396E+4_DP)+s*(s*(8.3538E+5_DP*s+1.25307&
&E+6_DP)+6.7473E+5_DP)+1.2852E+5_DP)+s*((-3.7128E+5_DP*s)-3.71&
&28E+5_DP)-9.996E+4_DP)+7.644E+4_DP*s+3.822E+4_DP)-5.732999999&
&999999E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**7*(p*(p*(p*(p*(s*(s*(s*(6.783E+4_DP*s+1.3566E+5_DP)+1.08&
&528E+5_DP)+4.0698E+4_DP)+5.985E+3_DP)+s*(s*((-1.3566E+5_DP*s)&
&-2.0349E+5_DP)-1.08528E+5_DP)-2.0349E+4_DP)+s*(9.639E+4_DP*s+&
&9.639E+4_DP)+2.5704E+4_DP)-2.856E+4_DP*s-1.4279999999999998E+4&
&_DP)+2.94E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**8*(p*(p*(p*(s*(s*(9.044E+3_DP*s+1.3565999999999998E+4_DP&
&)+7.182000000000001E+3_DP)+1.33E+3_DP)+s*((-1.3565999999999998E&
&+4_DP*s)-1.3565999999999998E+4_DP)-3.5910000000000003E+3_DP)+6&
&.426000000000001E+3_DP*s+3.2130000000000003E+3_DP)-9.5200000000&
&00001E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**9*(p*(p*(s*(7.979999999999999E+2_DP*s+7.979999999999999E+&
&2_DP)+2.1000000000000002E+2_DP)-7.979999999999999E+2_DP*s-3.98&
&99999999999997E+2_DP)+1.89E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**10*(p*(4.2000000000000004E+1_DP*s+2.1000000000000002E+1_DP&
&)-2.1000000000000002E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**11
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_10(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(s&
&*(s*(1.6224936E+7_DP*s+8.923714800000001E+7_DP)+2.9745716E+8_DP&
&)+6.6927861E+8_DP)+1.0708457759999998E+9_DP)+1.249320072E+9_DP&
&)+1.0708457759999998E+9_DP)+6.6927861E+8_DP)+2.9745716E+8_DP)&
&+8.923714800000001E+7_DP)+1.6224936E+7_DP)+1.352078E+6_DP)+s*(&
&s*(s*(s*(s*(s*(s*(s*(s*((-8.923714800000001E+7_DP*s)-4.4618574E+&
&8_DP)-1.33855722E+9_DP)-2.67711444E+9_DP)-3.7479602160000003E+&
&9_DP)-3.7479602160000003E+9_DP)-2.67711444E+9_DP)-1.33855722E+&
&9_DP)-4.4618574E+8_DP)-8.923714800000001E+7_DP)-8.112468E+6_DP&
&)+s*(s*(s*(s*(s*(s*(s*(s*(2.1246939999999997E+8_DP*s+9.561123E+&
&8_DP)+2.5496328E+9_DP)+4.4618574E+9_DP)+5.35422888E+9_DP)+4.4&
&618574E+9_DP)+2.5496328E+9_DP)+9.561123E+8_DP)+2.1246939999999&
&997E+8_DP)+2.124694E+7_DP)+s*(s*(s*(s*(s*(s*(s*((-2.8683369E+8_DP&
&*s)-1.1473347599999999E+9_DP)-2.67711444E+9_DP)-4.01567166E+&
&9_DP)-4.01567166E+9_DP)-2.67711444E+9_DP)-1.1473347599999999E+&
&9_DP)-2.8683369E+8_DP)-3.187041E+7_DP)+s*(s*(s*(s*(s*(s*(2.415&
&4415999999998E+8_DP*s+8.4540456E+8_DP)+1.69080912E+9_DP)+2.113&
&5114000000002E+9_DP)+1.69080912E+9_DP)+8.4540456E+8_DP)+2.4154&
&415999999998E+8_DP)+3.019302E+7_DP)+s*(s*(s*(s*(s*((-1.31507376&
&E+8_DP*s)-3.9452212799999997E+8_DP)-6.5753688E+8_DP)-6.5753688&
&E+8_DP)-3.9452212799999997E+8_DP)-1.31507376E+8_DP)-1.8786768E&
&+7_DP)+s*(s*(s*(s*(4.6414368E+7_DP*s+1.1603592E+8_DP)+1.547145&
&6E+8_DP)+1.1603592E+8_DP)+4.6414368E+7_DP)+7.735728000000001E+&
&6_DP)+s*(s*(s*((-1.036035E+7_DP*s)-2.07207E+7_DP)-2.07207E+7_DP&
&)-1.036035E+7_DP)-2.07207E+6_DP)+s*(s*(1.38138E+6_DP*s+2.072&
&07E+6_DP)+1.38138E+6_DP)+3.45345E+5_DP)+s*((-9.867E+4_DP*s)-9&
&.867E+4_DP)-3.289E+4_DP)+3.0360000000000004E+3_DP*s+1.518E+3_DP&
&)-2.2999999999999998E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(s&
&*(2.9745716E+7_DP*s+1.4872858E+8_DP)+4.0156716600000003E+8_DP)&
&+7.13897184E+8_DP)+8.9237148E+8_DP)+8.031343320000001E+8_DP)+5&
&.2055003E+8_DP)+2.37965728E+8_DP)+7.3012212E+7_DP)+1.352078E+7&
&_DP)+1.144066E+6_DP)+s*(s*(s*(s*(s*(s*(s*(s*((-1.4872858E+8_DP&
&*s)-6.6927861E+8_DP)-1.606268664E+9_DP)-2.498640144E+9_DP)-2.6&
&7711444E+9_DP)-2.00783583E+9_DP)-1.04110006E+9_DP)-3.56948592E&
&+8_DP)-7.3012212E+7_DP)-6.76039E+6_DP)+s*(s*(s*(s*(s*(s*(s*(3.&
&187041E+8_DP*s+1.2748164E+9_DP)+2.67711444E+9_DP)+3.56948592E+&
&9_DP)+3.187041E+9_DP)+1.9122246E+9_DP)+7.436429E+8_DP)+1.6997&
&552E+8_DP)+1.738386E+7_DP)+s*(s*(s*(s*(s*(s*((-3.8244492E+8_DP&
&*s)-1.33855722E+9_DP)-2.409402996E+9_DP)-2.67711444E+9_DP)-1.9&
&122246E+9_DP)-8.6050107E+8_DP)-2.2309287000000003E+8_DP)-2.549&
&6327999999996E+7_DP)+s*(s*(s*(s*(s*(2.8180152E+8_DP*s+8.4540456&
&E+8_DP)+1.26810684E+9_DP)+1.1272060800000001E+9_DP)+6.038604E+&
&8_DP)+1.8115812E+8_DP)+2.348346E+7_DP)+s*(s*(s*(s*((-1.3150737&
&6E+8_DP*s)-3.2876844E+8_DP)-3.9452212799999997E+8_DP)-2.630147&
&52E+8_DP)-9.393384E+7_DP)-1.4090076E+7_DP)+s*(s*(s*(3.867864E+&
&7_DP*s+7.735728E+7_DP)+6.9621552E+7_DP)+3.0942912E+7_DP)+5.52&
&552E+6_DP)+s*(s*((-6.9069E+6_DP*s)-1.036035E+7_DP)-6.21621E+6_DP&
&)-1.38138E+6_DP)+s*(6.9069E+5_DP*s+6.9069E+5_DP)+2.07207E+5&
&_DP)-3.289E+4_DP*s-1.6445E+4_DP)+5.06E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(2.97&
&45716E+7_DP*s+1.33855722E+8_DP)+3.0595593600000004E+8_DP)+4.46&
&18574E+8_DP)+4.4618574E+8_DP)+3.12330018E+8_DP)+1.51432736E+8_DP&
&)+4.8674807999999997E+7_DP)+9.36054E+6_DP)+8.1719E+5_DP)+s*&
&(s*(s*(s*(s*(s*(s*((-1.33855722E+8_DP*s)-5.354228879999999E+8_DP&
&)-1.0708457759999998E+9_DP)-1.33855722E+9_DP)-1.11546435000000&
&01E+9_DP)-6.24660036E+8_DP)-2.27149104E+8_DP)-4.86748079999999&
&97E+7_DP)-4.68027E+6_DP)+s*(s*(s*(s*(s*(s*(2.5496328E+8_DP*s+8&
&.9237148E+8_DP)+1.5297796800000002E+9_DP)+1.5935205E+9_DP)+1.0&
&623469999999999E+9_DP)+4.4618574E+8_DP)+1.0816624E+8_DP)+1.158&
&924E+7_DP)+s*(s*(s*(s*(s*((-2.67711444E+8_DP*s)-8.0313433200000&
&01E+8_DP)-1.1473347599999999E+9_DP)-9.561123E+8_DP)-4.7805615E&
&+8_DP)-1.33855722E+8_DP)-1.6224936E+7_DP)+s*(s*(s*(s*(1.690809&
&12E+8_DP*s+4.2270228E+8_DP)+4.8308832E+8_DP)+3.019302E+8_DP)+&
&1.0064340000000001E+8_DP)+1.4090076E+7_DP)+s*(s*(s*((-6.5753688&
&E+7_DP*s)-1.31507376E+8_DP)-1.1272060800000001E+8_DP)-4.696692&
&E+7_DP)-7.82782E+6_DP)+s*(s*(1.5471456E+7_DP*s+2.3207184E+7_DP&
&)+1.3261248E+7_DP)+2.76276E+6_DP)+s*((-2.07207E+6_DP*s)-2.072&
&07E+6_DP)-5.9202E+5_DP)+1.3813799999999998E+5_DP*s+6.906899999&
&999999E+4_DP)-3.2889999999999997E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(1.9122246E&
&+7_DP*s+7.6488984E+7_DP)+1.4872858E+8_DP)+1.7847429600000003E+&
&8_DP)+1.4196819E+8_DP)+7.5716368E+7_DP)+2.6209512E+7_DP)+5.34&
&888E+6_DP)+4.90314E+5_DP)+s*(s*(s*(s*(s*(s*((-7.6488984E+7_DP*&
&s)-2.67711444E+8_DP)-4.4618574E+8_DP)-4.4618574E+8_DP)-2.83936&
&38E+8_DP)-1.13574552E+8_DP)-2.6209512E+7_DP)-2.67444E+6_DP)+s&
&*(s*(s*(s*(s*(1.2748164E+8_DP*s+3.8244492E+8_DP)+5.311735E+8_DP&
&)+4.249388E+8_DP)+2.0281169999999998E+8_DP)+5.408312E+7_DP)+6&
&.24036E+6_DP)+s*(s*(s*(s*((-1.1473347599999999E+8_DP*s)-2.86833&
&69E+8_DP)-3.187041E+8_DP)-1.9122246E+8_DP)-6.084351E+7_DP)-8.&
&112468E+6_DP)+s*(s*(s*(6.038604E+7_DP*s+1.2077207999999999E+8_DP&
&)+1.0064340000000001E+8_DP)+4.025736E+7_DP)+6.40458E+6_DP)+s&
&*(s*((-1.8786768E+7_DP*s)-2.8180152E+7_DP)-1.5655639999999998E+&
&7_DP)-3.1311279999999997E+6_DP)+s*(3.315312E+6_DP*s+3.315312E+&
&6_DP)+9.2092E+5_DP)-2.9601E+5_DP*s-1.48005E+5_DP)+9.867E+3_DP&
&)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(8.498776E+6_DP*&
&s+2.9745716E+7_DP)+4.8674807999999997E+7_DP)+4.732273E+7_DP)+2&
&.912168E+7_DP)+1.1232648E+7_DP)+2.496144E+6_DP)+2.45157E+5_DP&
&)+s*(s*(s*(s*(s*((-2.9745716E+7_DP*s)-8.923714800000001E+7_DP)-&
&1.2168702E+8_DP)-9.464546E+7_DP)-4.368252E+7_DP)-1.1232648E+7_DP&
&)-1.2480720000000001E+6_DP)+s*(s*(s*(s*(4.249388E+7_DP*s+1.0&
&623469999999999E+8_DP)+1.158924E+8_DP)+6.76039E+7_DP)+2.08012E&
&+7_DP)+2.67444E+6_DP)+s*(s*(s*((-3.187041E+7_DP*s)-6.374082E+7&
&_DP)-5.215158E+7_DP)-2.028117E+7_DP)-3.12018E+6_DP)+s*(s*(1.3&
&41912E+7_DP*s+2.012868E+7_DP)+1.097928E+7_DP)+2.13486E+6_DP)+&
&s*((-3.1311279999999997E+6_DP*s)-3.1311279999999997E+6_DP)-8.53&
&9439999999999E+5_DP)+3.6836800000000003E+5_DP*s+1.8418400000000&
&001E+5_DP)-1.6445E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**6*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(2.704156E+6_DP*s+8.11&
&2468E+6_DP)+1.092063E+7_DP)+8.32048E+6_DP)+3.7442159999999997E&
&+6_DP)+9.360539999999999E+5_DP)+1.0094700000000001E+5_DP)+s*(s&
&*(s*(s*((-8.112468E+6_DP*s)-2.028117E+7_DP)-2.184126E+7_DP)-1.&
&2480720000000001E+7_DP)-3.7442159999999997E+6_DP)-4.68026999999&
&99997E+5_DP)+s*(s*(s*(9.6577E+6_DP*s+1.93154E+7_DP)+1.56009E+7&
&_DP)+5.9432E+6_DP)+8.9148E+5_DP)+s*(s*((-5.79462E+6_DP*s)-8.6&
&9193E+6_DP)-4.68027E+6_DP)-8.9148E+5_DP)+s*(1.8298799999999998&
&E+6_DP*s+1.8298799999999998E+6_DP)+4.9266E+5_DP)-2.84648E+5_DP&
&*s-1.42324E+5_DP)+1.6744E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**7*(p*(p*(p*(p*(p*(s*(s*(s*(s*(6.24036E+5_DP*s+1.56009E+6_DP&
&)+1.664096E+6_DP)+9.360539999999999E+5_DP)+2.7531E+5_DP)+3.&
&3649E+4_DP)+s*(s*(s*((-1.56009E+6_DP*s)-3.12018E+6_DP)-2.49614&
&4E+6_DP)-9.360539999999999E+5_DP)-1.37655E+5_DP)+s*(s*(1.4858E&
&+6_DP*s+2.2287E+6_DP)+1.18864E+6_DP)+2.2286999999999998E+5_DP&
&)+s*((-6.6861E+5_DP*s)-6.6861E+5_DP)-1.7829599999999998E+5_DP)&
&+1.4076E+5_DP*s+7.038E+4_DP)-1.0948E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**8*(p*(p*(p*(p*(s*(s*(s*(1.04006E+5_DP*s+2.08012E+5_DP)+1&
&.65186E+5_DP)+6.118E+4_DP)+8.855E+3_DP)+s*(s*((-2.08012E+5_DP&
&*s)-3.12018E+5_DP)-1.65186E+5_DP)-3.059E+4_DP)+s*(1.4858E+5_DP&
&*s+1.4858E+5_DP)+3.933E+4_DP)-4.4573999999999997E+4_DP*s-2.22&
&86999999999998E+4_DP)+4.692E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**9*(p*(p*(p*(s*(s*(1.2235999999999998E+4_DP*s+1.8354E+4_DP&
&)+9.66E+3_DP)+1.7709999999999998E+3_DP)+s*((-1.8354E+4_DP*s)-&
&1.8354E+4_DP)-4.83E+3_DP)+8.74E+3_DP*s+4.37E+3_DP)-1.311E+3_DP&
&)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**10*(p*(p*(s*(9.66E+2_DP*s+9.66E+2_DP)+2.53E+2_DP)-9.66E&
&+2_DP*s-4.83E+2_DP)+2.2999999999999998E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**11*(p*(4.5999999999999996E+1_DP*s+2.2999999999999998E+1_DP&
&)-2.2999999999999998E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**12
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_11(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s&
&*(s*(s*(s*(6.76039E+7_DP*s+4.056234E+8_DP)+1.4872858E+9_DP)+3.&
&7182145E+9_DP)+6.6927861E+9_DP)+8.9237148E+9_DP)+8.9237148E+9_DP&
&)+6.6927861E+9_DP)+3.7182145E+9_DP)+1.4872858E+9_DP)+4.0562&
&34E+8_DP)+6.76039E+7_DP)+5.2003E+6_DP)+s*(s*(s*(s*(s*(s*(s*(s*&
&(s*(s*((-4.056234E+8_DP*s)-2.2309287E+9_DP)-7.436429E+9_DP)-1.&
&673196525E+10_DP)-2.67711444E+10_DP)-3.12330018E+10_DP)-2.6771&
&1444E+10_DP)-1.673196525E+10_DP)-7.436429E+9_DP)-2.2309287E+9_DP&
&)-4.056234E+8_DP)-3.380195E+7_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*&
&(1.0669659000000001E+9_DP*s+5.3348295E+9_DP)+1.60044885E+10_DP&
&)+3.2008977E+10_DP)+4.48125678E+10_DP)+4.48125678E+10_DP)+3.20&
&08977E+10_DP)+1.60044885E+10_DP)+5.3348295E+9_DP)+1.0669659000&
&000001E+9_DP)+9.69969E+7_DP)+s*(s*(s*(s*(s*(s*(s*(s*((-1.616614&
&9999999999E+9_DP*s)-7.2747675E+9_DP)-1.939938E+10_DP)-3.394891&
&5E+10_DP)-4.0738698E+10_DP)-3.3948915E+10_DP)-1.939938E+10_DP&
&)-7.2747675E+9_DP)-1.6166149999999999E+9_DP)-1.6166149999999999&
&E+8_DP)+s*(s*(s*(s*(s*(s*(s*(1.55887875E+9_DP*s+6.235515E+9_DP&
&)+1.4549535E+10_DP)+2.18243025E+10_DP)+2.18243025E+10_DP)+1.45&
&49535E+10_DP)+6.235515E+9_DP)+1.55887875E+9_DP)+1.7320875E+8_DP&
&)+s*(s*(s*(s*(s*(s*((-9.976824E+8_DP*s)-3.4918884E+9_DP)-6.98&
&37768E+9_DP)-8.729721E+9_DP)-6.9837768E+9_DP)-3.4918884E+9_DP&
&)-9.976824E+8_DP)-1.2471030000000001E+8_DP)+s*(s*(s*(s*(s*(4.28&
&8284E+8_DP*s+1.2864852E+9_DP)+2.144142E+9_DP)+2.144142E+9_DP)&
&+1.2864852E+9_DP)+4.288284E+8_DP)+6.12612E+7_DP)+s*(s*(s*(s*((&
&-1.225224E+8_DP*s)-3.06306E+8_DP)-4.08408E+8_DP)-3.06306E+8_DP&
&)-1.225224E+8_DP)-2.04204E+7_DP)+s*(s*(s*(2.25225E+7_DP*s+4.5&
&045E+7_DP)+4.5045E+7_DP)+2.25225E+7_DP)+4.5045E+6_DP)+s*(s*((&
&-2.5025E+6_DP*s)-3.75375E+6_DP)-2.5025E+6_DP)-6.25625E+5_DP)+&
&s*(1.5015E+5_DP*s+1.5015E+5_DP)+5.005E+4_DP)-3.9E+3_DP*s-1.95&
&E+3_DP)+2.5E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s&
&*(s*(s*(1.352078E+8_DP*s+7.436429E+8_DP)+2.2309287E+9_DP)+4.46&
&18574E+9_DP)+6.374082E+9_DP)+6.6927861E+9_DP)+5.2055003E+9_DP&
&)+2.9745716E+9_DP)+1.2168702E+9_DP)+3.380195E+8_DP)+5.72033E+7&
&_DP)+4.4574E+6_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*((-7.436429E+8_DP&
&*s)-3.7182145E+9_DP)-1.003917915E+10_DP)-1.78474296E+10_DP)-2.&
&2309287E+10_DP)-2.00783583E+10_DP)-1.301375075E+10_DP)-5.94914&
&32E+9_DP)-1.8253053E+9_DP)-3.380195E+8_DP)-2.860165E+7_DP)+s*&
&(s*(s*(s*(s*(s*(s*(s*(1.7782765E+9_DP*s+8.00224425E+9_DP)+1.920&
&53862E+10_DP)+2.98750452E+10_DP)+3.2008977E+10_DP)+2.400673275&
&E+10_DP)+1.24479355E+10_DP)+4.2678636E+9_DP)+8.729721E+8_DP)+&
&8.083075E+7_DP)+s*(s*(s*(s*(s*(s*(s*((-2.4249225E+9_DP*s)-9.699&
&69E+9_DP)-2.0369349E+10_DP)-2.7159132E+10_DP)-2.4249225E+10_DP&
&)-1.4549535E+10_DP)-5.6581525E+9_DP)-1.293292E+9_DP)-1.322685&
&E+8_DP)+s*(s*(s*(s*(s*(s*(2.078505E+9_DP*s+7.2747675E+9_DP)+1.&
&30945815E+10_DP)+1.4549535E+10_DP)+1.0392525E+10_DP)+4.6766362&
&5E+9_DP)+1.2124612500000001E+9_DP)+1.38567E+8_DP)+s*(s*(s*(s*(&
&s*((-1.1639627999999999E+9_DP*s)-3.4918884E+9_DP)-5.2378326E+9_DP&
&)-4.6558512E+9_DP)-2.494206E+9_DP)-7.482618E+8_DP)-9.69969E&
&+7_DP)+s*(s*(s*(s*(4.288284E+8_DP*s+1.072071E+9_DP)+1.2864852E&
&+9_DP)+8.576568E+8_DP)+3.06306E+8_DP)+4.59459E+7_DP)+s*(s*(s*&
&((-1.02102E+8_DP*s)-2.04204E+8_DP)-1.837836E+8_DP)-8.16816E+7_DP&
&)-1.4586E+7_DP)+s*(s*(1.5015E+7_DP*s+2.25225E+7_DP)+1.35135&
&E+7_DP)+3.003E+6_DP)+s*((-1.25125E+6_DP*s)-1.25125E+6_DP)-3.7&
&5375E+5_DP)+5.005E+4_DP*s+2.5025E+4_DP)-6.5E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(s&
&*(1.4872858E+8_DP*s+7.436429E+8_DP)+1.9122246E+9_DP)+3.187041E&
&+9_DP)+3.7182145E+9_DP)+3.12330018E+9_DP)+1.8929092E+9_DP)+8.&
&112468E+8_DP)+2.340135E+8_DP)+4.08595E+7_DP)+3.26876E+6_DP)+s&
&*(s*(s*(s*(s*(s*(s*(s*((-7.436429E+8_DP*s)-3.34639305E+9_DP)-7.&
&6488984E+9_DP)-1.1154643500000001E+10_DP)-1.1154643500000001E+1&
&0_DP)-7.80825045E+9_DP)-3.7858184E+9_DP)-1.2168702E+9_DP)-2.3&
&40135E+8_DP)-2.042975E+7_DP)+s*(s*(s*(s*(s*(s*(s*(1.60044885E+9&
&_DP*s+6.4017954E+9_DP)+1.28035908E+10_DP)+1.60044885E+10_DP)+&
&1.333707375E+10_DP)+7.4687613E+9_DP)+2.7159132E+9_DP)+5.819814&
&E+8_DP)+5.595975E+7_DP)+s*(s*(s*(s*(s*(s*((-1.939938E+9_DP*s)-&
&6.789783E+9_DP)-1.1639627999999999E+10_DP)-1.2124612500000001E+&
&10_DP)-8.083075E+9_DP)-3.3948915E+9_DP)-8.23004E+8_DP)-8.8179&
&E+7_DP)+s*(s*(s*(s*(s*(1.4549535E+9_DP*s+4.3648605E+9_DP)+6.23&
&5515E+9_DP)+5.1962625E+9_DP)+2.59813125E+9_DP)+7.2747675E+8_DP&
&)+8.8179E+7_DP)+s*(s*(s*(s*((-6.9837768E+8_DP*s)-1.7459442E+9_DP&
&)-1.9953648E+9_DP)-1.2471030000000001E+9_DP)-4.15701E+8_DP)&
&-5.819814E+7_DP)+s*(s*(s*(2.144142E+8_DP*s+4.288284E+8_DP)+3.6&
&75672E+8_DP)+1.53153E+8_DP)+2.55255E+7_DP)+s*(s*((-4.08408E+7_DP&
&*s)-6.12612E+7_DP)-3.50064E+7_DP)-7.293E+6_DP)+s*(4.5045E+6&
&_DP*s+4.5045E+6_DP)+1.2869999999999998E+6_DP)-2.5025E+5_DP*s-&
&1.25125E+5_DP)+5.005E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(1.06&
&23469999999999E+8_DP*s+4.7805615E+8_DP)+1.0623469999999999E+9_DP&
&)+1.4872858E+9_DP)+1.4196819E+9_DP)+9.464546E+8_DP)+4.368252&
&E+8_DP)+1.33722E+8_DP)+2.45157E+7_DP)+2.0429750000000002E+6_DP&
&)+s*(s*(s*(s*(s*(s*(s*((-4.7805615E+8_DP*s)-1.9122246E+9_DP)-3&
&.7182145E+9_DP)-4.4618574E+9_DP)-3.54920475E+9_DP)-1.8929092E+&
&9_DP)-6.552378E+8_DP)-1.33722E+8_DP)-1.2257849999999999E+7_DP&
&)+s*(s*(s*(s*(s*(s*(9.145422E+8_DP*s+3.2008977E+9_DP)+5.3348295&
&E+9_DP)+5.3348295E+9_DP)+3.3948915E+9_DP)+1.3579566E+9_DP)+3.&
&133746E+8_DP)+3.1977E+7_DP)+s*(s*(s*(s*(s*((-9.69969E+8_DP*s)-&
&2.909907E+9_DP)-4.0415375E+9_DP)-3.23323E+9_DP)-1.5431325E+9_DP&
&)-4.11502E+8_DP)-4.7481E+7_DP)+s*(s*(s*(s*(6.235515E+8_DP*s+&
&1.55887875E+9_DP)+1.7320875E+9_DP)+1.0392525E+9_DP)+3.3067125E&
&+8_DP)+4.40895E+7_DP)+s*(s*(s*((-2.4942060000000002E+8_DP*s)-4&
&.988412E+8_DP)-4.15701E+8_DP)-1.662804E+8_DP)-2.64537E+7_DP)+&
&s*(s*(6.12612E+7_DP*s+9.18918E+7_DP)+5.1051E+7_DP)+1.02102E+7_DP&
&)+s*((-8.7516E+6_DP*s)-8.7516E+6_DP)-2.431E+6_DP)+6.435E+5_DP&
&*s+3.2175E+5_DP)-1.7875E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(5.311735E+&
&7_DP*s+2.1246939999999997E+8_DP)+4.056234E+8_DP)+4.732273E+8_DP&
&)+3.64021E+8_DP)+1.872108E+8_DP)+6.24036E+7_DP)+1.2257849999&
&999999E+7_DP)+1.0815749999999999E+6_DP)+s*(s*(s*(s*(s*(s*((-2.1&
&246939999999997E+8_DP*s)-7.436429E+8_DP)-1.2168702E+9_DP)-1.18&
&306825E+9_DP)-7.28042E+8_DP)-2.808162E+8_DP)-6.24036E+7_DP)-6&
&.128925E+6_DP)+s*(s*(s*(s*(s*(3.556553E+8_DP*s+1.06696590000000&
&01E+9_DP)+1.4549535E+9_DP)+1.1316305E+9_DP)+5.22291E+8_DP)+1.&
&3430340000000002E+8_DP)+1.49226E+7_DP)+s*(s*(s*(s*((-3.23323E+8&
&_DP*s)-8.083075E+8_DP)-8.8179E+8_DP)-5.143775E+8_DP)-1.5827E+&
&8_DP)-2.0349E+7_DP)+s*(s*(s*(1.7320875E+8_DP*s+3.464175E+8_DP&
&)+2.834325E+8_DP)+1.1022375E+8_DP)+1.69575E+7_DP)+s*(s*((-5.54&
&268E+7_DP*s)-8.31402E+7_DP)-4.53492E+7_DP)-8.8179E+6_DP)+s*(1&
&.02102E+7_DP*s+1.02102E+7_DP)+2.7846E+6_DP)-9.724E+5_DP*s-4.8&
&62E+5_DP)+3.575E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**6*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(1.93154E+7_DP*s&
&+6.76039E+7_DP)+1.092063E+8_DP)+1.04006E+8_DP)+6.24036E+7_DP)&
&+2.340135E+7_DP)+5.04735E+6_DP)+4.807E+5_DP)+s*(s*(s*(s*(s*((-&
&6.76039E+7_DP*s)-2.0281169999999998E+8_DP)-2.7301575E+8_DP)-2.&
&08012E+8_DP)-9.36054E+7_DP)-2.340135E+7_DP)-2.523675E+6_DP)+s&
&*(s*(s*(s*(9.69969E+7_DP*s+2.4249225000000002E+8_DP)+2.611455E+&
&8_DP)+1.49226E+8_DP)+4.47678E+7_DP)+5.595975E+6_DP)+s*(s*(s*(&
&(-7.34825E+7_DP*s)-1.4696499999999998E+8_DP)-1.187025E+8_DP)-4&
&.522E+7_DP)-6.783E+6_DP)+s*(s*(3.14925E+7_DP*s+4.723875E+7_DP&
&)+2.543625E+7_DP)+4.845E+6_DP)+s*((-7.5582E+6_DP*s)-7.5582E+6_DP&
&)-2.0349E+6_DP)+9.282E+5_DP*s+4.641E+5_DP)-4.42E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**7*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(5.2003E+6_DP*s+1.5600&
&9E+7_DP)+2.08012E+7_DP)+1.56009E+7_DP)+6.88275E+6_DP)+1.68245&
&E+6_DP)+1.7709999999999998E+5_DP)+s*(s*(s*(s*((-1.56009E+7_DP*&
&s)-3.900225E+7_DP)-4.16024E+7_DP)-2.340135E+7_DP)-6.88275E+6_DP&
&)-8.41225E+5_DP)+s*(s*(s*(1.865325E+7_DP*s+3.73065E+7_DP)+2.&
&98452E+7_DP)+1.1191949999999999E+7_DP)+1.645875E+6_DP)+s*(s*((&
&-1.1305000000000001E+7_DP*s)-1.69575E+7_DP)-9.044E+6_DP)-1.695&
&75E+6_DP)+s*(3.63375E+6_DP*s+3.63375E+6_DP)+9.69E+5_DP)-5.814&
&E+5_DP*s-2.907E+5_DP)+3.57E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**8*(p*(p*(p*(p*(p*(s*(s*(s*(s*(1.04006E+6_DP*s+2.60015E+6_DP&
&)+2.7531E+6_DP)+1.5295E+6_DP)+4.4275E+5_DP)+5.313E+4_DP)+s&
&*(s*(s*((-2.60015E+6_DP*s)-5.2003E+6_DP)-4.12965E+6_DP)-1.5295&
&E+6_DP)-2.2137500000000002E+5_DP)+s*(s*(2.4871E+6_DP*s+3.73065&
&E+6_DP)+1.97505E+6_DP)+3.6575E+5_DP)+s*((-1.1305000000000001E+&
&6_DP*s)-1.1305000000000001E+6_DP)-2.9925E+5_DP)+2.4225E+5_DP*&
&s+1.21125E+5_DP)-1.938E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**9*(p*(p*(p*(p*(s*(s*(s*(1.5295E+5_DP*s+3.059E+5_DP)+2.41&
&5E+5_DP)+8.855E+4_DP)+1.265E+4_DP)+s*(s*((-3.059E+5_DP*s)-4.5&
&885E+5_DP)-2.415E+5_DP)-4.4275E+4_DP)+s*(2.1945E+5_DP*s+2.194&
&5E+5_DP)+5.775E+4_DP)-6.65E+4_DP*s-3.325E+4_DP)+7.125E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**10*(p*(p*(p*(s*(s*(1.61E+4_DP*s+2.415E+4_DP)+1.265E+4_DP&
&)+2.3E+3_DP)+s*((-2.415E+4_DP*s)-2.415E+4_DP)-6.325E+3_DP)+1&
&.155E+4_DP*s+5.775E+3_DP)-1.75E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**11*(p*(p*(s*(1.1499999999999999E+3_DP*s+1.149999999999999&
&9E+3_DP)+3.E+2_DP)-1.1499999999999999E+3_DP*s-5.75E+2_DP)+2.7&
&5E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**12*(p*(5.E+1_DP*s+2.5E+1_DP)-2.5E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**13
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_12(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s&
&*(s*(s*(s*(s*(s*(2.808162E+8_DP*s+1.8253053E+9_DP)+7.3012212E+9&
&_DP)+2.00783583E+10_DP)+4.01567166E+10_DP)+6.02350749E+10_DP)&
&+6.88400856E+10_DP)+6.02350749E+10_DP)+4.01567166E+10_DP)+2.00&
&783583E+10_DP)+7.3012212E+9_DP)+1.8253053E+9_DP)+2.808162E+8_DP&
&)+2.00583E+7_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(s*((-1.8253053E&
&+9_DP*s)-1.09518318E+10_DP)-4.01567166E+10_DP)-1.003917915E+11&
&_DP)-1.807052247E+11_DP)-2.409402996E+11_DP)-2.409402996E+11_DP&
&)-1.807052247E+11_DP)-1.003917915E+11_DP)-4.01567166E+10_DP)&
&-1.09518318E+10_DP)-1.8253053E+9_DP)-1.4040809999999998E+8_DP)&
&+s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(5.256879264E+9_DP*s+2.8912835952E&
&+10_DP)+9.637611984E+10_DP)+2.1684626963999998E+11_DP)+3.46954&
&031424E+11_DP)+4.04779703328E+11_DP)+3.46954031424E+11_DP)+2.1&
&684626963999998E+11_DP)+9.637611984E+10_DP)+2.8912835952E+10_DP&
&)+5.256879264E+9_DP)+4.38073272E+8_DP)+s*(s*(s*(s*(s*(s*(s*(s*&
&(s*((-8.834477652E+9_DP*s)-4.417238826E+10_DP)-1.3251716478E+11&
&_DP)-2.6503432956E+11_DP)-3.7104806138400004E+11_DP)-3.7104806&
&138400004E+11_DP)-2.6503432956E+11_DP)-1.3251716478E+11_DP)-4.&
&417238826E+10_DP)-8.834477652E+9_DP)-8.031343320000001E+8_DP)+&
&s*(s*(s*(s*(s*(s*(s*(s*(9.6026931E+9_DP*s+4.321211895E+10_DP)+1&
&.152323172E+11_DP)+2.0165655509999997E+11_DP)+2.419878661199999&
&8E+11_DP)+2.0165655509999997E+11_DP)+1.152323172E+11_DP)+4.321&
&211895E+10_DP)+9.6026931E+9_DP)+9.6026931E+8_DP)+s*(s*(s*(s*(s&
&*(s*(s*((-7.07107401E+9_DP*s)-2.828429604E+10_DP)-6.599669076E+&
&10_DP)-9.899503614E+10_DP)-9.899503614E+10_DP)-6.599669076E+10&
&_DP)-2.828429604E+10_DP)-7.07107401E+9_DP)-7.8567489E+8_DP)+s&
&*(s*(s*(s*(s*(s*(3.59165664E+9_DP*s+1.257079824E+10_DP)+2.51415&
&9648E+10_DP)+3.14269956E+10_DP)+2.514159648E+10_DP)+1.25707982&
&4E+10_DP)+3.59165664E+9_DP)+4.4895708E+8_DP)+s*(s*(s*(s*(s*((-&
&1.257079824E+9_DP*s)-3.771239472E+9_DP)-6.28539912E+9_DP)-6.28&
&539912E+9_DP)-3.771239472E+9_DP)-1.257079824E+9_DP)-1.79582832&
&E+8_DP)+s*(s*(s*(s*(2.97729432E+8_DP*s+7.4432358E+8_DP)+9.9243&
&144E+8_DP)+7.4432358E+8_DP)+2.97729432E+8_DP)+4.9621572E+7_DP&
&)+s*(s*(s*((-4.59459E+7_DP*s)-9.18918E+7_DP)-9.18918E+7_DP)-4.&
&59459E+7_DP)-9.18918E+6_DP)+s*(s*(4.32432E+6_DP*s+6.48648E+6_DP&
&)+4.32432E+6_DP)+1.0810800000000001E+6_DP)+s*((-2.2113E+5_DP&
&*s)-2.2113E+5_DP)-7.371E+4_DP)+4.914E+3_DP*s+2.457E+3_DP)-2.7&
&E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s&
&*(s*(s*(s*(s*(6.084351E+8_DP*s+3.6506106E+9_DP)+1.204701498E+10&
&_DP)+2.67711444E+10_DP)+4.30250535E+10_DP)+5.16300642E+10_DP)&
&+4.68495027E+10_DP)+3.212537328E+10_DP)+1.64277477E+10_DP)+6.0&
&84351E+9_DP)+1.5444891E+9_DP)+2.4069959999999999E+8_DP)+1.7383&
&86E+7_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(s*((-3.6506106E+9_DP*s)-2.&
&00783583E+10_DP)-6.02350749E+10_DP)-1.204701498E+11_DP)-1.7210&
&0214E+11_DP)-1.807052247E+11_DP)-1.405485081E+11_DP)-8.0313433&
&2E+10_DP)-3.28554954E+10_DP)-9.1265265E+9_DP)-1.5444891E+9_DP&
&)-1.2034979999999999E+8_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(9.6376119&
&84E+9_DP*s+4.818805992E+10_DP)+1.30107761784E+11_DP)+2.3130268&
&761599998E+11_DP)+2.8912835952E+11_DP)+2.60215523568E+11_DP)+1&
&.6865820972E+11_DP)+7.7100895872E+10_DP)+2.3655956688000002E+10&
&_DP)+4.38073272E+9_DP)+3.70677384E+8_DP)+s*(s*(s*(s*(s*(s*(s*(&
&s*((-1.472412942E+10_DP*s)-6.625858239E+10_DP)-1.59020597736000&
&02E+11_DP)-2.4736537425599997E+11_DP)-2.6503432956E+11_DP)-1.9&
&877574717E+11_DP)-1.0306890594E+11_DP)-3.5337910608E+10_DP)-7.&
&228208988E+9_DP)-6.6927861E+8_DP)+s*(s*(s*(s*(s*(s*(s*(1.440403&
&965E+10_DP*s+5.76161586E+10_DP)+1.2099393305999999E+11_DP)+1.6&
&132524407999999E+11_DP)+1.440403965E+11_DP)+8.64242379E+10_DP)&
&+3.360942585E+10_DP)+7.68215448E+9_DP)+7.8567489E+8_DP)+s*(s*(&
&s*(s*(s*(s*((-9.42809868E+9_DP*s)-3.299834538E+10_DP)-5.9397021&
&684E+10_DP)-6.599669076E+10_DP)-4.71404934E+10_DP)-2.121322203&
&E+10_DP)-5.49972423E+9_DP)-6.28539912E+8_DP)+s*(s*(s*(s*(s*(4.&
&19026608E+9_DP*s+1.257079824E+10_DP)+1.885619736E+10_DP)+1.676&
&1064320000002E+10_DP)+8.9791416E+9_DP)+2.69374248E+9_DP)+3.491&
&8884E+8_DP)+s*(s*(s*(s*((-1.257079824E+9_DP*s)-3.14269956E+9_DP&
&)-3.771239472E+9_DP)-2.514159648E+9_DP)-8.9791416E+8_DP)-1.34&
&687124E+8_DP)+s*(s*(s*(2.4810786E+8_DP*s+4.9621572E+8_DP)+4.46&
&59414799999997E+8_DP)+1.98486288E+8_DP)+3.544398E+7_DP)+s*(s*(&
&(-3.06306E+7_DP*s)-4.59459E+7_DP)-2.756754E+7_DP)-6.12612E+6_DP&
&)+s*(2.16216E+6_DP*s+2.16216E+6_DP)+6.48648E+5_DP)-7.371E+4_DP&
&*s-3.6855E+4_DP)+8.190000000000001E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s&
&*(s*(s*(7.3012212E+8_DP*s+4.01567166E+9_DP)+1.1473347599999999E&
&+10_DP)+2.151252675E+10_DP)+2.8683369E+10_DP)+2.810970162E+10_DP&
&)+2.044341936E+10_DP)+1.09518318E+10_DP)+4.212243E+9_DP)+1.&
&1032064999999999E+9_DP)+1.7651304E+8_DP)+1.3037895E+7_DP)+s*(s&
&*(s*(s*(s*(s*(s*(s*(s*((-4.01567166E+9_DP*s)-2.00783583E+10_DP)&
&-5.16300642E+10_DP)-8.6050107E+10_DP)-1.003917915E+11_DP)-8.43&
&2910486E+10_DP)-5.11085484E+10_DP)-2.19036636E+10_DP)-6.318364&
&5E+9_DP)-1.1032064999999999E+9_DP)-8.825652E+7_DP)+s*(s*(s*(s*&
&(s*(s*(s*(s*(9.637611984E+9_DP*s+4.3369253928E+10_DP)+9.9129723&
&26399999E+10_DP)+1.4456417976E+11_DP)+1.4456417976E+11_DP)+1.0&
&1194925832E+11_DP)+4.9064206464E+10_DP)+1.5770637792E+10_DP)+3&
&.03281496E+9_DP)+2.6476956E+8_DP)+s*(s*(s*(s*(s*(s*(s*((-1.3251&
&716478E+10_DP*s)-5.3006865912E+10_DP)-1.0601373182400001E+11_DP&
&)-1.3251716478E+11_DP)-1.1043097065E+11_DP)-6.1841343564E+10_DP&
&)-2.2487761296E+10_DP)-4.818805992E+9_DP)-4.6334673E+8_DP)+s&
&*(s*(s*(s*(s*(s*(1.152323172E+10_DP*s+4.033131102E+10_DP)+6.913&
&939032E+10_DP)+7.202019825E+10_DP)+4.80134655E+10_DP)+2.016565&
&551E+10_DP)+4.88864376E+9_DP)+5.2378326E+8_DP)+s*(s*(s*(s*(s*(&
&(-6.599669076E+9_DP*s)-1.9799007227999998E+10_DP)-2.828429604E+&
&10_DP)-2.35702467E+10_DP)-1.178512335E+10_DP)-3.299834538E+9_DP&
&)-3.99979944E+8_DP)+s*(s*(s*(s*(2.514159648E+9_DP*s+6.2853991&
&2E+9_DP)+7.18331328E+9_DP)+4.4895708E+9_DP)+1.4965235999999998&
&E+9_DP)+2.0951330399999998E+8_DP)+s*(s*(s*((-6.28539912E+8_DP*&
&s)-1.257079824E+9_DP)-1.077496992E+9_DP)-4.4895708E+8_DP)-7.48&
&2618E+7_DP)+s*(s*(9.9243144E+7_DP*s+1.48864716E+8_DP)+8.506555&
&199999999E+7_DP)+1.772199E+7_DP)+s*((-9.18918E+6_DP*s)-9.18918&
&E+6_DP)-2.62548E+6_DP)+4.32432E+5_DP*s+2.1621599999999996E+5_DP&
&)-7.371E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(s&
&*(5.7366738E+8_DP*s+2.8683369E+9_DP)+7.17084225E+9_DP)+1.14733&
&47599999999E+10_DP)+1.27771371E+10_DP)+1.0221709679999999E+10_DP&
&)+5.8971402E+9_DP)+2.406996E+9_DP)+6.619239E+8_DP)+1.1032064&
&999999999E+8_DP)+8.436285E+6_DP)+s*(s*(s*(s*(s*(s*(s*(s*((-2.86&
&83369E+9_DP*s)-1.290751605E+10_DP)-2.8683369E+10_DP)-4.0156716&
&6E+10_DP)-3.83314113E+10_DP)-2.55542742E+10_DP)-1.179428039999&
&9998E+10_DP)-3.610494E+9_DP)-6.619239E+8_DP)-5.5160325E+7_DP)&
&+s*(s*(s*(s*(s*(s*(s*(6.195607704E+9_DP*s+2.4782430815999998E+10&
&_DP)+4.818805992E+10_DP)+5.7825671904E+10_DP)+4.599769356E+10_DP&
&)+2.4532103232E+10_DP)+8.491881887999999E+9_DP)+1.73303712E+&
&9_DP)+1.58861736E+8_DP)+s*(s*(s*(s*(s*(s*((-7.572409416E+9_DP*&
&s)-2.6503432956E+10_DP)-4.417238826E+10_DP)-4.417238826E+10_DP&
&)-2.810970162E+10_DP)-1.1243880648E+10_DP)-2.594741688E+9_DP)-&
&2.6476956E+8_DP)+s*(s*(s*(s*(s*(5.76161586E+9_DP*s+1.728484758E&
&+10_DP)+2.400673275E+10_DP)+1.92053862E+10_DP)+9.16620705E+9_DP&
&)+2.44432188E+9_DP)+2.8203714E+8_DP)+s*(s*(s*(s*((-2.82842960&
&39999995E+9_DP*s)-7.07107401E+9_DP)-7.8567489E+9_DP)-4.7140493&
&4E+9_DP)-1.4999247899999998E+9_DP)-1.99989972E+8_DP)+s*(s*(s*(&
&8.9791416E+8_DP*s+1.79582832E+9_DP)+1.4965235999999998E+9_DP)+&
&5.9860944E+8_DP)+9.523332E+7_DP)+s*(s*((-1.79582832E+8_DP*s)-2&
&.69374248E+8_DP)-1.4965235999999998E+8_DP)-2.9930472E+7_DP)+s*&
&(2.1266387999999997E+7_DP*s+2.1266387999999997E+7_DP)+5.90733E+&
&6_DP)-1.31274E+6_DP*s-6.5637E+5_DP)+3.0888000000000004E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(3.18&
&7041E+8_DP*s+1.4341684500000002E+9_DP)+3.1290948E+9_DP)+4.2590&
&457E+9_DP)+3.9314268E+9_DP)+2.5273458E+9_DP)+1.1232648E+9_DP)&
&+3.3096195E+8_DP)+5.840505E+7_DP)+4.686825E+6_DP)+s*(s*(s*(s*(&
&s*(s*(s*((-1.4341684500000002E+9_DP*s)-5.7366738E+9_DP)-1.09518&
&318E+10_DP)-1.27771371E+10_DP)-9.828567E+9_DP)-5.0546916E+9_DP&
&)-1.6848972E+9_DP)-3.3096195E+8_DP)-2.9202525E+7_DP)+s*(s*(s*&
&(s*(s*(s*(2.7536034239999996E+9_DP*s+9.637611984E+9_DP)+1.57706&
&37792E+10_DP)+1.533256452E+10_DP)+9.43542432E+9_DP)+3.63937795&
&19999997E+9_DP)+8.08750656E+8_DP)+7.9430868E+7_DP)+s*(s*(s*(s*&
&(s*((-2.9448258839999997E+9_DP*s)-8.834477652E+9_DP)-1.20470149&
&8E+10_DP)-9.36990054E+9_DP)-4.32456948E+9_DP)-1.11203215200000&
&01E+9_DP)-1.2355912800000002E+8_DP)+s*(s*(s*(s*(1.9205386200000&
&002E+9_DP*s+4.80134655E+9_DP)+5.2378326E+9_DP)+3.05540235E+9_DP&
&)+9.401238E+8_DP)+1.2087306E+8_DP)+s*(s*(s*((-7.8567489E+8_DP&
&*s)-1.57134978E+9_DP)-1.28564982E+9_DP)-4.9997493E+8_DP)-7.69&
&1922E+7_DP)+s*(s*(1.9953648E+8_DP*s+2.9930472E+8_DP)+1.6325711&
&999999998E+8_DP)+3.174444E+7_DP)+s*((-2.9930472E+7_DP*s)-2.993&
&0472E+7_DP)-8.162856E+6_DP)+2.362932E+6_DP*s+1.181466000000000&
&2E+6_DP)-7.293E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**6*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(1.3037895E&
&+8_DP*s+5.215158E+8_DP)+9.828567E+8_DP)+1.1232648E+9_DP)+8.42&
&4486E+8_DP)+4.212243E+8_DP)+1.3627845E+8_DP)+2.59578E+7_DP)+2&
&.220075E+6_DP)+s*(s*(s*(s*(s*(s*((-5.215158E+8_DP*s)-1.8253053E&
&+9_DP)-2.9485701E+9_DP)-2.808162E+9_DP)-1.6848972E+9_DP)-6.31&
&83645E+8_DP)-1.3627845E+8_DP)-1.29789E+7_DP)+s*(s*(s*(s*(s*(8.&
&76146544E+8_DP*s+2.628439632E+9_DP)+3.53828412E+9_DP)+2.695835&
&52E+9_DP)+1.2131259840000001E+9_DP)+3.0328149600000004E+8_DP)+&
&3.2706828E+7_DP)+s*(s*(s*(s*((-8.031343320000001E+8_DP*s)-2.007&
&83583E+9_DP)-2.16228474E+9_DP)-1.2355912799999999E+9_DP)-3.706&
&77384E+8_DP)-4.6334673E+7_DP)+s*(s*(s*(4.3648605E+8_DP*s+8.729&
&721E+8_DP)+7.0509285E+8_DP)+2.686068E+8_DP)+4.029102E+7_DP)+s&
&*(s*((-1.4284998E+8_DP*s)-2.1427497E+8_DP)-1.1537883E+8_DP)-2.&
&197692E+7_DP)+s*(2.720952E+7_DP*s+2.720952E+7_DP)+7.32564E+6_DP&
&)-2.7209520000000004E+6_DP*s-1.360476E+6_DP)+1.07406E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**7*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(4.01166E+7_DP*s&
&+1.4040809999999998E+8_DP)+2.2465296E+8_DP)+2.1061215E+8_DP)+1&
&.2388950000000001E+8_DP)+4.542615E+7_DP)+9.5634E+6_DP)+8.8803E&
&+5_DP)+s*(s*(s*(s*(s*((-1.4040809999999998E+8_DP*s)-4.212243E+8&
&_DP)-5.616324E+8_DP)-4.212243E+8_DP)-1.8583425E+8_DP)-4.54261&
&5E+7_DP)-4.7817E+6_DP)+s*(s*(s*(s*(2.02187664E+8_DP*s+5.054691&
&6E+8_DP)+5.39167104E+8_DP)+3.0328149600000004E+8_DP)+8.920044E&
&+7_DP)+1.0902276000000002E+7_DP)+s*(s*(s*((-1.5444891E+8_DP*s)&
&-3.0889782E+8_DP)-2.4711825600000004E+8_DP)-9.2669346E+7_DP)-1&
&.3627845E+7_DP)+s*(s*(6.71517E+7_DP*s+1.0072755E+8_DP)+5.37213&
&6E+7_DP)+1.0072755E+7_DP)+s*((-1.648269E+7_DP*s)-1.648269E+7_DP&
&)-4.395384E+6_DP)+2.09304E+6_DP*s+1.04652E+6_DP)-1.046520000&
&0000001E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**8*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(9.36054E+6_DP*s+2.808&
&162E+7_DP)+3.716685E+7_DP)+2.7531E+7_DP)+1.195425E+7_DP)+2.86&
&902E+6_DP)+2.9601E+5_DP)+s*(s*(s*(s*((-2.808162E+7_DP*s)-7.020&
&405E+7_DP)-7.43337E+7_DP)-4.12965E+7_DP)-1.195425E+7_DP)-1.43&
&451E+6_DP)+s*(s*(s*(3.3697943999999996E+7_DP*s+6.73958879999999&
&9E+7_DP)+5.352026400000001E+7_DP)+1.982232E+7_DP)+2.86902E+6_DP&
&)+s*(s*((-2.0593188E+7_DP*s)-3.0889782000000005E+7_DP)-1.6353&
&414E+7_DP)-3.02841E+6_DP)+s*(6.71517E+6_DP*s+6.71517E+6_DP)+1&
&.7775449999999998E+6_DP)-1.098846E+6_DP*s-5.49423E+5_DP)+6.976&
&8E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**9*(p*(p*(p*(p*(p*(s*(s*(s*(s*(1.65186E+6_DP*s+4.12965E+6_DP&
&)+4.347E+6_DP)+2.39085E+6_DP)+6.831E+5_DP)+8.073E+4_DP)+s*&
&(s*(s*((-4.12965E+6_DP*s)-8.2593E+6_DP)-6.5205E+6_DP)-2.39085E&
&+6_DP)-3.4155E+5_DP)+s*(s*(3.9644640000000003E+6_DP*s+5.946696&
&E+6_DP)+3.12984E+6_DP)+5.73804E+5_DP)+s*((-1.8170460000000002E&
&+6_DP*s)-1.8170460000000002E+6_DP)-4.7817E+5_DP)+3.9501E+5_DP&
&*s+1.97505E+5_DP)-3.2319000000000003E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**10*(p*(p*(p*(p*(s*(s*(s*(2.1735000000000002E+5_DP*s+4.347&
&E+5_DP)+3.4155E+5_DP)+1.242E+5_DP)+1.755E+4_DP)+s*(s*((-4.347&
&E+5_DP*s)-6.5205E+5_DP)-3.4155E+5_DP)-6.21E+4_DP)+s*(3.129840&
&0000000004E+5_DP*s+3.1298400000000004E+5_DP)+8.197200000000001E&
&+4_DP)-9.5634E+4_DP*s-4.7817E+4_DP)+1.0395000000000001E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**11*(p*(p*(p*(s*(s*(2.07E+4_DP*s+3.105E+4_DP)+1.62E+4_DP&
&)+2.925E+3_DP)+s*((-3.105E+4_DP*s)-3.105E+4_DP)-8.1E+3_DP)+1.&
&4904E+4_DP*s+7.452000000000001E+3_DP)-2.2769999999999999E+3_DP&
&)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**12*(p*(p*(s*(1.35E+3_DP*s+1.35E+3_DP)+3.5100000000000003&
&E+2_DP)-1.35E+3_DP*s-6.75E+2_DP)+3.24E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**13*(p*(5.4E+1_DP*s+2.7E+1_DP)-2.7E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**14
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_13(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s&
&*(s*(s*(s*(s*(s*(s*(s*(1.1633814E+9_DP*s+8.1436698E+9_DP)+3.528&
&92358E+10_DP)+1.058677074E+11_DP)+2.3290895628000002E+11_DP)+3&
&.881815938E+11_DP)+4.990906206E+11_DP)+4.990906206E+11_DP)+3.8&
&81815938E+11_DP)+2.3290895628000002E+11_DP)+1.058677074E+11_DP&
&)+3.52892358E+10_DP)+8.1436698E+9_DP)+1.1633814E+9_DP)+7.75587&
&6E+7_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(s*((-8.1436698E+9_DP*&
&s)-5.29338537E+10_DP)-2.117354148E+11_DP)-5.822723907E+11_DP)-&
&1.1645447814000001E+12_DP)-1.7468171721E+12_DP)-1.9963624823999&
&998E+12_DP)-1.7468171721E+12_DP)-1.1645447814000001E+12_DP)-5.&
&822723907E+11_DP)-2.117354148E+11_DP)-5.29338537E+10_DP)-8.143&
&6698E+9_DP)-5.816907E+8_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(2.&
&54866703E+10_DP*s+1.529200218E+11_DP)+5.607067466E+11_DP)+1.40&
&17668665E+12_DP)+2.5231803597E+12_DP)+3.3642404796E+12_DP)+3.3&
&642404796E+12_DP)+2.5231803597E+12_DP)+1.4017668665E+12_DP)+5.&
&607067466E+11_DP)+1.529200218E+11_DP)+2.54866703E+10_DP)+1.960&
&5131E+9_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(s*((-4.70523144E+10_DP*s&
&)-2.587877292E+11_DP)-8.62625764E+11_DP)-1.940907969E+12_DP)-3&
&.1054527504E+12_DP)-3.6230282088E+12_DP)-3.1054527504E+12_DP)-&
&1.940907969E+12_DP)-8.62625764E+11_DP)-2.587877292E+11_DP)-4.7&
&0523144E+10_DP)-3.9210262E+9_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(5.6&
&933300424E+10_DP*s+2.8466650212E+11_DP)+8.5399950636E+11_DP)+1&
&.70799901272E+12_DP)+2.391198617808E+12_DP)+2.391198617808E+12_DP&
&)+1.70799901272E+12_DP)+8.5399950636E+11_DP)+2.8466650212E+1&
&1_DP)+5.6933300424E+10_DP)+5.175754584E+9_DP)+s*(s*(s*(s*(s*(s&
&*(s*(s*((-4.744441702E+10_DP*s)-2.1349987658999997E+11_DP)-5.69&
&33300424E+11_DP)-9.9633275742E+11_DP)-1.195599308904E+12_DP)-9&
&.9633275742E+11_DP)-5.6933300424E+11_DP)-2.1349987658999997E+11&
&_DP)-4.744441702E+10_DP)-4.744441702E+9_DP)+s*(s*(s*(s*(s*(s*(&
&s*(2.784780999E+10_DP*s+1.1139123996E+11_DP)+2.5991289324E+11_DP&
&)+3.8986933986E+11_DP)+3.8986933986E+11_DP)+2.5991289324E+11_DP&
&)+1.1139123996E+11_DP)+2.784780999E+10_DP)+3.09420111E+9_DP&
&)+s*(s*(s*(s*(s*(s*((-1.1573115839999999E+10_DP*s)-4.050590544E+&
&10_DP)-8.101181088E+10_DP)-1.012647636E+11_DP)-8.101181088E+10&
&_DP)-4.050590544E+10_DP)-1.1573115839999999E+10_DP)-1.44663948&
&E+9_DP)+s*(s*(s*(s*(s*(3.37549212E+9_DP*s+1.012647636E+10_DP)+&
&1.68774606E+10_DP)+1.68774606E+10_DP)+1.012647636E+10_DP)+3.37&
&549212E+9_DP)+4.8221316E+8_DP)+s*(s*(s*(s*((-6.750984240000001E&
&+8_DP*s)-1.68774606E+9_DP)-2.25032808E+9_DP)-1.68774606E+9_DP&
&)-6.750984240000001E+8_DP)-1.12516404E+8_DP)+s*(s*(s*(8.882874E&
&+7_DP*s+1.7765747999999998E+8_DP)+1.7765747999999998E+8_DP)+8.&
&882874E+7_DP)+1.7765748E+7_DP)+s*(s*((-7.17808E+6_DP*s)-1.0767&
&12E+7_DP)-7.17808E+6_DP)-1.79452E+6_DP)+s*(3.1668E+5_DP*s+3.1&
&668E+5_DP)+1.0556000000000001E+5_DP)-6.09E+3_DP*s-3.045E+3_DP&
&)+2.9E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s&
&*(s*(s*(s*(s*(s*(s*(2.7145566E+9_DP*s+1.76446179E+10_DP)+6.3520&
&62444E+10_DP)+1.5527263752E+11_DP)+2.77272567E+11_DP)+3.743179&
&6545E+11_DP)+3.881815938E+11_DP)+3.1054527504E+11_DP)+1.905618&
&7332000002E+11_DP)+8.82230895E+10_DP)+2.98601226E+10_DP)+6.980&
&2884E+9_DP)+1.0082638799999999E+9_DP)+6.7863915E+7_DP)+s*(s*(s&
&*(s*(s*(s*(s*(s*(s*(s*(s*((-1.76446179E+10_DP*s)-1.058677074E+11&
&_DP)-3.4936343442E+11_DP)-7.763631876E+11_DP)-1.2477265515E+12&
&_DP)-1.4972718618E+12_DP)-1.3586355782999998E+12_DP)-9.3163582&
&512E+11_DP)-4.764046833E+11_DP)-1.7644617899999998E+11_DP)-4.4&
&7901839E+10_DP)-6.9802884E+9_DP)-5.0413194E+8_DP)+s*(s*(s*(s*(&
&s*(s*(s*(s*(s*(s*(5.09733406E+10_DP*s+2.803533733E+11_DP)+8.410&
&601199E+11_DP)+1.6821202398E+12_DP)+2.403028914E+12_DP)+2.5231&
&803597E+12_DP)+1.9624736131E+12_DP)+1.1214134932E+12_DP)+4.587&
&600654E+11_DP)+1.274333515E+11_DP)+2.15656441E+10_DP)+1.680439&
&8E+9_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*((-8.62625764E+10_DP*s)-4.31&
&312882E+11_DP)-1.1645447814000001E+12_DP)-2.0703018335999998E+1&
&2_DP)-2.587877292E+12_DP)-2.3290895628E+12_DP)-1.509595087E+12&
&_DP)-6.901006112E+11_DP)-2.117354148E+11_DP)-3.9210262E+10_DP&
&)-3.3177914E+9_DP)+s*(s*(s*(s*(s*(s*(s*(s*(9.488883404E+10_DP*s&
&+4.2699975318E+11_DP)+1.024799407632E+12_DP)+1.5941324118720002&
&E+12_DP)+1.70799901272E+12_DP)+1.28099925954E+12_DP)+6.6422183&
&828E+11_DP)+2.27733201696E+11_DP)+4.6581791256000005E+10_DP)+4&
&.31312882E+9_DP)+s*(s*(s*(s*(s*(s*(s*((-7.116662553E+10_DP*s)-2&
&.8466650212E+11_DP)-5.97799654452E+11_DP)-7.970662059360001E+11&
&_DP)-7.116662553E+11_DP)-4.2699975318E+11_DP)-1.6605545957E+11&
&_DP)-3.7955533616E+10_DP)-3.881815938E+9_DP)+s*(s*(s*(s*(s*(s*&
&(3.713041332E+10_DP*s+1.2995644662E+11_DP)+2.3392160391599998E+&
&11_DP)+2.5991289324E+11_DP)+1.856520666E+11_DP)+8.354342997E+1&
&0_DP)+2.165940777E+10_DP)+2.475360888E+9_DP)+s*(s*(s*(s*(s*((-&
&1.3501968479999998E+10_DP*s)-4.050590544E+10_DP)-6.075885816E+1&
&0_DP)-5.400787392E+10_DP)-2.89327896E+10_DP)-8.67983688E+9_DP&
&)-1.12516404E+9_DP)+s*(s*(s*(s*(3.37549212E+9_DP*s+8.4387303E+9&
&_DP)+1.012647636E+10_DP)+6.75098424E+9_DP)+2.4110658E+9_DP)+3&
&.6165987E+8_DP)+s*(s*(s*((-5.6258202E+8_DP*s)-1.12516404E+9_DP&
&)-1.0126476359999999E+9_DP)-4.50065616E+8_DP)-8.036886E+7_DP)+&
&s*(s*(5.921916E+7_DP*s+8.882874E+7_DP)+5.3297244E+7_DP)+1.1843&
&831999999999E+7_DP)+s*((-3.58904E+6_DP*s)-3.58904E+6_DP)-1.076&
&712E+6_DP)+1.0556000000000001E+5_DP*s+5.278E+4_DP)-1.014999999&
&9999999E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s&
&*(s*(s*(s*(s*(3.52892358E+9_DP*s+2.117354148E+10_DP)+6.65454160&
&8E+10_DP)+1.3863628349999998E+11_DP)+2.0795442525E+11_DP)+2.32&
&90895628000002E+11_DP)+1.9761972048E+11_DP)+1.2704124887999999E&
&+11_DP)+6.10775235E+10_DP)+2.1328659E+10_DP)+5.11887816E+9_DP&
&)+7.5619791E+8_DP)+5.1895935E+7_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(&
&s*((-2.117354148E+10_DP*s)-1.1645447814000001E+11_DP)-3.3272708&
&04E+11_DP)-6.2386327575E+11_DP)-8.31817701E+11_DP)-8.151813469&
&8E+11_DP)-5.9285916144E+11_DP)-3.176031222E+11_DP)-1.221550469&
&9999999E+11_DP)-3.19929885E+10_DP)-5.11887816E+9_DP)-3.7809895&
&5E+8_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(5.607067466E+10_DP*s+2.8035&
&33733E+11_DP)+7.209086742E+11_DP)+1.201514457E+12_DP)+1.401766&
&8665E+12_DP)+1.1774841678600001E+12_DP)+7.136267684E+11_DP)+3.&
&058400436E+11_DP)+8.82230895E+10_DP)+1.5404031499999998E+10_DP&
&)+1.2323225200000001E+9_DP)+s*(s*(s*(s*(s*(s*(s*(s*((-8.62625764&
&E+10_DP*s)-3.881815938E+11_DP)-8.872722144E+11_DP)-1.293938646&
&E+12_DP)-1.293938646E+12_DP)-9.057570522E+11_DP)-4.391549344E+&
&11_DP)-1.411569432E+11_DP)-2.7145566E+10_DP)-2.369851E+9_DP)+&
&s*(s*(s*(s*(s*(s*(s*(8.5399950636E+10_DP*s+3.41599802544E+11_DP&
&)+6.83199605088E+11_DP)+8.5399950636E+11_DP)+7.116662553E+11_DP&
&)+3.9853310296800004E+11_DP)+1.4492112835200002E+11_DP)+3.1054&
&527504E+10_DP)+2.98601226E+9_DP)+s*(s*(s*(s*(s*(s*((-5.69333004&
&24E+10_DP*s)-1.9926655148400002E+11_DP)-3.41599802544E+11_DP)-&
&3.5583312765E+11_DP)-2.3722208509999998E+11_DP)-9.9633275742E+1&
&0_DP)-2.4153521392E+10_DP)-2.587877292E+9_DP)+s*(s*(s*(s*(s*(2&
&.5991289324E+10_DP*s+7.7973867972E+10_DP)+1.1139123996E+11_DP)&
&+9.28260333E+10_DP)+4.641301665E+10_DP)+1.2995644662E+10_DP)+1&
&.5752296559999998E+9_DP)+s*(s*(s*(s*((-8.101181087999999E+9_DP*&
&s)-2.025295272E+10_DP)-2.314623168E+10_DP)-1.44663948E+10_DP)-&
&4.8221316E+9_DP)-6.750984240000001E+8_DP)+s*(s*(s*(1.68774606E+&
&9_DP*s+3.37549212E+9_DP)+2.89327896E+9_DP)+1.2055329E+9_DP)+2&
&.0092215000000002E+8_DP)+s*(s*((-2.25032808E+8_DP*s)-3.37549212&
&00000004E+8_DP)-1.92885264E+8_DP)-4.018443E+7_DP)+s*(1.7765748&
&E+7_DP*s+1.7765748E+7_DP)+5.075928E+6_DP)-7.17808E+5_DP*s-3.5&
&8904E+5_DP)+1.0555999999999999E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s&
&*(s*(s*(3.02479164E+9_DP*s+1.663635402E+10_DP)+4.62120945E+10_DP&
&)+8.31817701E+10_DP)+1.058677074E+11_DP)+9.880986024E+10_DP)&
&+6.840682632E+10_DP)+3.4901442E+10_DP)+1.27971954E+10_DP)+3.19&
&929885E+9_DP)+4.8930453E+8_DP)+3.459729E+7_DP)+s*(s*(s*(s*(s*(&
&s*(s*(s*(s*((-1.663635402E+10_DP*s)-8.31817701E+10_DP)-2.079544&
&2525E+11_DP)-3.327270804E+11_DP)-3.705369759E+11_DP)-2.9642958&
&072E+11_DP)-1.710170658E+11_DP)-6.9802884E+10_DP)-1.91957931E+&
&10_DP)-3.19929885E+9_DP)-2.4465226499999998E+8_DP)+s*(s*(s*(s*&
&(s*(s*(s*(s*(4.00504819E+10_DP*s+1.8022716855E+11_DP)+4.0050481&
&9E+11_DP)+5.607067466E+11_DP)+5.352200763E+11_DP)+3.568133842E&
&+11_DP)+1.646831004E+11_DP)+5.0413194E+10_DP)+9.2424189E+9_DP&
&)+7.70201575E+8_DP)+s*(s*(s*(s*(s*(s*(s*((-5.54545134E+10_DP*s)&
&-2.218180536E+11_DP)-4.31312882E+11_DP)-5.175754584E+11_DP)-4.&
&11707751E+11_DP)-2.1957746720000001E+11_DP)-7.60075848E+10_DP)&
&-1.5511752E+10_DP)-1.4219105999999998E+9_DP)+s*(s*(s*(s*(s*(s*(&
&4.8799971791999996E+10_DP*s+1.70799901272E+11_DP)+2.8466650212E&
&+11_DP)+2.8466650212E+11_DP)+1.8115141044E+11_DP)+7.2460564176&
&00001E+10_DP)+1.6721668656E+10_DP)+1.70629272E+9_DP)+s*(s*(s*(&
&s*(s*((-2.8466650212E+10_DP*s)-8.5399950636E+10_DP)-1.186110425&
&4999999E+11_DP)-9.488883404E+10_DP)-4.528785261E+10_DP)-1.2076&
&760696E+10_DP)-1.3934723880000002E+9_DP)+s*(s*(s*(s*(1.11391239&
&96E+10_DP*s+2.784780999E+10_DP)+3.09420111E+10_DP)+1.856520666&
&E+10_DP)+5.90711121E+9_DP)+7.876148279999999E+8_DP)+s*(s*(s*((&
&-2.89327896E+9_DP*s)-5.78655792E+9_DP)-4.8221316E+9_DP)-1.9288&
&5264E+9_DP)-3.0686292E+8_DP)+s*(s*(4.8221316E+8_DP*s+7.2331974&
&E+8_DP)+4.018443E+8_DP)+8.036886E+7_DP)+s*((-4.8221316E+7_DP*&
&s)-4.8221316E+7_DP)-1.339481E+7_DP)+2.537964E+6_DP*s+1.2689820&
&000000002E+6_DP)-5.1272E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(s&
&*(1.84848378E+9_DP*s+9.2424189E+9_DP)+2.26859373E+10_DP)+3.528&
&92358E+10_DP)+3.80037924E+10_DP)+2.931721128E+10_DP)+1.6287339&
&6E+10_DP)+6.3985977E+9_DP)+1.69374645E+9_DP)+2.7183585E+8_DP)&
&+2.003001E+7_DP)+s*(s*(s*(s*(s*(s*(s*(s*((-9.2424189E+9_DP*s)-4&
&.159088505E+10_DP)-9.07437492E+10_DP)-1.235123253E+11_DP)-1.14&
&01137720000001E+11_DP)-7.32930282E+10_DP)-3.25746792E+10_DP)-9&
&.59789655E+9_DP)-1.69374645E+9_DP)-1.35917925E+8_DP)+s*(s*(s*(&
&s*(s*(s*(s*(2.002524095E+10_DP*s+8.01009638E+10_DP)+1.529200218&
&E+11_DP)+1.784066921E+11_DP)+1.3723591699999999E+11_DP)+7.0578&
&4716E+10_DP)+2.35261572E+10_DP)+4.62120945E+9_DP)+4.07753775E+&
&8_DP)+s*(s*(s*(s*(s*(s*((-2.46464504E+10_DP*s)-8.62625764E+10_DP&
&)-1.411569432E+11_DP)-1.3723591699999999E+11_DP)-8.4452872E+1&
&0_DP)-3.25746792E+10_DP)-7.2388176E+9_DP)-7.109553E+8_DP)+s*(&
&s*(s*(s*(s*(1.8977766808E+10_DP*s+5.6933300424E+10_DP)+7.763631&
&876E+10_DP)+6.038380348E+10_DP)+2.786944776E+10_DP)+7.16642942&
&3999999E+9_DP)+7.96269936E+8_DP)+s*(s*(s*(s*((-9.488883404E+9_DP&
&*s)-2.372220851E+10_DP)-2.587877292E+10_DP)-1.509595087E+10_DP&
&)-4.64490796E+9_DP)-5.97202452E+8_DP)+s*(s*(s*(3.09420111E+9_DP&
&*s+6.18840222E+9_DP)+5.06323818E+9_DP)+1.9690370699999998E+9&
&_DP)+3.0292878E+8_DP)+s*(s*((-6.4295088E+8_DP*s)-9.6442632E+8_DP&
&)-5.2605072E+8_DP)-1.0228763999999999E+8_DP)+s*(8.036886E+7_DP&
&*s+8.036886E+7_DP)+2.191878E+7_DP)-5.357924000000001E+6_DP*&
&s-2.6789620000000003E+6_DP)+1.40998E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**6*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(8.40&
&2199E+8_DP*s+3.78098955E+9_DP)+8.1436698E+9_DP)+1.08582264E+10&
&_DP)+9.77240376E+9_DP)+6.10775235E+9_DP)+2.6347167E+9_DP)+7.5&
&27762E+8_DP)+1.2876435E+8_DP)+1.0015004999999999E+7_DP)+s*(s*(&
&s*(s*(s*(s*(s*((-3.78098955E+9_DP*s)-1.51239582E+10_DP)-2.85028&
&443E+10_DP)-3.25746792E+10_DP)-2.44310094E+10_DP)-1.2215504699&
&999999E+10_DP)-3.95207505E+9_DP)-7.527762E+8_DP)-6.4382175E+7_DP&
&)+s*(s*(s*(s*(s*(s*(7.2819058E+9_DP*s+2.54866703E+10_DP)+4.1&
&1707751E+10_DP)+3.9210262E+10_DP)+2.35261572E+10_DP)+8.8223089&
&5E+9_DP)+1.90285095E+9_DP)+1.812239E+8_DP)+s*(s*(s*(s*(s*((-7.&
&8420524E+9_DP*s)-2.35261572E+10_DP)-3.1669827E+10_DP)-2.412939&
&2E+10_DP)-1.08582264E+10_DP)-2.7145566E+9_DP)-2.927463E+8_DP)&
&+s*(s*(s*(s*(5.175754584E+9_DP*s+1.293938646E+10_DP)+1.39347238&
&8E+10_DP)+7.96269936E+9_DP)+2.388809808E+9_DP)+2.98601226E+8_DP&
&)+s*(s*(s*((-2.15656441E+9_DP*s)-4.31312882E+9_DP)-3.48368097&
&E+9_DP)-1.3271165599999998E+9_DP)-1.99067484E+8_DP)+s*(s*(5.62&
&58202E+8_DP*s+8.4387303E+8_DP)+4.5439317E+8_DP)+8.655108E+7_DP&
&)+s*((-8.767512E+7_DP*s)-8.767512E+7_DP)-2.360484E+7_DP)+7.30&
&626E+6_DP*s+3.65313E+6_DP)-2.43542E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**7*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(2.9084535E&
&+8_DP*s+1.1633814E+9_DP)+2.17164528E+9_DP)+2.44310094E+9_DP)+&
&1.79639775E+9_DP)+8.782389E+8_DP)+2.773386E+8_DP)+5.150574E+7_DP&
&)+4.292145E+6_DP)+s*(s*(s*(s*(s*(s*((-1.1633814E+9_DP*s)-4.0&
&718349E+9_DP)-6.51493584E+9_DP)-6.10775235E+9_DP)-3.5927955E+9&
&_DP)-1.31735835E+9_DP)-2.773386E+8_DP)-2.575287E+7_DP)+s*(s*(&
&s*(s*(s*(1.9605131E+9_DP*s+5.8815393E+9_DP)+7.8420524E+9_DP)+5&
&.8815393E+9_DP)+2.59479675E+9_DP)+6.3428365E+8_DP)+6.67667E+7_DP&
&)+s*(s*(s*(s*((-1.8097044E+9_DP*s)-4.524261E+9_DP)-4.8258784&
&E+9_DP)-2.7145566E+9_DP)-7.98399E+8_DP)-9.75821E+7_DP)+s*(s*(&
&s*(9.9533742E+8_DP*s+1.9906748400000002E+9_DP)+1.592539872E+9_DP&
&)+5.97202452E+8_DP)+8.782389E+7_DP)+s*(s*((-3.3177914E+8_DP*&
&s)-4.9766871E+8_DP)-2.6542331199999997E+8_DP)-4.976687099999999&
&6E+7_DP)+s*(6.491331E+7_DP*s+6.491331E+7_DP)+1.7310216E+7_DP)&
&-6.74424E+6_DP*s-3.37212E+6_DP)+2.8101E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**8*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(7.755876E+7_DP*&
&s+2.7145566E+8_DP)+4.3113546E+8_DP)+3.991995E+8_DP)+2.31115499&
&99999997E+8_DP)+8.320158E+7_DP)+1.716858E+7_DP)+1.56078E+6_DP&
&)+s*(s*(s*(s*(s*((-2.7145566E+8_DP*s)-8.1436698E+8_DP)-1.077838&
&6499999999E+9_DP)-7.98399E+8_DP)-3.4667325E+8_DP)-8.320158E+7_DP&
&)-8.58429E+6_DP)+s*(s*(s*(s*(3.9210262E+8_DP*s+9.8025655E+8_DP&
&)+1.0379187000000001E+9_DP)+5.766215E+8_DP)+1.6691675E+8_DP&
&)+2.003001E+7_DP)+s*(s*(s*((-3.016174E+8_DP*s)-6.032348E+8_DP)&
&-4.790394E+8_DP)-1.77422E+8_DP)-2.56795E+7_DP)+s*(s*(1.3271165&
&599999998E+8_DP*s+1.99067484E+8_DP)+1.0538866799999999E+8_DP)+&
&1.951642E+7_DP)+s*((-3.3177914E+7_DP*s)-3.3177914E+7_DP)-8.782&
&389E+6_DP)+4.327554E+6_DP*s+2.163777E+6_DP)-2.2480799999999998&
&E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**9*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(1.5967979999999998E+7_DP&
&*s+4.790394E+7_DP)+6.30315E+7_DP)+4.62231E+7_DP)+1.98099E+7&
&_DP)+4.68234E+6_DP)+4.7502E+5_DP)+s*(s*(s*(s*((-4.790394E+7_DP&
&*s)-1.1975985E+8_DP)-1.2606299999999998E+8_DP)-6.933465E+7_DP&
&)-1.98099E+7_DP)-2.34117E+6_DP)+s*(s*(s*(5.766215E+7_DP*s+1.15&
&3243E+8_DP)+9.10455E+7_DP)+3.338335E+7_DP)+4.76905E+6_DP)+s*(&
&s*((-3.54844E+7_DP*s)-5.32266E+7_DP)-2.8014E+7_DP)-5.1359E+6_DP&
&)+s*(1.1709852000000001E+7_DP*s+1.1709852000000001E+7_DP)+3.0&
&8154E+6_DP)-1.951642E+6_DP*s-9.75821E+5_DP)+1.27281E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**10*(p*(p*(p*(p*(p*(s*(s*(s*(s*(2.52126E+6_DP*s+6.30315E+6&
&_DP)+6.6033E+6_DP)+3.6018E+6_DP)+1.0179E+6_DP)+1.187550000000&
&0001E+5_DP)+s*(s*(s*((-6.30315E+6_DP*s)-1.2606299999999998E+7_DP&
&)-9.90495E+6_DP)-3.6018E+6_DP)-5.0895E+5_DP)+s*(s*(6.0697E+6&
&_DP*s+9.10455E+6_DP)+4.76905E+6_DP)+8.671E+5_DP)+s*((-2.8014E&
&+6_DP*s)-2.8014E+6_DP)-7.337E+5_DP)+6.163080000000001E+5_DP*s&
&+3.0815400000000004E+5_DP)-5.1359E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**11*(p*(p*(p*(p*(s*(s*(s*(3.0015E+5_DP*s+6.003E+5_DP)+4.6&
&98E+5_DP)+1.6965E+5_DP)+2.3751E+4_DP)+s*(s*((-6.003E+5_DP*s)-&
&9.0045E+5_DP)-4.698E+5_DP)-8.4825E+4_DP)+s*(4.3355E+5_DP*s+4.&
&3355E+5_DP)+1.131E+5_DP)-1.3340000000000002E+5_DP*s-6.67E+4_DP&
&)+1.4674E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**12*(p*(p*(p*(s*(s*(2.61E+4_DP*s+3.915E+4_DP)+2.035799999&
&9999998E+4_DP)+3.654E+3_DP)+s*((-3.915E+4_DP*s)-3.915E+4_DP)-&
&1.0179E+4_DP)+1.885E+4_DP*s+9.425E+3_DP)-2.9E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**13*(p*(p*(s*(1.566E+3_DP*s+1.566E+3_DP)+4.06E+2_DP)-1.5&
&66E+3_DP*s-7.829999999999999E+2_DP)+3.77E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**14*(p*(5.8E+1_DP*s+2.9E+1_DP)-2.9E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**15
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_14(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = 0.0E+0_DP
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_0_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s&
&*(s*(s*(s*(s*(s*(s*(s*(s*(s*(4.80864312E+9_DP*s+3.60648234E+10_DP&
&)+1.683025092E+11_DP)+5.469831549E+11_DP)+1.31275957176E+12_DP&
&)+2.40672588156E+12_DP)+3.4381798308E+12_DP)+3.86795230965E+1&
&2_DP)+3.4381798308E+12_DP)+2.40672588156E+12_DP)+1.31275957176&
&E+12_DP)+5.469831549E+11_DP)+1.683025092E+11_DP)+3.60648234E+1&
&0_DP)+4.80864312E+9_DP)+3.00540195E+8_DP)+s*(s*(s*(s*(s*(s*(s*&
&(s*(s*(s*(s*(s*(s*((-3.60648234E+10_DP*s)-2.524537638E+11_DP)-1&
&.0939663098E+12_DP)-3.2818989294E+12_DP)-7.22017764468E+12_DP)&
&-1.2033629407799999E+13_DP)-1.54718092386E+13_DP)-1.54718092386&
&E+13_DP)-1.2033629407799999E+13_DP)-7.22017764468E+12_DP)-3.28&
&18989294E+12_DP)-1.0939663098E+12_DP)-2.524537638E+11_DP)-3.60&
&648234E+10_DP)-2.40432156E+9_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(&
&s*(s*(1.218742308E+11_DP*s+7.921825002E+11_DP)+3.1687300008E+12&
&_DP)+8.7140075022E+12_DP)+1.74280150044E+13_DP)+2.61420225066E&
&+13_DP)+2.98765971504E+13_DP)+2.61420225066E+13_DP)+1.74280150&
&044E+13_DP)+8.7140075022E+12_DP)+3.1687300008E+12_DP)+7.921825&
&002E+11_DP)+1.218742308E+11_DP)+8.7053022E+9_DP)+s*(s*(s*(s*(s&
&*(s*(s*(s*(s*(s*(s*((-2.451993453E+11_DP*s)-1.4711960718E+12_DP&
&)-5.3943855966E+12_DP)-1.34859639915E+13_DP)-2.42747351847E+13_DP&
&)-3.23663135796E+13_DP)-3.23663135796E+13_DP)-2.42747351847E&
&+13_DP)-1.34859639915E+13_DP)-5.3943855966E+12_DP)-1.471196071&
&8E+12_DP)-2.451993453E+11_DP)-1.88614881E+10_DP)+s*(s*(s*(s*(s&
&*(s*(s*(s*(s*(s*(3.269324604E+11_DP*s+1.7981285322E+12_DP)+5.99&
&3761774E+12_DP)+1.34859639915E+13_DP)+2.15775423864E+13_DP)+2.&
&51737994508E+13_DP)+2.15775423864E+13_DP)+1.34859639915E+13_DP&
&)+5.993761774E+12_DP)+1.7981285322E+12_DP)+3.269324604E+11_DP)&
&+2.72443717E+10_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*((-3.0429867468E+1&
&1_DP*s)-1.5214933734E+12_DP)-4.5644801202E+12_DP)-9.1289602404&
&E+12_DP)-1.278054433656E+13_DP)-1.278054433656E+13_DP)-9.12896&
&02404E+12_DP)-4.5644801202E+12_DP)-1.5214933734E+12_DP)-3.0429&
&867468E+11_DP)-2.766351588E+10_DP)+s*(s*(s*(s*(s*(s*(s*(s*(2.02&
&86578311999998E+11_DP*s+9.1289602404E+11_DP)+2.43438939744E+12_DP&
&)+4.26018144552E+12_DP)+5.112217734624E+12_DP)+4.26018144552&
&E+12_DP)+2.43438939744E+12_DP)+9.1289602404E+11_DP)+2.02865783&
&11999998E+11_DP)+2.0286578312E+10_DP)+s*(s*(s*(s*(s*(s*(s*((-9.&
&781028829E+10_DP*s)-3.9124115316E+11_DP)-9.1289602404E+11_DP)-&
&1.36934403606E+12_DP)-1.36934403606E+12_DP)-9.1289602404E+11_DP&
&)-3.9124115316E+11_DP)-9.781028829E+10_DP)-1.086780981E+10_DP&
&)+s*(s*(s*(s*(s*(s*(3.402096984E+10_DP*s+1.1907339444000001E+11_DP&
&)+2.3814678888000002E+11_DP)+2.976834861E+11_DP)+2.381467888&
&8000002E+11_DP)+1.1907339444000001E+11_DP)+3.402096984E+10_DP)&
&+4.25262123E+9_DP)+s*(s*(s*(s*(s*((-8.41933092E+9_DP*s)-2.52579&
&9276E+10_DP)-4.20966546E+10_DP)-4.20966546E+10_DP)-2.525799276&
&E+10_DP)-8.41933092E+9_DP)-1.20276156E+9_DP)+s*(s*(s*(s*(1.443&
&313872E+9_DP*s+3.60828468E+9_DP)+4.81104624E+9_DP)+3.60828468E&
&+9_DP)+1.443313872E+9_DP)+2.40552312E+8_DP)+s*(s*(s*((-1.64012&
&94E+8_DP*s)-3.2802588E+8_DP)-3.2802588E+8_DP)-1.6401294E+8_DP&
&)-3.2802588E+7_DP)+s*(s*(1.150968E+7_DP*s+1.726452E+7_DP)+1.15&
&0968E+7_DP)+2.87742E+6_DP)+s*((-4.4268E+5_DP*s)-4.4268E+5_DP)&
&-1.4756E+5_DP)+7.44E+3_DP*s+3.72E+3_DP)-3.1E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_1_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**2*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s&
&*(s*(s*(s*(s*(s*(s*(s*(s*(1.20216078E+10_DP*s+8.41512546E+10_DP&
&)+3.2818989294E+11_DP)+8.7517304784E+11_DP)+1.7190899154E+12_DP&
&)+2.5786348731E+12_DP)+3.00840735195E+12_DP)+2.75054386464E+12&
&_DP)+1.9691393576400001E+12_DP)+1.0939663098E+12_DP)+4.6283190&
&03E+11_DP)+1.442592936E+11_DP)+3.125618028E+10_DP)+4.20756273E&
&+9_DP)+2.65182525E+8_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(s*((-&
&8.41512546E+10_DP*s)-5.469831549E+11_DP)-1.9691393576400001E+12&
&_DP)-4.81345176312E+12_DP)-8.595449577E+12_DP)-1.160385692895E&
&+13_DP)-1.2033629407799999E+13_DP)-9.62690352624E+12_DP)-5.907&
&41807292E+12_DP)-2.7349157745E+12_DP)-9.256638006E+11_DP)-2.16&
&38894039999998E+11_DP)-3.125618028E+10_DP)-2.103781365E+9_DP)+&
&s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(2.640608334E+11_DP*s+1.58436500&
&04E+12_DP)+5.22840450132E+12_DP)+1.16186766696E+13_DP)+1.86728&
&73219E+13_DP)+2.24074478628E+13_DP)+2.03326841718E+13_DP)+1.39&
&4241200352E+13_DP)+7.1296425018E+12_DP)+2.640608334E+12_DP)+6.&
&703082694E+11_DP)+1.044636264E+11_DP)+7.54459524E+9_DP)+s*(s*(&
&s*(s*(s*(s*(s*(s*(s*(s*((-4.903986906E+11_DP*s)-2.6971927983E+12&
&_DP)-8.0915783949E+12_DP)-1.61831567898E+13_DP)-2.3118795414E+&
&13_DP)-2.42747351847E+13_DP)-1.88803495881E+13_DP)-1.078877119&
&32E+13_DP)-4.4135882154E+12_DP)-1.2259967265E+12_DP)-2.0747636&
&909999997E+11_DP)-1.61669898E+10_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*&
&(5.993761774E+11_DP*s+2.996880887E+12_DP)+8.0915783949E+12_DP)&
&+1.4385028257600002E+13_DP)+1.7981285322E+13_DP)+1.61831567898E&
&+13_DP)+1.0489083104500001E+13_DP)+4.7950094192E+12_DP)+1.4711&
&960718E+12_DP)+2.72443717E+11_DP)+2.30529299E+10_DP)+s*(s*(s*(&
&s*(s*(s*(s*(s*((-5.071644578E+11_DP*s)-2.2822400601E+12_DP)-5.4&
&7737614424E+12_DP)-8.52036289104E+12_DP)-9.1289602404E+12_DP)-&
&6.8467201803E+12_DP)-3.5501512046E+12_DP)-1.21719469872E+12_DP&
&)-2.4897164292E+11_DP)-2.30529299E+10_DP)+s*(s*(s*(s*(s*(s*(s*(&
&3.0429867468E+11_DP*s+1.21719469872E+12_DP)+2.556108867312E+12_DP&
&)+3.408145156416E+12_DP)+3.0429867468E+12_DP)+1.82579204808E&
&+12_DP)+7.1003024092E+11_DP)+1.6229262649600001E+11_DP)+1.6598&
&109528E+10_DP)+s*(s*(s*(s*(s*(s*((-1.3041371772000002E+11_DP*s)&
&-4.5644801202E+11_DP)-8.216064216360001E+11_DP)-9.1289602404E+1&
&1_DP)-6.520685886E+11_DP)-2.9343086487E+11_DP)-7.607466867E+10&
&_DP)-8.694247848E+9_DP)+s*(s*(s*(s*(s*(3.969113148E+10_DP*s+1.&
&1907339444000001E+11_DP)+1.7861009166E+11_DP)+1.5876452592E+11_DP&
&)+8.50524246E+10_DP)+2.551572738E+10_DP)+3.30759429E+9_DP)+&
&s*(s*(s*(s*((-8.41933092E+9_DP*s)-2.10483273E+10_DP)-2.52579927&
&6E+10_DP)-1.683866184E+10_DP)-6.0138078E+9_DP)-9.0207117E+8_DP&
&)+s*(s*(s*(1.20276156E+9_DP*s+2.40552312E+9_DP)+2.164970808000&
&0002E+9_DP)+9.62209248E+8_DP)+1.7182308E+8_DP)+s*(s*((-1.09341&
&96E+8_DP*s)-1.6401294E+8_DP)-9.840776400000001E+7_DP)-2.186839&
&2000000003E+7_DP)+s*(5.75484E+6_DP*s+5.75484E+6_DP)+1.726452E+&
&6_DP)-1.4756E+5_DP*s-7.378E+4_DP)+1.24E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_2_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**3*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s&
&*(s*(s*(s*(s*(s*(s*(1.683025092E+10_DP*s+1.0939663098E+11_DP)+3&
&.7507416336E+11_DP)+8.595449577E+11_DP)+1.4325749295E+12_DP)+1&
&.8050444111699998E+12_DP)+1.7503460956800002E+12_DP)+1.31275957&
&176E+12_DP)+7.573612914E+11_DP)+3.305942145E+11_DP)+1.05790148&
&64E+11_DP)+2.344213521E+10_DP)+3.21754797E+9_DP)+2.06253075E+8&
&_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(s*((-1.0939663098E+11_DP*s)-&
&6.5637978588E+11_DP)-2.0629078984799998E+12_DP)-4.2977247885E+1&
&2_DP)-6.44658718275E+12_DP)-7.22017764468E+12_DP)-6.1262113348&
&8E+12_DP)-3.93827871528E+12_DP)-1.8934032285E+12_DP)-6.6118842&
&9E+11_DP)-1.5868522296E+11_DP)-2.344213521E+10_DP)-1.608773985&
&E+9_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(s*(3.1687300008E+11_DP*s+1.7&
&4280150044E+12_DP)+4.9794328584E+12_DP)+9.3364366095E+12_DP)+1&
&.2448582146E+13_DP)+1.2199610503080001E+13_DP)+8.87244400224E+1&
&2_DP)+4.7530950012E+12_DP)+1.828113462E+12_DP)+4.78791621E+11_DP&
&)+7.660665936E+10_DP)+5.65844643E+9_DP)+s*(s*(s*(s*(s*(s*(s*&
&(s*(s*((-5.3943855966E+11_DP*s)-2.6971927983E+12_DP)-6.93563862&
&42E+12_DP)-1.1559397707E+13_DP)-1.34859639915E+13_DP)-1.132820&
&975286E+13_DP)-6.8655816684E+12_DP)-2.9423921436E+12_DP)-8.487&
&669645E+11_DP)-1.481974065E+11_DP)-1.185579252E+10_DP)+s*(s*(s&
&*(s*(s*(s*(s*(s*(5.993761774E+11_DP*s+2.6971927983E+12_DP)+6.16&
&50121104E+12_DP)+8.990642661E+12_DP)+8.990642661E+12_DP)+6.293&
&4498627E+12_DP)+3.0513696304E+12_DP)+9.807973812E+11_DP)+1.886&
&1488099999998E+11_DP)+1.64663785E+10_DP)+s*(s*(s*(s*(s*(s*(s*((&
&-4.5644801202E+11_DP*s)-1.82579204808E+12_DP)-3.65158409616E+12&
&_DP)-4.5644801202E+12_DP)-3.8037334335E+12_DP)-2.13009072276E+&
&12_DP)-7.7457844464E+11_DP)-1.6598109528E+11_DP)-1.59597207E+1&
&0_DP)+s*(s*(s*(s*(s*(s*(2.43438939744E+11_DP*s+8.52036289104E+1&
&1_DP)+1.460633638464E+12_DP)+1.5214933734E+12_DP)+1.0143289155&
&999999E+12_DP)+4.26018144552E+11_DP)+1.03277125952E+11_DP)+1.1&
&065406352E+10_DP)+s*(s*(s*(s*(s*((-9.128960240399999E+10_DP*s)-&
&2.73868807212E+11_DP)-3.9124115316E+11_DP)-3.260342943E+11_DP)&
&-1.6301714714999999E+11_DP)-4.5644801201999996E+10_DP)-5.532703&
&176E+9_DP)+s*(s*(s*(s*(2.3814678888000002E+10_DP*s+5.953669722E&
&+10_DP)+6.804193968E+10_DP)+4.25262123E+10_DP)+1.41754041E+10_DP&
&)+1.9845565739999999E+9_DP)+s*(s*(s*((-4.20966546E+9_DP*s)-8&
&.41933092E+9_DP)-7.21656936E+9_DP)-3.0069039E+9_DP)-5.0115065E&
&+8_DP)+s*(s*(4.81104624E+8_DP*s+7.216569359999999E+8_DP)+4.123&
&75392E+8_DP)+8.591154E+7_DP)+s*((-3.2802588E+7_DP*s)-3.2802588&
&E+7_DP)-9.372168000000001E+6_DP)+1.150968E+6_DP*s+5.75484E+5_DP&
&)-1.4755999999999997E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_3_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**4*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s&
&*(s*(s*(s*(s*(1.562809014E+10_DP*s+9.376854084E+10_DP)+2.865149&
&859E+11_DP)+5.730299718E+11_DP)+8.2047473235E+11_DP)+8.7517304&
&784E+11_DP)+7.0687053864E+11_DP)+4.327778808E+11_DP)+1.9835652&
&87E+11_DP)+6.61188429E+10_DP)+1.5168440430000002E+10_DP)+2.145&
&03198E+9_DP)+1.41120525E+8_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(s*((-&
&9.376854084E+10_DP*s)-5.1572697462E+11_DP)-1.4325749295E+12_DP&
&)-2.5786348731E+12_DP)-3.2818989294E+12_DP)-3.06310566744E+12_DP&
&)-2.12061161592E+12_DP)-1.0819447019999999E+12_DP)-3.96713057&
&4E+11_DP)-9.917826435E+10_DP)-1.5168440430000002E+10_DP)-1.072&
&51599E+9_DP)+s*(s*(s*(s*(s*(s*(s*(s*(s*(2.4897164292E+11_DP*s+1&
&.2448582146E+12_DP)+3.1121455365E+12_DP)+4.9794328584E+12_DP)+&
&5.5452775014E+12_DP)+4.43622200112E+12_DP)+2.5593588468E+12_DP&
&)+1.044636264E+12_DP)+2.872749726E+11_DP)+4.78791621E+10_DP)+3&
&.66134769E+9_DP)+s*(s*(s*(s*(s*(s*(s*(s*((-3.853132569E+11_DP*s&
&)-1.73390965605E+12_DP)-3.853132569E+12_DP)-5.3943855966E+12_DP&
&)-5.1491862513E+12_DP)-3.4327908342E+12_DP)-1.5843650004E+12_DP&
&)-4.85009694E+11_DP)-8.89184439E+10_DP)-7.409870325E+9_DP)+s&
&*(s*(s*(s*(s*(s*(s*(3.853132569E+11_DP*s+1.5412530276E+12_DP)+2&
&.996880887E+12_DP)+3.5962570644E+12_DP)+2.8606590285E+12_DP)+1&
&.5256848152E+12_DP)+5.281216668E+11_DP)+1.07779932E+11_DP)+9.8&
&798271E+9_DP)+s*(s*(s*(s*(s*(s*((-2.6082743544000003E+11_DP*s)-&
&9.1289602404E+11_DP)-1.5214933734E+12_DP)-1.5214933734E+12_DP)&
&-9.682230558E+11_DP)-3.8728922232E+11_DP)-8.937443592E+10_DP)-&
&9.1198404E+9_DP)+s*(s*(s*(s*(s*(1.21719469872E+11_DP*s+3.651584&
&09616E+11_DP)+5.071644578E+11_DP)+4.0573156624E+11_DP)+1.93644&
&61116E+11_DP)+5.1638562976E+10_DP)+5.958295727999999E+9_DP)+s*&
&(s*(s*(s*((-3.9124115315999997E+10_DP*s)-9.781028829E+10_DP)-1.&
&086780981E+11_DP)-6.520685886E+10_DP)-2.074763691E+10_DP)-2.76&
&6351588E+9_DP)+s*(s*(s*(8.50524246E+9_DP*s+1.701048492E+10_DP)&
&+1.41754041E+10_DP)+5.67016164E+9_DP)+9.0207117E+8_DP)+s*(s*((&
&-1.20276156E+9_DP*s)-1.80414234E+9_DP)-1.0023013E+9_DP)-2.0046&
&026E+8_DP)+s*(1.0309384800000002E+8_DP*s+1.0309384800000002E+8_DP&
&)+2.863718E+7_DP)-4.6860840000000004E+6_DP*s-2.3430420000000&
&002E+6_DP)+8.221200000000001E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_4_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**5*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s&
&*(s*(s*(1.0418726760000001E+10_DP*s+5.730299718E+10_DP)+1.56280&
&9014E+11_DP)+2.7349157745E+11_DP)+3.366050184E+11_DP)+3.029445&
&1656E+11_DP)+2.0196301104E+11_DP)+9.917826435E+10_DP)+3.500409&
&33E+10_DP)+8.42691135E+9_DP)+1.24186062E+9_DP)+8.4672315E+7_DP&
&)+s*(s*(s*(s*(s*(s*(s*(s*(s*((-5.730299718E+10_DP*s)-2.86514985&
&9E+11_DP)-7.032640563E+11_DP)-1.0939663098E+12_DP)-1.178117564&
&4E+12_DP)-9.0883354968E+11_DP)-5.049075276E+11_DP)-1.983565287&
&E+11_DP)-5.250613995E+10_DP)-8.42691135E+9_DP)-6.2093031E+8_DP&
&)+s*(s*(s*(s*(s*(s*(s*(s*(1.383175794E+11_DP*s+6.224291073E+11_DP&
&)+1.3580271432E+12_DP)+1.8484258337999998E+12_DP)+1.70623923&
&12000002E+12_DP)+1.0968680771999999E+12_DP)+4.874969232E+11_DP&
&)+1.436374863E+11_DP)+2.53477917E+10_DP)+2.0340820499999998E+9_DP&
&)+s*(s*(s*(s*(s*(s*(s*((-1.9265662845E+11_DP*s)-7.706265138E+&
&11_DP)-1.4711960718E+12_DP)-1.7163954171E+12_DP)-1.320304167E+&
&12_DP)-6.790135716E+11_DP)-2.2633785720000002E+11_DP)-4.445922&
&195E+10_DP)-3.922872525E+9_DP)+s*(s*(s*(s*(s*(s*(1.712503364E+1&
&1_DP*s+5.993761774E+11_DP)+9.807973812E+11_DP)+9.535530095E+11&
&_DP)+5.86801852E+11_DP)+2.2633785720000002E+11_DP)+5.02973016E&
&+10_DP)+4.93991355E+9_DP)+s*(s*(s*(s*(s*((-1.0143289155999999E+&
&11_DP*s)-3.0429867468E+11_DP)-4.149527382E+11_DP)-3.227410186E&
&+11_DP)-1.489573932E+11_DP)-3.830332968E+10_DP)-4.25592552E+9_DP&
&)+s*(s*(s*(s*(4.0573156624E+10_DP*s+1.0143289155999999E+11_DP&
&)+1.1065406352E+11_DP)+6.454820372E+10_DP)+1.986098576E+10_DP&
&)+2.553555312E+9_DP)+s*(s*(s*((-1.086780981E+10_DP*s)-2.1735619&
&62E+10_DP)-1.778368878E+10_DP)-6.91587897E+9_DP)-1.06398138E+9&
&_DP)+s*(s*(1.89005388E+9_DP*s+2.83508082E+9_DP)+1.546407719999&
&9998E+9_DP)+3.0069039E+8_DP)+s*((-2.0046026E+8_DP*s)-2.0046026&
&E+8_DP)-5.467098E+7_DP)+1.1454872E+7_DP*s+5.727436E+6_DP)-2.6&
&0338E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_5_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**6*(p*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(s&
&*(5.20936338E+9_DP*s+2.60468169E+10_DP)+6.311344095E+10_DP)+9.&
&61728624E+10_DP)+1.0098150552E+11_DP)+7.573612914E+10_DP)+4.08&
&3810885E+10_DP)+1.5557374799999998E+10_DP)+3.99169485E+9_DP)+6&
&.2093031E+8_DP)+4.4352165E+7_DP)+s*(s*(s*(s*(s*(s*(s*(s*((-2.60&
&468169E+10_DP*s)-1.1721067604999999E+11_DP)-2.524537638E+11_DP&
&)-3.366050184E+11_DP)-3.0294451656E+11_DP)-1.8934032285E+11_DP&
&)-8.16762177E+10_DP)-2.33360622E+10_DP)-3.99169485E+9_DP)-3.10&
&465155E+8_DP)+s*(s*(s*(s*(s*(s*(s*(5.65844643E+10_DP*s+2.263378&
&5720000002E+11_DP)+4.265598078E+11_DP)+4.874969232E+11_DP)+3.6&
&56226924E+11_DP)+1.828113462E+11_DP)+5.91448473E+10_DP)+1.1265&
&6852E+10_DP)+9.6351255E+8_DP)+s*(s*(s*(s*(s*(s*((-7.00569558E+1&
&0_DP*s)-2.451993453E+11_DP)-3.960912501E+11_DP)-3.77229762E+11&
&_DP)-2.2633785720000002E+11_DP)-8.487669645E+10_DP)-1.83067384&
&5E+10_DP)-1.7434989E+9_DP)+s*(s*(s*(s*(s*(5.44887434E+10_DP*s+&
&1.634662302E+11_DP)+2.2005069449999998E+11_DP)+1.67657671999999&
&98E+11_DP)+7.54459524E+10_DP)+1.88614881E+10_DP)+2.03408204999&
&99998E+9_DP)+s*(s*(s*(s*((-2.766351588E+10_DP*s)-6.91587897E+10&
&_DP)-7.44786966E+10_DP)-4.25592552E+10_DP)-1.276777656E+10_DP&
&)-1.59597207E+9_DP)+s*(s*(s*(9.22117196E+9_DP*s+1.844234392E+10&
&_DP)+1.489573932E+10_DP)+5.67456736E+9_DP)+8.51185104E+8_DP)+&
&s*(s*((-1.9759654200000001E+9_DP*s)-2.96394813E+9_DP)-1.5959720&
&7E+9_DP)-3.0399468E+8_DP)+s*(2.5773462E+8_DP*s+2.5773462E+8_DP&
&)+6.939009E+7_DP)-1.822366E+7_DP*s-9.11183E+6_DP)+5.20676E+5_DP&
&)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_6_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**7*(p*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(s*(2.00&
&36013000000003E+9_DP*s+9.01620585E+9_DP)+1.923457248E+10_DP)+2&
&.524537638E+10_DP)+2.22753321E+10_DP)+1.361270295E+10_DP)+5.73&
&16644E+9_DP)+1.59667794E+9_DP)+2.6611299E+8_DP)+2.0160075E+7_DP&
&)+s*(s*(s*(s*(s*(s*(s*((-9.01620585E+9_DP*s)-3.60648234E+10_DP&
&)-6.732100368E+10_DP)-7.573612914E+10_DP)-5.568833025E+10_DP)&
&-2.72254059E+10_DP)-8.5974966E+9_DP)-1.59667794E+9_DP)-1.33056&
&495E+8_DP)+s*(s*(s*(s*(s*(s*(1.74106044E+10_DP*s+6.09371154E+10&
&_DP)+9.749938464E+10_DP)+9.14056731E+10_DP)+5.3768043E+10_DP)&
&+1.97149491E+10_DP)+4.1505156E+9_DP)+3.8540502E+8_DP)+s*(s*(s*&
&(s*(s*((-1.88614881E+10_DP*s)-5.65844643E+10_DP)-7.54459524E+10&
&_DP)-5.65844643E+10_DP)-2.496373425E+10_DP)-6.10224615E+9_DP)&
&-6.423417E+8_DP)+s*(s*(s*(s*(1.25743254E+10_DP*s+3.14358135E+10&
&_DP)+3.35315344E+10_DP)+1.88614881E+10_DP)+5.5474965E+9_DP)+6&
&.7802735E+8_DP)+s*(s*(s*((-5.3199069E+9_DP*s)-1.06398138E+10_DP&
&)-8.51185104E+9_DP)-3.19194414E+9_DP)-4.6940355E+8_DP)+s*(s*(&
&1.41864184E+9_DP*s+2.12796276E+9_DP)+1.1349134720000001E+9_DP)&
&+2.12796276E+8_DP)+s*((-2.2799600999999997E+8_DP*s)-2.279960099&
&9999997E+8_DP)-6.079893599999999E+7_DP)+1.982574E+7_DP*s+9.912&
&87E+6_DP)-7.0091E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_7_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**8*(p*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(s*(6.0108039E&
&+8_DP*s+2.40432156E+9_DP)+4.45506642E+9_DP)+4.9500738E+9_DP)+&
&3.58229025E+9_DP)+1.71949932E+9_DP)+5.3222598E+8_DP)+9.676836E&
&+7_DP)+7.888725E+6_DP)+s*(s*(s*(s*(s*(s*((-2.40432156E+9_DP*s)&
&-8.41512546E+9_DP)-1.336519926E+10_DP)-1.23751845E+10_DP)-7.16&
&45805E+9_DP)-2.57924898E+9_DP)-5.3222598E+8_DP)-4.838418E+7_DP&
&)+s*(s*(s*(s*(s*(4.06247436E+9_DP*s+1.218742308E+10_DP)+1.6130&
&4129E+10_DP)+1.1948454E+10_DP)+5.1881445E+9_DP)+1.245154679999&
&9999E+9_DP)+1.2846834000000001E+8_DP)+s*(s*(s*(s*((-3.77229762E&
&+9_DP*s)-9.43074405E+9_DP)-9.9854937E+9_DP)-5.5474965E+9_DP)-&
&1.60585425E+9_DP)-1.9270251E+8_DP)+s*(s*(s*(2.0957209E+9_DP*s+&
&4.1914418E+9_DP)+3.3284979E+9_DP)+1.232777E+9_DP)+1.7842825E+8&
&_DP)+s*(s*((-7.0932092E+8_DP*s)-1.06398138E+9_DP)-5.6328426E+8&
&_DP)-1.0431189999999999E+8_DP)+s*(1.41864184E+8_DP*s+1.4186418&
&4E+8_DP)+3.7552283999999997E+7_DP)-1.5199733999999998E+7_DP*s-&
&7.599866999999999E+6_DP)+6.608580000000001E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_8_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**9*(p*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(s*(1.4143068E+8_DP&
&*s+4.9500738E+8_DP)+7.815906E+8_DP)+7.1645805E+8_DP)+4.094046E&
&+8_DP)+1.4515254E+8_DP)+2.945124E+7_DP)+2.629575E+6_DP)+s*(s*&
&(s*(s*(s*((-4.9500738E+8_DP*s)-1.4850221400000002E+9_DP)-1.9539&
&765E+9_DP)-1.4329160999999999E+9_DP)-6.141069E+8_DP)-1.4515254&
&E+8_DP)-1.472562E+7_DP)+s*(s*(s*(s*(7.1690724E+8_DP*s+1.792268&
&1000000001E+9_DP)+1.886598E+9_DP)+1.0376289000000001E+9_DP)+2.&
&964654E+8_DP)+3.503682E+7_DP)+s*(s*(s*((-5.5474965E+8_DP*s)-1.&
&1094993E+9_DP)-8.759205E+8_DP)-3.2117085E+8_DP)-4.588155E+7_DP&
&)+s*(s*(2.465554E+8_DP*s+3.698331E+8_DP)+1.9464900000000002E+8&
&_DP)+3.568565E+7_DP)+s*((-6.258714E+7_DP*s)-6.258714E+7_DP)-1&
&.64703E+7_DP)+8.344952E+6_DP*s+4.172476E+6_DP)-4.47051E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_9_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**10*(p*(p*(p*(p*(p*(p*(s*(s*(s*(s*(s*(2.605302E+7_DP*s+7.8&
&15906E+7_DP)+1.0235114999999999E+8_DP)+7.44372E+7_DP)+3.15549E&
&+7_DP)+7.36281E+6_DP)+7.362810000000001E+5_DP)+s*(s*(s*(s*((-7&
&.815906E+7_DP*s)-1.9539765E+8_DP)-2.0470229999999998E+8_DP)-1.&
&116558E+8_DP)-3.15549E+7_DP)-3.681405E+6_DP)+s*(s*(s*(9.43299E&
&+7_DP*s+1.886598E+8_DP)+1.482327E+8_DP)+5.39028E+7_DP)+7.6167&
&E+6_DP)+s*(s*((-5.83947E+7_DP*s)-8.759205E+7_DP)-4.588155E+7_DP&
&)-8.3421E+6_DP)+s*(1.94649E+7_DP*s+1.94649E+7_DP)+5.09795E+6&
&_DP)-3.29406E+6_DP*s-1.64703E+6_DP)+2.19604E+5_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_10_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**11*(p*(p*(p*(p*(p*(s*(s*(s*(s*(3.72186E+6_DP*s+9.30465E+6&
&_DP)+9.7092E+6_DP)+5.25915E+6_DP)+1.472562E+6_DP)+1.699109999&
&9999998E+5_DP)+s*(s*(s*((-9.30465E+6_DP*s)-1.86093E+7_DP)-1.45&
&638E+7_DP)-5.25915E+6_DP)-7.362810000000001E+5_DP)+s*(s*(8.983&
&8E+6_DP*s+1.34757E+7_DP)+7.0308E+6_DP)+1.26945E+6_DP)+s*((-4.&
&17105E+6_DP*s)-4.17105E+6_DP)-1.0881E+6_DP)+9.269E+5_DP*s+4.6&
&345E+5_DP)-7.843E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_11_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**12*(p*(p*(p*(p*(s*(s*(s*(4.0455E+5_DP*s+8.091E+5_DP)+6.3&
&1098E+5_DP)+2.2654799999999997E+5_DP)+3.1465E+4_DP)+s*(s*((-8.&
&091E+5_DP*s)-1.2136499999999999E+6_DP)-6.31098E+5_DP)-1.132739&
&9999999999E+5_DP)+s*(5.859E+5_DP*s+5.859E+5_DP)+1.52334E+5_DP&
&)-1.8134999999999998E+5_DP*s-9.0675E+4_DP)+2.015E+4_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_12_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**13*(p*(p*(p*(s*(s*(3.2364E+4_DP*s+4.8546000000000006E+4_DP&
&)+2.5172E+4_DP)+4.495E+3_DP)+s*((-4.8546000000000006E+4_DP*s&
&)-4.8546000000000006E+4_DP)-1.2586E+4_DP)+2.3435999999999998E+4&
&_DP*s+1.1717999999999999E+4_DP)-3.6269999999999997E+3_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_13_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**14*(p*(p*(s*(1.7980000000000002E+3_DP*s+1.798000000000000&
&2E+3_DP)+4.65E+2_DP)-1.7980000000000002E+3_DP*s-8.99E+2_DP)+4&
&.34E+2_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_14_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**15*(p*(6.2E+1_DP*s+3.1E+1_DP)-3.1E+1_DP)
	ENDFUNCTION 

	FUNCTION ProjectionCoeff_15_To_15(p,s) RESULT(R) 
		REAL(DP),INTENT(IN)::p,s 
		REAL(DP)::R 
		R = p**16
	ENDFUNCTION 
ENDMODULE  
