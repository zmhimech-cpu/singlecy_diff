!***********************************************************************************************************************!
!
!                                               f0,fn函数.
!
!***********************************************************************************************************************!
FUNCTION f0(z,k0,d)
    

IMPLICIT NONE

!定义常量.
INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)               !定义实数变量的精度为64位.
INTEGER,PARAMETER :: DBL = SELECTED_REAL_KIND(p = 13)         !定义复数的实部和虚部精度为64位.

!定义形参变量.
REAL( KIND = NP ),INTENT(IN) :: z                              !深度方向.
REAL( KIND = NP ),INTENT(IN) :: k0                             !入射波波数.
REAL( KIND = NP ),INTENT(IN) :: d                              !水深.
REAL( KIND = NP ) :: f0                                         !输出函数.

!构造函数f0.

f0 = COSH(k0 * (z + d)) / COSH(k0 * d)

END FUNCTION f0



!***********************************************************************************************************************!
!
!                                               z0,zn函数.
!
!***********************************************************************************************************************!
         
              
FUNCTION z0(m,k0a)  


IMPLICIT NONE

!定义常量.
INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)               !定义实数变量的精度为64位.
INTEGER,PARAMETER :: DBL = SELECTED_REAL_KIND(p = 13)         !定义复数的实部和虚部精度为64位.

!定义形参变量.
INTEGER,INTENT(IN) :: m                                        !傅里叶模态的截断项m,范围[0,m0].
!INTEGER,INTENT(IN) :: i                                        !选择性系数，处理贝塞尔函数阶数为负数的情况.
REAL( KIND = NP ),INTENT(IN) :: k0a                             !k0a = k0 * a,自变量. 

!定义实参变量和局部变量.                  
REAL( KIND = NP ) :: J1                                          !贝塞尔函数的一阶导数.
COMPLEX( KIND = DBL ) :: H1                                     !汉克尔函数的一阶导数.
COMPLEX( KIND = DBL ) :: z0                                     !输出函数.
                   

    CALL BesselJ1(m,k0a,J1)
    CALL Hankel1(m,k0a,H1)

        z0 = J1 / H1   
        
END FUNCTION z0         