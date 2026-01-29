SUBROUTINE Vel_PotentialID_Sub(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a, Density, z, Radian_Angle, r, Vel_Potential_ID)
!***********************************************************************************************************************!
!
!   速度势计算子程序.
!   Version 1.0              Name: yufajun
!
!   Date:2015/8/9
!
!   Vel_Potential--速度势函数名
!   Vel_Potential_I---无流入射速度势.
!   Vel_Potential_D---无流绕射速度势.
!   Vel_Potential_ID--无流总速度势.
!
!***********************************************************************************************************************!

IMPLICIT NONE
!***********************************************************************************************************************!
!常量.
INTEGER,PARAMETER :: DBL = SELECTED_REAL_KIND(p = 13)        !定义复数的实部和虚部精度为64位.
INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)              !定义实数变量的精度为64位.
COMPLEX,PARAMETER :: cj = (0.,1.)                            !cj---虚数单位i.
REAL( KIND = NP ),PARAMETER :: PI = 3.1415926                 !圆周率

!传入变量数据.
REAL( KIND = NP ),INTENT(IN) :: Gravity_acce                  !重力加速度.
REAL( KIND = NP ),INTENT(IN) :: Amplitude                     !波幅.
REAL( KIND = NP ),INTENT(IN) :: w0                            !入射波频率.
REAL( KIND = NP ),INTENT(IN) :: k0                            !入射波波数.
REAL( KIND = NP ),INTENT(IN) :: z                             !z方向变量.
REAL( KIND = NP ),INTENT(IN) :: d                             !深度.
INTEGER,INTENT(IN) :: m0                                     !傅立叶截断项的数值，即m的取值.
REAL( KIND = NP ),INTENT(IN) :: r                             !半径r方向变量.
REAL( KIND = NP ),INTENT(IN) :: Density                       !流体密度.
REAL( KIND = NP ),INTENT(IN) :: a                             !半径a.
REAL( KIND = NP ),INTENT(IN) :: Radian_Angle                  !角度.
REAL( KIND = NP ),INTENT(IN) :: Beta                          !波浪入射角.
COMPLEX( KIND = DBL ),INTENT(OUT) :: Vel_Potential_ID        !无流总速度势.

!子程序的局部变量.
INTEGER :: m                                                  !傅立叶截断项m，取值为[0,m0].
COMPLEX( KIND = DBL ) :: Vel_Potential_I                      !无流入射速度势. 
COMPLEX( KIND = DBL ) :: Vel_Potential_D                      !无流绕射速度势.
REAL( KIND = NP ) :: f0                                        !f0,fn函数.
COMPLEX( KIND = DBL ) :: z0                                   !z0,zn函数.
COMPLEX( KIND = DBL ) :: Vel_PotentialI_Sum                   !无流入射速度势求和部分.
COMPLEX( KIND = DBL ) :: Vel_PotentialD_Sum                   !无流绕射速度势求和部分.
INTEGER :: EE  
!z0函数的实际参数.
REAL( KIND = NP ) :: k0a                                 
REAL( KIND = NP ) :: J1                                        !贝塞尔函数的一阶导数.
COMPLEX( KIND = DBL ) :: H1                                   !汉克尔函数的一阶导数.
COMPLEX( KIND = DBL ) :: H                                    !汉克尔函数

!无流入射速度势求和部分的实际参数.
REAL( KIND = NP ) :: k0r
                                      
    k0a = k0 * a 
    k0r = k0 * r 
    
!*****************************************无流入射速度势和绕射速度势求和部分********************************************!
!                                     无流入射速度势求和部分--Vel_PotentialI_Sum
!                                     无流绕射速度势求和部分--Vel_PotentialD_Sum
!                                        条件语句：           求和：循环语句
!                                        
!                                       
!***********************************************************************************************************************!

    Vel_PotentialI_Sum = (0.,0.)
    Vel_PotentialD_Sum = (0.,0.)
    DO m = -m0, m0
    
      
    Vel_PotentialI_Sum = Vel_PotentialI_Sum +  EXP(cj * m * ((PI / 2.) - Beta)) * BESSEL_JN(m,k0r) * EXP(cj * m * Radian_Angle)

    CALL Hankel(m,k0r,H)

    Vel_PotentialD_Sum = Vel_PotentialD_Sum + EXP(cj * m * ((PI / 2.) - Beta)) * z0(m,k0a) * H * EXP(cj * m * Radian_Angle)

    END DO
!***********************************************************************************************************************!
!
!                                 无流入射速度势和绕射速度势的表达式.
!                                   
!***********************************************************************************************************************!

    Vel_Potential_I = -((cj * Gravity_acce * Amplitude) / w0) * f0(z,k0,d) * Vel_PotentialI_Sum


    Vel_Potential_D = ((cj * Gravity_acce * Amplitude) / w0) * f0(z,k0,d) * Vel_PotentialD_Sum
   
!***********************************************************************************************************************!
!
!                                        无流总速度势的表达式.
!                                   
!***********************************************************************************************************************!   
   
    Vel_Potential_ID = Vel_Potential_I + Vel_Potential_D



END SUBROUTINE Vel_PotentialID_Sub


