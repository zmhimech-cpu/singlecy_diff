SUBROUTINE simpsion_2_out(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a3, Density, a, b, FS, F, eps, s)
!**************************************************************************************************!
!
!                           变步长辛普生积分法计算二维积分
!                          根据徐士良Fortran 77改编至Fortran 2003
!                  NAME:Yu fajun                       Time:2015.8.24
!
!**************************************************************************************************!
IMPLICIT NONE

EXTERNAL FS, F

!定义常量.
  INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)              !定义实数变量的精度为64位.
  INTEGER,PARAMETER :: DBL = SELECTED_REAL_KIND(p = 13)        !对虚数双精度的定义.

!定义变量.
  REAL( KIND = NP ),INTENT(IN) :: a                             !外层被积函数下限.
  REAL( KIND = NP ),INTENT(IN) :: b                             !外层被积函数上限.
  REAL( KIND = NP ),INTENT(IN) :: eps                           !精度控制，控制积分结果的精度.
  REAL( KIND = NP ) :: F                                         !被积函数.
  REAL( KIND = NP ),INTENT(OUT) :: s                            !辛普生积分最终结果,用于输出.
  REAL( KIND = NP ) :: h                                         !积分区间长度.
  REAL( KIND = NP ) :: s1                                        !从simpsion_2_in内层积分子程序传入的量：g(x),x = a.
  REAL( KIND = NP ) :: s2                                        !从simpsion_2_in内层积分子程序传入的量：g(x),x = b.
  REAL( KIND = NP ) :: ts1                                       !辛普生积分中间变量Tk.
  REAL( KIND = NP ) :: ts2                                       !辛普生积分中间变量Tk+1.
  REAL( KIND = NP ) :: x                                         !二维积分外层自变量x,被积函数f(x,y).
  REAL( KIND = NP ) :: g                                         !内层积分对y积分得到的结果,g(x).
  REAL( KIND = NP ) :: s0                                        !s赋值给s0,用于储存s的值.
  REAL( KIND = NP ) :: c                                         !精度控制，用于判断退出.对积分区间的大小进行控制.

!辛普生积分的形式参数.
  REAL( KIND = NP ),INTENT(IN) :: Gravity_acce                   !重力加速度.
  REAL( KIND = NP ),INTENT(IN) :: Amplitude                      !波幅.
  REAL( KIND = NP ),INTENT(IN) :: w0                             !由色散关系解出入射波频率.
  REAL( KIND = NP ),INTENT(IN) :: k0                             !波数.
  REAL( KIND = NP ),INTENT(IN) :: d                              !水深度.
  INTEGER,INTENT(IN) :: m0                                      !傅立叶截断项的数值，即m的取值.
  REAL( KIND = NP ),INTENT(IN) :: a3                             !半径,r =a,本处写a3是为了避免参数重复.
  REAL( KIND = NP ),INTENT(IN) :: Density                        !流体密度.
  REAL( KIND = NP ),INTENT(IN) :: Beta                           !波浪入射角.

!定义局部变量.
  INTEGER :: N                                                  !积分迭代次数,即代数精确度.
  INTEGER :: j                                                  !循环变量.


!***************************************************************************************************************************!
!执行语句.

  N = 1
  h = (1. / 2.) * (b - a)
  c = (b - a) * 1.0E-6

!调用内层循环.
  
  CALL simpsion_2_in( Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a3, Density, a, FS, F, eps, s1)
  CALL simpsion_2_in(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a3, Density, b, FS, F, eps, s2)

  ts1 = h * (s1 + s2)

  10 x = a - h
  ts2 = (1. / 2.) * ts1
    
      DO j = 1, N
          x = x + 2. * h
          CALL simpsion_2_in(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a3, Density, x, FS, F, eps, g)
          ts2 = ts2 + h * g
      END DO

   s = (4. * ts2 - ts1) / 3.0
   N = N + N
   
   IF (n >= 16) THEN          !迭代精度，代数精确度满足之后.
       
       IF (ABS(s - s0) <= eps * (ABS(s) + 1.0)) RETURN

   END IF

  s0 = s
  ts1 = ts2
  h = (1. / 2.) * h
  
  IF (ABS( h ) >= ABS( c )) GOTO 10
  
  RETURN

END SUBROUTINE simpsion_2_out


SUBROUTINE simpsion_2_in(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a3, Density, x, FS, F, eps, g)

IMPLICIT NONE

EXTERNAL FS, F

!定义常量.
  INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)              !定义实数变量的精度为64位.
  INTEGER,PARAMETER :: DBL = SELECTED_REAL_KIND(p = 13)        !对虚数双精度的定义.

!定义变量.
  REAL( KIND = NP ),INTENT(IN) :: x                             !二维积分外层自变量x,被积函数f(x,y).
  REAL( KIND = NP ) :: F                                         !被积函数.
  REAL( KIND = NP ),INTENT(IN) :: eps                           !精度控制，控制积分结果的精度.
  REAL( KIND = NP ),INTENT(OUT) :: g                            !内层积分对y积分得到的结果,g(x).

!局部变量及全局变量.
  REAL( KIND = NP ) :: y1                                        !内层积分下限.
  REAL( KIND = NP ) :: y2                                        !内层积分上限.
  REAL( KIND = NP ) :: h                                         !积分区间长度.
  REAL( KIND = NP ) :: c                                         !精度控制，用于判断退出.对积分区间的大小进行控制.
  REAL( KIND = NP ) :: ts1                                       !辛普生积分中间变量Tk.
  REAL( KIND = NP ) :: ts2                                       !辛普生积分中间变量Tk+1.
  REAL( KIND = NP ) :: y                                         !内层积分自变量y,f(x,y).
  REAL( KIND = NP ) :: g0                                        !g赋值给g0,用于储存g的值.

!辛普生积分的形式参数.
  REAL( KIND = NP ),INTENT(IN) :: Gravity_acce                  !重力加速度.
  REAL( KIND = NP ),INTENT(IN) :: Amplitude                     !波幅.
  REAL( KIND = NP ),INTENT(IN) :: w0                            !由色散关系解出入射波频率.
  REAL( KIND = NP ),INTENT(IN) :: k0                            !波数.
  REAL( KIND = NP ),INTENT(IN) :: d                             !水深度.
  INTEGER,INTENT(IN) :: m0                                     !傅立叶截断项的数值，即m的取值.
  REAL( KIND = NP ),INTENT(IN) :: a3                            !半径,r =a,本处写a3是为了避免参数重复.
  REAL( KIND = NP ),INTENT(IN) :: Density                       !流体密度.
  REAL( KIND = NP ),INTENT(IN) :: Beta                          !波浪入射角.

!定义局部变量.
  INTEGER :: N                                                  !积分迭代次数,即代数精确度.
  INTEGER :: i                                                  !循环变量.

!***************************************************************************************************************************!
  
   N = 1

  CALL FS(y1,y2)

  h = (1. / 2.) * (y2 - y1)
  c = (y2 - y1) * 1.0E-06
  ts1 = h * ( f(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a3, Density, x, y1)&
             + f(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a3, Density, x, y2) )

  10 y = y1 - h
  ts2 = (1. / 2.) * ts1

    DO i = 1, N

      y = y + 2. * h
      ts2 = ts2 + h * f(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a3, Density, x, y)

    END DO
    
    g = (4. * ts2 - ts1)/3.0
    N = N + N

    IF ( N >= 16 ) THEN

       If (ABS(g - g0) <= eps * (ABS( g ) + 1.0)) RETURN
    
    END IF

  g0 = g
  ts1 = ts2
  h = (1. / 2.) * h
  IF (ABS( h ) >= ABS( c )) GOTO 10
  RETURN

END SUBROUTINE simpsion_2_in