!*************************************************贝塞尔函数的系列导数**************************************************!
!                                           第一类贝塞尔函数的一阶导数--J1
!程序说明：
!    徐士良先生的贝塞尔函数子程序的默认阶数是大于等于0的整数.对于贝塞尔函数的一阶导数和汉克尔函数的一阶导数有(-1+N)项,于
!    是根据贝塞尔函数和汉克尔函数的对称性：B(-n, x) = ((-1)**n)B(n, x).构造条件语句,以避免在阶数为负值时发生错误.
!    本程序直接调用Fortran 2003 内置的贝塞尔函数,经验证比较，阶数可正可负.
!***********************************************************************************************************************!

SUBROUTINE BesselJ1(N,x,J1)

IMPLICIT NONE

INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)                     !定义实数变量的精度为64位.

INTEGER,INTENT(IN) :: N                                              !贝塞尔函数的阶数.
REAL( KIND = NP ),INTENT(IN) :: x                                     !贝塞尔函数的自变量.
REAL( KIND = NP ),INTENT(OUT) :: J1                                   !贝塞尔函数的一阶导数.

   J1 = (1. / 2.) * (BESSEL_JN(-1 + N, x) - BESSEL_JN(1 + N, x))       !贝塞尔函数的一阶导数.

END SUBROUTINE BesselJ1



!***********************************************************************************************************************!
!                                              汉克尔函数--H
!***********************************************************************************************************************!

SUBROUTINE Hankel(N,x,H)

IMPLICIT NONE

INTEGER,PARAMETER :: DBL = SELECTED_REAL_KIND(p = 13)
INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)                      !定义实数变量的精度为64位.
COMPLEX( KIND = DBL ),PARAMETER :: cj = (0.,1.)

INTEGER,INTENT(IN) :: N                                              !汉克尔函数的阶数.
REAL( KIND = NP ),INTENT(IN) :: x                                     !汉克尔函数的自变量.
COMPLEX( KIND = DBL ),INTENT(OUT) :: H                               !汉克尔函数.


H = BESSEL_JN(N, x) + cj * BESSEL_YN(N, x)

END SUBROUTINE Hankel



!***********************************************************************************************************************!
!                                      汉克尔函数的一阶导数--H1
!程序说明：
!    徐士良先生的贝塞尔函数子程序的默认阶数是大于等于0的整数.对于贝塞尔函数的一阶导数和汉克尔函数的一阶导数有(-1+N)项,于
!    是根据贝塞尔函数和汉克尔函数的对称性：B(-n, x) = ((-1)**n)B(n, x).构造条件语句,以避免在阶数为负值时发生错误.
!    本程序直接调用Fortran 2003 内置的贝塞尔函数,经验证比较，阶数可正可负.
!***********************************************************************************************************************!

SUBROUTINE Hankel1(N,x,H1)

IMPLICIT NONE

INTEGER,PARAMETER :: DBL = SELECTED_REAL_KIND(p = 13)
INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)                     !定义实数变量的精度为64位.
COMPLEX( KIND = DBL ),PARAMETER :: cj = (0.,1.)

INTEGER,INTENT(IN) :: N                                             !汉克尔函数的一阶导数的阶数.
REAL( KIND = NP ),INTENT(IN) :: x                                    !汉克尔函数的一阶导数的自变量.
COMPLEX( KIND = DBL ),INTENT(OUT) :: H1                             !汉克尔函数的一阶导数.

    H1 = (1. / 2.) * (BESSEL_JN(-1 + N, x) - BESSEL_JN(1 + N, x)) + cj * (1. / 2.) * ( BESSEL_YN(-1 + N, x) - BESSEL_YN(1 + N, x))

END SUBROUTINE Hankel1