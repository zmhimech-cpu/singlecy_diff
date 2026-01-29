 PROGRAM Single_Cylinder_Diffraction
!***********************************************************************************************************************!
!
!           Version 1.0              Name: yufajun
!
!           Date:2015/8/9         单位：中国科学院力学研究所
!           
!程序说明：本程序是求解坐底单柱绕射问题的求解程序,经与文献及 Mathmatica 对比验证无误,本程序相关解释及问题如下：
!
!          1.Part1 : 第一类整数阶的贝塞尔函数BesselJ(用户自定义函数 mbsl1(n, x)), n--贝塞尔函数的阶数,为整数非负数.
!                    第二类整数阶的贝塞尔函数BesselJ(用户自定义函数 mbsl2(n, x)), n--贝塞尔函数的阶数,为整数非负数,在计算
!                    BesselY时需调用第一类贝塞尔函数BesselJ.
!                    Fortran 2003 内置函数库有Bessel函数，应当直接调用.具体形式： BESSEL_JN (n , x ), BESSEL_YN (n , x ).
!                    Fortran 2003 文档,英特尔开发人员专区：https://software.intel.com/zh-cn/node/580801.
!
!                    一定要注意：徐士良关于第一类整数阶贝塞尔函数mbsl1和第二类整数阶贝塞尔函数mbsl2默认阶数 >= 0,当输入阶
!                    数为负值时,按正值计算并输出阶数的正值.而内置的贝塞尔函数在文档中虽要求阶数不为负,但实际验证正负均符合
!                    要求,本程序即调用内置的贝塞尔函数.
!          
!          2.Part2 : Bessel_Derivatives--贝塞尔函数的导数.子程序BesselJ1(i,N,x,J1)--第一类贝塞尔函数的一阶导数.
!                    子程序Hankel(N,x,H)--汉克尔函数.子程序Hankel1(i,N,x,H1)--汉克尔函数的一阶导数.i--选择性系数，处理贝
!                    塞尔函数阶数为负数的情况.由于用户自定义贝塞尔函数和内置的贝塞尔函数都默认贝塞尔函数的阶数N>=0,而在贝
!                    塞尔函数的一阶导数和汉克尔函数的一阶导数在当N = 0时会出现阶数为-1的情况,尤其在有波流运动的情况下会用
!                    到贝塞尔函数的二阶导数，则出现了阶数为-2的情况,因此需要条件语句判断并利用贝塞尔函数阶数正负的关系转化.
!
!          3.Part3 : 速度势计算子程序Velocity_Potential.
!                    Vel_Potential_ID--无流总速度势.
!                    Vel_Potential_D---无流绕射速度势.
!                    Vel_Potential_I---无流入射速度势.
!
!          4.Part4 : 变步长的辛普生二重积分法子程序.有三部分：外围积分计算子程序simpsion_2_out,内层积分计算子程序simpsion_2_in
!                    内层积分上下限传入子程序FS,子程序作为参数传入上述子程序.用户自定义函数Re_Fx,Im_Fx.分别取波浪力的复变函数
!                    表达式的实部虚部分别进行积分.Re_Fx,Im_Fx作为参数传入上述子程序.
!
!          5.Part5 : f0_z0函数,单独作为用户自定义程序写出,后面还要补充fn/zn.
!
!参数传递过程： 主程序Single_Cylinder_Diffraction --> simpsion_2_out --> simpsion_2_in --> Re_Fx,Im_Fx --> Vel_PotentialID_Sub
!               --> f0_z0 --> BesselJ1,Hankel1,Hankel --> BesselJ,BesselY
!
!          重要说明：本程序的速度势函数是按照指数形式写出的,此时截断项m = [-m0,m0].
!
!*************************************************************************************************************************!
IMPLICIT NONE

  EXTERNAL FS,Re_Fx,Im_Fx

!定义常量.
  INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)              !定义实数变量的精度为64位.
  INTEGER,PARAMETER :: DBL = SELECTED_REAL_KIND(p = 13)        !对虚数双精度的定义.
  REAL( KIND = NP ),PARAMETER :: PI = 3.1415926                 !圆周率.

!输入参数.
  INTEGER :: l0 = 5                                             !傅里叶模态m,l的截断项,范围[0,m0].
  INTEGER :: m0 = 5                                             !傅里叶模态m,l的截断项,范围[0,m0].
  INTEGER :: q0 = 6                                             !特征模态n,q的截断项,即kn的截断个数，范围[0,n0 - 1].
  INTEGER :: n0 = 6                                             !特征模态n,q的截断项,即kn的截断个数，范围[0,n0 - 1].

!辛普生积分的实际参数.
  REAL( KIND = NP ) :: Gravity_acce                              !重力加速度.
  REAL( KIND = NP ) :: Amplitude                                 !波幅.
  REAL( KIND = NP ) :: w0                                        !由色散关系解出入射波频率.
  REAL( KIND = NP ) :: k0                                        !波数.
  REAL( KIND = NP ) :: d                                         !水深度.
  REAL( KIND = NP ) :: a                                         !半径,r =a.
  REAL( KIND = NP ) :: Density                                   !流体密度.
  REAL( KIND = NP ) :: Beta                                      !波浪入射角.

!中间变量,子程序simpsion_2_out的其他变量.
  REAL( KIND = NP ) :: Re_Fx                                     !坐底单柱受力表达式的实部,积分之前.
  REAL( KIND = NP ) :: Im_Fx                                     !坐底单柱受力表达式的虚部,积分之前.
  REAL( KIND = NP ) :: a1,b1                                     !对于变量z的积分上下限,范围[-d, 0].
  REAL( KIND = NP ) :: eps                                       !辛普生二重积分的精度控制.
  REAL( KIND = NP ) :: Force_Fx_all_Re                           !坐底单柱受力结果的实数部分.
  REAL( KIND = NP ) :: Force_Fx_all_Im                           !坐底单柱受力结果的虚数部分.
  REAL( KIND = NP ) :: Relative_Force_Fx                         !坐底单柱受力无量纲结果.
  REAL( KIND = NP ) :: F                                         !坐底单柱受力无量纲参数.
  REAL( KIND = NP ) :: ka                                        !无量纲循环波数.
  REAL( KIND = NP ) :: v                                         !自由面边界条件的系数.
  COMPLEX( KIND = DBL ) :: Force_Fx_all                         !坐底单柱受力的复数结果.
!***********************************************************************************************************************!
!
!                                                 新建输出文件.
!
!***********************************************************************************************************************!
INTEGER :: unit, ierror                                          !I/O单元号,用于指定输出位置.打开文件错误指示号.
CHARACTER(len = 80) :: filename                                  !文件名称变量.

    Gravity_acce = 9.8
    Amplitude = 1.0
    a = 10.0
    d = a
    Density = 1.0
    Beta = 0.

    unit = 25
    F = Density * Gravity_acce * Amplitude * a * a                 !目的：无量纲化参数.

    filename = 'C:\Users\Administrator\Desktop\out\ForceFx.txt'

    OPEN(UNIT = unit, FILE = filename, STATUS = 'REPLACE', ACTION = 'WRITE', &
          IOSTAT = ierror)
    openif: IF(ierror == 0) THEN
            
DO ka = 0.2, 3.2, 0.1                                              !对波数循环.

    k0 = ka / a                                                    !波数.
    w0 = SQRT(Gravity_acce * k0 * TANH(k0 * d))                    !由色散关系解出的入射波频率.
    v = w0**2 / Gravity_acce                                       !自由面边界条件的系数.

!求解坐底单柱的受力和力矩.
     a1 = -d
     b1 = 0.0
     eps = 0.0001

    CALL simpsion_2_out(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a, Density,&
                a1, b1, FS, Re_Fx, eps, Force_Fx_all_Re)

    CALL simpsion_2_out(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a, Density,&
                a1, b1, FS, Im_Fx, eps, Force_Fx_all_Im)

    !Relative_Force_Fx = SQRT(Force_Fx_all_Re**2 + Force_Fx_all_Im**2) / F
    Force_Fx_all = CMPLX(Force_Fx_all_Re, Force_Fx_all_Im,DBL)       !将受力的实部与虚部组合成力的复数表达式结果.

    Relative_Force_Fx = ABS(Force_Fx_all / F)                        !求无量纲化的受力.
    WRITE(25,100) ka, Force_Fx_all, Relative_Force_Fx
    100 FORMAT (1X,'ka = ',F5.2,1X,'Force_Fx_all = ',2F16.5,1X,'Relative_Force_Fx = ',F10.5)
END DO

     ELSE openif

     WRITE(*,200) 
     200 FORMAT (1X,'打开文件发生错误.')

     END IF openif

     CLOSE (UNIT = 25)                                               !关闭文件.

END PROGRAM Single_Cylinder_Diffraction


!***********************************************************************************************************************!
!
!                                 辛普生二重积分内维积分的上下限
!                                   
!***********************************************************************************************************************!

SUBROUTINE FS(y1, y2)
  INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)   !定义实数变量的精度为64位.
  REAL( KIND = NP ),PARAMETER :: PI = 3.1415926

  REAL( KIND = NP ),INTENT(OUT) :: y1                 !对角度积分的下限.
  REAL( KIND = NP ),INTENT(OUT) :: y2                 !对角度积分的上限.
  y1 = 0.
  y2 = 2. * PI
  RETURN
END SUBROUTINE FS

!***********************************************************************************************************************!
!
!                                      对受力取实部与虚部,分别进行辛普生二微积分.
!                                      Re_Fx---实部.                Im_Fx---虚部
!                                      此过程用以下两个函数实现.            
!                                   
!***********************************************************************************************************************!
!
!                                         坐底单柱受力的实部.
!
!***********************************************************************************************************************!

  FUNCTION Re_Fx(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a, Density, z, Radian_Angle)

  IMPLICIT NONE

!常量.
  INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)              !定义实数变量的精度为64位.
  INTEGER,PARAMETER :: DBL = SELECTED_REAL_KIND(p = 13)        !对虚数双精度的定义.
  COMPLEX( KIND = DBL ),PARAMETER :: cj = (0.,1.)              !虚数单位i.
!局部变量.
  REAL( KIND = NP ) :: Re_Fx                                     !坐底单柱受力积分部分之实部.
  COMPLEX( KIND = DBL ) :: Force_Fx                             !坐底单柱受力的表达式.

!子程序Vel_PotentialID_Sub的实际参数.
 
  REAL( KIND = NP ),INTENT(IN) :: Gravity_acce                   !重力加速度.
  REAL( KIND = NP ),INTENT(IN) :: Amplitude                      !波幅.
  REAL( KIND = NP ),INTENT(IN) :: w0                             !由色散关系解出入射波频率.
  REAL( KIND = NP ),INTENT(IN) :: k0                             !波数.
  REAL( KIND = NP ),INTENT(IN) :: z                              !z方向深度,范围[-d,0].
  REAL( KIND = NP ),INTENT(IN) :: d                              !水深度.
  INTEGER,INTENT(IN) :: m0                                      !傅立叶截断项的数值，即m的取值.
  REAL( KIND = NP ),INTENT(IN) :: a                              !半径,r =a.
  REAL( KIND = NP ),INTENT(IN) :: Radian_Angle                   !角度θ.
  REAL( KIND = NP ),INTENT(IN) :: Density                        !流体密度.
  REAL( KIND = NP ),INTENT(IN) :: Beta                           !波浪入射角.
  COMPLEX( KIND = DBL ) :: Vel_Potential_ID                      !速度势求和部分.
  

!调用速度势子程序.

  CALL Vel_PotentialID_Sub(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a, Density, z, Radian_Angle, a, Vel_Potential_ID)
                           
  Force_Fx = -Density * a * cj * w0 * Vel_Potential_ID * COS(Radian_Angle) 
  Re_Fx = REAL(Force_Fx)                                          !求受力表达式的实部.

  RETURN
  END FUNCTION Re_Fx

!***********************************************************************************************************************!
!
!                                         坐底单柱受力的虚部.
!
!***********************************************************************************************************************!
  
  FUNCTION Im_Fx(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a, Density, z, Radian_Angle)

  IMPLICIT NONE

!常量.
  INTEGER,PARAMETER :: NP = SELECTED_REAL_KIND(8)              !定义实数变量的精度为64位.
  INTEGER,PARAMETER :: DBL = SELECTED_REAL_KIND(p = 13)        !对虚数双精度的定义.
  COMPLEX( KIND = DBL ),PARAMETER :: cj = (0.,1.)              !虚数单位i.
!局部变量.
  REAL( KIND = NP ) :: Im_Fx                                     !坐底单柱受力积分部分之虚部.
  COMPLEX( KIND = DBL ) :: Force_Fx                             !坐底单柱受力的表达式.

!子程序Vel_PotentialID_Sub的实际参数.
  REAL( KIND = NP ),INTENT(IN) :: Gravity_acce                   !重力加速度.
  REAL( KIND = NP ),INTENT(IN) :: Amplitude                      !波幅.
  REAL( KIND = NP ),INTENT(IN) :: w0                             !由色散关系解出入射波频率.
  REAL( KIND = NP ),INTENT(IN) :: k0                             !波数.
  REAL( KIND = NP ),INTENT(IN) :: z                              !z方向深度,范围[-d,0].
  REAL( KIND = NP ),INTENT(IN) :: d                              !水深度.
  INTEGER,INTENT(IN) :: m0                                      !傅立叶截断项的数值，即m的取值.
  REAL( KIND = NP ),INTENT(IN) :: a                              !半径,r =a.
  REAL( KIND = NP ),INTENT(IN) :: Radian_Angle                   !角度θ.
  REAL( KIND = NP ),INTENT(IN) :: Density                        !流体密度.
  REAL( KIND = NP ),INTENT(IN) :: Beta                           !波浪入射角.
  COMPLEX( KIND = DBL ) :: Vel_Potential_ID                      !速度势求和部分.
  

!调用速度势子程序.

  CALL Vel_PotentialID_Sub(Beta, Gravity_acce, Amplitude, w0, k0, d, m0, a, Density, z, Radian_Angle, a, Vel_Potential_ID)
  
  Force_Fx = -Density * a * cj * w0 * Vel_Potential_ID * COS(Radian_Angle) 
  Im_Fx = AIMAG(Force_Fx)                                         !求受力表达式的虚部.
  RETURN
  END FUNCTION Im_Fx

