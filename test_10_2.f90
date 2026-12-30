program enshu_10_2
 implicit none
 integer,parameter::n=9,m=99
 real(8)::a(n,n),b(n),a_100(m,m),b_100(m)
 real(8)::a_org(n,n),b_org(n),a_100_org(m,m),b_100_org(m)
 real(8)::dx,x,p,q,r,y_left,y_right,T_1,T_2,T_3
 integer::i,info,ipiv(n),ipiv_100(m)
 y_left=10.0d0
 y_right=20.0d0
 a=0
 dx=1.0d0/dble(n+1)
 p=1.0d0
 q=-2.0d0
 r=1.0d0
 do i=1,n
  a(i,i)=q
 end do
 do i=1,n-1
  a(i,i+1)=r
  a(i+1,i)=p
 end do
 do i = 1, n
  x = dble(i) * dx
  if (0.25d0 <= x .and. x <= 0.55d0) then
   b(i) = (100.0d0 / 3.0d0) * dx**2
  else
   b(i) = 0.0d0
  end if
 end do
 b(1)=b(1)-y_left
 b(9)=b(9)-y_right
 a_org=a
 b_org=b
 call dgesv(n,1,a(1:n,1:n),n,ipiv,b(1:n),n,info)
 write(*,*)'bunkatsusuu=10'
 write(*,*)'info=',info
 write(*,*)'x 差分法　　　解析解'
 write(*,'(F12.1,2F12.6)') 0.0d0, y_left, T_1(0.0d0)
 do i = 1, n
  x = dble(i) * dx
  if (x < 0.25d0) then
   write(*,'(F12.1,2F12.6)') x, b(i), T_1(x)
  else if (x <= 0.55d0) then
   write(*,'(F12.1,2F12.6)') x, b(i), T_2(x)
  else
   write(*,'(F12.1,2F12.6)') x, b(i), T_3(x)
  end if
 end do
 
 a_100=0.0d0 
 dx=1.0d0/dble(m+1)
 p=1.0d0 
 q=-2.0d0 
 r=1.0d0 
 do i=1,m 
     a_100(i,i)=q 
 end do
 do i=1,m-1 
     a_100(i,i+1)=r 
     a_100(i+1,i)=p
 end do
 do i=1,24 
     b_100(i)=0.0d0 
 end do
 do i=25,55 
     b_100(i)=(100d0/3d0)*dx**2 
 end do 
 do i=56,m 
     b_100(i)=0.0d0 
 end do
 b_100(1)=b_100(i)-y_left 
 b_100(m)=b_100(m)-y_right 
 a_100_org=a_100 
 b_100_org=b_100 
 call dgesv(m,1,a_100(1:m,1:m),m,ipiv_100,b_100(1:m),m,info)
 write(*,*)'x　　　差分法　　　解析解'
 write(*,*)'info=',info 
 write(*,'(F12.2,2F12.6)')0.0,10.0,T_1(0.0d0)
 do i=1,24 
     x=dble(i)*dx 
     write(*,'(F12.2,2F12.6)')x,b_100(i),T_1(x)
 end do 
 do i=25,55 
     x=dble(i)*dx 
     write(*,'(F12.2,2F12.6)')x,b_100(i),T_2(x)
 end do 
 do i=56,m 
     x=dble(i)*dx
     write(*,'(F12.2,2F12.6)')x,b_100(i),T_3(x)
 end do
 write(*,'(F12.2,2F12.6)')1.0,20.0,T_3(1.0d0)
end program enshu_10_2


function T_1(x)
   implicit none
   real(8)::x,T_1
   T_1=4.0d0*x+10.0d0
end function

function T_2(x)
   implicit none
   real(8)::x,T_2
   T_2=(100.0d0/6.0d0)*x**2.0d0-(13.0d0/3.0d0)*x+265.0d0/24.0d0
end function

function T_3(x)
   implicit none
   real(8)::x,T_3
   T_3=14.0d0*x+6.0d0
end function