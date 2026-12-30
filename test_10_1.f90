program enshu_10_1
    implicit none 
    integer,parameter::n=9,m=99
    real(8)::a(n,n),b(n),a_100(m,m),b_100(m)
    real(8)::a_org(n,n),b_org(n),a_100_org(m,m),b_100_org(m)
    real(8)::dx,x,p,q,r,y_left,y_right,f 
    integer::i,info,ipiv(n),ipiv_100(m)
    y_left=1.0d0 
    y_right=2.0d0 
    a=0 
    dx=1.0d0/dble(n+1)
    p=1.0d0-dx 
    q=-2.0d0+dx**2.0d0 
    r=1.0d0+dx 
    do i=1,n 
        a(i,i)=q 
    end do
    do i=1,n-1 
        a(i,i+1)=r 
        a(i+1,i)=p 
    end do
    do i=1,n 
        x=dble(i)*dx 
        b(i)=-(dx**2)*(x-2.0d0)
    end do
    x=dx 
    b(1)=b(1)-p*y_left 
    x=n*dx 
    b(n)=b(n)-r*y_right 
    a_org=a 
    b_org=b 
    call dgesv(n,1,a(1:n,1:n),n,ipiv,b(1:n),n,info)
    write(*,*)'bunkatsusuu=10'
    write(*,*)'info=',info 
    write(*,'(F12.1,2F12.6)')0.0,1.0,f(0.0d0)
    do i=1,n 
        x=dble(i)*dx 
        write(*,'(F12.1,2F12.6)')x,b(i),f(x)
    end do

    a_100=0
    dx=1.0d0/dble(m+1)
    p=1.0d0-dx
    q=-2.0d0+dx**2.0d0
    r=1.0d0+dx
    do i=1,m 
        a_100(i,i)=q 
    end do
    do i=1,m-1 
        a_100(i,i+1)=r 
        a_100(i+1,i)=p 
    end do
    do i=1,m 
        x=dble(i)*dx 
        b_100(i)=-(dx**2)*(x-2.0d0)
    end do
    b_100(1)=b_100(1)-p*y_left 
    b_100(m)=b_100(m)-r*y_right
    a_100_org=a_100 
    b_100_org=b_100 
    call dgesv(m,1,a_100(1:m,1:m),n,ipiv_100,b_100(1:m),m,info)
    write(*,*)'bukatsusuu=100'
    write(*,*)'info=',info 
    write(*,'(F12.1,2F12.6)')0.0,y_left,f(0.0d0)
    do i=1,m
        x=dble(i)*dx 
        write(*,'(F12.1,2F12.6)')x,b(i),f(x)
    end do
    write(*,'(F12.1,2F12.6)')1.0,2.0,f(1.0d0)
end program 


 

function f(x)
    implicit none
    real(8)::x,f 
    f=(-3.0d0+(3.0d0-exp(1.0d0))*x)*exp(-x)-x+4.0d0 
end function 


    