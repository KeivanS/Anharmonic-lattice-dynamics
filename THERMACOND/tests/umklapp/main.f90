program driver
 use umklapp_rules
 implicit none
 real(8) :: g(3,3)
 integer :: n(3),ic,nk,i,j,k,a,b,m,ip,im
 real(8), allocatable :: kp(:,:)
 integer, allocatable :: idx(:,:)
 read(*,*) g(:,1); read(*,*) g(:,2); read(*,*) g(:,3); read(*,*) n, ic
 nk=n(1)*n(2)*n(3); allocate(kp(3,nk),idx(3,nk))
 m=0
 do i=0,n(1)-1; do j=0,n(2)-1; do k=0,n(3)-1
    m=m+1; idx(:,m)=(/i,j,k/)
    kp(:,m)=(dble(i)/n(1)-0.5d0*ic)*g(:,1)+(dble(j)/n(2)-0.5d0*ic)*g(:,2)+(dble(k)/n(3)-0.5d0*ic)*g(:,3)
 enddo; enddo; enddo
 call ws_images_setup(nk,kp,g(:,1),g(:,2),g(:,3))
 do a=1,nk; do b=1,nk
    ip=mi(idx(:,a)+idx(:,b),+1); im=mi(idx(:,a)-idx(:,b),-1)
    write(*,'(3i7,l2,i7,l2)') a,b,ip,ws_normal(a,b,ip,1),im,ws_normal(a,b,im,-1)
 enddo; enddo
contains
 integer function mi(v,s)
 ! mesh index of q_a + s q_b. Mesh point x has reduced coordinate x/n - ic/2, so the sum has
 ! (xa + s xb)/n - ic (1+s)/2 = x3/n - ic/2  =>  x3 = xa + s xb - ic s n/2 (mod n)
 integer, intent(in) :: v(3),s
 integer :: w(3),t
 do t=1,3
    if (ic.eq.1) then
       if (mod(n(t),2).ne.0) stop 'centred mesh needs even n'
       w(t)=modulo(v(t) - s*n(t)/2, n(t))
    else
       w(t)=modulo(v(t),n(t))
    endif
 enddo
 mi = (w(1)*n(2)+w(2))*n(3)+w(3)+1
 end function mi
end program driver
