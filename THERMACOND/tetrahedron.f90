!===================================================================
 subroutine make_kp_reg_tet(nx,ny,nz,sx,sy,sz,kpt,wkt)
! generate a regular mesh for tetrahedron method (same as make_kp_reg)

    use geometry
    use params, only : tolerance,margin,nconfigs,classical,fdfiles,threemtrx,lamin,lamax,nshells,include_fc,tmin,tmax,verbose
    use tc_params
    use tetrahedron
    use lattice
    use ios, only : ulog,uposcar,uparams,utraj,ufco,umap,umatrx,utimes,ufc1,ufc2,ufc3,ufc4,ufc,ufit1,ufit2,ufit3,ufit4,uborn,write_out
    use tc_ios
    use kpoints , only : nc,nkc

    implicit none
    integer :: i,j,k,l,nx,ny,nz,nk,nt,np,ierr,pt(8)
    real(8) q(3),ep(3),sx,sy,sz,kpt(3,nx*ny*nz),wkt(nx*ny*nz),shft(3)
    real(8) q1(3),q2(3),q3(3),q4(3),q5(3),q6(3),q7(3),q8(3)
    integer inside, i1, j1, k1, nk1
    integer cdiag(3),ptc(4),ic(3),jd
    real(8) dl,dlmin

!    type(tetra), allocatable :: tet(:)
    open(126,file='KPOINT_tet.MP',status='unknown')
    write(126,*)'# i ,kp(:,i), wk(i)'
    ep = 0d0  ! shift by a small amount so that only one boundary K remains in the FBZ after folding
! same mesh as make_kp_reg (modules.f90): Gamma-centred, i.e. shifted by -(g1+g2+g3)/2, only
! when all three divisions are even. The corners below must be mesh points too: with the shift
! applied to them unconditionally an odd mesh stopped in get_k_info ("is not a kpoint").
    shft = 0
    if (mod(nx,2).eq.0 .and. mod(ny,2).eq.0 .and. mod(nz,2).eq.0) shft = (-0.5d0)*(g1+g2+g3)

!    allocate(tet((nx-1)*(ny-1)*(nz-1)*6), stat=ierr)
!    if (ierr/=0) print*, "tet : Allocation failed"

    nk = 0                                                                  
    do i = 1,nx
    do j = 1,ny
    do k = 1,nz
       nk = nk+1                                                                !makes kpt(3,nk) mesh in reciprocal space
       q = ((i-1+sx)/nx)*g1 + ((j-1+sy)/ny)*g2 + ((k-1+sz)/nz)*g3 + ep
       kpt(:,nk) = q(:) 
       wkt(nk)=1d0/nkc                                                          !1 divided by number of points
      
    enddo
    enddo
    enddo
 
! Six tetrahedra per mesh cell, all sharing the SHORTEST of the cell's four main diagonals (2026-12-06):
! the tetrahedra are the most compact (Bloechl's choice; phono3py: Togo et al., arXiv 2301.05784, Sec. VII.1).
! The diagonal joins corner cdiag (offsets 0/1 along g1/nx, g2/ny, g3/nz) and the opposite corner. Before, the
! split was fixed (diagonal pt3-pt6, g1-g2+g3), for fcc 1.9 times the shortest one: Ge 6^3 kappa slightly
! anisotropic (xx..zz up to 0.14 %), now isotropic. Test: THERMACOND/REFERENCE/tetrahedron.
    dlmin=huge(1d0) ; cdiag=0
    do jd=0,3                         ! start corners (000),(100),(010),(001); diagonal to the opposite corner
       ic=0 ; if (jd.gt.0) ic(jd)=1
       dl=sqrt(sum(((1-2*ic(1))*v2a(g1)/nx+(1-2*ic(2))*v2a(g2)/ny+(1-2*ic(3))*v2a(g3)/nz)**2))
       if (dl.lt.dlmin*(1-1d-9)) then ; dlmin=dl ; cdiag=ic ; endif
    enddo
    write(ulog,*)'MAKE_KP_REG_TET: tetrahedra about the shortest main diagonal, from corner ',cdiag,' length ',dlmin
! assigning kpt number to each corner of tetrahedra   
    np = 0
    nt = 0
    do i = 1,nx
    do j = 1,ny
    do k = 1,nz
       np = np+1
!       if (k.eq.nz .or. j.eq.ny .or. i.eq.nx) cycle
       do l = 1,6
          q1 = ((i-1+sx)/nx)*g1 + ((j-1+sy)/ny)*g2 + ((k-1+sz)/nz)*g3 + shft
          q2 = q1 + (1d0/nx)*g1
          q3 = q1 + (1d0/ny)*g2
          q4 = q1 + (1d0/nx)*g1 + (1d0/ny)*g2
          q5 = q1 + (1d0/nz)*g3
          q6 = q1 + (1d0/nz)*g3 + (1d0/nx)*g1
          q7 = q1 + (1d0/nz)*g3 + (1d0/ny)*g2
          q8 = q1 + (1d0/nz)*g3 + (1d0/nx)*g1 + (1d0/ny)*g2

          call get_k_info(q1,NC,nk1,i1,j1,k1,g1,g2,g3,inside)
          pt(1)=nk1
          call get_k_info(q2,NC,nk1,i1,j1,k1,g1,g2,g3,inside)
          pt(2)=nk1
          call get_k_info(q3,NC,nk1,i1,j1,k1,g1,g2,g3,inside)
          pt(3)=nk1
          call get_k_info(q4,NC,nk1,i1,j1,k1,g1,g2,g3,inside)
          pt(4)=nk1
          call get_k_info(q5,NC,nk1,i1,j1,k1,g1,g2,g3,inside)
          pt(5)=nk1
          call get_k_info(q6,NC,nk1,i1,j1,k1,g1,g2,g3,inside)
          pt(6)=nk1
          call get_k_info(q7,NC,nk1,i1,j1,k1,g1,g2,g3,inside)
          pt(7)=nk1
          call get_k_info(q8,NC,nk1,i1,j1,k1,g1,g2,g3,inside)
          pt(8)=nk1

!          write(*,*) 'i,j,k=',i,j,k
!          write(*,*) 'pt=',pt
!          write(*,*) 'q1=',q1
!          write(*,*) 'q2=',q2
!          write(*,*) 'q3=',q3
!          write(*,*) 'q4=',q4
!          write(*,*) 'q5=',q5
!          write(*,*) 'q6=',q6
!          write(*,*) 'q7=',q7
!          write(*,*) 'q8=',q8

! stop

          nt = nt+1
	  
          call tet_path(l,cdiag,ptc)
          tet(nt)%p(1)%i = pt(ptc(1)) ; tet(nt)%p(2)%i = pt(ptc(2))
          tet(nt)%p(3)%i = pt(ptc(3)) ; tet(nt)%p(4)%i = pt(ptc(4))
      enddo
   enddo
   enddo
   enddo

    write(ulog,*)'KP_REG: Number of regular kpoints generated is=',nk

    if (mod(nx,2).eq.0 .and. mod(ny,2).eq.0 .and. mod(nz,2).eq.0 ) then
       do i=1,nk
          kpt(:,i) = kpt(:,i)+shft(:)
       enddo
    endif

    do i=1,nk
       write(126,2)i,kpt(:,i),wkt(i)
    enddo

 2  format(i7,2x,3(1x,f12.5),5x,f9.5)
 3  format(3(i3),2x,i6,2x,3(1x,f12.5),5x,f9.5)
    close(126)

  contains
   subroutine tet_path(l,c0,ptc)
!! Corners of the l-th of the six tetrahedra that fill a mesh cell about the main diagonal from corner c0 to
!! the opposite corner. A corner is given by offsets (i,j,k) in 0/1 along g1/nx, g2/ny, g3/nz; its index in pt
!! is 1 + i + 2j + 4k (pt(1)..pt(8) = q1..q8 of make_kp_reg_tet). Tetrahedron l is the path c0,
!! c0 + s_a e_a, c0 + s_a e_a + s_b e_b, opposite corner, with (a,b,c) the l-th permutation of (1,2,3) and
!! s = 1 - 2 c0; the six together fill the cell exactly once.
!! In:  l (1..6), c0(3) offsets (0/1) of the start corner.  Out: ptc(4) indices (1..8) into pt.  No side effects.
   integer, intent(in) :: l, c0(3)
   integer, intent(out) :: ptc(4)
   integer perm(3,6),c(3),m
   perm=reshape([1,2,3, 1,3,2, 2,1,3, 2,3,1, 3,1,2, 3,2,1],[3,6])
   c=c0 ; ptc(1)=1+c(1)+2*c(2)+4*c(3)
   do m=1,3
      c(perm(m,l))=1-c(perm(m,l))
      ptc(m+1)=1+c(1)+2*c(2)+4*c(3)
   enddo
   end subroutine tet_path
  end subroutine make_kp_reg_tet
!============================================================================
subroutine eigen_tet(nx,ny,nz,la,nkp)
! calculate eigenvalues at each corner of tetrahedra
use constants
use tetrahedron
use eigen
use kpoints

implicit none
integer j,k,la,nx,ny,nz,n,nkp,w

real(8) k_leng, k_leng_min
!real(8), intent(in) :: eival(n,nkp)
!type(tetra), intent(inout) :: tet((nx-1)*(ny-1)*(nz-1)*6)

k_leng_min=1.0

do j=1,(nx)*(ny)*(nz)*6                       !iterate over all tetrahedrons
   do k=1,4                                         !iterate over four corners of tetrahedron
!      do l=1,n                                      !iterate over band
         w = tet(j)%p(k)%i                          !label for kpt(3,i)
         tet(j)%p(k)%w=cnst*sqrt(eigenval(la,w))     !assigns eigenvalue for each band. eival(l,w) l=band#,w=kpt#
         
!         k_leng=sqrt(kpc(1,w)**2.0+kpc(2,w)**2.0+kpc(3,w)**2.0)
!         tet(j)%p(k)%w=100*k_leng
!
!         if (k_leng < k_leng_min .and. k_leng .ne. 0.0) then
!                 k_leng_min=k_leng
!         endif

!!         if (k_leng <= 1d-4) then
!!              tet(j)%p(k)%w(l)=1d-4
!!         endif

!      enddo
   enddo
enddo

!write(*,*) 'kleng_min=',k_leng_min

end subroutine eigen_tet



!============================================
subroutine weight_tet(nx,ny,nz,e)            !this subroutine allocates the weights tet(i)%p(j)%c(k) to each corner of the tetrahedron
use tetrahedron                                     !nx,ny,nz are meshing params.  nb is #ofbands. e is energy to do calc at. tet is the array of tetrahedrons
use constants
implicit none
integer i,j,k,l,m,nb,nx,ny,nz,uns(4),zero
real(8) :: e1,e2,e3,e4,e21,e31,e41,e32,e42,e43,en(4),en1(4),a1,a2,a3,a4,b11,b12,b21,b22,b31,b32,b41,b42
real(8) :: c11,c12,c21,c22,c31,c32,c41,c42
real(8) :: e, c4(4)
!type(tetra), intent(inout) :: tet((nx-1)*(ny-1)*(nz-1)*6)

real(8) small1, small2
small1=1d-10
small2=1d-10


zero=0

!   do i=1,(nx-1)*(ny-1)*(nz-1)*6    ! allocate weights for real terms
!      do j=1,nb
!         do k=1,4
!            en(k)=tet(i)%p(k)%w(j)
!         enddo            
!         do k=1,4
!            a1 = 1      
!            do l=1,4
!               if (l.eq.k) cycle
!               a1 = a1*(en(l)-en(k))
!            enddo
!            a2 = 0
!            do l=1,4
!               if (l.eq.k) cycle
!               a2 = a2 + (e-en(l))/(en(k)-en(l))*log(abs(e-en(k)))
!            enddo
!            a3 = 0
!            do l=1,4
!               if (l.eq.k) cycle
!               a4 = 1
!               do m=1,4
!                  if (m.eq.l) cycle
!                  a4 = a4*(en(m)-en(l))
!               enddo
!               a3 = a3 + (e-en(l))**3/a4*log(abs(e-en(l)))/(en(k)-en(l))
!            enddo
!            tet(i)%p(k)%d(j) = (e-en(k))**2/a1*(1+a2)+a3
!         enddo   
!      enddo   
!   enddo   

do i=1,(nx)*(ny)*(nz)*6    ! allocate weights for imaginary terms
   do k=1,4
      en(k)=tet(i)%p(k)%w         !takes four corner energies and puts them in an array
   enddo
   call tet_weights1(en,e,c4)        ! 2026-12-06: the body of this loop, now one routine for one tetrahedron
   do k=1,4
      tet(i)%p(k)%c=c4(k)
   enddo
enddo

end subroutine weight_tet

!=======================================================================================
subroutine tet_weights1(en_in,e,c)
!! Linear-tetrahedron weights of the four corners of ONE tetrahedron for delta(e - E(k)), E linear inside it
!! (2026-12-06: the body of the loop of weight_tet, unchanged, so that single tetrahedra can be weighted).
!! In: en_in(4) corner energies, e the energy. Out: c(4) corner weights, in the order of en_in (the
!! integral over the tetrahedron is sum_k c(k) f_k times its volume fraction, as tet(i)%p(k)%c).
!! No side effects (thread-safe).
implicit none
real(8), intent(in) :: en_in(4), e
real(8), intent(out) :: c(4)
integer k,l,uns(4)
real(8) :: e1,e2,e3,e4,e21,e31,e41,e32,e42,e43,en(4),en1(4),b11,b12,b21,b22,b31,b32,b41,b42
real(8) :: c11,c12,c21,c22,c31,c32,c41,c42
real(8) small1, small2
small1=1d-10
small2=1d-10
!   do j=1,nb
      do k=1,4
         en(k)=en_in(k)         !takes four corner energies and puts them in an array
         !en(k)=100.15+.1*k
      enddo
      en1=en
      call ssort(en,uns,4)              !sorts the four corner energies from highest to lowest, i.e. en(1) = highest, en(4) = lowest
!      do k=1,4                          !this do loop assigns the original corner to the newly sorted en(i) array. see below.
     if (en(1).ne.en(2) .and. en(2).ne.en(3) .and. en(3).ne.en(4)) then
        do k=1,4
           if (en(k).eq.en1(1)) then
              uns(k) = 1
           elseif (en(k).eq.en1(2)) then
              uns(k) = 2
           elseif (en(k).eq.en1(3)) then
              uns(k) = 3
           elseif (en(k).eq.en1(4)) then
              uns(k) = 4
           endif
        enddo 
      else
         do k=1,4
            if (en(k).eq.en1(1)) then
               uns(k) = 1
            elseif (en(k).eq.en1(2)) then
               uns(k) = 2
            elseif (en(k).eq.en1(3)) then
               uns(k) = 3
            elseif (en(k).eq.en1(4)) then
               uns(k) = 4
            endif
            if (k.ne.1) then
               do l=1,k-1
                  if (uns(l).eq.uns(k) .and. uns(k).eq.1) then
                     if (en(k).eq.en1(2)) then
                        uns(k) = 2
                     elseif (en(k).eq.en1(3)) then
                        uns(k) = 3
                     elseif (en(k).eq.en1(4)) then
                        uns(k) = 4
                     endif
                  elseif (uns(l).eq.uns(k) .and. uns(k).eq.2) then
                     if (en(k).eq.en1(3)) then
                        uns(k) = 3
                     elseif (en(k).eq.en1(4)) then 
                        uns(k) = 4
                     endif
                  elseif (uns(l).eq.uns(k) .and. uns(k).eq.3) then
                     uns(k) = 4
                  endif
               enddo
            endif
         enddo
      endif

 !     enddo
      e1 = en(4)
      e2 = en(3)
      e3 = en(2)
      e4 = en(1)
      e21 = e2-e1
      e31 = e3-e1
      e41 = e4-e1
      e32 = e3-e2
      e42 = e4-e2
      e43 = e4-e3

! from here sy to avoid numerical error
! (2026-12-06: '>= 0' instead of '> 0'. The differences are >= 0 after the sort; with two corners at EXACTLY the
!  same energy and the energy equal to it, the first branch gave 0/0 = NaN. Now the weights are 0 there: for two
!  equal corners the iso-surface is an edge (DOS 0, exact); for three it is a face, where the DOS jumps and 0 is
!  the value from below.)
      if (abs(e21) < small1 .and. e21 >= 0.0) then
           e21=small2
      endif
      if (abs(e21) < small1 .and. e21 < 0.0) then
           e21=-small2
      endif

      if (abs(e31) < small1 .and. e31 >= 0.0) then
           e31=small2
      endif
      if (abs(e31) < small1 .and. e31 < 0.0) then
           e31=-small2
      endif

      if (abs(e41) < small1 .and. e41 >= 0.0) then
           e41=small2
      endif
      if (abs(e41) < small1 .and. e41 < 0.0) then
           e41=-small2
      endif

      if (abs(e42) < small1 .and. e42 >= 0.0) then
           e42=small2
      endif
      if (abs(e42) < small1 .and. e42 < 0.0) then
           e42=-small2
      endif

      if (abs(e43) < small1 .and. e43 >= 0.0) then
           e43=small2
      endif
      if (abs(e43) < small1 .and. e43 < 0.0) then
           e43=-small2
      endif


! to here sy


      if (e.lt.e1 .or. e.gt.e4) then
          c(uns(4)) = 0     !p(uns(4)) is the point with the lowest energy
          c(uns(3)) = 0     !p(uns(3)) is the point with the second lowest energy
          c(uns(2)) = 0     !p(uns(2)) is the point with the second highest energy
          c(uns(1)) = 0     !p(uns(1)) is the point with the highest energy
      elseif (e1.le.e .and. e.le.e2) then
          c(uns(4)) = ((e2-e)/e21+(e3-e)/e31+(e4-e)/e41)*(e-e1)**2/(e41*e31*e21)
          c(uns(3)) = (e-e1)**3/(e21**2*e31*e41)
          c(uns(2)) = (e-e1)**3/(e21*e31**2*e41)
          c(uns(1)) = (e-e1)**3/(e21*e31*e41**2)
      elseif (e2.le.e .and. e.le.e3) then
          c11 = (e3-e)/e31**2
          c12 = (e4-e)/e41**2
          c21 = (e3-e)/e32**2
          c22 = (e4-e)/e42**2
          c31 = (e-e2)/e32**2
          c32 = (e-e1)/e31**2
          c41 = (e-e2)/e42**2
          c42 = (e-e1)/e41**2
          b11 = (e3-e)*(e-e2)/(e42*e32)+(e4-e)*(e-e1)/(e41*e42)+(e3-e)*(e-e1)/(e32*e41)
          b12 = (e4-e)*(e-e1)/(e42*e31)+(e4-e)*(e-e2)/(e42*e32)+(e3-e)*(e-e1)/(e31*e32)
          b21 = (e3-e)*(e-e2)/(e42*e31)+(e4-e)*(e-e2)/(e42*e41)+(e3-e)*(e-e1)/(e31*e41)
          b22 = (e3-e)*(e-e2)/(e32*e31)+(e4-e)*(e-e1)/(e41*e31)+(e4-e)*(e-e2)/(e32*e41)
          b31 = (e3-e)*(e-e2)/(e42*e31)+(e4-e)*(e-e2)/(e42*e41)+(e3-e)*(e-e1)/(e31*e41)
          b32 = (e3-e)*(e-e2)/(e42*e32)+(e4-e)*(e-e1)/(e41*e42)+(e3-e)*(e-e1)/(e32*e41)
          b41 = (e3-e)*(e-e2)/(e32*e31)+(e4-e)*(e-e1)/(e41*e31)+(e4-e)*(e-e2)/(e32*e41)
          b42 = (e4-e)*(e-e1)/(e42*e31)+(e4-e)*(e-e2)/(e42*e32)+(e3-e)*(e-e1)/(e31*e32)
          c(uns(4)) = .5*(c11*b11+c12*b12)
          c(uns(3)) = .5*(c21*b21+c22*b22)
          c(uns(2)) = .5*(c31*b31+c32*b32)
          c(uns(1)) = .5*(c41*b41+c42*b42)
      else
          c(uns(4)) = (e4-e)**3/(e41**2*e42*e43)
          c(uns(3)) = (e4-e)**3/(e41*e42**2*e43)
          c(uns(2)) = (e4-e)**3/(e41*e42*e43**2)
          c(uns(1)) = ((e-e3)/e43+(e-e2)/e42+(e-e1)/e41)*(e4-e)**2/(e41*e42*e43)
      endif
!   enddo
end subroutine tet_weights1


!=======================================================================================
subroutine calc_tet(nx,ny,nz,ndn,kpt)        
!nx,ny,nz are meshing params. ndn is # of bands
!! calct is the result of the integration method for a function F(k)
!! doswt is the result of the integration method for a function F(k) = 1
use tetrahedron                                                             
use constants                                                               
use om_dos
use geometry
use ios, only : ulog,uposcar,uparams,utraj,ufco,umap,umatrx,utimes,ufc1,ufc2,ufc3,ufc4,ufc,ufit1,ufit2,ufit3,ufit4,uborn,write_out
use tc_ios
implicit none                                      

integer :: i,j,k,kk,l,nx,ny,nz,mesh,ndn
real(8) :: kfunc(nx*ny*nz),kpt(3,nx*ny*nz),kq
real(8) integrate_dos, total_dos

open(udos,file='dos_tet.dat',status='unknown')
open(udos+1,file='weightet.dat',status='unknown')

calct = 0
doswt = 0

! kfunc(i)=coefficient of the delta function in sum_k  kfunc(k)*delta(om-om(k))
do i=1,nx*ny*nz                                             
   kfunc(i) = 1  ! 1 gives the dos

!   kq = length(kpt(:,i)) 
!   kfunc(i) = 1/(exp(100*kq)-1+1d-4)
!   kfunc(i) = kq
!   kfunc(i) = 1/(kq**2+1d-4)   !kfunc(i) = 1
enddo

do i=1,wmesh   !for each energy om(i), assigns weights to corners of all tetrahedrons
  do k=1,ndn
     call eigen_tet(nx,ny,nz,k,nx*ny*nz)
     call weight_tet(nx,ny,nz,om(i))

      do j=1,(nx)*(ny)*(nz)*6  
         do l=1,4
            doswt(i,k) = doswt(i,k) + tet(j)%p(l)%c/((nx)*(ny)*(nz)*6)      !dos calculation
            calct(i,k) = calct(i,k) + tet(j)%p(l)%c/((nx)*(ny)*(nz)*6)*kfunc(tet(j)%p(l)%i) 
         enddo
      enddo 
  enddo
enddo

!do i=1,wmesh
!   write(udos,*)om(i),(calct(i,j),j=1,n)
!enddo

integrate_dos=0.0
total_dos=0.0
do i=1,wmesh
   total_dos=sum(doswt(i,:))
   integrate_dos=integrate_dos+total_dos*wmax/wmesh
   write(udos,15) om(i),i,integrate_dos,total_dos,(doswt(i,ndn-j+1),j=1,ndn)
enddo

integrate_dos=0.0
total_dos=0.0
do i=1,wmesh
   total_dos=sum(calct(i,:))
   integrate_dos=integrate_dos+total_dos*wmax/wmesh
   write(udos+1,15) om(i),i,integrate_dos,total_dos,(calct(i,ndn-j+1),j=1,ndn)
enddo

close(udos); close(udos+1)

15 format(99(1x,g10.4))


end subroutine calc_tet
!!-------------------------------------
 subroutine eigen_tet0(nkp,eig)
! assign eigenvalues to each corner of tetrahedra
 use tetrahedron
 implicit none
 integer j,k,nkp,n
 real(8), intent(in) :: eig(nkp)

 do j=1,nkp*6                 !iterate over all tetrahedra
    do k=1,4                  !iterate over four corners of tetrahedron
       n = tet(j)%p(k)%i      !label for kpt(3,i)
       tet(j)%p(k)%w=eig(n)   !assigns eigenvalue for each band. eival(l,w) l=band#,w=kpt#
     !  tet(j)%p(k)%w=cnst*sqrt(eig(n))
!     write(*,*)'j,k,n,tet(j)%p(k)%w',j,k,n,tet(j)%p(k)%w,eig(n)
    enddo
 enddo

 end subroutine eigen_tet0
!-------------------------------------
 subroutine weight_tet0(nkp,energy)
!this subroutine allocates the weights tet(i)%p(j)%c to each corner of the tetrahedron
! energy is the other argument of the delta function. tet is the array of tetrahedra
use tetrahedron

 implicit none
 integer i,j,k,l,m,nb,uns(4),zero
 real(8) :: e1,e2,e3,e4,e21,e31,e41,e32,e42,e43,en(4),en1(4),a1,a2,a3,a4,b11,b12,b21,b22,b31,b32,b41,b42
 real(8) :: c11,c12,c21,c22,c31,c32,c41,c42
 real(8), intent(IN) :: energy
!type(tetra), intent(inout) :: tet((nx-1)*(ny-1)*(nz-1)*6)
 integer nk_tet,nkp       
 real(8) small1, small2
 small1=1d-10
 small2=1d-10


 zero=0

!   do i=1,(nx-1)*(ny-1)*(nz-1)*6    ! allocate weights for real terms
!      do j=1,nb
!         do k=1,4
!            en(k)=tet(i)%p(k)%w(j)
!         enddo
!         do k=1,4
!            a1 = 1
!            do l=1,4
!               if (l.eq.k) cycle
!               a1 = a1*(en(l)-en(k))
!            enddo
!            a2 = 0
!            do l=1,4
!               if (l.eq.k) cycle
!               a2 = a2 + (e-en(l))/(en(k)-en(l))*log(abs(e-en(k)))
!            enddo
!            a3 = 0
!            do l=1,4
!               if (l.eq.k) cycle
!               a4 = 1
!               do m=1,4
!                  if (m.eq.l) cycle
!                  a4 = a4*(en(m)-en(l))
!               enddo
!               a3 = a3 + (e-en(l))**3/a4*log(abs(e-en(l)))/(en(k)-en(l))
!            enddo
!            tet(i)%p(k)%d(j) = (e-en(k))**2/a1*(1+a2)+a3
!         enddo
!      enddo
!   enddo
  nk_tet=nkp
!write(*,*)'nk_tetttttttttt',nk_tet
 do i=1,nk_tet*6    ! allocate weights for imaginary terms
!   do j=1,nb
      do k=1,4
         en(k)=tet(i)%p(k)%w         !takes four corner energies and puts them in an array
      enddo
      en1=en
      call ssort(en,uns,4)           !sorts the four corner energies from highest(1) to lowest(4)
!      do k=1,4                 !this do loop assigns the original corner to the newly sorted en(i) array.
     if (en(1).ne.en(2) .and. en(2).ne.en(3) .and. en(3).ne.en(4)) then
        do k=1,4
           if (en(k).eq.en1(1)) then
              uns(k) = 1
           elseif (en(k).eq.en1(2)) then
              uns(k) = 2
           elseif (en(k).eq.en1(3)) then
              uns(k) = 3
           elseif (en(k).eq.en1(4)) then
              uns(k) = 4
           endif
        enddo
      else
         do k=1,4
            if (en(k).eq.en1(1)) then
               uns(k) = 1
            elseif (en(k).eq.en1(2)) then
               uns(k) = 2
            elseif (en(k).eq.en1(3)) then
               uns(k) = 3
            elseif (en(k).eq.en1(4)) then
               uns(k) = 4
            endif
            if (k.ne.1) then
               do l=1,k-1
                  if (uns(l).eq.uns(k) .and. uns(k).eq.1) then
                     if (en(k).eq.en1(2)) then
                        uns(k) = 2
                     elseif (en(k).eq.en1(3)) then
                        uns(k) = 3
                     elseif (en(k).eq.en1(4)) then
                        uns(k) = 4
                     endif
                  elseif (uns(l).eq.uns(k) .and. uns(k).eq.2) then
                     if (en(k).eq.en1(3)) then
                        uns(k) = 3
                     elseif (en(k).eq.en1(4)) then
                        uns(k) = 4
                     endif
                  elseif (uns(l).eq.uns(k) .and. uns(k).eq.3) then
                     uns(k) = 4
                  endif
               enddo
            endif
         enddo
      endif

 !     enddo
      e1 = en(4)
      e2 = en(3)
      e3 = en(2)
      e4 = en(1)
      e21 = e2-e1
      e31 = e3-e1
      e41 = e4-e1
      e32 = e3-e2
      e42 = e4-e2
      e43 = e4-e3

! from here sy to avoid numerical error
! (2026-12-06: '>= 0' instead of '> 0'. The differences are >= 0 after the sort; with two corners at EXACTLY the
!  same energy and the energy equal to it, the first branch gave 0/0 = NaN. Now the weights are 0 there: for two
!  equal corners the iso-surface is an edge (DOS 0, exact); for three it is a face, where the DOS jumps and 0 is
!  the value from below.)
      if (abs(e21) < small1 .and. e21 >= 0.0) then
           e21=small2
      endif
      if (abs(e21) < small1 .and. e21 < 0.0) then
           e21=-small2
      endif

      if (abs(e31) < small1 .and. e31 >= 0.0) then
           e31=small2
      endif
      if (abs(e31) < small1 .and. e31 < 0.0) then
           e31=-small2
      endif

      if (abs(e41) < small1 .and. e41 >= 0.0) then
           e41=small2
      endif
      if (abs(e41) < small1 .and. e41 < 0.0) then
           e41=-small2
      endif

      if (abs(e42) < small1 .and. e42 >= 0.0) then
           e42=small2
      endif
      if (abs(e42) < small1 .and. e42 < 0.0) then
           e42=-small2
      endif

      if (abs(e43) < small1 .and. e43 >= 0.0) then
           e43=small2
      endif
      if (abs(e43) < small1 .and. e43 < 0.0) then
           e43=-small2
      endif


! to here sy


      if (energy.lt.e1 .or. energy.gt.e4) then
          tet(i)%p(uns(4))%c = 0     !p(uns(4)) is the point with the lowest energy
          tet(i)%p(uns(3))%c = 0     !p(uns(3)) is the point with the second lowest energy
          tet(i)%p(uns(2))%c = 0     !p(uns(2)) is the point with the second highest energy
          tet(i)%p(uns(1))%c = 0     !p(uns(1)) is the point with the highest energy
      elseif (e1.le.energy .and. energy.le.e2) then
          tet(i)%p(uns(4))%c = ((e2-energy)/e21+(e3-energy)/e31+(e4-energy)/e41)*(energy-e1)**2/(e41*e31*e21)
          tet(i)%p(uns(3))%c = (energy-e1)**3/(e21**2*e31*e41)
          tet(i)%p(uns(2))%c = (energy-e1)**3/(e21*e31**2*e41)
          tet(i)%p(uns(1))%c = (energy-e1)**3/(e21*e31*e41**2)
      elseif (e2.le.energy .and. energy.le.e3) then
          c11 = (e3-energy)/e31**2
          c12 = (e4-energy)/e41**2
          c21 = (e3-energy)/e32**2
          c22 = (e4-energy)/e42**2
          c31 = (energy-e2)/e32**2
          c32 = (energy-e1)/e31**2
          c41 = (energy-e2)/e42**2
          c42 = (energy-e1)/e41**2
          b11 = (e3-energy)*(energy-e2)/(e42*e32)+(e4-energy)*(energy-e1)/(e41*e42)+(e3-energy)*(energy-e1)/(e32*e41)
          b12 = (e4-energy)*(energy-e1)/(e42*e31)+(e4-energy)*(energy-e2)/(e42*e32)+(e3-energy)*(energy-e1)/(e31*e32)
          b21 = (e3-energy)*(energy-e2)/(e42*e31)+(e4-energy)*(energy-e2)/(e42*e41)+(e3-energy)*(energy-e1)/(e31*e41)
          b22 = (e3-energy)*(energy-e2)/(e32*e31)+(e4-energy)*(energy-e1)/(e41*e31)+(e4-energy)*(energy-e2)/(e32*e41)
          b31 = (e3-energy)*(energy-e2)/(e42*e31)+(e4-energy)*(energy-e2)/(e42*e41)+(e3-energy)*(energy-e1)/(e31*e41)
          b32 = (e3-energy)*(energy-e2)/(e42*e32)+(e4-energy)*(energy-e1)/(e41*e42)+(e3-energy)*(energy-e1)/(e32*e41)
          b41 = (e3-energy)*(energy-e2)/(e32*e31)+(e4-energy)*(energy-e1)/(e41*e31)+(e4-energy)*(energy-e2)/(e32*e41)
          b42 = (e4-energy)*(energy-e1)/(e42*e31)+(e4-energy)*(energy-e2)/(e42*e32)+(e3-energy)*(energy-e1)/(e31*e32)
          tet(i)%p(uns(4))%c = .5*(c11*b11+c12*b12)
          tet(i)%p(uns(3))%c = .5*(c21*b21+c22*b22)
          tet(i)%p(uns(2))%c = .5*(c31*b31+c32*b32)
          tet(i)%p(uns(1))%c = .5*(c41*b41+c42*b42)
      else
          tet(i)%p(uns(4))%c = (e4-energy)**3/(e41**2*e42*e43)
          tet(i)%p(uns(3))%c = (e4-energy)**3/(e41*e42**2*e43)
          tet(i)%p(uns(2))%c = (e4-energy)**3/(e41*e42*e43**2)
          tet(i)%p(uns(1))%c = ((energy-e3)/e43+(energy-e2)/e42+(energy-e1)/e41)*(e4-energy)**2/(e41*e42*e43)
      endif
!   enddo
 enddo

 end subroutine weight_tet0
!-------------------------------------
!!-------------------------------------
 subroutine tet_sum(om,nk,arg,func,res,array)
! for given om, it calculates res=sum_k delta(om-arg(k))*func(k)
! nk is the #of kpoints, 
! arg and func are the arrays of kpoints eigenvalues, arguments of the delta 
! function and the weighting function in front of delta, all of
! which are defined at the kpoints
use tetrahedron
 implicit none
 integer :: j,l,nk,k
 real(8) :: om, arg(nk), func(nk), res,array(nk),term ! res=sum_k array(k)

 
! assign the eigenvalues to each tetrahedron
 call eigen_tet0(nk,arg)    

! assign weights to corners of all tetrahedrons
 call weight_tet0(nk,om) 
!write(*,*)'inside-tet-summmmmmmmmmmmmmmmmm'
! do the sum over k using the tetrahedron method
 array=0
 do j=1,6*nk ! number of possible tetrahedra
    do l=1,4 ! number of corners for each tetrahedron
       k = tet(j)%p(l)%i
       term = tet(j)%p(l)%c/(nk*6)*func(k)
       array(k) = array(k) + term
!      write(33,3)j,l,tet(j)%p(l)%i,tet(j)%p(l)%c,tet(j)%p(l)%w
!     write(*,*)'inside-tet-sum',k,func(k),array(k),term,tet(j)%p(l)%c,nk 
   enddo
 enddo
 res=sum(array)

3 format(3(2x,i8),3x,5(1x,g10.4))
4 format(1(2x,i8),3x,55(1x,g10.4))

 end subroutine tet_sum
!-------------------------------------
!=======================================================================================
SUBROUTINE SSORT (X, IY, N)   !sorting algorithm, (insertion sort)
IMPLICIT NONE

INTEGER N
REAL(8) X(1:N)
INTEGER IY(N)
REAL(8) TEMP
INTEGER I, ISWAP(1), ITEMP, ISWAP1
INTRINSIC MAXLOC
DO 200 I=1,N-1
ISWAP=MAXLOC(X(I:N))
ISWAP1=ISWAP(1)+I-1
IF(ISWAP1.NE.I) THEN
TEMP=X(I)
X(I)=X(ISWAP1)
X(ISWAP1)=TEMP
ITEMP=IY(I)
IY(I)=IY(ISWAP1)
IY(ISWAP1)=ITEMP
ENDIF
200 CONTINUE
RETURN
END
!===============================================================

!=======================================================================================
subroutine tet_point_setup()
!! (2026-12-06) Tables of the tetrahedra around one mesh point, for the symmetric three-phonon rates of
!! calculate_FGR_mpi2: the corner weight of a point m summed over the tetrahedra that contain it is
!! sum_t c_{tp_ctr(t)}(t), with the corners of t at m + off(tp_cor(j,t)).
!! The pattern is read off the tetrahedra (tet, from make_kp_reg_tet) around Gamma, the middle of the
!! Gamma-centred mesh (its neighbours do not wrap), and checked against tet for EVERY mesh point: the
!! tetrahedra containing m must be exactly those of the pattern (else stop).
!! Side effects: sets ntp, noff, tp_cor, tp_ctr, tp_nb, tp_neg (module tetrahedron).
use tetrahedron
use kpoints, only : nc, nkc, kpc
use lattice, only : g1,g2,g3
use ios, only : ulog
implicit none
integer, parameter :: mx = 64
real(8) off(3,0:mx), dk(3)
integer m0, i1,i2,i3,ins, t, j, k, d, m, nt, cnt(nkc), nf, found, s1(4), s2(4)
integer, allocatable :: list(:,:), tcor(:,:), tctr(:)
nt=size(tet)
call get_k_info([0d0,0d0,0d0],nc,m0,i1,i2,i3,g1,g2,g3,ins)        ! Gamma
! the tetrahedra containing Gamma and the offsets of their corners
allocate(tcor(4,mx),tctr(mx))
off(:,0)=0 ; noff=0 ; ntp=0
do t=1,nt
   if (all(tet(t)%p(:)%i.ne.m0)) cycle
   ntp=ntp+1
   if (ntp.gt.mx) stop 'TET_POINT_SETUP: more than 64 tetrahedra around a point'
   do j=1,4
      if (tet(t)%p(j)%i.eq.m0) tctr(ntp)=j
      dk=kpc(:,tet(t)%p(j)%i)-kpc(:,m0)
      found=-1
      do d=0,noff
         if (sum(abs(off(:,d)-dk)).lt.1d-8*sum(abs(kpc(:,:)))/nkc+1d-12) found=d
      enddo
      if (found.lt.0) then
         noff=noff+1 ; if (noff.gt.mx) stop 'TET_POINT_SETUP: too many offsets'
         off(:,noff)=dk ; found=noff
      endif
      tcor(j,ntp)=found
   enddo
enddo
! negatives of the offsets (added if missing)
nf=noff
do d=1,nf
   found=-1
   do k=0,noff
      if (sum(abs(off(:,k)+off(:,d))).lt.1d-8*sum(abs(kpc(:,:)))/nkc+1d-12) found=k
   enddo
   if (found.lt.0) then ; noff=noff+1 ; off(:,noff)=-off(:,d) ; endif
enddo
if (allocated(tp_cor)) deallocate(tp_cor,tp_ctr,tp_nb,tp_neg)
allocate(tp_cor(4,ntp),tp_ctr(ntp),tp_nb(0:noff,nkc),tp_neg(0:noff))
tp_cor=tcor(:,1:ntp) ; tp_ctr=tctr(1:ntp)
do d=0,noff
   do k=0,noff
      if (sum(abs(off(:,k)+off(:,d))).lt.1d-8*sum(abs(kpc(:,:)))/nkc+1d-12) tp_neg(d)=k
   enddo
enddo
do m=1,nkc
   do d=0,noff
      call get_k_info(kpc(:,m)+off(:,d),nc,tp_nb(d,m),i1,i2,i3,g1,g2,g3,ins)
   enddo
enddo
! check: for every m, the tetrahedra of tet containing m = the pattern placed at m (as sets of corners)
cnt=0
do t=1,nt
   do j=1,4
      cnt(tet(t)%p(j)%i)=cnt(tet(t)%p(j)%i)+1
   enddo
enddo
if (any(cnt.ne.ntp)) then
   write(*,*)'TET_POINT_SETUP: points lie in different numbers of tetrahedra: ',minval(cnt),maxval(cnt),ntp
   stop
endif
allocate(list(4,ntp*nkc))
cnt=0
do t=1,nt
   do j=1,4
      m=tet(t)%p(j)%i ; cnt(m)=cnt(m)+1
      list(:,(m-1)*ntp+cnt(m))=tet(t)%p(:)%i
   enddo
enddo
do m=1,nkc
   do t=1,ntp
      s1=tp_nb(tp_cor(:,t),m) ; call isort4(s1)
      found=0
      do k=1,ntp
         s2=list(:,(m-1)*ntp+k) ; call isort4(s2)
         if (all(s1.eq.s2)) found=found+1
      enddo
      if (found.ne.1) then
         write(*,*)'TET_POINT_SETUP: the tetrahedra around point ',m,' differ from those around Gamma'
         stop
      endif
   enddo
enddo
write(ulog,*)'TET_POINT_SETUP: ',ntp,' tetrahedra around every point, ',noff,' neighbour offsets; checked on all ',nkc,' points'
deallocate(list,tcor,tctr)
contains
 subroutine isort4(a)
!! sorts four integers ascending (in place)
 integer, intent(inout) :: a(4)
 integer p,q,x
 do p=1,3
    do q=p+1,4
       if (a(q).lt.a(p)) then ; x=a(p) ; a(p)=a(q) ; a(q)=x ; endif
    enddo
 enddo
 end subroutine isort4
end subroutine tet_point_setup
