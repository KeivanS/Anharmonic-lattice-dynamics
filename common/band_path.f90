!============================================================================================
 module band_path
!! The band-structure path and its output files, one copy for FOCEX and THERMACOND (2026-12-10, user:
!! "both codes use exactly the same subroutines and produce the same output in the same units"; a
!! THERMACOND run in a FOCEX folder had overwritten bs_grun.dat (no frequency columns) and KTICS.BS
!! (path in 1/Ang instead of units of |g01|)). The routines are FOCEX's, moved here unchanged:
!! make_kp_bs_path (kpbs.params -> path, KPOINT.BS, KTICS.BS), band_sort_bs (band connection along
!! the path), write_all_eigenvalues (bs_freq.dat), write_bands_dat (bands.dat), write_bs_grun
!! (bs_grun.dat). Each code compiles its own module lattice (common/lattice.f90 in FOCEX, modules.f90
!! in THERMACOND) with the same names; the external diagonalize (zheev) of each code is the same.
 use constants, only : r15
 implicit none
 private
 public make_kp_bs_path, band_sort_bs, write_all_eigenvalues, write_bands_dat, write_bs_grun
 contains
!-------------------------------------------------------------------------------
 real(r15) function mysqrt(x)
!! sign(x) sqrt(|x|): frequency from omega^2, negative for an unstable mode (as FOCEX eigen mysqrt_1)
 real(r15), intent(in) :: x
 if (x.ge.0) then
    mysqrt=sqrt(x)
 else
    mysqrt=-sqrt(-x)
 endif
 end function mysqrt
!-------------------------------------------------------------------------------
 elemental real(r15) function z0(x)
!! x, with |x| < 1e-10 printed as 0 (KPOINT.BS: round-off of the lattice matrices otherwise gives -0.00000 in
!! one code and 0.00000 in the other)
 real(r15), intent(in) :: x
 z0=x
 if (abs(x).lt.1d-10) z0=0
 end function z0
!-------------------------------------------------------------------------------
  subroutine make_kp_bs_path(nkp_bs,kp_bs,dk_bs,kname_bs)
!! this subroutine sets up the kpoints for the band structure from the
!! list written in the file kpbs.params (given in direct coordinates of the CONVENTIONAL cell)
!! (FOCEX kpoints.f90 make_kp_bs until 2026-12-10, moved here unchanged so that FOCEX and THERMACOND
!! make the same path and write the same KPOINT.BS and KTICS.BS; the path length dk_bs is in units of |g01|.)
!! Arguments: nkp_bs (out) number of points; kp_bs(3,nkp_bs) (out, allocated here) Cartesian k (1/Ang, 2 pi
!! included); dk_bs(nkp_bs) (out, allocated here) path length; kname_bs(ndir+1) (out, allocated here) the
!! corner labels, quoted. Reads kpbs.params; writes KPOINT.BS, KTICS.BS and lines in the log (ulog).
  use ios, only : ulog
  use geometry
  use lattice, only : g01,g02,g03,g1conv,g2conv,g3conv,prim_to_conv,cart_to_prim,conv_to_cart
  use constants, only : pi
    implicit none
    integer, intent(out) :: nkp_bs
    real(r15), allocatable, intent(out) :: kp_bs(:,:),dk_bs(:)
    character(LEN=5), allocatable, intent(out) :: kname_bs(:)
    integer :: i,j,nk,uio,nkdir,ubs,units ,ndir
    real(r15) lk,q(3),k_conv(3),k_prim(3),k_cart(3),rand(3)
    real(r15), allocatable :: ki(:,:),kf(:,:) ,kext_bs(:,:)
    character(LEN=6), allocatable :: dk(:)

! we use this small random shift to move away from high symmetry points and remove degeneracies
! but need to worry about band connections -> band_sort (in case finite_diff is used)
! if dk is small enough, but larger than dq=1d-4 below, then this should not affect bandsorting.
! call random_number(rand)
  rand=0 !(2*rand-1)*1d-4 *volume_g0**0.33333333 

    write(*,*)'entering MAKE_KP_BS'
    uio = 67
    ubs = 68
    open(uio,file='kpbs.params',status='old')
    open(ubs,file='KPOINT.BS')

    read(uio,*) units  ! if 0 conventional, else primitive
    write(*,*)'reading ',units
    read(uio,*) nkdir  ! number of kpoints along each direction
    write(*,*)'reading ',nkdir
    read(uio,*) ndir  ! number of directions for the band structure
    write(ubs,*)'# reading units,nkdir,ndir=',units,nkdir,ndir
    write(ubs,*)'# k_name , k in primitive, k in gconv units, k in cartesian '
    nkp_bs = ndir*nkdir    ! +1 is for including the last point
    write(*,*)'reading nkp_bs= ',nkp_bs
    allocate(kp_bs(3,nkp_bs),ki(3,ndir),kf(3,ndir),dk_bs(nkp_bs),kname_bs(ndir+1),kext_bs(3,ndir+1),dk(ndir+1))

    do i=1,ndir+1
       read(uio,*) kname_bs(i)(2:4),kext_bs(:,i)   ! in direct coordinates of conventional
       kname_bs(i)(1:1)='"'
       kname_bs(i)(5:5)='"'
       write(*,'(i5,1x,a5,9(1x,f9.4))')i,kname_bs(i),kext_bs(:,i)
    enddo

    do i=1,ndir
       if(units.eq.0) then ! reading in units of conventional
          k_conv=kext_bs(:,i)
! convert to units of primitive (k_prim) and cartesian (k_cart)
          k_prim=matmul(transpose(prim_to_conv),kext_bs(:,i))
          k_cart=2*pi*(matmul(cart_to_prim,k_prim))
! this q is cartesian units
          q=kext_bs(1,i  )*g1conv+kext_bs(2,i  )*g2conv+kext_bs(3,i  )*g3conv
          if(length(q-k_cart).gt.1d-5) write(*,9)'MAKE_KP_BS: Error,units,q,k_cart',units,q,k_cart
          ki(:,i)=q       ! ki should also be in cartesian
          q=kext_bs(1,i+1)*g1conv+kext_bs(2,i+1)*g2conv+kext_bs(3,i+1)*g3conv
          kf(:,i)=q

! conventional reduced and primitive
          write(ubs,9)'# '//kname_bs(i),i, z0(k_prim),z0(k_conv),z0(k_cart)

       else  ! reading in units of primitive
          q=kext_bs(:,i)
          ki(:,i) = q(1)*g01+q(2)*g02+q(3)*g03
          q=kext_bs(:,i+1)
          kf(:,i) = q(1)*g01+q(2)*g02+q(3)*g03
! convert to units of conventional
          k_prim=kext_bs(:,i)
          k_cart=2*pi*matmul(cart_to_prim,k_prim)
          k_conv=matmul(transpose(conv_to_cart),k_cart)/2/pi

! conventional reduced and primitive
          write(ubs,9)'# '//kname_bs(i),i, z0(kext_bs(:,i)),z0(k_conv),z0(k_cart)

       endif
    enddo

    i=ndir+1
    if(units.eq.0) then ! reading in units of conventional
          k_cart=kext_bs(1,i)*g1conv+kext_bs(2,i)*g2conv+kext_bs(3,i)*g3conv
          k_prim=matmul(transpose(prim_to_conv),kext_bs(:,i))
          write(ubs,9)'# '//kname_bs(i),i, z0(k_prim),z0(kext_bs(:,i)),z0(k_cart)
    else
          k_cart=kext_bs(1,i)*g01+kext_bs(2,i)*g02+kext_bs(3,i)*g03
          k_conv=matmul(transpose(conv_to_cart),k_cart)/2/pi
          write(ubs,9)'# '//kname_bs(i),i, z0(kext_bs(:,i)),z0(k_conv),z0(k_cart)
    endif

    close(uio)
!   close(ubs)

  9 format(a,i4,9(1x,f9.5))

  write(ulog,*)' Kpoints for band structure generated from kpbs.params'
  write(*,*)' Kpoints for band structure generated from kpbs.params'


 open(88,file='KTICS.BS',status='unknown')
    nk = 0
!    dk_bs(1) = 0
! now for each direction set up the coordinates of the kpoints
    kext_bs(1,1)=0    ! here using kext_bs(1,:) as a dummy variable
    do i = 1,ndir !-1
       q(:) = kf(:,i)-ki(:,i)  ! length of each section
       lk = length(q)/length(g01)  ! length of each section
       do j = 1,nkdir
          nk = nk+1
         if ( nk.ge.2) then
            if (j.ge.2) then
              dk_bs(nk) = dk_bs(nk-1) + lk/(nkdir-1+1d-8)
            else
              dk_bs(nk) = dk_bs(nk-1)
            endif
          else  ! nk = 1
            dk_bs(nk) = 0 !dk_bs(nk-1)
          endif
          kp_bs(:,nk) = ki(:,i) + (j-1)*q(:)/(nkdir-1+1d-8) + rand
          write(ubs,7)nk, z0(kp_bs(:,nk))
       enddo
       kext_bs(1,i+1)=real(dk_bs(nk))   ! here using kext_bs(1,:) as a dummy variable
    enddo
!   kext_bs(1,ndir+1)=dk_bs(nk)

    do i=1,ndir
       write(dk(i),'(f6.3)') kext_bs(1,i)
    enddo
    write(dk(i),'(f6.3)') kext_bs(1,ndir+1)-0.002

!   write(88,*)'set xtics ( ',(kname_bs(i),dk(i),",",i=1,ndir+1),' )'
    write(88,*)'set xtics ( ',(kname_bs(i),dk(i),",",i=1,ndir),kname_bs(ndir+1),dk(ndir+1),' )'
    close(88)
    close(ubs)

    deallocate(ki,kf,kname_bs)
3   format(9(2x,f10.4))
7   format(i4,99(2x,f10.4))
5   format(a,i4,9(2x,f10.4))
!4   format(a,(ndir+1)(a,1x,f6.4,a))

    write(ulog,*)' MAKE_KP_BS: Done! with ',nkp_bs,' points'
    write(*,*)' MAKE_KP_BS: Done! with ',nkp_bs,' points'

  end subroutine make_kp_bs_path
!-------------------------------------------------------------------------------
subroutine band_sort_bs(nkp,ndyn,kp,eival,eivec,vel)
!! orders the bands along the path by eigenvector continuity (2026-10-22; replaces the greedy
!! three-step version, which could give one eigenvalue to two bands and drop another):
!! - inside each degenerate set at k (|w_i-w_j| < degtol) the eigenvectors are first rotated to
!!   match the previous point's vectors best (polar decomposition of the overlap block), so the
!!   arbitrary basis of a degenerate subspace does not decide the connection;
!! - bands at k-1 and k are then matched by the assignment with the largest total overlap
!!   |<e_b(k-1)|e_m(k)>|^2 (Hungarian algorithm): always a permutation;
!! - a connection across more than 5 x the average level spacing (bandwidth/ndyn, as in the old
!!   version) is penalized; a small energy term breaks ties between equal overlaps. Without the
!!   window, BZO connected 295 to 607 1/cm on the first step away from Gamma (LO-TO);
!! - at a jump in the path (|dk| > 4 x the median step) the order restarts from the energies.
!! Only the order changes: the eigenvalues, eigenvectors and velocities written are the ones of
!! get_frequencies; the rotated vectors are used only as the reference for the next point.
 use constants, only : r15,cnst
 use ios, only : ulog
implicit none
integer, intent(in) :: nkp,ndyn
real(r15), intent(in) :: kp(3,nkp)
real(r15), intent(inout) :: eival(ndyn,nkp) ,vel(3,ndyn,nkp)
complex(r15), intent(inout) :: eivec(ndyn,ndyn,nkp)
real(r15), parameter :: degtol=1d-3   ! 1/cm, same as THERMACOND
integer b,k,m,g,i0,i1,ier,ng,nweak
integer, allocatable :: emap(:,:),srt(:),top(:),perm(:)
real(r15), allocatable :: w(:),cost(:,:),dk(:),wt(:),lam(:),dks(:),wref(:)
complex(r15), allocatable :: ref(:,:),e(:,:),a(:,:),mm(:,:),h(:,:),q(:,:),u(:,:)
real(r15) dkmed,c,window

 allocate(emap(ndyn,nkp),srt(ndyn),perm(ndyn),w(ndyn),cost(ndyn,ndyn),dk(nkp),dks(nkp),wref(ndyn))
 allocate(ref(ndyn,ndyn),e(ndyn,ndyn))
 dk=0
 do k=2,nkp
    dk(k)=sqrt(sum((kp(:,k)-kp(:,k-1))**2))
 enddo
 dks=dk; call sort_real(nkp-1,dks(2:nkp))
 dkmed=dks(1+nkp/2)

 do b=1,ndyn
    emap(b,1)=b
 enddo
 ref=eivec(:,:,1)
 wref=sign(sqrt(abs(eival(:,1))),eival(:,1))*cnst
 window=5*(maxval(sign(sqrt(abs(eival)),eival))-minval(sign(sqrt(abs(eival)),eival)))*cnst/ndyn
 write(ulog,*)'BAND_SORT_BS: connections across more than ',window,' 1/cm are penalized'
 nweak=0

 kloop: do k=2,nkp
    if (dk(k).gt.4*dkmed) then   ! a jump in the path: start again from the energy order
       do b=1,ndyn
          emap(b,k)=b
       enddo
       ref=eivec(:,:,k)
       wref=sign(sqrt(abs(eival(:,k))),eival(:,k))*cnst
       cycle kloop
    endif
    e=eivec(:,:,k)
    w=sign(sqrt(abs(eival(:,k))),eival(:,k))*cnst
    call sort_index(ndyn,w,srt)
! rotate inside each degenerate set
    i0=1
    do while (i0.le.ndyn)
       i1=i0
       do while (i1.lt.ndyn)
          if (abs(w(srt(i1+1))-w(srt(i0))).ge.degtol) exit
          i1=i1+1
       enddo
       ng=i1-i0+1
       if (ng.gt.1) call align_block(srt(i0:i1),ng)
       i0=i1+1
    enddo
! optimal assignment of the reference bands b to the bands m at k
    do b=1,ndyn
    do m=1,ndyn
       cost(b,m)=1-abs(dot_product(ref(:,b),e(:,m)))**2 + 1d-3*abs(wref(b)-w(m))/window
       if (abs(wref(b)-w(m)).gt.window) cost(b,m)=cost(b,m)+10
    enddo
    enddo
    call hungarian_min(ndyn,cost,perm)
    do b=1,ndyn
       c=abs(dot_product(ref(:,b),e(:,perm(b))))**2        ! overlap of the chosen connection
       emap(b,k)=perm(b)
       ref(:,b)=e(:,perm(b))
       wref(b)=w(perm(b))
       if (c.lt.0.3) then
          nweak=nweak+1
          write(ulog,'(a,i6,3(1x,f9.4),a,i4,a,f6.3)')' BAND_SORT_BS: weak connection at k',k,kp(:,k), &
 &              ' band',b,' overlap',c
       endif
    enddo
 enddo kloop
 if (nweak.gt.0) write(*,*)'BAND_SORT_BS: ',nweak,' connections with overlap < 0.3; see log'

 do k=1,nkp
    eival(:,k)=eival(emap(:,k),k)
    eivec(:,:,k)=eivec(:,emap(:,k),k)
    vel(:,:,k)=vel(:,emap(:,k),k)
 enddo
 deallocate(emap,srt,perm,w,cost,dk,dks,ref,e,wref)

 contains

 subroutine align_block(idx,n)
!! rotates the degenerate eigenvectors e(:,idx) by U (unitary) to maximize Re Tr(M U), M = the
!! overlap of the n reference vectors closest to the subspace with it: U = M^+ (M M^+)^(-1/2)
 integer, intent(in) :: n,idx(n)
 integer j,l,mx(1)
 allocate(a(ndyn,n),wt(ndyn),top(n),mm(n,n),h(n,n),q(n,n),u(n,n),lam(n))
 a=matmul(conjg(transpose(ref)),e(:,idx))       ! a(b,j) = <ref_b|e_j>
 do j=1,ndyn
    wt(j)=sum(abs(a(j,:))**2)
 enddo
 do j=1,n
    mx=maxloc(wt); top(j)=mx(1); wt(mx(1))=-1
 enddo
 mm=a(top,:)
 h=matmul(mm,conjg(transpose(mm)))
 call diagonalize(n,h,lam,n,q,ier)
 if (ier.eq.0 .and. minval(lam).gt.1d-8) then
    do l=1,n
       q(:,l)=q(:,l)/sqrt(sqrt(lam(l)))
    enddo
    u=matmul(conjg(transpose(mm)),matmul(q,conjg(transpose(q))))
    e(:,idx)=matmul(e(:,idx),u)
 endif                                           ! else (subspace nearly orthogonal): keep the basis
 deallocate(a,wt,top,mm,h,q,u,lam)
 end subroutine align_block

end subroutine band_sort_bs
 subroutine hungarian_min(n,a,assign)
!! assignment minimizing sum_i a(i,assign(i)) (Kuhn-Munkres with potentials, O(n^3))
 use constants, only : r15
 implicit none
 integer, intent(in) :: n
 real(r15), intent(in) :: a(n,n)
 integer, intent(out) :: assign(n)
 real(r15) u(0:n),v(0:n),minv(0:n),cur,delta
 integer p(0:n),way(0:n),i,j,i0,j0,j1
 logical used(0:n)
 u=0; v=0; p=0; way=0
 do i=1,n
    p(0)=i; j0=0; minv=huge(1d0); used=.false.
    do
       used(j0)=.true.; i0=p(j0); delta=huge(1d0); j1=0
       do j=1,n
          if (.not.used(j)) then
             cur=a(i0,j)-u(i0)-v(j)
             if (cur.lt.minv(j)) then
                minv(j)=cur; way(j)=j0
             endif
             if (minv(j).lt.delta) then
                delta=minv(j); j1=j
             endif
          endif
       enddo
       do j=0,n
          if (used(j)) then
             u(p(j))=u(p(j))+delta; v(j)=v(j)-delta
          else
             minv(j)=minv(j)-delta
          endif
       enddo
       j0=j1
       if (p(j0).eq.0) exit
    enddo
    do
       j1=way(j0); p(j0)=p(j1); j0=j1
       if (j0.eq.0) exit
    enddo
 enddo
 do j=1,n
    assign(p(j))=j
 enddo
 end subroutine hungarian_min
 subroutine sort_index(n,x,idx)
!! idx = permutation that sorts x in ascending order (insertion sort; n is small)
 use constants, only : r15
 implicit none
 integer, intent(in) :: n
 real(r15), intent(in) :: x(n)
 integer, intent(out) :: idx(n)
 integer i,j,t
 do i=1,n
    idx(i)=i
 enddo
 do i=2,n
    t=idx(i); j=i-1
    do while (j.ge.1)
       if (x(idx(j)).le.x(t)) exit
       idx(j+1)=idx(j); j=j-1
    enddo
    idx(j+1)=t
 enddo
 end subroutine sort_index
 subroutine sort_real(n,x)
!! sorts x in ascending order in place (insertion sort)
 use constants, only : r15
 implicit none
 integer, intent(in) :: n
 real(r15), intent(inout) :: x(n)
 integer i,j
 real(r15) t
 do i=2,n
    t=x(i); j=i-1
    do while (j.ge.1)
       if (x(j).le.t) exit
       x(j+1)=x(j); j=j-1
    enddo
    x(j+1)=t
 enddo
 end subroutine sort_real
!-------------------------------------------------------------------------------
 subroutine write_all_eigenvalues(nk,kp,dk,n,eival,vg,uio)
!! bs_freq.dat / ibz_bands.dat: per k and band, dk, k, frequency (1/cm, negative for omega^2 < 0),
!! group velocity (km/s; vg in m/s) and its length. (FOCEX ios.f90 until 2026-12-10, unchanged.)
 use constants
 use geometry
 implicit none
 integer, intent(in) :: n,uio,nk
 real(r15), intent(in) :: dk(nk),kp(3,nk),eival(n,nk),vg(3,n,nk)
 integer j,k

 write(uio,*)'# nk,nb,dk(i),kp(:,i), freq(nb,nk) ; velocity(nb,nk,:) ; |velocity| '
 do k=1,nk
 do j=1,n
    write(uio,3)k,j,dk(k),kp(:,k),cnst*mysqrt(eival(j,k)),vg(:,j,k)/1000,length(vg(:,j,k))/1000
 enddo
 enddo

2 format(i5,1x,4(1x,f8.3),999(1x,g11.4))
3 format(2i5,1x,4(1x,f8.3),999(1x,g11.4))

 end subroutine write_all_eigenvalues
!-------------------------------------------------------------------------------
 subroutine write_bands_dat(nkp,kp,dk,ndn,eival,vg,uio)
!! bands.dat (FOCEX set_band_structure until 2026-12-10, unchanged): per k, dk, k, omega^2 of each band
!! (eV/Ang^2/amu: omega(1/cm) = cnst sqrt), then |v| (km/s; vg in m/s). Opens and closes bands.dat on unit uio.
 use geometry, only : length
 integer, intent(in) :: nkp,ndn,uio
 real(r15), intent(in) :: kp(3,nkp),dk(nkp),eival(ndn,nkp),vg(3,ndn,nkp)
 integer i,l
 open(uio,file='bands.dat')
 write(uio,*)'# i,dk_bs(i),kp_bs(:,i),eival_bs(:,i)),length(veloc_bs(:,l,i))/1000'
 do i=1,nkp
    write(uio,6)i,dk(i),kp(:,i),eival(:,i),(length(vg(:,l,i))/1000,l=1,ndn)
 enddo
 close(uio)
6 format(i5,9999(1x,g11.4))   ! bands.dat: one line per k-point (99 wrapped beyond 47 bands)
 end subroutine write_bands_dat
!-------------------------------------------------------------------------------
 subroutine write_bs_grun(ugr2,nkp,kp,dk,ndn,eivl,grn)
!! bs_grun.dat (FOCEX gruneisen until 2026-12-10, unchanged): per k, dk, k, frequencies (1/cm, negative for
!! omega^2 < 0), Re gamma of each band; a warning in the log where |Im gamma| > 5e-4. ugr2: open unit.
 use constants, only : cnst
 use ios, only : ulog
 integer, intent(in) :: ugr2,nkp,ndn
 real(r15), intent(in) :: kp(3,nkp),dk(nkp),eivl(ndn,nkp)
 complex(r15), intent(in) :: grn(ndn,nkp)
 integer ik,la
 write(ugr2,*)'# nk , dk(nk) ,     kp(1:3,nk)     , om(la,nk),Re(gruneisen(la,nk)) '
 do ik=1,nkp
    do la=1,ndn
       if (abs(aimag(grn(la,ik))) .gt. 5d-4) &
 &        write(ulog,6)' GRUNEISEN: ... has large imaginary part!! for nk,la=',ik,la,grn(la,ik)
    enddo
    write(ugr2,8)ik,dk(ik),kp(:,ik),( mysqrt(eivl(la,ik))*cnst , la=1,ndn), &
 &              (real(grn(la,ik)),la=1,ndn)
 enddo
6 format(a,2i5,99(1x,g11.4))
8 format(i8,9999(1x,f9.4))   ! one line per k-point (66+6 wrapped beyond 33 bands)
 end subroutine write_bs_grun
!-------------------------------------------------------------------------------
 end module band_path
