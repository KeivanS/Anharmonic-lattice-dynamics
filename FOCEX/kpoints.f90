!===========================================================

 module kpoints
!! this includes 4 kpoint meshes: one for the band structure: kp_bs(3,nkp_bs)
! one Monkhorst-Pack mesh around gamma for interpolation : kpc(3,nkc)
! a mapping of this mesh into the FBZ: kpc(3,mapbz(1:nbz))
! one grid in the irreducible FBZ for kappa/dos sums: kibz(3,nibz)
 use lattice   ! it is also used for all included subroutines
 use ios
 use constants
 implicit none
 integer nbs1,nbs2,nbs3,nkp_bs   ! for the band structure
 integer nc(3),nkc,nbz,nkcc  ! coarse mesh,its FBZ folded mesh,IBZ_coarse mesh
 integer nib1,nib2,nib3,nbz_fine  ! for the fine mesh in the Irreducible BZ
 integer nshl,nbkmax,npos,nkmesh,nrmesh,ngibz         ! max no of neighbors=20
 integer, allocatable :: nb(:,:),nbk(:),mapbz(:) ,mapibz(:),mappos(:),mapinv(:)  ! nb_list of k
 real(r15) shift(3),normal(3),deltak,kcutnbf,kcutnbc,k_cart(3),k_conv(3),k_prim(3)  ! kcutnb for nbrlst and interpolation
 real(r15), allocatable :: kpc(:,:),wk(:),kp_bs(:,:),dk_bs(:),dkc(:),gibz(:,:),wgibz(:)
 real(r15), allocatable :: kbzf(:,:) ,kibz(:,:),wibz(:),kbz(:,:),kpfbz(:,:),kmesh(:,:),rmesh(:,:)
 integer, allocatable :: fbz2ibz(:),kop_ibz2fbz(:),fbzKstar(:)
 integer nlaue                 ! Laue operations of the crystal (get_weights): rlaue(:,:,1:nlaue), Cartesian
 real(r15) rlaue(3,3,48)       ! kop_ibz2fbz(j): the one taking kibz(:,mapibz(j)) to kpc(:,j) modulo G
 integer, allocatable :: ibzarms(:),ibz2fbz(:)
 character(LEN=5), allocatable :: kname_bs(:)
 integer nibz
 logical dos_bs_only,debug_kpoints

 contains

!-------------------------------------------
  subroutine allocate_kp_bs(n)
  integer n
    allocate (kp_bs(3,n),dk_bs(n))
  end subroutine allocate_kp_bs
!-------------------------------------------
  subroutine deallocate_kp_bs
    deallocate (kp_bs,dk_bs)
  end subroutine deallocate_kp_bs
!-------------------------------------------
  subroutine make_kp_bs
!! the band-structure path from kpbs.params: kp_bs, dk_bs, kname_bs, nkp_bs of this module; writes KPOINT.BS
!! and KTICS.BS. The code is common/band_path.f90 make_kp_bs_path (shared with THERMACOND since 2026-12-10).
  use band_path, only : make_kp_bs_path
    call make_kp_bs_path(nkp_bs,kp_bs,dk_bs,kname_bs)
  end subroutine make_kp_bs
!-------------------------------------------
  subroutine make_grid_mp(ncs,gg1,gg2,gg3,shft,kpt,wkt)
!! generate a regular mesh integer multiples of g_i, with eventual shift
    use geometry
    use params
    use lattice, only : cart2red_g
    implicit none
    integer, intent(in) :: ncs(3)
    real(r15), intent(in) :: shft(3) 
    real(r15), intent(out):: kpt(3,ncs(1)*ncs(2)*ncs(3)),wkt(ncs(1)*ncs(2)*ncs(3))
    type(vector), intent(in) :: gg1,gg2,gg3
    integer :: i,j,k,nk
    open(126,file='grid.MP',status='unknown')
    write(126,*)'# i ,kp(:,i), wk(i), kp_red'

    nkc=ncs(1)*ncs(2)*ncs(3)

    nk = 0
    do i = 1,ncs(1)
    do j = 1,ncs(2)
    do k = 1,ncs(3)
       nk = nk+1
       kpt(:,nk) = (i-1+shft(1))*gg1 + (j-1+shft(2))*gg2 + (k-1+shft(3))*gg3 
       wkt(nk)=1d0/nkc
       write(126,2)nk,kpt(:,nk), wkt(nk), cart2red_g(kpt(:,nk))
    enddo
    enddo
    enddo

    write(ulog,*)'MAKE_GRID: Number of regular kpoints generated is=',nkc

 2  format(i7,2x,3(1x,f12.5),5x,f9.5,2x,3(1x,f10.5))
    close(126)

  end subroutine make_grid_MP
!-------------------------------------------
  subroutine make_kp_reg(ncs,gg1,gg2,gg3,shft,kpt,wkt)
!! generate a regular mesh from 0 to g_i, with eventual shift
    use geometry
    use params
    implicit none
    integer, intent(in) :: ncs(3)
    real(r15), intent(in) :: shft(3) !,g1(3),g2(3),g3(3)
    real(r15), intent(out):: kpt(3,ncs(1)*ncs(2)*ncs(3)),wkt(ncs(1)*ncs(2)*ncs(3))
    type(vector), intent(in) :: gg1,gg2,gg3
    type(vector) rr1,rr2,rr3
    real(r15) a1,a2,a3

    integer :: i,j,k,nk
    real(r15) q(3),ep(3)
    open(126,file='KPOINT.MP',status='unknown')
    write(126,*)'# i ,kp(:,i), wk(i), kp_red'
    ep = 0d0  ! shift by a small amount so that only one boundary K remains in the FBZ after folding
!   shft = (-0.5d0)*(g1+g2+g3)

    nkc=ncs(1)*ncs(2)*ncs(3)
    allocate(dkc(nkc))

    nk = 0
    do i = 1,ncs(1)
    do j = 1,ncs(2)
    do k = 1,ncs(3)
       nk = nk+1
       q = ((i-1+shft(1))/ncs(1))*gg1 + ((j-1+shft(2))/ncs(2))*gg2 + ((k-1+shft(3))/ncs(3))*gg3 + ep
       kpt(:,nk) = q(:)
       wkt(nk)=1d0/nkc
       if (nk.eq.1) then
          dkc(nk)=length(q)
       else
          dkc(nk)=length(q-kpt(:,nk-1))
       endif

    enddo
    enddo
    enddo

    write(ulog,*)'KP_REG: Number of regular kpoints generated is=',nk

    call make_reciprocal_lattice_v(gg1,gg2,gg3,rr1,rr2,rr3)

    do i=1,nkc
       q=kpt(:,i)
       a1=rr1.dot.q
       a2=rr2.dot.q
       a3=rr3.dot.q
       write(126,2)i,q,wkt(i),a1,a2,a3
    enddo

 2  format(i7,2x,3(1x,f12.5),5x,f9.5,2x,3(1x,f10.5))
 3  format(3(i3),2x,i6,2x,3(1x,f12.5),5x,f9.5)
    close(126)

  end subroutine make_kp_reg
!-------------------------------------------
 subroutine get_k_info(q,N,nk,i,j,k,inside)
! for a vector q(3) in the primitive cell of the reciprocal space, defined on
! a mesh N(1),N(2),N(3), this subroutine finds the three indices of q
! and its number nk based on the triple loop
! nk=0 do i=0,N(1)-1 ; do j=0,N(2)-1; do k=0,N(3)-1; nk=nk+1 ;q=i*G1/N1+j*G2/N2+k*G3/N3
! it works even if q is outside because get_components finds i,j,k in the FBZ
 use geometry
 implicit none
 integer, intent(in):: N(3)
 real(r15), intent(in):: q(3)
 integer, intent (out) :: nk,i,j,k,inside
 integer indexg

! this was for when the kpoints were between 0 and N-1
    call get_components_g(q,N,i,j,k,inside)
    nk= indexg(i,j,k,1,N(1),1,N(2),1,N(3))
 !  nk= indexg(i,j,k,-N(1)/2,N(1)/2-1,-N(2)/2,N(2)/2-1,-N(3)/2,N(3)/2-1)
    return

! this is for when the k vectors are between -N/2 and N/2-1
  if (mod(N(1),2).eq.0 .and. mod(N(2),2).eq.0 .and. mod(N(3),2).eq.0 ) then
! use this if shifted by -0.5(g1+g2+g3)
    call get_components_g_centered (q,N,i,j,k,inside)
!   write(*,*)'for even ni, ijk=',i,j,k
  else   ! do the regulat thing
    call get_components_g(q,N,i,j,k,inside)
  endif
  nk= indexg(i,j,k,1,N(1),1,N(2),1,N(3))
! write(*,*)'the corresponding nk=',nk

 end subroutine get_k_info
!----------------------------------------------
 subroutine get_k_info_cent(q,N,nk,i,j,k,inside)
! for a vector q(3) in the primitive cell of the CENTERED-reciprocal space, defined on
! a mesh N(1),N(2),N(3), this subroutine finds the three indices of q
! and its number nk based on the triple loop
! nk=0 do i=0,N(1)-1 ; do j=0,N(2)-1; do k=0,N(3)-1; nk=nk+1 ;q=i*G1/N1+j*G2/N2+k*G3/N3

 use geometry
 implicit none
 integer, intent(in):: N(3)
 real(r15), intent(in):: q(3)
 integer, intent (out) :: nk,i,j,k
 integer, intent (inout) :: inside
 integer indexg

! this was for when the kpoints were between 0 and N-1
    call get_components_g_centered (q,N,i,j,k,inside)
    nk= indexg(i,j,k,1,N(1),1,N(2),1,N(3))
 !  nk= indexg(i,j,k,-N(1)/2,N(1)/2-1,-N(2)/2,N(2)/2-1,-N(3)/2,N(3)/2-1)
    return

! this is for when the k vectors are between -N/2 and N/2-1
  if (mod(N(1),2).eq.0 .and. mod(N(2),2).eq.0 .and. mod(N(3),2).eq.0 ) then
! use this if shifted by -0.5(g1+g2+g3)
    call get_components_g_centered (q,N,i,j,k,inside)
!   write(*,*)'for even ni, ijk=',i,j,k
  else   ! do the regulat thing
    call get_components_g(q,N,i,j,k,inside)
  endif
  nk= indexg(i,j,k,1,N(1),1,N(2),1,N(3))
! write(*,*)'the corresponding nk=',nk

 end subroutine get_k_info_cent
!----------------------------------------------
 subroutine get_k_info2(q,N,nk,i,j,k,inside)
! scans the kpoints to identify the index of the input q
! also works is outside of the FBZ cell
 use geometry
 use params, only : tolerance
 use constants, only : pi
 use ios
 use lattice, only : prim_to_cart,cart_to_prim
 implicit none
 integer, intent(in):: N(3)
 real(r15), intent(in):: q(3)
 integer, intent (out) :: nk,i,j,k,inside
 integer l,nq
 real(r15) q2(3),bring_to_prim_cell_caa

! first bring q in between 0 and g0i 
 call unitcell(transpose(prim_to_cart)/(2*pi),transpose(cart_to_prim)*2*pi,q,q2)
 write(*,4)'q =',q ,cart2red_g(q)
 write(*,4)'q2=',q2,cart2red_g(q2)
 inside=0
 nk=0; 
 loop: do l=1,nkc
    if( length(q2-kpc(:,l)) .lt. tolerance ) then
       nk=l
       inside=1
       exit loop
    endif
 enddo loop
! write(*,*)'nkt=',nkt
 if (inside.eq.1) then
 ! assumed i=1,n1; j=1,n2; k=1,n3 so that nk = k + (j-1)*n3 + (i-1)*n2*n3
    k=1+mod(nk-1,N(3))
    j=1+mod((nk-k)/N(3),N(2))
    i=1+(nk-k-(j-1)*N(3))/(N(2)*N(3))
    nq = k + (j-1)*N(3) + (i-1)*N(2)*N(3)
 !  if (nk.eq.0 .or. nq.ne.nk) then
       write(ulog,3)'GET_K_INFO2: qpoint not found! nk,nq,i,j,k,q ',nk,nq,i,j,k,cart2red_g(q),q
 !     stop
 !  endif
 else
   i=0;j=0;k=0;nk=0
 endif

3 format(a,5i4,9(1x,f10.4))
4 format(a,9(1x,f10.4))

 end subroutine get_k_info2
!----------------------------------------------
 subroutine get_k_info3(q,nkt,exists) 
! scans the kpoints to identify the index of the input q
 use geometry
 use params, only : tolerance
 use ios
 implicit none
 real(r15), intent(in):: q(3)
 integer, intent(out):: nkt
 logical, intent(out):: exists
 integer i

3 format(a,i6,2x,3(1x,g10.3),2x,f10.4,L3)

 nkt=0; exists=.false.
 loop: do i=1,nkc
    if( length(q-kpc(:,i)) .lt. tolerance ) then
       nkt=i
       exists=.true.
       exit loop
    endif
 enddo loop
! write(*,*)'nkt=',nkt
 if (nkt.eq.0) then
   write(ulog,3)'GET_K_INFO3: qpoint not found! nq,q,l,exist?',nkt,q,length(q),exists
!  stop
 endif
 end subroutine get_k_info3
!----------------------------------------------

 subroutine get_k_info_general(q,kp,nk,nq,exists) 
! scans the kpoints to identify the index of the input q
 use geometry
 use params, only : tolerance
 use ios
 implicit none
 integer, intent(in):: nk
 real(r15), intent(in):: q(3),kp(3,nk)
 integer, intent(out):: nq
 logical, intent(out):: exists
 integer i

3 format(a,i6,2x,3(1x,g10.3),2x,f10.4,L3)

 nq=0; exists=.false.
 loop: do i=1,nk
    if( length(q-kp(:,i)) .lt. tolerance ) then
       nq=i
       exists=.true.
       exit loop
    endif
 enddo loop
 if (nq.eq.0) then
   write(ulog,3)'GET_K_INFO3: qpoint not found! nq,q,l,exist?',nq,q,length(q),exists
!  stop
 endif
 end subroutine get_k_info_general
!----------------------------------------------

end module kpoints

