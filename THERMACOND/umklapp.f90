!===========================================================
 module umklapp_rules
!! Normal / umklapp classification of three-phonon processes on the regular k-mesh (Peierls' definition):
!! with q1, q2, q3 taken in the first Brillouin zone (the Wigner-Seitz cell of the reciprocal lattice),
!! a process q1 + q2 -> q3 (or q1 - q2 -> q3) is normal if q1 +- q2 = q3 and umklapp if q1 +- q2 = q3 + G,
!! G /= 0. A mesh point on the zone surface has several equally short images (X: 2, L: 2, W: 4, ...); the
!! process is called normal if the equation holds for SOME choice of the shortest images of q1, q2 and q3,
!! i.e. on the closed zone. That rule is invariant under the point group of the lattice.
!! Used only to split the scattering rate into 1/tau_N and 1/tau_U (tau_RTA.dat); their sum, the collision
!! matrix and the conductivity do not depend on it.
 implicit none
 private
 public :: ws_images_setup, ws_setup_mesh, ws_normal

 integer, save :: nkws = 0                    !! number of mesh points the tables were built for (0 = none)
 integer, save :: mximg = 0                   !! largest number of shortest images of one mesh point
 integer, allocatable, save :: nimg(:)        !! nimg(nk): number of shortest images of mesh point nk
 real(8), allocatable, save :: img(:,:,:)     !! img(3,m,nk): m-th shortest image of mesh point nk (Cartesian)
 real(8), allocatable, save :: lmin(:)        !! lmin(nk): length of the shortest image of mesh point nk
 real(8), save :: tolws = 0d0                 !! tolerance on lengths (1d-6 of the longest reciprocal vector)
 real(8), save :: gsav(3,3) = 0d0, ksav(3,2) = 0d0   !! reciprocal vectors and first/last k of the tables

 contains
!-----------------------------------------------------------
 subroutine ws_setup_mesh
!! Builds the tables for THERMACOND's regular mesh: kpc(3,nkc) of module kpoints, reciprocal vectors
!! g1, g2, g3 of module lattice. No arguments. Call it before ws_normal; repeated calls cost nothing.
!! Side effects: those of ws_images_setup; with THERMACOND_DUMP_NU=1 in the environment it writes nu_flags.dat
!! (every pair of mesh points, both processes) when the tables are built.
 use kpoints, only : nkc,kpc
 use lattice, only : g1,g2,g3
 use geometry
 use kpoints, only : nc
 integer :: i,j,n3p,n3m,i3,j3,k3,ins,u,nold
 character(8) :: ev
 nold = nkws
 call ws_images_setup(nkc,kpc,v2a(g1),v2a(g2),v2a(g3))
! test hook: THERMACOND_DUMP_NU=1 writes the classification of every pair of mesh points to nu_flags.dat
 if (nold.ne.nkws) then
    call get_environment_variable('THERMACOND_DUMP_NU',ev)
    if (ev(1:1).eq.'1') then
       open(newunit=u,file='nu_flags.dat')
       write(u,'(a)')'# n1 n2 n3(q1+q2) normal(q1+q2) n3(q1-q2) normal(q1-q2) ; mesh indices of KPOINT.MP, T = normal'
       do i=1,nkc
       do j=1,nkc
          call get_k_info(kpc(:,i)+kpc(:,j),nc,n3p,i3,j3,k3,g1,g2,g3,ins)
          call get_k_info(kpc(:,i)-kpc(:,j),nc,n3m,i3,j3,k3,g1,g2,g3,ins)
          write(u,'(3i8,l2,i8,l2)') i,j,n3p,ws_normal(i,j,n3p,1),n3m,ws_normal(i,j,n3m,-1)
       enddo
       enddo
       close(u)
    endif
 endif
 end subroutine ws_setup_mesh
!-----------------------------------------------------------
 subroutine ws_images_setup(nk,kp,ga,gb,gc)
!! Builds, for every mesh point, the list of its shortest images k - G (the images in the closed
!! Wigner-Seitz cell) and their length. Does nothing if the tables already belong to this mesh.
!! nk      (in)  number of mesh points
!! kp      (in)  kp(3,nk) mesh points, Cartesian, same units as ga, gb, gc; any image of each point
!! ga,gb,gc(in)  primitive reciprocal lattice vectors (Cartesian, including 2 pi)
!! Side effects: module arrays nimg, img, lmin and the scalars nkws, mximg, tolws.
 integer, intent(in) :: nk
 real(8), intent(in) :: kp(3,nk),ga(3),gb(3),gc(3)
 real(8) :: g(3,3),r(3,3),vol,qmax,d,dm,w(3),gv(3)
 integer :: i,n1,n2,n3,nm(3),m,pass

 g(:,1)=ga ; g(:,2)=gb ; g(:,3)=gc
 if (nkws.eq.nk .and. nk.gt.0) then            ! same mesh as before?
    if (maxval(abs(g-gsav)).eq.0d0 .and. maxval(abs(kp(:,1)-ksav(:,1))).eq.0d0 &
 &      .and. maxval(abs(kp(:,nk)-ksav(:,2))).eq.0d0) return
 endif

! dual vectors r_i with r_i.g_j = delta_ij: for G = sum n_i g_i, n_i = G.r_i
 vol = dot_product(ga,cross(gb,gc))
 r(:,1)=cross(gb,gc)/vol ; r(:,2)=cross(gc,ga)/vol ; r(:,3)=cross(ga,gb)/vol     ! r_i.g_j = delta_ij
 tolws = 1d-6*sqrt(max(dot_product(ga,ga),dot_product(gb,gb),dot_product(gc,gc)))

! a shortest image k - G is not longer than k, so |G| <= 2|k| and |n_i| <= 2 |k| |r_i|
 qmax = 0
 do i=1,nk
    qmax = max(qmax,sqrt(dot_product(kp(:,i),kp(:,i))))
 enddo
 do i=1,3
    nm(i) = int(2*qmax*sqrt(dot_product(r(:,i),r(:,i)))) + 1
 enddo

 if (allocated(nimg)) deallocate(nimg,lmin)
 if (allocated(img)) deallocate(img)
 allocate(nimg(nk),lmin(nk))

 do pass=1,2        ! pass 1: shortest length and number of images; pass 2: store the images
    if (pass.eq.2) then
       mximg = maxval(nimg)
       allocate(img(3,mximg,nk))
    endif
    do i=1,nk
       if (pass.eq.1) then
          dm = huge(1d0)
          do n1=-nm(1),nm(1)
          do n2=-nm(2),nm(2)
          do n3=-nm(3),nm(3)
             w = kp(:,i) - n1*g(:,1) - n2*g(:,2) - n3*g(:,3)
             dm = min(dm,sqrt(dot_product(w,w)))
          enddo
          enddo
          enddo
          lmin(i) = dm
       endif
       m = 0
       do n1=-nm(1),nm(1)
       do n2=-nm(2),nm(2)
       do n3=-nm(3),nm(3)
          gv = n1*g(:,1) + n2*g(:,2) + n3*g(:,3)
          w = kp(:,i) - gv
          d = sqrt(dot_product(w,w))
          if (d .le. lmin(i)+tolws) then
             m = m+1
             if (pass.eq.2) img(:,m,i) = w
          endif
       enddo
       enddo
       enddo
       nimg(i) = m
    enddo
 enddo

 nkws = nk ; gsav = g ; ksav(:,1) = kp(:,1) ; ksav(:,2) = kp(:,nk)

 contains
   function cross(a,b) result(c)
!! vector product a x b
   real(8), intent(in) :: a(3),b(3)
   real(8) :: c(3)
   c(1)=a(2)*b(3)-a(3)*b(2) ; c(2)=a(3)*b(1)-a(1)*b(3) ; c(3)=a(1)*b(2)-a(2)*b(1)
   end function cross
 end subroutine ws_images_setup
!-----------------------------------------------------------
 logical function ws_normal(n1,n2,n3,isgn)
!! .true. if the process q1 + isgn*q2 -> q3 is normal: some shortest images a of q1 and b of q2 give
!! a + isgn*b as short as the shortest image of q3, i.e. a + isgn*b is itself an image of q3 in the closed
!! Wigner-Seitz cell (no reciprocal lattice vector needed). .false. = umklapp.
!! n1,n2 (in)  mesh indices of q1 and q2
!! n3    (in)  mesh index of q3, which must be the mesh point equivalent to q1 + isgn*q2
!! isgn  (in)  +1: q1 + q2 -> q3 (coalescence); -1: q1 - q2 -> q3 (decay q1 -> q2 + q3)
!! Needs the tables of ws_images_setup; no side effects (safe inside parallel loops).
 integer, intent(in) :: n1,n2,n3,isgn
 integer :: a,b
 real(8) :: v(3)

 ws_normal = .false.
 if (nkws.eq.0) then
    write(*,*)'WS_NORMAL: ws_images_setup has not been called'
    error stop
 endif
 do a=1,nimg(n1)
 do b=1,nimg(n2)
    v = img(:,a,n1) + isgn*img(:,b,n2)
    if (sqrt(dot_product(v,v)) .le. lmin(n3)+2*tolws) then
       ws_normal = .true.
       return
    endif
 enddo
 enddo
 end function ws_normal

 end module umklapp_rules
