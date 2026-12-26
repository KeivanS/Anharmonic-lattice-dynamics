!============================================================
 module phonon_rules
!! Rules for frequencies, eigenvectors and velocities shared by FOCEX and THERMACOND (FOCEX 9.1).
!! Each code builds and diagonalizes its own dynamical matrix (freq_routine: omega^2 sorted
!! ascending, eigenvectors, Hellmann-Feynman velocities, in that code's units); this module only
!! decides where it is evaluated.
!! - omega at the k-point itself; eigenvectors and velocities at k + 3e-4 |G| u (freq_vel), which
!!   separates degenerate bands so that both are unique (FOCEX, and THERMACOND's band path).
!! - at Gamma and next to it (|k| < qfd_radius |G|) the velocities are finite differences of omega (freq_vel):
!!   along the band-path segment at Gamma (fd_direction), along the ray through Gamma next to it. The
!!   Hellmann-Feynman value at the shifted point is meaningless there for modes with LO-TO splitting.
!! - Gamma as the limit q = 1e-6 along a direction (gamma_limit): the non-analytic term has no value
!!   at q = 0 itself.
!! - the 3 acoustic modes at Gamma are the rigid translations: mass-weighted translation weight of
!!   the eigenvector > 0.999 (translation_weight); found this way, not by band index, because an
!!   unstable mode sorts below them.
 use constants, only : r15
 use geometry, only : length
 implicit none
! a fixed direction whose components are mutually incommensurate: sqrt(2)-1, sqrt(3)-1, sqrt(5)-2.
! Shifting along it leaves the point on no symmetry plane or axis of any lattice.
 real(r15), parameter :: uinc(3)= (/ 0.41421356237309505d0,  &
 &                                   0.73205080756887729d0,  &
 &                                   0.23606797749978970d0 /)
 real(r15), parameter :: translation_min=0.999d0
! |k| below which a point is Gamma, for gamma_limit and freq_vel alike (2026-11-02: a band path ended at
! |k| = 2.7e-10, which freq_vel took for Gamma and gamma_limit did not -> long-wave limit along uinc)
 real(r15), parameter :: gamma_tol=1d-5
! |k| / (volume of the reciprocal cell)^(1/3) below which freq_vel takes the velocity from the finite difference
! of omega along the ray through Gamma instead of the Hellmann-Feynman value at the shifted point (2026-12-23):
! 100 x the shift of 3e-4, so that outside it the shift tilts q by less than 0.01
 real(r15), parameter :: qfd_radius=3d-2

 abstract interface
    subroutine freq_routine(kp,ndn,vg,eival,eivec)
    import r15
    integer, intent(in) :: ndn
    real(r15), intent(in) :: kp(3)
    real(r15), intent(out) :: eival(ndn),vg(3,ndn)
    complex(r15), intent(out) :: eivec(ndn,ndn)
    end subroutine freq_routine
 end interface

 contains
!------------------------------------------------------------
 subroutine gamma_limit(i,nkp,kp,ipath,q,dir)
!! the point where k-point i of kp is evaluated, and the direction of the eigenvector shift.
!! Away from Gamma: q = kp(:,i), dir = uinc. At Gamma (|k| < gamma_tol): q = 1e-6 dir, with dir the band-path segment
!! (ipath=1; incoming if the previous point differs, else outgoing) or uinc.
 integer, intent(in) :: i,nkp,ipath
 real(r15), intent(in) :: kp(3,nkp)
 real(r15), intent(out) :: q(3),dir(3)

 q=kp(:,i); dir=uinc
 if (length(q).lt.gamma_tol) then
    if (ipath.eq.1 .and. nkp.gt.1) then
       dir=0
       if (i.gt.1) dir=kp(:,i)-kp(:,i-1)
       if (length(dir).lt.1d-12 .and. i.lt.nkp) dir=kp(:,i+1)-kp(:,i)
       if (length(dir).lt.1d-12) dir=uinc
    endif
    dir=dir/length(dir)
    q=1d-6*dir
 endif
 end subroutine gamma_limit
!------------------------------------------------------------
 subroutine fd_direction(i,nkp,kp,ipath,fdir)
!! unit vector along which freq_vel takes the finite difference of omega when k-point i is Gamma (or closer to
!! it than the eigenvector shift): on a band path (ipath=1) from this point along its segment, towards the
!! previous point if that differs from this one by more than 1e-8 (end of a segment), else towards the next one (start of a
!! segment), so that the velocity joins the one of the neighbouring path point; otherwise uinc.
!! Arguments: i (in) index of the point; nkp (in) number of points; kp(3,nkp) (in) the points, Cartesian;
!! ipath (in) 1 for a band path; fdir(3) (out) the unit vector. Nothing else is changed.
 integer, intent(in) :: i,nkp,ipath
 real(r15), intent(in) :: kp(3,nkp)
 real(r15), intent(out) :: fdir(3)

 fdir=0
 if (ipath.eq.1 .and. nkp.gt.1) then
    if (i.gt.1) fdir=kp(:,i-1)-kp(:,i)
    if (length(fdir).lt.1d-8 .and. i.lt.nkp) fdir=kp(:,i+1)-kp(:,i)
 endif
 if (length(fdir).lt.1d-8) fdir=uinc
 fdir=fdir/length(fdir)
 end subroutine fd_direction
!------------------------------------------------------------
 function translation_weight(nat,mass,ev) result(proj)
!! weight of the eigenvector ev(3*nat) in the subspace of rigid translations (mass weighted):
!! 1 for a pure translation, 0 for a mode orthogonal to all three
 integer, intent(in) :: nat
 real(r15), intent(in) :: mass(nat)
 complex(r15), intent(in) :: ev(3*nat)
 real(r15) proj,mtot
 complex(r15) s
 integer al,tau

 mtot=sum(mass)
 proj=0
 do al=1,3
    s=0
    do tau=1,nat
       s=s+sqrt(mass(tau)/mtot)*ev(al+3*(tau-1))
    enddo
    proj=proj+abs(s)**2
 enddo
 end function translation_weight
!------------------------------------------------------------
 subroutine freq_vel(getf,qq,shdir,fddir,gsize,nat,mass,ndn,vfac,vgr,evl0,evc0,ulog)
!! frequencies (omega^2, evl0) at qq itself; eigenvectors at qq + 3e-4 gsize shdir/|shdir| (gsize = volume of the
!! reciprocal primitive cell^(1/3)); group velocities:
!! - |qq| >= qfd_radius gsize: Hellmann-Feynman, at that shifted point (the shift separates degenerate bands);
!! - |qq| < 3e-4 gsize (Gamma, or a point closer to it than the eigenvector shift, such as a band path whose
!!   "Gamma" is written 0 0 0.0001): finite difference of omega along n = fddir (the path segment, see
!!   fd_direction), v = n d omega/ds, from the points s n, s = 0 (the limit 1e-6 n), h, 2h with h = 3e-4 gsize,
!!   by the one-sided second-order formula (-3 w0 + 4 w1 - w2)/(2h), exact for linear (acoustic) and quadratic
!!   (optical) branches: the Gamma limit of the velocity along the path (2026-12-23, user);
!! - 3e-4 gsize <= |qq| < qfd_radius gsize: central difference of omega along the ray n = qq/|qq| at |qq| -+ h,
!!   h = min(3e-4 gsize, |qq|/2), v = n d omega/ds.
!!   Reason: with Born charges the non-analytic term makes omega of the IR-active modes depend on the direction of
!!   q at Gamma, so the gradient across q grows like 1/q, and the Hellmann-Feynman value at a point shifted by
!!   an amount comparable to |q| is a number set by the shift (MoTe2: 80 km/s for the E1u LO mode at
!!   |q| = 2e-4 1/A, 7 km/s at the first path point after Gamma). Along a line through Gamma omega is smooth.
!!   Only the component along n is kept there; the others are returned as 0 (exact on a path through Gamma along a
!!   symmetry direction; for the acoustic modes off such a direction the part c'(theta) across q is lost).
!!   The 3 acoustic branches (the bands that are rigid translations in the Gamma limit along n): their omega^2 at
!!   Gamma is not exactly 0 (e.g. -(0.03 1/cm)^2 with Born charges), omega^2 = off + c^2 s^2, and off is of the
!!   size of (c h)^2. Their velocity is therefore the sound speed from a difference of omega^2, in which off
!!   cancels: at Gamma c^2 = (omega^2(2H) - omega^2(H))/(3 H^2) with H = 3e-3 gsize; next to Gamma
!!   c^2 = (omega^2(|qq|+h) - omega^2(|qq|-h))/(4 |qq| h).
!!   Bands at the points of a difference are paired by their ascending order (the steps are small: only modes
!!   degenerate at Gamma can interchange, and those share the limit).
!! At Gamma (|qq| < gamma_tol) the rigid translations get omega^2 = 0 exactly: they are not vibrations (the value
!! before is written to ulog).
!! Arguments:
!!  getf   (in)  the code's routine: omega^2 ascending, eigenvectors, Hellmann-Feynman velocities at a q
!!  qq     (in)  the point (Cartesian, same units as getf's kp); the Gamma limit if |qq| < gamma_tol
!!  shdir  (in)  direction of the shift that separates degenerate bands (need not be normalized)
!!  fddir  (in)  direction of the finite difference at Gamma, from fd_direction (need not be normalized)
!!  gsize  (in)  (volume of the reciprocal primitive cell)^(1/3), sets the shift, h and the radius
!!  nat    (in)  atoms in the primitive cell; mass(nat) (in) their masses; ndn (in) = 3 nat
!!  vfac   (in)  the code's velocity unit per unit of d sqrt(eigenvalue)/dq, i.e. the factor of its
!!               Hellmann-Feynman formula v = <e|dD/dq|e> / (2 sqrt(eigenvalue)) * vfac
!!  vgr    (out) group velocities (3,ndn) in the code's units
!!  evl0   (out) omega^2 (ndn) at qq, translations at Gamma set to 0
!!  evc0   (out) eigenvectors (ndn,ndn) at the shifted point
!!  ulog   (in)  unit of the log file
!! No module data is changed; nothing is written but the FREQ_VEL lines in ulog.
 procedure(freq_routine) :: getf
 integer, intent(in) :: nat,ndn,ulog
 real(r15), intent(in) :: qq(3),shdir(3),fddir(3),gsize,mass(nat),vfac
 real(r15), intent(out) :: vgr(3,ndn),evl0(ndn)
 complex(r15), intent(out) :: evc0(ndn,ndn)
 real(r15) qr(3),v2(3,ndn),nhat(3),h,s0,e1(ndn),e2(ndn),eg(ndn),a1(ndn),a2(ndn),dw
 logical acoustic(ndn)
 complex(r15) evct(ndn,ndn),evc2(ndn,ndn)
 logical atgamma,neargamma
 integer l

 qr = qq + 3d-4*gsize*shdir/length(shdir)
 call getf(qr,ndn,vgr,evl0,evc0)
 call getf(qq,ndn,v2,evl0,evct)
 s0=length(qq)
 atgamma = s0.lt.gamma_tol
 neargamma = s0.lt.3d-4*gsize
 if (s0.lt.qfd_radius*gsize) then
    if (neargamma) then
       nhat=fddir/length(fddir)
    else
       nhat=qq/s0
    endif
! the acoustic branches: the bands that are rigid translations in the Gamma limit along nhat
    call getf(1d-6*nhat,ndn,v2,eg,evct)
    acoustic=.false.
    do l=1,ndn
       if (translation_weight(nat,mass,evct(:,l)).gt.translation_min) then
          acoustic(l)=.true.
          if (atgamma) then
             write(ulog,'(a,i4,a,g12.4,a)')' FREQ_VEL: Gamma, mode',l,' is a rigid translation, omega^2=', &
 &                  evl0(l),' set to 0'
             evl0(l)=0
          endif
       endif
    enddo
! finite difference of omega along nhat (see the header); ssqrt: an unstable mode keeps its sign
    if (neargamma) then
       h=3d-4*gsize
       call getf(h*nhat,ndn,v2,e1,evc2)
       call getf(2*h*nhat,ndn,v2,e2,evc2)
       call getf(10*h*nhat,ndn,v2,a1,evc2)
       call getf(20*h*nhat,ndn,v2,a2,evc2)
       do l=1,ndn
          if (acoustic(l)) then
             dw=ssqrt((a2(l)-a1(l))/(3*(10*h)**2))
          else
             dw=(-3*ssqrt(eg(l))+4*ssqrt(e1(l))-ssqrt(e2(l)))/(2*h)
          endif
          vgr(:,l)=vfac*dw*nhat
       enddo
    else
       h=min(3d-4*gsize,s0/2)
       call getf(qq-h*nhat,ndn,v2,e1,evc2)
       call getf(qq+h*nhat,ndn,v2,e2,evc2)
       do l=1,ndn
          if (acoustic(l)) then
             dw=ssqrt((e2(l)-e1(l))/(4*s0*h))
          else
             dw=(ssqrt(e2(l))-ssqrt(e1(l)))/(2*h)
          endif
          vgr(:,l)=vfac*dw*nhat
       enddo
    endif
 endif

 contains

 pure function ssqrt(x) result(y)
!! signed square root, sign(x) sqrt(|x|): omega from omega^2, negative for an unstable mode. x (in) omega^2.
 real(r15), intent(in) :: x
 real(r15) y
 y=sign(sqrt(abs(x)),x)
 end function ssqrt

 end subroutine freq_vel

 end module phonon_rules
