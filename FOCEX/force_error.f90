!******************************************************************************
! Force errors of the fit, snapshot by snapshot (user, 2026-12-23): file force-error.dat.
!
! A snapshot computed with other settings, not converged, or on another energy surface spoils the fit.
! To find it, the displacements and DFT forces of every snapshot are kept as they are read (fe_add_file) and,
! once the force constants are known, written next to the forces of the fitted model (fe_write).
!
! The force rows of the fit are A x = b, ordered (FORCEDISP file, snapshot, atom, alpha), with
! b = -(F_dft - F_subtracted) - A_read x_read: F_subtracted is the Coulomb force taken out for born_flag >= 2
! (subtract_coulomb_force) and A_read x_read the part of the ranks that are read (include_fc=2). Both belong
! to the model, so   F_dft - F_fit = (A x - b)   on every row, and F_fit = F_dft - (A x - b) is the force of
! the complete model (short range + Coulomb + read ranks).
!
! Trimming (user, 2026-12-23; fe_trim): after the first fit the snapshots whose rms force error exceeds
! trim_factor (default.params line 10, default 4) times the median rms error of the snapshots are removed from
! the force rows and the fit is redone, once. A test on single force components (|dF| > 3 x MAE or 3 x rms)
! was tried first: on the Ge example it flags 35 of 36 snapshots, because every snapshot has some components
! in the tails. The median is not moved by the bad snapshots and at most half of the snapshots can exceed it.
!******************************************************************************
 module force_errors
 use constants, only : r15
 implicit none
 private
 public :: fe_add_file, fe_write, fe_trim

 integer, save :: nsnap = 0, nrow = 0               ! snapshots and force rows stored so far (all files)
 integer, allocatable, save :: s_file(:), s_num(:), s_nat(:), s_off(:)  ! per snapshot: FORCEDISP file number,
                                                    ! number in that file, atoms, offset (atoms) into u, f
 real(r15), allocatable, save :: u(:,:), f(:,:)     ! (3, atoms of all snapshots): displacement (A), DFT force (eV/A)
 real(r15), allocatable, save :: s_rms(:)           ! rms force error of each snapshot, from the last fe_write
 real(r15), save :: s_med = 0                       ! their median

 contains

!------------------------------------------------------------------------------
 subroutine fe_add_file(ifile, ncfg, nat, dsp, frc)
!! Keeps the displacements and DFT forces of one FORCEDISP file. Call it right after
!! read_force_position_data and BEFORE subtract_coulomb_force, which changes the forces.
!! In:  ifile (integer) number i of the file FORCEDISPi
!!      ncfg  (integer) snapshots in it
!!      nat   (integer) atoms of its supercell
!!      dsp(3,nat,ncfg) (A) displacements from the POSCARi positions, Cartesian
!!      frc(3,nat,ncfg) (eV/A) forces as read
!! Side effects (module force_errors): appends to u, f, s_file, s_num, s_nat, s_off; raises nsnap, nrow.
 integer, intent(in) :: ifile, ncfg, nat
 real(r15), intent(in) :: dsp(3,nat,ncfg), frc(3,nat,ncfg)
 real(r15), allocatable :: t(:,:)
 integer, allocatable :: it(:)
 integer na, k, c

 na = nrow/3                       ! atoms stored so far
 allocate(t(3,na+nat*ncfg))
 if (na.gt.0) t(:,1:na) = u(:,1:na)
 call move_alloc(t,u)
 allocate(t(3,na+nat*ncfg))
 if (na.gt.0) t(:,1:na) = f(:,1:na)
 call move_alloc(t,f)
 call grow(s_file) ; call grow(s_num) ; call grow(s_nat) ; call grow(s_off)
 do c = 1, ncfg
    k = nsnap + c
    s_file(k) = ifile ; s_num(k) = c ; s_nat(k) = nat ; s_off(k) = na + (c-1)*nat
    u(:,s_off(k)+1:s_off(k)+nat) = dsp(:,:,c)
    f(:,s_off(k)+1:s_off(k)+nat) = frc(:,:,c)
 enddo
 nsnap = nsnap + ncfg
 nrow  = nrow + 3*nat*ncfg

 contains
   subroutine grow(a)
!! lengthens the integer array a to nsnap+ncfg elements, keeping the first nsnap
   integer, allocatable, intent(inout) :: a(:)
   allocate(it(nsnap+ncfg))
   if (nsnap.gt.0) it(1:nsnap) = a(1:nsnap)
   call move_alloc(it,a)
   end subroutine grow
 end subroutine fe_add_file

!------------------------------------------------------------------------------
 subroutine fe_write(m, n, a, b, x, fname)
!! Writes the file fname (force-error.dat) and the table of the snapshots' force errors (log and screen).
!! In:  m (integer) force rows, n (integer) fitted force constants
!!      a(m,n), b(m) the force rows of the fit (aforce, bforce: not changed), x(n) the fitted force constants
!!      fname (character) name of the file
!! Side effects (module force_errors): s_rms, s_med (used by fe_trim).
!! File: for every snapshot one header line starting with '#', then one line per atom with 12
!!      numbers: displacement (3, A), DFT force (3, eV/A), force of the fitted model (3), DFT - model (3).
!!      Header: FORCEDISP file, snapshot number in it, atoms, rms and largest component of DFT - model (eV/A),
!!      atom and direction of the largest, ||DFT - model||/||DFT|| in percent, rms over the median rms.
!! Nothing is written if the stored rows do not match m (returns with a message in the log).
 use ios, only : ulog
 integer, intent(in) :: m, n
 real(r15), intent(in) :: a(m,n), b(m), x(n)
 character(len=*), intent(in) :: fname
 real(r15), allocatable :: r(:), rms(:), emx(:), rel(:), srt(:)
 integer, allocatable :: imx(:), amx(:)
 integer k, i, al, row, row0, kworst, kmax, ufe
 real(r15) s2, f2, d, med, tmp
 character(len=1), parameter :: xyz(3) = (/'x','y','z'/)

 if (nrow.ne.m .or. m.eq.0) then
    write(ulog,*)'FORCE_ERROR: stored rows, rows of the fit=',nrow,m,': ',fname,' not written'
    return
 endif
 allocate(r(m),rms(nsnap),emx(nsnap),rel(nsnap),imx(nsnap),amx(nsnap),srt(nsnap))
!$omp parallel do
 do i = 1, m
    r(i) = dot_product(a(i,:),x) - b(i)        ! = F_dft - F_fit
 enddo
!$omp end parallel do

 row0 = 0
 do k = 1, nsnap
    s2 = 0 ; f2 = 0 ; emx(k) = -1 ; imx(k) = 0 ; amx(k) = 0
    do i = 1, s_nat(k)
       do al = 1, 3
          row = row0 + 3*(i-1) + al
          d = abs(r(row))
          s2 = s2 + d*d
          f2 = f2 + f(al,s_off(k)+i)**2
          if (d.gt.emx(k)) then
             emx(k) = d ; imx(k) = i ; amx(k) = al
          endif
       enddo
    enddo
    rms(k) = sqrt(s2/(3*s_nat(k)))
    rel(k) = 0
    if (f2.gt.0) rel(k) = 100*sqrt(s2/f2)
    row0 = row0 + 3*s_nat(k)
 enddo

! median of the rms errors (insertion sort: the number of snapshots is small)
 srt = rms
 do k = 2, nsnap
    tmp = srt(k) ; i = k-1
    do while (i.ge.1)
       if (srt(i).le.tmp) exit
       srt(i+1) = srt(i) ; i = i-1
    enddo
    srt(i+1) = tmp
 enddo
 if (mod(nsnap,2).eq.1) then
    med = srt((nsnap+1)/2)
 else
    med = (srt(nsnap/2)+srt(nsnap/2+1))/2
 endif
 kworst = maxloc(rms,1) ; kmax = maxloc(emx,1)
 if (allocated(s_rms)) deallocate(s_rms)
 allocate(s_rms(nsnap)) ; s_rms = rms ; s_med = med

 open(newunit=ufe,file=fname,status='unknown')
 row0 = 0
 do k = 1, nsnap
    write(ufe,7) s_file(k),s_num(k),s_nat(k),rms(k),emx(k),imx(k),xyz(amx(k)),rel(k),ratio(rms(k))
    do i = 1, s_nat(k)
       row = row0 + 3*(i-1)
       write(ufe,8) u(:,s_off(k)+i), f(:,s_off(k)+i), f(:,s_off(k)+i)-r(row+1:row+3), r(row+1:row+3)
    enddo
    row0 = row0 + 3*s_nat(k)
 enddo
 close(ufe)

 call table(ulog)
 call table(6)

7 format('# FORCEDISP',i1,' snapshot ',i5,' atoms ',i6,' rms(dF) ',es11.4,' max|dF| ',es11.4,' at atom ',i6,1x,a1, &
 &       ' ||dF||/||F_dft|| ',f9.3,' %  rms/median ',f8.2)
8 format(3(1x,f12.7),9(1x,es15.7))

 contains
   real(r15) function ratio(v)
!! v over the median rms error of the snapshots (0 if the median is 0)
   real(r15), intent(in) :: v
   ratio = 0
   if (med.gt.0) ratio = v/med
   end function ratio

   subroutine table(un)
!! the per-snapshot table and the two worst snapshots on unit un
   integer, intent(in) :: un
   integer kk
   write(un,'(a)')' FORCE_ERROR: F_dft - F_fit of every snapshot (eV/A); columns of '//fname//':'// &
 &    ' displacement(3) F_dft(3) F_fit(3) F_dft-F_fit(3)'
   write(un,'(a)')'   file  snapshot      rms        max|dF|    atom dir  ||dF||/||F_dft|| %  rms/median'
   do kk = 1, nsnap
      write(un,'(3x,i3,2x,i7,2(2x,es11.4),1x,i6,2x,a1,6x,f10.3,6x,f8.2)') s_file(kk),s_num(kk),rms(kk),emx(kk), &
 &       imx(kk),xyz(amx(kk)),rel(kk),ratio(rms(kk))
   enddo
   write(un,'(a,i1,a,i5,a,es11.4,a,f8.2,a)')' FORCE_ERROR: largest rms error: FORCEDISP',s_file(kworst), &
 &    ' snapshot ',s_num(kworst),', rms ',rms(kworst),' eV/A = ',ratio(rms(kworst)),' x the median'
   write(un,'(a,i1,a,i5,a,i6,1x,a1,a,es11.4,a)')' FORCE_ERROR: largest single error: FORCEDISP',s_file(kmax), &
 &    ' snapshot ',s_num(kmax),', atom ',imx(kmax),xyz(amx(kmax)),', ',emx(kmax),' eV/A'
   end subroutine table
 end subroutine fe_write

!------------------------------------------------------------------------------
 subroutine fe_trim(factor, m, a, b, keep, nrem)
!! After the first fit: finds the snapshots whose rms force error (of the last fe_write) exceeds
!! factor x the median rms error of the snapshots, removes their rows from the force rows and from the
!! stored displacements and forces, and says so in the log and on the screen.
!! In:    factor (real) the threshold in units of the median (default.params line 10)
!! Inout: m (integer) number of force rows; lowered
!!        a(:,:), b(:) (allocatable) force rows of the fit (aforce, bforce); reallocated without the
!!        removed rows
!! Out:   keep(:) (logical, allocated here, one per snapshot before the removal) .false. = removed
!!        nrem (integer) number of removed snapshots; 0: nothing was changed
!! Side effects (module force_errors): u, f, s_file, s_num, s_nat, s_off compacted (s_num keeps the number
!!        of the snapshot in its FORCEDISP file); nsnap, nrow lowered.
 use ios, only : ulog
 real(r15), intent(in) :: factor
 integer, intent(inout) :: m
 real(r15), allocatable, intent(inout) :: a(:,:), b(:)
 logical, allocatable, intent(out) :: keep(:)
 integer, intent(out) :: nrem
 real(r15), allocatable :: a2(:,:), b2(:), t(:,:)
 integer k, i, row0, mnew, kk, na, nc, un, iu

 allocate(keep(nsnap)) ; keep = .true. ; nrem = 0
 if (.not.allocated(s_rms) .or. nrow.ne.m) return
 if (size(s_rms).ne.nsnap .or. factor.le.0 .or. s_med.le.0) return
 do k = 1, nsnap
    if (s_rms(k) .gt. factor*s_med) keep(k) = .false.
 enddo
 nrem = count(.not.keep)

 do iu = 1, 2
    un = ulog ; if (iu.eq.2) un = 6
    write(un,'(a,f7.2,a,es11.4,a)')' TRIM_SNAPSHOTS: snapshots with rms(F_dft - F_fit) >',factor, &
 &     ' x the median rms error of the snapshots (',s_med,' eV/A) are removed (default.params line 10)'
    if (nrem.eq.0) then
       write(un,'(a,f7.2,a)')' TRIM_SNAPSHOTS: none found (largest: ',maxval(s_rms)/s_med,' x the median);'// &
 &        ' the fit is kept'
    else
       do k = 1, nsnap
          if (.not.keep(k)) write(un,'(a,i1,a,i5,a,es11.4,a,f8.2,a)')' TRIM_SNAPSHOTS: removing FORCEDISP', &
 &           s_file(k),' snapshot ',s_num(k),': rms ',s_rms(k),' eV/A = ',s_rms(k)/s_med,' x the median'
       enddo
       write(un,'(a,i6,a,i6,a)')' TRIM_SNAPSHOTS: ',nrem,' of ',nsnap,' snapshots removed; the fit is now'// &
 &        ' redone once with the others (no second trimming).'
       write(un,'(a)')' TRIM_SNAPSHOTS: the first fit is in force-error-untrimmed.dat; the files written'// &
 &        ' by the fit are overwritten by the second fit.'
    endif
 enddo
 if (nrem.eq.0) return

 nc = size(a,2)
 mnew = 0
 do k = 1, nsnap
    if (keep(k)) mnew = mnew + 3*s_nat(k)
 enddo
 allocate(a2(mnew,nc), b2(mnew), t(3,mnew/3))
 row0 = 0 ; i = 0 ; kk = 0 ; na = 0
 do k = 1, nsnap
    if (keep(k)) then
       a2(i+1:i+3*s_nat(k),:) = a(row0+1:row0+3*s_nat(k),:)
       b2(i+1:i+3*s_nat(k))   = b(row0+1:row0+3*s_nat(k))
       i = i + 3*s_nat(k)
    endif
    row0 = row0 + 3*s_nat(k)
 enddo
 call move_alloc(a2,a) ; call move_alloc(b2,b)
! stored displacements and forces: u first, then f, with the same new offsets
 do k = 1, nsnap
    if (keep(k)) then
       t(:,na+1:na+s_nat(k)) = u(:,s_off(k)+1:s_off(k)+s_nat(k)) ; na = na + s_nat(k)
    endif
 enddo
 call move_alloc(t,u)
 allocate(t(3,mnew/3)) ; na = 0
 do k = 1, nsnap
    if (keep(k)) then
       t(:,na+1:na+s_nat(k)) = f(:,s_off(k)+1:s_off(k)+s_nat(k))
       kk = kk+1
       s_file(kk) = s_file(k) ; s_num(kk) = s_num(k) ; s_nat(kk) = s_nat(k) ; s_off(kk) = na
       na = na + s_nat(k)
    endif
 enddo
 call move_alloc(t,f)
 nsnap = kk ; nrow = mnew ; m = mnew
 deallocate(s_rms)
 end subroutine fe_trim

 end module force_errors
