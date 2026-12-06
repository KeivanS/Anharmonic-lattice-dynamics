!===========================================================================
 module data_check
!! Consistency check of the force data before the fit (2026-12-06, user: "have the focex code perform such
!! inconsistency test ... pause the code if such inconsistency is observed ... how can the pausing be reversed?";
!! chose "stop, with override"). Far-atom test of ~/MYNOTES/FOCEX/focex_9x_algorithms.tex (section on MoTe2):
!! the forces on atoms far from every displaced atom must equal the reference forces, so for snapshot s with
!! displaced atoms D_s and far atoms F_s = {i : min_j in D_s |X_i - X_j| > R_far} (minimum image),
!!    delta_s = [ sum_{i in F_s} |F_i^(s) - F_i^ref|^2 / (3 |F_s|) ]^(1/2).
!! A snapshot computed with other settings (or another structure) shows the wrong far forces.
!! Choices (from the MoTe2 data, prototype farcheck.py of 2026-12-06):
!!  - displaced: |u_i| > max(1e-4 A, 1e-2 max_i |u_i|); snapshots where every atom moves (thermal snapshots) have no
!!    far atoms and are not tested (the held-out test of fit_diagnostics covers them);
!!  - R_far = half the shortest supercell translation (inscribed radius of its Wigner-Seitz cell), so the far atoms
!!    lie beyond the FC2 range of a nearest-image model; MoTe2 4x4x2: 7.0 A;
!!  - reference: the undisplaced snapshot of the file if there is one (the paper's definition), else per atom and
!!    component the median over the snapshots in which the atom is far;
!!  - flagged: delta_s > max(1e-4 eV/A, 10 x lower quartile of delta over the tested snapshots): the lower quartile
!!    is the data's own noise scale even when many snapshots are bad, and the floor keeps round-off from ever
!!    tripping it. MoTe2 FORCEDISP1.with_snaps2-4: consistent 8.1e-5, snapshots 2-4 1.7e-3 (flagged, both references);
!!    FORCEDISP2 (409 snapshots, median reference): max 3.0e-4, threshold 6.2e-4, none flagged.
!! default.params line 9 (data_check_mode, module params): 0 (default) stop when a snapshot is flagged; 1 report and
!! keep them; 2 leave the flagged snapshots out of the fit.
 use constants, only : r15
 implicit none
 private
 public far_atom_check, dc_kept
! dc_kept(k): number in its FORCEDISP file of the k-th snapshot kept by the last far_atom_check call (all of them
! unless data_check_mode = 2 left some out); used to label the per-snapshot held-out table of fit_diagnostics
 integer, allocatable, save :: dc_kept(:)

 contains
!---------------------------------------------------------------------------
 subroutine far_atom_check(ifile, ncfg)
!! Far-atom test of the snapshots of FORCEDISP<ifile> (called after read_force_position_data and the Coulomb
!! subtraction, before the force rows are made).
!! In: ifile (number of the POSCAR/FORCEDISP pair). In/out: ncfg (snapshots of this file; lowered when
!! data_check_mode = 2 drops flagged ones).
!! Uses atom_sc (equilibrium positions), rs1..rs3 (supercell), displ, force, energy (module atoms_force_constants).
!! Side effects: log table and summary, screen summary and banner; error stop (mode 0, a snapshot flagged);
!! mode 2: displ, force, energy reallocated without the flagged snapshots.
 use atoms_force_constants, only : natom_super_cell, displ, force, energy, atom_sc
 use lattice, only : rs1, rs2, rs3
 use geometry, only : v2a
 use ios, only : ulog
 use params, only : data_check_mode
 integer, intent(in) :: ifile
 integer, intent(inout) :: ncfg
 integer n, s, i, j, sref, nd, ntest, nflag, k, c, m, nkeep
 real(r15) amat(3,3), ainv(3,3), rfar, umax, d(3), f(3), dmin, q25, thr, tmp
 real(r15), allocatable :: x0(:,:), mag(:), delta(:), fref(:,:), vals(:), srt(:)
 real(r15), allocatable :: dsp2(:,:,:), frc2(:,:,:), en2(:)
 logical, allocatable :: far(:,:), dmask(:), tested(:), flag(:), hasref(:)
 integer, allocatable :: nfar(:), ndis(:)
 character(len=12) refname

 if (allocated(dc_kept)) deallocate(dc_kept)
 allocate(dc_kept(ncfg))
 do s = 1, ncfg
    dc_kept(s) = s
 enddo
 n = natom_super_cell
 allocate(x0(3,n), mag(n), dmask(n), far(n,ncfg), delta(ncfg), tested(ncfg), flag(ncfg), nfar(ncfg), ndis(ncfg))
 do i = 1, n
    x0(:,i) = v2a(atom_sc(i)%equilibrium_pos)
 enddo
 amat(:,1) = v2a(rs1) ; amat(:,2) = v2a(rs2) ; amat(:,3) = v2a(rs3)
 call inv3(amat, ainv)
 rfar = 0.5d0*min(norm2(amat(:,1)), norm2(amat(:,2)), norm2(amat(:,3)))

! ---- displaced and far atoms of each snapshot
 sref = 0
 do s = 1, ncfg
    do i = 1, n
       mag(i) = norm2(displ(:,i,s))
    enddo
    umax = maxval(mag)
    dmask = mag .gt. max(1d-4, 1d-2*umax)
    nd = count(dmask) ; ndis(s) = nd
    if (nd .eq. 0) then
       far(:,s) = .true.
       if (sref .eq. 0) sref = s
    elseif (nd .eq. n) then
       far(:,s) = .false.
    else
       do i = 1, n
          dmin = huge(1d0)
          do j = 1, n
             if (.not. dmask(j)) cycle
             d = x0(:,i) - x0(:,j)
             d = d - matmul(amat, dble(nint(matmul(ainv, d))))     ! nearest image in the supercell
             dmin = min(dmin, norm2(d))
          enddo
          far(i,s) = dmin .gt. rfar
       enddo
    endif
    nfar(s) = count(far(:,s))
 enddo

! ---- reference forces
 allocate(fref(3,n), hasref(n)) ; fref = 0
 if (sref .gt. 0) then
    refname = 'snapshot'
    fref = force(:,:,sref) ; hasref = .true.
 else
    refname = 'median'
    allocate(vals(ncfg))
    do i = 1, n
       m = 0
       do s = 1, ncfg
          if (far(i,s)) m = m + 1
       enddo
       hasref(i) = m .gt. 0
       if (m .eq. 0) cycle
       do c = 1, 3
          m = 0
          do s = 1, ncfg
             if (.not. far(i,s)) cycle
             m = m + 1 ; vals(m) = force(c,i,s)
          enddo
          fref(c,i) = median(vals(1:m))
       enddo
    enddo
    deallocate(vals)
 endif

! ---- delta per snapshot
 delta = 0 ; tested = .false.
 do s = 1, ncfg
    if (s .eq. sref) cycle                       ! the reference itself
    m = 0 ; tmp = 0
    do i = 1, n
       if (.not. (far(i,s) .and. hasref(i))) cycle
       f = force(:,i,s) - fref(:,i)
       tmp = tmp + sum(f*f) ; m = m + 1
    enddo
    if (m .eq. 0) cycle
    delta(s) = sqrt(tmp/(3*m)) ; tested(s) = .true.
 enddo
 ntest = count(tested)
 write(ulog,'(a,i2,a,f8.3,a,i6,a,a)')' DATA_CHECK (far atoms), FORCEDISP',ifile,': R_far =',rfar,' A, snapshots ',ncfg, &
 &    ', reference: ', trim(merge('undisplaced snapshot','per-atom median     ',sref.gt.0))
 if (sref .gt. 0) write(ulog,'(a,i6)')'  reference snapshot (no atom displaced):', sref
 if (ntest .eq. 0) then
    write(ulog,*)' DATA_CHECK: no snapshot has atoms beyond R_far of every displaced atom (e.g. every atom moves): '// &
 &    'not applicable; see the held-out test of the fit diagnostics'
    write(*,'(a,i2,a)')' DATA_CHECK FORCEDISP',ifile,': far-atom test not applicable (no far atoms)'
    return
 endif
 allocate(srt(ntest))
 srt = pack(delta, tested)
 call sort_r(srt)
 k = max(1, nint(0.25d0*(ntest-1)) + 1)
 q25 = srt(k)
 thr = max(1d-4, 10*q25)
 flag = tested .and. delta .gt. thr
 nflag = count(flag)
 write(ulog,'(a,i6,a,es10.3,a,es10.3,a,es10.3,a,i6)')'  tested',ntest,'; delta lower quartile',q25,', median', &
 &   srt(max(1,(ntest+1)/2)),' eV/A; threshold max(1e-4, 10 x lower quartile) =',thr,'; flagged',nflag
 if (ntest .lt. 4) write(ulog,*)' DATA_CHECK: fewer than 4 snapshots tested: the noise scale (lower quartile) is uncertain'
 write(ulog,'(a)')'  snapshot  displaced  far atoms   delta (eV/A)  flag'
 do s = 1, ncfg
    if (.not. tested(s)) cycle
    write(ulog,'(i9,i11,i11,es15.4,3x,a)') s, ndis(s), nfar(s), delta(s), merge('INCONSISTENT','            ',flag(s))
 enddo
 write(*,'(a,i2,a,i6,a,es10.3,a,i6,a)')' DATA_CHECK FORCEDISP',ifile,': far-atom test of',ntest,' snapshots, threshold', &
 &   thr,' eV/A,',nflag,' flagged'
 if (nflag .eq. 0) return

! ---- banner
 call banner(6) ; call banner(ulog)
 select case (data_check_mode)
 case (1)
    write(ulog,*)' DATA_CHECK: default.params line 9 = 1: the flagged snapshots are KEPT in the fit (user''s choice)'
    write(*,*)' default.params line 9 = 1: the flagged snapshots are KEPT in the fit'
 case (2)
    nkeep = ncfg - nflag
    if (nkeep .eq. 0) error stop 'DATA_CHECK: every snapshot flagged; nothing left to fit'
    allocate(dsp2(3,n,nkeep), frc2(3,n,nkeep), en2(nkeep))
    m = 0
    do s = 1, ncfg
       if (flag(s)) cycle
       m = m + 1
       dsp2(:,:,m) = displ(:,:,s) ; frc2(:,:,m) = force(:,:,s) ; en2(m) = energy(s)
    enddo
    call move_alloc(dsp2, displ) ; call move_alloc(frc2, force) ; call move_alloc(en2, energy)
    dc_kept = pack(dc_kept, .not. flag)
    write(ulog,'(a,i6,a,i6,a)')'  DATA_CHECK: default.params line 9 = 2: ',nflag,' flagged snapshots LEFT OUT; ',nkeep, &
 &    ' snapshots of this file are fitted'
    write(*,'(a,i6,a)')'  default.params line 9 = 2: the',nflag,' flagged snapshots are LEFT OUT of the fit'
    ncfg = nkeep
 case default
    write(ulog,*)' DATA_CHECK: STOP (default.params line 9 = 0)'
    error stop 'DATA_CHECK: inconsistent snapshots in the force data (see the banner above and the log)'
 end select

 contains

   subroutine banner(u)
!! prints the warning banner with the flagged snapshots to unit u. No side effects but the output.
   integer, intent(in) :: u
   integer ss
   write(u,'(a)')' ##########################################################################################'
   write(u,'(a,i2,a)')' ###  DATA CHECK: INCONSISTENT SNAPSHOTS IN FORCEDISP',ifile,'  ###'
   write(u,'(a,f6.2,a,a)')' ###  forces on atoms farther than',rfar,' A from every displaced atom differ from the ', &
 &      trim(merge('reference snapshot  ','per-atom median     ',sref.gt.0))
   write(u,'(a,es10.3,a)')' ###  (rms delta above ',thr,' eV/A = max(1e-4, 10 x the lower quartile of all snapshots)):'
   do ss = 1, ncfg
      if (flag(ss)) write(u,'(a,i6,a,es11.3,a,i5,a,i6,a)')' ###     snapshot',ss,'  delta =',delta(ss),' eV/A  (', &
 &        ndis(ss),' displaced,',nfar(ss),' far atoms)'
   enddo
   write(u,'(a)')' ###  Such snapshots were probably computed with other settings, unconverged, or for another'
   write(u,'(a)')' ###  structure (or the reference snapshot is the odd one). Fitting them distorts the FCs.'
   write(u,'(a)')' ###  default.params line 9: 0 = stop (default), 1 = keep them anyway, 2 = leave them out.'
   write(u,'(a)')' ##########################################################################################'
   end subroutine banner

 end subroutine far_atom_check
!---------------------------------------------------------------------------
 real(r15) function median(v)
!! median of v (copy sorted; mean of the two middle values for even size). No side effects.
 real(r15), intent(in) :: v(:)
 real(r15) w(size(v))
 integer nn
 w = v ; call sort_r(w) ; nn = size(w)
 if (mod(nn,2) .eq. 1) then
    median = w((nn+1)/2)
 else
    median = 0.5d0*(w(nn/2) + w(nn/2+1))
 endif
 end function median
!---------------------------------------------------------------------------
 subroutine sort_r(w)
!! sorts w in increasing order (insertion sort; w is one value per snapshot). In/out: w.
 real(r15), intent(inout) :: w(:)
 integer i, j
 real(r15) t
 do i = 2, size(w)
    t = w(i) ; j = i - 1
    do while (j .ge. 1)
       if (w(j) .le. t) exit
       w(j+1) = w(j) ; j = j - 1
    enddo
    w(j+1) = t
 enddo
 end subroutine sort_r
!---------------------------------------------------------------------------
 subroutine inv3(a, b)
!! inverse b of the 3x3 matrix a (cofactors). In: a. Out: b. No side effects.
 real(r15), intent(in) :: a(3,3)
 real(r15), intent(out) :: b(3,3)
 real(r15) det
 b(1,1) = a(2,2)*a(3,3)-a(2,3)*a(3,2) ; b(1,2) = a(1,3)*a(3,2)-a(1,2)*a(3,3) ; b(1,3) = a(1,2)*a(2,3)-a(1,3)*a(2,2)
 b(2,1) = a(2,3)*a(3,1)-a(2,1)*a(3,3) ; b(2,2) = a(1,1)*a(3,3)-a(1,3)*a(3,1) ; b(2,3) = a(1,3)*a(2,1)-a(1,1)*a(2,3)
 b(3,1) = a(2,1)*a(3,2)-a(2,2)*a(3,1) ; b(3,2) = a(1,2)*a(3,1)-a(1,1)*a(3,2) ; b(3,3) = a(1,1)*a(2,2)-a(1,2)*a(2,1)
 det = a(1,1)*b(1,1) + a(1,2)*b(2,1) + a(1,3)*b(3,1)
 b = b/det
 end subroutine inv3

 end module data_check
