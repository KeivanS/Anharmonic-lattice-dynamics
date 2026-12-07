!===========================================================================
 module invariance_ranks
!! Translational and rotational invariance rows of the fit for every rank in one loop.
!! set_translational_inv_constraints and set_rotational_inv_constraints (the default since
!! 2026-10-23) replaced the rank-by-rank routines set_*_inv_constraints_old (removed 2026-11-01 after the
!! exact-model and DFT checks recorded in CLAUDE.md; in git history before that date).
!!
!! The first index of a force constant is an atom i1 of the primitive cell, the others are its
!! neighbours. For rank n, with all indices but the last fixed (the "prefix"):
!!  translational  sum_{i_n} Phi^n(i1 a1, ..., i_n a_n) = 0
!!                 row key (i1..i_{n-1} ; a1..a_n)
!!  rotational     sum_{i_n a_n mu} Phi^n(i1 a1, ..., i_n a_n) X^mu_{i_n} eps(a_n,mu,nu)
!!               + sum_{k=1..n-1} sum_g Phi^{n-1}(i1 a1, .., i_k g, .., i_{n-1} a_{n-1}) eps(g,a_k,nu) = 0
!!                 row key (i1..i_{n-1} ; a1..a_{n-1} ; nu)
!! As in the old routines, only prefixes whose atoms i2..i_{n-1} lie within nshells(n,i1) are
!! used: beyond the range of rank n the rotational rows would force combinations of rank n-1 to
!! vanish, an artefact of the truncation. Since 2026-11-23 a prefix is also used when it is the prefix of at
!! least one rank-n term (first atom in the primitive cell): with fc3flag 1 a triplet is kept when its atoms lie
!! within the shells of ANY of them, so a term (i1,i2,i3) can have i2 beyond nshells(3,i1); its translational and
!! rotational rows were skipped and the written FC3 violated sum_k Phi(i1,i2,k) = 0 (FePSe3/FePS3, 4.2 A FC3: up to
!! 0.6 eV/A^3; acoustic Gruneisen ~1/q^2 near Gamma). Such a row has rank-n terms to balance its rank-(n-1) part,
!! so it is not the truncation artefact above. Superset of the old rows: unchanged where no such term exists.
!! Every direction combination is used (the old
!! translational rows had a2>=a1, a3>=a2); repeated and proportional rows are removed (match_row, the test of
!! compare2previous_lines) -- since 2026-12-06 only when the right-hand sides are in the same proportion: a removed
!! row is remembered (dup_*), and once every right-hand side is known (read FCs, born_flag 2 Coulomb parts) it is
!! put back if b_kept /= f b_removed (relative 1e-6), so no constraint is lost silently; the log reports both counts.
!! Huang invariance (rank 2 only) is unchanged.
!!
!! One pass over the terms of every group adds (key, column, value) contributions; sorting the
!! keys gathers each row. Column of independent term ti of group g of rank n: column_of.
!! born_flag 2 (2026-11-03, user): the fit sees FC2 - Phi_C (Coulomb dipole FCs subtracted with the forces,
!! no FC1 subtracted), so the rank-2 rotational rows get the right-hand side -sum_{a,mu} M(i1;a1,a,mu) eps(a,mu,nu),
!! M = sum_j Phi_C(i1 a1, j a) (X_j - X_i1)_mu from coulomb_lr. Rank-3 rows (i1 a1, i2 a2; nu): b = -A_full x_sub with
!! x_sub's FC3 = that of the pair model tr(Z_i Z_j^T)/3 phi_eps (lr_rot3_pair, lr_rot3_onsite).
!! Rule (a) (2026-12-06, user): x_sub's on-site FC2 blocks are symmetric (the sum-rule block's antisymmetric part A_t,
!! nonzero for anisotropic Z* at low site symmetry, is dropped), so its FC2 row sums are -A_t: the rank-2
!! translational rows get b = A_i1(a1,a2) and the rank-2 rotational rows the extra + sum A_i1(a1,a) X_i1^mu eps(a,mu,nu).
 use constants, only : r15
 implicit none
 private
 public set_translational_inv_constraints, set_rotational_inv_constraints, write_map_dump, column_of, merge_given_fcs

 integer, allocatable :: ckey(:,:), ccol(:)
 real(r15), allocatable :: cval(:)
 integer ncon, keylen
 integer, allocatable :: rkey(:,:)     ! rotational rows kept: rank and key (i1, a1, nu for rank 2)
 integer, allocatable :: tkey(:,:)     ! translational rows kept: rank and key (i1, a1, a2 for rank 2)
 integer, allocatable :: pfx(:,:)      ! sorted distinct atom prefixes iat(1:rnk-1) of the rank-rnk terms (2026-11-23)
 integer npfx, nextra(2)               ! number of them; prefixes beyond nshells used (translational, rotational part n-1)
 real(r15) :: rdrop                    ! max |C_read x_read| of rows without fitted columns (read FCs' own violation)
 ! rows removed as multiples of a kept row (2026-12-06): family (1 translational, 2 rotational), rank and key
 ! (dup_key(0:keylen)), kept row index, factor f (kept row = f x removed row), read-FC right-hand side
 integer ndup
 integer, allocatable :: dup_key(:,:), dup_ref(:), dup_fam(:)
 real(r15), allocatable :: dup_fac(:), dup_sr(:)
 real(r15), allocatable :: mo2(:,:,:,:), mo3(:,:,:,:)   ! born_flag 2 Coulomb moments (rank-2, rank-3 rotational rows)
 real(r15), allocatable :: at2(:,:,:)   ! born_flag 2: A_t(a,b,t), antisymmetric part of the Coulomb on-site block
 ! columns of the kept rows that are exactly non-zero (2026-12-06), per family (1 translational, 2 rotational): row t
 ! has columns sp_c(sp_p(t):sp_p(t+1)-1). Used by match_row to skip the columns that are zero in both rows.
 type sparse_rows
    integer, allocatable :: p(:), c(:)
    integer :: nnz = 0
 end type sparse_rows
 type(sparse_rows) :: sp(2)

 contains
!---------------------------------------------------------------------------
 subroutine set_translational_inv_constraints
!! outputs atransl, btransl, transl_constraints
 call build_inv_rows(.true., .false.)
 end subroutine set_translational_inv_constraints
!---------------------------------------------------------------------------
 subroutine set_rotational_inv_constraints
!! outputs arot, brot, rot_constraints
 call build_inv_rows(.false., .true.)
 end subroutine set_rotational_inv_constraints
!---------------------------------------------------------------------------
 subroutine build_inv_rows(do_tr, do_rot)
 use svd_stuff
 use params
 use atoms_force_constants
 use ios
 use born, only : born_flag
 use coulomb_lr, only : lr_moments, lr_rot3_pair, lr_rot3_onsite, lr_onsite_antisym
 use given_fcs, only : xfull, full_col
 implicit none
 logical, intent(in) :: do_tr, do_rot
 real(r15), allocatable :: arow(:,:), rrow(:,:), mo(:,:,:,:), trhs(:), rrhs(:)
 real(r15) b3(3,3,3), b2max, b3max
 integer i2, a2, count_log, count_log2
 integer ntr, nro, rnk, lc(3,3,3), g, t, ti, i1, c, nu, mu, k, ak, l, a, ir, a1
 integer, allocatable :: key(:)
 real(r15) cf

 lc = 0
 lc(1,2,3) =  1 ; lc(2,3,1) =  1 ; lc(3,1,2) =  1
 lc(1,3,2) = -1 ; lc(2,1,3) = -1 ; lc(3,2,1) = -1
 write(ulog,*)' BUILD_INV_ROWS (all ranks): translational, rotational =', do_tr, do_rot
 call check_columns
 ntr = 0 ; nro = 0
 allocate(arow(16,nindepfc), rrow(16,nindepfc), trhs(16), rrhs(16)); trhs = 0; rrhs = 0
 do k = 1, 2                          ! empty sparse index of the kept rows of each family
    if (allocated(sp(k)%p)) deallocate(sp(k)%p, sp(k)%c)
    allocate(sp(k)%p(17), sp(k)%c(64)) ; sp(k)%p(1) = 1 ; sp(k)%nnz = 0
 enddo
 rdrop = 0
 if (allocated(rkey)) deallocate(rkey)
 allocate(rkey(0:15,16)); rkey = 0
 if (allocated(tkey)) deallocate(tkey)
 allocate(tkey(0:15,16)); tkey = 0
 if (allocated(at2)) deallocate(at2)
 if (born_flag.eq.2 .and. include_fc(2).ne.0) then   ! rule (a): x_sub's FC2 row sums are -A_t (coulomb_lr)
    allocate(at2(3,3,natom_prim_cell))
    call lr_onsite_antisym(at2)
    write(ulog,'(a,es12.4,a)')'  born_flag 2: max |A_t| (antisymmetric part of the Coulomb on-site blocks, carried '// &
 &    'by the short-range FC2 row sums) =', maxval(abs(at2)), ' eV/A^2'
 endif
 ndup = 0
 if (allocated(dup_key)) deallocate(dup_key, dup_ref, dup_fam, dup_fac, dup_sr)
 allocate(dup_key(0:15,64), dup_ref(64), dup_fam(64), dup_fac(64), dup_sr(64)); dup_key = 0

 do rnk = 1, maxrank
    if (include_fc(rnk) .eq. 0) cycle
    keylen = 2*rnk - 1
    allocate(key(keylen))
    call term_prefixes(rnk)
    nextra = 0
!------------------------------------ translational, rank rnk
    if (do_tr) then
    call start_contributions
    do g = 1, map(rnk)%ngr
    do t = 1, map(rnk)%nt(g)
       if (.not. row_ok(rnk, map(rnk)%gr(g)%iat(:,t), rnk, 1)) cycle
       key(1:rnk-1) = map(rnk)%gr(g)%iat(1:rnk-1,t)
       key(rnk:2*rnk-1) = map(rnk)%gr(g)%ixyz(1:rnk,t)
       do ti = 1, map(rnk)%ntind(g)
          c = column_of(rnk, g, ti)
          if (c .gt. 0) then
             call add(key, c, map(rnk)%gr(g)%mat(t,ti))
          elseif (include_fc(rnk) .eq. 2 .and. full_col(rnk,g,ti) .gt. 0) then     ! read FC -> right-hand side
             call add(key, -1, map(rnk)%gr(g)%mat(t,ti)*xfull(full_col(rnk,g,ti)))
          endif
       enddo
    enddo
    enddo
    call gather_rows(arow, trhs, ntr, 'translational', rnk)
    if (nextra(1) .gt. 0) write(ulog,'(a,i2,a,i8,a)')'  translational rank', rnk, ':', nextra(1), &
 &      ' term contributions with a prefix beyond nshells (prefix of a rank-n term) used'
    endif
!------------------------------------ rotational, rank rnk: the rank-rnk part ...
! No rank-1 rows: the torque of FC1 over the primitive cell, sum_i Phi_i x X_i, is not an
! invariance of a crystal (moving atom i by a lattice vector L changes it by Phi_i x L). On exact
! model FCs with FC1 /= 0 these were the only rotational rows violated; dropped 2026-10-26 (user).
! FC1 still enters the rank-2 rows below.
    if (do_rot .and. rnk .ge. 2) then
    call start_contributions
    do g = 1, map(rnk)%ngr
    do t = 1, map(rnk)%nt(g)
       if (.not. row_ok(rnk, map(rnk)%gr(g)%iat(:,t), rnk, 0)) cycle
       l = map(rnk)%gr(g)%iat(rnk,t) ; a = map(rnk)%gr(g)%ixyz(rnk,t)
       key(1:rnk-1) = map(rnk)%gr(g)%iat(1:rnk-1,t)
       key(rnk:2*rnk-2) = map(rnk)%gr(g)%ixyz(1:rnk-1,t)
       do nu = 1, 3
          cf = 0
          do mu = 1, 3
             cf = cf + atompos(mu,l)*lc(a,mu,nu)
          enddo
          if (cf .eq. 0) cycle
          key(2*rnk-1) = nu
          do ti = 1, map(rnk)%ntind(g)
             c = column_of(rnk, g, ti)
             if (c .gt. 0) then
                call add(key, c, map(rnk)%gr(g)%mat(t,ti)*cf)
             elseif (include_fc(rnk) .eq. 2 .and. full_col(rnk,g,ti) .gt. 0) then
                call add(key, -1, map(rnk)%gr(g)%mat(t,ti)*cf*xfull(full_col(rnk,g,ti)))
             endif
          enddo
       enddo
    enddo
    enddo
!------------------------------------ ... and the rank rnk-1 part: slot k of the prefix takes
!                                        direction ak, the term has g = ixyz(k); eps(g,ak,nu)
    if (rnk .ge. 2) then
    if (include_fc(rnk-1) .ne. 0) then
       do g = 1, map(rnk-1)%ngr
       do t = 1, map(rnk-1)%nt(g)
          if (.not. row_ok(rnk-1, map(rnk-1)%gr(g)%iat(:,t), rnk, 2)) cycle
          do k = 1, rnk-1
          do ak = 1, 3
          do nu = 1, 3
             if (lc(map(rnk-1)%gr(g)%ixyz(k,t), ak, nu) .eq. 0) cycle
             key(1:rnk-1) = map(rnk-1)%gr(g)%iat(1:rnk-1,t)
             key(rnk:2*rnk-2) = map(rnk-1)%gr(g)%ixyz(1:rnk-1,t)
             key(rnk-1+k) = ak
             key(2*rnk-1) = nu
             do ti = 1, map(rnk-1)%ntind(g)
                c = column_of(rnk-1, g, ti)
                if (c .gt. 0) then
                   call add(key, c, map(rnk-1)%gr(g)%mat(t,ti)*lc(map(rnk-1)%gr(g)%ixyz(k,t),ak,nu))
                elseif (include_fc(rnk-1) .eq. 2 .and. full_col(rnk-1,g,ti) .gt. 0) then
                   call add(key, -1, map(rnk-1)%gr(g)%mat(t,ti)*lc(map(rnk-1)%gr(g)%ixyz(k,t),ak,nu) &
 &                          *xfull(full_col(rnk-1,g,ti)))
                endif
             enddo
          enddo
          enddo
          enddo
       enddo
       enddo
    endif
    endif
    call gather_rows(rrow, rrhs, nro, 'rotational', rnk)
    if (nextra(2) .gt. 0) write(ulog,'(a,i2,a,i8,a)')'  rotational rank', rnk, ':', nextra(2), &
 &      ' rank-(n-1) contributions with a prefix beyond nshells (prefix of a rank-n term) used'
    endif
! Exact-model test (2026-11-23, ZnO cubic model, FC3 shells 5 5 3 3 = truncated): with fcflag 1 these rows act on pairs
! that have no 2-body rank-n terms and distort FC(n-1): FC2 off by 9 % (1.57 of 17.6) against 0.03 % without them;
! with fcflag 0 (2-body terms to the FC2 range) the invariances hold to 1e-7 and FC2 stays within 0.03 %.
    if (rnk .ge. 3 .and. fcflag(rnk) .eq. 1 .and. nextra(1)+nextra(2) .gt. 0) then
       write(ulog,'(a,i2,a)')' WARNING BUILD_INV_ROWS: rank', rnk, ' has terms whose prefix lies beyond nshells and '// &
 &       'fcflag = 1 (no 2-body terms for those pairs): the invariances are imposed exactly but can distort the lower '// &
 &       'rank; use fcflag 0 (structure.params line 12)'
       write(*,'(a,i2,a)')' WARNING: rank', rnk, ' prefixes beyond nshells with fcflag 1; see the log (use fcflag 0)'
    endif
    deallocate(key)
 enddo

! right-hand sides: -C_read x_read of the read ranks (include_fc=2; zero otherwise), plus the Coulomb part below
 if (any(include_fc .eq. 2)) write(ulog,'(a,es12.4)') &
 &   ' BUILD_INV_ROWS: read FCs: max |C x_read| of rows with no fitted FC (their own violation; born_flag 2: '// &
 &   'Coulomb part not included) =', rdrop
 if (do_tr) then
    transl_constraints = ntr
    if (allocated(atransl)) deallocate(atransl)
    if (allocated(btransl)) deallocate(btransl)
    allocate(atransl(ntr,nindepfc), btransl(ntr))
    atransl = arow(1:ntr,:) ; btransl = trhs(1:ntr)
    write(ulog,*)' SET_TRANSLATIONAL_INV_CONSTRAINTS: rows (all ranks) =', ntr
    if (allocated(at2)) then          ! rank-2 rows: sum_j Phi_fit(i1 a1, j a2) = -sum_j Phi_sub = A_i1(a1,a2)
       do ir = 1, ntr
          if (tkey(0,ir) .ne. 2) cycle
          btransl(ir) = btransl(ir) + coul_rhs_tr(2, tkey(1:3,ir))
       enddo
       write(ulog,'(a,es12.4,a)')'  born_flag 2: rank-2 translational right-hand sides A_t, max|b| =', &
 &        maxval(abs(btransl)),' eV/A^2'
    endif
 endif
 if (do_rot) then
    rot_constraints = nro
    if (allocated(arot)) deallocate(arot)
    if (allocated(brot)) deallocate(brot)
    allocate(arot(nro,nindepfc), brot(nro))
    arot = rrow(1:nro,:) ; brot = rrhs(1:nro)
    write(ulog,*)' SET_ROTATIONAL_INV_CONSTRAINTS: rows (all ranks) =', nro
    if (allocated(mo2)) deallocate(mo2)
    if (allocated(mo3)) deallocate(mo3)
    if (born_flag.eq.2 .and. include_fc(2).ne.0) then           ! fitted or read (include_fc=2)
       allocate(mo2(natom_prim_cell,3,3,3))
       call lr_moments(mo2)
       do ir = 1, nro
          if (rkey(0,ir) .ne. 2) cycle
          brot(ir) = brot(ir) + coul_rhs(2, rkey(1:3,ir))
       enddo
       b2max = maxval(abs(brot))
       write(ulog,'(a,es12.4,a)')'  born_flag 2: rank-2 rotational right-hand sides from the Coulomb dipole FCs, max|b| =', &
 &        b2max,' eV/A'
    endif
    if (born_flag.eq.2 .and. include_fc(2).ne.0 .and. include_fc(3).ne.0) then
       allocate(mo3(natom_prim_cell,3,3,3))
       call lr_rot3_onsite(mo3, ulog)
       b3max = 0; count_log = 0; count_log2 = 0
       do ir = 1, nro
          if (rkey(0,ir) .ne. 3) cycle
          i1 = rkey(1,ir); i2 = rkey(2,ir); a1 = rkey(3,ir); a2 = rkey(4,ir); nu = rkey(5,ir)
          cf = coul_rhs(3, rkey(1:5,ir))
          brot(ir) = brot(ir) + cf
          b3max = max(b3max, abs(cf))
          if (abs(cf).gt.1d-8 .and. ((i2.eq.i1 .and. count_log.lt.30) .or. (i2.ne.i1 .and. count_log2.lt.30))) then
             if (i2.eq.i1) count_log = count_log + 1          ! a sample of rows, for checking
             if (i2.ne.i1) count_log2 = count_log2 + 1
             write(ulog,'(a,5i5,3f12.6,es16.8)')'  ROT3_RHS i1,i2,a1,a2,nu, X_i2-X_i1, b =',i1,i2,a1,a2,nu, &
 &              atompos(:,i2)-atompos(:,i1), cf
          endif
       enddo
       write(ulog,'(a,es12.4,a)')'  born_flag 2: rank-3 rotational right-hand sides (Phi_C and the pair-model FC3), max|b| =', &
 &        b3max,' eV/A^2'
    endif
 endif
 call restore_dups(do_tr, do_rot)
 if (allocated(mo2)) deallocate(mo2)
 if (allocated(mo3)) deallocate(mo3)
 if (allocated(at2)) deallocate(at2)
 deallocate(arow, rrow, trhs, rrhs)
 if (allocated(ckey)) deallocate(ckey, ccol, cval)
 if (allocated(pfx)) deallocate(pfx)

 contains

   logical function row_ok(r, iat, rshell, which)
!! prefix_ok, or (2026-11-23) the prefix atoms iat(1:rshell-1) are the prefix of a rank-rshell term (pfx).
!! which: 1 translational, 2 rank-(n-1) part of a rotational row (counted in nextra), 0 not counted
   integer, intent(in) :: r, iat(:), rshell, which
   row_ok = prefix_ok(r, iat, rshell)
   if (row_ok) return
   if (iat(1) .lt. 1 .or. iat(1) .gt. natom_prim_cell) return
   if (iat(1) .ne. iatomcell0(iat(1))) return
   row_ok = in_pfx(iat(1:rshell-1))
   if (row_ok .and. which .gt. 0) nextra(which) = nextra(which) + 1
   end function row_ok


   logical function prefix_ok(r, iat, rshell)
!! the first atom is in the primitive cell; atoms 2..r of a rank-r term that form a prefix of a
!! rank-rshell row lie within nshells(rshell, first atom) (rshell = r for the rank-r rows, r+1
!! for the rank-r part of the rank-(r+1) rotational rows)
   integer, intent(in) :: r, iat(:), rshell
   integer m2, last
   prefix_ok = .false.
   i1 = iat(1)
   if (i1 .lt. 1 .or. i1 .gt. natom_prim_cell) return
   if (i1 .ne. iatomcell0(i1)) return
   last = min(r, rshell-1)          ! atoms of the prefix: 1..rshell-1
   do m2 = 2, last
      if (iatomneighbor(i1, iat(m2)) .gt. nshells(rshell, i1)) return
   enddo
   prefix_ok = .true.
   end function prefix_ok

   subroutine gather_rows(rows, rhs, nrow, label, r)
!! sorts the contributions by key, adds each key's contributions into one row and keeps it
!! if it is not zero and not a multiple of a row kept already (any rank). Contributions with column -1 are
!! read FCs (include_fc=2) times their value: their sum s gives the row's right-hand side -s.
   real(r15), allocatable, intent(inout) :: rows(:,:), rhs(:)
   integer, intent(inout) :: nrow
   character(*), intent(in) :: label
   integer, intent(in) :: r
   integer, allocatable :: ord(:), ktmp(:,:)
   real(r15), allocatable :: a1d(:), zero(:), tmp(:,:), tmp1(:)
   real(r15) sr, fac
   integer i, j, n0, i0, iref, fam
   logical new
   allocate(ord(ncon), a1d(nindepfc), zero(nindepfc)) ; zero = 0
   fam = 1 ; if (label .eq. 'rotational') fam = 2
   call sort_keys(ord)
   n0 = nrow
   i = 1
   do while (i .le. ncon)
      a1d = 0; sr = 0
      j = i
      i0 = i
      do while (j .le. ncon)
         if (any(ckey(:,ord(j)) .ne. ckey(:,ord(i)))) exit
         if (ccol(ord(j)) .lt. 0) then
            sr = sr + cval(ord(j))
         else
            a1d(ccol(ord(j))) = a1d(ccol(ord(j))) + cval(ord(j))
         endif
         j = j + 1
      enddo
      i = j
      if (a1d .myeq. zero) then
         rdrop = max(rdrop, abs(sr))
         cycle
      endif
      call match_row(rows, nrow, a1d, iref, fac, new, fam)
      if (.not. new) then                           ! remember it: its right-hand side is compared at the end
         if (ndup .eq. size(dup_ref)) call grow_dups
         ndup = ndup + 1
         dup_fam(ndup) = 1 ; if (label .eq. 'rotational') dup_fam(ndup) = 2
         dup_key(:,ndup) = 0 ; dup_key(0,ndup) = r ; dup_key(1:keylen,ndup) = ckey(:,ord(i0))
         dup_ref(ndup) = iref ; dup_fac(ndup) = fac ; dup_sr(ndup) = -sr
         cycle
      endif
      if (nrow .eq. size(rows,1)) then              ! grow the row store
         allocate(tmp(2*size(rows,1), nindepfc)) ; tmp = 0
         tmp(1:nrow,:) = rows(1:nrow,:)
         call move_alloc(tmp, rows)
         allocate(tmp1(2*size(rhs))) ; tmp1 = 0
         tmp1(1:nrow) = rhs(1:nrow)
         call move_alloc(tmp1, rhs)
      endif
      nrow = nrow + 1
      rows(nrow,:) = a1d
      rhs(nrow) = -sr
      call sp_add(fam, nrow, a1d)
      if (label .eq. 'rotational') then                ! key of the row, for its right-hand side
         if (nrow .gt. size(rkey,2)) then
            allocate(ktmp(0:15,2*size(rkey,2))) ; ktmp = 0
            ktmp(:,1:size(rkey,2)) = rkey
            call move_alloc(ktmp, rkey)
         endif
         rkey(0,nrow) = r
         rkey(1:keylen,nrow) = ckey(:,ord(i0))
      else
         if (nrow .gt. size(tkey,2)) then
            allocate(ktmp(0:15,2*size(tkey,2))) ; ktmp = 0
            ktmp(:,1:size(tkey,2)) = tkey
            call move_alloc(ktmp, tkey)
         endif
         tkey(0,nrow) = r
         tkey(1:keylen,nrow) = ckey(:,ord(i0))
      endif
   enddo
   write(ulog,'(a,a,a,i2,a,i8,a,i8)')'  ', label, ' rank', r, ': contributions', ncon, ', new rows', nrow-n0
   deallocate(ord, a1d, zero)
   end subroutine gather_rows

   subroutine sp_add(fam, nrow, a1d)
!! appends kept row nrow of family fam (its exactly non-zero columns) to the sparse index sp(fam).
!! Side effects: sp(fam) grown.
   integer, intent(in) :: fam, nrow
   real(r15), intent(in) :: a1d(:)
   integer, allocatable :: itmp(:)
   integer n, k
   if (size(sp(fam)%p) .lt. nrow + 1) then
      allocate(itmp(2*(nrow+1))) ; itmp(1:size(sp(fam)%p)) = sp(fam)%p ; call move_alloc(itmp, sp(fam)%p)
   endif
   k = count(a1d .ne. 0)
   if (size(sp(fam)%c) .lt. sp(fam)%nnz + k) then
      allocate(itmp(2*(sp(fam)%nnz + k))) ; itmp(1:sp(fam)%nnz) = sp(fam)%c(1:sp(fam)%nnz)
      call move_alloc(itmp, sp(fam)%c)
   endif
   do n = 1, size(a1d)
      if (a1d(n) .eq. 0) cycle
      sp(fam)%nnz = sp(fam)%nnz + 1 ; sp(fam)%c(sp(fam)%nnz) = n
   enddo
   sp(fam)%p(nrow+1) = sp(fam)%nnz + 1
   end subroutine sp_add

   subroutine match_row(rows, nrow, a1d, iref, fac, new, fam)
!! The test of compare2previous_lines (others.f90), which it replaces here: a1d is not new if it is zero or if a
!! kept row equals fac x a1d (fac from the first non-zero column, elements equal within `tolerance`).
!! In: rows(1:nrow,:), a1d. Out: new; iref, fac = the matching row and factor (0, 0 when new or zero). No side effects
!! (work arrays saved between calls).
!! Speed (2026-12-06, user): the test was rows(tt,:) .myeq. (a1d*fac) for every kept row tt, i.e. a copy of the
!! strided row and of a1d*fac (nindepfc elements each) per comparison: quadratic and hours for HfO2 ranks 1-4. Now
!! the same elementwise test, |rows(tt,n) - a1d(n)*fac| <= tolerance, is applied first on the columns where a1d is
!! not zero, as passes over all kept rows (contiguous in tt), and only the rows that pass all of them get the test
!! on the remaining columns, in order of tt with early exit. Each column test is the same floating-point expression
!! as before and the first matching tt is returned, so the decisions are those of the old loop.
!! Remaining columns: a column where both the kept row and a1d are exactly 0 passes (|0 - 0 fac| = 0), so only the kept
!! row's non-zero columns (sparse index sp(fam)) and a1d's non-zero columns below the tolerance are tested.
   use geometry
   use params, only : tolerance
   real(r15), intent(in) :: rows(:,:), a1d(:)
   integer, intent(in) :: nrow, fam
   integer, intent(out) :: iref
   real(r15), intent(out) :: fac
   logical, intent(out) :: new
   real(r15), allocatable, save :: facv(:)
   integer, allocatable, save :: cand(:), nzc(:), isnz(:), tiny_c(:)
   integer jj, j0, tt, k, n, nc, nc2, nnz, ntiny
   real(r15) zz
   logical ok
   new = .true. ; iref = 0 ; fac = 0 ; zz = 0
   j0 = 0
   do jj = 1, size(a1d)
      if (a1d(jj) .myeq. zz) cycle
      j0 = jj ; exit
   enddo
   if (j0 .eq. 0) then ; new = .false. ; return ; endif
   if (nrow .eq. 0) return
   if (.not. allocated(facv)) allocate(facv(0), cand(0), nzc(0), isnz(0))
   if (size(facv) .lt. nrow) then
      deallocate(facv, cand) ; allocate(facv(2*nrow), cand(2*nrow))
   endif
   if (size(nzc) .lt. size(a1d)) then
      deallocate(nzc, isnz) ; allocate(nzc(size(a1d)), isnz(size(a1d)))
   endif
   if (.not. allocated(tiny_c)) allocate(tiny_c(0))
   if (size(tiny_c) .lt. size(a1d)) then
      deallocate(tiny_c) ; allocate(tiny_c(size(a1d)))
   endif
! columns where a1d is not zero (within tolerance), j0 first
   nnz = 0
   do jj = j0, size(a1d)
      if (abs(a1d(jj)) .gt. tolerance) then
         nnz = nnz + 1 ; nzc(nnz) = jj
      endif
   enddo
   ok = (nnz .eq. 0)                  ! |a1d(j0)| = tolerance exactly: j0 not listed; put it first anyway
   if (.not. ok) ok = (nzc(1) .ne. j0)
   if (ok) then
      nzc(2:nnz+1) = nzc(1:nnz) ; nzc(1) = j0 ; nnz = nnz + 1
   endif
! pass over column j0 (fac is chosen there; the test is kept as the old loop applied it)
   nc = 0
   do tt = 1, nrow
      facv(tt) = rows(tt,j0)/a1d(j0)
      if (abs(rows(tt,j0) - a1d(j0)*facv(tt)) .gt. tolerance) cycle
      nc = nc + 1 ; cand(nc) = tt
   enddo
! passes over the other non-zero columns of a1d, on the surviving rows (in increasing tt)
   do k = 2, nnz
      if (nc .eq. 0) exit
      n = nzc(k) ; nc2 = 0
      do jj = 1, nc
         tt = cand(jj)
         if (abs(rows(tt,n) - a1d(n)*facv(tt)) .gt. tolerance) cycle
         nc2 = nc2 + 1 ; cand(nc2) = tt
      enddo
      nc = nc2
   enddo
   if (nc .eq. 0) then ; fac = 0 ; return ; endif
! the remaining columns for the survivors, first match wins: the kept row's non-zero columns and a1d's non-zero
! columns below the tolerance (not in the passes); every other column is 0 in both rows and passes
   isnz(1:size(a1d)) = 0
   do k = 1, nnz
      isnz(nzc(k)) = 1
   enddo
   ntiny = 0
   do n = 1, size(a1d)
      if (a1d(n) .ne. 0 .and. isnz(n) .eq. 0) then
         ntiny = ntiny + 1 ; tiny_c(ntiny) = n
      endif
   enddo
   do jj = 1, nc
      tt = cand(jj)
      ok = .true.
      do k = sp(fam)%p(tt), sp(fam)%p(tt+1) - 1
         n = sp(fam)%c(k)
         if (isnz(n) .ne. 0) cycle
         if (abs(rows(tt,n) - a1d(n)*facv(tt)) .gt. tolerance) then
            ok = .false. ; exit
         endif
      enddo
      if (ok) then
         do k = 1, ntiny
            n = tiny_c(k)
            if (abs(rows(tt,n) - a1d(n)*facv(tt)) .gt. tolerance) then
               ok = .false. ; exit
            endif
         enddo
      endif
      if (ok) then
         new = .false. ; iref = tt ; fac = facv(tt) ; return
      endif
   enddo
   fac = 0
   end subroutine match_row

   subroutine grow_dups
!! doubles the store of removed rows (dup_*). Side effects: module arrays dup_key, dup_ref, dup_fam, dup_fac, dup_sr.
   integer, allocatable :: ik(:,:), i1d(:)
   real(r15), allocatable :: r1d(:)
   integer nn
   nn = size(dup_ref)
   allocate(ik(0:15,2*nn)) ; ik = 0 ; ik(:,1:nn) = dup_key ; call move_alloc(ik, dup_key)
   allocate(i1d(2*nn)) ; i1d = 0 ; i1d(1:nn) = dup_ref ; call move_alloc(i1d, dup_ref)
   allocate(i1d(2*nn)) ; i1d = 0 ; i1d(1:nn) = dup_fam ; call move_alloc(i1d, dup_fam)
   allocate(r1d(2*nn)) ; r1d = 0 ; r1d(1:nn) = dup_fac ; call move_alloc(r1d, dup_fac)
   allocate(r1d(2*nn)) ; r1d = 0 ; r1d(1:nn) = dup_sr ; call move_alloc(r1d, dup_sr)
   end subroutine grow_dups

   real(r15) function coul_rhs(rk, kk)
!! born_flag 2 Coulomb part of the right-hand side of a rotational row of rank rk (2 or 3) with key kk
!! (rank 2: i1, a1, nu; rank 3: i1, i2, a1, a2, nu): rank 2 -sum_{a,mu} M(i1;a1,a,mu) eps(a,mu,nu) (M = mo2 from
!! lr_moments), rank 3 the on-site (mo3, lr_rot3_onsite) or pair (lr_rot3_pair) term. 0 when the moments were not
!! computed (other born_flag, rank not included). Moved here from the loops of build_inv_rows (2026-12-06), so that
!! removed rows get the same value. No side effects.
   integer, intent(in) :: rk, kk(:)
   real(r15) bb(3,3,3)
   integer aa, mm
   coul_rhs = 0
   if (rk .eq. 2 .and. allocated(mo2)) then
      do aa = 1, 3
      do mm = 1, 3
         coul_rhs = coul_rhs + mo2(kk(1),kk(2),aa,mm)*lc(aa,mm,kk(3))
      enddo
      enddo
      coul_rhs = -coul_rhs
! rule (a): sum_j Phi_sub(i1,j) X_j = M + (sum_j Phi_sub(i1,j)) X_i1 = M - A_i1 X_i1 (x_sub's on-site block symmetric)
      if (allocated(at2)) then
         do aa = 1, 3
         do mm = 1, 3
            coul_rhs = coul_rhs + at2(kk(2),aa,kk(1))*atompos(mm,kk(1))*lc(aa,mm,kk(3))
         enddo
         enddo
      endif
   elseif (rk .eq. 3 .and. allocated(mo3)) then
      if (kk(2) .eq. kk(1)) then
         coul_rhs = mo3(kk(1),kk(3),kk(4),kk(5))
      else
         call lr_rot3_pair(atompos(:,kk(1))-atompos(:,kk(2)), atom0(iatomcell0(kk(1)))%charge, &
 &                         atom0(iatomcell0(kk(2)))%charge, bb)
         coul_rhs = bb(kk(3),kk(4),kk(5))
      endif
   endif
   end function coul_rhs

   real(r15) function coul_rhs_tr(rk, kk)
!! born_flag 2 Coulomb part of the right-hand side of a translational row of rank rk with key kk (rank 2: i1, a1,
!! a2): -sum_j Phi_sub(i1 a1, j a2) = A_i1(a1,a2) (at2, lr_onsite_antisym), eV/A^2; 0 for other ranks or when at2
!! was not computed. Rule (a), 2026-12-06. No side effects.
   integer, intent(in) :: rk, kk(:)
   coul_rhs_tr = 0
   if (rk .eq. 2 .and. allocated(at2)) coul_rhs_tr = at2(kk(2),kk(3),kk(1))
   end function coul_rhs_tr

   subroutine restore_dups(do_tr, do_rot)
!! Removed rows (multiples of a kept row, gather_rows) whose right-hand side is not in the same proportion:
!! b_kept /= f b_removed, |difference| > 1e-6 max|b| of the family + 1e-12, are appended to the rows with their own
!! right-hand side (read-FC part + coul_rhs), so the constraint system keeps them (an inconsistent pair then shows in
!! the constrained solve's check of max|C x_p - d|). Log: counts and the largest mismatch per family.
!! In: do_tr, do_rot (which families were built). Side effects: atransl/btransl/transl_constraints,
!! arot/brot/rot_constraints grown.
   logical, intent(in) :: do_tr, do_rot
   integer fam, n, nadd, kr, nb
   real(r15) bd, bmax, dmax, tolb, dd
   real(r15), allocatable :: aa(:,:), bb(:)
   do fam = 1, 2
      if (fam .eq. 1 .and. .not. do_tr) cycle
      if (fam .eq. 2 .and. .not. do_rot) cycle
      bmax = 0
      if (fam .eq. 1 .and. transl_constraints .gt. 0) bmax = maxval(abs(btransl))
      if (fam .eq. 2 .and. rot_constraints .gt. 0) bmax = maxval(abs(brot))
      do n = 1, ndup
         if (dup_fam(n) .ne. fam) cycle
         bmax = max(bmax, abs(dup_rhs(n)))
      enddo
      tolb = 1d-6*bmax + 1d-12
      nadd = 0 ; dmax = 0
      do n = 1, ndup
         if (dup_fam(n) .ne. fam) cycle
         bd = dup_rhs(n)
         if (fam .eq. 1) then
            dd = abs(btransl(dup_ref(n)) - dup_fac(n)*bd) ; dmax = max(dmax, dd)
            if (dd .le. tolb) cycle
            nb = transl_constraints
            allocate(aa(nb+1,nindepfc), bb(nb+1))
            aa(1:nb,:) = atransl ; bb(1:nb) = btransl
            aa(nb+1,:) = atransl(dup_ref(n),:)/dup_fac(n) ; bb(nb+1) = bd
            call move_alloc(aa, atransl) ; call move_alloc(bb, btransl)
            transl_constraints = nb + 1
         else
            dd = abs(brot(dup_ref(n)) - dup_fac(n)*bd) ; dmax = max(dmax, dd)
            if (dd .le. tolb) cycle
            nb = rot_constraints
            allocate(aa(nb+1,nindepfc), bb(nb+1))
            aa(1:nb,:) = arot ; bb(1:nb) = brot
            aa(nb+1,:) = arot(dup_ref(n),:)/dup_fac(n) ; bb(nb+1) = bd
            call move_alloc(aa, arot) ; call move_alloc(bb, brot)
            rot_constraints = nb + 1
         endif
         nadd = nadd + 1
      enddo
      write(ulog,'(a,a,a,i8,a,es11.3,a,i6)')'  BUILD_INV_ROWS: ', trim(merge('translational','rotational   ',fam.eq.1)), &
 &      ' rows removed as multiples of a kept row:', count(dup_fam(1:ndup).eq.fam), '; max |b_kept - f b_removed| =', &
 &      dmax, '; put back (right-hand sides not proportional):', nadd
      if (nadd .gt. 0) then
         write(ulog,'(a,i6,a)')' WARNING BUILD_INV_ROWS:', nadd, ' invariance rows have the coefficients of a kept row '// &
 &         'but another right-hand side; kept (inconsistent constraints: see max|C x_p - d| of the constrained solve)'
         write(*,'(a,i6,a)')' WARNING:', nadd, ' invariance rows repeat a row with another right-hand side; see the log'
      endif
   enddo
   end subroutine restore_dups

   real(r15) function dup_rhs(n)
!! full right-hand side of removed row n: its read-FC part, plus coul_rhs (rotational) or coul_rhs_tr
!! (translational). No side effects.
   integer, intent(in) :: n
   integer kr
   dup_rhs = dup_sr(n)
   kr = dup_key(0,n)
   if (dup_fam(n) .eq. 2) dup_rhs = dup_rhs + coul_rhs(kr, dup_key(1:2*kr-1,n))
   if (dup_fam(n) .eq. 1) dup_rhs = dup_rhs + coul_rhs_tr(kr, dup_key(1:2*kr-1,n))
   end function dup_rhs

 end subroutine build_inv_rows
!---------------------------------------------------------------------------
   logical function in_pfx(p)
!! binary search of p in the sorted pfx(:,1:npfx)
   implicit none
   integer, intent(in) :: p(:)
   integer lo, hi, mid, cmp
   in_pfx = .false.
   lo = 1 ; hi = npfx
   do while (lo .le. hi)
      mid = (lo+hi)/2
      cmp = cmp_int(pfx(:,mid), p)
      if (cmp .eq. 0) then
         in_pfx = .true. ; return
      elseif (cmp .lt. 0) then
         lo = mid + 1
      else
         hi = mid - 1
      endif
   enddo
   end function in_pfx

   subroutine term_prefixes(r)
!! pfx(1:r-1, 1:npfx): the distinct prefixes iat(1:r-1) of the rank-r terms whose first atom is in the primitive cell
   use svd_stuff
   use params
   use atoms_force_constants
   use ios
   implicit none
   integer, intent(in) :: r
   integer, allocatable :: all(:,:), ordp(:), wp(:)
   integer n, gg, tt, i, width, lo, mid, hi
   if (allocated(pfx)) deallocate(pfx)
   npfx = 0
   if (r .lt. 2) then
      allocate(pfx(1,0)) ; return
   endif
   n = 0
   do gg = 1, map(r)%ngr
      n = n + map(r)%nt(gg)
   enddo
   allocate(all(r-1,max(n,1)))
   n = 0
   do gg = 1, map(r)%ngr
   do tt = 1, map(r)%nt(gg)
      i = map(r)%gr(gg)%iat(1,tt)
      if (i .lt. 1 .or. i .gt. natom_prim_cell) cycle
      if (i .ne. iatomcell0(i)) cycle
      n = n + 1
      all(:,n) = map(r)%gr(gg)%iat(1:r-1,tt)
   enddo
   enddo
   allocate(ordp(n), wp(n))
   do i = 1, n
      ordp(i) = i
   enddo
   width = 1
   do while (width .lt. n)                 ! stable merge sort of the columns of all
      lo = 1
      do while (lo .le. n)
         mid = min(lo+width-1, n) ; hi = min(lo+2*width-1, n)
         if (mid .lt. hi) call merge_p(all, ordp, wp, lo, mid, hi)
         lo = lo + 2*width
      enddo
      width = 2*width
   enddo
   allocate(pfx(r-1,max(n,1)))
   do i = 1, n
      if (npfx .gt. 0) then
         if (cmp_int(pfx(:,npfx), all(:,ordp(i))) .eq. 0) cycle
      endif
      npfx = npfx + 1
      pfx(:,npfx) = all(:,ordp(i))
   enddo
   deallocate(all, ordp, wp)
   end subroutine term_prefixes

   integer function cmp_int(a, b)
   implicit none
   integer, intent(in) :: a(:), b(:)
   integer m
   cmp_int = 0
   do m = 1, size(a)
      if (a(m) .lt. b(m)) then
         cmp_int = -1 ; return
      elseif (a(m) .gt. b(m)) then
         cmp_int = 1 ; return
      endif
   enddo
   end function cmp_int
     subroutine merge_p(all, ordp, wp, lo, mid, hi)
!! one merge step of term_prefixes' stable sort of the columns of all
     implicit none
     integer, intent(in) :: all(:,:), lo, mid, hi
     integer, intent(inout) :: ordp(:), wp(:)
     integer i, j, k
     i = lo ; j = mid+1 ; k = lo
     do while (i .le. mid .and. j .le. hi)
        if (cmp_int(all(:,ordp(i)), all(:,ordp(j))) .le. 0) then
           wp(k) = ordp(i) ; i = i+1
        else
           wp(k) = ordp(j) ; j = j+1
        endif
        k = k+1
     enddo
     do while (i .le. mid) ; wp(k) = ordp(i) ; i = i+1 ; k = k+1 ; enddo
     do while (j .le. hi)  ; wp(k) = ordp(j) ; j = j+1 ; k = k+1 ; enddo
     ordp(lo:hi) = wp(lo:hi)
     end subroutine merge_p
!---------------------------------------------------------------------------
 integer function column_of(rnk, g, ti)
!! column of independent term ti of group g of rank rnk in the fit, 0 if it is not a column:
!! the rank is not in the model, or an FC2 group not kept (beyond the supercell).
!! include_fc=2 (FCs read from file): not a column (0); build_inv_rows puts their terms on the right-hand side.
 use svd_stuff
 use params
 implicit none
 integer, intent(in) :: rnk, g, ti
 integer r
 column_of = 0
 if (include_fc(rnk) .ne. 1) return
 if (rnk .eq. 2) then
    if (map(2)%keep(counteri(2,g,ti)) .ne. 1) return
 endif
 column_of = current(rnk, g, ti)
 do r = 1, rnk-1
    if (include_fc(r) .eq. 1) column_of = column_of + map(r)%nkeptind
 enddo
 end function column_of
!---------------------------------------------------------------------------
 subroutine write_map_dump(fn)
!! the map arrays at full precision, for tests against known force constants (FOCEX_DUMP_MAP=1).
!! Stream file: per included rank: int32 rank, ngr; per group: int32 nt, ntind, columns(ntind)
!! (column_of, 0 = not a column), iat(rank,nt), ixyz(rank,nt); float64 mat(nt,ntind)
!! (column-major). A term t of group g is sum_ti mat(t,ti) * x(column(ti)).
 use svd_stuff
 use params
 implicit none
 character(*), intent(in) :: fn
 integer rnk, g, ti
 open(352, file=fn, access='stream', form='unformatted', status='replace')
 do rnk = 1, maxrank
    if (include_fc(rnk) .ne. 1) cycle
    write(352) int(rnk,4), int(map(rnk)%ngr,4)
    do g = 1, map(rnk)%ngr
       write(352) int(map(rnk)%nt(g),4), int(map(rnk)%ntind(g),4), &
&           (int(column_of(rnk,g,ti),4), ti=1,map(rnk)%ntind(g))
       write(352) int(map(rnk)%gr(g)%iat(1:rnk,1:map(rnk)%nt(g)),4), &
&           int(map(rnk)%gr(g)%ixyz(1:rnk,1:map(rnk)%nt(g)),4)
       write(352) real(map(rnk)%gr(g)%mat(1:map(rnk)%nt(g),1:map(rnk)%ntind(g)),8)
    enddo
 enddo
 close(352)
 end subroutine write_map_dump
!---------------------------------------------------------------------------
 subroutine check_columns
!! the columns of column_of must fill 1..nindepfc
 use svd_stuff
 use params
 use ios
 implicit none
 integer r, n
 n = 0
 do r = 1, maxrank
    if (include_fc(r) .eq. 1) n = n + map(r)%nkeptind
 enddo
 if (n .ne. nindepfc) then
    write(ulog,*)'SET_INVARIANCE_CONSTRAINTS_RANKS: columns of included ranks', n, ' .ne. nindepfc', nindepfc
    write(*,*)'SET_INVARIANCE_CONSTRAINTS_RANKS: columns of included ranks', n, ' .ne. nindepfc', nindepfc
    stop
 endif
 end subroutine check_columns
!---------------------------------------------------------------------------
 subroutine start_contributions
 implicit none
 if (allocated(ckey)) deallocate(ckey, ccol, cval)
 allocate(ckey(keylen,1024), ccol(1024), cval(1024))
 ncon = 0
 end subroutine start_contributions
!---------------------------------------------------------------------------
 subroutine add(key, c, v)
 implicit none
 integer, intent(in) :: key(:), c
 real(r15), intent(in) :: v
 integer, allocatable :: k2(:,:), c2(:)
 real(r15), allocatable :: v2(:)
 integer n
 if (v .eq. 0) return
 n = size(ccol)
 if (ncon .eq. n) then
    allocate(k2(keylen,2*n), c2(2*n), v2(2*n))
    k2(:,1:n) = ckey ; c2(1:n) = ccol ; v2(1:n) = cval
    call move_alloc(k2, ckey) ; call move_alloc(c2, ccol) ; call move_alloc(v2, cval)
 endif
 ncon = ncon + 1
 ckey(:,ncon) = key ; ccol(ncon) = c ; cval(ncon) = v
 end subroutine add
!---------------------------------------------------------------------------
 subroutine sort_keys(ord)
!! ord: permutation putting the keys in lexicographic order (merge sort, stable)
 implicit none
 integer, intent(out) :: ord(:)
 integer, allocatable :: w(:)
 integer i, width, lo, mid, hi
 do i = 1, ncon
    ord(i) = i
 enddo
 allocate(w(ncon))
 width = 1
 do while (width .lt. ncon)
    lo = 1
    do while (lo .le. ncon)
       mid = min(lo+width-1, ncon) ; hi = min(lo+2*width-1, ncon)
       if (mid .lt. hi) call merge_runs(lo, mid, hi)
       lo = lo + 2*width
    enddo
    width = 2*width
 enddo
 deallocate(w)
 contains
   subroutine merge_runs(lo, mid, hi)
   integer, intent(in) :: lo, mid, hi
   integer i, j, k
   i = lo ; j = mid+1 ; k = lo
   do while (i .le. mid .and. j .le. hi)
      if (key_le(ord(i), ord(j))) then
         w(k) = ord(i) ; i = i+1
      else
         w(k) = ord(j) ; j = j+1
      endif
      k = k+1
   enddo
   do while (i .le. mid) ; w(k) = ord(i) ; i = i+1 ; k = k+1 ; enddo
   do while (j .le. hi)  ; w(k) = ord(j) ; j = j+1 ; k = k+1 ; enddo
   ord(lo:hi) = w(lo:hi)
   end subroutine merge_runs
 end subroutine sort_keys
!---------------------------------------------------------------------------
 logical function key_le(i, j)
 implicit none
 integer, intent(in) :: i, j
 integer m
 do m = 1, keylen
    if (ckey(m,i) .lt. ckey(m,j)) then
       key_le = .true. ; return
    elseif (ckey(m,i) .gt. ckey(m,j)) then
       key_le = .false. ; return
    endif
 enddo
 key_le = .true.
 end function key_le

!---------------------------------------------------------------------------
 subroutine merge_given_fcs(uio)
!! include_fc=2: fitted FCs (columns column_of) and read FCs (xfull) into one vector in the full layout (full_col),
!! fcs and sigma (0 for the read ones) reallocated; the read ranks are then marked include_fc=1 and nindepfc,
!! dim_ac set to the full size, so that the output and everything after it work as for a full fit.
 use svd_stuff
 use params
 use given_fcs, only : xfull, nfull, full_col
 implicit none
 integer, intent(in) :: uio
 real(r15), allocatable :: f(:), s(:)
 integer r, g, ti, c, k
 allocate(f(nfull), s(nfull)); f = 0; s = 0
 do r = 1, maxrank
    if (include_fc(r) .eq. 0) cycle
    do g = 1, map(r)%ngr
       do ti = 1, map(r)%ntind(g)
          k = full_col(r, g, ti)
          if (k .eq. 0) cycle
          if (include_fc(r) .eq. 1) then
             c = column_of(r, g, ti)
             f(k) = fcs(c); s(k) = sigma(c)
          else
             f(k) = xfull(k)
          endif
       enddo
    enddo
 enddo
 call move_alloc(f, fcs); call move_alloc(s, sigma)
 do r = 1, maxrank
    if (include_fc(r) .eq. 2) then
       include_fc(r) = 1
       write(uio,*)'MERGE_GIVEN_FCS: rank ',r,' (read) merged with the fitted ranks; marked include_fc=1 from here on'
    endif
 enddo
 nindepfc = nfull; dim_ac = nfull
 end subroutine merge_given_fcs

 end module invariance_ranks
