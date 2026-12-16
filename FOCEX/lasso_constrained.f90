!===============================================================================
! Constrained LASSO for the force constants, followed by a constrained least-squares
! refit on the selected terms, with the L1 weight chosen by cross-validation.
!
!   minimise  1/(2N) ||A x - b||^2 + lam sum_j w_j |x_j|   subject to  C x = d
!
! d = 0 except for rows with a right-hand side (Huang rows of a stressed reference): then
! x = x0 + K y with x0 a particular solution, and z = w*x0 + Q t below (z0 = w*x0).
!
! x are the irreducible force constants themselves (not the kernel coefficients), so
! the L1 term makes the FORCE CONSTANTS sparse while the invariances hold exactly.
! w_j = rms of column j of A (standardisation: the penalty does not depend on the
! units of each rank). The constraint C x = 0 enters as x in range(K), K the kernel
! basis FOCEX builds (get_kernel).
!
! Variables: z = w*x (standardised FCs). range(W K) has the orthonormal basis Q
! (left singular vectors of W K), z = Q t, and the problem becomes
!   minimise  1/2 t^T G t - c^T t + lam ||Q t||_1,   G = At^T At, c = At^T q,
!   At = (A/w) Q / sqrt(N), q = b / sqrt(N).
! Solved by a primal-dual interior-point method (Mehrotra predictor-corrector) on
! the QP form, see ipm_classo, to a duality gap of tol relative. The support S is
! |z_i| > sel_tol max|z|. Interior-point zeros are small but not exact: at small lam
! a few terms that are zero in the exact solution pass this test (against LARS on
! unconstrained problems: 57 kept for 46 at lam = 1e-4 lam_max, no true term lost; the
! dual multipliers separate them only by a factor 2 there, and tol below ~1e-12 is not
! reachable in double precision). The rule errs on the side of keeping terms: a lost
! true term makes the refit collapse, an extra one is fitted to ~0 by it. ADMM (Boyd et
! al., Found. Trends Mach. Learn. 3, 1 (2011)) was tried first: on FOCEX's exact cubic
! model it had not converged after 200000 iterations at 3 of 5 lam; the interior point
! needs 11-16 and agrees with cvxpy/Clarabel to 1e-11 in the objective.
!
! Refit (refit=.true., enforce_inv=3): least squares over x with x_j = 0 off S and
! C x = 0, i.e. t in the null space
! of Q(S^c,:). This removes the shrinkage bias of the LASSO ("relaxed lasso",
! Meinshausen, Comput. Stat. Data Anal. 52, 374 (2007)). On FOCEX's exact cubic
! model the unconstrained selection followed by this refit lost true FCs and the
! refit collapsed (kernel 3); the constrained selection plus refit gave the exact FCs.
!
! lam grid: lam_max = ||Q c||_inf (at and above it t = 0 solves the problem: nu = Q c
! is a feasible dual point), down to epsratio*lam_max, log-spaced (extended by two decades
! at a time, to 1e-8, while the CV minimum is at its end: classo_cv). k-fold cross-
! validation, interleaved rows; the lam of smallest mean held-out error of the
! REFITTED model is chosen, and the final answer is the refit on all rows there.
!
! Uses the external svdcmp (svd_ridge.f90). Validated standalone (scratch lassodev,
! drv_classo) on the exact cubic model dumped from FOCEX: objective = cvxpy/Clarabel
! to 1e-11, refit = numpy least squares to 1e-9, CV + refit returns the exact FCs.
!
! K. Esfarjani, 2026
!===============================================================================
 module lasso_constrained
 implicit none
 private
 public classo_cv, classo_path, ipm_classo, refit_support, classo_setup, null_space_qr, rw_v, mm_eps, &
&        mm_report
 integer, parameter :: dp = kind(1d0)
! rw_v (2026-12-02, reweighted L1): extra column weights, set by lasso_kernel_basis for the reweighted rounds;
! classo_setup multiplies the column rms w by them, so the penalty becomes lam sum_j w_j rw_v_j |x_j|.
! Not allocated = 1 (the standard LASSO).
 real(dp), allocatable :: rw_v(:)
! mm_eps (2026-12-04, enforce_inv=5): allocated = the penalty is lam sum_i sqrt(|z_i| + mm_eps(i)) instead of
! lam sum_i |z_i| (z = standardised FCs w x; mm_eps(i) = standard error of z_i, set by lasso_kernel_basis),
! minimised by majorization-minimization (mm_path). Not allocated = the standard LASSO.
! mm_tol, mm_maxit: MM stops when the objective decreases by less than mm_tol (relative) in one step.
! Counters for the report (mm_report): MM paths, lam points, MM steps, lam points that reached mm_maxit,
! steps where the objective went up (the IPM's own tolerance; the step is then rejected).
 real(dp), allocatable :: mm_eps(:)
 real(dp), parameter :: mm_tol = 1d-9
 integer, parameter :: mm_maxit = 200
 integer :: mm_npath = 0, mm_nlam = 0, mm_nstep = 0, mm_nmax = 0, mm_nup = 0
 real(dp), parameter :: sel_tol = 1d-8, null_tol = 1d-9, refit_cut = 1d-13, w_floor = 1d-8, &
&     eps_min = 1d-8
! progress report (2026-12-02; always on, output only, no effect on the numbers): one line per (fold, lam)
! solve on unit 6 (flushed), one line per interior-point iteration in lasso_progress.dat (unit pg_unit).
! pg_fold: fold of the current path (0 = all rows), pg_done/pg_total: solves done / planned in this grid,
! pg_tsolve: their wall time, pg_t0: start of classo_cv, pg_lmax: lam_max of the grid
! pg_unit: unit of lasso_progress.dat (open: /= 0; newunit numbers are negative)
 integer :: pg_unit = 0, pg_fold = 0, pg_nfold = 0, pg_k = 0, pg_done = 0, pg_total = 0
! pg_nlam: size of the lam grid (progress lines give the index of a lam in it)
 integer :: pg_nlam = 0
 real(dp) :: pg_t0 = 0, pg_tsolve = 0, pg_lmax = 1
 logical :: pg_eta = .false.
! zs_ipm (2026-12-09): scale of the standardised FCs z of the full least-squares fit, max|Q t_full|, set by
! classo_cv_res; ipm_classo starts its slacks there. 0: the old estimate max|c|/<G_jj>, which a single
! direction of the SVD-filter penalty inflates (AlAs LASSO3: one such direction made <G_jj> ~1e7 too large,
! the start lay on the boundary and ~35 iterations of every solve took steps of 0 to 0.002).
 real(dp) :: zs_ipm = 0
! z0_round: a particular solution z0 below z0_round*zs_ipm is round-off of a zero right-hand side (AlAs LASSO3:
! max|z0| = 8.6e-19 with zs_ipm 0.28), and a solution z below it is zero (no support). Before 2026-12-09
! z0 /= 0 skipped the t = 0 answer at lam >= lam_max, and the support test, relative to max|z| = 7e-13, then
! kept 334 round-off entries there.
 real(dp), parameter :: z0_round = 1d-12

 contains
!-------------------------------------------------------------------------------
 real(dp) function wsec()
!! wall-clock seconds, for the progress timing (environment FOCEX_LASSO_TIMING=1)
 integer(8) c, r
 call system_clock(c, r)
 wsec = dble(c)/dble(r)
 end function wsec
!-------------------------------------------------------------------------------
 logical function ldebug()
!! FOCEX_LASSO_DEBUG=1: one line per solve with the size distribution of z (support diagnostics)
 character(len=4) e
 e = ' '
 call get_environment_variable('FOCEX_LASSO_DEBUG', e)
 ldebug = (e(1:1) == '1')
 end function ldebug
!-------------------------------------------------------------------------------
 logical function lgrid_full()
!! FOCEX_LASSO_GRID=full: cross-validation at every lam of the grid and, for the noise test, a scan
!! from lam_max down (the procedure before 2026-12-09); otherwise coarse grid + refinement, bisection
 character(len=8) e
 e = ' '
 call get_environment_variable('FOCEX_LASSO_GRID', e)
 lgrid_full = (e(1:4) == 'full')
 end function lgrid_full
!-------------------------------------------------------------------------------
 logical function lone_se()
!! FOCEX_LASSO_1SE=1: take the one-standard-error lam (the largest lam whose refit CV error is within
!! one standard error of the minimum) instead of the minimum; it is always reported in lasso.dat
 character(len=4) e
 e = ' '
 call get_environment_variable('FOCEX_LASSO_1SE', e)
 lone_se = (e(1:1) == '1')
 end function lone_se
!-------------------------------------------------------------------------------
 logical function ltiming()
 character(len=4) e
 e = ' '
 call get_environment_variable('FOCEX_LASSO_TIMING', e)
 ltiming = (e(1:1) == '1')
 end function ltiming
!-------------------------------------------------------------------------------
 subroutine classo_setup(nrow, ncol, nker, A, b, Kb, nfold, fold, w, Q, Gf, cf, bf, nf, info)
!! column weights w, orthonormal basis Q of range(W Kb), and per-fold Gram data in t:
!! Gf(:,:,f) = sum over rows of fold f of a a^T, a = Q^T (A(i,:)/w)/sqrt(N), etc.
!! info=1 if W Kb is rank deficient (should not happen: Kb has full column rank).
 integer, intent(in) :: nrow, ncol, nker, nfold, fold(nrow)
 real(dp), intent(in) :: A(nrow,ncol), b(nrow), Kb(ncol,nker)
 real(dp), intent(out) :: w(ncol), Q(ncol,nker), Gf(nker,nker,nfold), cf(nker,nfold), bf(nfold)
 integer, intent(out) :: nf(nfold), info
 real(dp), allocatable :: V(:,:), sv(:), row(:)
 real(dp) sn, tq
 integer i, j, f
 info = 0
 sn = sqrt(dble(nrow))
 do j = 1, ncol
    w(j) = sqrt(dot_product(A(:,j), A(:,j)))/sn
 enddo
! floor: columns the snapshots do not see (Ge: 0 and 2e-20 next to genuine ones down to
! 3e-6 of the largest) would make x = (Q t)/w divide round-off by ~1e-20 (Ge: FC2 of 153
! where the SVD has 1e-6)
 if (maxval(w) <= 0) then
    w = 1
 else
    w = max(w, w_floor*maxval(w))
 endif
 if (allocated(rw_v)) then
    if (size(rw_v) == ncol) w = w*rw_v
 endif
 allocate(V(nker,nker), sv(nker), row(nker))
 do j = 1, nker
    Q(:,j) = w*Kb(:,j)
 enddo
 tq = wsec()
 call svdcmp(Q, ncol, nker, sv, V)
 write(*,'(a,f9.2,a)') ' LASSO timing: setup, svd of W Kb ',wsec()-tq,' s' ; flush(6)
 if (minval(sv) <= 1d-12*maxval(sv)) info = 1
 tq = wsec()
 Gf = 0 ; cf = 0 ; bf = 0 ; nf = 0
! per fold f: R = (A(rows of f,:)/w) Q / sqrt(N), Gf = R^T R, cf = R^T b_f / sqrt(N), by blocked matrix
! products in parallel (2026-11-12: the row-by-row loop took 9 min for 7440 rows x 6000 FCs)
 do i = 1, nrow
    nf(fold(i)) = nf(fold(i)) + 1
 enddo
 do f = 1, nfold
    call fold_gram(f)
 enddo
 write(*,'(a,f9.2,a)') ' LASSO timing: setup, fold Gram matrices ',wsec()-tq,' s' ; flush(6)
 deallocate(V, sv, row)
 contains
    subroutine fold_gram(f)
    integer, intent(in) :: f
    real(dp), allocatable :: Af(:,:), R(:,:), Rt(:,:), bv(:)
    integer, parameter :: nb = 64
    integer k, kb, ke, jb, je
    allocate(Af(nf(f),ncol), R(nf(f),nker), bv(nf(f)))
    k = 0
    do i = 1, nrow
       if (fold(i) /= f) cycle
       k = k + 1 ; bv(k) = b(i)
    enddo
!$omp parallel do schedule(static) private(j,k,i)
    do j = 1, ncol
       k = 0
       do i = 1, nrow
          if (fold(i) /= f) cycle
          k = k + 1 ; Af(k,j) = A(i,j)/(w(j)*sn)
       enddo
    enddo
!$omp end parallel do
!$omp parallel do schedule(dynamic) private(kb,ke)
    do kb = 1, nker, nb
       ke = min(kb+nb-1, nker)
       R(:,kb:ke) = matmul(Af, Q(:,kb:ke))
    enddo
!$omp end parallel do
    deallocate(Af)
    allocate(Rt(nker,nf(f))) ; Rt = transpose(R)
!$omp parallel do schedule(dynamic) private(jb,je)
    do jb = 1, nker, nb
       je = min(jb+nb-1, nker)
       Gf(:,jb:je,f) = matmul(Rt, R(:,jb:je))
    enddo
!$omp end parallel do
    cf(:,f) = matmul(bv, R)/sn
    bf(f) = sum(bv**2)/nrow
    deallocate(R, Rt, bv)
    end subroutine fold_gram
 end subroutine classo_setup
!-------------------------------------------------------------------------------
 subroutine ipm_classo(n, nx, G, c, Q, z0, lam, tol, maxit, t, z, gap, nit, conv, lw)
!! primal-dual interior point (Mehrotra predictor-corrector) for
!!   min 1/2 t^T G t - c^T t + lam ||z0 + Q t||_1   (Q: nx x n, orthonormal columns; z0 = 0
!!   unless some invariance rows have a right-hand side, x = x0 + K y)
!! as the QP  min 1/2 t^T G t - c^T t + lam 1^T s,  a = s - Q t >= 0,  b = s + Q t >= 0,
!! multipliers al, be >= 0. KKT: G t - c + Q^T (al - be) = 0, al + be = lam,
!! al a = be b = 0. Newton step reduced to (G + Q^T D Q) dt = rhs, D = 4 A B/(A+B),
!! A = al/a, B = be/b (positive definite: Q has full column rank).
!! Stops when the dual residuals are below tol (relative) and the duality gap
!! al^T a + be^T b <= tol * (|terms of the objective| + ||c||_inf^2/<G_jj>; the second
!! term keeps the scale finite where the solution tends to 0). gap: final relative gap.
!! lw (optional, 2026-12-04, enforce_inv=5): per-term multipliers of lam, penalty lam sum_i lw_i |z_i|
!! (lw_i > 0; the MM steps of mm_path). Absent = 1: the standard LASSO, numbers unchanged.
 integer, intent(in) :: n, nx, maxit
 real(dp), intent(in) :: G(n,n), c(n), Q(nx,n), z0(nx), lam, tol
 real(dp), intent(in), optional :: lw(nx)
 real(dp), intent(out) :: t(n), z(nx), gap
 integer, intent(out) :: nit
 logical, intent(out) :: conv
 real(dp) s(nx), al(nx), be(nx), a(nx), bv(nx), rt(n), rs(nx), ra(nx), rb(nx)
 real(dp) dt(n), ds(nx), da(nx), db(nx), dal(nx), dbe(nx), A1(nx), B1(nx), Dpl(nx), Dm(nx), Dd(nx)
 real(dp) daa(nx), dba(nx), dala(nx), dbea(nx), lv(nx)
 real(dp), allocatable :: M(:,:), L(:,:), Qt(:,:)
 real(dp) mu, mua, sig, st, sca, zs, tr, obj, tip0, tipl, stp, tf0, tfm, tch, pen
 integer it, j
 conv = .false.
 tip0 = wsec() ; tipl = tip0 ; stp = 0 ; tfm = 0 ; tch = 0
! lv = per-term L1 weight (lam, or lam lw_i)
 lv = lam
 if (present(lw)) lv = lam*lw
! |Q c|_i <= lv_i for all i: t = 0 is the solution (nu = Q c is dual feasible); an interior
! point cannot reach that boundary, so return it directly
 if (maxval(abs(z0)) <= z0_round*zs_ipm .and. all(abs(matmul(Q, c)) <= lv)) then
    t = 0 ; z = 0 ; gap = 0 ; nit = 0 ; conv = .true.
    if (pg_unit /= 0) then
       write(pg_unit,'(i5,i5,i5,6es12.4,3f12.2)') pg_fold, pg_k, 0, 0d0, 0d0, 0d0, 0d0, 0d0, lam/pg_lmax, &
&         0d0, 0d0, wsec()-pg_t0
       flush(pg_unit)
    endif
    return
 endif
 allocate(M(n,n), L(n,n), Qt(n,nx))
 Qt = transpose(Q)
 tr = 0
 do j = 1, n ; tr = tr + G(j,j) ; enddo
 if (zs_ipm > 0) then
    zs = zs_ipm
 else
    zs = max(maxval(abs(c))/max(tr/n, tiny(1d0)), tiny(1d0))
 endif
 t = 0 ; s = zs + abs(z0) ; al = lv/2 ; be = lv/2
 conv = .false.
 do it = 1, maxit
    nit = it
    z = z0 + matmul(Q, t) ; a = s - z ; bv = s + z
    rt = matmul(G, t) - c + matmul(al - be, Q)
    rs = lv - al - be
    mu = (dot_product(al, a) + dot_product(be, bv))/(2*nx)
    if (present(lw)) then
       pen = sum(lv*abs(z))
    else
       pen = lam*sum(abs(z))                 ! the standard LASSO's form, bit for bit
    endif
    obj = 0.5d0*dot_product(t, matmul(G, t)) - dot_product(c, t) + pen
    sca = 0.5d0*abs(dot_product(t, matmul(G, t))) + abs(dot_product(c, t)) + pen + maxval(abs(c))*zs
    gap = 2*nx*mu/sca
    if (pg_unit /= 0) then
! fold, lam index, iteration, mu, gap, dual residual / max|c|, al+be residual / lam, step taken to reach
! this iterate, lam/lam_max, s for the last iteration, s since the start of this solve, s since LASSO start
       write(pg_unit,'(i5,i5,i5,6es12.4,3f12.2)') pg_fold, pg_k, it, mu, gap, &
&         maxval(abs(rt))/max(maxval(abs(c)), tiny(1d0)), maxval(abs(rs)/lv), stp, lam/pg_lmax, &
&         wsec()-tipl, wsec()-tip0, wsec()-pg_t0
       flush(pg_unit)
       tipl = wsec()
    endif
! al + be = lv (lam, or lam lw_i) to max(tol, 1e-8) relative: after the gap has converged this residual also ends at a round-off
! level (ZnO cubic model, 0.003 eV/A noise: 1.5e-10 at a gap of 5e-16, then a non-finite step)
    if (maxval(abs(rs)/lv) <= max(tol, 1d-8) .and. gap <= tol) then
       if (maxval(abs(rt)) <= tol*maxval(abs(c))) then
          conv = .true. ; exit
       endif
! 2026-12-09: the stationarity residual rt = G t - c + Q^T (al - be) stops at its round-off level once the
! gap has converged (AlAs LASSO3: gap 2e-11 at iteration 52, rt 1e-8 max|c| from then on; the iterations
! went on until the step turned non-finite and the solve was reported "not converged"). Accept when every
! component is within 100 times its round-off bound eps (|G| |t| + |c| + |Q|^T |al - be|).
       if (all(abs(rt) <= 100*epsilon(1d0)*(matmul(abs(G), abs(t)) + abs(c) + matmul(abs(al - be), abs(Q))))) then
          conv = .true. ; exit
       endif
    endif
    A1 = al/a ; B1 = be/bv ; Dpl = A1 + B1 ; Dm = A1 - B1 ; Dd = 4*A1*B1/Dpl
    tf0 = wsec()
    call form_gqdq(n, nx, G, Q, Qt, Dd, M)     ! M = G + Q^T diag(Dd) Q
    tfm = tfm + wsec() - tf0 ; tf0 = wsec()
    call chol_fac(n, M, 0d0, L)
    tch = tch + wsec() - tf0
! predictor (affine scaling)
    ra = -al*a ; rb = -be*bv
    call newton
    daa = da ; dba = db ; dala = dal ; dbea = dbe
    st = steplen(1d0)
    mua = (dot_product(al + st*dal, a + st*da) + dot_product(be + st*dbe, bv + st*db))/(2*nx)
    sig = (mua/mu)**3
! corrector
    ra = sig*mu - al*a - dala*daa ; rb = sig*mu - be*bv - dbea*dba
    call newton
    st = steplen(0.99d0)
! beyond what double precision resolves the step turns non-finite: keep the last iterate
! (AlAs LASSO3, 2026-12-09: gap 1e-16, al+be residual 1e-12 lam, but rt stuck at 2e-10..1e-8 max|c|: the
! accuracy of the Cholesky solve of M, whose Dd grows as 1/mu, not of evaluating rt). If gap and al+be have
! converged, that iterate is accepted when rt <= 1e-6 max|c|; otherwise it stays "not converged".
    if (.not. (all(abs(dt) <= huge(1d0)) .and. all(abs(ds) <= huge(1d0)) .and. &
&       all(abs(dal) <= huge(1d0)) .and. all(abs(dbe) <= huge(1d0)) .and. st == st)) then
       conv = maxval(abs(rs)) <= max(tol, 1d-8)*lam .and. gap <= tol .and. &
&             maxval(abs(rt)) <= 1d-6*maxval(abs(c))
       exit
    endif
    t = t + st*dt ; s = s + st*ds ; al = al + st*dal ; be = be + st*dbe
    stp = st
 enddo
 z = z0 + matmul(Q, t)
 if (ltiming()) then
    write(*,'(a,i5,a,f8.2,a,f8.2,a,f8.2,a)') ' LASSO timing:   IPM it', nit, ': M = G + Q^T D Q ', tfm, &
&     ' s, Cholesky ', tch, ' s, rest ', wsec() - tip0 - tfm - tch, ' s'
    flush(6)
 endif
 deallocate(M, L, Qt)
 contains
    subroutine newton
    real(dp) e(nx), f(nx), qdt(nx), rhs(n)
    e = ra/a + rb/bv - rs
    f = ra/a - rb/bv - Dm*e/Dpl
    rhs = -rt - matmul(f, Q)
    call chol_sol(n, L, rhs, dt)
    qdt = matmul(Q, dt)
    ds = (e + Dm*qdt)/Dpl
    da = ds - qdt ; db = ds + qdt
    dal = (ra - al*da)/a ; dbe = (rb - be*db)/bv
    end subroutine newton
    real(dp) function steplen(frac)
! largest step <= 1 keeping a, b, al, be positive, times frac
    real(dp), intent(in) :: frac
    real(dp) smax
    smax = 1/frac
    smax = min(smax, mstep(a, da), mstep(bv, db), mstep(al, dal), mstep(be, dbe))
    steplen = min(1d0, frac*smax)
    end function steplen
    real(dp) function mstep(v, dv)
    real(dp), intent(in) :: v(nx), dv(nx)
    integer i
    mstep = huge(1d0)
    do i = 1, nx
       if (dv(i) < 0) mstep = min(mstep, -v(i)/dv(i))
    enddo
    end function mstep
 end subroutine ipm_classo
!-------------------------------------------------------------------------------
 subroutine refit_support(n, nx, G, c, Q, z0, sel, t, pf, Gd)
!! least squares 1/2 t^T G t - c^T t over t with (z0 + Q t)_i = 0 for .not. sel(i):
!! t = tp + N s, N the null space of B = Q(not sel,:), tp = pinv(B) (-z0(not sel)) (0 if z0 = 0);
!! s = pinv(N^T G N) N^T (c - G tp) (cutoff refit_cut relative on the eigenvalues of N^T G N;
!! minimum norm in the rest).
!! Small support (2026-12-09): Q has orthonormal columns (classo_setup), so Q^T Q = I = Q_s^T Q_s + Q_o^T Q_o
!! (s = support rows, o = the others) and every t with Q_o t = 0 obeys t = Q_s^T Q_s t: N lies in
!! range(Q_s^T). With ns = |support| < n: Y = orthonormal basis of range(Q_s^T) (pivoted QR, n x ns),
!! N = Y null(Q_o Y), and tp = Y a + (1 - Y Y^T) Q_o^T g, a = least squares of (Q_o Y) a = g, g = -z0(o)
!! (Q_o^T Q_o is the identity off range(Y) and maps range(Y) into itself). Cost ~ n ns^2 + m n ns instead of
!! ~ n m (n - p) for the pivoted QR of Q_o^T (AlAs, 2046 FCs, kernel 1288: 2-4 s per refit, also at p = 3).
!! FOCEX_LASSO_REFIT=old: always the full QR (test switch).
 integer, intent(in) :: n, nx
 real(dp), intent(in) :: G(n,n), c(n), Q(nx,n), z0(nx)
 logical, intent(in) :: sel(nx)
 real(dp), intent(out) :: t(n)
 real(dp), intent(out), optional :: pf     ! effective free parameters of the refit (noise test): trace of
                                           ! the hat matrix (N^T G N)^+ N^T Gd N, Gd = G of the data alone
                                           ! (G may hold penalties); without Gd the rank of N^T G N
 real(dp), intent(in), optional :: Gd(n,n)
 real(dp), allocatable :: B(:,:), Nb(:,:), Hm(:,:), Vh(:,:), wh(:), hv(:), s(:), tp(:), Hd(:,:)
 integer m, i, j, p
 real(dp) tq0, tq1, tr0, tr1, tr2
 character(len=4) ev_
 m = count(.not. sel)
 tq0 = wsec() ; tq1 = tq0
 t = 0
 allocate(tp(n)) ; tp = 0
 ev_ = ' '
 call get_environment_variable('FOCEX_LASSO_REFIT', ev_)
 if (m > 0 .and. nx - m < n .and. ev_(1:3) /= 'old') then
    allocate(Nb(n,n))
    call small_support(p)
    tq1 = wsec()
    if (p == 0) then ; t = tp ; if (present(pf)) pf = 0 ; return ; endif
 else
 if (m > 0 .and. any(z0 /= 0)) call shift_part(tp)
 if (m == 0) then
    p = n ; allocate(Nb(n,n)) ; Nb = 0
    do j = 1, n ; Nb(j,j) = 1 ; enddo
 else
! null space of B = Q(not sel,:) by a pivoted Householder QR of B^T (svdcmp did not
! converge on some of these B, Ge example: their singular values cluster at 0 and 1)
    allocate(B(n,m)) ; j = 0
    do i = 1, nx
       if (sel(i)) cycle
       j = j + 1 ; B(:,j) = Q(i,:)
    enddo
    allocate(Nb(n,n))
    call null_space_qr(n, m, B, null_tol, p, Nb)
    tq1 = wsec()
    deallocate(B)
    if (p == 0) then ; t = tp ; if (present(pf)) pf = 0 ; return ; endif
 endif
 endif
 allocate(Hm(p,p), Vh(p,p), wh(p), hv(p), s(p))
 tr0 = wsec()
 call sandwich(n, p, G, Nb(:,1:p), Hm)        ! Hm = N^T G N
 hv = matmul(c - matmul(G, tp), Nb(:,1:p))
 tr1 = wsec()
 call svdcmp(Hm, p, p, wh, Vh)                ! Hm symmetric PSD: H = U W V^T
 tr2 = wsec()
 s = 0
 do j = 1, p
    if (wh(j) <= refit_cut*maxval(wh)) cycle
    s = s + Vh(:,j)*dot_product(Hm(:,j), hv)/wh(j)
 enddo
 t = tp + matmul(Nb(:,1:p), s)
 if (present(pf)) then
    if (present(Gd)) then
       allocate(Hd(p,p))
       call sandwich(n, p, Gd, Nb(:,1:p), Hd)
       call pmatmul(p, p, p, Hd, Vh, Hm)         ! Hm (no longer needed) = Hd V
       pf = 0
       do j = 1, p
          if (wh(j) > refit_cut*maxval(wh)) pf = pf + dot_product(Vh(:,j), Hm(:,j))/wh(j)
       enddo
    else
       pf = count(wh > refit_cut*maxval(wh))
    endif
 endif
 if (ltiming()) then
    write(*,'(a,i6,a,f8.2,a,f8.2,a,f8.2,a)') ' LASSO timing:   refit p',p,': null space ',tq1-tq0, &
&     ' s, N^T G N ',tr1-tr0,' s, svd ',tr2-tr1,' s'
    flush(6)
 endif
 deallocate(Nb, Hm, Vh, wh, hv, s, tp)
 contains
    subroutine shift_part(tq)
! a least-squares tq of Q(i,:) tq = -z0(i), i off the support (any one: two differ by a
! vector of the null space N, which the refit optimises over): ls_pivqr on these rows.
! (An SVD of B B^T, B = Q(off,:)^T, did not converge in 18 of 242 calls on the exact wurtzite
! model: its eigenvalues cluster at 0 and 1.)
    real(dp), intent(out) :: tq(n)
    real(dp), allocatable :: Cm(:,:), g(:)
    integer ii, j
    allocate(Cm(m,n), g(m))
    j = 0
    do ii = 1, nx
       if (sel(ii)) cycle
       j = j + 1 ; Cm(j,:) = Q(ii,:) ; g(j) = -z0(ii)
    enddo
    call ls_pivqr(m, n, Cm, g, null_tol, tq)
    deallocate(Cm, g)
    end subroutine shift_part
    subroutine small_support(pn)
! the small-support route (see the header): Nb(:,1:pn) and tp
    integer, intent(out) :: pn
    real(dp), allocatable :: Bs(:,:), Y(:,:), Qo(:,:), C(:,:), Ct(:,:), Ny(:,:), g(:), h(:), a(:)
    real(dp) c_old, c_new
    integer ii, j, k, ns, ry, py
    ns = nx - m
    allocate(Bs(n,ns), Qo(m,n), g(m))
    j = 0 ; k = 0
    do ii = 1, nx
       if (sel(ii)) then
          j = j + 1 ; Bs(:,j) = Q(ii,:)
       else
          k = k + 1 ; Qo(k,:) = Q(ii,:) ; g(k) = -z0(ii)
       endif
    enddo
    allocate(Y(n,ns))
    call range_space_qr(n, ns, Bs, null_tol, ry, Y)
    deallocate(Bs)
    pn = 0
    if (ry > 0) then
       allocate(C(m,ry), Ct(ry,m), Ny(ry,ry))
       call pmatmul(m, n, ry, Qo, Y(:,1:ry), C)
! rank cut as in the full route: null_tol relative to the largest row of Q_o (C's rows are their
! projections on range(Y))
       c_old = 0 ; c_new = 0
       do k = 1, m
          c_old = max(c_old, sqrt(sum(Qo(k,:)**2))) ; c_new = max(c_new, sqrt(sum(C(k,:)**2)))
       enddo
       if (c_new <= 0) then
          py = ry ; Ny = 0
          do j = 1, ry ; Ny(j,j) = 1 ; enddo
       else
          Ct = transpose(C)
          call null_space_qr(ry, m, Ct, null_tol*c_old/c_new, py, Ny)
       endif
       pn = py
       if (py > 0) call pmatmul(n, ry, py, Y(:,1:ry), Ny(:,1:py), Nb(:,1:py))
    endif
    if (any(g /= 0)) then
! tp = Y a + (1 - Y Y^T) Q_o^T g
       allocate(h(n))
       h = matmul(g, Qo)
       if (ry > 0) then
          h = h - matmul(Y(:,1:ry), matmul(h, Y(:,1:ry)))
          allocate(a(ry))
          call ls_pivqr(m, ry, C, g, null_tol, a)
          tp = h + matmul(Y(:,1:ry), a)
          deallocate(a)
       else
          tp = h
       endif
       deallocate(h)
    endif
    if (allocated(C)) deallocate(C, Ct, Ny)
    deallocate(Y, Qo, g)
    end subroutine small_support
 end subroutine refit_support
!-------------------------------------------------------------------------------
 subroutine classo_path(n, nx, G, c, Q, z0, nlam, lam, tol, maxit, Tl, Tr, nsel, nits, nconv, npf, Gd, kg)
!! constrained LASSO at every lam of the decreasing list (each solve starts afresh) and the refit
!! on each support: Tl(:,k) LASSO, Tr(:,k) refit, nsel(k) = |support|, nits(k)
!! interior-point iterations, nconv = number of lam where it did not converge.
!! kg(k) (optional): index of lam(k) in the full grid of pg_nlam values, for the progress lines.
 integer, intent(in) :: n, nx, nlam, maxit
 real(dp), intent(in) :: G(n,n), c(n), Q(nx,n), z0(nx), lam(nlam), tol
 real(dp), intent(out) :: Tl(n,nlam), Tr(n,nlam)
 integer, intent(out) :: nsel(nlam), nits(nlam), nconv
 real(dp), intent(out), optional :: npf(nlam)  ! effective free parameters of each refit (noise test)
 real(dp), intent(in), optional :: Gd(n,n)      ! G of the data alone (for npf)
 integer, intent(in), optional :: kg(nlam)
 real(dp) t(n), z(nx), gap
 logical sel(nx), selold(nx), conv
 integer k, kk, nl
 real(dp) pk, t0, t1, t2
 logical tim
 if (allocated(mm_eps)) then                 ! enforce_inv=5: sqrt penalty by majorization-minimization
    if (present(Gd)) then
       call mm_path(n, nx, G, c, Q, z0, nlam, lam, tol, maxit, Tl, Tr, nsel, nits, nconv, npf, Gd)
    else
       call mm_path(n, nx, G, c, Q, z0, nlam, lam, tol, maxit, Tl, Tr, nsel, nits, nconv)
    endif
    return
 endif
 tim = ltiming()
 nconv = 0 ; selold = .false. ; pk = 0
 nl = nlam
 if (present(kg)) nl = max(pg_nlam, nlam)
 do k = 1, nlam
    kk = k
    if (present(kg)) kk = kg(k)
    t0 = wsec() ; pg_k = kk
    call ipm_classo(n, nx, G, c, Q, z0, lam(k), tol, maxit, t, z, gap, nits(k), conv)
    t1 = wsec()
    if (.not. conv) then
       nconv = nconv + 1
       write(*,'(a,i4,a,es10.3,a,es10.3,a,es10.3)') ' WARNING: constrained LASSO: no convergence at lam', kk, &
&         ' lam/||Qc||', lam(k)/maxval(abs(matmul(Q, c))), ' gap', gap, ' |t|', maxval(abs(t))
    endif
    Tl(:,k) = t
    sel = abs(z) > sel_tol*maxval(abs(z)) ; nsel(k) = count(sel)
    if (maxval(abs(z)) <= z0_round*zs_ipm) then           ! zero to round-off: no support
       sel = .false. ; nsel(k) = 0
    endif
    if (ldebug()) write(*,'(a,i3,a,i4,a,es10.3,a,es10.3,a,es10.3,a,4i6,a,i4)') ' LASSO debug: fold', pg_fold, ' lam', k, &
&      ' max|z0|', maxval(abs(z0)), ' max|z|', maxval(abs(z)), ' zs', zs_ipm, &
&      '  #|z|>1e-8,1e-6,1e-4,1e-2 max', count(abs(z) > 1d-8*maxval(abs(z))), count(abs(z) > 1d-6*maxval(abs(z))), &
&      count(abs(z) > 1d-4*maxval(abs(z))), count(abs(z) > 1d-2*maxval(abs(z))), ' it', nits(k)
    if (k > 1 .and. all(sel .eqv. selold)) then
       Tr(:,k) = Tr(:,k-1)
    elseif (nsel(k) == 0 .and. maxval(abs(z0)) <= z0_round*zs_ipm) then
       Tr(:,k) = 0 ; pk = 0
    else
       if (present(Gd)) then
          call refit_support(n, nx, G, c, Q, z0, sel, Tr(:,k), pk, Gd)
       else
          call refit_support(n, nx, G, c, Q, z0, sel, Tr(:,k), pk)
       endif
    endif
    if (present(npf)) npf(k) = pk
    selold = sel
    t2 = wsec()
    call progress_line(kk, nl, lam(k), nits(k), gap, conv, nsel(k), t1-t0, t2-t1)
    if (tim) then
       write(*,'(a,i4,a,i5,a,f9.2,a,i6,a,f9.2,a)') ' LASSO timing: lam',kk,'  IPM it',nits(k),' ',t1-t0, &
&         ' s; selected',nsel(k),'  refit ',t2-t1,' s'
       flush(6)
    endif
 enddo
 end subroutine classo_path
!-------------------------------------------------------------------------------
 subroutine mm_path(n, nx, G, c, Q, z0, nlam, lam, tol, maxit, Tl, Tr, nsel, nits, nconv, npf, Gd)
!! enforce_inv=5 (2026-12-04, user): the penalized fit
!!     F(t) = 1/2 t^T G t - c^T t + lam sum_i sqrt(|z_i| + e_i),   z = z0 + Q t,  e = mm_eps
!! at every lam of the grid, by majorization-minimization. sqrt is concave in |z|, so its tangent at the
!! current z^(m),  sqrt(|z|+e) <= sqrt(|z^(m)|+e) + (|z| - |z^(m)|) v,  v_i = 1/(2 sqrt(|z^(m)_i|+e_i)),
!! is an upper bound equal to it at z^(m). Minimising the bound is the weighted constrained LASSO
!! (ipm_classo with lw = v; convex, exact zeros), so F(t^(m+1)) <= F(t^(m)): F decreases monotonically and
!! the iteration stops at a stationary point of F when it decreases by < mm_tol relative. lam, e and the
!! scale of the weights stay fixed during the iteration (no renormalisation: that would change F).
!! F is not convex, so the result depends on the start: the path goes from the smallest lam (start: the
!! least-squares fit on these rows, every term in) to the largest, each lam starting from the previous
!! solution. Terms are only switched off along the path, never trapped at 0 by the infinite slope of
!! sqrt(|z|+e) at small e (a path from t = 0 would keep every term at 0).
!! Arguments as classo_path:
!!   n, nx       in   sizes of t (kernel directions) and z (FCs)
!!   G(n,n), c(n) in  quadratic and linear term of the data part (training rows; filter/L2 penalties included)
!!   Q(nx,n), z0(nx) in  z = z0 + Q t
!!   nlam, lam(nlam) in  the lam grid, DEcreasing (as classo_path); traversed from lam(nlam) up to lam(1)
!!   tol, maxit  in   interior-point tolerance and iteration limit (each MM step)
!!   Tl(n,nlam)  out  MM solution at each lam;  Tr(n,nlam) out  least-squares refit on its support
!!   nsel(nlam)  out  support size |z_i| > sel_tol max|z|;  nits(nlam) out  IPM iterations summed over MM steps
!!   nconv       out  number of lam where some IPM solve did not converge
!!   npf, Gd     optional, as classo_path (effective free parameters of the refits, noise test)
!! Side effects: counters mm_n* (mm_report), progress lines on unit 6.
 integer, intent(in) :: n, nx, nlam, maxit
 real(dp), intent(in) :: G(n,n), c(n), Q(nx,n), z0(nx), lam(nlam), tol
 real(dp), intent(out) :: Tl(n,nlam), Tr(n,nlam)
 integer, intent(out) :: nsel(nlam), nits(nlam), nconv
 real(dp), intent(out), optional :: npf(nlam)
 real(dp), intent(in), optional :: Gd(n,n)
 real(dp) t(n), tn(n), z(nx), zn(nx), v(nx), gap, fo, fn, pk, t0, t1, t2, sc
 logical sel(nx), selold(nx), selall(nx), conv, bad
 integer k, kprev, it, nit
 nconv = 0 ; selold = .false. ; pk = 0 ; kprev = 0
 mm_npath = mm_npath + 1
! start: least-squares fit on these rows (all terms; G holds the SVD filter penalty, so the
! unresolved directions are damped as in svd_set)
 selall = .true.
 call refit_support(n, nx, G, c, Q, z0, selall, t)
 do k = nlam, 1, -1
    t0 = wsec() ; pg_k = k ; nits(k) = 0 ; bad = .false.
    mm_nlam = mm_nlam + 1
    fo = fmm(t, lam(k))
    do it = 1, mm_maxit
       z = z0 + matmul(Q, t)
       v = 0.5d0/sqrt(abs(z) + mm_eps)
       call ipm_classo(n, nx, G, c, Q, z0, lam(k), tol, maxit, tn, zn, gap, nit, conv, v)
       nits(k) = nits(k) + nit ; mm_nstep = mm_nstep + 1
       if (.not. conv) bad = .true.
       fn = fmm(tn, lam(k))
       sc = abs(fn) + abs(fo) + tiny(1d0)
       if (fn > fo + 1d-12*sc) then           ! the bound was not minimised accurately enough: keep t
          mm_nup = mm_nup + 1
          exit
       endif
       t = tn
       if (fo - fn <= mm_tol*sc) exit
       fo = fn
    enddo
    if (it > mm_maxit) mm_nmax = mm_nmax + 1
    if (bad) nconv = nconv + 1
    t1 = wsec()
    Tl(:,k) = t
    z = z0 + matmul(Q, t)
    sel = abs(z) > sel_tol*maxval(abs(z)) ; nsel(k) = count(sel)
    if (kprev > 0 .and. all(sel .eqv. selold)) then
       Tr(:,k) = Tr(:,kprev)
    elseif (nsel(k) == 0 .and. all(z0 == 0)) then
       Tr(:,k) = 0 ; pk = 0
    else
       if (present(Gd)) then
          call refit_support(n, nx, G, c, Q, z0, sel, Tr(:,k), pk, Gd)
       else
          call refit_support(n, nx, G, c, Q, z0, sel, Tr(:,k), pk)
       endif
    endif
    if (present(npf)) npf(k) = pk
    selold = sel ; kprev = k
    t2 = wsec()
    call progress_line(k, nlam, lam(k), nits(k), gap, .not. bad, nsel(k), t1-t0, t2-t1)
    write(*,'(a,i4,a,i4,a,es14.6)') ' LASSO MM: lam', k, '  MM steps', min(it, mm_maxit), '  objective', fmm(t, lam(k))
    flush(6)
 enddo
 contains
    real(dp) function fmm(tt, lm)
!! the MM objective F(tt) at lam = lm (see above)
    real(dp), intent(in) :: tt(n), lm
    real(dp) zz(nx)
    zz = z0 + matmul(Q, tt)
    fmm = 0.5d0*dot_product(tt, matmul(G, tt)) - dot_product(c, tt) + lm*sum(sqrt(abs(zz) + mm_eps))
    end function fmm
 end subroutine mm_path
!-------------------------------------------------------------------------------
 subroutine mm_report(uout)
!! enforce_inv=5: one line with the MM counters (paths, lam points, MM steps, lam points that hit
!! mm_maxit, rejected steps where F rose) on unit 6 and, if uout > 0, on unit uout (with a leading '#');
!! then resets them.
!!   uout  in  extra unit to write to (lasso.dat); <= 0: screen only
 integer, intent(in) :: uout
 character(len=200) line
 write(line,'(a,i4,a,i6,a,i8,a,f7.2,a,i5,a,i5)') ' LASSO MM: paths', mm_npath, '  lam points', mm_nlam, &
&   '  MM steps', mm_nstep, ' (mean', dble(mm_nstep)/max(mm_nlam,1), ')  at mm_maxit', mm_nmax, &
&   '  objective rose (step rejected)', mm_nup
 write(*,'(a)') trim(line) ; flush(6)
 if (uout > 0) write(uout,'(a,a)') '#', trim(line)
 mm_npath = 0 ; mm_nlam = 0 ; mm_nstep = 0 ; mm_nmax = 0 ; mm_nup = 0
 end subroutine mm_report
!-------------------------------------------------------------------------------
 subroutine progress_line(k, nlam, lamk, nit, gap, conv, nsel, tipm, tref)
!! one line per (fold, lam) solve on unit 6 (flushed), with the running estimate of the time left in
!! this grid (mean time per solve so far x solves left); after the first solve that needed the interior
!! point, one line with that estimate for the whole grid
 integer, intent(in) :: k, nlam, nit, nsel
 real(dp), intent(in) :: lamk, gap, tipm, tref
 logical, intent(in) :: conv
 character(len=12) fl
 real(dp) left
 pg_done = pg_done + 1 ; pg_tsolve = pg_tsolve + tipm + tref
 left = pg_tsolve/pg_done*max(pg_total - pg_done, 0)
 if (pg_fold > 0) then
    write(fl,'(a,i2,a,i2)') 'fold', pg_fold, '/', pg_nfold
 else
    fl = 'all rows'
 endif
 write(*,'(a,a,a,i4,a,i4,a,es9.2,a,i4,a,es9.2,a,l1,a,i6,a,f10.2,a,f9.2,a,f10.1,a,f9.2,a)') ' LASSO ', fl, &
&    ' lam', k, '/', nlam, ' lam/lam_max', lamk/pg_lmax, '  IPM it', nit, ' gap', gap, ' conv ', conv, &
&    '  support', nsel, '  IPM', tipm, ' s  refit', tref, ' s  elapsed', wsec()-pg_t0, ' s  left ~', left/3600, ' h'
 flush(6)
 if (.not. pg_eta .and. nit > 0) then
    pg_eta = .true.
    write(*,'(a,f10.2,a,i6,a,f10.2,a)') ' LASSO progress: estimate ', tipm + tref, ' s per solve x', &
&      pg_total - pg_done, ' solves left = ', (tipm + tref)*(pg_total - pg_done)/3600, &
&      ' h (smaller lam usually need more IPM iterations; a grid extension adds a new pass)'
    flush(6)
 endif
 end subroutine progress_line
!-------------------------------------------------------------------------------
 subroutine classo_cv_res(nrow, ncol, nker, A, b, Kb, x0, nfold, nlam, epsratio, tol, maxit, refit, &
&                     x, lam_best, nsel_best, info, uio, rule, colrank, l2fac, sv, svdcut)
!! the whole procedure. refit: x = refit on all rows at the lam of smallest refit CV
!! error; otherwise x = the constrained LASSO solution at the lam of smallest LASSO CV error.
!! info: 0 ok, 1 W Kb rank deficient, 2 the interior point did not converge somewhere (see log),
!! 3 CV minimum at the smallest lam of the grid. Table written to unit uio (if > 0).
!! lam search (2026-12-09, user): the CV error is computed on every 4th lam of the nlam-point grid (and
!! the last), then on the grid points between the evaluated neighbours of that minimum; the all-rows fit
!! only at the lam chosen. Rule 1 bisects on the all-rows path (CV only if no lam passes). Without
!! FOCEX_LASSO_1SE=1 the choice is the minimum among the evaluated lam, as before; the one-standard-error
!! lam is reported. FOCEX_LASSO_GRID=full: every lam of the grid (the procedure before).
!! rule (2026-11-06, user): 0 = the lam of smallest CV error (as before); 1 = noise test: the largest lam
!! whose refit on all rows is consistent with the force noise, i.e. dropping dp = p_full - p(lam) free
!! parameters raises the residual by no more than chi^2_dp allows, RSS(lam) - RSS_full <= s^2 (dp +
!! 2 sqrt(2 dp)) (mean + 2 standard deviations of chi^2_dp), s^2 = RSS_full/(N - p_full) from the
!! constrained least-squares fit on all resolved parameters. With exact forces s = 0: only refits
!! that reproduce the full fit pass. info 3 with rule 1: no lam of the grid passes.
!! l2fac > 0 (default.params line 7; 2026-11-06, user): adds the L2 (ridge) term of a Gaussian prior,
!! (s^2/N) sum_j x_j^2 / (2 tau_r(j)^2), tau_r = l2fac * rms of the rank-r FCs of the full least-squares
!! fit, s^2 its residual variance (lam_2 = s^2/tau^2: Bayesian MAP with noise s and prior width tau).
!! It enters the LASSO, the refits and the CV training fits; the residuals (CV errors, noise test) are
!! those of the forces alone. colrank(j): rank of FC j.
 integer, intent(in) :: nrow, ncol, nker, nfold, nlam, maxit, uio, rule, colrank(ncol)
 real(dp), intent(in) :: l2fac
!! gfil(k) (2026-11-06, user): the penalty of the SVD filter of svbksb on the k-th column of Kb (a right
!! singular direction of A Kb, singular value s_k): g_k = s_k^2 (sqrt(1+(s_c/s_k)^6) - 1), so that
!! without the L1 term the fit is exactly svd_set's, x_k = s_k^2/sqrt(s_k^6+s_c^6) (u_k.b). It replaces
!! the hard cut s_k > svdcut s_max of before and enters the LASSO, the refits and the CV training fits.
 real(dp), intent(in) :: sv(nker), svdcut     ! singular values of A Kb (Kb's columns), reference cut
!! The filter scale: gap_cut on svdcut; then, as in svd_set, if the full fit's measured relative noise
!! eps^2 = RSS/|b|^2 exceeds 100 svdcut, it is rebuilt with the cut eps^2 (only raised).
 real(dp) gfil(nker), cr, cr2, sc, eps2, rss0, p0, dpk, t0(nker)
 integer mv, mv2
 real(dp), intent(in) :: A(nrow,ncol), b(nrow), Kb(ncol,nker), x0(ncol), epsratio, tol
 logical, intent(in) :: refit
 real(dp), intent(out) :: x(ncol), lam_best
 integer, intent(out) :: nsel_best, info
 real(dp), allocatable :: z0(:), w(:), Q(:,:), Gf(:,:,:), cf(:,:), G(:,:), c(:), Tl(:,:), Tr(:,:), &
&     lam(:), el(:,:), er(:,:), mr(:), sr(:), ml(:)
 real(dp) bf(nfold), bt, lmax, rssf, s2, dp_, rssk(nlam), tfull(nker), xls(ncol), tau(8), dpen(ncol), pfull, npf(nlam), tw0
 real(dp), allocatable :: Gp(:,:), cp(:), P(:,:), cpz(:), Bm(:,:), Vb(:,:), sb(:), Mi(:,:)
 integer fold(nrow), nf(nfold), nsel(nlam), nits(nlam), nconv, i, k, f, ibest, inf0, knoise
! lam search: ev(k) CV done at lam(k), ar(k) all-rows fit done; klist the lam indices of one pass
 logical full, use1se, ev(nlam), ar(nlam)
 integer kstep, nc, klist(nlam), klo, khi, k1se, kprev, knext, nr, kmin
 character(len=110) line
 logical selall(ncol)
 allocate(w(ncol), Q(ncol,nker), Gf(nker,nker,nfold), cf(nker,nfold), G(nker,nker), c(nker), &
&     Tl(nker,nlam), Tr(nker,nlam), lam(nlam), el(nlam,nfold), er(nlam,nfold), mr(nlam), &
&     sr(nlam), ml(nlam))
 do i = 1, nrow
    fold(i) = mod(i-1, nfold) + 1
 enddo
 tw0 = wsec()
 call classo_setup(nrow, ncol, nker, A, b - matmul(A, x0), Kb, nfold, fold, w, Q, Gf, cf, bf, nf, inf0)
 write(*,'(a,f9.2,a)') ' LASSO timing: setup ',wsec()-tw0,' s' ; flush(6)
 info = inf0
 allocate(z0(ncol)) ; z0 = w*x0
 G = sum(Gf, 3) ; c = sum(cf, 2) ; bt = sum(bf)
! full constrained least-squares fit on all resolved parameters: noise s^2 (noise test, L2 term)
 allocate(Gp(nker,nker), cp(nker), P(nker,nker), cpz(nker))
! SVD filter as a penalty: x - x0 = Kb y, W Kb y = Q t, so y = B^-1 t with B = Q^T W Kb; the penalty
! (1/2N) sum_k g_k y_k^2 is 1/2 t^T P t with P = B^-T diag(g) B^-1 / N
 allocate(Bm(nker,nker), Vb(nker,nker), sb(nker), Mi(nker,nker))
 do k = 1, nker
    Bm(:,k) = matmul(w*Kb(:,k), Q)
 enddo
 tw0 = wsec()
 call svdcmp(Bm, nker, nker, sb, Vb)                ! Bm = U S V^T on return: U
 write(*,'(a,f9.2,a)') ' LASSO timing: svd of B ',wsec()-tw0,' s' ; flush(6)
 do k = 1, nker
    Mi(:,k) = Vb(:,k)/sb(k)
 enddo
 Mi = matmul(Mi, transpose(Bm))                     ! B^-1 = V S^-1 U^T
 call gap_cut(nker, sv, svdcut, cr, mv)
 if (mv == 1) write(*,'(a,es9.2,a,es9.2)') ' LASSO: singular values next to the cut ', svdcut, &
&    '; filter scale moved to the gap at ', cr
 if (mv == 1 .and. uio > 0) write(uio,'(a,es9.2,a,es9.2)') '# singular values next to the cut ', svdcut, &
&    '; filter scale moved to the gap at ', cr
 call filter_penalty(cr)
 cpz = 0
! full fit on all directions (= svd_set's filtered least squares): noise s^2 with its effective
! number of free parameters (noise test, L2 term)
 selall = .true.
 tw0 = wsec()
 call refit_support(nker, ncol, G + P, c, Q, z0, selall, tfull, pfull, G)
 write(*,'(a,f9.2,a)') ' LASSO timing: full refit ',wsec()-tw0,' s' ; flush(6)
 rssf = rssof(tfull)
! measured relative noise (as svd_set): raise the filter cut if line 2's guess was too small
 eps2 = rssf/max(nrow*bt, tiny(1d0))
 if (eps2 > 100*svdcut .and. eps2 > cr) then
    call gap_cut(nker, sv, eps2, cr2, mv2)
    write(*,'(a,es9.2,a,es9.2,a,es9.2)') ' LASSO: measured relative noise ', sqrt(eps2), ' (line 2 gave ', &
&       sqrt(svdcut), '): filter cut ', cr2
    if (uio > 0) write(uio,'(a,es9.2,a,es9.2)') '# measured relative noise ', sqrt(eps2), '; filter cut ', cr2
    if (cr2 > cr) then
! kept only if it passes the noise test (as svd_set): the residual may rise by s^2 (dp + 2 sqrt(2 dp))
       rss0 = rssf ; p0 = pfull ; t0 = tfull
       call filter_penalty(cr2)
       call refit_support(nker, ncol, G + P, c, Q, z0, selall, tfull, pfull, G)
       rssf = rssof(tfull)
       dpk = max(p0 - pfull, 0d0)
       if (rssf - rss0 <= rss0/max(nrow - p0, 1d0)*(dpk + 2*sqrt(2*dpk)) + 1d-13*nrow*bt) then
          cr = cr2
       else
          write(*,'(a,f10.2,a)') ' LASSO: filter refit rejected (dropping', dpk, &
&            ' parameters raised the residual beyond the noise: model error); cut unchanged'
          if (uio > 0) write(uio,'(a)') '# filter refit rejected by the noise test; cut unchanged'
          call filter_penalty(cr)
          tfull = t0 ; rssf = rss0 ; pfull = p0
       endif
    endif
 endif
 deallocate(Bm, Vb, sb, Mi)
 s2 = rssf/max(nrow - pfull, 1d0)
 zs_ipm = maxval(abs(matmul(Q, tfull)))         ! start scale of the interior point (see zs_ipm)
 if (l2fac > 0) then
    xls = (z0 + matmul(Q, tfull))/w
    tau = 0
    do k = 1, 8
       if (count(colrank == k) > 0) tau(k) = l2fac*sqrt(sum(xls**2, mask=colrank == k)/count(colrank == k))
    enddo
! penalty (s^2/N) sum x_j^2/(2 tau_j^2) with x = z/w, z = z0 + Q t: in t, 1/2 t^T P t + cpz^T t + const
    do i = 1, ncol
       dpen(i) = 0
       if (tau(colrank(i)) > 0) dpen(i) = s2/nrow/(w(i)*tau(colrank(i)))**2
    enddo
    do k = 1, nker
       P(:,k) = P(:,k) + matmul(dpen*Q(:,k), Q)
    enddo
    cpz = matmul(dpen*z0, Q)
    if (uio > 0) write(uio,'(a,es12.4,a,8es11.3)') '# L2 term: s^2', s2, '  tau(rank 1..8)', tau
 endif
 Gp = G + P ; cp = c - cpz
 lmax = maxval(abs(matmul(Q, cp)))   ! cp = c with the L2 term (= c without it)
! enforce_inv=5: the grid's top = lam_max of the weighted LASSO with the MM weights at the least-squares
! fit (v_i = 1/(2 sqrt(|z_i| + e_i))), the largest lam at which the first MM step can still keep a term
 if (allocated(mm_eps)) lmax = maxval(abs(matmul(Q, cp))*2*sqrt(abs(z0 + matmul(Q, tfull)) + mm_eps))
 do k = 1, nlam
    lam(k) = lmax*exp(log(epsratio)*dble(k-1)/dble(max(nlam-1,1)))
 enddo
 if (uio > 0) write(uio,'(a,i7,a,i6,a,i6,a,es12.4)') '# constrained LASSO: rows', nrow, &
&    '  FCs', ncol, '  kernel', nker, '  lam_max', lmax
 pg_lmax = lmax ; pg_nfold = nfold ; pg_done = 0 ; pg_tsolve = 0 ; pg_eta = .false. ; pg_nlam = nlam
! lam search (2026-12-09, user): the CV error is evaluated on every kstep-th lam of the grid (and the last),
! then on the grid points between the coarse neighbours of the coarse minimum; the noise test (rule 1)
! by bisection on the all-rows path. FOCEX_LASSO_GRID=full: every lam, as before.
 full = lgrid_full() ; use1se = lone_se()
! enforce_inv=5: the MM path depends on where it starts, so the folds and all rows take every lam of the grid, in order
 if (allocated(mm_eps)) full = .true.
 kstep = 4
 if (full) kstep = 1
 ev = .false. ; ar = .false. ; nsel = 0 ; nits = 0 ; el = 0 ; er = 0 ; ml = 0 ; mr = 0 ; sr = 0
 rssk = 0 ; npf = 0
 nc = 0
 do k = 1, nlam, kstep
    nc = nc + 1 ; klist(nc) = k
 enddo
 if (klist(nc) /= nlam) then ; nc = nc + 1 ; klist(nc) = nlam ; endif
 if (rule == 1) then
    pg_total = nlam
    if (.not. full) pg_total = 2 + ceiling(log(dble(nlam))/log(2d0))
 else
    pg_total = nfold*(nc + 2*kstep) + 1
 endif
 write(*,'(a,i7,a,i6,a,i6,a,i3,a,i4,a,es9.2,a,i6,a,f10.1,a)') ' LASSO progress: rows', nrow, ' FCs', ncol, &
&    ' kernel', nker, '; folds', nfold, ' x lam', nlam, ' down to', epsratio, ' lam_max; about', pg_total, &
&    ' solves; setup done at', wsec()-pg_t0, ' s'
 flush(6)
 knoise = 0
 if (rule == 1) then
! noise test on the all-rows path: the largest lam whose refit passes. RSS(lam) and the number of free
! parameters both fall as lam falls; the test is taken to switch once from fail to pass (bisection)
    if (full) then
       do k = 1, nlam
          call allrows(k)
          if (passes(k)) then ; knoise = k ; exit ; endif
       enddo
    else
       call allrows(nlam)
       if (passes(nlam)) then
          call allrows(1)
          if (passes(1)) then
             knoise = 1
          else
             klo = 1 ; khi = nlam
             do while (khi - klo > 1)
                k = (klo + khi)/2
                call allrows(k)
                if (passes(k)) then ; khi = k ; else ; klo = k ; endif
             enddo
             knoise = khi
          endif
       endif
    endif
    if (uio > 0) write(uio,'(a,es12.4,a,f10.2,a,es12.4,a,i4)') '# noise test: RSS_full', rssf, '  p_full', pfull, &
&       '  s^2', s2, '  first passing k', knoise
 endif
 ibest = 1 ; k1se = 1
 if (rule /= 1 .or. knoise == 0) then
    if (rule == 1) pg_total = pg_done + nfold*(nc + 2*kstep) + 1
    call cv_points(nc, klist(1:nc), 'coarse')
    ibest = best_ev()
    if (.not. full) then
! refinement between the evaluated neighbours of the coarse minimum
       kprev = ibest ; knext = ibest
       do k = ibest - 1, 1, -1
          if (ev(k)) then ; kprev = k ; exit ; endif
       enddo
       do k = ibest + 1, nlam
          if (ev(k)) then ; knext = k ; exit ; endif
       enddo
       nr = 0
       do k = kprev + 1, knext - 1
          if (.not. ev(k)) then ; nr = nr + 1 ; klist(nr) = k ; endif
       enddo
       if (nr > 0) call cv_points(nr, klist(1:nr), 'refine')
       ibest = best_ev()
    endif
! one-standard-error lam: the largest lam whose refit CV error is within one standard error of the minimum
    k1se = first_1se()
    if (use1se .and. .not. full) then
! resolve the crossing: grid points between the last evaluated lam above it (fails) and it
       kprev = k1se
       do k = k1se - 1, 1, -1
          if (ev(k)) then ; kprev = k ; exit ; endif
       enddo
       nr = 0
       do k = kprev + 1, k1se - 1
          if (.not. ev(k)) then ; nr = nr + 1 ; klist(nr) = k ; endif
       enddo
       if (nr > 0) call cv_points(nr, klist(1:nr), '1-SE  ')
       k1se = first_1se()
    endif
 endif
 kmin = ibest
 if (rule == 1) then
    if (knoise == 0) then
       info = max(info, 3)                     ! extend the grid (classo_cv); keep the CV choice meanwhile
    else
       ibest = knoise
    endif
 else
    if (ibest == nlam) info = max(info, 3)
    if (use1se) ibest = k1se
 endif
 lam_best = lam(ibest)
 write(*,'(a,i4,a,es10.3,a,f10.1,a)') ' LASSO progress: lam chosen, k', ibest, ' lam/lam_max', lam(ibest)/lmax, &
&    '; all-rows fit at', wsec()-pg_t0, ' s'
 flush(6)
 if (rule /= 1 .and. allocated(mm_eps)) then
! enforce_inv=5: the MM path depends on where it starts, so all rows take the same whole grid as the folds
    pg_fold = 0 ; pg_total = pg_done + nlam
    call classo_path(nker, ncol, Gp, cp, Q, z0, nlam, lam, tol, maxit, Tl, Tr, nsel, nits, nconv)
    if (nconv > 0) info = max(info, 2)
    do k = 1, nlam
       rssk(k) = rssof(Tr(:,k))
    enddo
    ar = .true.
 elseif (full .and. rule /= 1) then
    do k = 1, ibest
       if (.not. ar(k)) call allrows(k)
    enddo
 elseif (.not. ar(ibest)) then
    call allrows(ibest)
 endif
 nsel_best = nsel(ibest)
 if (refit) then
    x = x0 + matmul(Q, Tr(:,ibest))/w
 else
    x = x0 + matmul(Q, Tl(:,ibest))/w
 endif
 if (allocated(mm_eps)) call mm_report(uio)
 if (uio > 0) then
    write(uio,'(a)') '#   k        lam/lam_max  CV err LASSO   CV err refit   std err   (all rows:) selected  IPM it' &
&                    //'  [rule 1: RSS refit - RSS_full, free parameters]'
    write(uio,'(a)') '# only the lam evaluated are listed: CV on a coarse grid + refinement (FOCEX_LASSO_GRID=full:' &
&                    //' every lam); all-rows columns only where that fit was done'
    do k = 1, nlam
       if (.not. (ev(k) .or. ar(k))) cycle
       line = ' '
       write(line(1:21),'(i5,es16.6)') k, lam(k)/lmax
       if (ev(k)) then
          write(line(22:66),'(3es15.6)') ml(k), mr(k), sr(k)
       else
          line(22:66) = '         (no CV)'
       endif
       if (ar(k)) write(line(67:85),'(i10,i9)') nsel(k), nits(k)
       if (ar(k) .and. rule == 1) write(line(86:110),'(es15.6,f10.2)') rssk(k) - rssf, npf(k)
       write(uio,'(a)') trim(line)
    enddo
    if (rule /= 1 .or. knoise == 0) write(uio,'(a,i4,a,es12.4,a,i4,a,es12.4,a,l1)') '# CV minimum k', kmin, &
&       '  lam/lam_max', lam(kmin)/lmax, '   one-standard-error k', k1se, '  lam/lam_max', lam(k1se)/lmax, &
&       '  (FOCEX_LASSO_1SE=1 takes it) ', use1se
    write(uio,'(a,i4,a,es12.4,a,i6,a,i2,a,l1,a,i2)') '# selected k', ibest, '  lam/lam_max', lam_best/lmax, &
&       '  FCs kept', nsel_best, '  info', info, '  refit ', refit, '  rule', rule
 endif
 deallocate(z0, w, Q, Gf, cf, G, c, Tl, Tr, lam, el, er, mr, sr, ml, Gp, cp, P, cpz)
 contains
    subroutine cv_points(m, kl, tag)
!! CV error at the grid points kl(1:m): each fold's training path at those lam, then the held-out errors.
!! Sets el, er, ml, mr, sr and ev at kl; info 2 if a solve did not converge; one line per fold in lasso.dat.
!! Uses the host's fold index f (vgerr reads it).
    integer, intent(in) :: m, kl(m)
    character(len=*), intent(in) :: tag      ! pass name for lasso.dat (coarse, refine, 1-SE)
    real(dp), allocatable :: tl_(:,:), tr_(:,:)
    integer ns_(m), ni_(m), nc_, j, kj
    allocate(tl_(nker,m), tr_(nker,m))
    do f = 1, nfold
! training Gram = total - fold; lam scaled to the training rows' 1/(2 N_train) form
       pg_fold = f
       call classo_path(nker, ncol, (G - Gf(:,:,f))*nrow/(nrow-nf(f)) + P, (c - cf(:,f))*nrow/(nrow-nf(f)) - cpz, &
&           Q, z0, m, lam(kl), tol, maxit, tl_, tr_, ns_, ni_, nc_, kg=kl)
       if (nc_ > 0) info = max(info, 2)
       if (uio > 0) write(uio,'(a,i3,a,a,a,i4,a,i4,a,i8)') '# fold', f, '  ', tag, '  lam', m, &
&          '  not converged', nc_, '  IPM iterations', sum(ni_)
       if (uio > 0) flush(uio)
       write(*,'(a,i3,a,a,a,f10.1,a,i8)') ' LASSO timing: fold',f,' ',tag,' done at ',wsec()-tw0, &
&         ' s; IPM iterations', sum(ni_)
       flush(6)
       do j = 1, m
          el(kl(j),f) = vgerr(tl_(:,j)) ; er(kl(j),f) = vgerr(tr_(:,j))
       enddo
    enddo
    do j = 1, m
       kj = kl(j)
       ml(kj) = sum(el(kj,:))/nfold ; mr(kj) = sum(er(kj,:))/nfold
       sr(kj) = sqrt(sum((er(kj,:) - mr(kj))**2)/max(nfold-1,1)/nfold)
       if (.not. refit) mr(kj) = ml(kj)        ! select on the CV error of the model returned
       ev(kj) = .true.
    enddo
    deallocate(tl_, tr_)
    end subroutine cv_points
    subroutine allrows(kk)
!! LASSO and refit on all rows at lam(kk): Tl, Tr, nsel, nits (and npf, rssk for the noise test) at kk; ar(kk)
    integer, intent(in) :: kk
    integer nc_, kv(1)
    pg_fold = 0 ; kv(1) = kk
    if (rule == 1) then
       call classo_path(nker, ncol, Gp, cp, Q, z0, 1, lam(kk:kk), tol, maxit, Tl(:,kk:kk), Tr(:,kk:kk), &
&           nsel(kk:kk), nits(kk:kk), nc_, npf(kk:kk), G, kg=kv)
    else
       call classo_path(nker, ncol, Gp, cp, Q, z0, 1, lam(kk:kk), tol, maxit, Tl(:,kk:kk), Tr(:,kk:kk), &
&           nsel(kk:kk), nits(kk:kk), nc_, kg=kv)
    endif
    if (nc_ > 0) info = max(info, 2)
    rssk(kk) = rssof(Tr(:,kk)) ; ar(kk) = .true.
    end subroutine allrows
    logical function passes(kk)
! noise test at lam(kk): dropping dp = p_full - p(lam) free parameters raises the RSS by at most
! s^2 (dp + 2 sqrt(2 dp)) (mean + 2 standard deviations of chi^2_dp)
    integer, intent(in) :: kk
    real(dp) dq
    dq = max(pfull - npf(kk), 0d0)
    passes = rssk(kk) - rssf <= s2*(dq + 2*sqrt(2*dq)) + 1d-13*nrow*bt
    end function passes
    integer function best_ev()
! smallest CV error among the evaluated lam; round-off ties (exact data: refit errors ~1e-15 over a
! range of lam): the largest lam within 1e-13 <b^2> of the minimum (1e-10 picked a lam where the
! exact wurtzite model's refit error was still 1e-10 <b^2>, with 3 true FCs off the support)
    integer j, jb
    jb = 0
    do j = 1, nlam
       if (.not. ev(j)) cycle
       if (jb == 0) then
          jb = j
       elseif (mr(j) < mr(jb)) then
          jb = j
       endif
    enddo
    do j = 1, jb
       if (ev(j) .and. mr(j) <= mr(jb) + 1d-13*bt) then ; jb = j ; exit ; endif
    enddo
    best_ev = max(jb, 1)
    end function best_ev
    integer function first_1se()
! largest evaluated lam whose CV error is within one standard error of the minimum
    integer j, jb
    jb = best_ev() ; first_1se = jb
    do j = 1, jb
       if (ev(j) .and. mr(j) <= mr(jb) + sr(jb) + 1d-13*bt) then ; first_1se = j ; exit ; endif
    enddo
    end function first_1se
    subroutine filter_penalty(crel)
! P = B^-T diag(g) B^-1 / N with the filter penalty g_k = s_k^2 (sqrt(1+(s_c/s_k)^6) - 1), s_c = crel s_max
    real(dp), intent(in) :: crel
    sc = crel*maxval(sv)
    gfil = sv**2*(sqrt(1 + (sc/sv)**6) - 1)
    do k = 1, nker
       Bm(:,k) = gfil*Mi(:,k)
    enddo
    P = matmul(transpose(Mi), Bm)/nrow
    end subroutine filter_penalty
    real(dp) function rssof(tt)
! ||A x - b||^2 over all rows for x = x0 + Q tt / w: N (t^T G t - 2 c^T t + |q|^2)
    real(dp), intent(in) :: tt(:)
    rssof = max(dot_product(tt, matmul(G, tt)) - 2*dot_product(c, tt) + bt, 0d0)*nrow
    end function rssof
    real(dp) function vgerr(tt)
! mean squared held-out residual per row of fold f: (t^T G_f t - 2 c_f^T t + b_f^T b_f) N / n_f
    real(dp), intent(in) :: tt(:)
    vgerr = max(dot_product(tt, matmul(Gf(:,:,f), tt)) - 2*dot_product(cf(:,f), tt) + bf(f), 0d0) &
&           *nrow/max(nf(f),1)
    end function vgerr
 end subroutine classo_cv_res
!-------------------------------------------------------------------------------
 subroutine classo_cv(nrow, ncol, nker, A, b, Kb, x0, svdcut, nfold, nlam, epsratio, tol, maxit, refit, &
&                     x, lam_best, nsel_best, info, uio, rule, colrank, l2fac)
!! The whole procedure (see classo_cv_res) in the basis of the right singular vectors of A Kb.
!! Their singular values s_k get the SVD filter of svbksb as a penalty g_k (2026-11-06, user; it replaces
!! the hard cut s_k > svdcut s_max): directions the data do not resolve are damped as in the SVD fit.
!! Without that, FCs the snapshots do not see (zero or 1e-20 columns of A, Ge example) carry ~zero L1
!! weight w_j and grow without bound through the invariance couplings (Ge: phonons ~1e8 1/cm).
!! Directions with s_k <= 1e-15 s_max (numerically zero; the filter gives them 0) are left out.
 integer, intent(in) :: nrow, ncol, nker, nfold, nlam, maxit, uio, rule, colrank(ncol)
 real(dp), intent(in) :: A(nrow,ncol), b(nrow), Kb(ncol,nker), x0(ncol), svdcut, epsratio, tol, l2fac
 logical, intent(in) :: refit
 real(dp), intent(out) :: x(ncol), lam_best
 integer, intent(out) :: nsel_best, info
 real(dp), allocatable :: Kr(:,:), sv(:)
 real(dp) eps, sc
 integer nres, nl
 allocate(Kr(ncol,nker), sv(nker))
 pg_t0 = wsec()
 open(newunit=pg_unit, file='lasso_progress.dat', status='replace')
 write(pg_unit,'(a)') '# constrained LASSO, one line per interior-point iteration (it 0: lam >= lam_max, t = 0); fold 0 = all rows'
 write(pg_unit,'(a)') '# fold  lam   it          mu         gap   dual res.  al+be res.  step taken  lam/lam_max' &
&                     //'     s (iter)   s (solve)   s (LASSO)'
 flush(pg_unit)
 write(*,'(a,i7,a,i6,a,i6,a)') ' LASSO progress: rows', nrow, ', FCs', ncol, ', kernel', nker, &
&    '; per-iteration log in lasso_progress.dat'
 flush(6)
 call resolved_kernel(nrow, ncol, nker, A, Kb, 1d-15, nres, Kr, sv)
 write(*,'(a,f10.1,a)') ' LASSO timing: resolved kernel (Givens QR of A K, SVD) ', wsec()-pg_t0, ' s'
 flush(6)
 sc = svdcut*maxval(sv(1:max(nres,1)))
 if (uio > 0) write(uio,'(a,i6,a,i6,a,i6,a,es10.2,a)') '# kernel', nker, '  non-zero directions', nres, &
&    '  of them below the filter scale', count(sv(1:nres) < sc), '  (svdcut', svdcut, ', SVD filter of svbksb)'
 write(*,'(a,i6,a,i6,a,i6)') ' LASSO: invariance kernel', nker, ', directions', nres, ', below the SVD filter scale', &
&    count(sv(1:nres) < sc)
 flush(6)
 if (nres == 0) then
    x = x0 ; lam_best = 0 ; nsel_best = 0 ; info = 0
    close(pg_unit) ; pg_unit = 0
    return
 endif
! the CV minimum at the smallest lam of the grid (info 3; exact data: always): the grid is
! extended by two decades at the same density and the CV redone, down to eps_min lam_max
 eps = epsratio ; nl = nlam
 do
    call classo_cv_res(nrow, ncol, nres, A, b, Kr(:,1:nres), x0, nfold, nl, eps, tol, maxit, refit, &
&        x, lam_best, nsel_best, info, uio, rule, colrank, l2fac, sv(1:nres), svdcut)
    if (info /= 3 .or. eps <= eps_min*(1 + 1d-12)) exit
    nl = nl + nint(2*(nlam - 1)/log10(1/epsratio))
    eps = max(eps*1d-2, eps_min)
    write(*,'(a,es9.2,a,i4,a)') ' LASSO: CV minimum at the smallest lam; grid extended to', eps, &
&       ' lam_max (', nl, ' points)'
    flush(6)
    if (uio > 0) write(uio,'(a,es9.2,a,i4,a)') '# CV minimum at the smallest lam; grid extended to', &
&       eps, ' lam_max (', nl, ' points)'
 enddo
 write(*,'(a,f10.1,a)') ' LASSO progress: done at ', wsec()-pg_t0, ' s'
 flush(6)
 close(pg_unit) ; pg_unit = 0
 deallocate(Kr, sv)
 end subroutine classo_cv
!-------------------------------------------------------------------------------
 subroutine resolved_kernel(nrow, ncol, nker, A, Kb, svdcut, nres, Kr, svo)
!! Kr(:,1:nres) = Kb V_r, V_r the right singular vectors of A Kb with sigma > svdcut
!! sigma_max. A Kb is reduced row by row to its triangular factor R by Givens
!! rotations (A Kb is never stored; R has the singular values of A Kb, so nothing
!! is squared), then R = U S V^T by svdcmp.
 integer, intent(in) :: nrow, ncol, nker
 real(dp), intent(in) :: A(nrow,ncol), Kb(ncol,nker), svdcut
 integer, intent(out) :: nres
 real(dp), intent(out) :: Kr(ncol,nker)
 real(dp), intent(out), optional :: svo(nker)     ! singular values of the kept directions
 real(dp), allocatable :: R(:,:), row(:), V(:,:), sv(:), tmp(:)
 real(dp) cg, sg, h
 integer i, k, j
 allocate(R(nker,nker), row(nker), V(nker,nker), sv(nker), tmp(nker))
 R = 0
 do i = 1, nrow
    row = matmul(A(i,:), Kb)
    do k = 1, nker
       if (row(k) == 0) cycle
       h = sqrt(R(k,k)**2 + row(k)**2)
       cg = R(k,k)/h ; sg = row(k)/h
       tmp(k:nker) = cg*R(k,k:nker) + sg*row(k:nker)
       row(k:nker) = -sg*R(k,k:nker) + cg*row(k:nker)
       R(k,k:nker) = tmp(k:nker)
    enddo
 enddo
 call svdcmp(R, nker, nker, sv, V)
 nres = 0
 do j = 1, nker
    if (sv(j) > svdcut*maxval(sv)) then
       nres = nres + 1 ; Kr(:,nres) = matmul(Kb, V(:,j))
       if (present(svo)) svo(nres) = sv(j)
    endif
 enddo
 deallocate(R, row, V, sv, tmp)
 end subroutine resolved_kernel
!-------------------------------------------------------------------------------
 subroutine ls_pivqr(m, n, Cm, g, tol, y)
!! a least-squares solution y (n) of Cm y = g (Cm: m x n, overwritten; g overwritten): the basic
!! solution of a Householder QR with column pivoting, rank where the largest remaining column norm
!! drops below tol times the largest initial one (the code of refit_support's shift_part until
!! 2026-12-09, unchanged)
 integer, intent(in) :: m, n
 real(dp), intent(inout) :: Cm(m,n), g(m)
 real(dp), intent(in) :: tol
 real(dp), intent(out) :: y(n)
 real(dp), allocatable :: cn(:), v(:), yy(:), col(:)
 integer, allocatable :: piv(:)
 real(dp) cmax0, al, vn
 integer k, j, jp, r, it
 allocate(cn(n), v(m), yy(n), col(m), piv(n))
 do k = 1, n ; piv(k) = k ; cn(k) = sqrt(sum(Cm(:,k)**2)) ; enddo
 cmax0 = maxval(cn) ; r = 0
 do k = 1, min(m, n)
    do j = k, n ; cn(j) = sqrt(sum(Cm(k:m,j)**2)) ; enddo
    jp = k - 1 + maxloc(cn(k:n), 1)
    if (cn(jp) <= tol*cmax0) exit
    if (jp /= k) then
       col = Cm(:,k) ; Cm(:,k) = Cm(:,jp) ; Cm(:,jp) = col
       it = piv(k) ; piv(k) = piv(jp) ; piv(jp) = it
    endif
    v = 0 ; v(k:m) = Cm(k:m,k)
    al = -sign(sqrt(sum(v(k:m)**2)), v(k))
    v(k) = v(k) - al
    vn = sqrt(sum(v(k:m)**2)) ; v(k:m) = v(k:m)/vn
    do j = k, n
       Cm(k:m,j) = Cm(k:m,j) - 2*v(k:m)*dot_product(v(k:m), Cm(k:m,j))
    enddo
    g(k:m) = g(k:m) - 2*v(k:m)*dot_product(v(k:m), g(k:m))
    r = k
 enddo
 yy = 0                                    ! R11 yy(1:r) = (H^T g)(1:r), rest 0
 do k = r, 1, -1
    yy(k) = (g(k) - dot_product(Cm(k,k+1:r), yy(k+1:r)))/Cm(k,k)
 enddo
 y = 0
 do k = 1, n ; y(piv(k)) = yy(k) ; enddo
 deallocate(cn, v, yy, col, piv)
 end subroutine ls_pivqr
!-------------------------------------------------------------------------------
 subroutine pivqr_reflectors(n, m, Bt, tol, r, V)
!! Householder QR with column pivoting of Bt (n x m, overwritten): reflectors I - 2 v v^T in V(:,1:r),
!! r = the rank where the largest remaining column norm drops below tol times the largest initial one
 integer, intent(in) :: n, m
 real(dp), intent(inout) :: Bt(n,m)
 real(dp), intent(in) :: tol
 integer, intent(out) :: r
 real(dp), intent(out) :: V(n,max(min(n,m),1))
 real(dp) cn(m), cmax0, al, vn, col(n)
 integer k, j, jp
 r = 0
 do j = 1, m ; cn(j) = sqrt(sum(Bt(:,j)**2)) ; enddo
 cmax0 = maxval(cn)
 if (m > 0 .and. cmax0 > 0) then
    do k = 1, min(n, m)
!$omp parallel do schedule(static) if(m-k > 64)
       do j = k, m ; cn(j) = sqrt(sum(Bt(k:n,j)**2)) ; enddo
!$omp end parallel do
       jp = k - 1 + maxloc(cn(k:m), 1)
       if (cn(jp) <= tol*cmax0) exit
       if (jp /= k) then
          col = Bt(:,k) ; Bt(:,k) = Bt(:,jp) ; Bt(:,jp) = col
       endif
! reflector I - 2 v v^T taking Bt(k:n,k) to -sign*|.| e_k
       V(:,k) = 0
       V(k:n,k) = Bt(k:n,k)
       al = -sign(sqrt(sum(V(k:n,k)**2)), V(k,k))
       V(k,k) = V(k,k) - al
       vn = sqrt(sum(V(k:n,k)**2))
       V(k:n,k) = V(k:n,k)/vn
!$omp parallel do schedule(static) if(m-k > 64)
       do j = k, m
          Bt(k:n,j) = Bt(k:n,j) - 2*V(k:n,k)*dot_product(V(k:n,k), Bt(k:n,j))
       enddo
!$omp end parallel do
       r = k
    enddo
 endif
 end subroutine pivqr_reflectors
!-------------------------------------------------------------------------------
 subroutine null_space_qr(n, m, Bt, tol, p, Nb)
!! orthonormal basis Nb(:,1:p) of the null space of B (m x n), given Bt = B^T (n x m,
!! overwritten): Householder QR of Bt with column pivoting; the rank r is where the
!! largest remaining column norm drops below tol (relative to the largest initial
!! one); the null space is spanned by columns r+1..n of the orthogonal factor.
 integer, intent(in) :: n, m
 real(dp), intent(inout) :: Bt(n,m)
 real(dp), intent(in) :: tol
 integer, intent(out) :: p
 real(dp), intent(out) :: Nb(n,n)
 real(dp), allocatable :: V(:,:)
 real(dp) e(n)
 integer j, r, i
 allocate(V(n,max(min(n,m),1)))           ! on the heap (n = 1288: 13 MB)
 call pivqr_reflectors(n, m, Bt, tol, r, V)
 p = n - r
!$omp parallel do schedule(static) private(e,i) if(p > 16)
 do j = 1, p
    e = 0 ; e(r+j) = 1
    do i = r, 1, -1                      ! H_1 ... H_r e_(r+j)
       e = e - 2*V(:,i)*dot_product(V(:,i), e)
    enddo
    Nb(:,j) = e
 enddo
!$omp end parallel do
 deallocate(V)
 end subroutine null_space_qr
!-------------------------------------------------------------------------------
 subroutine range_space_qr(n, m, Bt, tol, r, Y)
!! orthonormal basis Y(:,1:r) of the column space of Bt (n x m, overwritten), r its rank: columns
!! 1..r of the orthogonal factor of the pivoted QR (rank cut as in null_space_qr)
 integer, intent(in) :: n, m
 real(dp), intent(inout) :: Bt(n,m)
 real(dp), intent(in) :: tol
 integer, intent(out) :: r
 real(dp), intent(out) :: Y(n,m)
 real(dp), allocatable :: V(:,:)
 real(dp) e(n)
 integer j, i
 allocate(V(n,max(min(n,m),1)))
 call pivqr_reflectors(n, m, Bt, tol, r, V)
!$omp parallel do schedule(static) private(e,i) if(r > 16)
 do j = 1, r
    e = 0 ; e(j) = 1
    do i = r, 1, -1                      ! H_1 ... H_r e_j
       e = e - 2*V(:,i)*dot_product(V(:,i), e)
    enddo
    Y(:,j) = e
 enddo
!$omp end parallel do
 deallocate(V)
 end subroutine range_space_qr
!-------------------------------------------------------------------------------
 subroutine pmatmul(m, k, n, A, B, C)
!! C = A B (m x k times k x n), OpenMP over blocks of columns of B
 integer, intent(in) :: m, k, n
 real(dp), intent(in) :: A(m,k), B(k,n)
 real(dp), intent(out) :: C(m,n)
 integer, parameter :: nb = 64
 integer jb, je
!$omp parallel do schedule(dynamic) private(jb,je)
 do jb = 1, n, nb
    je = min(jb+nb-1, n)
    C(:,jb:je) = matmul(A, B(:,jb:je))
 enddo
!$omp end parallel do
 end subroutine pmatmul
!-------------------------------------------------------------------------------
 subroutine sandwich(n, p, G, Nm, H)
!! H = Nm^T G Nm (Nm: n x p), by blocked products in parallel
 integer, intent(in) :: n, p
 real(dp), intent(in) :: G(n,n), Nm(n,p)
 real(dp), intent(out) :: H(p,p)
 real(dp), allocatable :: GN(:,:), Nt(:,:)
 allocate(GN(n,p), Nt(p,n))
 call pmatmul(n, n, p, G, Nm, GN)
 Nt = transpose(Nm)
 call pmatmul(p, n, p, Nt, GN, H)
 deallocate(GN, Nt)
 end subroutine sandwich
!-------------------------------------------------------------------------------
 subroutine form_gqdq(n, nx, G, Q, Qt, d, M)
!! lower triangle (by blocks; upper part of M is 0 above the diagonal blocks) of
!! M = G + Q^T diag(d) Q (n x n), by blocks of columns: M(:,blk) = G(:,blk) + Qt (d*Q(:,blk)), with
!! Qt = Q^T; OpenMP over the blocks (2026-11-12: the column-by-column vector-matrix products made the
!! IPM of a 2600-parameter fit take days)
 integer, intent(in) :: n, nx
 real(dp), intent(in) :: G(n,n), Q(nx,n), Qt(n,nx), d(nx)
 real(dp), intent(out) :: M(n,n)
 integer, parameter :: nb = 64
 real(dp), allocatable :: W(:,:)
 integer jb, je, j
! Only rows jb..n of each block (2026-12-09): chol_fac, the one user, reads the lower triangle only;
! the rest of M is set to 0.
!$omp parallel do schedule(dynamic) private(jb,je,j,W)
 do jb = 1, n, nb
    je = min(jb+nb-1, n)
    allocate(W(nx, je-jb+1))
    do j = jb, je ; W(:,j-jb+1) = d*Q(:,j) ; enddo
    M(jb:n,jb:je) = G(jb:n,jb:je) + matmul(Qt(jb:n,:), W)
    M(1:jb-1,jb:je) = 0
    deallocate(W)
 enddo
!$omp end parallel do
 end subroutine form_gqdq
!-------------------------------------------------------------------------------
 subroutine chol_fac(n, G, shift, L)
!! Cholesky G + shift I = L L^T (lower; L = 0 above the diagonal); pivots <= 0 are set to tiny
!! (as before). Blocked right-looking, column-oriented; OpenMP on the update of the trailing
!! matrix (2026-11-12, replaces the row-oriented loops: same factor up to round-off)
 integer, intent(in) :: n
 real(dp), intent(in) :: G(n,n), shift
 real(dp), intent(out) :: L(n,n)
 integer, parameter :: nb = 96
 integer jb, je, j, k, kb, ke, i
 L = G
 do j = 1, n ; L(j,j) = L(j,j) + shift ; enddo
 do jb = 1, n, nb
    je = min(jb+nb-1, n)
! panel jb..je (rows jb..n)
    do j = jb, je
       L(j,j) = sqrt(max(L(j,j), tiny(1d0)))
       L(j+1:n,j) = L(j+1:n,j)/L(j,j)
       do k = j+1, je
          L(k:n,k) = L(k:n,k) - L(k,j)*L(k:n,j)
       enddo
    enddo
! trailing matrix: A22 = A22 - L21 L21^T (lower part, by column blocks)
    if (je < n) then
!$omp parallel do schedule(dynamic) private(kb,ke)
       do kb = je+1, n, nb
          ke = min(kb+nb-1, n)
          L(kb:n,kb:ke) = L(kb:n,kb:ke) - matmul(L(kb:n,jb:je), transpose(L(kb:ke,jb:je)))
       enddo
!$omp end parallel do
    endif
 enddo
 do j = 2, n
    do i = 1, j-1 ; L(i,j) = 0 ; enddo
 enddo
 end subroutine chol_fac
!-------------------------------------------------------------------------------
 subroutine chol_sol(n, L, r, x)
!! solves L L^T x = r (column-oriented forward substitution)
 integer, intent(in) :: n
 real(dp), intent(in) :: L(n,n), r(n)
 real(dp), intent(out) :: x(n)
 integer i, j
 x = r
 do j = 1, n
    x(j) = x(j)/L(j,j)
    x(j+1:n) = x(j+1:n) - x(j)*L(j+1:n,j)
 enddo
 do i = n, 1, -1
    x(i) = (x(i) - dot_product(L(i+1:n,i), x(i+1:n)))/L(i,i)
 enddo
 end subroutine chol_sol

 end module lasso_constrained
