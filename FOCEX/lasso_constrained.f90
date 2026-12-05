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
 public classo_cv, classo_path, ipm_classo, refit_support, classo_setup, null_space_qr, rw_v
 integer, parameter :: dp = kind(1d0)
! rw_v (2026-12-02, reweighted L1): extra column weights, set by lasso_kernel_basis for the reweighted rounds;
! classo_setup multiplies the column rms w by them, so the penalty becomes lam sum_j w_j rw_v_j |x_j|.
! Not allocated = 1 (the standard LASSO).
 real(dp), allocatable :: rw_v(:)
! null_mode (2026-12-05, environment FOCEX_LASSO_NULL, default 1): 0 = the directions of A Kb with
! s_k <= 1e-15 s_max are left out and every direction gets the SVD filter penalty g_k (the code before 2026-12-05);
! 1 (default) = all kernel directions are kept, those with s_k <= 1e-15 s_max get g = 0 (only the L1 term bounds them);
! 2 = all kept and no filter penalty at all (the L1 term is the only regulariser).
! Reason: with fewer force rows than kernel directions the true FCs have a component in the null space of
! A Kb (exact ZnO model, 2 snapshots: 57 % of |x_exact - x0|), which mode 0 fixes at 0.
 integer :: null_mode = 1
 real(dp), parameter :: sel_tol = 1d-8, null_tol = 1d-9, refit_cut = 1d-13, w_floor = 1d-8, &
&     eps_min = 1d-8
! progress report (2026-12-02; always on, output only, no effect on the numbers): one line per (fold, lam)
! solve on unit 6 (flushed), one line per interior-point iteration in lasso_progress.dat (unit pg_unit).
! pg_fold: fold of the current path (0 = all rows), pg_done/pg_total: solves done / planned in this grid,
! pg_tsolve: their wall time, pg_t0: start of classo_cv, pg_lmax: lam_max of the grid
! pg_unit: unit of lasso_progress.dat (open: /= 0; newunit numbers are negative)
 integer :: pg_unit = 0, pg_fold = 0, pg_nfold = 0, pg_k = 0, pg_done = 0, pg_total = 0
 real(dp) :: pg_t0 = 0, pg_tsolve = 0, pg_lmax = 1
 logical :: pg_eta = .false.

 contains
!-------------------------------------------------------------------------------
 real(dp) function wsec()
!! wall-clock seconds, for the progress timing (environment FOCEX_LASSO_TIMING=1)
 integer(8) c, r
 call system_clock(c, r)
 wsec = dble(c)/dble(r)
 end function wsec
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
 subroutine ipm_classo(n, nx, G, c, Q, z0, lam, tol, maxit, t, z, gap, nit, conv)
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
 integer, intent(in) :: n, nx, maxit
 real(dp), intent(in) :: G(n,n), c(n), Q(nx,n), z0(nx), lam, tol
 real(dp), intent(out) :: t(n), z(nx), gap
 integer, intent(out) :: nit
 logical, intent(out) :: conv
 real(dp) s(nx), al(nx), be(nx), a(nx), bv(nx), rt(n), rs(nx), ra(nx), rb(nx)
 real(dp) dt(n), ds(nx), da(nx), db(nx), dal(nx), dbe(nx), A1(nx), B1(nx), Dpl(nx), Dm(nx), Dd(nx)
 real(dp) daa(nx), dba(nx), dala(nx), dbea(nx)
 real(dp), allocatable :: M(:,:), L(:,:), Qt(:,:)
 real(dp) mu, mua, sig, st, sca, zs, tr, obj, tip0, tipl, stp
 integer it, j
 conv = .false.
 tip0 = wsec() ; tipl = tip0 ; stp = 0
! lam >= ||Q c||_inf: t = 0 is the solution (nu = Q c is dual feasible); an interior
! point cannot reach that boundary, so return it directly
 if (all(z0 == 0) .and. maxval(abs(matmul(Q, c))) <= lam) then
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
 zs = max(maxval(abs(c))/max(tr/n, tiny(1d0)), tiny(1d0))
 t = 0 ; s = zs + abs(z0) ; al = lam/2 ; be = lam/2
 conv = .false.
 do it = 1, maxit
    nit = it
    z = z0 + matmul(Q, t) ; a = s - z ; bv = s + z
    rt = matmul(G, t) - c + matmul(al - be, Q)
    rs = lam - al - be
    mu = (dot_product(al, a) + dot_product(be, bv))/(2*nx)
    obj = 0.5d0*dot_product(t, matmul(G, t)) - dot_product(c, t) + lam*sum(abs(z))
    sca = 0.5d0*abs(dot_product(t, matmul(G, t))) + abs(dot_product(c, t)) + lam*sum(abs(z)) + maxval(abs(c))*zs
    gap = 2*nx*mu/sca
    if (pg_unit /= 0) then
! fold, lam index, iteration, mu, gap, dual residual / max|c|, al+be residual / lam, step taken to reach
! this iterate, lam/lam_max, s for the last iteration, s since the start of this solve, s since LASSO start
       write(pg_unit,'(i5,i5,i5,6es12.4,3f12.2)') pg_fold, pg_k, it, mu, gap, &
&         maxval(abs(rt))/max(maxval(abs(c)), tiny(1d0)), maxval(abs(rs))/lam, stp, lam/pg_lmax, &
&         wsec()-tipl, wsec()-tip0, wsec()-pg_t0
       flush(pg_unit)
       tipl = wsec()
    endif
    if (maxval(abs(rt)) <= tol*maxval(abs(c)) .and. maxval(abs(rs)) <= tol*lam .and. gap <= tol) then
       conv = .true. ; exit
    endif
    A1 = al/a ; B1 = be/bv ; Dpl = A1 + B1 ; Dm = A1 - B1 ; Dd = 4*A1*B1/Dpl
    call form_gqdq(n, nx, G, Q, Qt, Dd, M)     ! M = G + Q^T diag(Dd) Q
    call chol_fac(n, M, 0d0, L)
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
    if (.not. (all(abs(dt) <= huge(1d0)) .and. all(abs(ds) <= huge(1d0)) .and. &
&       all(abs(dal) <= huge(1d0)) .and. all(abs(dbe) <= huge(1d0)) .and. st == st)) exit
    t = t + st*dt ; s = s + st*ds ; al = al + st*dal ; be = be + st*dbe
    stp = st
 enddo
 z = z0 + matmul(Q, t)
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
 m = count(.not. sel)
 tq0 = wsec() ; tq1 = tq0
 t = 0
 allocate(tp(n)) ; tp = 0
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
! vector of the null space N, which the refit optimises over). Basic solution of a
! Householder QR with column pivoting of these rows, rank by qr_gap_rank as in null_space_qr.
! (An SVD of B B^T, B = Q(off,:)^T, did not converge in 18 of 242 calls on the exact wurtzite
! model: its eigenvalues cluster at 0 and 1.)
    real(dp), intent(out) :: tq(n)
    real(dp), allocatable :: Cm(:,:), g(:), cn(:), v(:), y(:), col(:), dg(:)
    integer, allocatable :: piv(:)
    real(dp) cmax0, al, vn
    integer ii, k, j, jp, r, it, nd
    allocate(Cm(m,n), g(m), cn(n), v(m), y(n), col(m), piv(n), dg(min(m,n)))
    j = 0
    do ii = 1, nx
       if (sel(ii)) cycle
       j = j + 1 ; Cm(j,:) = Q(ii,:) ; g(j) = -z0(ii)
    enddo
    do k = 1, n ; piv(k) = k ; cn(k) = sqrt(sum(Cm(:,k)**2)) ; enddo
    cmax0 = maxval(cn) ; r = 0 ; nd = 0
    do k = 1, min(m, n)
       do j = k, n ; cn(j) = sqrt(sum(Cm(k:m,j)**2)) ; enddo
       jp = k - 1 + maxloc(cn(k:n), 1)
       nd = k ; dg(k) = cn(jp)/cmax0
       if (cn(jp) <= 1d-15*cmax0) exit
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
    enddo
    r = qr_gap_rank(nd, dg, null_tol)        ! same rank rule as null_space_qr
    y = 0                                    ! R11 y(1:r) = (H^T g)(1:r), rest 0
    do k = r, 1, -1
       y(k) = (g(k) - dot_product(Cm(k,k+1:r), y(k+1:r)))/Cm(k,k)
    enddo
    tq = 0
    do k = 1, n ; tq(piv(k)) = y(k) ; enddo
    deallocate(Cm, g, cn, v, y, col, piv, dg)
    end subroutine shift_part
 end subroutine refit_support
!-------------------------------------------------------------------------------
 subroutine classo_path(n, nx, G, c, Q, z0, nlam, lam, tol, maxit, Tl, Tr, nsel, nits, nconv, npf, Gd)
!! constrained LASSO at every lam of the decreasing grid (warm starts) and the refit
!! on each support: Tl(:,k) LASSO, Tr(:,k) refit, nsel(k) = |support|, nits(k)
!! interior-point iterations, nconv = number of lam where it did not converge.
 integer, intent(in) :: n, nx, nlam, maxit
 real(dp), intent(in) :: G(n,n), c(n), Q(nx,n), z0(nx), lam(nlam), tol
 real(dp), intent(out) :: Tl(n,nlam), Tr(n,nlam)
 integer, intent(out) :: nsel(nlam), nits(nlam), nconv
 real(dp), intent(out), optional :: npf(nlam)  ! effective free parameters of each refit (noise test)
 real(dp), intent(in), optional :: Gd(n,n)      ! G of the data alone (for npf)
 real(dp) t(n), z(nx), gap
 logical sel(nx), selold(nx), conv
 integer k
 real(dp) pk, t0, t1, t2
 logical tim
 tim = ltiming()
 nconv = 0 ; selold = .false. ; pk = 0
 do k = 1, nlam
    t0 = wsec() ; pg_k = k
    call ipm_classo(n, nx, G, c, Q, z0, lam(k), tol, maxit, t, z, gap, nits(k), conv)
    t1 = wsec()
    if (.not. conv) then
       nconv = nconv + 1
       write(*,'(a,i4,a,es10.3,a,es10.3,a,es10.3)') ' WARNING: constrained LASSO: no convergence at lam', k, &
&         ' lam/||Qc||', lam(k)/maxval(abs(matmul(Q, c))), ' gap', gap, ' |t|', maxval(abs(t))
    endif
    Tl(:,k) = t
    sel = abs(z) > sel_tol*maxval(abs(z)) ; nsel(k) = count(sel)
    if (k > 1 .and. all(sel .eqv. selold)) then
       Tr(:,k) = Tr(:,k-1)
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
    selold = sel
    t2 = wsec()
    call progress_line(k, nlam, lam(k), nits(k), gap, conv, nsel(k), t1-t0, t2-t1)
    if (tim) then
       write(*,'(a,i4,a,i5,a,f9.2,a,i6,a,f9.2,a)') ' LASSO timing: lam',k,'  IPM it',nits(k),' ',t1-t0, &
&         ' s; selected',nsel(k),'  refit ',t2-t1,' s'
       flush(6)
    endif
 enddo
 end subroutine classo_path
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
!! rule (2026-11-06, user): 0 = the lam of smallest CV error (as before); 1 = noise test: the largest lam
!! whose refit on all rows is consistent with the force noise, i.e. dropping dp = p_full - p(lam) free
!! parameters raises the residual by no more than chi^2_dp allows, RSS(lam) - RSS_full <= s^2 (dp +
!! 2 sqrt(2 dp)) (mean + 2 standard deviations of chi^2_dp), s^2 = RSS_full/(N - p_full) from the
!! constrained least-squares fit on all resolved parameters. With exact forces s = 0: only refits
!! that reproduce the full fit pass. info 3 with rule 1: no lam of the grid passes.
!! rule 2 (2026-12-05, enforce_inv=5, minimal model): the lam of smallest BIC = N log(RSS/N) + p log N among
!! the all-rows refits with lam >= the CV choice (see below).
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
 integer fold(nrow), nf(nfold), nsel(nlam), nits(nlam), nconv, i, k, f, ibest, inf0, knoise, kcv
 real(dp) bic(nlam)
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
 call gap_cut(count(sv > 1d-15*maxval(sv)), pack(sv, sv > 1d-15*maxval(sv)), svdcut, cr, mv)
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
    call gap_cut(count(sv > 1d-15*maxval(sv)), pack(sv, sv > 1d-15*maxval(sv)), eps2, cr2, mv2)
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
 do k = 1, nlam
    lam(k) = lmax*exp(log(epsratio)*dble(k-1)/dble(max(nlam-1,1)))
 enddo
 if (uio > 0) write(uio,'(a,i7,a,i6,a,i6,a,es12.4)') '# constrained LASSO: rows', nrow, &
&    '  FCs', ncol, '  kernel', nker, '  lam_max', lmax
 pg_lmax = lmax ; pg_nfold = nfold ; pg_done = 0 ; pg_tsolve = 0 ; pg_eta = .false.
 pg_total = nfold*nlam + nlam                ! CV paths + the all-rows path (at most nlam lam)
 write(*,'(a,i7,a,i6,a,i6,a,i3,a,i4,a,es9.2,a,i6,a,f10.1,a)') ' LASSO progress: rows', nrow, ' FCs', ncol, &
&    ' kernel', nker, '; folds', nfold, ' x lam', nlam, ' down to', epsratio, ' lam_max; up to', pg_total, &
&    ' solves; setup done at', wsec()-pg_t0, ' s'
 flush(6)
 do f = 1, nfold
! training Gram = total - fold; lam scaled to the training rows' 1/(2 N_train) form
    pg_fold = f
    call classo_path(nker, ncol, (G - Gf(:,:,f))*nrow/(nrow-nf(f)) + P, (c - cf(:,f))*nrow/(nrow-nf(f)) - cpz, &
&        Q, z0, nlam, lam, tol, maxit, Tl, Tr, nsel, nits, nconv)
    if (nconv > 0) info = max(info, 2)
    if (uio > 0) write(uio,'(a,i3,a,i4,a,i8)') '# fold', f, '  lam not converged', nconv, &
&       '  IPM iterations', sum(nits)
    if (uio > 0) flush(uio)
    write(*,'(a,i3,a,f10.1,a,i8)') ' LASSO timing: fold',f,' done at ',wsec()-tw0,' s; IPM iterations', sum(nits)
    flush(6)
    do k = 1, nlam
       el(k,f) = vgerr(Tl(:,k)) ; er(k,f) = vgerr(Tr(:,k))
    enddo
 enddo
 do k = 1, nlam
    ml(k) = sum(el(k,:))/nfold ; mr(k) = sum(er(k,:))/nfold
    sr(k) = sqrt(sum((er(k,:) - mr(k))**2)/max(nfold-1,1)/nfold)
 enddo
 if (.not. refit) mr = ml                    ! select on the CV error of the model returned
 ibest = minloc(mr, 1)
! round-off ties (exact data: refit errors ~1e-15 over a range of lam): the largest lam
! within 1e-13 <b^2> of the minimum (1e-10 picked a lam where the exact wurtzite model's refit
! error was still 1e-10 <b^2>, with 3 true FCs off the support)
 do k = 1, ibest
    if (mr(k) <= mr(ibest) + 1d-13*bt) then ; ibest = k ; exit ; endif
 enddo
 if (rule == 2) then
! minimal model (enforce_inv=5; 2026-12-05, user): Bayesian information criterion on the all-rows refits,
!   BIC(k) = N log(RSS_k/N) + p_k log N,
! p_k = effective free parameters of the refit on the support at lam_k (trace of its hat matrix, as for the
! noise test), searched only on the sparse side of the CV choice (k <= kcv, lam >= lam_cv): the minimal model
! is never larger than the lowest-CV-error one, and its RSS stays >= the CV model's (no interpolating fits,
! where log RSS -> -inf). RSS gets the round-off floor 1e-13 N <b^2> of the tie rule above (exact data).
! CV estimates the prediction error (asymptotically like AIC, penalty 2 per parameter, and keeps small
! terms); BIC's penalty log N per parameter selects the true model when it is among the candidates and
! N -> infinity (Schwarz, Ann. Stat. 6, 461 (1978); Shao, J. Am. Stat. Assoc. 88, 486 (1993); both cited from memory).
    kcv = ibest
    if (kcv == nlam) info = max(info, 3)
    pg_fold = 0 ; pg_total = pg_done + kcv
    call classo_path(nker, ncol, Gp, cp, Q, z0, kcv, lam(1:kcv), tol, maxit, Tl(:,1:kcv), Tr(:,1:kcv), &
&        nsel(1:kcv), nits(1:kcv), nconv, npf(1:kcv), G)
    if (nconv > 0) info = max(info, 2)
    rssk = 0 ; npf(kcv+1:nlam) = 0
    do k = 1, kcv
       rssk(k) = rssof(Tr(:,k))
       bic(k) = nrow*log((rssk(k) + 1d-13*nrow*bt)/nrow) + npf(k)*log(dble(nrow))
    enddo
    ibest = minloc(bic(1:kcv), 1)
    write(*,'(a,i4,a,i4,a,i6,a,i6,a,f9.2,a,f9.2)') ' LASSO: minimal model (BIC): k', ibest, ' (CV choice k', kcv, &
&      '); FCs', nsel(ibest), ' (CV:', nsel(kcv), '); free parameters', npf(ibest), ' (CV:', npf(kcv), ')'
    if (uio > 0) write(uio,'(a,i4,a,i4,a,i6,a,i6,a,f9.2,a,f9.2)') '# minimal model (BIC): k', ibest, &
&      '  (CV choice k', kcv, ')  FCs', nsel(ibest), ' (CV', nsel(kcv), ')  free parameters', npf(ibest), &
&      ' (CV', npf(kcv), ')'
 endif
 knoise = 0
 if (rule == 1) then
! noise test on the all-rows path (whole grid): full constrained LS fit, its noise s^2, then the
! largest lam whose refit passes
    pg_fold = 0
    call classo_path(nker, ncol, Gp, cp, Q, z0, nlam, lam, tol, maxit, Tl, Tr, nsel, nits, nconv, npf, G)
    if (nconv > 0) info = max(info, 2)
    do k = 1, nlam
       rssk(k) = rssof(Tr(:,k))
       dp_ = max(pfull - npf(k), 0d0)
       if (rssk(k) - rssf <= s2*(dp_ + 2*sqrt(2*dp_)) + 1d-13*nrow*bt) then ; knoise = k ; exit ; endif
    enddo
    if (uio > 0) write(uio,'(a,es12.4,a,f10.2,a,es12.4,a,i4)') '# noise test: RSS_full', rssf, '  p_full', pfull, &
&       '  s^2', s2, '  first passing k', knoise
    if (knoise == 0) then
       info = max(info, 3)                     ! extend the grid (classo_cv); keep the CV choice meanwhile
    else
       ibest = knoise
    endif
 elseif (ibest == nlam .and. rule == 0) then
    info = max(info, 3)
 endif
 lam_best = lam(ibest)
 write(*,'(a,i4,a,es10.3,a,f10.1,a)') ' LASSO progress: CV done, k', ibest, ' lam/lam_max', lam(ibest)/lmax, &
&    '; all-rows path at', wsec()-pg_t0, ' s'
 flush(6)
 if (rule == 0) then
! all rows, down to lam_best (rules 1, 2: already done above)
    pg_fold = 0 ; pg_total = pg_done + ibest
    call classo_path(nker, ncol, Gp, cp, Q, z0, ibest, lam(1:ibest), tol, maxit, Tl(:,1:ibest), &
&        Tr(:,1:ibest), nsel(1:ibest), nits(1:ibest), nconv)
    if (nconv > 0) info = max(info, 2)
 endif
 nsel_best = nsel(ibest)
 if (refit) then
    x = x0 + matmul(Q, Tr(:,ibest))/w
 else
    x = x0 + matmul(Q, Tl(:,ibest))/w
 endif
 if (uio > 0) then
    write(uio,'(a)') '#   k        lam/lam_max  CV err LASSO   CV err refit   std err   (all rows:) selected  IPM it' &
&                    //'  [rule 1: RSS refit - RSS_full, free parameters; rule 2: RSS refit, free parameters, BIC]'
    do k = 1, nlam
       if (rule == 2 .and. k <= kcv) then
          write(uio,'(i5,es16.6,3es15.6,i10,i9,es15.6,f10.2,es15.6)') k, lam(k)/lmax, ml(k), mr(k), sr(k), nsel(k), &
&               nits(k), rssk(k), npf(k), bic(k)
       elseif (rule == 1) then
          write(uio,'(i5,es16.6,3es15.6,i10,i9,es15.6,f10.2)') k, lam(k)/lmax, ml(k), mr(k), sr(k), nsel(k), nits(k), &
&               rssk(k) - rssf, npf(k)
       elseif (k <= ibest) then
          write(uio,'(i5,es16.6,3es15.6,i10,i9)') k, lam(k)/lmax, ml(k), mr(k), sr(k), nsel(k), nits(k)
       else
          write(uio,'(i5,es16.6,3es15.6)') k, lam(k)/lmax, ml(k), mr(k), sr(k)
       endif
    enddo
    write(uio,'(a,i4,a,es12.4,a,i6,a,i2,a,l1,a,i2)') '# selected k', ibest, '  lam/lam_max', lam_best/lmax, &
&       '  FCs kept', nsel_best, '  info', info, '  refit ', refit, '  rule', rule
 endif
 deallocate(z0, w, Q, Gf, cf, G, c, Tl, Tr, lam, el, er, mr, sr, ml, Gp, cp, P, cpz)
 contains
    subroutine filter_penalty(crel)
! P = B^-T diag(g) B^-1 / N with the filter penalty g_k = s_k^2 (sqrt(1+(s_c/s_k)^6) - 1), s_c = crel s_max
    real(dp), intent(in) :: crel
    sc = crel*maxval(sv)
    where (sv > 1d-15*maxval(sv))
       gfil = sv**2*(sqrt(1 + (sc/sv)**6) - 1)
    elsewhere
       gfil = 0                     ! null directions (null_mode >= 1): only the L1 term bounds them
    end where
    if (null_mode == 2) gfil = 0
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
 null_mode = 1
 block
 character(len=4) en
 en = ' '
 call get_environment_variable('FOCEX_LASSO_NULL', en)
 if (en(1:1) == '0') null_mode = 0
 if (en(1:1) == '2') null_mode = 2
 end block
 if (null_mode == 0) then
    call resolved_kernel(nrow, ncol, nker, A, Kb, 1d-15, nres, Kr, sv)
 else
    call resolved_kernel(nrow, ncol, nker, A, Kb, -1d0, nres, Kr, sv)      ! keeps every direction
    write(*,'(a,i2,a,i6,a)') ' LASSO: FOCEX_LASSO_NULL=', null_mode, ', all', nres, ' kernel directions kept'
    if (uio > 0) write(uio,'(a,i2,a,i6,a,i6)') '# FOCEX_LASSO_NULL=', null_mode, ': all kernel directions kept', nres, &
&      ', of them with s_k > 1e-15 s_max', count(sv(1:nres) > 1d-15*maxval(sv(1:nres)))
 endif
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
 subroutine null_space_qr(n, m, Bt, tol, p, Nb)
!! orthonormal basis Nb(:,1:p) of the null space of B (m x n), given Bt = B^T (n x m,
!! overwritten): Householder QR of Bt with column pivoting; the rank r is where the
!! diagonal |R_kk| (relative to the largest initial column norm) drops by a gap (qr_gap_rank;
!! tol only if there is no gap); the null space is spanned by columns r+1..n of the orthogonal factor.
 integer, intent(in) :: n, m
 real(dp), intent(inout) :: Bt(n,m)
 real(dp), intent(in) :: tol
 integer, intent(out) :: p
 real(dp), intent(out) :: Nb(n,n)
 real(dp) V(n,min(n,m)), cn(m), cmax0, al, vn, e(n), col(n), dg(min(n,m))
 integer k, j, jp, r, i, nd
 r = 0 ; nd = 0
 do j = 1, m ; cn(j) = sqrt(sum(Bt(:,j)**2)) ; enddo
 cmax0 = maxval(cn)
 if (m > 0 .and. cmax0 > 0) then
    do k = 1, min(n, m)
!$omp parallel do schedule(static) if(m-k > 64)
       do j = k, m ; cn(j) = sqrt(sum(Bt(k:n,j)**2)) ; enddo
!$omp end parallel do
       jp = k - 1 + maxloc(cn(k:m), 1)
       nd = k ; dg(k) = cn(jp)/cmax0
       if (cn(jp) <= 1d-15*cmax0) exit         ! round-off level: nothing left to reflect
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
    enddo
    r = qr_gap_rank(nd, dg, tol)
 endif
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
 end subroutine null_space_qr

 integer function qr_gap_rank(nd, d, tol)
!! numerical rank from the diagonal d(1:nd) = |R_kk|/|R_11| of a column-pivoted QR (non-increasing).
!! (2026-12-05, user: refit on the exact ZnO model lost a free parameter.) The rows given to the QR are
!! not exact: they come from the kernel of the invariance matrix, whose own zero singular values are
!! ~1e-15 relative for CaF2 but ~5e-11 for ZnO, so the zero |R_kk| of the support rows sit at 3e-13
!! (CaF2) and up to 2.6e-9 (ZnO), while the non-zero ones are >= 5e-3 (CaF2) and 3.7e-3 (ZnO). A fixed tol
!! (1e-9) fell inside the ZnO cluster: 105 free parameters for 106, FC4 error 0.25 of 12.2 on exact forces.
!! The rank is therefore taken at the gap: the first k with d(k)/d(k+1) >= gap_min and d(k+1) <= zero_hi
!! (everything after a drop of 3 decades into the range below 1e-6 is zero). Without such a gap: the
!! number of d > tol (the rule before). gap_min, zero_hi are choices; on the cases above the gap is 6
!! (ZnO) and 10 (CaF2) decades wide.
 integer, intent(in) :: nd
 real(dp), intent(in) :: d(nd), tol
 real(dp), parameter :: gap_min = 1d3, zero_hi = 1d-6
 integer k
 qr_gap_rank = count(d(1:nd) > tol)
 do k = 1, nd - 1
    if (d(k+1) <= zero_hi .and. d(k) >= gap_min*d(k+1)) then
       qr_gap_rank = k ; return
    endif
 enddo
 if (nd > 0) then
    if (d(nd) <= 1d-15) qr_gap_rank = min(qr_gap_rank, nd - 1)  ! last step stopped at round-off
 endif
 end function qr_gap_rank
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
!! M = G + Q^T diag(d) Q (n x n), by blocks of columns: M(:,blk) = G(:,blk) + Qt (d*Q(:,blk)), with
!! Qt = Q^T; OpenMP over the blocks (2026-11-12: the column-by-column vector-matrix products made the
!! IPM of a 2600-parameter fit take days)
 integer, intent(in) :: n, nx
 real(dp), intent(in) :: G(n,n), Q(nx,n), Qt(n,nx), d(nx)
 real(dp), intent(out) :: M(n,n)
 integer, parameter :: nb = 64
 real(dp), allocatable :: W(:,:)
 integer jb, je, j
!$omp parallel do schedule(dynamic) private(jb,je,j,W)
 do jb = 1, n, nb
    je = min(jb+nb-1, n)
    allocate(W(nx, je-jb+1))
    do j = jb, je ; W(:,j-jb+1) = d*Q(:,j) ; enddo
    M(:,jb:je) = G(:,jb:je) + matmul(Qt, W)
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
