!===============================================================================
! Constrained fitting of the force constants: least squares (or LASSO) performed
! INSIDE the kernel of the invariance matrix, so that the translational,
! rotational and Huang relations hold exactly.
!
! Why this exists. enforce_inv=1 used to solve the force equations over all
! dim_ac force constants and then orthogonally project that solution on the
! kernel with project_on. An orthogonal projection is not a constrained fit:
!
!    projection      x_p = K K^T x_unconstrained
!    constrained fit x_c = K argmin_y || A K y - b ||
!
! The two agree only if A^T A acts as a multiple of the identity. In general the
! projection discards the information about how the residual varies inside the
! directions it removes, and can be arbitrarily bad. Measured on MoTe2 (122 force
! constants, 87 independent invariance relations, so a 35-dimensional kernel),
! with the relative residual ||Ax-b||/||b|| on the force equations:
!
!    unconstrained fit                    ~13 %
!    orthogonal projection on the kernel  ~3400 %
!    refit inside the kernel basis        ~35 %
!
! K, the orthonormal kernel basis returned by get_kernel, IS the elimination of
! the dependent force constants: with nker free parameters y, x = K y produces
! all dim_ac force constants at once, the eliminated ones included, so there is
! no separate back-substitution step. It is the same elimination one would get
! by row-reducing the constraint matrix, but in an orthonormal and therefore
! far better conditioned basis.
!
! Nothing in svd_ridge.f90, extratools.f90 or lasso.f90 is modified by this
! file; get_kernel, svd_set, project_on and lasso_extract are used as they are.
! Note that svd_set overwrites its matrix argument (svdcmp returns U in it), so
! the reduced matrix built here is a local copy and the caller's aforce is left
! untouched.
!
! K. Esfarjani, 2026
!===============================================================================
 subroutine particular_solution(m,n,c,d,svdcut,xp,resid)
!! Minimum-norm solution xp of the invariance rows C xp = d (C: m x n), by SVD with the
!! cut svdcut used for the kernel; xp is orthogonal to the kernel, so the solutions of
!! C x = d are x = xp + K y. Needed when some rows have a right-hand side: the Huang rows
!! of a stressed reference (stress.params). resid = max|C xp - d| (a check that the rows
!! are consistent).
 use constants, only : r15
 implicit none
 integer, intent(in) :: m,n
 real(r15), intent(in) :: c(m,n),d(m),svdcut
 real(r15), intent(out):: xp(n),resid
 real(r15), allocatable :: u(:,:),v(:,:),w(:),dd(:)
 integer j,mm
 mm = max(m,n)                ! svdcmp on a square-or-tall copy: zero rows added if m < n
 allocate(u(mm,n),v(n,n),w(n),dd(mm))
 u = 0 ; u(1:m,:) = c ; dd = 0 ; dd(1:m) = d
 call svdcmp(u,mm,n,w,v)
 xp = 0
 do j=1,n
    if (abs(w(j)) .gt. svdcut*maxval(abs(w))) xp = xp + v(:,j)*dot_product(u(:,j),dd)/w(j)
 enddo
 resid = maxval(abs(matmul(c,xp)-d))
 deallocate(u,v,w,dd)
 end subroutine particular_solution
!===============================================================================
 subroutine fit_kernel_basis(nrow,ncol,nker,a,b,kernel,svdcut,x,sigx,error,ermax,sig,fnsvd)
!! Constrained least squares. Minimises ||A x - b|| over the x that satisfy the
!! invariance relations exactly, by fitting the nker free parameters y of
!! x = K y and returning x.
!!   nrow  : number of force equations
!!   ncol  : number of force constants (dimension of x)
!!   nker  : dimension of the kernel = number of free parameters
!!   a,b   : force-displacement matrix and right-hand side (not modified)
!!   kernel: kernel(ncol,>=nker), orthonormal basis from get_kernel
!!   sigx  : standard error of each x(j): sqrt([K Cov(y) K^T]_jj), Cov(y) from svd_set (residual
!!           variance s^2 = ||A K y - b||^2/(nrow-nker))
 use constants, only : r15
 use ios, only : ulog
 implicit none
 integer, intent(in) :: nrow,ncol,nker
 real(r15), intent(in) :: a(nrow,ncol),b(nrow),kernel(ncol,nker),svdcut
 real(r15), intent(out):: x(ncol),sigx(ncol),error,ermax,sig
 character(len=*), intent(in) :: fnsvd
 real(r15), allocatable :: ared(:,:),y(:),sigred(:),vs(:,:),kvs(:,:)
 integer j

 write(ulog,*)'FIT_KERNEL_BASIS: constrained least squares in the kernel basis'
 write(ulog,*)'FIT_KERNEL_BASIS: rows,columns,free parameters=',nrow,ncol,nker

 if(nker.le.0) then
    write(ulog,*)'FIT_KERNEL_BASIS: kernel is empty; the invariances leave no'
    write(ulog,*)' free parameter. Check itrans/irot/ihuang and the FC ranges.'
    x=0 ; sigx=0 ; error=0 ; ermax=0 ; sig=0
    return
 endif

 allocate(ared(nrow,nker),y(nker),sigred(nker),vs(nker,nker))
! A K : the force equations expressed in the free parameters
 ared = matmul(a,kernel(:,1:nker))
! svd_set overwrites ared, which is why it is a local copy
 call svd_set(nrow,nker,ared,b,y,sigred,vs,svdcut,error,ermax,sig,fnsvd)
! back to the full set of force constants, eliminated ones included
 x = matmul(kernel(:,1:nker),y)
! Cov(x) = K vs vs^T K^T: standard errors from the rows of K vs
 deallocate(ared)
 allocate(kvs(ncol,nker))
 kvs = matmul(kernel(:,1:nker),vs)
 do j=1,ncol
    sigx(j)=sqrt(dot_product(kvs(j,:),kvs(j,:)))
 enddo

 write(ulog,*)'FIT_KERNEL_BASIS: done'
 deallocate(y,sigred,vs,kvs)

 end subroutine fit_kernel_basis
!===============================================================================
 subroutine lasso_support_errors(nrow,ncol,nker,a,b,kernel,x,svdcut,sigx)
!! Standard errors of a LASSO solution x (enforce_inv=2,3; 2026-11-06, user: sd was 0 there).
!! Support S as in lasso_constrained: |w_j x_j| > 1d-8 max, w_j = column rms of a (floored).
!! Least squares on S with the invariances exact: x + K N z, N = null space of the rows of K
!! off S (null_space_qr, as refit_support), by fit_kernel_basis on the basis K N; s^2 from the
!! residual of that refit. enforce_inv=3: x is that refit, so this is its standard error.
!! enforce_inv=2: the error the refit would have; neither includes the selection itself or
!! the LASSO shrinkage. x is not changed.
!! Side effects: fit_kernel_basis writes svd-lasso.dat; a NOTE is appended to it saying that its
!! percent deviation refers to the LASSO residual, not to the forces.
 use constants, only : r15
 use ios, only : ulog
 use lasso_constrained, only : null_space_qr
 implicit none
 integer, intent(in) :: nrow,ncol,nker
 real(r15), intent(in) :: a(nrow,ncol),b(nrow),kernel(ncol,nker),x(ncol),svdcut
 real(r15), intent(out):: sigx(ncol)
 real(r15), allocatable :: w(:),bt(:,:),nb(:,:),kn(:,:),dx(:)
 logical, allocatable :: sel(:)
 real(r15) error,ermax,sig
 integer i,j,m,p,ul,ios_

 sigx=0
 if(nker.le.0) return
 allocate(w(ncol),sel(ncol))
 do j=1,ncol
    w(j)=sqrt(dot_product(a(:,j),a(:,j))/nrow)
 enddo
 if(maxval(w).le.0) then
    w=1
 else
    w=max(w,1d-8*maxval(w))
 endif
 sel = abs(w*x) .gt. 1d-8*maxval(abs(w*x))
 m = count(.not.sel)
 allocate(nb(nker,nker))
 if(m.eq.0) then
    p=nker ; nb=0
    do j=1,nker ; nb(j,j)=1 ; enddo
 else
    allocate(bt(nker,m)) ; i=0
    do j=1,ncol
       if(sel(j)) cycle
       i=i+1 ; bt(:,i)=kernel(j,:)
    enddo
    call null_space_qr(nker,m,bt,1d-9,p,nb)
    deallocate(bt)
 endif
 write(ulog,'(a,i7,a,i7,a,i7)')'LASSO_SUPPORT_ERRORS: FCs kept',count(sel),' of',ncol, &
 &     ', free parameters of the refit on them',p
 if(p.gt.0) then
    allocate(kn(ncol,p),dx(ncol))
    kn = matmul(kernel,nb(:,1:p))
    call fit_kernel_basis(nrow,ncol,p,a,b-matmul(a,x),kn,svdcut,dx,sigx,error,ermax,sig,'svd-lasso.dat')
    write(ulog,'(a,g12.4)')'LASSO_SUPPORT_ERRORS: max |refit - LASSO| (not applied)=',maxval(abs(dx))
! the SVD above fits the LASSO residual b - A x (only for the error bars sigx): its "percent
! deviation" is |residual left| / |LASSO residual|, near 100 % by construction, not the fit error
    open(newunit=ul, file='svd-lasso.dat', status='unknown', position='append', iostat=ios_)
    if(ios_.eq.0) then
       write(ul,'(a)')' NOTE: the SVD in this file fits the LASSO residual b - A x_LASSO (error bars only).'
       write(ul,'(a)')' Its percent deviation is relative to that residual (~100 % by construction).'
       write(ul,'(a)')' The LASSO fit error is the log line "Relative residual ||F_dft-F_fit||/||F_dft||".'
       close(ul)
    endif
    deallocate(kn,dx)
 endif
 deallocate(w,sel,nb)

 end subroutine lasso_support_errors
!===============================================================================
 subroutine lasso_kernel_basis(nrow,ncol,nker,a,b,kernel,x0,nfold,nlam,epsratio,refit, &
 &                             x,mu_opt,nnz,uio)
!! LASSO on the force constants x themselves with the invariances exact
!! (x in x0 + range(kernel); x0 = particular solution, 0 unless some invariance rows have a
!! right-hand side, see particular_solution), then a constrained least-squares refit on the selected
!! terms if refit (enforce_inv=3); the L1 weight by nfold cross-validation of the
!! model returned (lasso_constrained.f90). nnz = number of force constants selected.
!! The refit removes the LASSO shrinkage; use it when the forces are accurate. With
!! noisy forces or too few snapshots it fits the selected terms to the noise:
!! enforce_inv=2 (no refit) is then the safer choice.
!! FOCEX_LASSO=old selects the previous method, LASSO on the kernel coefficients y
!! (lasso_kernel_basis_old): on the exact cubic model that one returned 98/80/376
!! non-zero FC2/FC3/FC4 for 11/20/43 true ones, and FC4 wrong.
 use constants, only : r15
 use ios, only : ulog
 use lasso_constrained, only : classo_cv, rw_v, mm_eps
 use svd_stuff, only : svdcut
 use params, only : lasso_rule, lasso_l2, include_fc, lasso_rw
 use svd_stuff, only : map, enforce_inv
 implicit none
 integer, intent(in) :: nrow,ncol,nker,nfold,nlam,uio
 real(r15), intent(in) :: a(nrow,ncol),b(nrow),kernel(ncol,nker),x0(ncol),epsratio
 logical, intent(in)   :: refit
 real(r15), intent(out):: x(ncol),mu_opt
 integer, intent(out)  :: nnz
 character(len=16) envv
 integer info, r, colrank(ncol)
 real(r15), allocatable :: xls(:), sls(:), w0(:), den(:), xprev(:)
 real(r15) err_ls, ermax_ls, sig_ls, sfloor
 integer nnz_prev, nadd, ndrop, j, nrw
 logical, allocatable :: sel_prev(:), sel_new(:)
 logical refit_eff

 call get_environment_variable('FOCEX_LASSO',envv)
 if(trim(envv).eq.'old') then
    write(ulog,*)'LASSO_KERNEL_BASIS: FOCEX_LASSO=old, LASSO on the kernel coefficients'
    write(*   ,*)'LASSO_KERNEL_BASIS: FOCEX_LASSO=old, LASSO on the kernel coefficients'
    if(refit) write(*,*)'WARNING: FOCEX_LASSO=old has no refit; enforce_inv=3 acts as 2'
! L1 on the kernel coefficients y of x = x0 + K y
    call lasso_kernel_basis_old(nrow,ncol,nker,a,b-matmul(a,x0),kernel,nfold,nlam,epsratio, &
 &       x,mu_opt,nnz,uio)
    x = x + x0
    return
 endif
 write(ulog,*)'LASSO_KERNEL_BASIS: constrained LASSO on the force constants + refit'
 if(nker.le.0) then
    write(ulog,*)'LASSO_KERNEL_BASIS: kernel is empty; nothing to fit'
    x=x0 ; nnz=0 ; mu_opt=0
    return
 endif
 colrank=0 ; info=0
 do r=1,8
    if(include_fc(r).ne.1) cycle
    colrank(info+1:min(ncol,info+map(r)%nkeptind))=r ; info=info+map(r)%nkeptind
 enddo
 if(info.ne.ncol) then
    write(ulog,*)'LASSO: FC counts per rank',info,' differ from',ncol,'; one prior width tau for all FCs'
    colrank=1
 endif
! ---- enforce_inv=5 (2026-12-04, user): penalty lam sum_j sqrt(|z_j| + e_j) on the standardised FCs z = w0 x,
! minimised by majorization-minimization at fixed lam (lasso_constrained mm_path), lam by cross-validation
! of the whole MM fit. e_j = max(w0_j s_j, sf): s_j the standard errors of the constrained least-squares
! fit on the same data, sf the floor of enforce_inv=4 (an FC below the SVD cut has s_j ~ 0).
 if(enforce_inv.eq.5) then
    allocate(xls(ncol),sls(ncol),w0(ncol),mm_eps(ncol))
    call fit_kernel_basis(nrow,ncol,nker,a,b-matmul(a,x0),kernel,svdcut,xls,sls,err_ls,ermax_ls,sig_ls,'svd-mmls.dat')
    do j=1,ncol
       w0(j) = sqrt(dot_product(a(:,j),a(:,j))/nrow)
    enddo
    if(maxval(w0).le.0) then
       w0 = 1
    else
       w0 = max(w0, 1d-8*maxval(w0))        ! the floor of classo_setup
    endif
    sfloor = max(sig_ls/100, sqrt(svdcut)) * sqrt(dot_product(b,b)/nrow) / sqrt(dble(nrow))
    if(sfloor.le.0) sfloor = 1d-12
    mm_eps = max(w0*sls, sfloor)
    write(ulog,'(a,es11.3,a,2es11.3)')'LASSO MM (enforce_inv=5): sqrt penalty, floor sf =',sfloor, &
 &       '; e_j min, max',minval(mm_eps),maxval(mm_eps)
    write(*   ,'(a,es11.3,a,2es11.3)')'LASSO MM (enforce_inv=5): sqrt penalty, floor sf =',sfloor, &
 &       '; e_j min, max',minval(mm_eps),maxval(mm_eps)
    if(uio.gt.0) write(uio,'(a,es11.3)')'# enforce_inv=5: MM on lam sum sqrt(|z|+e), floor sf =',sfloor
 endif
! test switch (2026-12-04): FOCEX_MM_NOREFIT=1 returns the MM solution itself (CV on its own held-out error)
 refit_eff = refit
 call get_environment_variable('FOCEX_MM_NOREFIT',envv)
 if(enforce_inv.eq.5 .and. trim(envv).eq.'1') then
    refit_eff = .false.
    write(ulog,*)'LASSO MM: FOCEX_MM_NOREFIT=1, no refit: the MM solution is returned'
    write(*   ,*)'LASSO MM: FOCEX_MM_NOREFIT=1, no refit: the MM solution is returned'
 endif
 call classo_cv(nrow,ncol,nker,a,b,kernel,x0,svdcut,nfold,nlam,epsratio,1d-10,300,refit_eff, &
 &    x,mu_opt,nnz,info,uio,lasso_rule,colrank,lasso_l2)
 if(enforce_inv.eq.5) then
    write(ulog,'(a,i6,a,es11.3,a,i2)')'LASSO MM: force constants selected=',nnz,'  lam=',mu_opt,'  info=',info
    deallocate(xls,sls,w0,mm_eps)
 endif
! ---- reweighted L1 (enforce_inv=4; default.params line 9 = number of rounds, 0/absent = 3; 2026-12-02, user)
! Round r: extra column weights v_j = 1/sqrt(w0_j |x_j| + max(w0_j s_j, sf)), x from round r-1, s the standard errors of
! the constrained least-squares fit on the same data, w0 the column rms (the LASSO's own scaling, so that the
! L_1/2-type penalty sqrt(|z| + w0 s) acts on the standardised FCs z = w0 x); v normalised to mean 1. Every
! round is the same convex constrained LASSO with its own cross-validation; terms still vanish exactly.
 nrw = 0
 if(enforce_inv.eq.4) nrw = merge(lasso_rw, 3, lasso_rw.gt.0)
 if(nrw.gt.0) then
    allocate(xls(ncol),sls(ncol),w0(ncol),den(ncol),xprev(ncol),sel_prev(ncol),sel_new(ncol),rw_v(ncol))
    call fit_kernel_basis(nrow,ncol,nker,a,b-matmul(a,x0),kernel,svdcut,xls,sls,err_ls,ermax_ls,sig_ls,'svd-rwls.dat')
    xls = xls + x0
    do j=1,ncol
       w0(j) = sqrt(dot_product(a(:,j),a(:,j))/nrow)
    enddo
    if(maxval(w0).le.0) then
       w0 = 1
    else
       w0 = max(w0, 1d-8*maxval(w0))        ! the floor of classo_setup
    endif
    sfloor = max(sig_ls/100, sqrt(svdcut)) * sqrt(dot_product(b,b)/nrow) / sqrt(dble(nrow))
    if(sfloor.le.0) sfloor = 1d-12
    write(ulog,'(a,es11.3,a,i6,a)')'LASSO reweighting: floor of w0_j s_j =',sfloor,' (noise/sqrt(N), N=',nrow,')'
    write(ulog,'(a,i3,a,f9.3,a)')'LASSO reweighting:',nrw,' rounds; least-squares fit for s_j: residual',sig_ls,' %'
    write(*   ,'(a,i3,a,f9.3,a)')'LASSO reweighting:',nrw,' rounds; least-squares fit for s_j: residual',sig_ls,' %'
    if(uio.gt.0) write(uio,'(a,i3,a)')'# reweighted L1:',nrw,' rounds after the standard LASSO above'
    do r=1,nrw
       xprev = x ; nnz_prev = nnz
       sel_prev = abs(w0*xprev).gt.1d-8*maxval(abs(w0*xprev))
! floor of the error term (2026-12-02, user): w0_j s_j is the standard error of the standardised FC z_j; it is
! ~0 for FCs that live in directions below the SVD cut (p > m, or exact forces), which made their weight ~1e6
! times the others and forbade them. No standardised FC is known better than sf = noise/sqrt(N): the error of
! one parameter fitted alone to N rows of rms-1 column with force noise sigma_F (relative: the measured
! residual of the least-squares fit, at least line 2's force error).
       den = w0*abs(xprev) + max(w0*sls, sfloor)
       rw_v = 1/sqrt(den)
       rw_v = rw_v*ncol/sum(rw_v)            ! mean 1: lam/lam_max keeps its meaning
       write(ulog,'(a,i3,a,2es11.3)')'LASSO reweighting round',r,': weights min, max',minval(rw_v),maxval(rw_v)
       if(uio.gt.0) write(uio,'(a,i3,a,2es11.3)')'# reweighted round',r,': weights min, max',minval(rw_v),maxval(rw_v)
       call classo_cv(nrow,ncol,nker,a,b,kernel,x0,svdcut,nfold,nlam,epsratio,1d-10,300,refit, &
 &          x,mu_opt,nnz,info,uio,lasso_rule,colrank,lasso_l2)
       sel_new = abs(w0*x).gt.1d-8*maxval(abs(w0*x))
       nadd = count(sel_new .and. .not.sel_prev) ; ndrop = count(sel_prev .and. .not.sel_new)
       write(ulog,'(a,i3,a,i6,a,i6,a,i6,a,i6,a,es11.3)')'LASSO reweighting round',r,': selected',nnz,' (was',nnz_prev, &
 &          '; added',nadd,', dropped',ndrop,')  lam=',mu_opt
       write(*   ,'(a,i3,a,i6,a,i6,a,i6,a,i6,a)')'LASSO reweighting round',r,': selected',nnz,' (was',nnz_prev, &
 &          '; added',nadd,', dropped',ndrop,')'
       if(nadd.eq.0 .and. ndrop.eq.0 .and. r.gt.1) then
          write(ulog,*)'LASSO reweighting: support unchanged, stopping'
          write(*   ,*)'LASSO reweighting: support unchanged, stopping'
          exit
       endif
    enddo
    deallocate(rw_v,xls,sls,w0,den,xprev,sel_prev,sel_new)
 endif
 if(lasso_l2.gt.0) write(ulog,*)'LASSO: L2 (ridge) term on, tau = ',lasso_l2,' x rms of each rank (default.params line 7)' 
 if(lasso_rule.eq.1) write(ulog,*)'LASSO: lam by the noise test (default.params line 6 = 1), see lasso.dat'
 if(lasso_rule.eq.1) write(*   ,*)'LASSO: lam by the noise test (default.params line 6 = 1), see lasso.dat' 
 write(ulog,'(a,i6,a,i6,a,es12.4,a,i2)')'LASSO: force constants selected=',nnz,' of ',ncol, &
 &    '  lam=',mu_opt,'  info=',info
 write(*   ,'(a,i6,a,i6,a,i2)')'LASSO: force constants selected=',nnz,' of ',ncol,'  info=',info
 if(info.eq.2) then
    write(ulog,*)'WARNING: LASSO: the interior point did not converge at some lam (see above)'
    write(*   ,*)'WARNING: LASSO: the interior point did not converge at some lam (see above)'
 elseif(info.eq.3) then
    write(ulog,*)'WARNING: LASSO: the CV minimum is at the smallest lam of the grid (epsratio too large?)'
    write(*   ,*)'WARNING: LASSO: the CV minimum is at the smallest lam of the grid (epsratio too large?)'
 elseif(info.eq.1) then
    write(ulog,*)'WARNING: LASSO: W K is rank deficient'
    write(*   ,*)'WARNING: LASSO: W K is rank deficient'
 endif

 end subroutine lasso_kernel_basis
!===============================================================================
 subroutine lasso_kernel_basis_old(nrow,ncol,nker,a,b,kernel,nfold,nlam,epsratio, &
 &                             x,mu_opt,nnz,uio)
!! Same as fit_kernel_basis but the reduced problem is solved by LASSO instead
!! of by SVD, so that the free parameters the data does not support are set to
!! zero. The invariances still hold exactly, since x = K y for whatever y.
!!
!! Caveat worth keeping in mind: the sparsity is in the free parameters y, not
!! in the force constants x. x = K y is a dense combination, so a sparse y does
!! not by itself mean few non-zero force constants. Making x itself sparse while
!! keeping the invariances exact is a generalized-lasso problem and is not what
!! this routine solves.
 use constants, only : r15
 use ios, only : ulog
 implicit none
 integer, intent(in) :: nrow,ncol,nker,nfold,nlam,uio
 real(r15), intent(in) :: a(nrow,ncol),b(nrow),kernel(ncol,nker),epsratio
 real(r15), intent(out):: x(ncol),mu_opt
 integer, intent(out)  :: nnz
 real(r15), allocatable :: ared(:,:),y(:)

 write(ulog,*)'LASSO_KERNEL_BASIS: LASSO in the kernel basis'

 if(nker.le.0) then
    write(ulog,*)'LASSO_KERNEL_BASIS: kernel is empty; nothing to fit'
    x=0 ; nnz=0 ; mu_opt=0
    return
 endif

 allocate(ared(nrow,nker),y(nker))
 ared = matmul(a,kernel(:,1:nker))
! nhom=0: there are no constraint rows left, they are built into the basis
 call lasso_extract(nrow,nker,ared,b,0,nfold,nlam,epsratio,y,mu_opt,nnz,uio)
 x = matmul(kernel(:,1:nker),y)

 write(ulog,*)'LASSO_KERNEL_BASIS: non-zero free parameters=',nnz,' of ',nker
 deallocate(ared,y)

 end subroutine lasso_kernel_basis_old
!===============================================================================
