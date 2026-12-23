!******************************************************************************
! FC2 disorder from the residual of the force fit (user, 2026-12-03).
!
! Model: on top of the fitted FC2 every FC2 pair b (a "directed" pair: atom tau of cell 0 and its neighbour,
! one FC2 term of the groups map(2)%gr) carries a zero-mean central spring fluctuation dk_b n_b n_b^T,
! independent between bonds and of the displacements, with variance s2(g) shared by all bonds of the class g
! (orbit of bonds; an FC2 group is an orbit of tensor components, so the groups that share a bond are merged).
! The fitted FC2 is then the average one and the fluctuation is in the
! residual R = F_dft - F_fit. On the force row (snapshot, atom i, alpha):
!     E[R_ia^2 | u] = sum_g s2(g) X_g(ia) + s0 + c4 Y(ia),
!     X_g(ia) = sum_{b from i in group g} (n_b . (u_j - u_i))^2 n_ba^2 ,  Y(ia) = sum_b (n_b . (u_j - u_i))^4 n_ba^2
! s0 takes up displacement-independent noise (SCF), c4 part of the anharmonicity missing from the model.
! s2, s0, c4 >= 0 from the squared residuals by non-negative least squares (Lawson-Hanson on the
! normal equations; columns scaled to unit norm).
!
! Everything in the residual that grows like u^2 is put into FC2 disorder: in general the result is an
! UPPER BOUND to force-constant-disorder scattering; it is the physical value only when the disorder is
! real (e.g. spin disorder in DLM snapshots). The fit also absorbs part of the fluctuation (p/m of it for
! uniform leverage): reported, not corrected.
!
! Output fc2_disorder.dat: THERMACOND disorder patterns (format 2), one per bond, for the Fermi-golden-rule rate
!     1/tau = pi/(2 N w^2) sum_l' delta(w-w') sum_{bonds b} s2_b |n.DW_b(l')|^2 |n.DW_b(l)|^2 ,
! each bond one pattern of weight 1 with elements -sqrt(s2_b) n_a n_b (THERMACOND adds transposes and on-site terms).
! Units: eV, Angstrom (s2 in (eV/A^2)^2).
!******************************************************************************
 module fc2_disorder
 use constants, only : r15
 implicit none
 private
 public :: fcd_add_file, fcd_fit, fcd_trim

 ! pairs: one entry per directed primitive pair (tau1 in cell 0, neighbour atom index iat2 of atompos)
 ! class = orbit of bonds: FC2 groups are orbits of tensor COMPONENTS, so one pair is in several groups (xx-type,
 ! xy-type, ...); groups sharing a pair, in either direction, are merged (union-find): one spring variance per bond orbit
 integer, save :: npair = 0, ncls = 0
 integer, allocatable, save :: pg(:), pgr(:), pt1(:), pt2(:)  ! class, first FC2 group, tau of atom 1, atom index of atom 2
 real(r15), allocatable, save :: pn(:,:), pd(:)          ! unit vector 1->2 (Cartesian), length
 ! per snapshot (all FORCEDISP files, in the order of the force rows): displacements, and its file
 integer, save :: nsnap = 0, nfile = 0
 integer, allocatable, save :: snap_file(:), snap_off(:) ! file of the snapshot, offset into dsp
 real(r15), allocatable, save :: dsp(:,:)                ! (3, sum over snapshots of natom_super_cell)
 ! per file: supercell size and for each supercell atom its pair partners
 integer, allocatable, save :: f_nsc(:), f_off(:)        ! atoms, offset into the partner lists
 integer, allocatable, save :: b_start(:), b_j(:), b_p(:)  ! per sc atom (global index): first partner; partner sc atom, pair
 integer, save :: nb_tot = 0, nsc_tot = 0
 logical, save :: active = .false.

 contains

!------------------------------------------------------------------------------
 subroutine fcd_add_file(ncfg)
!! Called in the FORCEDISP loop of focex.f90 after each file's snapshots are read, while atom_sc and displ
!! describe this supercell. Stores what the residual regression (fcd_fit) needs once the fit is done:
!! the displacements of every snapshot and, for every supercell atom, its FC2 bond partners.
!! In:  ncfg (integer) number of snapshots in this FORCEDISP file.
!! Uses (module atoms_force_constants): natom_super_cell, displ(3,natom_super_cell,ncfg) (A, from equilibrium),
!!      atom_sc(:)%cell (tau, n) of each supercell atom; iatomcell, iatomcell0 of the FC2 neighbours.
!! Side effects (module fc2_disorder): on the first call make_pairs (pair list, classes); appends to dsp,
!!      snap_file, snap_off, f_nsc, f_off, b_start, b_j, b_p; sets active. Does nothing unless FC2 is fitted.
 use atoms_force_constants, only : natom_super_cell, displ, atom_sc, iatomcell, iatomcell0
 use params, only : include_fc
 implicit none
 integer, intent(in) :: ncfg
 integer i,k,nsc,tau,nj(3),jsc,c,nb_new,off
 real(r15), allocatable :: rtmp(:,:)

 if (include_fc(2).ne.1) return
 active = .true.
 if (npair.eq.0) call make_pairs()
 nsc = natom_super_cell
 nfile = nfile+1
 call grow_i(f_nsc,nfile) ; call grow_i(f_off,nfile)
 f_nsc(nfile) = nsc ; f_off(nfile) = nsc_tot
! partners of every supercell atom
 nb_new = 0
 do i=1,nsc
    do k=1,npair
       if (pt1(k).eq.atom_sc(i)%cell%tau) nb_new = nb_new+1
    enddo
 enddo
 call grow_i(b_start,nsc_tot+nsc+1) ; call grow_i(b_j,nb_tot+nb_new) ; call grow_i(b_p,nb_tot+nb_new)
 c = nb_tot
 do i=1,nsc
    b_start(nsc_tot+i) = c+1
    tau = atom_sc(i)%cell%tau
    do k=1,npair
       if (pt1(k).ne.tau) cycle
       nj = iatomcell(:,pt2(k)) + atom_sc(i)%cell%n
       call findatom_sc(nj,iatomcell0(pt2(k)),jsc)
       if (jsc.le.0) then
          write(*,*)'FC2_DISORDER: partner not found in the supercell, file ',nfile,' atom ',i,' pair ',k
          stop
       endif
       c = c+1 ; b_j(c) = jsc ; b_p(c) = k
    enddo
 enddo
 b_start(nsc_tot+nsc+1) = c+1
 nb_tot = c ; nsc_tot = nsc_tot+nsc
! displacements of the snapshots
 off = 0 ; if (allocated(dsp)) off = size(dsp,2)
 allocate(rtmp(3,off+nsc*ncfg))
 if (off.gt.0) rtmp(:,1:off) = dsp
 do k=1,ncfg
    rtmp(:,off+(k-1)*nsc+1:off+k*nsc) = displ(:,1:nsc,k)
 enddo
 call move_alloc(rtmp,dsp)
 call grow_i(snap_file,nsnap+ncfg) ; call grow_i(snap_off,nsnap+ncfg)
 do k=1,ncfg
    snap_file(nsnap+k) = nfile ; snap_off(nsnap+k) = off+(k-1)*nsc
 enddo
 nsnap = nsnap+ncfg
 end subroutine fcd_add_file

!------------------------------------------------------------------------------
 subroutine fcd_trim(keep)
!! removes snapshots from the stored list (focex.f90, after the first fit: snapshots with too large force errors
!! are left out of the second fit, and fcd_fit must see the same rows as the fit).
!! In: keep(:) (logical, one per snapshot in the order of the force rows) .false. = removed.
!! Side effects (module fc2_disorder): snap_file, snap_off compacted, nsnap lowered; dsp keeps the removed
!!      snapshots' displacements (they are reached only through snap_off).
 logical, intent(in) :: keep(:)
 integer i,k
 if (.not.active .or. size(keep).ne.nsnap) return
 k = 0
 do i=1,nsnap
    if (keep(i)) then
       k = k+1 ; snap_file(k) = snap_file(i) ; snap_off(k) = snap_off(i)
    endif
 enddo
 nsnap = k
 end subroutine fcd_trim

!------------------------------------------------------------------------------
 subroutine make_pairs()
!! Builds the list of distinct directed FC2 pairs (atom tau1 of cell 0 -> neighbour atom iat2 of atompos),
!! on-site terms left out, and their classes. FC2 groups are orbits of tensor components, so one pair belongs to
!! several groups; groups that share a pair or its reverse (atom 2 -> atom 1, cell -n) are merged by
!! union-find, and each merged set is one class = one orbit of bonds = one spring variance.
!! No arguments. Uses map(2)%gr(g)%iat (svd_stuff), atompos, iatomcell, iatomcell0 (atoms_force_constants).
!! Out (module): npair, ncls; pt1(ip) tau of atom 1, pt2(ip) atom index of atom 2, pg(ip) class, pgr(ip) first
!!      FC2 group (label), pn(3,ip) unit vector 1->2 (Cartesian), pd(ip) distance (A).
 use atoms_force_constants, only : atompos, iatomcell, iatomcell0
 use svd_stuff, only : map
 implicit none
 integer g,t,k,a1,a2,ip,n,ng,r1,r2
 real(r15) d(3),r
 integer, allocatable :: a_(:),b_(:),g_(:),par(:),cid(:)
 ng = map(2)%ngr
 n = 0
 do g=1,ng ; n = n+map(2)%nt(g) ; enddo
 allocate(a_(n),b_(n),g_(n),par(ng),cid(ng))
 do g=1,ng ; par(g) = g ; enddo
 npair = 0
 do g=1,ng
    do t=1,map(2)%nt(g)
       a1 = map(2)%gr(g)%iat(1,t) ; a2 = map(2)%gr(g)%iat(2,t)
       if (a1.eq.a2) cycle                      ! on-site term: fixed by the sum rule, no spring
! the groups also hold the transposed terms, whose first atom is outside cell 0: those bonds are listed
! from cell 0 already (as the reverse pair), so only first atoms of the primitive cell are taken
       if (iatomcell0(a1).ne.a1 .or. any(iatomcell(:,a1).ne.0)) cycle
       ip = 0
       do k=1,npair
          if (a_(k).eq.a1 .and. b_(k).eq.a2) then ; ip = k ; exit ; endif
       enddo
       if (ip.eq.0) then
          npair = npair+1 ; a_(npair) = a1 ; b_(npair) = a2 ; g_(npair) = g
       else
          call unite(g_(ip),g)
       endif
    enddo
 enddo
! a pair and its reverse (atom 2 -> atom 1, cell -n) are the same bond
 do ip=1,npair
    do k=1,npair
       if (a_(k).eq.iatomcell0(b_(ip)) .and. iatomcell0(b_(k)).eq.a_(ip) .and. &
 &         all(iatomcell(:,b_(k)).eq.-iatomcell(:,b_(ip)))) then
          call unite(g_(ip),g_(k)) ; exit
       endif
    enddo
 enddo
 cid = 0 ; ncls = 0
 allocate(pg(npair),pgr(npair),pt1(npair),pt2(npair),pn(3,npair),pd(npair))
 do ip=1,npair
    r1 = root(g_(ip))
    if (cid(r1).eq.0) then ; ncls = ncls+1 ; cid(r1) = ncls ; endif
    pg(ip) = cid(r1) ; pgr(ip) = g_(ip) ; pt1(ip) = a_(ip) ; pt2(ip) = b_(ip)
    d = atompos(:,pt2(ip)) - atompos(:,pt1(ip)) ; r = sqrt(sum(d*d))
    pd(ip) = r ; pn(:,ip) = d/r
 enddo
 deallocate(a_,b_,g_,par,cid)

 contains

 integer function root(x)
!! union-find: representative (root) of group x. In: x group index. Uses par of make_pairs.
 integer, intent(in) :: x
 root = x
 do while (par(root).ne.root) ; root = par(root) ; enddo
 end function root

 subroutine unite(x,y)
!! union-find: merge the sets of groups x and y (the smaller root becomes the parent). In: x, y group indices.
 integer, intent(in) :: x,y
 r1 = root(x) ; r2 = root(y)
 if (r1.ne.r2) par(max(r1,r2)) = min(r1,r2)
 end subroutine unite

 end subroutine make_pairs

!------------------------------------------------------------------------------
 subroutine fcd_fit(nrow,ncol,a,b,x,peff,fn)
!! FC2 disorder from the fit residual, called after the force fit (both enforce_inv branches of focex.f90).
!! The residual of each force row is r = A x - b; its square is regressed by NNLS on
!!   E[r^2] = sum_c s2(c) X_c + s0 + c4 Y   (X_c, Y: see features),
!! s2(c) = spring variance of bond class c ((eV/A^2)^2), s0 = displacement-independent noise ((eV/A)^2),
!! c4 = part of the missing anharmonicity. Standard errors from the regression (free set), residual shares.
!! Writes fn in the THERMACOND disorder-pattern format 2: one pattern per physical bond, weight 1, elements
!! -sqrt(s2) n_a n_b (the bond's class variance; transposes and on-site terms added by THERMACOND).
!! In:  nrow, ncol (integer): size of the force-row matrix; a(nrow,ncol): force rows (aforce), b(nrow): -F_dft
!!      (bforce), x(ncol): fitted FCs; rows ordered (snapshot, supercell atom, alpha) as in
!!      set_force_displacement_matrix; peff (real): number of free fit parameters, reported as peff/m only;
!!      fn (character): output file name (fc2_disorder.dat).
!! Out: file fn; log lines. Skipped (log message) if nrow does not match the stored snapshots.
 use atoms_force_constants, only : iatomcell, iatomcell0
 use svd_stuff, only : map
 use ios, only : ulog
 implicit none
 integer, intent(in) :: nrow,ncol
 real(r15), intent(in) :: a(nrow,ncol),b(nrow),x(ncol),peff
 character(*), intent(in) :: fn
 integer ng,ncl,ip,s,i,al,row,f,nsc,ig,c,k,j,u,cl,it
 integer, allocatable :: gcl(:)             ! class (column) of each FC2 group, 0 if the group has no pair
 real(r15), allocatable :: G(:,:),h(:),feat(:),cn(:),beta(:),sd(:),Ginv(:,:)
 real(r15) r,y,du(3),pr,yy,sumy,sumfit(3),ssr,ymean,var_y,tot
 logical, allocatable :: free(:)
 integer nrow_used,npat
 integer, allocatable :: rev(:)
 logical, allocatable :: keep(:)
 real(r15) s2b

 if (.not.active) return
 if (nrow.ne.3*nsc_check()) then
    write(ulog,*)'FC2_DISORDER: force rows ',nrow,' do not match the stored snapshots ',3*nsc_check(),': skipped'
    write(*,*)'FC2_DISORDER: force rows do not match the stored snapshots: skipped'
    return
 endif
! classes = FC2 groups that have pairs; columns: classes, then s0, then c4
 ng = ncls                                  ! classes = bond orbits (make_pairs); gcl kept as the identity
 allocate(gcl(ng)) ; ncl = ng
 do ip=1,ng ; gcl(ip) = ip ; enddo
 c = ncl+2
 allocate(G(c,c),h(c),feat(c),cn(c),beta(c),sd(c),free(c),Ginv(c,c))
 G = 0 ; h = 0 ; sumy = 0 ; yy = 0
! pass 1: normal equations of  r^2 = sum_c feat_c beta_c
 row = 0
 do s=1,nsnap
    f = snap_file(s) ; nsc = f_nsc(f)
    do i=1,nsc
       do al=1,3
          row = row+1
          r = dot_product(a(row,:),x) - b(row)
          y = r*r
          call features(s,i,al,ncl,gcl,feat)
          do k=1,c
             h(k) = h(k)+feat(k)*y
             G(:,k) = G(:,k)+feat*feat(k)
          enddo
          sumy = sumy+y ; yy = yy+y*y
       enddo
    enddo
 enddo
 nrow_used = row
! scale columns to unit norm, solve the NNLS, unscale
 do k=1,c ; cn(k) = sqrt(max(G(k,k),tiny(1d0))) ; enddo
 do k=1,c ; G(:,k) = G(:,k)/cn/cn(k) ; h(k) = h(k)/cn(k) ; enddo
 call nnls_gram(c,G,h,beta,free,it)
! residual sum of squares of the regression: sum (y - f.beta)^2 = yy - 2 h.beta + beta.G.beta (scaled)
 ssr = yy - 2*dot_product(h,beta) + dot_product(beta,matmul(G,beta))
 ymean = sumy/nrow_used
 var_y = max(ssr,0d0)/max(nrow_used-count(free),1)
! standard errors on the free set (scaled G restricted), then unscale
 sd = 0
 call inv_free(c,G,free,Ginv)
 do k=1,c
    if (free(k)) sd(k) = sqrt(max(Ginv(k,k),0d0)*var_y)
 enddo
 beta = beta/cn ; sd = sd/cn
! shares of the mean squared residual: disorder (classes), noise s0, anharmonic c4
 sumfit = 0
 row = 0
 do s=1,nsnap
    nsc = f_nsc(snap_file(s))
    do i=1,nsc
       do al=1,3
          row = row+1
          call features(s,i,al,ncl,gcl,feat)
          sumfit(1) = sumfit(1)+dot_product(feat(1:ncl),beta(1:ncl))
          sumfit(2) = sumfit(2)+feat(ncl+1)*beta(ncl+1)
          sumfit(3) = sumfit(3)+feat(ncl+2)*beta(ncl+2)
       enddo
    enddo
 enddo
 tot = max(sumy,tiny(1d0))
! write: THERMACOND disorder-pattern file (format 2), one pattern per physical bond (the directed pair whose
! reverse comes later in the canonical order is skipped); the bond's variance = mean of its two directed classes.
! Pattern = xi K_b with <xi^2> = 1 and K_b = sqrt(s2) n n^T: element -sqrt(s2) n_a n_b between (0,tau1,a) and
! (R,tau2,b); THERMACOND adds the transpose and the on-site terms (acoustic sum rule).
 allocate(rev(npair),keep(npair))
 do ip=1,npair
    rev(ip) = 0
    do k=1,npair
       if (pt1(k).eq.iatomcell0(pt2(ip)) .and. iatomcell0(pt2(k)).eq.pt1(ip) .and. &
 &         all(iatomcell(:,pt2(k)).eq.-iatomcell(:,pt2(ip)))) then ; rev(ip) = k ; exit ; endif
    enddo
    keep(ip) = .true.
    if (rev(ip).gt.0) keep(ip) = canon(ip,rev(ip))
 enddo
 npat = 0
 do ip=1,npair
    if (.not.keep(ip)) cycle
    s2b = bond_s2(ip)
    if (s2b.gt.0) npat = npat+1
 enddo
 open(newunit=u,file=fn,status='replace')
 write(u,'(a)')'# DISORDER PATTERNS (THERMACOND, format 2), written by FOCEX: FC2 disorder from the residual of the force fit.'
 write(u,'(a)')'# Model: independent central springs dk n n^T on the FC2 bonds, variance s2 per bond orbit (symmetry class), from'
 write(u,'(a)')'# <R^2> = sum_g s2 X_g + s0 + c4 Y (NNLS). Everything in the residual that grows like u^2 is taken as disorder:'
 write(u,'(a)')'# an UPPER BOUND to the scattering unless the disorder is physical (e.g. spin disorder).'
 write(u,'(a,2i10,a,f9.5)')'#   force rows, snapshots =',nrow_used,nsnap,'   p_eff/m =',peff/max(nrow_used,1)
 write(u,'(a,es12.4,a,3f8.4)')'#   <R^2> =',ymean,' (eV/A)^2;  shares: disorder, noise s0, anharmonic c4 =',sumfit/tot
 write(u,'(a,2es12.4)')'#   s0 (eV/A)^2, c4 =',beta(ncl+1),beta(ncl+2)
 write(u,'(a)')'#   class  FC2group  s2 (eV/A^2)^2   sd(s2)   rms dk (eV/A^2)   distance (A)'
 do ig=1,ng
    cl = gcl(ig) ; if (cl.eq.0) cycle
    do ip=1,npair ; if (pg(ip).eq.ig) exit ; enddo
    write(u,'(a,2i8,3es13.5,f11.5)')'#',ig,pgr(ip),beta(cl),sd(cl),sqrt(beta(cl)),pd(ip)
 enddo
 write(u,'(a)')'# format | number of patterns | then per pattern: index, weight <xi^2>, number of terms, label;'
 write(u,'(a)')'#   F tau1 alpha tau2 beta n1 n2 n3 dPhi (eV/A^2): FC2 change between (cell 0,tau1,alpha) and (cell n,tau2,beta),'
 write(u,'(a)')'#     n in primitive vectors as in fc2.dat; transpose and on-site (sum rule) terms added by THERMACOND'
 write(u,'(a)')'#   M tau dm/m: mass change of atom tau'
 write(u,'(i3)') 2
 write(u,'(i8)') npat
 k = 0
 do ip=1,npair
    if (.not.keep(ip)) cycle
    s2b = bond_s2(ip)
    if (s2b.le.0) cycle
    k = k+1
    write(u,'(i8,f6.2,i4,a,i6,a,i6,a,f9.5,a)') k,1.0,9,'   spring, bond class',pg(ip),' (FC2 group',pgr(ip),'), d =',pd(ip),' A'
    do i=1,3 ; do j=1,3
       write(u,'(a,2(i5,i2),3i4,es16.7)')'F',pt1(ip),i,iatomcell0(pt2(ip)),j,iatomcell(:,pt2(ip)),-sqrt(s2b)*pn(i,ip)*pn(j,ip)
    enddo ; enddo
 enddo
 close(u)
 write(ulog,'(a,i5,a,i7,a)')'FC2_DISORDER: ',ncl,' classes, ',npat,' bond patterns -> '//trim(fn)
 write(ulog,'(a,es12.4,a,3f8.4)')'FC2_DISORDER: <R^2>=',ymean,' (eV/A)^2; shares disorder, noise, anharmonic =',sumfit/tot
 write(*,'(a,3f8.4,a)')' FC2_DISORDER: residual shares disorder/noise/anharmonic =',sumfit/tot,' -> '//trim(fn)
 deallocate(rev,keep)
 deallocate(gcl,G,h,feat,cn,beta,sd,free,Ginv)

 contains

 integer function nsc_check()
!! total number of supercell atoms over all stored snapshots (= force rows / 3). No arguments.
 integer q
 nsc_check = 0
 do q=1,nsnap ; nsc_check = nsc_check+f_nsc(snap_file(q)) ; enddo
 end function nsc_check

 logical function canon(p1,p2)
!! .true. if the directed pair p1 is the one written for its bond (p2 = its reverse): smaller tau first, then
!! (same tau) the cell vector of atom 2 lexicographically positive. In: p1, p2 pair indices.
 integer, intent(in) :: p1,p2
 integer q,nv(3)
 if (pt1(p1).ne.iatomcell0(pt2(p1))) then
    canon = pt1(p1).lt.iatomcell0(pt2(p1)) ; return
 endif
 nv = iatomcell(:,pt2(p1)) ; canon = .false.
 do q=1,3
    if (nv(q).ne.0) then ; canon = nv(q).gt.0 ; return ; endif
 enddo
 canon = p1.le.p2
 end function canon

 real(r15) function bond_s2(p1)
!! variance s2 ((eV/A^2)^2) of the bond of directed pair p1: mean of the class of p1 and of its reverse (the same
!! class since make_pairs merges them). In: p1 pair index. Uses beta, gcl, rev of fcd_fit.
 integer, intent(in) :: p1
 bond_s2 = beta(gcl(pg(p1)))
 if (rev(p1).gt.0) bond_s2 = 0.5_r15*(bond_s2 + beta(gcl(pg(rev(p1)))))
 end function bond_s2

 end subroutine fcd_fit

!------------------------------------------------------------------------------
 subroutine features(s,i,al,ncl,gcl,feat)
!! Regressors of one force row (snapshot s, supercell atom i, direction al):
!!   feat(c) = X_c = sum over bonds b of i in class c of (n_b.(u_j - u_i))^2 n_b(al)^2   (A^2),
!!   feat(ncl+1) = 1 (noise), feat(ncl+2) = Y = sum over all bonds of i of (n_b.(u_j - u_i))^4 n_b(al)^2 (A^4).
!! In:  s snapshot, i supercell atom (index in its supercell), al direction (1-3), ncl number of classes,
!!      gcl(:) column of each class. Out: feat(ncl+2). Uses dsp, b_start, b_j, b_p, pn, pg.
 implicit none
 integer, intent(in) :: s,i,al,ncl,gcl(:)
 real(r15), intent(out) :: feat(ncl+2)
 integer f,ig,k,j,ip,o
 real(r15) du(3),pr,w
 feat = 0 ; feat(ncl+1) = 1
 f = snap_file(s) ; o = snap_off(s)
 ig = f_off(f)+i
 do k=b_start(ig),b_start(ig+1)-1
    j = b_j(k) ; ip = b_p(k)
    du = dsp(:,o+j) - dsp(:,o+i)
    pr = dot_product(pn(:,ip),du)
    w = pn(al,ip)**2
    feat(gcl(pg(ip))) = feat(gcl(pg(ip))) + pr*pr*w
    feat(ncl+2) = feat(ncl+2) + pr**4*w
 enddo
 end subroutine features

!------------------------------------------------------------------------------
 subroutine nnls_gram(n,G,h,x,P,it)
!! Non-negative least squares on the normal equations (Lawson-Hanson active set): minimises x.G.x/2 - h.x
!! subject to x >= 0, which is min |X x - y|^2 with G = X^T X, h = X^T y.
!! In:  n number of unknowns; G(n,n) symmetric positive semidefinite; h(n).
!! Out: x(n) solution; P(n) .true. for the free (positive) unknowns; it number of outer iterations.
 implicit none
 integer, intent(in) :: n
 real(r15), intent(in) :: G(n,n),h(n)
 real(r15), intent(out) :: x(n)
 logical, intent(out) :: P(n)
 integer, intent(out) :: it
 real(r15) w(n),z(n),alpha,tol
 integer j,k,inner
 x = 0 ; P = .false. ; it = 0
 tol = 1d-12*max(maxval(abs(h)),1d-300)
 do
    w = h - matmul(G,x)
    if (all(P) .or. maxval(merge(-huge(1d0),w,P)).le.tol) exit
    j = maxloc(merge(-huge(1d0),w,P),1)
    P(j) = .true.
    do inner=1,3*n
       call solve_sub(n,G,h,P,z)
       if (all(z.gt.0 .or. .not.P)) exit
       alpha = huge(1d0)
       do k=1,n
          if (P(k) .and. z(k).le.0) alpha = min(alpha, x(k)/(x(k)-z(k)))
       enddo
       x = x + alpha*(z-x)
       do k=1,n
          if (P(k) .and. x(k).le.1d-15*max(1d0,maxval(abs(x)))) then ; P(k) = .false. ; x(k) = 0 ; endif
       enddo
    enddo
    x = merge(z,0d0,P)
    it = it+1
    if (it.gt.10*n) exit
 enddo
 end subroutine nnls_gram

!------------------------------------------------------------------------------
 subroutine solve_sub(n,G,h,P,z)
!! Solves G_PP z_P = h_P on the free set P by Cholesky (relative ridge 1e-12 on the diagonal); z = 0 outside P.
!! In: n, G(n,n) symmetric, h(n), P(n) free set. Out: z(n).
 implicit none
 integer, intent(in) :: n
 real(r15), intent(in) :: G(n,n),h(n)
 logical, intent(in) :: P(n)
 real(r15), intent(out) :: z(n)
 integer m,i,j,k,idx(n)
 real(r15), allocatable :: A(:,:),bb(:)
 real(r15) s
 m = 0
 do i=1,n ; if (P(i)) then ; m = m+1 ; idx(m) = i ; endif ; enddo
 z = 0 ; if (m.eq.0) return
 allocate(A(m,m),bb(m))
 do j=1,m ; do i=1,m ; A(i,j) = G(idx(i),idx(j)) ; enddo ; bb(j) = h(idx(j)) ; enddo
 do i=1,m ; A(i,i) = A(i,i)*(1+1d-12) + 1d-300 ; enddo
 do j=1,m                                   ! Cholesky, lower
    s = A(j,j) - sum(A(j,1:j-1)**2)
    A(j,j) = sqrt(max(s,1d-300))
    do i=j+1,m
       A(i,j) = (A(i,j) - sum(A(i,1:j-1)*A(j,1:j-1)))/A(j,j)
    enddo
 enddo
 do i=1,m ; bb(i) = (bb(i) - sum(A(i,1:i-1)*bb(1:i-1)))/A(i,i) ; enddo
 do i=m,1,-1 ; bb(i) = (bb(i) - sum(A(i+1:m,i)*bb(i+1:m)))/A(i,i) ; enddo
 do i=1,m ; z(idx(i)) = bb(i) ; enddo
 deallocate(A,bb)
 end subroutine solve_sub

!------------------------------------------------------------------------------
 subroutine inv_free(n,G,P,Gi)
!! Inverse of G restricted to the free set P (column k from solve_sub with h = e_k), 0 outside P; used for the
!! standard errors of the NNLS estimates. In: n, G(n,n), P(n). Out: Gi(n,n).
 implicit none
 integer, intent(in) :: n
 real(r15), intent(in) :: G(n,n)
 logical, intent(in) :: P(n)
 real(r15), intent(out) :: Gi(n,n)
 real(r15) e(n),z(n)
 integer k
 Gi = 0
 do k=1,n
    if (.not.P(k)) cycle
    e = 0 ; e(k) = 1
    call solve_sub(n,G,e,P,z)
    Gi(:,k) = z
 enddo
 end subroutine inv_free

!------------------------------------------------------------------------------
 subroutine grow_i(v,n)
!! Makes the integer array v at least n long, keeping its contents (new elements 0); allocates it if needed.
!! In: n required length. In/out: v allocatable integer array.
 integer, allocatable, intent(inout) :: v(:)
 integer, intent(in) :: n
 integer, allocatable :: t(:)
 integer m
 if (.not.allocated(v)) then ; allocate(v(n)) ; v = 0 ; return ; endif
 if (size(v).ge.n) return
 m = size(v) ; allocate(t(n)) ; t = 0 ; t(1:m) = v ; call move_alloc(t,v)
 end subroutine grow_i

 end module fc2_disorder
