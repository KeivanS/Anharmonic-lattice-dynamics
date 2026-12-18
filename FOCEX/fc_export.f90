!===========================================================
 module fc_export
!! Writes the fitted force constants for ShengBTE and phonopy in two folders of the run, each complete, so that
!! either program can be run there and its results compared with FOCEX's and THERMACOND's:
!!   shengbte/  CONTROL              cell, positions, supercell, epsilon, Born charges; mesh of latdyn.params
!!              FORCE_CONSTANTS_2ND  second-order FCs of an N1 x N2 x N3 supercell of the primitive cell (all pairs)
!!              FORCE_CONSTANTS_3RD  third-order FCs
!!              README.txt
!!   phonopy/   POSCAR               primitive cell
!!              FORCE_CONSTANTS      the same second-order FCs, compact form (rows: atoms of the primitive cell)
!!              BORN                 epsilon and Born charges (born_flag /= 0)
!!              phonopy.yaml         cell, supercell and masses (what phonopy 4 starts from)
!!              band.conf, mesh.conf settings: FOCEX's band path, mesh, masses; frequencies in 1/cm in
!!                                   band.conf, in THz (phonopy's default) in mesh.conf
!!              README.txt
!! Conventions common to all the files: the primitive cell of FOCEX (r01, r02, r03, Cartesian frame of
!! structure.params), the atoms in FOCEX's order, their positions folded into the cell (reduced coordinates in
!! [0,1)); the cell indices of the force constants are shifted accordingly.
 implicit none
 private
 public :: export_fcs

 contains
!-----------------------------------------------------------
 subroutine export_fcs(ndn)
!! Driver: called once after the fit (and the relaxation, if any) when the Ewald sums of the dynamical
!! matrix are set up.
!! ndn (in)  size of the dynamical matrix, 3 x number of atoms in the primitive cell
!! Side effects: creates shengbte/ and phonopy/ and writes the files listed above; a summary goes to the log.
 use ios, only : ulog
 use params, only : include_fc
 use atoms_force_constants, only : natom_prim_cell,atompos
 use lattice, only : r01,r02,r03,g01,g02,g03
 use geometry, only : v2a
 use constants, only : r15,pi
 use born, only : born_flag
 integer, intent(in) :: ndn
 integer :: nsh(3,natom_prim_cell),nsc(3),tau,i,ierr
 real(r15) :: g0(3,3),fr(3)
 logical :: fc2ok

 if (include_fc(2).ne.1) then
    write(ulog,*)'FC_EXPORT: no second-order force constants in this run; nothing written'
    return
 endif
 call execute_command_line('mkdir -p shengbte phonopy',exitstat=ierr)
 if (ierr.ne.0) then
    write(ulog,*)'FC_EXPORT: could not create the folders shengbte and phonopy; nothing written'
    return
 endif

! lattice vector n_tau that brings atom tau into the cell: reduced coordinates f - n_tau in [0,1)
 g0(:,1)=v2a(g01) ; g0(:,2)=v2a(g02) ; g0(:,3)=v2a(g03)
 do tau=1,natom_prim_cell
    do i=1,3
       fr(i) = dot_product(atompos(:,tau),g0(:,i))/(2*pi)
    enddo
    nsh(:,tau) = floor(fr+1d-8)
 enddo

 call choose_supercell(nsc)
! the Coulomb part at q = 0 without the macroscopic field is available for these born_flags only
 fc2ok = born_flag.eq.0 .or. born_flag.eq.2 .or. born_flag.eq.3 .or. born_flag.eq.6 .or. born_flag.eq.7 &
 &       .or. born_flag.eq.8
 if (fc2ok) then
    call write_fc2(ndn,nsc,nsh)
 else
    write(ulog,*)'FC_EXPORT: FORCE_CONSTANTS_2ND not written for born_flag=',born_flag,' (use 0 or 2)'
 endif
 if (include_fc(3).eq.1) call write_fc3(nsh)
 call write_inputs(nsc,nsh,fc2ok)
 end subroutine export_fcs
!-----------------------------------------------------------
 subroutine choose_supercell(nsc)
!! Smallest supercell nsc(1) x nsc(2) x nsc(3) of the primitive cell such that every fitted (kept) FC2 pair
!! vector tau_j + R - tau_i lies strictly inside the Wigner-Seitz cell of the supercell lattice. Then no two
!! images of a pair are equally near, and the programs that read the file (which keep, for each pair of the
!! supercell, the nearest image) recover the fitted short-range force constants exactly.
!! nsc (out) the supercell; smallest number of cells, then the most uniform
 use ios, only : ulog
 use atoms_force_constants, only : natom_prim_cell,atompos
 use svd_stuff, only : map,counteri
 use lattice, only : r01,r02,r03
 use geometry, only : v2a
 use constants, only : r15
 integer, intent(out) :: nsc(3)
 integer, parameter :: nmax=24,lr=3
 real(r15), allocatable :: d(:,:)
 real(r15) :: r0(3,3),l(3),ll,tol,best,score
 integer :: g,t,ti,np,n1,n2,n3,l1,l2,l3,ip,tau,j
 logical :: ok,kept

 r0(:,1)=v2a(r01) ; r0(:,2)=v2a(r02) ; r0(:,3)=v2a(r03)
 np=0
 do g=1,map(2)%ngr
    np = np + map(2)%nt(g)
 enddo
 allocate(d(3,np)) ; np=0
 do g=1,map(2)%ngr
    kept=.false.
    do ti=1,map(2)%ntind(g)
       if (map(2)%keep(counteri(2,g,ti)).eq.1) kept=.true.
    enddo
    if (.not.kept) cycle
    do t=1,map(2)%nt(g)
       tau=map(2)%gr(g)%iat(1,t) ; j=map(2)%gr(g)%iat(2,t)
       if (tau.gt.natom_prim_cell) cycle
       np=np+1
       d(:,np)=atompos(:,j)-atompos(:,tau)
    enddo
 enddo
 tol=1d-6
 best=huge(1d0) ; nsc=0
 do n1=1,nmax
 do n2=1,nmax
 do n3=1,nmax
    score = dble(n1)*n2*n3 + 1d-3*(max(n1,n2,n3)-min(n1,n2,n3))
    if (score.ge.best) cycle
    ok=.true.
    images: do l1=-lr,lr
    do l2=-lr,lr
    do l3=-lr,lr
       if (l1.eq.0 .and. l2.eq.0 .and. l3.eq.0) cycle
       l = l1*n1*r0(:,1) + l2*n2*r0(:,2) + l3*n3*r0(:,3)
       ll = dot_product(l,l)
       do ip=1,np                         ! inside: |d|^2 < |d - L|^2, i.e. 2 d.L < L^2
          if (2*dot_product(d(:,ip),l) .ge. ll-tol) then
             ok=.false.
             exit images
          endif
       enddo
    enddo
    enddo
    enddo images
    if (ok) then
       best=score ; nsc=(/n1,n2,n3/)
    endif
 enddo
 enddo
 enddo
 if (nsc(1).eq.0) then
    nsc=nmax
    write(ulog,*)'FC_EXPORT: WARNING, no supercell up to ',nmax,' holds the FC2 range; ',nmax,' used'
 endif
 write(ulog,'(a,3i4,a,i8,a)')' FC_EXPORT: supercell of the primitive cell for FORCE_CONSTANTS_2ND:',nsc, &
 &   ' (',natom_prim_cell*nsc(1)*nsc(2)*nsc(3),' atoms)'
 deallocate(d)
 end subroutine choose_supercell
!-----------------------------------------------------------
 subroutine write_fc2(ndn,nsc,nsh)
!! FORCE_CONSTANTS_2ND: the force constants Phi(i,j) of every pair of atoms of the supercell, eV/Ang^2.
!! They are the total harmonic force constants of the periodic supercell, as a supercell calculation gives
!! them: Phi_sc(tau 0; tau' R) = sum over supercell lattice vectors L of Phi(tau 0; tau' R+L), obtained from
!! FOCEX's own dynamical matrix (fitted short-range FCs + the Coulomb term of born_flag 2) on the q mesh
!! commensurate with the supercell,
!!     Phi_sc(tau a; tau' b, R) = sqrt(m m')/Nq sum_q D(q) exp(-i q.R),   D(q) = sum_R Phi exp(i q.R)/sqrt(m m').
!! At q = 0 the Coulomb term is taken without the macroscopic field (ewald_no_macro): the readers add the
!! non-analytic part themselves from epsilon and the Born charges.
!! ndn (in)  3 x atoms of the primitive cell
!! nsc (in)  supercell
!! nsh (in)  nsh(3,tau): lattice vector that folds atom tau into the cell (cells are shifted by it)
!! Atom index of the file (phonopy, ShengBTE): 1 + ix + N1 (iy + N2 (iz + N3 (tau-1))), ix = 0..N1-1 etc.
!! Side effects: writes shengbte/FORCE_CONSTANTS_2ND (all pairs of the supercell) and phonopy/FORCE_CONSTANTS (compact:
!! first atom in the cell at the origin only, which phonopy accepts); log lines.
 use ios, only : ulog
 use atoms_force_constants, only : natom_prim_cell,atom0,atompos,iatomcell,iatomcell0
 use svd_stuff, only : map,counteri
 use lattice, only : g01,g02,g03
 use geometry, only : v2a
 use constants, only : r15,pi
 use born, only : born_flag
 use ewald, only : ewald_no_macro
 use params, only : include_fc
 integer, intent(in) :: ndn,nsc(3),nsh(3,natom_prim_cell)
 real(r15), allocatable :: phi(:,:,:,:,:),dir(:,:,:,:,:)
 complex(r15), allocatable :: cphi(:,:,:,:,:)
 complex(r15) :: dyn(ndn,ndn),ph
 real(r15) :: g0(3,3),q(3),arg,imx,dmx,cmx,fcd
 integer :: nq,m1,m2,m3,c1,c2,c3,tau,taup,a,b,i3,j3,u,u2,nat,i,j,ix,iy,iz,jx,jy,jz,c(3),g,t,ti,res,jat
 logical :: kept

 nq = nsc(1)*nsc(2)*nsc(3)
 nat = natom_prim_cell*nq
 g0(:,1)=v2a(g01) ; g0(:,2)=v2a(g02) ; g0(:,3)=v2a(g03)
 allocate(cphi(ndn,ndn,0:nsc(1)-1,0:nsc(2)-1,0:nsc(3)-1),phi(ndn,ndn,0:nsc(1)-1,0:nsc(2)-1,0:nsc(3)-1))
 cphi = 0
 do m1=0,nsc(1)-1
 do m2=0,nsc(2)-1
 do m3=0,nsc(3)-1
    q = (dble(m1)/nsc(1))*g0(:,1) + (dble(m2)/nsc(2))*g0(:,2) + (dble(m3)/nsc(3))*g0(:,3)
    ewald_no_macro = (m1.eq.0 .and. m2.eq.0 .and. m3.eq.0 .and. born_flag.ne.0)
    call get_dynmat(q,ndn,dyn)
    ewald_no_macro = .false.
    do taup=1,natom_prim_cell
    do tau=1,natom_prim_cell
       do c1=0,nsc(1)-1
       do c2=0,nsc(2)-1
       do c3=0,nsc(3)-1
! cell c of the file <-> FOCEX cell R = c - n_tau' + n_tau (atoms folded into the cell)
          arg = 2*pi*( dble(m1)*(c1-nsh(1,taup)+nsh(1,tau))/nsc(1) + dble(m2)*(c2-nsh(2,taup)+nsh(2,tau))/nsc(2) &
 &                   + dble(m3)*(c3-nsh(3,taup)+nsh(3,tau))/nsc(3) )
          ph = cmplx(cos(arg),-sin(arg),kind=r15)*sqrt(atom0(tau)%mass*atom0(taup)%mass)/nq
          do b=1,3
             j3=b+3*(taup-1)
             do a=1,3
                i3=a+3*(tau-1)
                cphi(i3,j3,c1,c2,c3) = cphi(i3,j3,c1,c2,c3) + dyn(i3,j3)*ph
             enddo
          enddo
       enddo
       enddo
       enddo
    enddo
    enddo
 enddo
 enddo
 enddo
 phi = real(cphi,kind=r15)
 imx = maxval(abs(aimag(cphi))) ; dmx = maxval(abs(phi))
 write(ulog,'(a,es10.3,a,es10.3)')' FC_EXPORT: supercell FC2, largest |Phi| =',dmx,' eV/Ang^2; largest imaginary part =',imx
 if (imx.gt.1d-6*dmx) write(ulog,*)'FC_EXPORT: WARNING, the supercell force constants are not real'
 deallocate(cphi)

! check: the fitted short-range FCs summed directly into the supercell
 allocate(dir(ndn,ndn,0:nsc(1)-1,0:nsc(2)-1,0:nsc(3)-1)) ; dir=0
 res=0
 if (include_fc(1).eq.1) res=map(1)%nkeptind
 do g=1,map(2)%ngr
    do t=1,map(2)%nt(g)
       tau=map(2)%gr(g)%iat(1,t)
       if (tau.gt.natom_prim_cell) cycle
       jat=map(2)%gr(g)%iat(2,t) ; taup=iatomcell0(jat)
       fcd=0 ; kept=.false.
       do ti=1,map(2)%ntind(g)
          if (map(2)%keep(counteri(2,g,ti)).eq.0) cycle
          kept=.true.
          fcd = fcd + fcs_kept2(res,g,ti)*map(2)%gr(g)%mat(t,ti)
       enddo
       if (.not.kept) cycle
       c = modulo(iatomcell(:,jat)+nsh(:,taup)-nsh(:,tau),nsc)
       i3=map(2)%gr(g)%ixyz(1,t)+3*(tau-1) ; j3=map(2)%gr(g)%ixyz(2,t)+3*(taup-1)
       dir(i3,j3,c(1),c(2),c(3)) = dir(i3,j3,c(1),c(2),c(3)) + fcd
    enddo
 enddo
 cmx = maxval(abs(phi-dir))
 if (born_flag.eq.0) then
    write(ulog,'(a,es10.3)')' FC_EXPORT: check, |Fourier route - direct sum of the fitted FC2| =',cmx
    if (cmx.gt.1d-6*dmx) write(ulog,*)'FC_EXPORT: WARNING, the two routes differ'
 else
    write(ulog,'(a,es10.3,a)')' FC_EXPORT: Coulomb (dipole) part added to the fitted FC2, largest element =',cmx,' eV/Ang^2'
 endif
 deallocate(dir)

 open(newunit=u,file='shengbte/FORCE_CONSTANTS_2ND',status='replace')
 open(newunit=u2,file='phonopy/FORCE_CONSTANTS',status='replace')
 write(u,'(2i6)') nat,nat
 write(u2,'(2i6)') natom_prim_cell,nat
 do tau=1,natom_prim_cell
 do iz=0,nsc(3)-1
 do iy=0,nsc(2)-1
 do ix=0,nsc(1)-1
    i = 1 + ix + nsc(1)*(iy + nsc(2)*(iz + nsc(3)*(tau-1)))
    do taup=1,natom_prim_cell
    do jz=0,nsc(3)-1
    do jy=0,nsc(2)-1
    do jx=0,nsc(1)-1
       j = 1 + jx + nsc(1)*(jy + nsc(2)*(jz + nsc(3)*(taup-1)))
       c1=modulo(jx-ix,nsc(1)) ; c2=modulo(jy-iy,nsc(2)) ; c3=modulo(jz-iz,nsc(3))
       write(u,'(2i6)') i,j
       do a=1,3
          write(u,'(3f22.15)') (phi(a+3*(tau-1),b+3*(taup-1),c1,c2,c3),b=1,3)
       enddo
       if (ix.eq.0 .and. iy.eq.0 .and. iz.eq.0) then   ! compact file: rows of the cell at the origin
          write(u2,'(2i6)') i,j
          do a=1,3
             write(u2,'(3f22.15)') (phi(a+3*(tau-1),b+3*(taup-1),c1,c2,c3),b=1,3)
          enddo
       endif
    enddo
    enddo
    enddo
    enddo
 enddo
 enddo
 enddo
 enddo
 close(u) ; close(u2)
 deallocate(phi)
 write(ulog,'(a,i8,a)')' FC_EXPORT: shengbte/FORCE_CONSTANTS_2ND and phonopy/FORCE_CONSTANTS written, ',nat,' atoms'
 end subroutine write_fc2
!-----------------------------------------------------------
 function fcs_kept2(res,g,ti) result(x)
!! value of the kept independent FC2 term ti of group g, as set_dynamical_matrix_std takes it
!! res (in) number of independent FC1 in front of the FC2 in fcs
 use svd_stuff, only : fcs,current
 use constants, only : r15
 integer, intent(in) :: res,g,ti
 real(r15) :: x
 x = fcs(res+current(2,g,ti))
 end function fcs_kept2
!-----------------------------------------------------------
 subroutine write_fc3(nsh)
!! FORCE_CONSTANTS_3RD (ShengBTE): one block for every triplet (i, j, k) of the fit with atom i in the cell
!! at the origin: block number, Cartesian lattice vectors (Ang) of the cells of atoms j and k, the three
!! atom numbers in the primitive cell, then the 27 elements Phi(a,b,c) in eV/Ang^3, last index fastest.
!! These are the fitted FC3. With born_flag 2 the forces of the Coulomb pair model were subtracted from the
!! data before the fit, so its cubic terms are not in them (THERMACOND uses the same FC3).
!! nsh (in) nsh(3,tau): lattice vector that folds atom tau into the cell
!! Side effects: writes shengbte/FORCE_CONSTANTS_3RD; a log line.
 use ios, only : ulog
 use atoms_force_constants, only : natom_prim_cell,natoms,iatomcell,iatomcell0
 use svd_stuff, only : map,fcs,counteri
 use lattice, only : r01,r02,r03
 use geometry, only : v2a
 use params, only : include_fc
 use constants, only : r15
 integer, intent(in) :: nsh(3,natom_prim_cell)
 integer(8), allocatable :: key(:)
 integer, allocatable :: comp(:),ord(:)
 real(r15), allocatable :: val(:)
 real(r15) :: r0(3,3),blk(27),fcd,rj(3),rk(3)
 integer :: g,t,ti,nt,n,res,cnt2,i,j,k,u,nb,is,ie,p,a,b,c,rnk
 integer(8) :: nb8

 r0(:,1)=v2a(r01) ; r0(:,2)=v2a(r02) ; r0(:,3)=v2a(r03)
 res=0
 do rnk=1,2
    if (include_fc(rnk).eq.1) res = res + map(rnk)%nkeptind
 enddo
 nt=0
 do g=1,map(3)%ngr
    nt = nt + map(3)%nt(g)
 enddo
 allocate(key(nt),comp(nt),val(nt),ord(nt))
 nb8 = int(natoms,8)+1
 n=0
 do g=1,map(3)%ngr
    cnt2=0
    if (g.gt.1) cnt2 = counteri(3,g,1)-1
    do t=1,map(3)%nt(g)
       i=map(3)%gr(g)%iat(1,t)
       if (i.gt.natom_prim_cell) cycle
       j=map(3)%gr(g)%iat(2,t) ; k=map(3)%gr(g)%iat(3,t)
       fcd=0
       do ti=1,map(3)%ntind(g)
          fcd = fcd + fcs(res+cnt2+ti)*map(3)%gr(g)%mat(t,ti)
       enddo
       n=n+1
       key(n) = (int(i,8)*nb8 + j)*nb8 + k
       comp(n) = 9*(map(3)%gr(g)%ixyz(1,t)-1) + 3*(map(3)%gr(g)%ixyz(2,t)-1) + map(3)%gr(g)%ixyz(3,t)
       val(n) = fcd
    enddo
 enddo
 call sort8(n,key,ord)

 nb=0                                   ! number of distinct triplets
 do p=1,n
    if (p.eq.1) then
       nb=nb+1
    elseif (key(ord(p)).ne.key(ord(p-1))) then
       nb=nb+1
    endif
 enddo
 open(newunit=u,file='shengbte/FORCE_CONSTANTS_3RD',status='replace')
 write(u,'(i8)') nb
 nb=0 ; is=1
 do while (is.le.n)
    ie=is
    do while (ie.lt.n)
       if (key(ord(ie+1)).ne.key(ord(is))) exit
       ie=ie+1
    enddo
    blk=0
    do p=is,ie
       blk(comp(ord(p))) = blk(comp(ord(p))) + val(ord(p))
    enddo
    k = int(mod(key(ord(is)),nb8)) ; j = int(mod(key(ord(is))/nb8,nb8)) ; i = int(key(ord(is))/nb8/nb8)
    rj = matmul(r0,dble(iatomcell(:,j)+nsh(:,iatomcell0(j))-nsh(:,i)))
    rk = matmul(r0,dble(iatomcell(:,k)+nsh(:,iatomcell0(k))-nsh(:,i)))
    nb=nb+1
    write(u,'(a)') ''
    write(u,'(i8)') nb
    write(u,'(3(1x,f18.10))') rj
    write(u,'(3(1x,f18.10))') rk
    write(u,'(3i6)') i,iatomcell0(j),iatomcell0(k)
    do a=1,3
    do b=1,3
    do c=1,3
       write(u,'(3i3,1x,es20.11)') a,b,c,blk(9*(a-1)+3*(b-1)+c)
    enddo
    enddo
    enddo
    is=ie+1
 enddo
 close(u)
 write(ulog,'(a,i8,a)')' FC_EXPORT: shengbte/FORCE_CONSTANTS_3RD written, ',nb,' triplets'
 deallocate(key,comp,val,ord)
 end subroutine write_fc3
!-----------------------------------------------------------
 subroutine sort8(n,key,ord)
!! heap sort: ord(1:n) such that key(ord(.)) is in increasing order; key is not changed
!! n (in), key(n) (in), ord(n) (out)
 integer, intent(in) :: n
 integer(8), intent(in) :: key(n)
 integer, intent(out) :: ord(n)
 integer :: i,ir,j,l,ot
 do i=1,n
    ord(i)=i
 enddo
 if (n.lt.2) return
 l=n/2+1 ; ir=n
 do
    if (l.gt.1) then
       l=l-1 ; ot=ord(l)
    else
       ot=ord(ir) ; ord(ir)=ord(1) ; ir=ir-1
       if (ir.eq.1) then
          ord(1)=ot
          return
       endif
    endif
    i=l ; j=l+l
    do while (j.le.ir)
       if (j.lt.ir) then
          if (key(ord(j)).lt.key(ord(j+1))) j=j+1
       endif
       if (key(ot).lt.key(ord(j))) then
          ord(i)=ord(j) ; i=j ; j=j+j
       else
          j=ir+1
       endif
    enddo
    ord(i)=ot
 enddo
 end subroutine sort8
!-----------------------------------------------------------
 subroutine write_inputs(nsc,nsh,fc2ok)
!! The structure files that go with the force constants: CONTROL (ShengBTE), POSCAR and BORN (phonopy) and
!! README.txt. Cell: primitive vectors of FOCEX in Ang; atoms in FOCEX's order, folded into the cell.
!! Born charges: FOCEX stores charge(displacement, field); both programs take the field (wave vector) index
!! first, so the transpose is written.
!! nsc (in) supercell of FORCE_CONSTANTS_2ND ; nsh (in) folding vectors ; fc2ok (in) FC2 file was written
!! Side effects: writes shengbte/CONTROL, phonopy/POSCAR, phonopy.yaml, BORN (born_flag /= 0), band.conf,
!! mesh.conf and a README.txt in each folder.
 use atoms_force_constants, only : natom_prim_cell,natom_type,atom0,atompos,atname
 use lattice, only : r01,r02,r03,g01,g02,g03
 use geometry, only : v2a
 use constants, only : r15,pi
 use born, only : born_flag,epsil
 use params, only : include_fc
 use kpoints, only : nc
 integer, intent(in) :: nsc(3),nsh(3,natom_prim_cell)
 logical, intent(in) :: fc2ok
 logical :: indep(natom_prim_cell)
 real(r15) :: r0(3,3),g0(3,3),fr(3,natom_prim_cell)
 integer :: u,tau,i,j,nrun,cnt(natom_prim_cell),typ(natom_prim_cell),ngr(3)
 character(len=2) :: sym(natom_prim_cell)

 r0(:,1)=v2a(r01) ; r0(:,2)=v2a(r02) ; r0(:,3)=v2a(r03)
 g0(:,1)=v2a(g01) ; g0(:,2)=v2a(g02) ; g0(:,3)=v2a(g03)
 do tau=1,natom_prim_cell
    do i=1,3
       fr(i,tau) = dot_product(atompos(:,tau),g0(:,i))/(2*pi) - nsh(i,tau)
    enddo
 enddo
 ngr = nc
 if (any(ngr.lt.1)) ngr = 12

! ---- ShengBTE
 open(newunit=u,file='shengbte/CONTROL',status='replace')
 write(u,'(a)') '&allocations'
 write(u,'(a,i0,a)') '        nelements=',natom_type,','
 write(u,'(a,i0,a)') '        natoms=',natom_prim_cell,','
 write(u,'(a,3(1x,i0))') '        ngrid(:)=',ngr
 write(u,'(a)') '&end'
 write(u,'(a)') '&crystal'
 write(u,'(a)') '        lfactor=0.1,'
 do i=1,3
    write(u,'(a,i1,a,3(1x,f18.12),a)') '        lattvec(:,',i,')=',r0(:,i),','
 enddo
 write(u,'(a)',advance='no') '        elements='
 do i=1,natom_type
    write(u,'(a)',advance='no') '"'//trim(adjustl(atname(i)))//'" '
 enddo
 write(u,'(a)') ''
 write(u,'(a,999(1x,i0))') '        types=',(atom0(tau)%at_type,tau=1,natom_prim_cell)
 do tau=1,natom_prim_cell
    write(u,'(a,i0,a,3(1x,f18.14),a)') '        positions(:,',tau,')=',fr(:,tau),','
 enddo
 if (born_flag.ne.0) then
    do i=1,3
       write(u,'(a,i1,a,3(1x,f14.8),a)') '        epsilon(:,',i,')=',epsil(:,i),','
    enddo
    do tau=1,natom_prim_cell
       do j=1,3            ! born(field, displacement j, atom) = charge(displacement j, field)
          write(u,'(a,i1,a,i0,a,3(1x,f14.8),a)') '        born(:,',j,',',tau,')=',atom0(tau)%charge(j,:),','
       enddo
    enddo
 endif
 write(u,'(a,3(1x,i0))') '        scell(:)=',nsc
 write(u,'(a)') '&end'
 write(u,'(a)') '&parameters'
 write(u,'(a)') '        T=300.,'
 write(u,'(a)') '        scalebroad=1.0'
 write(u,'(a)') '&end'
 write(u,'(a)') '&flags'
 if (born_flag.ne.0) then
    write(u,'(a)') '        nonanalytic=.TRUE.,'
 else
    write(u,'(a)') '        nonanalytic=.FALSE.,'
 endif
 write(u,'(a)') '        nanowires=.FALSE.'
 write(u,'(a)') '&end'
 close(u)

! ---- phonopy: POSCAR (VASP 5; consecutive atoms of one species share an entry of the symbol line)
 nrun=0
 do tau=1,natom_prim_cell
    if (tau.gt.1) then
       if (atom0(tau)%at_type.eq.typ(nrun)) then
          cnt(nrun)=cnt(nrun)+1
          cycle
       endif
    endif
    nrun=nrun+1 ; typ(nrun)=atom0(tau)%at_type ; cnt(nrun)=1 ; sym(nrun)=adjustl(atname(atom0(tau)%at_type))
 enddo
 open(newunit=u,file='phonopy/POSCAR',status='replace')
 write(u,'(a)') 'primitive cell of FOCEX'
 write(u,'(a)') '1.0'
 do i=1,3
    write(u,'(3(1x,f20.14))') r0(:,i)
 enddo
 write(u,'(999(1x,a))') (trim(sym(i)),i=1,nrun)
 write(u,'(999(1x,i0))') cnt(1:nrun)
 write(u,'(a)') 'Direct'
 do tau=1,natom_prim_cell
    write(u,'(3(1x,f18.14))') fr(:,tau)
 enddo
 close(u)

 if (born_flag.ne.0) then
    open(newunit=u,file='phonopy/BORN',status='replace')
! phonopy reads epsilon, then Z* of the symmetry-independent atoms only (the first atom of each orbit)
    call independent_atoms(indep)
    write(u,'(a)') '# epsilon, then Z* (field index first) of the symmetry-independent atoms of POSCAR'
    write(u,'(9(1x,f14.8))') ((epsil(i,j),j=1,3),i=1,3)
    do tau=1,natom_prim_cell
       if (.not.indep(tau)) cycle
       write(u,'(9(1x,f14.8))') ((atom0(tau)%charge(j,i),j=1,3),i=1,3)
    enddo
    close(u)
 endif

! phonopy.yaml: what phonopy 4 starts from (cell, supercell, masses); older versions take POSCAR and the .conf
 open(newunit=u,file='phonopy/phonopy.yaml',status='replace')
 write(u,'(a)') 'supercell_matrix:'
 write(u,'(a,i0,a)') '- [ ',nsc(1),', 0, 0 ]'
 write(u,'(a,i0,a)') '- [ 0, ',nsc(2),', 0 ]'
 write(u,'(a,i0,a)') '- [ 0, 0, ',nsc(3),' ]'
 write(u,'(a)') 'primitive_matrix:'
 write(u,'(a)') '- [ 1.0, 0.0, 0.0 ]'
 write(u,'(a)') '- [ 0.0, 1.0, 0.0 ]'
 write(u,'(a)') '- [ 0.0, 0.0, 1.0 ]'
 write(u,'(a)') 'unit_cell:'
 write(u,'(a)') '  lattice:'
 do i=1,3
    write(u,'(a,f20.14,a,f20.14,a,f20.14,a)') '  - [',r0(1,i),',',r0(2,i),',',r0(3,i),' ]'
 enddo
 write(u,'(a)') '  points:'
 do tau=1,natom_prim_cell
    write(u,'(a)') '  - symbol: '//trim(adjustl(atname(atom0(tau)%at_type)))
    write(u,'(a,f18.14,a,f18.14,a,f18.14,a)') '    coordinates: [',fr(1,tau),',',fr(2,tau),',',fr(3,tau),' ]'
    write(u,'(a,f0.6)') '    mass: ',atom0(tau)%mass
 enddo
 close(u)
 if (fc2ok) call write_phonopy_conf(nsc,ngr)

! ---- README of each folder
 open(newunit=u,file='shengbte/README.txt',status='replace')
 write(u,'(a)') 'Force constants of this FOCEX run, for ShengBTE. Run ShengBTE in this folder.'
 write(u,'(a)') ''
 write(u,'(a)') 'Cell: the primitive cell of FOCEX (Cartesian frame of structure.params); atoms in the order of'
 write(u,'(a)') 'structure.params, folded into the cell. Units: eV/Ang^2, eV/Ang^3, Ang.'
 write(u,'(a)') ''
 if (fc2ok) then
    write(u,'(a,3(1x,i0),a,i0,a)') 'FORCE_CONSTANTS_2ND: supercell',nsc,' of the primitive cell, ', &
 &     natom_prim_cell*nsc(1)*nsc(2)*nsc(3),' atoms (scell of CONTROL).'
    write(u,'(a)') '  The smallest supercell whose Wigner-Seitz cell holds every fitted FC2 pair.'
    if (born_flag.ne.0) then
       write(u,'(a)') '  Total force constants of the periodic supercell: fitted short-range part + Coulomb (dipole-dipole)'
       write(u,'(a)') '  part of FOCEX, without the macroscopic field. They are to be used WITH the non-analytic'
       write(u,'(a)') '  correction (nonanalytic=.TRUE.; epsilon and the Born charges are in CONTROL).'
       write(u,'(a)') '  They carry the small acoustic-sum-rule error of FOCEX''s Coulomb part at Gamma (FOCEX sets'
       write(u,'(a)') '  the three translations to zero there; of the order of 1 1/cm in a wurtzite test).'
    endif
 else
    write(u,'(a,i0,a)') 'FORCE_CONSTANTS_2ND: not written (born_flag ',born_flag,' of this run; use 0 or 2).'
 endif
 if (include_fc(3).eq.1) then
    write(u,'(a)') 'FORCE_CONSTANTS_3RD: the fitted cubic force constants (the ones THERMACOND reads from fc3.dat).'
    if (born_flag.ne.0) write(u,'(a)') '  The cubic terms of the Coulomb pair model subtracted from the forces are not in them.'
 else
    write(u,'(a)') 'FORCE_CONSTANTS_3RD: not written (no rank 3 in this run).'
 endif
 write(u,'(a)') ''
 write(u,'(a)') 'CONTROL: ngrid is the mesh of latdyn.params; T = 300 K and scalebroad = 1.0 are placeholders.'
 write(u,'(a)') '  To compare with THERMACOND use the same mesh and temperature. ShengBTE broadens the delta'
 write(u,'(a)') '  functions with adaptive Gaussians, THERMACOND uses tetrahedra: compare converged meshes.'
 write(u,'(a)') '  ShengBTE takes the masses from the element names; FOCEX used (amu, per atom):'
 write(u,'(999(1x,f12.6))') (atom0(tau)%mass,tau=1,natom_prim_cell)
 close(u)

 open(newunit=u,file='phonopy/README.txt',status='replace')
 write(u,'(a)') 'Second-order force constants of this FOCEX run, for phonopy. Run phonopy in this folder:'
 write(u,'(a)') ''
 write(u,'(a)') '   phonopy phonopy.yaml --config band.conf   band structure along the path of kpbs.params'
 write(u,'(a)') '                                             (band.yaml; FOCEX: bs_freq.dat)'
 write(u,'(a)') '   phonopy phonopy.yaml --config mesh.conf   DOS and thermal properties on the mesh of latdyn.params'
 write(u,'(a)') '   phonopy before version 4:  phonopy -c POSCAR band.conf   (or phonopy-load phonopy.yaml --config band.conf)'
 write(u,'(a)') ''
 write(u,'(a)') 'Cell (POSCAR): the primitive cell of FOCEX (Cartesian frame of structure.params); atoms in the'
 write(u,'(a)') 'order of structure.params, folded into the cell. Units: eV/Ang^2, Ang.'
 if (fc2ok) then
    write(u,'(a,3(1x,i0),a,i0,a)') 'FORCE_CONSTANTS: supercell',nsc,' of the primitive cell, ', &
 &     natom_prim_cell*nsc(1)*nsc(2)*nsc(3),' atoms (DIM of the .conf files); compact form:'
    write(u,'(a)') '  first atom in the cell at the origin. The smallest supercell whose Wigner-Seitz cell holds'
    write(u,'(a)') '  every fitted FC2 pair.'
    if (born_flag.ne.0) then
       write(u,'(a)') '  Total force constants of the periodic supercell: fitted short-range part + Coulomb (dipole-dipole)'
       write(u,'(a)') '  part of FOCEX, without the macroscopic field. They are to be used WITH the non-analytic'
       write(u,'(a)') '  correction (NAC = .TRUE.). BORN: epsilon, then the Born charges of the symmetry-independent'
       write(u,'(a)') '  atoms.'
    endif
    write(u,'(a)') 'The .conf files set FOCEX''s masses (MASS) and FC_SYMMETRY = .FALSE.; band.conf also sets'
    write(u,'(a)') 'FREQUENCY_CONVERSION_FACTOR so that its frequencies are in 1/cm, as in FOCEX. mesh.conf keeps'
    write(u,'(a)') 'phonopy''s THz (its thermal properties are wrong with any other unit), so the DOS is in THz.'
    write(u,'(a)') 'With FC_SYMMETRY = .FALSE. phonopy uses the force'
    write(u,'(a)') 'constants as FOCEX has them. Without that line phonopy symmetrizes them (acoustic sum rule),'
    write(u,'(a)') 'which moves the acoustic modes next to Gamma when the Coulomb part of FOCEX does not obey the'
    write(u,'(a)') 'sum rule exactly (tenths of 1/cm in a wurtzite test).'
 else
    write(u,'(a,i0,a)') 'FORCE_CONSTANTS: not written (born_flag ',born_flag,' of this run; use 0 or 2).'
 endif
 write(u,'(a)') 'phonopy handles the second order only; the cubic force constants are in ../shengbte.'
 close(u)
 end subroutine write_inputs
!-----------------------------------------------------------
 subroutine write_phonopy_conf(nsc,ngr)
!! phonopy/band.conf and phonopy/mesh.conf: supercell, primitive cell = POSCAR, force constants read from the
!! file, FOCEX's masses, frequencies in 1/cm in band.conf (FOCEX's conversion constant cnst; mesh.conf keeps
!! phonopy's THz, which its thermal properties need), non-analytic correction when
!! Born charges are used; band.conf follows the path of kpbs.params (corner points converted to reduced
!! coordinates of the primitive reciprocal vectors, as common/band_path.f90 make_kp_bs_path does), mesh.conf
!! uses the mesh of latdyn.params.
!! nsc (in) supercell of FORCE_CONSTANTS ; ngr (in) k-mesh
!! Side effects: reads kpbs.params; writes the two files.
 use atoms_force_constants, only : natom_prim_cell,atom0
 use lattice, only : prim_to_conv
 use constants, only : r15,cnst
 use born, only : born_flag
 integer, intent(in) :: nsc(3),ngr(3)
 integer :: u,uk,units,nkdir,ndir,i,ierr,ifile
 real(r15), allocatable :: kc(:,:)
 character(len=3), allocatable :: nam(:)
 character(len=8) :: fn(2)

 ndir=0
 open(newunit=uk,file='kpbs.params',status='old',iostat=ierr)
 if (ierr.eq.0) then
    read(uk,*,iostat=ierr) units
    if (ierr.eq.0) read(uk,*,iostat=ierr) nkdir
    if (ierr.eq.0) read(uk,*,iostat=ierr) ndir
    if (ierr.eq.0) then
       allocate(kc(3,ndir+1),nam(ndir+1))
       do i=1,ndir+1
          read(uk,*,iostat=ierr) nam(i),kc(:,i)
          if (ierr.ne.0) exit
! units 0: corners in units of the conventional reciprocal vectors -> primitive ones
          if (units.eq.0) kc(:,i) = matmul(transpose(prim_to_conv),kc(:,i))
       enddo
    endif
    if (ierr.ne.0) ndir=0
    close(uk)
 endif

 fn(1)='band' ; fn(2)='mesh'
 do ifile=1,2
    open(newunit=u,file='phonopy/'//trim(fn(ifile))//'.conf',status='replace')
    write(u,'(a,3(1x,i0))') 'DIM =',nsc
    write(u,'(a)') 'PRIMITIVE_AXES = 1 0 0  0 1 0  0 0 1'
    write(u,'(a)') 'FORCE_CONSTANTS = READ'
! phonopy symmetrizes the force constants it reads by default; switched off so that it uses FOCEX's as they are
    write(u,'(a)') 'FC_SYMMETRY = .FALSE.'
    write(u,'(a,999(1x,f0.6))') 'MASS =',(atom0(i)%mass,i=1,natom_prim_cell)
! band.conf: frequencies in 1/cm (FOCEX's constant cnst). mesh.conf keeps phonopy's default, THz: phonopy's
! thermal properties convert the frequencies to eV as if they were in THz (thermal_properties.py), so with the
! 1/cm factor Cv etc. were wrong (Ge, phonopy 3.5.0: Cv(300 K) 0.094 instead of 46.03 J/K/mol; 2026-12-18)
    if (ifile.eq.1) write(u,'(a,f0.7)') 'FREQUENCY_CONVERSION_FACTOR = ',cnst
    if (born_flag.ne.0) write(u,'(a)') 'NAC = .TRUE.'
    if (ifile.eq.1) then
       if (ndir.gt.0) then
          write(u,'(a)',advance='no') 'BAND ='
          do i=1,ndir+1
             write(u,'(3(1x,f11.8),1x)',advance='no') kc(:,i)
          enddo
          write(u,'(a)') ''
          write(u,'(a,i0)') 'BAND_POINTS = ',nkdir
          write(u,'(a,999(1x,a))') 'BAND_LABELS =',(trim(nam(i)),i=1,ndir+1)
       else
          write(u,'(a)') '# kpbs.params could not be read: set BAND = and BAND_POINTS = here'
       endif
    else
       write(u,'(a,3(1x,i0))') 'MESH =',ngr
       write(u,'(a)') 'GAMMA_CENTER = .TRUE.'
       write(u,'(a)') 'DOS = .TRUE.'
       write(u,'(a)') 'TPROP = .TRUE.'
    endif
    close(u)
 enddo
 end subroutine write_phonopy_conf
!-----------------------------------------------------------
 subroutine independent_atoms(indep)
!! Symmetry-independent atoms of the primitive cell: an atom is independent if no space-group operation
!! (r' = S r + sgfract, as in check_born_symmetry) takes it onto an atom of smaller number, i.e. it is the
!! first atom of its orbit. This is the set of atoms whose Born charges phonopy reads from BORN.
!! indep(tau) (out) .true. for the first atom of each orbit
 use atoms_force_constants, only : atom0,natom_prim_cell,op_matrix,isgop,isgopcount,sgfract
 use lattice, only : cart_to_prim,prim_to_cart
 use geometry, only : v2a
 use params, only : tol_sym
 use constants, only : r15
 logical, intent(out) :: indep(natom_prim_cell)
 integer :: isg,k,kp
 real(r15) :: d(3)

 indep = .true.
 do isg=1,isgopcount
    do k=2,natom_prim_cell
       do kp=1,k-1
          if (atom0(kp)%at_type .ne. atom0(k)%at_type) cycle
          d = matmul(cart_to_prim, matmul(op_matrix(:,:,isgop(isg)), v2a(atom0(k)%equilibrium_pos)) &
 &                                + sgfract(:,isg) - v2a(atom0(kp)%equilibrium_pos))
          if (sqrt(sum(matmul(prim_to_cart, d - nint(d))**2)) .le. tol_sym) indep(k) = .false.
       enddo
    enddo
 enddo
 end subroutine independent_atoms

 end module fc_export
