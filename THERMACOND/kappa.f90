!=========================================================
 program kappa_full
!! THERMACOND: phonon properties and lattice thermal conductivity from FOCEX force constants.
!! Inputs (same files as FOCEX): structure.params, latdyn.params, dielectric.params,
!! kpbs.params, lat_fc.dat, fc2.dat, fc3.dat.  latdyn.params line 8 selects the job:
!!   0  bands, Gruneisen along kpbs.params, DOS on the mesh (always done)
!!   1  0 + three-phonon linewidths along the band path, for every temperature
!!   2  0 + V3*delta in the irreducible zone, then for every temperature the RTA and the
!!        direct solution of the linearized BTE (line 9: 0 conjugate gradient, 1 SVD)
!!   3  0 + V3*delta, then for every temperature the RTA and the iterative solution
!! V3*delta does not depend on temperature and is computed once.  latdyn.params line 10:
!! 0 = one file per irreducible k-point in V3DELTA/ (reused by a later run on the same mesh),
!! 1 = kept in memory.
!! Serial and parallel runs are the same program:  tcond-2.4.x   or   mpirun -np N tcond-2.4.x
!! 2026-12-26: boundary scattering |v|/L (L = sample length, latdyn.params line 13; <= 0: none) in the total rate of
!! both solutions (boundary_rates).
!! 2.4 (2026-12-25): jobs 2 and 3 give two solutions: three-phonon scattering only (files in the run folder) and
!! with isotope scattering (natural abundances) added, same file names in isotopes/ (isotopes_defects/ when line 11
!! of latdyn.params switches on FC2 disorder or point defects). A mode without any scattering (rate 0) gets F = 0
!! and a WARNING instead of NaN. The size of the atom list (maxatoms) is found without a message.
!! 2.2 (2026-11-09): mode-resolved and cumulative kappa (kappa_modes_T*, kappa_cumul_mfp_T*, kappa_cumul_freq_T*,
!! kappa_summary, kappa_wigner_modes .dat), tau_eff fixed, 5-figure output, times in h:m:s.
!! 2.1 (2026-11-09): |V3|^2 only where the tetrahedron delta weight is nonzero (v3_delta), and V3DELTA
!! files with the nonzero elements only (the dense files of 2.0 are still read).
!! Rank 0 works in the run folder; the other ranks work in .mpi_rank_NNN/ (removed at the end),
!! so only rank 0's output files are kept.
 use ios, only : ulog,uposcar,uparams,utraj,ufco,umap,umatrx,utimes,ufc1,ufc2,ufc3,ufc4,ufc,ufit1,ufit2,ufit3,ufit4,uborn,write_out
 use tc_ios
 use kpoints
 use band_path, only : make_kp_bs_path, band_sort_bs, write_all_eigenvalues, write_bands_dat
 use om_dos
 use atoms_force_constants
 use phi3
 use phi3_sy
 use eigen
 use params, only : tolerance,margin,nconfigs,classical,fdfiles,threemtrx,lamin,lamax,nshells,include_fc,tmin,tmax,verbose
 use tc_params
 use constants
 use born, only : epsil,born_flag
 use exactBTE2
 use mod_ksubset2
 use tetrahedron
 use mpi
 use iso_c_binding
!$ use omp_lib
 implicit none
 integer nthreads
 integer(8) wclock0,wclock1,wrate
 character(64) thrsrc

 interface
    integer(c_int) function c_chdir(path) bind(C,name='chdir')
      import c_int, c_char
      character(kind=c_char) :: path(*)
    end function c_chdir
    integer(c_int) function c_mkdir(path,mode) bind(C,name='mkdir')
      import c_int, c_char
      character(kind=c_char) :: path(*)
      integer(c_int), value :: mode
    end function c_mkdir
    integer(c_int) function c_symlink(target,linkpath) bind(C,name='symlink')
      import c_int, c_char
      character(kind=c_char) :: target(*), linkpath(*)
    end function c_symlink
    type(c_ptr) function c_getcwd(buf,size) bind(C,name='getcwd')
      import c_ptr, c_char, c_size_t
      character(kind=c_char) :: buf(*)
      integer(c_size_t), value :: size
    end function c_getcwd
 end interface

 integer i,la,itmp,k,kl,ierr,nloc,s,is,js,ks,nit
 integer kglob(2),ksub(2)
 integer rank,nprocs
 logical root
 real(8) tempk,temp,normk,fm
 real cputim
 character now*10,today*8,zone*5,rankdir*20,runpath*400,v3dir*420
 real(8), allocatable :: dkc(:),evc(:)
 real(8), allocatable :: Qloc(:,:),QNloc(:,:),QUloc(:,:),CMloc(:,:),buf(:),gbuf(:)
 real(8), allocatable :: P1all(:,:,:,:,:),P2all(:,:,:,:,:),F2loc(:,:,:)
 integer, allocatable :: counts(:),displs(:)
 integer ukvt,kapRTA,tauf,kapd,tauef,kappai,tauefi,udist,ukw
 real(8) kRTA(3,3),kdir(3,3),resid,kWP(3,3),kWC(3,3),kblk(3,3)
! GMRES (2026-11-25): relative residual tolerance, restart length, maximum number of matrix-vector products
! (env TCOND_GMRES_TOL, TCOND_GMRES_RESTART, TCOND_GMRES_MAXMV), Jacobi preconditioner
 real(8) :: gm_tol=1d-8
 integer :: gm_restart=40, gm_maxmv=400
 real(8), allocatable :: gm_dinv(:)
 ! per IBZ point and mode, star summed (2.1, the mode-resolved and cumulative kappa): RTA (mode_kappa
 ! with F_RTA), Wigner kappa_P and kappa_C (half of each pair s,s' to each mode), RTA rates 1/tau
 real(8), allocatable :: cR_k(:,:,:,:),wP_k(:,:,:,:),wC_k(:,:,:,:),tauinvR(:,:)
 integer usum,uwm
! modes closer than degtol (1/cm) are treated as degenerate (|V3|^2 averaging, Wigner kappa_P).
! Symmetry-degenerate modes of Ge come out split by up to 1.5e-5 1/cm (4e-7 relative), while
! the closest non-degenerate ones are 1e-2 1/cm apart.
 real(8), parameter :: degtol=1d-3
! isotope (mass-disorder) scattering rate, Tamura (2026-12-03): 1/tau_iso(ibz,mode) in 1/s, every rank
 real(8), allocatable :: tauinv_iso(:,:)
! FC2-disorder rate (2026-12-03, fc2_disorder.dat of FOCEX) and the sum of the elastic rates (isotopes + FC2 disorder)
 real(8), allocatable :: tauinv_fcd(:,:),tauinv_pd(:,:),tauinv_el(:,:)
! boundary scattering rate |v|/L (2026-12-26, user), L = lmicron of latdyn.params line 13; in tauinv_el of both solutions
 real(8), allocatable :: tauinv_bnd(:,:)

 call MPI_INIT(ierr)
 call MPI_COMM_SIZE(MPI_COMM_WORLD,nprocs,ierr)
 call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierr)
 root = (rank.eq.0)
 call get_cwd(runpath)
 v3dir = trim(runpath)//'/V3DELTA/'
 if (.not.root) call enter_rank_dir()

 call date_and_time(date=today,time=now,zone=zone)
 call cpu_time(cputim)
 call system_clock(wclock0,wrate)

  open(ulog,file='phonlog.dat',status='unknown')
  open(utimes,file='times.dat' ,status='unknown')
  open(ucors,file='FBZ_freqs.dat',status='unknown')
  open(ugrun,file='bs_grun.dat',status='unknown')
  open(ugrun+1,file='FBZ_grun.dat',status='unknown')

 write(ulog,'(a30,3x,a10,3x,a12,3x,a)')' THERMACOND 2.4 launched at  ',today(1:4)//'/'  &
&  //today(5:6)//'/'//today(7:8),now(1:2)//':'//now(3:4)//':'//now(5:10),zone
 write(ulog,*)' MPI processes: ',nprocs
! OpenMP threads (common/omp_threads.f90): with more than one MPI process, 1 unless TCOND_NUM_THREADS is set
 call omp_threads_choose('TCOND_NUM_THREADS',nthreads,thrsrc)
 if (nprocs.gt.1 .and. trim(thrsrc).ne.'TCOND_NUM_THREADS') then
    nthreads=1 ; thrsrc='more than one MPI process'
!$  call omp_set_num_threads(1)
 endif
 write(ulog,'(a,i4,a)')' OpenMP threads per process: ',nthreads,'  ('//trim(thrsrc)//'; set TCOND_NUM_THREADS to choose)'
 if (root) write(*,'(a,i4,a)')' OpenMP threads per process: ',nthreads,'  ('//trim(thrsrc)//'; set TCOND_NUM_THREADS to choose)'
 write(utimes,'(a,i4,a)')' OpenMP threads per process: ',nthreads,'  ('//trim(thrsrc)//')'
 write(utimes,'(a)')' (CPU: time summed over the OpenMP threads; WALL: elapsed time; hours:minutes:seconds)'
 write(utimes,'(a,a)')' At the start of the Program,  CPU ',hms(dble(cputim))

! this is used to convert v33 to cm^_1
  const33 = 1d30*(hbar/uma)**1.5d0/(sqrt(ee*1d20/uma))**1.5d0*ee/h_plank/100/c_light

  call read_params
  call read_input_fit
  call read_lattice  ! reads lat_fc.dat
  call read_born
  call setup_nonanalytic
  nkc = nc(1)*nc(2)*nc(3)
  call read_fc234
  call timing('After readings')
  ndyn = 3*natoms0
  if ((fcdis.eq.1 .or. pdef.eq.1) .and. job.lt.2 .and. root) &
 &   write(*,*)'latdyn.params line 11: point-defect / FC2-disorder scattering is used by jobs 2 and 3 only'
  if (root) write(*,'(a,i2,a,i4,a)')' THERMACOND: job ',job,' on ',nprocs,' process(es)'

!---------------------------------------------------------------
! job 0 part, always done: band structure and Gruneisen along kpbs.params, mesh, IBZ, DOS
! the band path with FOCEX's routines (common/band_path.f90, 2026-12-10): the same KPOINT.BS, KTICS.BS, band
! order (band_sort_bs), bs_freq.dat, bands.dat and bs_grun.dat as FOCEX (velocities passed in m/s)
  call make_kp_bs_path(nkp_bs,kp_bs,dk_bs,kname_bs)
  call allocate_eig_bs(ndyn,nkp_bs,ndyn) !3rd index is for eivecs needed for gruneisen
  call get_frequencies(nkp_bs,kp_bs,dk_bs,ndyn,eigenval_bs,ndyn,eigenvec_bs,0,veloc,1)
  open(1008,file='nkpbs.dat')
  write(1008,*)nkp_bs
  close(1008)
  call band_sort_bs(nkp_bs,ndyn,kp_bs,eigenval_bs,eigenvec_bs,veloc)
  if (root) then
     open(ueiv,file='bs_freq.dat')
     call write_all_eigenvalues(nkp_bs,kp_bs,dk_bs,ndyn,eigenval_bs,veloc*c_light,ueiv)
     close(ueiv)
     call write_bands_dat(nkp_bs,kp_bs,dk_bs,ndyn,eigenval_bs,veloc*c_light,ueiv)
  endif
  call gruneisen(nkp_bs,kp_bs,dk_bs,ndyn,eigenval_bs,eigenvec_bs,ugrun,grun_bs)
  allocate(kpc(3,nkc),mappos(nkc),wk(nkc))
  call make_kp_reg(nc,g01,g02,g03,shft,kpc,wk)   ! integer fractions of the primitive reciprocal vectors
  call deallocate_eig_bs
  call deallocate_kp_bs
  call timing('After band structure')

  call get_negatives(nkc,kpc,mappos,npos)
  call get_weights(nkc,kpc)            ! irreducible zone: nibz, kibz, mapinv, mapibz
  call allocate_eig(ndyn,nkc,nkc)      ! last one (nkc) is for veloc
  allocate(dkc(nkc))
  dkc=0
  call get_frequencies(nkc,kpc,dkc,ndyn,eigenval,ndyn,eigenvec,ucors,veloc,0)
  call timing('After om(k) calculation within FBZ')
  call check_mdyn(ndyn,nkc,kpc,eigenvec,eigenval)
  if(verbose) call write_eivecs(ndyn,nkc,kpc,eigenvec)
  call subst_eivecs(ndyn,nkc,eigenvec,kpc,npos,mappos)
  call mark_gamma_acoustic

  call set_omdos(ndyn,wmesh)  ! allocates om and dos arrays of size mesh
  allocate(evc(nibz))
  dos = 0
  do la=1,ndyn
     do i=1,nibz
        evc(i)=eigenval(la,mapinv(i))
     enddo
     call calculate_dos_g(nibz,evc,wibz,wmesh,om,dos(la,:))  ! with gaussian broadening
     dos(ndyn+1,:) = dos(ndyn+1,:) + dos(la,:)
  enddo
  call write_dos
  deallocate(evc)
  call allocate_tetra(nc(1),nc(2),nc(3),wmesh,ndyn)
  call make_kp_reg_tet(nc(1),nc(2),nc(3),shft(1),shft(2),shft(3),kpc,wk)
  call check_mesh_labels
  call calc_tet(nc(1),nc(2),nc(3),ndyn,kpc)
  deallocate(dos,dkc)
  deallocate(grun)
  call timing('After DOS (gaussian and tetrahedron)')
  write(ulog,*) ' job 0 part (bands, Gruneisen, DOS) done'

 select case (job)
 case (1)
    call linewidths_on_band_path()
 case (2,3)
    call v3_delta_ibz()
    call kappa_all_temperatures()
 end select

 call timing('End of the program')
 close(ulog)
 call MPI_BARRIER(MPI_COMM_WORLD,ierr)
 if (root .and. nprocs.gt.1) call execute_command_line('rm -rf .mpi_rank_*')
 call MPI_FINALIZE(ierr)

 contains

!---------------------------------------------------------------
 subroutine check_mesh_labels()
!! every routine finds mesh points with get_k_info (index from the reduced coordinates on
!! g1,g2,g3, modulo G; Gamma-centred labelling for even meshes, as made by make_kp_reg and
!! make_kp_reg_tet). Stop if kpc(:,i), kpc(:,i)+G or the IBZ representatives are not found
!! at their own index, or if -k is not the inverse of k.
 integer ii,nn,a1,a2,a3,ins,nbad
 real(8) qq(3)
 nbad=0
 do ii=1,nkc
    call get_k_info(kpc(:,ii),NC,nn,a1,a2,a3,g1,g2,g3,ins)
    if (nn.ne.ii) nbad=nbad+1
    qq=kpc(:,ii)+g1-2*g2+g3
    call get_k_info(qq,NC,nn,a1,a2,a3,g1,g2,g3,ins)
    if (nn.ne.ii) nbad=nbad+1
    call get_k_info(-kpc(:,ii),NC,nn,a1,a2,a3,g1,g2,g3,ins)
    qq=kpc(:,nn)+kpc(:,ii)                         ! must be a reciprocal lattice vector
    qq=[dot_product(qq,v2a(r1)),dot_product(qq,v2a(r2)),dot_product(qq,v2a(r3))]/(2*pi)
    if (maxval(abs(qq-nint(qq))).gt.1d-6) nbad=nbad+1
 enddo
 do ii=1,nibz
    call get_k_info(kibz(:,ii),NC,nn,a1,a2,a3,g1,g2,g3,ins)
    if (nn.ne.mapinv(ii)) nbad=nbad+1
 enddo
 write(ulog,*)'CHECK_MESH_LABELS: k, k+G, -k and IBZ points found at their indices; errors=',nbad
 if (nbad.ne.0) error stop 'CHECK_MESH_LABELS: mesh and get_k_info disagree'
 end subroutine check_mesh_labels

 subroutine timing(what)
 character(*), intent(in) :: what
 call cpu_time(cputim)
 call system_clock(wclock1)
 write(utimes,'(a,a,a,a,a)') what,',  CPU ',hms(dble(cputim)),'   WALL ',hms(dble(wclock1-wclock0)/wrate)
 end subroutine timing

!---------------------------------------------------------------
 character(len=13) function hms(t)
!! seconds -> hhh:mm:ss.s
 real(8), intent(in) :: t
 integer h,m
 real(8) sec
 h=int(t/3600) ; m=int((t-3600d0*h)/60) ; sec=t-3600d0*h-60d0*m
 write(hms,'(i3,a,i2.2,a,f4.1)') h,':',m,':',sec
 if (sec.lt.9.95d0) hms(8:8)='0'
 end function hms

!---------------------------------------------------------------
 subroutine get_cwd(path)
 character(*), intent(out) :: path
 character(kind=c_char) :: cbuf(400)
 type(c_ptr) :: p
 integer n
 p = c_getcwd(cbuf,int(size(cbuf),c_size_t))
 path=''
 do n=1,size(cbuf)
    if (cbuf(n).eq.c_null_char) exit
    path(n:n)=cbuf(n)
 enddo
 end subroutine get_cwd

!---------------------------------------------------------------
 subroutine enter_rank_dir()
!! Ranks > 0 run in .mpi_rank_NNN, with links to the input files of the run folder (a missing input gives a
!! dangling link, which inquire reports as absent). No arguments; uses rank, runpath; sets rankdir, changes the
!! working directory. 2026-12-03: also the disorder-pattern files fc2_disorder.dat, point_defects.dat.
 character(len=*), parameter :: inputs(9) = [character(len=17) :: 'structure.params', &
     'latdyn.params','dielectric.params','kpbs.params','lat_fc.dat','fc2.dat','fc3.dat', &
     'fc2_disorder.dat','point_defects.dat']
 integer n,st
 write(rankdir,'(a,i3.3)') '.mpi_rank_',rank
 st = c_mkdir(trim(rankdir)//c_null_char, int(o'755',c_int))
 do n=1,size(inputs)
    st = c_symlink(trim(runpath)//'/'//trim(inputs(n))//c_null_char,  &
                   trim(rankdir)//'/'//trim(inputs(n))//c_null_char)
 enddo
 st = c_symlink(trim(runpath)//'/fc4.dat'//c_null_char, trim(rankdir)//'/fc4.dat'//c_null_char)
 if (c_chdir(trim(rankdir)//c_null_char).ne.0) then
    write(*,*)'rank ',rank,': cannot enter ',trim(rankdir)
    call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
 endif
 end subroutine enter_rank_dir

!---------------------------------------------------------------
 subroutine split_range(n,r1,r2)
!! the block of 1..n done by this rank (the first mod(n,nprocs) ranks get one more)
 integer, intent(in) :: n
 integer, intent(out) :: r1,r2
 integer q,m
 q=n/nprocs ; m=mod(n,nprocs)
 r1 = rank*q + min(rank,m) + 1
 r2 = r1 + q - 1 + merge(1,0,rank.lt.m)
 end subroutine split_range

!---------------------------------------------------------------
 subroutine gather_all(nper,loc,glob)
!! glob(1:nper*ntotal) on every rank = the ranks' loc(1:nper*nlocal) in rank order
 integer, intent(in) :: nper
 real(8), intent(in) :: loc(:)
 real(8), intent(out) :: glob(:)
 integer mine,r
 if (.not.allocated(counts)) allocate(counts(nprocs),displs(nprocs))
 mine=size(loc)
 call MPI_ALLGATHER(mine,1,MPI_INTEGER,counts,1,MPI_INTEGER,MPI_COMM_WORLD,ierr)
 displs(1)=0
 do r=2,nprocs
    displs(r)=displs(r-1)+counts(r-1)
 enddo
 call MPI_ALLGATHERV(loc,mine,MPI_DOUBLE_PRECISION,glob,counts,displs,MPI_DOUBLE_PRECISION,  &
                     MPI_COMM_WORLD,ierr)
 end subroutine gather_all

!---------------------------------------------------------------
 subroutine gather_2d(a_loc,a_glob)
!! a_glob(nibz,n2) on every rank from the ranks' a_loc(nloc,n2) (rows = their IBZ block)
 real(8), intent(in) :: a_loc(:,:)
 real(8), intent(out) :: a_glob(:,:)
 real(8), allocatable :: b1(:),b2(:)
 integer n2
 n2=size(a_loc,2)
 allocate(b1(size(a_loc)),b2(size(a_glob)))
 b1=reshape(transpose(a_loc),[size(a_loc)])
 call gather_all(n2,b1,b2)
 a_glob=transpose(reshape(b2,[n2,size(a_glob,1)]))
 deallocate(b1,b2)
 end subroutine gather_2d

!---------------------------------------------------------------
 subroutine linewidths_on_band_path()
!! job 1: Im(self-energy) of every mode along the band path, for every temperature
 integer nb,b1,b2,lwse,lwse2,ll
 real(8), allocatable :: evlbs(:,:),vlcbs(:,:,:),om0(:),ise_loc(:,:),ise(:,:)
 complex(8), allocatable :: evcbs(:,:,:)
 complex(8) nselfs,uselfs
 real(8) kbss(3)
 lwse=531 ; lwse2=553 ; ll=532
 call make_kp_bs_path(nkp_bs,kp_bs,dk_bs,kname_bs)
 nb=nkp_bs
 allocate(evlbs(ndyn,nb),evcbs(ndyn,ndyn,nb),vlcbs(3,ndyn,nb),om0(ndyn))
 call get_frequencies(nb,kp_bs,dk_bs,ndyn,evlbs,ndyn,evcbs,ll,vlcbs,0)   ! k itself: V3 sums
 call split_range(nb,b1,b2)
 allocate(ise_loc(max(b2-b1+1,0),ndyn),ise(nb,ndyn))
 if (root) then
    open(lwse,file='lw-selfenergy.dat')
    open(lwse2,file='lw-selfenergy2.dat')
    write(lwse,*)'# T(K), band, k index, k(3), dk, omega(1/cm), Im Sigma(1/cm), 2 Im Sigma, tau(ps), 1/tau'
    write(lwse2,*)'# T(K), dk, omega(1/cm) of each band, then 2 Im Sigma (1/cm) of each band'
 endif
 do itmp=1,ntemp
    tempk=temperature(itmp)
    temp = tempk*k_b/(100*h_plank*c_light) ! to convert from SI to cm^-1
    do k=b1,b2
       kbss=kp_bs(:,k)
       do la=1,ndyn
          om0(la)=sqrt(abs(evlbs(la,k))) * cnst
          call function_self_w3(kbss,la,om0(la),temp,nselfs,uselfs)
          ise_loc(k-b1+1,la)=2*aimag(nselfs+uselfs)
       enddo
    enddo
    call gather_2d(ise_loc,ise)
    if (root) then
       do k=1,nb
          do la=1,ndyn
             om0(la)=sqrt(abs(evlbs(la,k))) * cnst
             write(lwse,'(f9.2,2i6,5(1x,f9.4),9(1x,g12.5))')tempk,la,k,kp_bs(:,k),dk_bs(k),om0(la),  &
                 ise(k,la)/2,ise(k,la),1d10/c_light/ise(k,la),c_light*ise(k,la)/1d10
          enddo
          write(lwse2,'(f9.2,1x,f9.4,999(1x,g12.5))')tempk,dk_bs(k),om0,ise(k,:)
       enddo
    endif
    call timing('linewidths along the band path')
 enddo
 if (root) then
    close(lwse)
    close(lwse2)
 endif
 end subroutine linewidths_on_band_path

!---------------------------------------------------------------
 real(8) function temperature(it)
 integer, intent(in) :: it
 if (ntemp.le.1) then
    temperature=tmin
 else
    temperature=tmin+(tmax-tmin)*(it-1)/dble(ntemp-1)
 endif
 end function temperature

!---------------------------------------------------------------
 character(len=440) function v3file(kk)
 integer, intent(in) :: kk
 write(v3file,'(a,a,i6.6,a)') trim(v3dir),'k',kk,'.bin'
 end function v3file

!---------------------------------------------------------------
 logical function read_v3(kk)
!! reads P1smpi(1,...),P2smpi(1,...) of IBZ point kk from V3DELTA if it was made on this mesh: the sparse
!! files of 2.1 (7-integer header ending in -2) or the dense ones of 2.0 (6 integers, then both arrays)
 integer, intent(in) :: kk
 integer u,hdr(6),st,fmt
 integer(8) fsize,dense
 logical ex
 read_v3=.false.
 inquire(file=trim(v3file(kk)),exist=ex,size=fsize)
 if (.not.ex) return
 open(newunit=u,file=trim(v3file(kk)),form='unformatted',access='stream',status='old',iostat=st)
 if (st.ne.0) return
 read(u,iostat=st) hdr
 if (st.eq.0 .and. all(hdr.eq.[nc(1),nc(2),nc(3),ndyn,nibz,kk])) then
    dense=24+16*int(nkc,8)*int(ndyn,8)**3
    if (fsize.eq.dense) then
       read(u,iostat=st) P1smpi(1,:,:,:,:),P2smpi(1,:,:,:,:)
       read_v3 = (st.eq.0)
    else
       read(u,iostat=st) fmt
       if (st.eq.0 .and. fmt.eq.-2) read_v3 = read_sparse(u,P1smpi) .and. read_sparse(u,P2smpi)
    endif
 endif
 close(u)
 end function read_v3

!---------------------------------------------------------------
 subroutine write_v3(kk)
!! 2.1: only the nonzero elements (about 2 %): header [nc, ndyn, nibz, kk, -2], then for P1smpi and P2smpi
!! the count (integer 8), the positions in P(1,:,:,:,:) (integer 8, column order) and the values (real 8)
 integer, intent(in) :: kk
 integer u
 open(newunit=u,file=trim(v3file(kk)),form='unformatted',access='stream',status='replace')
 write(u) [nc(1),nc(2),nc(3),ndyn,nibz,kk,-2]
 call write_sparse(u,P1smpi)
 call write_sparse(u,P2smpi)
 close(u)
 end subroutine write_v3

!---------------------------------------------------------------
 subroutine write_sparse(u,p)
 integer, intent(in) :: u
 real(8), intent(in) :: p(:,:,:,:,:)
 integer(8) m,lin
 integer w,a,b,c
 integer(8), allocatable :: idx(:)
 real(8), allocatable :: val(:)
 m=count(p(1,:,:,:,:).ne.0d0)
 allocate(idx(m),val(m))
 m=0 ; lin=0
 do c=1,ndyn
 do b=1,ndyn
 do a=1,ndyn
 do w=1,nkc
    lin=lin+1
    if (p(1,w,a,b,c).ne.0d0) then
       m=m+1 ; idx(m)=lin ; val(m)=p(1,w,a,b,c)
    endif
 enddo
 enddo
 enddo
 enddo
 write(u) m
 if (m.gt.0) write(u) idx,val
 end subroutine write_sparse

!---------------------------------------------------------------
 logical function read_sparse(u,p)
 integer, intent(in) :: u
 real(8), intent(inout) :: p(:,:,:,:,:)
 integer(8) m,k,t
 integer st,w,a,b,c
 integer(8), allocatable :: idx(:)
 real(8), allocatable :: val(:)
 read_sparse=.false.
 read(u,iostat=st) m
 if (st.ne.0 .or. m.lt.0) return
 allocate(idx(m),val(m))
 if (m.gt.0) then
    read(u,iostat=st) idx,val
    if (st.ne.0) return
 endif
 p(1,:,:,:,:)=0
 do k=1,m
    t=idx(k)-1
    w=int(mod(t,int(nkc,8)))+1 ; t=t/nkc
    a=int(mod(t,int(ndyn,8)))+1 ; t=t/ndyn
    b=int(mod(t,int(ndyn,8)))+1 ; c=int(t/ndyn)+1
    p(1,w,a,b,c)=val(k)
 enddo
 read_sparse=.true.
 end function read_sparse

!---------------------------------------------------------------
 subroutine read_whole(f,txt,ex)
!! the bytes of file f (ex = .false. if it does not exist)
 character(len=*), intent(in) :: f
 character(len=:), allocatable, intent(out) :: txt
 logical, intent(out) :: ex
 integer u,n
 inquire(file=f,exist=ex,size=n)
 if (.not.ex) then
    allocate(character(len=0) :: txt)
    return
 endif
 allocate(character(len=max(n,0)) :: txt)
 open(newunit=u,file=f,form='unformatted',access='stream',status='old')
 if (n.gt.0) read(u) txt
 close(u)
 end subroutine read_whole

!---------------------------------------------------------------
 subroutine mark_gamma_acoustic()
!! gamma_acoustic(la,nk): the 3 acoustic modes at Gamma of the mesh, the rigid translations
!! (translation_weight > translation_min, module phonon_rules; found from the eigenvector, not the
!! band index). omega -> 0 makes their V3 (1/sqrt(omega1 omega2 omega3)) and occupation diverge;
!! they carry no heat and have zero weight in the k-sum, so they are excluded from every sum:
!! V3 = 0, v = 0, F = 0. Their omega^2 is kept as computed.
 use phonon_rules, only : translation_weight, translation_min
 integer kk,l,n
 n=0
 do kk=1,nkc
    if (sqrt(sum(kpc(:,kk)**2)).gt.1d-10) cycle
    do l=1,ndyn
       if (translation_weight(natoms0,atom0(1:natoms0)%mass,eigenvec(:,l,kk)).gt.translation_min) then
          gamma_acoustic(l,kk)=.true.
          veloc(:,l,kk)=0
          n=n+1
          write(ulog,'(a,i4,a,g12.4)')' MARK_GAMMA_ACOUSTIC: Gamma, mode',l,' excluded from the sums, omega^2=', &
 &              eigenval(l,kk)
       endif
    enddo
 enddo
 if (n.ne.3) then
    write(ulog,*)' MARK_GAMMA_ACOUSTIC: found',n,' rigid translations at Gamma, expected 3'
    error stop 'MARK_GAMMA_ACOUSTIC: not 3 acoustic modes at Gamma (is Gamma on the mesh? force constants?)'
 endif
 end subroutine mark_gamma_acoustic

!---------------------------------------------------------------
 subroutine check_v3_inputs()
!! V3DELTA keeps copies (input_<name>) of the files V3*delta depends on. If any present file
!! differs from its copy (or one exists and the other not), the k######.bin files were made
!! with other force constants or another structure: they are removed and the copies renewed.
 character(len=*), parameter :: inputs(5) = [character(len=17) :: 'lat_fc.dat','fc2.dat', &
     'fc3.dat','structure.params','dielectric.params']
 character(len=:), allocatable :: a,b
 logical ea,eb,same,old
 integer n,u,kk
 same=.true.
 do n=1,size(inputs)
    call read_whole(trim(inputs(n)),a,ea)
    call read_whole(trim(v3dir)//'input_'//trim(inputs(n)),b,eb)
    if ((ea.neqv.eb) .or. (a.ne.b) .or. (len(a).ne.len(b))) same=.false.
 enddo
 if (same) then
    write(ulog,*)' V3DELTA: made from the same lat_fc/fc2/fc3/structure/dielectric files; its points are reused if on this mesh'
    return
 endif
 old=.false.
 do kk=1,nibz
    inquire(file=trim(v3file(kk)),exist=ea)
    if (ea) then
       old=.true.
       open(newunit=u,file=trim(v3file(kk)),status='old')
       close(u,status='delete')
    endif
 enddo
 if (old) then
    write(ulog,*)' V3DELTA: made from other lat_fc/fc2/fc3/structure/dielectric files: removed, recomputed'
    write(*,*)' V3DELTA was made from other lat_fc/fc2/fc3/structure/dielectric files: recomputed'
 endif
 do n=1,size(inputs)
    call read_whole(trim(inputs(n)),a,ea)
    if (ea) then
       open(newunit=u,file=trim(v3dir)//'input_'//trim(inputs(n)),form='unformatted', &
            access='stream',status='replace')
       write(u) a
       close(u)
    else
       inquire(file=trim(v3dir)//'input_'//trim(inputs(n)),exist=eb)
       if (eb) then
          open(newunit=u,file=trim(v3dir)//'input_'//trim(inputs(n)),status='old')
          close(u,status='delete')
       endif
    endif
 enddo
 end subroutine check_v3_inputs

!---------------------------------------------------------------
 subroutine v3_delta_ibz()
!! |V3|^2 * delta (tetrahedra), temperature independent: P1smpi (coalescence), P2smpi (decay)
 integer nv3o,nnew,nold
 call split_range(nibz,kglob(1),kglob(2))
 nloc=max(kglob(2)-kglob(1)+1,0)
 write(ulog,*)' this rank does IBZ points ',kglob,' of ',nibz
 call allocate_iter(nibz,nkc,ndyn)
 call cal_freq(nkc,ndyn)
 if (v3_store.eq.1) then                               ! all of this rank's points in memory
    allocate(v33s8(nloc,nkc,ndyn,ndyn,ndyn))
    allocate(P1smpi(nloc,nkc,ndyn,ndyn,ndyn),P2smpi(nloc,nkc,ndyn,ndyn,ndyn))
    P1smpi=0 ; P2smpi=0
    if (nloc.gt.0) call v3_delta(kglob)
    deallocate(v33s8)
    call timing('V3*delta in memory')
 else                                                  ! one file per IBZ point, reused if present
    if (root) ierr = c_mkdir(trim(v3dir)//c_null_char, int(o'755',c_int))
    if (root) call check_v3_inputs()
    call MPI_BARRIER(MPI_COMM_WORLD,ierr)
    allocate(v33s8(1,nkc,ndyn,ndyn,ndyn))
    allocate(P1smpi(1,nkc,ndyn,ndyn,ndyn),P2smpi(1,nkc,ndyn,ndyn,ndyn))
    nnew=0 ; nold=0
    do k=kglob(1),kglob(2)
       if (read_v3(k)) then
          nold=nold+1
          cycle
       endif
       ksub=[k,k]
       P1smpi=0 ; P2smpi=0
       call v3_delta(ksub)
       call write_v3(k)
       nnew=nnew+1
    enddo
    deallocate(v33s8)
    write(ulog,*)' V3*delta: ',nnew,' IBZ points computed, ',nold,' read from ',trim(v3dir)
    call timing('V3*delta on disk')
 endif
 end subroutine v3_delta_ibz

!---------------------------------------------------------------
 subroutine v3_delta(kr)
!! P1smpi, P2smpi of the IBZ points kr (2.1, 2026-11-09). Before 2.1 every |V3|^2 of the point was
!! computed (nkc*ndyn^3 matrix elements) and then weighted by the tetrahedron delta, which is zero for
!! about 98 % of them (Cu2O 18^3: 0.9-1.5 % of P1, P2 nonzero). Now: (1) the tetrahedron weights alone
!! (calculate_FGR_mpi2 with |V3|^2 = 1; they depend on the frequencies only); (2) v3_need = the elements
!! these weights need, closed over the degenerate sets; (3) only those |V3|^2; (4) their degenerate
!! average as before; (5) P = weight x |V3|^2 as calculate_FGR_mpi2 forms it; (6) the degenerate average
!! of P as before. Same P up to rounding: (sum_t c_t/6) F instead of sum_t (c_t/6 F).
 integer, intent(in) :: kr(2)
 integer nv3w,nv3c
 nv3w=(kr(2)-kr(1)+1)*nkc*ndyn**3
 v3_weights_only=.true.
 call calculate_FGR_mpi2(kr,ndyn,nv3w)                  ! (1) weights in P1smpi, P2smpi
 v3_weights_only=.false.
 call v3_needed(kr)                                     ! (2)
 write(ulog,'(a,2i7,a,f8.4,a)')' V3*delta: IBZ points ',kr,': ',100*count(v3_need)/dble(size(v3_need)), &
      ' % of the |V3|^2 elements needed'
 call calculate_w3_ibz_split_sq(kr,nv3w,ndyn,nkc,kpc,eigenval,eigenvec,nv3c)   ! (3)
 deallocate(v3_need)
 call average_degenerate_v3(kr)                         ! (4)
 call apply_v3_weights(kr)                              ! (5)
 call average_degenerate_p(kr)                          ! (6)
 end subroutine v3_delta

!---------------------------------------------------------------
 subroutine v3_needed(kr)
!! v3_need(s,n2,l1,l2,l3): the |V3|^2 elements the weights in P1smpi, P2smpi multiply. Process 1 of
!! calculate_FGR_mpi2 puts the element of q2 = w at P1(w), process 2 that of q2 = -w at P2(w)
!! (F_arbi(nk2n) with nk2n the index of -q2). average_degenerate_v3 mixes the partners of each
!! degenerate set at q1, q2 and q3 = -q1-q2, so the partners of a needed element are needed too.
 use lattice, only : g1,g2,g3
 integer, intent(in) :: kr(2)
 integer s,n1,n2,i1,i3,ia,ib,ic,ins,ng,w,l1,l2,l3
 integer g(ndyn),mw(nkc)
 real(8) q(3)
 if (allocated(v3_need)) deallocate(v3_need)
 allocate(v3_need(kr(2)-kr(1)+1,nkc,ndyn,ndyn,ndyn))
 v3_need=.false.
 do w=1,nkc
    q=-kpc(:,w)
    call get_k_info(q,NC,mw(w),ia,ib,ic,g1,g2,g3,ins)
 enddo
 s=0
 do n1=kr(1),kr(2)
    s=s+1
    do l3=1,ndyn
    do l2=1,ndyn
    do l1=1,ndyn
    do w=1,nkc
       if (P1smpi(s,w,l1,l2,l3).ne.0d0) v3_need(s,w,l1,l2,l3)=.true.
       if (P2smpi(s,w,l1,l2,l3).ne.0d0) v3_need(s,mw(w),l1,l2,l3)=.true.
    enddo
    enddo
    enddo
    enddo
    i1=mapinv(n1)
    call degenerate_sets(i1,g,ng)
    call close_axis(s,0,1,g,ng)
    do n2=1,nkc
       call degenerate_sets(n2,g,ng)
       call close_axis(s,n2,2,g,ng)
       q=-kpc(:,i1)-kpc(:,n2)
       call get_k_info(q,NC,i3,ia,ib,ic,g1,g2,g3,ins)
       call degenerate_sets(i3,g,ng)
       call close_axis(s,n2,3,g,ng)
    enddo
 enddo
 end subroutine v3_needed

!---------------------------------------------------------------
 subroutine close_axis(s,n2,ax,grp,n)
!! v3_need(s,n2,...) true for every member of a degenerate set along axis ax (1: l1, 2: l2, 3: l3) when it
!! is true for one of them; n2 = 0: every q2
 integer, intent(in) :: s,n2,ax,grp(ndyn),n
 integer k,a,b,m,qa,qb,q2
 logical(1) any1
 if (n.eq.ndyn) return                                  ! no degenerate set
 if (n2.eq.0) then
    qa=1 ; qb=nkc
 else
    qa=n2 ; qb=n2
 endif
 do k=1,n
    if (count(grp.eq.k).lt.2) cycle
    do q2=qa,qb
    do b=1,ndyn
    do a=1,ndyn
       any1=.false.
       do m=1,ndyn
          if (grp(m).ne.k) cycle
          select case (ax)
          case (1) ; any1 = any1 .or. v3_need(s,q2,m,a,b)
          case (2) ; any1 = any1 .or. v3_need(s,q2,a,m,b)
          case (3) ; any1 = any1 .or. v3_need(s,q2,a,b,m)
          end select
       enddo
       if (.not.any1) cycle
       do m=1,ndyn
          if (grp(m).ne.k) cycle
          select case (ax)
          case (1) ; v3_need(s,q2,m,a,b)=.true.
          case (2) ; v3_need(s,q2,a,m,b)=.true.
          case (3) ; v3_need(s,q2,a,b,m)=.true.
          end select
       enddo
    enddo
    enddo
    enddo
 enddo
 end subroutine close_axis

!---------------------------------------------------------------
 subroutine apply_v3_weights(kr)
!! P1smpi, P2smpi (the tetrahedron weights) times |V3|^2 as calculate_FGR_mpi2 forms it from v33s8:
!! x (2 pi)^2/nkc, and 0 for an acoustic mode (index <= 3) of q2 or q3 at Gamma (index NC/2+1 in
!! every direction). Process 1: q2 = kpc(w), q3 = q1+q2, into P1(w); process 2: q2 = kpc(j), Gamma
!! tested on -q2, q3 = q1+q2, into P2(index of -q2). Same code as there.
 use lattice, only : g1,g2,g3
 integer, intent(in) :: kr(2)
 integer s,n1,i,j,ii,jj,kk,ins,i2,j2,k2,i3,j3,k3,nk2,nk3
 integer nk2n(nkc)
 logical gam2(nkc),gam2n(nkc),gam3(nkc)
 real(8) q1(3),q2(3),f
 s=0
 do n1=kr(1),kr(2)
    s=s+1
    i=mapinv(n1)
    q1=kpc(:,i)
    do j=1,nkc
       q2=kpc(:,j)
       call get_k_info(q2,NC,nk2,i2,j2,k2,g1,g2,g3,ins)
       gam2(j) = i2.eq.NC(1)/2+1 .and. j2.eq.NC(2)/2+1 .and. k2.eq.NC(3)/2+1
       call get_k_info(-q2,NC,nk2n(j),i2,j2,k2,g1,g2,g3,ins)
       gam2n(j) = i2.eq.NC(1)/2+1 .and. j2.eq.NC(2)/2+1 .and. k2.eq.NC(3)/2+1
       call get_k_info(q1+q2,NC,nk3,i3,j3,k3,g1,g2,g3,ins)
       gam3(j) = i3.eq.NC(1)/2+1 .and. j3.eq.NC(2)/2+1 .and. k3.eq.NC(3)/2+1
    enddo
    do kk=1,ndyn
    do jj=1,ndyn
    do ii=1,ndyn
    do j=1,nkc
       f=v33s8(s,j,ii,jj,kk) * (2*pi)**2 / nkc
       if ((jj.le.3 .and. gam2(j)) .or. (kk.le.3 .and. gam3(j))) then
          P1smpi(s,j,ii,jj,kk)=0
       else
          P1smpi(s,j,ii,jj,kk)=P1smpi(s,j,ii,jj,kk)*f
       endif
       if ((jj.le.3 .and. gam2n(j)) .or. (kk.le.3 .and. gam3(j))) then
          P2smpi(s,nk2n(j),ii,jj,kk)=0
       else
          P2smpi(s,nk2n(j),ii,jj,kk)=P2smpi(s,nk2n(j),ii,jj,kk)*f
       endif
    enddo
    enddo
    enddo
    enddo
 enddo
 end subroutine apply_v3_weights

!---------------------------------------------------------------
 subroutine thermal_rates(it_first)
!! for the present temperature: P1,P2 (= P*smpi times occupations), Q of this rank's points
!! and (job 2) its rows of the collision matrix
 logical, intent(in) :: it_first
 integer kk
 if (it_first) then
    allocate(Qloc(nloc,ndyn),QNloc(nloc,ndyn),QUloc(nloc,ndyn))
    if (job.eq.2) allocate(CMloc(nloc*ndyn*3,nibz*ndyn*3))
 endif
 if (allocated(P1)) deallocate(P1,P2,Piso)
 if (allocated(Qvaluempi)) deallocate(Qvaluempi,Qvalue_Nmpi,Qvalue_Umpi)
 if (allocated(Collision_Matrixmpi)) deallocate(Collision_Matrixmpi)
 if (v3_store.eq.1) then
    call allocate_FGR(nloc,nkc,ndyn,ndyn,ndyn)
    allocate(Qvaluempi(nloc,ndyn),Qvalue_Nmpi(nloc,ndyn),Qvalue_Umpi(nloc,ndyn))
    if (nloc.gt.0) then
       call calculate_tauRTA_mpi2(kglob,ndyn,tempk)
       if (allocated(tauinv_el)) call add_iso_q(kglob)
       if (job.eq.2) then
          allocate(Collision_Matrixmpi(nloc*ndyn*3,nibz*ndyn*3))
          call CollisionMatrix_mpi(kglob,ndyn)
          CMloc=Collision_Matrixmpi
       endif
    endif
    Qloc=Qvaluempi ; QNloc=Qvalue_Nmpi ; QUloc=Qvalue_Umpi
 else
    call allocate_FGR(1,nkc,ndyn,ndyn,ndyn)
    allocate(Qvaluempi(1,ndyn),Qvalue_Nmpi(1,ndyn),Qvalue_Umpi(1,ndyn))
    if (job.eq.2) allocate(Collision_Matrixmpi(ndyn*3,nibz*ndyn*3))
    do kk=kglob(1),kglob(2)
       kl=kk-kglob(1)+1
       if (.not.read_v3(kk)) then
          write(*,*)'rank ',rank,': cannot read ',trim(v3file(kk))
          call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
       endif
       ksub=[kk,kk]
       call calculate_tauRTA_mpi2(ksub,ndyn,tempk)
       if (allocated(tauinv_el)) call add_iso_q(ksub)
       Qloc(kl,:)=Qvaluempi(1,:) ; QNloc(kl,:)=Qvalue_Nmpi(1,:) ; QUloc(kl,:)=Qvalue_Umpi(1,:)
       if (job.eq.2) then
          call CollisionMatrix_mpi(ksub,ndyn)
          CMloc((kl-1)*ndyn*3+1:kl*ndyn*3,:)=Collision_Matrixmpi
       endif
    enddo
 endif
 end subroutine thermal_rates

!---------------------------------------------------------------
 subroutine total_kappa(kt)
 real(8), intent(out) :: kt(3,3)
 kt=sum(kappa,dim=1)
 end subroutine total_kappa

!---------------------------------------------------------------
 subroutine isotope_rates()
!! 2026-12-03 (user): isotope (mass-disorder) scattering, Tamura, PRB 27, 858 (1983):
!!   1/tau(q,l) = pi/2 w^2 sum_l' (1/N) sum_q' delta(w - w'(q',l')) sum_k g_k |e_k(q,l)^+ e_k(q',l')|^2
!! g_k = sum_i f_i (1 - m_i/mbar)^2 over the natural abundances (cal_g, sub.f90). w in 1/cm; the delta function
!! by the tetrahedra of calc_tet, as in calculate_FGR_mpi2 (weights c/6 per corner); the rate, in 1/cm, is
!! turned into 1/s with 2 pi c (Tamura's formula is in angular frequency). The rate goes on the diagonal of the
!! collision matrix (Q, via add_iso_q); the scattering into the other modes (off-diagonal) via Pel.
!! Degenerate modes at q get their average rate, as the 3-phonon rates.
!! No arguments. Uses eigenvec, frequency (all mesh points), tet, mapinv, kglob (this rank's IBZ points), atname.
!! Out (program variables): tauinv_iso(nibz,ndyn) rate (1/s), every rank; adds the corner contributions to
!!      Pel(ib-pel_off, q2, l1, l2) (allocated by the caller); file iso_rates.dat (root).
 integer ib,n1,l1,l2,jt,kt,w,a,ng,m,grp(ndyn),ntet,u
 real(8) om1,r,g_at(natoms0)
 real(8), allocatable :: loc(:,:),gsw(:,:)
 do a=1,natoms0
    call cal_g(atname(atom_type(a)),g_at(a))
 enddo
 if (root) then
    write(ulog,*)'ISOTOPES: Tamura rate, g per atom (natural abundances):'
    do a=1,natoms0
       write(ulog,'(a,i4,1x,a2,es14.6)')'   atom ',a,atname(atom_type(a)),g_at(a)
    enddo
 endif
 ntet=nkc*6
 allocate(loc(max(nloc,1),ndyn),gsw(nkc,ndyn),tauinv_iso(nibz,ndyn))   ! Pel allocated by the caller
 loc=0
 do ib=kglob(1),kglob(2)
    n1=mapinv(ib)
    do l1=1,ndyn
       om1=frequency(n1,l1)
       if (.not.(om1.gt.1d-8)) cycle            ! Gamma translations (and any unstable mode): no rate
       do w=1,nkc                               ! sum_k g_k |e_k(q1,l1)^+ e_k(q2,l2)|^2 for every q2, l2
          do l2=1,ndyn
             r=0
             do a=1,natoms0
                r=r+g_at(a)*abs(dot_product(eigenvec(3*a-2:3*a,l1,n1),eigenvec(3*a-2:3*a,l2,w)))**2
             enddo
             gsw(w,l2)=r
          enddo
       enddo
       r=0
       do l2=1,ndyn
          do jt=1,ntet ; do kt=1,4
             tet(jt)%p(kt)%w=frequency(tet(jt)%p(kt)%i,l2)
          enddo ; enddo
          call weight_tet(nc(1),nc(2),nc(3),om1)
          do jt=1,ntet ; do kt=1,4
             r=r+gsw(tet(jt)%p(kt)%i,l2)*tet(jt)%p(kt)%c/6d0
             Pel(ib-pel_off,tet(jt)%p(kt)%i,l1,l2)=Pel(ib-pel_off,tet(jt)%p(kt)%i,l1,l2) &
 &              +pi/2*om1**2*gsw(tet(jt)%p(kt)%i,l2)*tet(jt)%p(kt)%c/6d0/nkc*(2*pi*c_light*100)
          enddo ; enddo
       enddo
       loc(ib-kglob(1)+1,l1)=pi/2*om1**2*r/nkc*(2*pi*c_light*100) ! 1/s; sum_tet c/6 = nkc*DOS, so 1/N = 1/nkc
    enddo
    call degenerate_sets(n1,grp,ng)
    do m=1,ng
       if (count(grp.eq.m).gt.1) loc(ib-kglob(1)+1,:)=merge(sum(loc(ib-kglob(1)+1,:),mask=grp.eq.m)/count(grp.eq.m), &
 &                                                         loc(ib-kglob(1)+1,:),grp.eq.m)
    enddo
 enddo
 call gather_2d(loc(1:nloc,:),tauinv_iso)
 deallocate(loc,gsw)
 if (root) then
    open(newunit=u,file='iso_rates.dat',status='replace')
    write(u,'(a)')'# Tamura isotope scattering rate (natural abundances); ibz, mode, omega (1/cm), 1/tau_iso (1/s)'
    do ib=1,nibz
       do l1=1,ndyn
          write(u,'(2i6,f12.4,es14.6)')ib,l1,frequency(mapinv(ib),l1),tauinv_iso(ib,l1)
       enddo
    enddo
    close(u)
 endif
 call timing('isotope rates')
 end subroutine isotope_rates

!---------------------------------------------------------------
 subroutine disorder_rates(fname,outname,tauinv)
!! 2026-12-03 (user): elastic phonon scattering by static disorder given as DISORDER PATTERNS (file format 2):
!! fc2_disorder.dat (FC2 disorder, written by FOCEX) or point_defects.dat (user). Each pattern p is a random
!! perturbation xi_p V_p, <xi_p> = 0, <xi_p xi_p'> = w_p delta_pp', repeated independently in every cell;
!! V_p = FC2 changes (lines F tau1 a tau2 b n1 n2 n3 dPhi, eV/A^2, between (cell 0,tau1,a) and (cell n,tau2,b))
!! and mass changes (lines M tau dm/m). THERMACOND adds to each F element its transpose and the on-site terms of
!! the acoustic sum rule (-dPhi on both atoms), so translations do not scatter; an F line with tau2 = tau1 and
!! n = 0 is an explicit on-site element (no transpose, no sum-rule term). First-order Born (Fermi golden rule):
!!   1/tau(q,l) = pi/(2 w^2) (1/N) sum_{q'l'} delta(w - w') sum_p w_p |A_p(q'l', ql)|^2,
!!   A_p = sum_{s,s'} W_s(q'l')^* [ C_p - w^2 Cm_p ]_{ss'} W_s'(ql),  W_(tau,n)(ql) = e_tau(ql) exp(i q.R_n)/sqrt(m_tau)
!! (gauge of set_dynamical_matrix), Cm_p = diag(dm/m m_tau) (a mass change acts on shell as -w^2 dm). Terms of one
!! pattern add coherently, patterns incoherently. A single M term with w_p = g per atom is Tamura's isotope rate.
!! Delta functions and units as isotope_rates (tetrahedra, 1/nkc; (eV/A^2/uma)^2 -> (1/cm)^4 by cnst^4; 1/cm -> 1/s
!! by 2 pi c). Degenerate modes at q get their average rate.
!! In:  fname  pattern file (fc2_disorder.dat or point_defects.dat); outname  rate file to write.
!! Out: tauinv(nibz,ndyn)  rate (1/s), every rank; adds the corner contributions (rate of l1 at the IBZ point
!!      into l2 at q2) to Pel(ib-pel_off, q2, l1, l2) for the off-diagonal elastic terms; file outname (root).
!! Stops (MPI_ABORT) on a missing file, an unknown format, or atoms/directions outside the structure.
 use lattice, only : r01,r02,r03
 character(len=*), intent(in) :: fname,outname
 real(8), allocatable, intent(out) :: tauinv(:,:)
 integer u,fmt,npat,p,t,nt,i,j,k,ib,n1,l1,l2,jt,kt,ng,m,grp(ndyn),ntet,ta,tb,al,be,nc3(3),nsg,si,sj,ns,idx
 integer, allocatable :: pnt(:),pst(:),tf(:,:),sit(:,:),psite(:)       ! per pattern: #terms, first term; term data
 real(8), allocatable :: pw(:),tv(:),W(:,:,:),loc(:,:),G(:,:),Cp(:,:),Cm(:,:),om2(:)
 complex(8), allocatable :: Wq(:,:),B1(:,:),V(:,:),A(:,:)
 character, allocatable :: ttyp(:)
 integer, allocatable :: sloc(:)
 real(8) om1,r,rv(3),c2,mm(natoms0)
 complex(8), allocatable :: Wall(:,:,:)
 character(len=400) line
 character ch
 logical ex
 inquire(file=fname,exist=ex)
 if (.not.ex) then
    if (root) write(*,*)'latdyn.params line 11 (FC2 disorder 0/1, point defects 0/1): '//trim(fname)//' is asked for but missing'
    call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
 endif
 do i=1,natoms0 ; mm(i)=atom0(i)%mass ; enddo
! ---- read: patterns, terms; sites (tau, cell) collected over the whole file
 open(newunit=u,file=fname,status='old')
 call fcd_nextl(u,line,fname) ; read(line,*) fmt
 if (fmt.ne.2) then
    if (root) write(*,*)trim(fname)//': format ',fmt,' not known (disorder patterns are format 2)'
    call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
 endif
 call fcd_nextl(u,line,fname) ; read(line,*) npat
 allocate(pnt(npat),pst(npat),pw(npat))
 nt=0
 ! first pass: count terms
 do p=1,npat
    call fcd_nextl(u,line,fname) ; read(line,*) k,pw(p),pnt(p)
    do t=1,pnt(p) ; call fcd_nextl(u,line,fname) ; enddo
    nt=nt+pnt(p)
 enddo
 rewind(u)
 allocate(ttyp(nt),tf(9,nt),tv(nt),sit(4,2*nt+1),psite(2*nt))
 call fcd_nextl(u,line,fname) ; call fcd_nextl(u,line,fname)
 t=0 ; nsg=0
 do p=1,npat
    call fcd_nextl(u,line,fname) ; pst(p)=t+1
    do k=1,pnt(p)
       call fcd_nextl(u,line,fname) ; t=t+1
       line=adjustl(line) ; ch=line(1:1) ; ttyp(t)=ch ; tf(:,t)=0
       if (ch.eq.'F' .or. ch.eq.'f') then
          ttyp(t)='F'
          read(line(2:),*) ta,al,tb,be,nc3,tv(t)
          tf(1:8,t)=[ta,al,tb,be,nc3(1),nc3(2),nc3(3),0]
       elseif (ch.eq.'M' .or. ch.eq.'m') then
          ttyp(t)='M'
          read(line(2:),*) ta,tv(t)
          tb=ta ; nc3=0 ; al=1 ; be=1
          tf(1:8,t)=[ta,1,ta,1,0,0,0,0]
       else
          if (root) write(*,*)trim(fname)//': term lines start with F or M: ',trim(line)
          call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
       endif
       if (ta.lt.1 .or. ta.gt.natoms0 .or. tb.lt.1 .or. tb.gt.natoms0 .or. al.lt.1 .or. al.gt.3 .or. be.lt.1 .or. be.gt.3) then
          if (root) write(*,*)trim(fname)//': atom or direction outside this structure: ',trim(line)
          call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
       endif
       tf(8,t)=dis_site(sit,nsg,ta,[0,0,0])        ! global site indices of the two atoms
       tf(9,t)=dis_site(sit,nsg,tb,nc3)
    enddo
 enddo
 close(u)
 if (root) then
    write(ulog,*)'DISORDER: '//trim(fname)//': patterns, terms, sites =',npat,nt,nsg
    write(*,'(a,i7,a,i8,a)')' disorder '//trim(fname)//': ',npat,' patterns, ',nt,' terms'
 endif
! ---- W of every site on the whole mesh: Wall(3*(site-1)+a, w, l) (1/sqrt(uma))
 allocate(Wall(3*nsg,nkc,ndyn))
 do i=1,nsg
    rv = sit(2,i)*[r01%x,r01%y,r01%z] + sit(3,i)*[r02%x,r02%y,r02%z] + sit(4,i)*[r03%x,r03%y,r03%z]
    ta = sit(1,i)
    do k=1,nkc
       Wall(3*i-2:3*i,k,:) = eigenvec(3*ta-2:3*ta,:,k)*exp(ci*dot_product(kpc(:,k),rv))/sqrt(mm(ta))
    enddo
 enddo
 c2 = 1d0/cnst**2                                   ! (1/cm)^2 -> eV/A^2/uma
 ntet=nkc*6
 allocate(loc(max(nloc,1),ndyn),tauinv(nibz,ndyn),G(nkc*ndyn,ndyn),om2(ndyn),sloc(nsg))
 loc=0
 do ib=kglob(1),kglob(2)
    n1=mapinv(ib)
    do l1=1,ndyn ; om2(l1)=max(frequency(n1,l1),0d0)**2*c2 ; enddo
    G=0
    do p=1,npat
! local sites of the pattern and its matrices C (FC2 changes) and Cm (mass changes), 3 ns x 3 ns
       ns=0 ; sloc=0
       do t=pst(p),pst(p)+pnt(p)-1
          do j=8,9
             if (sloc(tf(j,t)).eq.0) then ; ns=ns+1 ; sloc(tf(j,t))=ns ; psite(ns)=tf(j,t) ; endif
          enddo
       enddo
       allocate(Cp(3*ns,3*ns),Cm(3*ns,3*ns),Wq(nkc*ndyn,3*ns),B1(3*ns,ndyn),V(3*ns,ndyn),A(nkc*ndyn,ndyn))
       Cp=0 ; Cm=0
       do t=pst(p),pst(p)+pnt(p)-1
          si=3*(sloc(tf(8,t))-1) ; sj=3*(sloc(tf(9,t))-1) ; al=tf(2,t) ; be=tf(4,t)
          if (ttyp(t).eq.'M') then
             do k=1,3 ; Cm(si+k,si+k)=Cm(si+k,si+k)+tv(t)*mm(tf(1,t)) ; enddo
          elseif (si.eq.sj) then                    ! explicit on-site element
             Cp(si+al,si+be)=Cp(si+al,si+be)+tv(t)
          else
             Cp(si+al,sj+be)=Cp(si+al,sj+be)+tv(t) ; Cp(sj+be,si+al)=Cp(sj+be,si+al)+tv(t)
             Cp(si+al,si+be)=Cp(si+al,si+be)-tv(t) ; Cp(sj+be,sj+al)=Cp(sj+be,sj+al)-tv(t)
          endif
       enddo
       do i=1,ns
          idx=psite(i)
          do l2=1,ndyn
             Wq(nkc*(l2-1)+1:nkc*l2,3*i-2:3*i)=conjg(transpose(Wall(3*idx-2:3*idx,:,l2)))
          enddo
          B1(3*i-2:3*i,:)=Wall(3*idx-2:3*idx,n1,:)
       enddo
       V=matmul(Cp,B1)
       do l1=1,ndyn ; V(:,l1)=V(:,l1)-om2(l1)*matmul(Cm,B1(:,l1)) ; enddo
       A=matmul(Wq,V)                                ! A(q'l', l1), eV/A^2/uma
       G=G+pw(p)*abs(A)**2
       deallocate(Cp,Cm,Wq,B1,V,A)
    enddo
    G=G*cnst**4                                      ! (1/cm)^4
    do l1=1,ndyn
       om1=frequency(n1,l1)
       if (.not.(om1.gt.1d-8)) cycle                 ! Gamma translations (and any unstable mode): no rate
       r=0
       do l2=1,ndyn
          do jt=1,ntet ; do kt=1,4
             tet(jt)%p(kt)%w=frequency(tet(jt)%p(kt)%i,l2)
          enddo ; enddo
          call weight_tet(nc(1),nc(2),nc(3),om1)
          do jt=1,ntet ; do kt=1,4
             r=r+G(tet(jt)%p(kt)%i+nkc*(l2-1),l1)*tet(jt)%p(kt)%c/6d0
             Pel(ib-pel_off,tet(jt)%p(kt)%i,l1,l2)=Pel(ib-pel_off,tet(jt)%p(kt)%i,l1,l2) &
 &              +pi/2/om1**2*G(tet(jt)%p(kt)%i+nkc*(l2-1),l1)*tet(jt)%p(kt)%c/6d0/nkc*(2*pi*c_light*100)
          enddo ; enddo
       enddo
       loc(ib-kglob(1)+1,l1)=pi/2/om1**2*r/nkc*(2*pi*c_light*100)    ! 1/s; sum_tet c/6 = nkc*DOS
    enddo
    call degenerate_sets(n1,grp,ng)
    do m=1,ng
       if (count(grp.eq.m).gt.1) loc(ib-kglob(1)+1,:)=merge(sum(loc(ib-kglob(1)+1,:),mask=grp.eq.m)/count(grp.eq.m), &
 &                                                         loc(ib-kglob(1)+1,:),grp.eq.m)
    enddo
 enddo
 call gather_2d(loc(1:nloc,:),tauinv)
 deallocate(loc,G,om2,sloc,Wall,pnt,pst,pw,ttyp,tf,tv,sit,psite)
 if (root) then
    open(newunit=u,file=outname,status='replace')
    write(u,'(a)')'# elastic scattering rate from the disorder patterns of '//trim(fname)// &
 &               ' (Fermi golden rule); ibz, mode, omega (1/cm), 1/tau (1/s)'
    do ib=1,nibz
       do l1=1,ndyn
          write(u,'(2i6,f12.4,es14.6)')ib,l1,frequency(mapinv(ib),l1),tauinv(ib,l1)
       enddo
    enddo
    close(u)
 endif
 call timing('disorder rates '//trim(fname))

 end subroutine disorder_rates

!---------------------------------------------------------------
 integer function dis_site(sit,nsg,tau,n)
!! Index of the site (atom tau, cell n) in the site list of disorder_rates, appended if new.
!! In: tau atom of the primitive cell, n(3) cell (primitive vectors). In/out: sit(4,:) list (tau, n1, n2, n3),
!! nsg number of sites. Result: site index.
 integer, intent(inout) :: sit(:,:),nsg
 integer, intent(in) :: tau,n(3)
 integer q
 do q=1,nsg
    if (sit(1,q).eq.tau .and. all(sit(2:4,q).eq.n)) then ; dis_site=q ; return ; endif
 enddo
 nsg=nsg+1 ; sit(:,nsg)=[tau,n(1),n(2),n(3)] ; dis_site=nsg
 end function dis_site

!---------------------------------------------------------------
 subroutine finish_pel()
!! Averages Pel over degenerate modes, rows (l1 at the IBZ point) and columns (l2 at q2), as average_degenerate_p
!! does for P1, P2, so the elastic kernel does not depend on the choice of degenerate eigenvectors. Row sums
!! (the elastic 1/tau, already averaged per source) are unchanged by the column average.
!! No arguments. In/out: Pel (this rank's IBZ points kglob). Writes its memory size to the log.
 integer ib,n1,w,ng,m,grp(ndyn),l
 do ib=kglob(1),kglob(2)
    n1=mapinv(ib)
    call degenerate_sets(n1,grp,ng)
    do m=1,ng
       if (count(grp.eq.m).gt.1) call avg_rows(ib-pel_off,grp,m)
    enddo
    do w=1,nkc
       call degenerate_sets(w,grp,ng)
       do m=1,ng
          if (count(grp.eq.m).gt.1) call avg_cols(ib-pel_off,w,grp,m)
       enddo
    enddo
 enddo
 if (root) write(ulog,'(a,f10.1,a)')'ELASTIC: Pel (off-diagonal elastic terms) in memory per rank, MB =', &
 &   8d0*size(Pel)/1d6
 end subroutine finish_pel

 subroutine avg_rows(i,grp,m)
!! Replaces the rows Pel(i,:,l,:) of the modes l in degenerate set m by their average.
!! In: i local IBZ row of Pel, grp(ndyn) set of each mode (degenerate_sets), m the set. In/out: Pel.
 integer, intent(in) :: i,grp(:),m
 integer l,cnt
 real(8), allocatable :: av(:,:)
 allocate(av(nkc,ndyn)) ; av=0 ; cnt=0
 do l=1,ndyn
    if (grp(l).eq.m) then ; av=av+Pel(i,:,l,:) ; cnt=cnt+1 ; endif
 enddo
 av=av/cnt
 do l=1,ndyn
    if (grp(l).eq.m) Pel(i,:,l,:)=av
 enddo
 deallocate(av)
 end subroutine avg_rows

 subroutine avg_cols(i,w,grp,m)
!! Replaces the columns Pel(i,w,:,l) of the modes l (at mesh point w) in degenerate set m by their average.
!! In: i local IBZ row, w mesh point (FBZ index), grp(ndyn) sets at w, m the set. In/out: Pel.
 integer, intent(in) :: i,w,grp(:),m
 integer l,cnt
 real(8) av(ndyn)
 av=0 ; cnt=0
 do l=1,ndyn
    if (grp(l).eq.m) then ; av=av+Pel(i,w,:,l) ; cnt=cnt+1 ; endif
 enddo
 av=av/cnt
 do l=1,ndyn
    if (grp(l).eq.m) Pel(i,w,:,l)=av
 enddo
 end subroutine avg_cols


!---------------------------------------------------------------
 subroutine fcd_nextl(u,line,fname)
!! Reads the next line of a disorder-pattern file that is neither empty nor a comment ('#').
!! In: u open unit, fname file name (for the message). Out: line. Stops (MPI_ABORT) at the end of the file.
 integer, intent(in) :: u
 character(len=*), intent(out) :: line
 character(len=*), intent(in) :: fname
 integer ios_
 do
    read(u,'(a)',iostat=ios_) line
    if (ios_.ne.0) then
       if (root) write(*,*)trim(fname)//': unexpected end of file'
       call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
    endif
    if (len_trim(line).gt.0 .and. index(adjustl(line),'#').ne.1) exit
 enddo
 end subroutine fcd_nextl

!---------------------------------------------------------------
 subroutine boundary_rates()
!! 2026-12-26 (user): boundary scattering, 1/tau_b(q,l) = |v(q,l)| / L, L = the sample length of latdyn.params
!! line 13 (lmicron, microns; <= 0: no boundary scattering, this routine is then not called). A relaxation towards
!! equilibrium (diffuse boundary): it goes on the diagonal of the collision matrix only (Q, via add_iso_q, like the
!! other elastic rates) and has no scattering-in term (nothing in Pel). Added to the total rate of BOTH solutions
!! (three-phonon only; + isotopes / defects). A mode with v = 0 gets no boundary rate.
!! Degenerate modes at q (degtol) get one rate, from the root mean square of their |v|: the velocities of the
!! members of a degenerate set depend on the basis chosen in the set.
!! No arguments. Uses veloc (units of c), frequency, mapinv, lmicron.
!! Out (program variable): tauinv_bnd(nibz,ndyn) rate (1/s), every rank; lines in the log (root: also the screen).
 integer ib,l1,l2,m
 real(8) v2
 if (.not.allocated(tauinv_bnd)) allocate(tauinv_bnd(nibz,ndyn))
 do ib=1,nibz
    l1=1
    do while (l1.le.ndyn)
       l2=l1                                               ! l1..l2: a set of degenerate modes (sorted frequencies)
       do while (l2.lt.ndyn)
          if (abs(frequency(mapinv(ib),l2+1)-frequency(mapinv(ib),l1)).gt.degtol) exit
          l2=l2+1
       enddo
       v2=0
       do m=l1,l2
          v2=v2+sum(veloc(:,m,mapinv(ib))**2)
       enddo
       tauinv_bnd(ib,l1:l2)=c_light*sqrt(v2/(l2-l1+1))/(lmicron*1d-6)     ! m/s over m = 1/s
       l1=l2+1
    enddo
 enddo
 write(ulog,'(a,es12.5,a,2(1x,es11.4))')' BOUNDARY_RATES: sample length L =',lmicron, &
 &   ' microns; 1/tau_b = |v|/L, smallest and largest (1/s):',minval(tauinv_bnd),maxval(tauinv_bnd)
 end subroutine boundary_rates

!---------------------------------------------------------------
 subroutine add_iso_q(kr)
!! Adds the elastic rate (boundary + isotopes + point defects + FC2 disorder, tauinv_el) to Qvaluempi of the IBZ points
!! kr(1):kr(2) (rows 1.. of Qvaluempi) at the present T,
!! as Q = (1/tau) n(n+1) / (100 c), the form of the 3-phonon Q (Qandtau: 1/tau = Q 100 c / (n(n+1))). So it also
!! enters the collision-matrix diagonal (CollisionMatrix_mpi: -Qvaluempi) and, through Qvalue, F_RTA and the
!! iteration (update_mpi, GMRES).
!! In: kr(2) first and last global IBZ index of the rows held in Qvaluempi. Uses dist (present T), tauinv_el.
!! In/out: Qvaluempi.
 integer, intent(in) :: kr(2)
 integer ib,l1
 real(8) nb
 do ib=kr(1),kr(2)
    do l1=1,ndyn
       nb=dist(mapinv(ib),l1)
       Qvaluempi(ib-kr(1)+1,l1)=Qvaluempi(ib-kr(1)+1,l1)+tauinv_el(ib,l1)*nb*(nb+1)/(c_light*100)
    enddo
 enddo
 end subroutine add_iso_q

!---------------------------------------------------------------
 subroutine kappa_all_temperatures()
!! For each temperature: RTA, then the direct (job 2) or iterative (job 3) solution. Done twice (2026-12-25, user):
!! pass 1 (scat_pass = 1) with three-phonon scattering only, files in the run folder as before; pass 2 with the
!! elastic scattering added -- isotopes (natural abundances) always, FC2 disorder and point defects when line 11 of
!! latdyn.params asks for them -- and the same file names in the folder scat_dir = 'isotopes/' (or
!! 'isotopes_defects/' with FC2 disorder or point defects). V3*delta is the same for both.
!! Boundary scattering (2026-12-26, user): when the sample length of latdyn.params line 13 is > 0, the rate |v|/L
!! (boundary_rates) is part of the total rate of both solutions; then pass 1 is three-phonon + boundary scattering.
!! No arguments. Uses the program's variables; sets scat_pass, scat_dir (module phi3), Pel, tauinv_el, tauinv_bnd.
 integer n,st
 real(8), allocatable :: CMt(:,:),CMg(:,:),Ax(:)
 character(len=40) od
 character(len=200) what
 character(len=60) bnd
 n=nibz*ndyn*3
 bnd=' '
 if (lmicron.gt.0) then
    write(bnd,'(a,es10.3,a)')' + boundary scattering (L =',lmicron,' microns)'
    call boundary_rates()
 endif
 allocate(FFF(nibz,ndyn,3))
 allocate(kappa_k(nibz,ndyn,3,3),cR_k(nibz,ndyn,3,3),wP_k(nibz,ndyn,3,3),wC_k(nibz,ndyn,3,3),tauinvR(nibz,ndyn))
 if (job.eq.2) allocate(RHS(n),DirectSolution(n))
 do scat_pass=1,2
 od=' '
 if (scat_pass.eq.1) then
    what='three-phonon scattering only'
    if (lmicron.gt.0) what='three-phonon'
 else
    od='isotopes/' ; what='three-phonon + isotope scattering (natural abundances)'
    if (fcdis.eq.1 .or. pdef.eq.1) od='isotopes_defects/'
    if (fcdis.eq.1) what=trim(what)//' + FC2 disorder (fc2_disorder.dat)'
    if (pdef.eq.1)  what=trim(what)//' + point defects (point_defects.dat)'
    st = c_mkdir(trim(od)//c_null_char, int(o'755',c_int))     ! every rank, in its own folder (Qvalue.dat); exists already: left as it is
 endif
 what=trim(what)//trim(bnd)
 scat_dir=od ; scat_root=root
 write(ulog,'(a,i2,a)')' ######## SOLUTION ',scat_pass,': '//trim(what)//'; files in ./'//trim(od)
 if (root) write(*,'(a,i2,a)')' THERMACOND: solution ',scat_pass,' of 2: '//trim(what)//'; files in ./'//trim(od)
 if (root) then
    open(newunit=usum,file=trim(od)//'kappa_summary.dat',status='replace')
    if (scat_pass.eq.2 .or. lmicron.gt.0) write(usum,'(a)')'# scattering: '//trim(what)
    write(usum,'(a)')'# kappa (W/mK) versus T: average (xx+yy+zz)/3, then xx yy zz, for RTA = kappa_P (the RTA'// &
 &   ' with degenerate modes as blocks), the full solution (job 2 direct, job 3 iterative; same block form)'
    write(usum,'(a)')'# and Wigner = kappa_P + kappa_C (Simoncelli-Marzari-Mauri). Per mode and cumulative: kappa_modes_T*.dat,'// &
 &   ' kappa_cumul_mfp_T*.dat, kappa_cumul_freq_T*.dat'
    write(usum,'(a)')'# Wigner full = full solution + kappa_C (populations from the full BTE, coherences with RTA linewidths)'
    write(usum,'(a)')'# T(K)  RTA: avg xx yy zz   full: avg xx yy zz   Wigner: avg xx yy zz   Wigner full: avg xx yy zz'
    open(newunit=uwm,file=trim(od)//'kappa_wigner_modes.dat',status='replace')
    write(uwm,'(a)')'# Wigner kappa (W/mK) summed over the lowest bands at every q (TA1 = band 1, TA2 = band 2,'// &
 &   ' LA = band 3; by frequency): band 1, bands 1-2, bands 1-3, all bands (= the total)'
    write(uwm,'(a)')'# kappa_C of a pair of modes counted half to each. Columns: T(K), then for each of the 4: avg xx yy zz'
    write(uwm,'(a)')'# T(K)  TA1: avg xx yy zz   TA1+TA2: avg xx yy zz   TA1+TA2+LA: avg xx yy zz   all: avg xx yy zz'
    tauf=3450 ; kapRTA=6450 ; ukvt=6460
    open(tauf,file=trim(od)//'tau_RTA.dat',status='unknown')
    open(kapRTA,file=trim(od)//'kappa_RTA.dat',status='unknown')
    open(ukvt,file=trim(od)//'kappa_vs_T.dat',status='unknown')
    ukw=6480
    open(ukw,file=trim(od)//'kappa_wigner.dat',status='unknown')
    write(ukw,'(a)')'# Wigner (Simoncelli-Marzari-Mauri), RTA linewidths. kappa_P: pairs of degenerate modes'// &
 &                  ' (incl. s=s'', trace form); kappa_C: coherences; W/mK, xx yy zz xy xz yz'
    write(ukw,'(a)')'# T(K)  kappa_RTA(6)  kappa_P(6)  kappa_C(6)  kappa_P+kappa_C(6)'
    udist=6470
    open(udist,file=trim(od)//'distribution_F.dat',status='unknown')
    write(udist,'(a)')'# FFF(ibz,mode,xyz) of sub.f90; RTA: -v hbar omega n0(n0+1)/(k_B T^2 Q). One block per T and solution'
    write(udist,'(a)')'# ibz  mode   F_x  F_y  F_z'
    if (job.eq.2) then
       tauef=7450 ; kapd=8450
       open(tauef,file=trim(od)//'tau_RTAandeff.dat',status='unknown')
       open(kapd,file=trim(od)//'kappa_direct.dat',status='unknown')
       write(ukvt,'(a)')'# degenerate modes as blocks: kappa_RTA = kappa_P (Wigner, trace form), kappa_direct = per-mode'
       write(ukvt,'(a)')'# value + kappa_P - per-mode RTA; then the per-mode values (basis-dependent at degeneracies)'
       write(ukvt,'(a)')'# T(K)  kappa_RTA(6)  kappa_direct(6)  |Ax-b|/|b|  per-mode: kappa_RTA(6) kappa_direct(6); xx yy zz xy xz yz, W/mK'
    else
       tauefi=9450 ; kappai=4451
       open(tauefi,file=trim(od)//'tau_RTAandeff_iter.dat',status='unknown')
       open(kappai,file=trim(od)//'kappa_iter.dat',status='unknown')
       write(ukvt,'(a)')'# degenerate modes as blocks: kappa_RTA = kappa_P (Wigner, trace form), kappa_iterative = per-mode'
       write(ukvt,'(a)')'# value + kappa_P - per-mode RTA; then the per-mode values (basis-dependent at degeneracies)'
       write(ukvt,'(a)')'# T(K)  kappa_RTA(6)  kappa_iterative(6)  iterations  per-mode: kappa_RTA(6) kappa_iterative(6); xx yy zz xy xz yz, W/mK'
    endif
 endif
 if (scat_pass.eq.1 .and. lmicron.gt.0) then           ! boundary scattering alone: diagonal rate, no Pel
    allocate(tauinv_el(nibz,ndyn)) ; tauinv_el=tauinv_bnd
 endif
 if (scat_pass.eq.2) then                              ! elastic scattering (2026-12-03); isotopes always (2026-12-25)
    allocate(Pel(max(nloc,1),nkc,ndyn,ndyn)) ; Pel=0 ; pel_off=kglob(1)-1
    if (.not.allocated(tauinv_el)) allocate(tauinv_el(nibz,ndyn))
    tauinv_el=0
    if (lmicron.gt.0) tauinv_el=tauinv_bnd
    call isotope_rates() ; tauinv_el=tauinv_el+tauinv_iso
    if (fcdis.eq.1) then
       call disorder_rates('fc2_disorder.dat','fcd_rates.dat',tauinv_fcd) ; tauinv_el=tauinv_el+tauinv_fcd
    endif
    if (pdef.eq.1) then
       call disorder_rates('point_defects.dat','pdef_rates.dat',tauinv_pd) ; tauinv_el=tauinv_el+tauinv_pd
    endif
    call finish_pel()                                 ! off-diagonal elastic terms (update_mpi, CollisionMatrix_mpi)
 endif

 do itmp=1,ntemp
    tempk=temperature(itmp)
    write(ulog,*)'===================== T(K)=',tempk
    call distribution(nkc,ndyn,tempk)        ! Bose-Einstein occupations at this T
    call thermal_rates(itmp.eq.1 .and. scat_pass.eq.1)
    call gather_2d(Qloc,Qvalue)
    call gather_2d(QNloc,Qvalue_N)
    call gather_2d(QUloc,Qvalue_U)
    call Qandtau(ndyn,tempk)                 ! tau_N, tau_U, tau_total
    if (allocated(tauinv_el)) tauinv_tot=tauinv_tot+tauinv_el   ! elastic part (Q already has it: add_iso_q)
    call calculate_RTA_distributionfunction(nibz,nkc,kibz,ndyn,tempk,veloc,eigenval)  ! FFF = F_RTA
    if (.not.allocated(F_RTA)) allocate(F_RTA(nibz,ndyn,3))
    F_RTA=FFF                                ! for tau_eff in mode_kappa (2.2)
    call mode_kappa(ndyn,tempk,veloc,eigenval)
    call total_kappa(kRTA)
    cR_k=kappa_k ; tauinvR=tauinv_tot
    if (root) call write_kappa(ndyn,tempk,veloc,eigenval,kapRTA,tauf)
    if (root) call write_F('RTA')
    if (root) then
       call wigner_kappa(kWP,kWC)
       write(ukw,'(f8.2,24(1x,es11.4))')tempk,(kRTA(i,i),i=1,3),kRTA(1,2),kRTA(1,3),kRTA(2,3),        &
 &        (kWP(i,i),i=1,3),kWP(1,2),kWP(1,3),kWP(2,3),(kWC(i,i),i=1,3),kWC(1,2),kWC(1,3),kWC(2,3), &
 &        (kWP(i,i)+kWC(i,i),i=1,3),kWP(1,2)+kWC(1,2),kWP(1,3)+kWC(1,3),kWP(2,3)+kWC(2,3)
       flush(ukw)
       call timing('Wigner')
    endif
    call timing('RTA')

    if (job.eq.2) then
       ! collision matrix rows from all ranks to rank 0, which solves M F = RHS
       allocate(CMt(n,nloc*ndyn*3))
       CMt=transpose(CMloc)
       if (root) then
          allocate(CMg(n,n))
       else
          allocate(CMg(1,1))
       endif
       call gather_rows(CMt,CMg)
       deallocate(CMt)
       if (.not.root) deallocate(CMg)
       if (root) then
          allocate(Collision_Matrix(n,n),Ax(n))
          Collision_Matrix=transpose(CMg)
          deallocate(CMg)
          call cal_RHS_IBZ(ndyn,nkc,tempk,veloc,eigenval)
          s=0
          do is=1,nibz ; do js=1,ndyn ; do ks=1,3
             s=s+1
             DirectSolution(s)=FFF(is,js,ks)       ! RTA solution as the starting point
          enddo ; enddo ; enddo
          if (solver_direct.eq.1) then
             if (.not.allocated(sig)) allocate(sig(n))
             svdcut=1d-9
             call svd_solver(n,n,Collision_Matrix,RHS,DirectSolution,sig,svdcut,errorr,ermax,fm,trim(od)//'svd_output_IBZ.dat')
          else
             ! 2026-11-25: cg_quadratic (plain CG) assumes a symmetric matrix; M is not (tetrahedron weights,
             ! IBZ representatives): restarted GMRES on the dense matrix, Jacobi-preconditioned by -1/Q
             call gmres_setup(n,gm_dinv)
             call gmres_solve(1,n,RHS,DirectSolution,gm_dinv,gm_tol,gm_restart,gm_maxmv,nit,resid)
             write(ulog,*)' direct solution: dense GMRES, matrix-vector products',nit,' |Ax-b|/|b| =',resid
          endif
          Ax=matmul(Collision_Matrix,DirectSolution)
          resid=sqrt(sum((Ax-RHS)**2)/max(sum(RHS**2),1d-300))
          write(ulog,*)' direct solution: solver (0 CG, 1 SVD)=',solver_direct,'  |Ax-b|/|b|=',resid
          FFF=reshape(DirectSolution,[nibz,ndyn,3],order=[3,2,1])
          call mode_kappa(ndyn,tempk,veloc,eigenval)
          call total_kappa(kdir)
          call write_kappa(ndyn,tempk,veloc,eigenval,kapd,tauef)
          call write_F('direct')
          kblk=kdir+kWP-kRTA
          write(ukvt,'(f8.2,12(1x,es11.4),1x,es9.2,12(1x,es11.4))')tempk,(kWP(i,i),i=1,3),kWP(1,2),kWP(1,3),kWP(2,3), &
               (kblk(i,i),i=1,3),kblk(1,2),kblk(1,3),kblk(2,3),resid, &
               (kRTA(i,i),i=1,3),kRTA(1,2),kRTA(1,3),kRTA(2,3),(kdir(i,i),i=1,3),kdir(1,2),kdir(1,3),kdir(2,3)
          flush(ukvt)
          call write_modes()
          call dump_cm(n)
          deallocate(Collision_Matrix,Ax)
       endif
       call timing('direct solution')
       call check_direct_solution()
    else
       if (solver_direct.eq.2) then
          call gmres_bte(nit)
       else
          call iterate_bte(nit)
       endif
       call total_kappa(kdir)
       if (root) then
          call write_F('iterative')
          kblk=kdir+kWP-kRTA
          write(ukvt,'(f8.2,12(1x,es11.4),1x,i5,12(1x,es11.4))')tempk,(kWP(i,i),i=1,3),kWP(1,2),kWP(1,3),kWP(2,3), &
               (kblk(i,i),i=1,3),kblk(1,2),kblk(1,3),kblk(2,3),nit, &
               (kRTA(i,i),i=1,3),kRTA(1,2),kRTA(1,3),kRTA(2,3),(kdir(i,i),i=1,3),kdir(1,2),kdir(1,3),kdir(2,3)
          flush(ukvt)
          call write_modes()
       endif
       call timing('iterative solution')
    endif
 enddo
 if (root) then
    close(tauf) ; close(kapRTA) ; close(ukvt) ; close(udist) ; close(ukw) ; close(usum) ; close(uwm)
    if (job.eq.2) then
       close(tauef) ; close(kapd)
    else
       close(tauefi) ; close(kappai)
    endif
 endif
 enddo        ! scat_pass
 end subroutine kappa_all_temperatures

!---------------------------------------------------------------
 subroutine dump_cm(n)
!! THERMACOND_DUMP_CM=1: n, nibz, ndyn, wibz, then RHS and the matrix (row by row) to collision_matrix.dat
 integer, intent(in) :: n
 character(len=8) e
 integer u,i
 e=' '
 call get_environment_variable('THERMACOND_DUMP_CM',e)
 if (e(1:1).ne.'1') return
 open(newunit=u,file='collision_matrix.dat',status='replace')
 write(u,*)n,nibz,ndyn,tempk
 write(u,*)wibz(1:nibz)
 write(u,*)RHS(1:n)
 do i=1,n
    write(u,*)Collision_Matrix(i,:)
 enddo
 close(u)
 end subroutine dump_cm

!---------------------------------------------------------------
 subroutine check_direct_solution()
!! THERMACOND_CHECK_DIRECT=1 (tests, V3*delta in memory only; 2026-11-25): one step of the iteration of
!! job 3 (update_mpi) applied to the direct solution F must return F, since M F = RHS is the fixed-point
!! equation of the iteration. Logged: max|F2 - F| / max|F|. THERMACOND_DUMP_CM=1 also writes the matrix,
!! RHS and the IBZ weights to collision_matrix.dat (root; small meshes only) for the symmetry test.
 character(len=8) e
 integer kk,la,i,n,s,imax(3)
 real(8) dev
 real(8), allocatable :: buf(:),gbuf(:)
 e=' '
 call get_environment_variable('THERMACOND_CHECK_DIRECT',e)
 if (e(1:1).ne.'1' .or. v3_store.ne.1) return
 n=nibz*ndyn*3
 call MPI_BCAST(FFF,n,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
 if (allocated(F2mpi)) deallocate(F2mpi)
 allocate(F2mpi(max(nloc,1),ndyn,3))
 if (nloc.gt.0) call update_mpi(ndyn,kglob)
 allocate(buf(nloc*ndyn*3),gbuf(n))
 s=0
 do kk=1,nloc ; do la=1,ndyn ; do i=1,3
    s=s+1
    buf(s)=F2mpi(kk,la,i)
 enddo ; enddo ; enddo
 call gather_all(ndyn*3,buf,gbuf)
 if (root) then
! Q (F2 - F) = M F - RHS: the residual of the iteration's own operator at the direct solution, relative to
! max|RHS| (F2 - F alone is ill-conditioned where Q ~ 0: F2 = F_RTA + A/Q)
    s=0 ; dev=0 ; imax=0
    do kk=1,nibz ; do la=1,ndyn ; do i=1,3
       s=s+1
       if (abs(Qvalue(kk,la)*(gbuf(s)-FFF(kk,la,i))).gt.dev) then
          dev=abs(Qvalue(kk,la)*(gbuf(s)-FFF(kk,la,i))) ; imax=[kk,la,i]
       endif
    enddo ; enddo ; enddo
    dev=dev/max(maxval(abs(RHS)),1d-300)
    write(ulog,*)'CHECK_DIRECT T=',tempk,': max|Q (F2-F)| / max|RHS| =',dev,' at ibz, mode, xyz',imax
    write(*,*)'CHECK_DIRECT T=',tempk,' max|Q (F2-F)|/max|RHS| =',dev,' at',imax
 endif
 deallocate(buf,gbuf)
 end subroutine check_direct_solution

!---------------------------------------------------------------
 subroutine average_degenerate_v3(kr)
!! |V3(q1 l1, q2 l2, q3 l3)|^2, q3=-q1-q2, averaged over each set of degenerate modes at q1, q2
!! and q3 (modes within degtol).  The eigenvectors of a degenerate set are fixed only up to a unitary rotation (they
!! differ from one compiler or LAPACK build to another); the sum of |V3|^2 over the set does not,
!! and by Schur's lemma the exact rate of every partner is that sum / its size.  The tetrahedron
!! weights are per band index, so without this the result depends on the rotation.
 use lattice, only : g1,g2,g3
 integer, intent(in) :: kr(2)
 integer s,n1,n2,i1,i3,ia,ib,ic,ins,ng
 integer g(ndyn)
 real(8) q3(3)
 s=0
 do n1=kr(1),kr(2)
    s=s+1
    i1=mapinv(n1)
    call degenerate_sets(i1,g,ng)                    ! l1 at q1
    call average_axis(v33s8,s,0,1,g,ng)
    do n2=1,nkc
       call degenerate_sets(n2,g,ng)                 ! l2 at q2
       call average_axis(v33s8,s,n2,2,g,ng)
       q3=-kpc(:,i1)-kpc(:,n2)
       call get_k_info(q3,NC,i3,ia,ib,ic,g1,g2,g3,ins)
       call degenerate_sets(i3,g,ng)                 ! l3 at q3
       call average_axis(v33s8,s,n2,3,g,ng)
    enddo
 enddo
 end subroutine average_degenerate_v3

!---------------------------------------------------------------
 subroutine average_degenerate_p(kr)
!! P1smpi, P2smpi = |V3|^2 x tetrahedron delta weight, averaged over the degenerate sets at q2 and
!! at q3 (q1+q2 for P1, q1-q2 for P2). The delta weights are per band index, so the |V3|^2
!! averaging alone leaves P different among the partners of a set, and the collision term
!! sum_l2 P F_l2 then depends on the basis of the set (Ge 4^3 iterative kappa: 0.3 % between
!! random rotations). Sums over a set, hence every rate Q and the RTA, are unchanged.
 use lattice, only : g1,g2,g3
 integer, intent(in) :: kr(2)
 integer s,n1,n2,i1,i3,ia,ib,ic,ins,ng
 integer g(ndyn)
 real(8) q3(3)
 s=0
 do n1=kr(1),kr(2)
    s=s+1
    i1=mapinv(n1)
    do n2=1,nkc
       call degenerate_sets(n2,g,ng)                 ! l2 at q2
       call average_axis(P1smpi,s,n2,2,g,ng)
       call average_axis(P2smpi,s,n2,2,g,ng)
       q3=kpc(:,i1)+kpc(:,n2)
       call get_k_info(q3,NC,i3,ia,ib,ic,g1,g2,g3,ins)
       call degenerate_sets(i3,g,ng)                 ! l3 at q1+q2
       call average_axis(P1smpi,s,n2,3,g,ng)
       q3=kpc(:,i1)-kpc(:,n2)
       call get_k_info(q3,NC,i3,ia,ib,ic,g1,g2,g3,ins)
       call degenerate_sets(i3,g,ng)                 ! l3 at q1-q2
       call average_axis(P2smpi,s,n2,3,g,ng)
    enddo
 enddo
 end subroutine average_degenerate_p

!---------------------------------------------------------------
 subroutine degenerate_sets(nk,grp,n)
!! grp(l): label of the degenerate set of mode l at FBZ point nk (frequencies ascending)
 integer, intent(in) :: nk
 integer, intent(out) :: grp(ndyn),n
 integer l
 n=1 ; grp(1)=1
 do l=2,ndyn
    if (abs(frequency(nk,l)-frequency(nk,l-1)).gt.degtol) n=n+1
    grp(l)=n
 enddo
 end subroutine degenerate_sets
 subroutine average_axis(arr,s,n2,ax,grp,n)
!! average arr(s,n2,l1,l2,l3) (v33s8, P1smpi or P2smpi) over the modes of each set along axis ax
!! (1: l1, 2: l2, 3: l3); n2=0 means every q2
 real(8), intent(inout) :: arr(:,:,:,:,:)
 integer, intent(in) :: s,n2,ax,grp(ndyn),n
 integer m,cnt,j1,lo,hi,jc,kc
 real(8), allocatable :: a(:,:,:)
 if (n.eq.ndyn) return                            ! no degeneracy
 lo=n2 ; hi=n2
 if (n2.eq.0) then
    lo=1 ; hi=nkc
 endif
 do j1=lo,hi
    do m=1,n
       cnt=count(grp.eq.m)
       if (cnt.eq.1) cycle
       select case (ax)
       case (1)
          allocate(a(1,ndyn,ndyn)) ; a(1,:,:)=0
          do jc=1,ndyn ; if (grp(jc).eq.m) a(1,:,:)=a(1,:,:)+arr(s,j1,jc,:,:) ; enddo
          do jc=1,ndyn ; if (grp(jc).eq.m) arr(s,j1,jc,:,:)=a(1,:,:)/cnt ; enddo
       case (2)
          allocate(a(ndyn,1,ndyn)) ; a(:,1,:)=0
          do jc=1,ndyn ; if (grp(jc).eq.m) a(:,1,:)=a(:,1,:)+arr(s,j1,:,jc,:) ; enddo
          do jc=1,ndyn ; if (grp(jc).eq.m) arr(s,j1,:,jc,:)=a(:,1,:)/cnt ; enddo
       case (3)
          allocate(a(ndyn,ndyn,1)) ; a(:,:,1)=0
          do kc=1,ndyn ; if (grp(kc).eq.m) a(:,:,1)=a(:,:,1)+arr(s,j1,:,:,kc) ; enddo
          do kc=1,ndyn ; if (grp(kc).eq.m) arr(s,j1,:,:,kc)=a(:,:,1)/cnt ; enddo
       end select
       deallocate(a)
    enddo
 enddo
 end subroutine average_axis

!---------------------------------------------------------------
 subroutine wigner_kappa(kP,kC)
!! Wigner thermal conductivity in the relaxation-time approximation, Simoncelli, Marzari and
!! Mauri, Nat. Phys. 15, 809 (2019):
!!   kappa_ab = 1/(N V) sum_q sum_{s,s'} (W_s+W_s')/4 (C_s/W_s + C_s'/W_s') Re(V^a_ss' V^b_s's)
!!              * G/((W_s-W_s')^2 + G^2),   G = (Gamma_s+Gamma_s')/2,
!! W angular frequencies, C_s the modal heat capacity, Gamma_s = 1/tau_s, V the velocity
!! operator (dD/dq)_ss'/(w_s+w_s') in the atom-position phase convention.  The s=s' terms are
!! C v v tau (the RTA); kP collects the pairs of degenerate modes (basis-independent trace
!! form), kC the others (coherences).  Sum over the whole mesh, no symmetrisation needed.
 use lattice, only : volume_r
 real(8), intent(out) :: kP(3,3),kC(3,3)
 complex(8) dyn(ndyn,ndyn),dd(ndyn,ndyn,3),vm(ndyn,ndyn,3),tmp(ndyn,ndyn),tau(ndyn,ndyn)
 real(8) w(ndyn),om(ndyn),cv(ndyn),gam(ndyn),nb,tcm,khat(3),vfac,pre,g,x
 real(8) nbe
 integer nk,ib,s,sp,al,be,a,c,l0
 tcm=tempk*k_b/(100*h_plank*c_light)
 vfac=cnst*1d-10*100*2*pi*c_light                   ! (dD/dk)/w -> m/s, as in get_freq_vg
 kP=0 ; kC=0
 wP_k=0 ; wC_k=0
 do nk=1,nkc
    ib=mapibz(nk)
    call set_dynamical_matrix(kpc(:,nk),dyn,ndyn,dd)
    call add_nonanalytic(kpc(:,nk),dyn,dd,ndyn)
    l0=0
    if (sqrt(sum(kpc(:,nk)**2)).lt.1d-10) l0=3     ! acoustic modes at Gamma
    do s=1,ndyn
       w(s)=sqrt(abs(eigenval(s,nk)))
       om(s)=w(s)*cnst*100*c_light*2*pi
       nb=nbe(w(s)*cnst,tcm,classical)
       cv(s)=(h_plank*w(s)*cnst*100*c_light)**2*nb*(nb+1)/(k_b*tempk**2)
       gam(s)=Qvalue(ib,s)*c_light*100/(nb*(nb+1)) ! 1/tau, as in calculate_RTA_distributionfunction
    enddo
    do al=1,3
       tmp=matmul(transpose(conjg(eigenvec(:,:,nk))),matmul(dd(:,:,al),eigenvec(:,:,nk)))
       tau=0                                       ! <e_s| tau_al |e_s'>, atom positions in the cell
       do a=1,natoms0 ; do c=1,3
          do sp=1,ndyn
             tau(:,sp)=tau(:,sp)+conjg(eigenvec(3*(a-1)+c,:,nk))*atompos(al,a)*eigenvec(3*(a-1)+c,sp,nk)
          enddo
       enddo ; enddo
       do s=1,ndyn ; do sp=1,ndyn
          vm(s,sp,al)=(tmp(s,sp)+ci*(eigenval(s,nk)-eigenval(sp,nk))*tau(s,sp))/(w(s)+w(sp)+1d-30)*vfac
       enddo ; enddo
    enddo
    do s=l0+1,ndyn ; do sp=l0+1,ndyn
       if (gam(s).le.0 .or. gam(sp).le.0) cycle
       g=(gam(s)+gam(sp))/2
       pre=(om(s)+om(sp))/4*(cv(s)/om(s)+cv(sp)/om(sp))*g/((om(s)-om(sp))**2+g*g)
       do al=1,3 ; do be=1,3
          x=pre*real(vm(s,sp,al)*vm(sp,s,be))
          if (abs(w(s)-w(sp))*cnst.lt.degtol) then
             kP(al,be)=kP(al,be)+x
             wP_k(ib,s,al,be)=wP_k(ib,s,al,be)+x/2 ; wP_k(ib,sp,al,be)=wP_k(ib,sp,al,be)+x/2
          else
             kC(al,be)=kC(al,be)+x
             wC_k(ib,s,al,be)=wC_k(ib,s,al,be)+x/2 ; wC_k(ib,sp,al,be)=wC_k(ib,sp,al,be)+x/2
          endif
       enddo ; enddo
    enddo ; enddo
 enddo
 kP=kP/(nkc*volume_r*1d-30) ; kC=kC/(nkc*volume_r*1d-30)
 wP_k=wP_k/(nkc*volume_r*1d-30) ; wC_k=wC_k/(nkc*volume_r*1d-30)
 end subroutine wigner_kappa

!---------------------------------------------------------------
 subroutine write_modes()
!! 2.1 (2026-11-09): mode-resolved and cumulative kappa at this temperature, from the per-IBZ-point tensors
!! (each star summed, so the components are symmetrized), with the totals of kappa_vs_T.dat and
!! kappa_wigner.dat:  RTA = kappa_P per mode (wP_k),  full = full solution + kappa_P - RTA per mode
!! (kappa_k + wP_k - cR_k, the block form of kappa_vs_T.dat),  Wigner = kappa_P + kappa_C (wP_k + wC_k),
!! Wigner full = full + kappa_C (kappa_k + wP_k - cR_k + wC_k; 2026-12-09, user): the populations part from the full
!! solution of the BTE, the coherences with the RTA linewidths (Simoncelli, Marzari, Mauri, PRX 12, 041011 (2022)).
!! Its columns come last in every file, so the older columns keep their numbers.
!! Mean free path |v| tau in nm: tau = 1/tau_RTA for RTA and Wigner, 1/tau_eff of the full solution for full
!! (mode_kappa: tau_eff = tau_RTA (F_RTA.v)/(F.v)); 0 where the rate is not positive. Cumulative: modes sorted by their mean free path (each kind
!! separately) or by frequency (without the 3 acoustic modes at Gamma, gamma_acoustic), added from the smallest.
!! Kinds k = 1..4: RTA, full, Wigner, Wigner full; c(mode, avg/xx/yy/zz, kind), mfp(mode, kind) (Wigner full: tau_eff).
!! Writes kappa_modes_T*.dat, kappa_cumul_mfp_T*.dat, kappa_cumul_freq_T*.dat, a line of kappa_wigner_modes.dat (unit
!! uwm) and of kappa_summary.dat (unit usum).
 integer u,i,ii,m,n,k,o,lst
 character(len=40) tl
 real(8), allocatable :: om(:),vn(:),mfp(:,:),c(:,:,:),cum(:)
 integer, allocatable :: ord(:,:)
 logical, allocatable :: ac(:)
 real(8) t(3),cs(4,4),wm(4,4)
 integer, parameter :: nk=4                                  ! kinds: RTA, full, Wigner (RTA + C), Wigner full (full + C)
 n=nibz*ndyn
 allocate(om(n),vn(n),mfp(n,nk),c(n,4,nk),ord(n,nk),cum(4),ac(n))
 m=0
 do i=1,nibz ; do ii=1,ndyn
    m=m+1
    ac(m)=gamma_acoustic(ii,mapinv(i))
    om(m)=frequency(mapinv(i),ii)
    vn(m)=sqrt(sum(veloc(:,ii,mapinv(i))**2))*c_light       ! veloc is in units of c (veltest.dat: x c_light = m/s)
    t(1)=0 ; if (tauinvR(i,ii).gt.0) t(1)=1/tauinvR(i,ii)
    t(2)=0 ; if (tauinv_eff(i,ii).gt.0) t(2)=1/tauinv_eff(i,ii)
    mfp(m,1)=vn(m)*t(1)*1d9 ; mfp(m,2)=vn(m)*t(2)*1d9 ; mfp(m,3)=mfp(m,1) ; mfp(m,4)=mfp(m,2)   ! nm
    do k=1,3
       c(m,k+1,1)=wP_k(i,ii,k,k)
       c(m,k+1,2)=kappa_k(i,ii,k,k)+wP_k(i,ii,k,k)-cR_k(i,ii,k,k)
       c(m,k+1,3)=wP_k(i,ii,k,k)+wC_k(i,ii,k,k)
       c(m,k+1,4)=c(m,k+1,2)+wC_k(i,ii,k,k)                 ! full solution + kappa_C
    enddo
    c(m,1,:)=(c(m,2,:)+c(m,3,:)+c(m,4,:))/3
 enddo ; enddo
 if (abs(tempk-nint(tempk)).lt.1d-6) then
    write(tl,'(a,i0)') 'T',nint(tempk)
 else
    write(tl,'(a,f0.1)') 'T',tempk
 endif
 ! per mode
 open(newunit=u,file=trim(scat_dir)//'kappa_modes_'//trim(tl)//'.dat',status='replace')
 write(u,'(a,f8.2,a)')'# T = ',tempk,' K: kappa (W/mK) of each IBZ point and mode, its star summed (sums = the totals of'// &
 &   ' kappa_summary.dat); avg = (xx+yy+zz)/3'
 write(u,'(a)')'# mean free paths mfp = |v| tau in nanometres (nm): tau_RTA for RTA and Wigner, tau_eff = tau_RTA (F_RTA.v)/(F.v) of the'// &
 &   ' full solution for full (mfp 0 where tau_eff <= 0 or v = 0); kappa_C half to each mode of a pair'
 write(u,'(a)')'# ibz mode omega(1/cm) omega(THz) |v|(m/s) tau_RTA(ps) tau_eff(ps) mfp_RTA(nm) mfp_eff(nm)'// &
 &   '  RTA: avg xx yy zz  full: avg xx yy zz  Wigner: avg xx yy zz  Wigner full (full + C): avg xx yy zz'
 m=0
 do i=1,nibz ; do ii=1,ndyn
    m=m+1
    t=0
    if (tauinvR(i,ii).gt.0) t(1)=1d12/tauinvR(i,ii)
    if (tauinv_eff(i,ii).gt.0) t(2)=1d12/tauinv_eff(i,ii)
    write(u,'(i6,i4,7(1x,es11.4),16(1x,es11.4))') i,ii,om(m),om(m)*c_light*100*1d-12,vn(m),t(1),t(2),mfp(m,1),mfp(m,2), &
         c(m,:,1),c(m,:,2),c(m,:,3),c(m,:,4)
 enddo ; enddo
 close(u)
 ! cumulative versus mean free path, each kind sorted by its own mfp
 do k=1,nk
    call sort_real(n,mfp(:,k),ord(:,k))
 enddo
 open(newunit=u,file=trim(scat_dir)//'kappa_cumul_mfp_'//trim(tl)//'.dat',status='replace')
 write(u,'(a,f8.2,a)')'# T = ',tempk,' K: cumulative kappa (W/mK) versus mean free path (in nanometres, nm), modes sorted by'// &
 &   ' their mean free path, each kind by its own; the last line holds the totals'
 write(u,'(a)')'# mfp_RTA(nm)  RTA: avg xx yy zz   mfp_eff(nm)  full: avg xx yy zz   mfp_RTA(nm)  Wigner: avg xx yy zz'// &
 &   '   mfp_eff(nm)  Wigner full (full + C): avg xx yy zz'
 cs=0
 do o=1,n
    do k=1,nk
       cs(:,k)=cs(:,k)+c(ord(o,k),:,k)
    enddo
    write(u,'(4(es11.4,4(1x,es11.4),2x))') (mfp(ord(o,k),k),cs(:,k),k=1,nk)
 enddo
 close(u)
 ! cumulative versus frequency
 call sort_real(n,om,ord(:,1))
 open(newunit=u,file=trim(scat_dir)//'kappa_cumul_freq_'//trim(tl)//'.dat',status='replace')
 write(u,'(a,f8.2,a)')'# T = ',tempk,' K: cumulative kappa (W/mK), modes sorted by frequency (the acoustic modes at Gamma left out);'// &
 &   ' the last line holds the totals'
 write(u,'(a)')'# omega(1/cm) omega(THz)  RTA: avg xx yy zz   full: avg xx yy zz   Wigner: avg xx yy zz'// &
 &   '   Wigner full (full + C): avg xx yy zz (no acoustic modes at Gamma)'
 cs=0
 do o=1,n
    m=ord(o,1)
    if (ac(m)) cycle                                     ! acoustic modes at Gamma (omega ~ 0, no heat)
    cs=cs+c(m,:,:)
    write(u,'(2(es11.4,1x),4(4(1x,es11.4),1x))') om(m),om(m)*c_light*100*1d-12,cs(:,1),cs(:,2),cs(:,3),cs(:,4)
 enddo
 close(u)
 ! Wigner over the lowest bands, and the summary line
 wm=0
 m=0
 do i=1,nibz ; do ii=1,ndyn
    m=m+1
    do lst=1,4
       if (lst.le.3 .and. ii.gt.lst) cycle
       wm(:,lst)=wm(:,lst)+c(m,:,3)
    enddo
 enddo ; enddo
 write(uwm,'(f8.2,16(1x,es11.4))') tempk,wm(:,1),wm(:,2),wm(:,3),wm(:,4)
 flush(uwm)
 do k=1,nk
    cum=0
    do m=1,n
       cum=cum+c(m,:,k)
    enddo
    cs(:,k)=cum
 enddo
 write(usum,'(f8.2,16(1x,es11.4))') tempk,cs(:,1),cs(:,2),cs(:,3),cs(:,4)
 flush(usum)
 deallocate(om,vn,mfp,c,ord,cum,ac)
 end subroutine write_modes

!---------------------------------------------------------------
 subroutine sort_real(n,x,ord)
!! ord: the permutation sorting x in increasing order (merge sort, stable)
 integer, intent(in) :: n
 real(8), intent(in) :: x(n)
 integer, intent(out) :: ord(n)
 integer, allocatable :: tmp(:)
 integer w,lo,mid,hi,i,j,m
 allocate(tmp(n))
 do i=1,n
    ord(i)=i
 enddo
 w=1
 do while (w.lt.n)
    lo=1
    do while (lo.le.n)
       mid=min(lo+w-1,n) ; hi=min(lo+2*w-1,n)
       i=lo ; j=mid+1 ; m=lo
       do while (i.le.mid .and. j.le.hi)
          if (x(ord(i)).le.x(ord(j))) then
             tmp(m)=ord(i) ; i=i+1
          else
             tmp(m)=ord(j) ; j=j+1
          endif
          m=m+1
       enddo
       do while (i.le.mid)
          tmp(m)=ord(i) ; i=i+1 ; m=m+1
       enddo
       do while (j.le.hi)
          tmp(m)=ord(j) ; j=j+1 ; m=m+1
       enddo
       ord(lo:hi)=tmp(lo:hi)
       lo=lo+2*w
    enddo
    w=2*w
 enddo
 deallocate(tmp)
 end subroutine sort_real

!---------------------------------------------------------------
 subroutine write_F(label)
!! the distribution function FFF in the IBZ at the present temperature, to distribution_F.dat
 character(*), intent(in) :: label
 integer kk
 write(udist,'(a,f9.2,2a)')'# T(K)= ',tempk,'  solution: ',label
 do kk=1,nibz ; do la=1,ndyn
    write(udist,'(i6,i4,3(1x,es11.4))')kk,la,FFF(kk,la,:)
 enddo ; enddo
 write(udist,*)
 end subroutine write_F

!---------------------------------------------------------------
 subroutine gather_rows(at_loc,at_glob)
!! at_glob(n, all rows) on rank 0 from the ranks' at_loc(n, their rows) (transposed blocks)
 real(8), intent(in) :: at_loc(:,:)
 real(8), intent(inout) :: at_glob(:,:)
 integer mine,r
 real(8) dummy(1)
 if (.not.allocated(counts)) allocate(counts(nprocs),displs(nprocs))
 mine=size(at_loc)
 call MPI_ALLGATHER(mine,1,MPI_INTEGER,counts,1,MPI_INTEGER,MPI_COMM_WORLD,ierr)
 displs(1)=0
 do r=2,nprocs
    displs(r)=displs(r-1)+counts(r-1)
 enddo
 if (root) then
    call MPI_GATHERV(at_loc,mine,MPI_DOUBLE_PRECISION,at_glob,counts,displs,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
 else
    call MPI_GATHERV(at_loc,mine,MPI_DOUBLE_PRECISION,dummy,counts,displs,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
 endif
 end subroutine gather_rows

!---------------------------------------------------------------
 subroutine iterate_bte(niter)
!! job 3: F <- F_RTA + (1/Q) sum P*(F' -+ F''), mixed with update_mix, until kappa changes by
!! less than 1d-4 W/mK (at most max_iter iterations).  Needs P1,P2 of this rank's points:
!! kept from thermal_rates in memory mode, recomputed point by point from V3DELTA otherwise.
 integer, intent(out) :: niter
 integer kk
 real(8), allocatable :: kold(:,:,:)
 if (.not.allocated(F_RTA)) allocate(F_RTA(nibz,ndyn,3))
 if (.not.allocated(F2)) allocate(F2(nibz,ndyn,3),F2loc(nloc,ndyn,3))
 allocate(kold(ndyn,3,3))
 F_RTA=FFF
 do niter=1,max_iter
    kold=kappa
    if (v3_store.eq.1) then
       if (allocated(F2mpi)) deallocate(F2mpi)
       allocate(F2mpi(max(nloc,1),ndyn,3))
       if (nloc.gt.0) call update_mpi(ndyn,kglob)
       F2loc=F2mpi(1:nloc,:,:)
    else
       if (allocated(F2mpi)) deallocate(F2mpi)
       allocate(F2mpi(1,ndyn,3))
       do kk=kglob(1),kglob(2)
          kl=kk-kglob(1)+1
          if (.not.read_v3(kk)) call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
          ksub=[kk,kk]
          call calculate_tauRTA_mpi2(ksub,ndyn,tempk)   ! P1,P2 of this point at this T
          call update_mpi(ndyn,ksub)
          F2loc(kl,:,:)=F2mpi(1,:,:)
       enddo
    endif
    allocate(buf(nloc*ndyn*3),gbuf(nibz*ndyn*3))
    s=0
    do kl=1,nloc ; do la=1,ndyn ; do i=1,3
       s=s+1
       buf(s)=F2loc(kl,la,i)
    enddo ; enddo ; enddo
    call gather_all(ndyn*3,buf,gbuf)
    s=0
    do kk=1,nibz ; do la=1,ndyn ; do i=1,3
       s=s+1
       F2(kk,la,i)=gbuf(s)
    enddo ; enddo ; enddo
    deallocate(buf,gbuf)
    FFF = FFF + update_mix*(F2-FFF)
    call mode_kappa(ndyn,tempk,veloc,eigenval)
    if (root) then
       write(kappai,*)'================= T, iteration',tempk,niter
       call write_kappa(ndyn,tempk,veloc,eigenval,kappai,tauefi)
    endif
    normk=sqrt(sum((kappa-kold)**2)/(ndyn*9))
    write(ulog,*)' iteration ',niter,' change in kappa ',normk
    if (normk.lt.1d-4) exit
 enddo
 niter=min(niter,max_iter)
 end subroutine iterate_bte

 !---------------------------------------------------------------
 subroutine gmres_setup(n,dinv)
!! dinv = -1/Q (the diagonal of M F = A(F) - Q F without the small scattering-in terms), 0 where
!! Q < 1d-8 max Q (the rigid translations at Gamma: V3 = v = 0, F stays 0); GMRES settings from the environment
 integer, intent(in) :: n
 real(8), allocatable, intent(inout) :: dinv(:)
 character(len=32) e
 integer kk,la,i,s
 real(8) qmax
 if (allocated(dinv)) deallocate(dinv)
 allocate(dinv(n))
 qmax=maxval(Qvalue)
 s=0
 do kk=1,nibz ; do la=1,ndyn ; do i=1,3
    s=s+1
    dinv(s)=0
    if (Qvalue(kk,la).gt.1d-8*qmax) dinv(s)=-1d0/Qvalue(kk,la)
 enddo ; enddo ; enddo
 e=' ' ; call get_environment_variable('TCOND_GMRES_TOL',e)
 if (e.ne.' ') read(e,*) gm_tol
 e=' ' ; call get_environment_variable('TCOND_GMRES_RESTART',e)
 if (e.ne.' ') read(e,*) gm_restart
 e=' ' ; call get_environment_variable('TCOND_GMRES_MAXMV',e)
 if (e.ne.' ') read(e,*) gm_maxmv
 end subroutine gmres_setup

!---------------------------------------------------------------
 subroutine bte_matvec(mode,x,y)
!! y = M x.  mode 1: the dense Collision_Matrix (root); mode 2: matrix-free, M x = A(x) - Q x with A the
!! scattering sum of update_mpi (all ranks; P1, P2 from memory, or recomputed point by point from V3DELTA as
!! in iterate_bte). Vector order s = 3*((ibz-1)*ndyn+mode-1)+xyz, as the matrix rows and columns.
 integer, intent(in) :: mode
 real(8), intent(in) :: x(:)
 real(8), intent(out) :: y(:)
 integer kk,la,i,s
 real(8), allocatable :: bl(:),gb(:)
 if (mode.eq.1) then
    y=matmul(Collision_Matrix,x)
    return
 endif
 FFF=reshape(x,[nibz,ndyn,3],order=[3,2,1])
 update_return_a=.true.
 if (v3_store.eq.1) then
    if (allocated(F2mpi)) deallocate(F2mpi)
    allocate(F2mpi(max(nloc,1),ndyn,3))
    if (nloc.gt.0) call update_mpi(ndyn,kglob)
    F2loc=F2mpi(1:nloc,:,:)
 else
    if (allocated(F2mpi)) deallocate(F2mpi)
    allocate(F2mpi(1,ndyn,3))
    do kk=kglob(1),kglob(2)
       kl=kk-kglob(1)+1
       if (.not.read_v3(kk)) call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
       ksub=[kk,kk]
       call calculate_tauRTA_mpi2(ksub,ndyn,tempk)
       call update_mpi(ndyn,ksub)
       F2loc(kl,:,:)=F2mpi(1,:,:)
    enddo
 endif
 update_return_a=.false.
 allocate(bl(nloc*ndyn*3),gb(nibz*ndyn*3))
 s=0
 do kk=1,nloc ; do la=1,ndyn ; do i=1,3
    s=s+1
    bl(s)=F2loc(kk,la,i)
 enddo ; enddo ; enddo
 call gather_all(ndyn*3,bl,gb)
 s=0
 do kk=1,nibz ; do la=1,ndyn ; do i=1,3
    s=s+1
    y(s)=gb(s)-Qvalue(kk,la)*x(s)
 enddo ; enddo ; enddo
 deallocate(bl,gb)
 end subroutine bte_matvec

!---------------------------------------------------------------
 subroutine gmres_solve(mode,n,b,x,dinv,tol,mr,maxmv,nmv,relres)
!! Restarted GMRES(mr) for M x = b, right preconditioning x = x0 + D z, D = diag(dinv); M only through
!! bte_matvec (mode 1 dense, 2 matrix-free). Modified Gram-Schmidt, Givens rotations. Stops when the true
!! relative residual |b - M x|/|b| < tol (checked at each restart) or after maxmv products. x: start in, solution
!! out. mode 2 (all ranks, identical arithmetic) writes kappa after every product to kappa_iter.dat.
!! Saad & Schultz, SIAM J. Sci. Stat. Comput. 7, 856 (1986).
 integer, intent(in) :: mode,n,mr,maxmv
 real(8), intent(in) :: b(n),dinv(n),tol
 real(8), intent(inout) :: x(n)
 integer, intent(out) :: nmv
 real(8), intent(out) :: relres
 real(8), allocatable :: V(:,:),H(:,:),cs(:),sn(:),g(:),y(:),w(:),r(:),xt(:)
 real(8) bnorm,beta,d,tmp,hn
 integer i,j,jj
 bnorm=sqrt(dot_product(b,b))
 nmv=0 ; relres=0
 if (bnorm.eq.0) then
    x=0 ; return
 endif
 allocate(V(n,mr+1),H(mr+1,mr),cs(mr),sn(mr),g(mr+1),y(mr),w(n),r(n),xt(n))
 outer: do
    call bte_matvec(mode,x,w) ; nmv=nmv+1
    r=b-w
    beta=sqrt(dot_product(r,r))
    relres=beta/bnorm
    write(ulog,'(a,f8.2,a,i5,a,es10.3)')' GMRES T=',tempk,' products',nmv,' true |b-Mx|/|b| =',relres
    if (relres.lt.tol .or. nmv.ge.maxmv) exit outer
    V(:,1)=r/beta
    g=0 ; g(1)=beta ; H=0 ; jj=0
    do j=1,mr
       call bte_matvec(mode,dinv*V(:,j),w) ; nmv=nmv+1
       do i=1,j
          H(i,j)=dot_product(w,V(:,i))
          w=w-H(i,j)*V(:,i)
       enddo
       hn=sqrt(dot_product(w,w))
       H(j+1,j)=hn
       if (hn.gt.0) V(:,j+1)=w/hn
       do i=1,j-1
          tmp=cs(i)*H(i,j)+sn(i)*H(i+1,j)
          H(i+1,j)=-sn(i)*H(i,j)+cs(i)*H(i+1,j)
          H(i,j)=tmp
       enddo
       d=sqrt(H(j,j)**2+H(j+1,j)**2)
       cs(j)=H(j,j)/d ; sn(j)=H(j+1,j)/d
       H(j,j)=d ; H(j+1,j)=0
       g(j+1)=-sn(j)*g(j) ; g(j)=cs(j)*g(j)
       relres=abs(g(j+1))/bnorm
       jj=j
       if (mode.eq.2) then
          call gmres_back(j,H,g,y)
          xt=x+dinv*matmul(V(:,1:j),y(1:j))
          FFF=reshape(xt,[nibz,ndyn,3],order=[3,2,1])
          call mode_kappa(ndyn,tempk,veloc,eigenval)
          if (root) then
             write(kappai,*)'================= T, GMRES matrix-vector products, |b-Mx|/|b|',tempk,nmv,relres
             call write_kappa(ndyn,tempk,veloc,eigenval,kappai,tauefi)
          endif
       endif
       if (relres.lt.tol .or. nmv.ge.maxmv .or. hn.eq.0) exit
    enddo
    call gmres_back(jj,H,g,y)
    x=x+dinv*matmul(V(:,1:jj),y(1:jj))
 enddo outer
 deallocate(V,H,cs,sn,g,y,w,r,xt)
 end subroutine gmres_solve

!---------------------------------------------------------------
 subroutine gmres_back(k,H,g,y)
!! y(1:k) = R^-1 g, R = the upper triangle of the rotated Hessenberg matrix H (GMRES)
 integer, intent(in) :: k
 real(8), intent(in) :: H(:,:),g(:)
 real(8), intent(inout) :: y(:)
 integer ii,kk2
 do ii=k,1,-1
    y(ii)=g(ii)
    do kk2=ii+1,k
       y(ii)=y(ii)-H(ii,kk2)*y(kk2)
    enddo
    y(ii)=y(ii)/H(ii,ii)
 enddo
 end subroutine gmres_back

!---------------------------------------------------------------
 subroutine gmres_bte(nmv)
!! job 3, latdyn line 9 = 2 (2026-11-25): the full solution of M F = RHS by matrix-free GMRES, started from
!! F_RTA; RHS = -Q F_RTA (= cal_RHS_IBZ), so the solution is the fixed point of the iteration of iterate_bte.
!! No collision matrix is stored; each product costs one iteration of iterate_bte.
 integer, intent(out) :: nmv
 integer n,kk,la,i,s
 real(8) rr
 real(8), allocatable :: b(:),x(:)
 n=nibz*ndyn*3
 if (.not.allocated(F_RTA)) allocate(F_RTA(nibz,ndyn,3))
 if (.not.allocated(F2)) allocate(F2(nibz,ndyn,3),F2loc(nloc,ndyn,3))
 F_RTA=FFF
 allocate(b(n),x(n))
 s=0
 do kk=1,nibz ; do la=1,ndyn ; do i=1,3
    s=s+1
    x(s)=F_RTA(kk,la,i)
    b(s)=-Qvalue(kk,la)*F_RTA(kk,la,i)
 enddo ; enddo ; enddo
 call gmres_setup(n,gm_dinv)
 call gmres_solve(2,n,b,x,gm_dinv,gm_tol,gm_restart,gm_maxmv,nmv,rr)
 write(ulog,*)' GMRES T=',tempk,': matrix-vector products',nmv,' |b-Mx|/|b| =',rr,' (tolerance',gm_tol,')'
 if (root) write(*,'(a,f8.2,a,i5,a,es10.3)')' GMRES T=',tempk,': products',nmv,'  |b-Mx|/|b| =',rr
 if (rr.ge.gm_tol .and. root) write(*,*)'WARNING GMRES: tolerance not reached after',nmv,' products'
 FFF=reshape(x,[nibz,ndyn,3],order=[3,2,1])
 call mode_kappa(ndyn,tempk,veloc,eigenval)
 deallocate(b,x)
 end subroutine gmres_bte

 end program kappa_full
