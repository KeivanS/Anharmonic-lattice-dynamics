!! Test of THERMACOND's tetrahedron integration (make_kp_reg_tet, eigen_tet0, weight_tet, weight_tet0, tet_sum)
!! against integrals known analytically. fcc lattice (Ge, a = 5.7022565 A), Gamma-centred N^3 mesh.
!! Band E(k) = |k_WS|^2 (k folded into the Wigner-Seitz cell of the reciprocal lattice, 1/A^2 with 2 pi):
!!   (1) DOS per mesh point  g(e) = (1/N^3) sum_k delta(e - E_k) -> 2 pi sqrt(e) / V_BZ     for sqrt(e) < kL (inscribed WS sphere)
!!   (2) weighted            (1/N^3) sum_k k_x^2 delta(e - E_k) -> (e/3) g(e)
!!   (3) sum rule            int g(e) de over the whole band = 1 (Simpson on a fine grid), tests that the six
!!       tetrahedra fill each cell exactly once
!! The errors of (1), (2) fall with N; measured values are in README.md (no rate is assumed here).
!! Usage: tet_analytic.x N [fcc|skew1|skew2|skew3]; errors printed at k = 0.4, 0.6, 0.8 kL. skew*: the shortest main
!! diagonal of the mesh cell starts at corner (010), (100), (001) (checked in the log line of make_kp_reg_tet).
program tet_analytic
 use geometry
 use lattice
 use kpoints, only : nc, nkc
 use tetrahedron
 use ios, only : ulog
 implicit none
 integer n, nk, i, j, k, ie, ne, nk1, i1, j1, k1, inside, iarg
 real(8), allocatable :: kpt(:,:), wkt(:), en(:), fx(:), one(:), arr(:)
 real(8) er1(3), er2(3), erw(3)
 real(8) alat, bg(3,3), vbz, kL, e, res, ex, err1, err2, errw, res2, gmax, q(3), qq(3), best, s, h
 character(16) arg, lat
 real(8) gmin, dg(3)
 integer i2, j2, k2
 call get_command_argument(1, arg) ; read(arg,*) n
 lat = 'fcc' ; if (command_argument_count().ge.2) call get_command_argument(2, lat)
 alat = 5.7022565d0
 bg(:,1) = 2*pi/alat*[-1d0, 1d0, 1d0] ; bg(:,2) = 2*pi/alat*[1d0,-1d0, 1d0] ; bg(:,3) = 2*pi/alat*[1d0, 1d0,-1d0]
! skewed cells: shortest main diagonal from corner (010) [skew1, = the old fixed split], (100) [skew2], (001) [skew3]
 if (lat.eq.'skew1') then ; bg(:,1)=[1d0,0d0,0d0] ; bg(:,2)=[0.55d0,0.9d0,0d0] ; bg(:,3)=[0.5d0,0.3d0,0.95d0] ; endif
 if (lat.eq.'skew2') then ; bg(:,1)=[1d0,0d0,0d0] ; bg(:,2)=[0.5d0,0.9d0,0d0] ; bg(:,3)=[0.5d0,-0.3d0,0.9d0] ; endif
 if (lat.eq.'skew3') then ; bg(:,1)=[1d0,0d0,0d0] ; bg(:,2)=[0.3d0,0.9d0,0d0] ; bg(:,3)=[1.0d0,0.6d0,0.7d0] ; endif
 g1 = vector(bg(1,1),bg(2,1),bg(3,1)) ; g2 = vector(bg(1,2),bg(2,2),bg(3,2)) ; g3 = vector(bg(1,3),bg(2,3),bg(3,3))
 vbz = abs(dot_product(bg(:,1), [bg(2,2)*bg(3,3)-bg(3,2)*bg(2,3), bg(3,2)*bg(1,3)-bg(1,2)*bg(3,3), bg(1,2)*bg(2,3)-bg(2,2)*bg(1,3)]))
! radius of the sphere inscribed in the WS cell: half the shortest nonzero G
 gmin = huge(1d0)
 do i2=-3,3 ; do j2=-3,3 ; do k2=-3,3
    if (i2.eq.0 .and. j2.eq.0 .and. k2.eq.0) cycle
    dg = i2*bg(:,1)+j2*bg(:,2)+k2*bg(:,3) ; gmin = min(gmin, sqrt(dot_product(dg,dg)))
 enddo ; enddo ; enddo
 kL = gmin/2
 nc = n ; nkc = n**3
 open(ulog, file='tet_analytic.log')
 allocate(kpt(3,nkc), wkt(nkc), en(nkc), fx(nkc), one(nkc), arr(nkc))
 call allocate_tetra(n, n, n, 1, 1)
 call make_kp_reg_tet(n, n, n, 0d0, 0d0, 0d0, kpt, wkt)
! labels: get_k_info(kpt(:,nk)) must give nk (corners of the tetrahedra are labelled by get_k_info)
 do nk = 1, nkc
    call get_k_info(kpt(:,nk), nc, nk1, i1, j1, k1, g1, g2, g3, inside)
    if (nk1 .ne. nk) then ; write(*,*) 'LABEL MISMATCH', nk, nk1 ; stop 1 ; endif
 enddo
! band: |k folded into the WS cell|^2
 do nk = 1, nkc
    best = huge(1d0)
    do i = -3, 3 ; do j = -3, 3 ; do k = -3, 3
       q = kpt(:,nk) + i*bg(:,1) + j*bg(:,2) + k*bg(:,3)
       if (dot_product(q,q) .lt. best) then ; best = dot_product(q,q) ; qq = q ; endif
    enddo ; enddo ; enddo
    en(nk) = best ; fx(nk) = qq(1)**2
 enddo
 one = 1
! (1),(2): energies inside the inscribed sphere, both weight routines; relative errors at k = 0.4, 0.6, 0.8 |L|
 do ie = 1, 3
    e = (kL*(0.2d0 + 0.2d0*ie))**2
    ex = 2*pi*sqrt(e)/vbz
    call tet_sum(e, nkc, en, one, res, arr)             ! weight_tet0
    er1(ie) = res/ex - 1
    call tet_sum(e, nkc, en, fx, res2, arr)
    erw(ie) = res2/(ex*e/3) - 1
    call eigen_tet0(nkc, en) ; call weight_tet(n, n, n, e)   ! weight_tet (used by calculate_FGR_mpi2)
    res = 0
    do i = 1, 6*nkc ; do k = 1, 4
       res = res + tet(i)%p(k)%c/(6d0*nkc)
    enddo ; enddo
    er2(ie) = res/ex - 1
 enddo
! (3) sum rule, Simpson over [0, max E] (the linear-tetrahedron DOS is piecewise quadratic and continuous)
 gmax = maxval(en) ; ne = 20000 ; h = gmax/ne ; s = 0
 do ie = 0, ne
    e = ie*h
    call tet_sum(e, nkc, en, one, res, arr)
    if (ie.eq.0 .or. ie.eq.ne) then ; s = s + res ; elseif (mod(ie,2).eq.1) then ; s = s + 4*res ; else ; s = s + 2*res ; endif
 enddo
 s = s*h/3
 write(*,'(a,i3,a,3es10.2,a,3es10.2,a,3es10.2,a,es10.2)') ' N=',n,' DOS err (weight_tet0) k=.4,.6,.8|L|:',er1, &
      ' (weight_tet):',er2,' kx^2-weighted:',erw,' | sum rule-1:',s-1
end program tet_analytic
