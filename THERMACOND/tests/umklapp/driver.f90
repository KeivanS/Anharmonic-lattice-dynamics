! standalone test of module umklapp_rules (THERMACOND/umklapp.f90)
! stdin: g1, g2, g3 (one per line), then n1 n2 n3 ic (ic = 1: mesh centred at Gamma, reduced coords in [-1/2,1/2);
! ic = 0: [0,1)). stdout: for every pair of mesh points a, b: a b n3(a+b) normal n3(a-b) normal
! stubs of the THERMACOND modules that ws_setup_mesh (not called here) uses:
module geometry
 type vector
    real(8) :: x,y,z
 end type vector
contains
 function v2a(v) result(a)
 type(vector), intent(in) :: v
 real(8) :: a(3)
 a=(/v%x,v%y,v%z/)
 end function v2a
end module geometry
module lattice
 use geometry
 type(vector) :: g1,g2,g3
end module lattice
module kpoints
 integer :: nkc,nc(3)
 real(8), allocatable :: kpc(:,:)
end module kpoints
subroutine get_k_info(q,n,nk,i,j,k,g1,g2,g3,inside)
 use geometry
 real(8) q(3)
 integer n(3),nk,i,j,k,inside
 type(vector) g1,g2,g3
 stop 'stub'
end subroutine get_k_info
