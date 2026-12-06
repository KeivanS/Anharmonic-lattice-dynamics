!! dielectric.params: born_flag, the dielectric tensor and the Born charges; the inverse
!! dielectric tensor and the acoustic sum rule on the charges (shared by FOCEX and THERMACOND;
!! moved from FOCEX/ios.f90).  Needs natom_prim_cell and atom0 allocated.
 subroutine read_dielectric
!! reads born effective charge and dielectric constant from dielectric.params
 use born
 use atoms_force_constants
 use ios
 use constants, only : r15
 implicit none
 integer i,j,k
 real(r15) asr,aux(3,3)

 open(uborn,file='dielectric.params',status='old')
! allocate(zeu(3,3,natom_prim_cell))

 read(uborn,*) born_flag   ! if 0 use default
 if (born_flag.le.0) then
    write(ulog,*)' Born_flag  =',born_flag,' Born charges are not subtracted'
    write(6   ,*)' Born_flag  =',born_flag,' Born charges are not subtracted'
 elseif(born_flag.eq.1) then   ! subtract_coulomb_force returns for born_flag <= 1
    write(ulog,*)' Born_flag  =',born_flag,' nothing subtracted from the forces; non-analytical term added to D'
    write(6   ,*)' Born_flag  =',born_flag,' nothing subtracted from the forces; non-analytical term added to D'
 else
    write(ulog,*)' Born_flag  =',born_flag,' non-analytical force will be subtracted from input forces'
    write(6   ,*)' Born_flag  =',born_flag,' non-analytical force will be subtracted from input forces'
 endif
! user's rule (2026-11-01): use 0 (non-polar) or 2 (polar); 1 only for testing.
! born_flag 3-9 (and > 10) removed from the input 2026-12-06 (user: "these flags need more testing, for now remove
! them"): they subtract other Coulomb models (3, 4, 8: -Phi_NA u on the supercell G grid; 7: the Coulomb force at the
! reference only; 9: the Ewald pair force without the hybrid harmonic correction) but the rotational and Huang rows
! get no matching right-hand side, so the fit is inconsistent with them. Their code (ewald_born.f90
! subtract_coulomb_force and the NA routines) is kept, unreachable, for those tests.
 if (born_flag.gt.2) then
    write(ulog,*)'READ_DIELECTRIC: born_flag=',born_flag,' is not available: use 0 (non-polar) or 2 (polar); 1 only for testing'
    write(6   ,*)'READ_DIELECTRIC: born_flag=',born_flag,' is not available: use 0 (non-polar) or 2 (polar); 1 only for testing'
    error stop 'born_flag must be 0, 1 or 2 (dielectric.params line 1)'
 endif

 do i=1,3
    read(uborn,*)(epsil(i,j),j=1,3)
 end do

 aux=epsil
 call inverse_real(aux,epsinv,3)

 do k=1,natom_prim_cell
    do i=1,3
       read(uborn,*)(atom0(k)%charge(i,j),j=1,3)  !(zeu(i,j,k),j=1,3)
    end do
 end do
 close(uborn)

! impose ASR on Born charges: extra-charge is divided equally between atoms
 do i=1,3
 do j=1,3
      asr=0
      do k=1,natom_prim_cell
         asr=asr+atom0(k)%charge(i,j)  !zeu(i,j,k)
      end do
      asr=asr/natom_prim_cell
      atom0(:)%charge(i,j)=atom0(:)%charge(i,j) - asr
 end do
 end do

 write(ulog,*)' READ dielectric  constant='
 do i=1,3
    write(ulog,3)epsil(i,:)
 enddo
 write(ulog,*)' INVERSE dielectric  constant='
 do i=1,3
    write(ulog,3)epsinv(i,:)
 enddo

 do k=1,natom_prim_cell
 write(ulog,*)' ASR-enforced Born charges for atom ',k,atom0(k)%name
 do i=1,3
    write(ulog,3)atom0(k)%charge(i,:)
 enddo
 enddo

3 format(9(1x,f11.6))

 end subroutine read_dielectric
