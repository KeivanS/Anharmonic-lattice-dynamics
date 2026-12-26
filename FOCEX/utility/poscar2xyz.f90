 program poscar2xyz
!! Converts a VASP POSCAR/CONTCAR to an xyz file (Cartesian coordinates in Angstrom) for a viewer (Jmol, ...).
!!
!! Usage:  poscar2xyz.x [POSCAR [out.xyz]]
!!   no argument: the file name is asked for on standard input (as the earlier version did); out.xyz defaults
!!   to pos.xyz in the current folder.
!!
!! Reads both POSCAR layouts: VASP 5 (a line of element names before the counts) and VASP 4 (counts only: the
!! names are then taken from the title line if it holds one name per type, e.g. "Ga N" or "Y4 Bi4"; else X).
!! Line 2: one scale factor (negative = minus the cell volume in A^3) or three (one per Cartesian axis, VASP 6).
!! "Selective dynamics" is skipped; coordinates are Direct, or Cartesian ('C', 'c', 'K', 'k'; times the scale).
!! Any number of atom types. The comment line of the xyz file is in the extended-xyz form, Lattice="a1 a2 a3"
!! (Angstrom), so that the cell is not lost.
!!
!! Until 2026-12-25 the program knew only the VASP-4 layout, named the types Si, O, Ge, ... whatever they were,
!! cut a file name at a '/', and worked in single precision.
 implicit none
 integer, parameter :: dp=kind(1d0), maxtok=200
 character(len=1000) :: line, title
 character(len=500)  :: poscar, xyzfile
 character(len=40)   :: tok(maxtok), ttok(maxtok)
 character(len=2), allocatable :: name(:)
 integer, allocatable :: natom(:)
 integer :: i, j, k, uposcar, uxyz, ntype, ntot, ntok, nttok, ios
 real(dp) :: scal(3), s1, rs(3,3), om, a(3), pos(3)
 logical :: exst, direct, named

 uposcar=10; uxyz=20
 xyzfile='pos.xyz'
 if (command_argument_count().ge.1) then
    call get_command_argument(1,poscar)
    if (command_argument_count().ge.2) call get_command_argument(2,xyzfile)
 else
    write(*,*)'Input the filename having the POSCAR format '
    read(*,'(a)') poscar          ! the whole line: a path with '/' or blanks is kept
    poscar=adjustl(poscar)
 endif
 inquire(file=trim(poscar),exist=exst)
 if (.not.exst) then
    write(*,*)' poscar file '//trim(poscar)//' does not exist; check your files location and run again'
    stop 1
 endif
 open(uposcar,file=trim(poscar),status='old',action='read')

 read(uposcar,'(a)',iostat=ios) title
 if (ios.ne.0) call quit('the file is empty')
 write(*,*)' job title on line 1 of POSCAR is: '//trim(title)

! scale: one number, or three (VASP 6)
 read(uposcar,'(a)',iostat=ios) line
 if (ios.ne.0) call quit('no scale line')
 read(line,*,iostat=ios) scal
 if (ios.ne.0) then
    read(line,*,iostat=ios) s1
    if (ios.ne.0) call quit('line 2 is not a scale factor: '//trim(line))
    scal=s1
 endif
 do i=1,3
    read(uposcar,*,iostat=ios) rs(:,i)      ! rs(:,i) = lattice vector i
    if (ios.ne.0) call quit('cannot read the three lattice vectors')
 enddo
 if (scal(1).lt.0) then             ! minus the volume of the cell
    om=volume(rs)
    if (om.le.0) call quit('the lattice vectors are coplanar')
    scal=(-scal(1)/om)**(1d0/3d0)
 endif
 do i=1,3
    rs(:,i)=scal(:)*rs(:,i)         ! each Cartesian component by its own factor
 enddo
 write(*,*)' Volume of the cell (A^3) ',volume(rs)

! element names (VASP 5) and counts
 read(uposcar,'(a)',iostat=ios) line
 if (ios.ne.0) call quit('no line of atom counts')
 call split(line,tok,ntok)
 named=.false.
 if (ntok.gt.0) then
    read(tok(1),*,iostat=ios) k
    named = ios.ne.0                ! not an integer: the VASP-5 line of names
 endif
 if (named) then
    ttok=tok; nttok=ntok
    read(uposcar,'(a)',iostat=ios) line
    if (ios.ne.0) call quit('no line of atom counts after the element names')
    call split(line,tok,ntok)
 else
    call split(title,ttok,nttok)    ! VASP 4: names from the title, if it has one per type
 endif
 ntype=0
 do i=1,ntok                        ! the leading integers of the counts line (a comment may follow)
    read(tok(i),*,iostat=ios) k
    if (ios.ne.0) exit
    ntype=i
 enddo
 if (ntype.eq.0) call quit('no atom counts found in: '//trim(line))
 allocate(natom(ntype),name(ntype))
 do i=1,ntype
    read(tok(i),*) natom(i)
 enddo
 if (named .and. nttok.lt.ntype) call quit('fewer element names than atom counts')
 do i=1,ntype
    name(i)='X'
    if (named .or. nttok.eq.ntype) name(i)=element(ttok(i))
 enddo
 ntot=sum(natom)
 write(*,*)' atom types and numbers:',(' '//trim(name(i)),natom(i),i=1,ntype)
 write(*,*)' total number of atoms in the file=',ntot

! Selective dynamics (optional), then Direct or Cartesian
 read(uposcar,'(a)',iostat=ios) line
 if (ios.ne.0) call quit('no coordinate-type line')
 line=adjustl(line)
 if (line(1:1).eq.'s' .or. line(1:1).eq.'S') then
    read(uposcar,'(a)',iostat=ios) line
    if (ios.ne.0) call quit('no coordinate-type line after Selective dynamics')
    line=adjustl(line)
 endif
 if (line(1:1).eq.'d' .or. line(1:1).eq.'D') then
    direct=.true.
 elseif (scan(line(1:1),'cCkK').eq.1) then
    direct=.false.
 else
    call quit('positions are neither Direct nor Cartesian: '//trim(line))
 endif

 open(uxyz,file=trim(xyzfile),status='replace',action='write')
 write(uxyz,'(i0)') ntot
 write(uxyz,'(a,9(f16.9),a)') 'Lattice="',rs,'" Properties=species:S:1:pos:R:3  (poscar2xyz of '//trim(poscar)//')'
 do j=1,ntype
    do i=1,natom(j)
       read(uposcar,*,iostat=ios) a
       if (ios.ne.0) call quit('cannot read the coordinates of all atoms')
       if (direct) then
          pos=a(1)*rs(:,1)+a(2)*rs(:,2)+a(3)*rs(:,3)
       else
          pos=scal*a
       endif
       write(uxyz,'(a2,3(2x,f19.9))') name(j),pos
    enddo
 enddo
 close(uposcar)
 close(uxyz)
 write(*,*)' '//trim(xyzfile)//' written'

 contains
!-----------------------------------------
 subroutine quit(msg)
!! prints msg and stops with exit code 1
 character(*), intent(in) :: msg   !! what is wrong with the POSCAR
 write(*,*)' POSCAR2XYZ: '//trim(msg)
 stop 1
 end subroutine quit
!-----------------------------------------
 real(dp) function volume(r)
!! |r1 . (r2 x r3)| of the three columns of r
 real(dp), intent(in) :: r(3,3)    !! r(:,i) = vector i
 volume=abs( r(1,1)*(r(2,2)*r(3,3)-r(3,2)*r(2,3)) &
&           -r(2,1)*(r(1,2)*r(3,3)-r(3,2)*r(1,3)) &
&           +r(3,1)*(r(1,2)*r(2,3)-r(2,2)*r(1,3)) )
 end function volume
!-----------------------------------------
 subroutine split(str,words,n)
!! the blank- or tab-separated words of str, up to a '!' or '#' (comment)
 character(*), intent(in)  :: str          !! the line
 character(*), intent(out) :: words(:)     !! its words
 integer, intent(out)      :: n            !! how many (at most size(words))
 integer :: p, l, q
 logical :: sep
 n=0; words=''
 l=len_trim(str)
 q=scan(str(1:l),'!#')
 if (q.gt.0) l=q-1
 p=1
 do while (p.le.l)
    sep = str(p:p).eq.' ' .or. str(p:p).eq.achar(9)
    if (sep) then
       p=p+1
    else
       q=p
       do while (q.lt.l)
          if (str(q+1:q+1).eq.' ' .or. str(q+1:q+1).eq.achar(9)) exit
          q=q+1
       enddo
       if (n.lt.size(words)) then
          n=n+1
          words(n)=str(p:q)
       endif
       p=q+1
    endif
 enddo
 end subroutine split
!-----------------------------------------
 character(len=2) function element(word)
!! the element symbol at the start of word: its leading letters (at most 2), first one in upper case, the second in
!! lower case: "Y4" -> Y, "Bi_d" -> Bi, "O/abc" -> O, "ga" -> Ga. X if word does not start with a letter.
 character(*), intent(in) :: word          !! a name from the POSCAR
 integer :: c
 element='X'
 c=iachar(word(1:1))
 if (c.ge.97 .and. c.le.122) c=c-32
 if (c.lt.65 .or. c.gt.90) return
 element=achar(c)
 if (len(word).ge.2) then
    c=iachar(word(2:2))
    if (c.ge.65 .and. c.le.90) c=c+32
    if (c.ge.97 .and. c.le.122) element(2:2)=achar(c)
 endif
 end function element

 end program poscar2xyz
