module database

use datatypes
use sys_vars
use utilities
use math

contains

subroutine index_into_lib(AA, lib_index, lib, num_lib_res)
implicit none
integer                     :: lib_index, index, num_lib_res
character*4                 :: AA
type(lib4aminoacid)         :: lib(:)
 
lib_index = -1
do index=1, num_lib_res
    if (AA .eq. lib(index)%gtype) then
        lib_index = index
        exit
    endif
enddo

return

end subroutine index_into_lib

subroutine AA_1Letter_Code(AA_long, AA_short)
implicit none
character*4         :: AA_long
character*1         :: AA_short

SELECT CASE (AA_long)
CASE ("ARG")
    AA_short="R"
CASE ("HIE")
    AA_short="H"
CASE ("LYS")
    AA_short="K"
CASE ("ASP")
    AA_short="D"
CASE ("GLU")
    AA_short="E"
CASE ("SER")
    AA_short="S"
CASE ("THR")
    AA_short="T"
CASE ("ASN")
    AA_short="N"
CASE ("GLN")
    AA_short="Q"
CASE ("CYS")
    AA_short="C"
CASE ("GLY")
    AA_short="G"
CASE ("PRO")
    AA_short="P"
CASE ("ALA")
    AA_short="A"
CASE ("ILE")
    AA_short="I"
CASE ("LEU")
    AA_short="L"
CASE ("MET")
    AA_short="M"
CASE ("PHE")
    AA_short="F"
CASE ("TRP")
    AA_short="W"
CASE ("TYR")
    AA_short="Y"
CASE ("VAL")
    AA_short="V"
CASE DEFAULT 
    write(*,*) "Unable to find 1-letter code of residue! Terminating program"
    stop
END SELECT

end subroutine AA_1Letter_Code

subroutine PH_checking(group, num_res)
implicit none
integer                     :: num_res, flag, res_i, AA_i
type(groupdetails)          :: group(:)

do res_i=1, num_res
    !get trimmed version of the amino acid name
    if (num_res .eq. pep_res .and. (res_i.eq.1 .or. res_i.eq.pep_res)) then
        AA_name_i = group(res_i)%gtype(2:4)
    else
        AA_name_i = group(res_i)%gtype
    endif

    !go through amino acid list and check for a match
    flag = 0
    do AA_i=1, num_AAs_total
        if (AA_name_i .eq. AA_types(AA_i)) flag = 1
    enddo
    
    !check if a match was found 
    if (flag.eq.0) then
        write(*,*) group(res_i)%gtype, " at position ", res_i, " has incorrect protonation for pH ", ph_value
        write(*,*) "Please check your input PDB file and your system pH"
        stop
    endif
enddo

return
end subroutine PH_checking

subroutine load_rotamer_reference_library
    !loads rotamers for all amino acids
    !note that N- and C-terminus amino acids are not loaded separately
implicit none
integer                     :: status, num_sc_angles, rotanum, anum, num, AA_i, j, lib_index
real                        :: x, y, z
integer                     :: cur_dihedrals(5)
character*4                 :: char, atype, AA, chain

open(10, file=trim(lib_path)//"/rotamer", status="old")
    do while(.true.)
        read(10, "(a,i3,i3)", iostat=status) AA, num_sc_angles, rotanum
        if(status.ne.0) exit

        !get index into library
        call index_into_lib(AA, lib_index, aa_lib, num_AAs_total)
        if (lib_index .ne. -1) then !this file contains amino acids that may not be used for current design, so skip them

            !store rotamer data into N-terminus, C-terminus, and interior version of amino acid in the library
            aa_lib(lib_index)%num_sc_angles=num_sc_angles; aa_lib(lib_index)%rotanum=rotanum
            aa_lib(lib_index + num_AAs_total)%num_sc_angles=num_sc_angles; aa_lib(lib_index+num_AAs_total)%rotanum=rotanum
            aa_lib(lib_index + 2*num_AAs_total)%num_sc_angles=num_sc_angles; aa_lib(lib_index + 2*num_AAs_total)%rotanum=rotanum
            if(num_sc_angles.ne.0) then
                do j=1, rotanum
                    read(10,*) cur_dihedrals(1:num_sc_angles)
                    aa_lib(lib_index)%dihedralangle(1:num_sc_angles, j) = cur_dihedrals(1:num_sc_angles)
                    aa_lib(lib_index + num_AAs_total)%dihedralangle(1:num_sc_angles, j) = cur_dihedrals(1:num_sc_angles)
                    aa_lib(lib_index + 2*num_AAs_total)%dihedralangle(1:num_sc_angles, j) = cur_dihedrals(1:num_sc_angles)
                enddo
            endif
        endif
    enddo
close(10)

aa_lib%cnum1=0
aa_lib%cnum2=0
aa_lib%cnum3=0

do AA_i=1, num_AAs_total
   open (10, file=trim(lib_path)//'/RotamerLibrary/'//trim(aa_lib(AA_i)%gtype), status="old")
   do while(.true.)
      read(10, *, iostat=status) char, anum, atype, chain, char, num, x, y, z
      if(status.ne.0) exit
      if(atype=="N".or.atype=="H".or.atype=="H1".or.atype=="H2".or.atype=="H3".or.atype=="CA" &
         .or.atype=="HA".or.atype=="HA2".or.atype=="HA3") then
         aa_lib(AA_i)%cnum1=aa_lib(AA_i)%cnum1+1
         aa_lib(AA_i)%atype1(aa_lib(AA_i)%cnum1)=atype
         aa_lib(AA_i)%coo1(1,aa_lib(AA_i)%cnum1)=x
         aa_lib(AA_i)%coo1(2,aa_lib(AA_i)%cnum1)=y
         aa_lib(AA_i)%coo1(3,aa_lib(AA_i)%cnum1)=z
      elseif(atype=="C".or.atype=="O".or.atype=="OXT") then
         aa_lib(AA_i)%cnum3=aa_lib(AA_i)%cnum3+1
         aa_lib(AA_i)%atype3(aa_lib(AA_i)%cnum3)=atype
         aa_lib(AA_i)%coo3(1,aa_lib(AA_i)%cnum3)=x
         aa_lib(AA_i)%coo3(2,aa_lib(AA_i)%cnum3)=y
         aa_lib(AA_i)%coo3(3,aa_lib(AA_i)%cnum3)=z
      else
         aa_lib(AA_i)%cnum2=aa_lib(AA_i)%cnum2+1
         aa_lib(AA_i)%atype2(aa_lib(AA_i)%cnum2)=atype
         aa_lib(AA_i)%coo2(1,aa_lib(AA_i)%cnum2)=x
         aa_lib(AA_i)%coo2(2,aa_lib(AA_i)%cnum2)=y
         aa_lib(AA_i)%coo2(3,aa_lib(AA_i)%cnum2)=z
      endif
   end do
   close(10)
enddo

return
end subroutine load_rotamer_reference_library

subroutine load_sc_dihedrals_library
!this subroutine gets the atom indices defining each dihedral, and associate dihedral properties (perioidicity, spring constant, and equlibrium value)
implicit none
integer         :: AA_i

do AA_i = 1, num_AAs_total

    !load parameters for interior version of amino acid
    AA_name_i = AA_types(AA_i)
    if (AA_name_i.ne."GLY" .and. AA_name_i.ne."ALA" .and. AA_name_i.ne."PRO") then !these residues do not have rotamers
        call load_sc_dihedrals_file(AA_name_i, aa_lib(AA_i)%dihedral_params)

        !load parameters for N-terminus version of amino acid
        AA_name_i = 'N'//AA_types(AA_i)
        call load_sc_dihedrals_file(AA_name_i, aa_lib(AA_i + num_AAs_total)%dihedral_params)

        !load parameters for C-terminus version of amino acid
        AA_name_i = 'C'//AA_types(AA_i)
        call load_sc_dihedrals_file(AA_name_i, aa_lib(AA_i + 2*num_AAs_total)%dihedral_params)
    endif

enddo

return
end subroutine load_sc_dihedrals_library

subroutine load_sc_dihedrals_file(AA_name, dihedral)
implicit none
integer                         :: dihedral_num_options, i, j
character*4                     :: AA_name
type(dihedralparameters)        :: dihedral

open(10, file=trim(lib_path)//'/DihedralAngle/'//trim(AA_name), status="old")
    read(10, "(i8)") dihedral_num_options
    do i=1, dihedral_num_options
        read(10,"(5i8)") dihedral%iph(i), dihedral%jph(i), dihedral%kph(i), dihedral%lph(i), dihedral%multiply(i)
        do j=1, dihedral%multiply(i)
            read(10,"(3e16.8)") dihedral%pk(j,i), dihedral%pn(j,i), dihedral%phase(j,i)
        enddo
    enddo
close(10)

end subroutine load_sc_dihedrals_file

subroutine load_sc_dihedral_data_from_library(AA_name, dihedral_num_options, dihedral)
implicit none
integer                         :: dihedral_num_options, lib_index
character*4                     :: AA_name
type(dihedralparameters)        :: dihedral

call index_into_lib(AA_name, lib_index, aa_lib, 3*num_AAs_total)

if (lib_index.eq.-1) then
    write(*,*) "Unable to find residue in the parameter library! Ending program"
    stop
endif

dihedral_num_options = aa_lib(lib_index)%num_dihedral_options
dihedral =  aa_lib(lib_index)%dihedral_params

end subroutine load_sc_dihedral_data_from_library
    
subroutine load_rotamer_from_library(res_i, group_pep, AA, rotanum, aa_group)
!this subroutine gets the coordinates for all rotamers for amino acid and translates/rotates them to fit current position of peptide
implicit none
integer                         :: res_i, rotanum, i, lib_index
integer                         :: num_sc_angles, sc_groups(6), pivots(6)
real                            :: nr(3), car(3), cr(3), r_norpep(3), dihedrals(6)
real                            :: aa_nr(3), aa_car(3), aa_cr(3), r_norrot(3)
real                            :: r_nca(3), aa_r_nca(3), r_trans(3)
real                            :: CA(3), m(3,3)
character*4                     :: AA
type(groupdetails)              :: group_pep(pep_res), aa_group(40)
type(index4sidechain)           :: index(60)
type(conformer4sidechain)       :: sc_coords(6), Tclass(6)

!get index into rotamer array
if (res_i.eq.1 .or. res_i.eq.pep_res)  AA = AA(2:4)
call index_into_lib(AA, lib_index, aa_lib, num_AAs_total)

if (lib_index.eq.-1) then
    write(*,*) "Unable to find residue in the parameter library! Ending program"
    stop
endif

rotanum=aa_lib(lib_index)%rotanum !get number of rotamers for this amino acid

!get correct name for amino acid
if (res_i.eq.1) then
    AA = "N"//AA(1:3)
elseif (res_i.eq.pep_res) then
    AA = "C"//AA(1:3)
endif

!get information for each rotamer: number of atoms in each group, the amino acid name, etc. Note that cnum1, cnum3, atype1, and atype3 not accurate for N- and C-terminal residues (this doesn't affect program, these values not ever put into group_pep variable)
do i=1, rotanum
    aa_group(i)%cnum1=aa_lib(lib_index)%cnum1; aa_group(i)%cnum2=aa_lib(lib_index)%cnum2; aa_group(i)%cnum3=aa_lib(lib_index)%cnum3  
    aa_group(i)%gtype=AA
    aa_group(i)%atype1=aa_lib(lib_index)%atype1; aa_group(i)%atype2=aa_lib(lib_index)%atype2; aa_group(i)%atype3=aa_lib(lib_index)%atype3
enddo
aa_group(1)%coo1=aa_lib(lib_index)%coo1; aa_group(1)%coo2=aa_lib(lib_index)%coo2; aa_group(1)%coo3=aa_lib(lib_index)%coo3

!get position of N, alpha carbon, and carboxyl carbon to correct position rotamers in peptide
do i=1, group_pep(res_i)%cnum1
    if(group_pep(res_i)%atype1(i)=="N") then
        nr(1:3)=group_pep(res_i)%coo1(1:3,i)
    elseif(group_pep(res_i)%atype1(i)=="CA") then
        car(1:3)=group_pep(res_i)%coo1(1:3,i)
    endif
enddo
do i=1, group_pep(res_i)%cnum3
    if(group_pep(res_i)%atype3(i)=="C") then
        cr(1:3)=group_pep(res_i)%coo3(1:3,i)
        exit
    endif
enddo

!get vector normal to plane formed by N and two carbons
call normalvector(nr, car, cr, r_norpep)

!get vector pointing from alpha carbon to nitrogen
r_nca(1:3)=nr(1:3)-car(1:3)

!!STEP ONE: get rotamer into same plane as peptide
!for first rotamer, get the N, CA, and C coordinates from first rotamer in rotamer library file
do i=1, aa_group(1)%cnum1
    if(aa_group(1)%atype1(i)=="N") then
        aa_nr(:)=aa_group(1)%coo1(:,i)
    elseif(aa_group(1)%atype1(i)=="CA") then
        aa_car(:)=aa_group(1)%coo1(:,i)
    endif
enddo
do i=1, aa_group(1)%cnum3
    if(aa_group(1)%atype3(i)=="C") then
        aa_cr(:)=aa_group(1)%coo3(:,i)
    endif
enddo

!get vector normal to N, CA, and C coordinates of rotamer
call normalvector(aa_nr, aa_car, aa_cr, r_norrot)

!get matrix to rotate rotamer vector into reference frame of peptide
call vectorrotation(r_norrot, r_norpep, m)

!rotate rotamer coordinates into reference frame of peptide
aa_group(1)%coo1=matmul(m,aa_group(1)%coo1)
aa_group(1)%coo2=matmul(m,aa_group(1)%coo2)
aa_group(1)%coo3=matmul(m,aa_group(1)%coo3)

!!STEP TWO: get the N-CA bond of rotamer to be parallel with that of peptide
!get coordinates of N and CA of rotamer after the rotation
do i=1, aa_group(1)%cnum1
    if(aa_group(1)%atype1(i)=="N") then
        aa_nr(:)=aa_group(1)%coo1(:,i)
    elseif(aa_group(1)%atype1(i)=="CA") then
        aa_car(:)=aa_group(1)%coo1(:,i)
    endif
enddo

!get vector pointing from alpha carbon to nitrogen in the rotamer
aa_r_nca(1:3)=aa_nr(1:3)-aa_car(1:3)

!get rotation matrix to rotate rotamer vector to be parallel to peptide vector
call vectorrotation(aa_r_nca, r_nca, m)

!perform the rotation
aa_group(1)%coo1=matmul(m, aa_group(1)%coo1)
aa_group(1)%coo2=matmul(m, aa_group(1)%coo2)
aa_group(1)%coo3=matmul(m, aa_group(1)%coo3)

!!STEP THREE: translate the rotamer so it's CA is coincident with CA in peptide.
!!After this, the rotamer has been successfully moved into the reference frame of peptide
!find alpha carbon of rotamer after rotation
do i=1, aa_group(1)%cnum1
    if(aa_group(1)%atype1(i)=="CA") then
        aa_car(1:3)=aa_group(1)%coo1(1:3,i)
    endif
enddo

!get vector to translate alpha carbon of rotamer to alpha carbon of peptide
r_trans(1:3)=car(1:3)-aa_car(1:3)

!translate rotamer atoms by translation vector
do i=1, aa_group(1)%cnum1
    aa_group(1)%coo1(1:3,i)=aa_group(1)%coo1(1:3,i)+r_trans(1:3)
enddo
do i=1, aa_group(1)%cnum2
     aa_group(1)%coo2(1:3,i)=aa_group(1)%coo2(1:3,i)+r_trans(1:3)
enddo
do i=1, aa_group(1)%cnum3
    aa_group(1)%coo3(1:3,i)=aa_group(1)%coo3(1:3,i)+r_trans(1:3)
enddo

if(rotanum.le.1) goto 10 !nothing more to do here, we're done

!Next, partition the sidechain atoms into groups and find the atoms that define the sidechain dihedrals.
!This is specific to each amino acid, which is why this code block is ENORMOUS
!notes for here: num_sc_angles is number of dihedrals in sidechain, sc_groups counts atoms in each section separated by dihedrals, sc_coords stores coordinates for sidechain, and pivots stores index to atoms that define dihedrals
sc_groups=0
if(aa_group(1)%gtype=="VAL".or.aa_group(1)%gtype=="NVAL".or.aa_group(1)%gtype=="CVAL") then
    num_sc_angles=1
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        else
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        endif
    enddo
elseif(aa_group(1)%gtype=="LEU".or.aa_group(1)%gtype=="NLEU".or.aa_group(1)%gtype=="CLEU") then
    num_sc_angles=2
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(aa_group(1)%gtype=="ILE".or.aa_group(1)%gtype=="NILE".or.aa_group(1)%gtype=="CILE") then
    num_sc_angles=2
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB".or.aa_group(1)%atype2(i)=="CG2".or.aa_group(1)%atype2(i)=="HG21".or. &
            aa_group(1)%atype2(i)=="HG22".or.aa_group(1)%atype2(i)=="HG23".or.aa_group(1)%atype2(i)=="CG1") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG1") pivots(2)=sc_groups(2)
        else
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(aa_group(1)%gtype=="PHE".or.aa_group(1)%gtype=="NPHE".or.aa_group(1)%gtype=="CPHE") then
    num_sc_angles=2
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(aa_group(1)%gtype=="TRP".or.aa_group(1)%gtype=="NTRP".or.aa_group(1)%gtype=="CTRP") then
    num_sc_angles=2
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(aa_group(1)%gtype=="TYR".or.aa_group(1)%gtype=="NTYR".or.aa_group(1)%gtype=="CTYR".or. &
      aa_group(1)%gtype=="TYX".or.aa_group(1)%gtype=="NTYX".or.aa_group(1)%gtype=="CTYX") then
    num_sc_angles=3
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(aa_group(1)%atype2(i)=="HH") then
            sc_groups(4)=sc_groups(4)+1
            sc_coords(4)%member(1:3,sc_groups(4))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        else
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
            if(aa_group(1)%atype2(i)=="OH") pivots(3)=sc_groups(3)
        endif
    enddo
elseif(aa_group(1)%gtype=="SER".or.aa_group(1)%gtype=="NSER".or.aa_group(1)%gtype=="CSER") then
    num_sc_angles=2
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="OG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="OG") pivots(2)=sc_groups(2)
        else
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(aa_group(1)%gtype=="THR".or.aa_group(1)%gtype=="NTHR".or.aa_group(1)%gtype=="CTHR") then
    num_sc_angles=2
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HG1") then
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        else
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="OG1") pivots(2)=sc_groups(2)
        endif
    enddo
elseif(aa_group(1)%gtype=="CYS".or.aa_group(1)%gtype=="NCYS".or.aa_group(1)%gtype=="CCYS".or. &
      aa_group(1)%gtype=="CYT".or.aa_group(1)%gtype=="NCYT".or.aa_group(1)%gtype=="CCYT") then
    num_sc_angles=2
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="SG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="SG") pivots(2)=sc_groups(2)
        else
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(aa_group(1)%gtype=="MET".or.aa_group(1)%gtype=="NMET".or.aa_group(1)%gtype=="CMET") then
    num_sc_angles=4
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(aa_group(1)%atype2(i)=="HG2".or.aa_group(1)%atype2(i)=="HG3".or.aa_group(1)%atype2(i)=="SD") then
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
            if(aa_group(1)%atype2(i)=="SD") pivots(3)=sc_groups(3)
        elseif(aa_group(1)%atype2(i)=="CE") then
            sc_groups(4)=sc_groups(4)+1
            sc_coords(4)%member(1:3,sc_groups(4))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=4; index(i)%member_No=sc_groups(4)
            pivots(4)=sc_groups(4)
        else
            sc_groups(5)=sc_groups(5)+1
            sc_coords(5)%member(1:3,sc_groups(5))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=5; index(i)%member_No=sc_groups(5)
        endif
    enddo
elseif(aa_group(1)%gtype=="ASN".or.aa_group(1)%gtype=="NASN".or.aa_group(1)%gtype=="CASN") then
    num_sc_angles=2
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(aa_group(1)%gtype=="GLN".or.aa_group(1)%gtype=="NGLN".or.aa_group(1)%gtype=="CGLN") then
    num_sc_angles=3
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(aa_group(1)%atype2(i)=="HG2".or.aa_group(1)%atype2(i)=="HG3".or.aa_group(1)%atype2(i)=="CD") then
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
            if(aa_group(1)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        else
            sc_groups(4)=sc_groups(4)+1
            sc_coords(4)%member(1:3,sc_groups(4))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        endif
    enddo
elseif(aa_group(1)%gtype=="ASP".or.aa_group(1)%gtype=="NASP".or.aa_group(1)%gtype=="CASP".or. &
      aa_group(1)%gtype=="ASH".or.aa_group(1)%gtype=="NASH".or.aa_group(1)%gtype=="CASH") then
    num_sc_angles=2
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(aa_group(1)%gtype=="GLU".or.aa_group(1)%gtype=="NGLU".or.aa_group(1)%gtype=="CGLU".or. &
      aa_group(1)%gtype=="GLH".or.aa_group(1)%gtype=="NGLH".or.aa_group(1)%gtype=="CGLH") then
    num_sc_angles=3
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(aa_group(1)%atype2(i)=="HG2".or.aa_group(1)%atype2(i)=="HG3".or.aa_group(1)%atype2(i)=="CD") then
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
            if(aa_group(1)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        else
            sc_groups(4)=sc_groups(4)+1
            sc_coords(4)%member(1:3,sc_groups(4))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        endif
    enddo
elseif(aa_group(1)%gtype=="HIE".or.aa_group(1)%gtype=="NHIE".or.aa_group(1)%gtype=="CHIE".or. &
      aa_group(1)%gtype=="HIP".or.aa_group(1)%gtype=="NHIP".or.aa_group(1)%gtype=="CHIP") then
    num_sc_angles=2
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(aa_group(1)%gtype=="LYS".or.aa_group(1)%gtype=="NLYS".or.aa_group(1)%gtype=="CLYS".or. &
      aa_group(1)%gtype=="LYN".or.aa_group(1)%gtype=="NLYN".or.aa_group(1)%gtype=="CLYN") then
    num_sc_angles=5
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(aa_group(1)%atype2(i)=="HG2".or.aa_group(1)%atype2(i)=="HG3".or.aa_group(1)%atype2(i)=="CD") then
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
            if(aa_group(1)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        elseif(aa_group(1)%atype2(i)=="HD2".or.aa_group(1)%atype2(i)=="HD3".or.aa_group(1)%atype2(i)=="CE") then
            sc_groups(4)=sc_groups(4)+1
            sc_coords(4)%member(1:3,sc_groups(4))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=4; index(i)%member_No=sc_groups(4)
            if(aa_group(1)%atype2(i)=="CE") pivots(4)=sc_groups(4)
        elseif(aa_group(1)%atype2(i)=="HE2".or.aa_group(1)%atype2(i)=="HE3".or.aa_group(1)%atype2(i)=="NZ") then
            sc_groups(5)=sc_groups(5)+1
            sc_coords(5)%member(1:3,sc_groups(5))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=5; index(i)%member_No=sc_groups(5)
            if(aa_group(1)%atype2(i)=="NZ") pivots(5)=sc_groups(5)
        else
            sc_groups(6)=sc_groups(6)+1
            sc_coords(6)%member(1:3,sc_groups(6))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=6; index(i)%member_No=sc_groups(6)
        endif
    enddo
elseif(aa_group(1)%gtype=="ARG".or.aa_group(1)%gtype=="NARG".or.aa_group(1)%gtype=="CARG".or. &
      aa_group(1)%gtype=="ARN".or.aa_group(1)%gtype=="NARN".or.aa_group(1)%gtype=="CARN") then
    num_sc_angles=4
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(aa_group(1)%atype2(i)=="HG2".or.aa_group(1)%atype2(i)=="HG3".or.aa_group(1)%atype2(i)=="CD") then
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
            if(aa_group(1)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        elseif(aa_group(1)%atype2(i)=="HD2".or.aa_group(1)%atype2(i)=="HD3".or.aa_group(1)%atype2(i)=="NE") then
            sc_groups(4)=sc_groups(4)+1
            sc_coords(4)%member(1:3,sc_groups(4))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=4; index(i)%member_No=sc_groups(4)
            if(aa_group(1)%atype2(i)=="NE") pivots(4)=sc_groups(4)
        else
            sc_groups(5)=sc_groups(5)+1
            sc_coords(5)%member(1:3,sc_groups(5))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=5; index(i)%member_No=sc_groups(5)
        endif
    enddo
elseif(aa_group(1)%gtype=="PRO".or.aa_group(1)%gtype=="NPRO".or.aa_group(1)%gtype=="CPRO") then
    num_sc_angles=3
    do i=1, aa_group(1)%cnum2
        if(aa_group(1)%atype2(i)=="CB") then
            sc_groups(1)=sc_groups(1)+1
            sc_coords(1)%member(1:3,sc_groups(1))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=1; index(i)%member_No=sc_groups(1)
            pivots(1)=sc_groups(1)
        elseif(aa_group(1)%atype2(i)=="HB2".or.aa_group(1)%atype2(i)=="HB3".or.aa_group(1)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords(2)%member(1:3,sc_groups(2))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(aa_group(1)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(aa_group(1)%atype2(i)=="HG2".or.aa_group(1)%atype2(i)=="HG3".or.aa_group(1)%atype2(i)=="CD") then
            sc_groups(3)=sc_groups(3)+1
            sc_coords(3)%member(1:3,sc_groups(3))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
            if(aa_group(1)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        else
            sc_groups(4)=sc_groups(4)+1
            sc_coords(4)%member(1:3,sc_groups(4))=aa_group(1)%coo2(1:3,i)
            index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        endif
    enddo
endif

!make sure we found all the rotamers
if(num_sc_angles.ne.aa_lib(lib_index)%num_sc_angles) then
    write(*,*) aa_lib(lib_index)%gtype
    write(*,*) "num_sc_angles=", num_sc_angles
    write(*,*) "aa_lib(",lib_index,")%num_sc_angles=", aa_lib(lib_index)%num_sc_angles
    write(*,*) "They are not equal with each other!"
    stop
endif

!get alpha carbon position in peptide system
do i=1, aa_group(1)%cnum1
    if(aa_group(1)%atype1(i)=="CA") then
        CA(1:3)=aa_group(1)%coo1(1:3,i)
    endif
enddo

!calculate sidechain atom positions for all rotamers. Note that rotamer one is inherently taken care of by how rotamer file set up, so we start at rotamer two
!NOTE: The below rotation method called multiple places in PepBD, perhaps should split off as a subroutine and put in "utilities"
do i=2, rotanum
    !store basic info into aa_group. Most important here is storing the coordinate info
    aa_group(i)%cnum2=aa_group(1)%cnum2
    aa_group(i)%atype2=aa_group(1)%atype2
    aa_group(i)%coo2=aa_group(1)%coo2
    aa_group(i)%gtype=AA
    aa_group(i)%cnum1=aa_group(1)%cnum1; aa_group(i)%cnum3=aa_group(1)%cnum3
    aa_group(i)%atype1=aa_group(1)%atype1;  aa_group(i)%atype3=aa_group(1)%atype3
    aa_group(i)%coo1=aa_group(1)%coo1; aa_group(i)%coo3=aa_group(1)%coo3

   Tclass=sc_coords !store sidechain positions from rotamer 1 in Tclass

   dihedrals(:) = aa_lib(lib_index)%dihedralangle(:,i)-aa_lib(lib_index)%dihedralangle(:,1) !get rotation angle from rotamer 1
   call sidechain_rotation(num_sc_angles, sc_groups, dihedrals, Tclass, CA, aa_group, pivots, index, i)  !store different sidechain conformations

enddo
10   continue

return
end subroutine load_rotamer_from_library

subroutine load_ramachandran_map
implicit none
integer                         :: i, j

open(10, file=trim(lib_path)//"/rama_map", status="old")
   do j=-179, 180
      read(10,"(360i2)") (rama_map(i,j), i=-179, 180)
   end do
close(10)

flavoredregion_number=0

do i=-179, 180
   do j=-179, 180
      if(rama_map(i,j)==1.or.rama_map(i,j)==2) then
         flavoredregion_number=flavoredregion_number+1
         flavored_region(flavoredregion_number,1)=REAL(i)
         flavored_region(flavoredregion_number,2)=REAL(j)
      endif
   enddo
enddo

return
end subroutine load_ramachandran_map

!subroutine load_LCPO_params()
!implicit none
!character*10       :: atype
!integer            :: i, status, neighbors
!real               :: r, p1, p2, p3, p4, p1_NLR, p2_NLR, p3_NLR, p4_NLR
!
!open(10, file=trim(lib_path)//"/LCPO_Parameters", status="old")
!read(10, *) !skip the header info in the file
!do i=1, 20
!   read(10, 20, iostat=status) atype, neighbors, r, p1, p2, p3, p4, p1_NLR, p2_NLR, p3_NLR, p4_NLR
!   LCPO(i)%atype = trim(atype)
!   LCPO(i)%n = neighbors
!   LCPO(i)%r = r + probe_r
!   LCPO(i)%p1 = p1
!   LCPO(i)%p2 = p2
!   LCPO(i)%p3 = p3
!   LCPO(i)%p4 = p4
!   LCPO(i)%p1_NLR = p1_NLR
!   LCPO(i)%p2_NLR = p2_NLR
!   LCPO(i)%p3_NLR = p3_NLR
!   LCPO(i)%p4_NLR = p4_NLR
!enddo
!
!close(10)
!
!20   format(a10, i10, e10.9, 9e12.10)
!
!end subroutine load_LCPO_params

subroutine load_energy_parameter_library
!This subroutine reads in the force field parameters for all residues in the system
implicit none
integer                     :: AA_i
character*1                 :: AA_short

!load parameters for all amino acid types
do AA_i = 1, num_AAs_total

    !load parameters for interior version of amino acid
    AA_name_i = AA_types(AA_i)
    call load_energy_parameter_from_file(AA_name_i, aa_lib(AA_i))
    call AA_1Letter_Code(AA_name_i, AA_short)
    AA_lib(AA_i)%AA = AA_short

    !load parameters for N-terminus version of amino acid
    AA_name_i = 'N'//AA_types(AA_i)
    call load_energy_parameter_from_file(AA_name_i, aa_lib(AA_i + num_AAs_total))
    aa_lib(AA_i + num_AAs_total)%gtype = "N"// aa_lib(AA_i)%gtype(1:3)
    AA_lib(AA_i + num_AAs_total)%AA = AA_short

    !load parameters for C-terminus version of amino acid
    AA_name_i = 'C'//AA_types(AA_i)
    call load_energy_parameter_from_file(AA_name_i, aa_lib(AA_i + 2*num_AAs_total))
    aa_lib(AA_i + 2*num_AAs_total)%gtype = "C"// aa_lib(AA_i)%gtype(1:3)
    AA_lib(AA_i + 2*num_AAs_total)%AA = AA_short

enddo

!load parameters for the receptor 
allocate(rec_res_lib(num_rec_res_types))
do AA_i=1, num_rec_res_types
    AA_name_i = rec_res_types(AA_i)
    call load_energy_parameter_from_file(AA_name_i, rec_res_lib(AA_i))
enddo

return
end subroutine load_energy_parameter_library

subroutine load_energy_parameter_from_file(res_name, para)
!This subroutine reads in the force field parameters a single amino acid from the PepBD database
implicit none
integer                     :: status, atomid, index
real                        :: charge, epsion, r, rborn, fs, dielecons
character*4                 :: lbres, atom_name, res_name
integer                     :: LCPO_index
!type(groupdetails)          :: res_reordered
type(lib4aminoacid)         :: para

open(10, file=trim(lib_path)//'/ForceField/'//trim(res_name), status="old")
read(10, *) !skip the first line, which just has header information
index=1
do while(.true.)
    read(10, 20, iostat=status) lbres, atom_name, charge, epsion, r, rborn, fs, dielecons, atomid, LCPO_index
    20   format(2a4, 6e16.8, i8, i8)

    if (status.lt.0) exit
    para%gtype = lbres
    para%atypes(index)=atom_name
    para%charge(index)=charge
    para%epsion(index)=epsion
    para%r(index)=r
    para%rborn(index)=rborn
    para%fs(index)=fs
    para%dielecons(index)=dielecons
    para%atomid(index)=atomid
    para%LCPO(index) = LCPO_index
    index = index+ 1
enddo
para%num_atoms = index-1

return
end subroutine load_energy_parameter_from_file

subroutine load_rec_params_from_library(group_rec, para_rec, lib, lib_res_num) 
implicit none
integer                     :: res_i, lib_res_num
type(groupdetails)          :: group_rec(:)
type(energyparameters)      :: para_rec(:)
type(lib4aminoacid)         :: lib(:) 

do res_i=1, rec_res
    call load_res_params_from_library(group_rec, para_rec, res_i, lib, lib_res_num)
enddo
return
end subroutine

subroutine load_res_params_from_library(group, para, res_i, lib, lib_res_num)
!This subroutine reads in the force field parameters a single amino acid at position "i"
implicit none
integer                     :: res_i, atom_i, lib_index, lib_atom, lib_res_num
character*4                 :: atom_name
type(groupdetails)          :: group(:)
type(energyparameters)      :: para(:)
type(lib4aminoacid)         :: lib(:) 

call index_into_lib(group(res_i)%gtype, lib_index, lib, lib_res_num)

if (lib_index.eq.-1) then
    write(*,*) "Unable to find residue in the parameter library! Ending program"
    stop
endif

group(res_i)%AA = lib(lib_index)%AA
do lib_atom=1, lib(lib_index)%num_atoms
    do atom_i=1, group(res_i)%cnum1
        if(group(res_i)%atype1(atom_i) .eq. lib(lib_index)%atypes(lib_atom)) then
            para(res_i)%charge1(atom_i)=lib(lib_index)%charge(lib_atom)
            para(res_i)%epsion1(atom_i)=lib(lib_index)%epsion(lib_atom)
            para(res_i)%r1(atom_i)=lib(lib_index)%r(lib_atom)
            para(res_i)%rborn1(atom_i)=lib(lib_index)%rborn(lib_atom)
            para(res_i)%fs1(atom_i)=lib(lib_index)%fs(lib_atom)
            para(res_i)%dielecons1(atom_i)=lib(lib_index)%dielecons(lib_atom)
            para(res_i)%atomid1(atom_i)=lib(lib_index)%atomid(lib_atom)
            goto 40
        endif
    enddo
    do atom_i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(atom_i) .eq. lib(lib_index)%atypes(lib_atom)) then
            para(res_i)%charge2(atom_i)=lib(lib_index)%charge(lib_atom)
            para(res_i)%epsion2(atom_i)=lib(lib_index)%epsion(lib_atom)
            para(res_i)%r2(atom_i)=lib(lib_index)%r(lib_atom)
            para(res_i)%rborn2(atom_i)=lib(lib_index)%rborn(lib_atom)
            para(res_i)%fs2(atom_i)=lib(lib_index)%fs(lib_atom)
            para(res_i)%dielecons2(atom_i)=lib(lib_index)%dielecons(lib_atom)
            para(res_i)%atomid2(atom_i)=lib(lib_index)%atomid(lib_atom)
            goto 40
        endif
    enddo
    do atom_i=1, group(res_i)%cnum3
        if(group(res_i)%atype3(atom_i) .eq. lib(lib_index)%atypes(lib_atom)) then
            para(res_i)%charge3(atom_i)=lib(lib_index)%charge(lib_atom)
            para(res_i)%epsion3(atom_i)=lib(lib_index)%epsion(lib_atom)
            para(res_i)%r3(atom_i)=lib(lib_index)%r(lib_atom)
            para(res_i)%rborn3(atom_i)=lib(lib_index)%rborn(lib_atom)
            para(res_i)%fs3(atom_i)=lib(lib_index)%fs(lib_atom)
            para(res_i)%dielecons3(atom_i)=lib(lib_index)%dielecons(lib_atom)
            para(res_i)%atomid3(atom_i)=lib(lib_index)%atomid(lib_atom)
            goto 40
        endif
    enddo

    write(*,"(A,A,A,A,A,I0)") "During parameter loading, unable to find atom ", atom_name, " in ", group(res_i)%gtype, " of residue", res_i
    write(*,"(A)") "Issue is likely due to atom missing in pdbfile or not having a name that matches the library file"
    write(*,"(A)") "Terminating program!"
    stop
    40   continue
enddo

close(10)
  
do atom_i=1, group(res_i)%cnum1
   if(para(res_i)%rborn1(atom_i)<=0.1) then
      write(*,"(A,A,A,A,A,I0,A,F6.3)") "Atom ", group(res_i)%atype1(atom_i), " in ", group(res_i)%gtype, " of residue ", res_i, " has bad force field parameter", para(res_i)%dielecons1(atom_i)
      write(*,"(A)") "Please check whether the atom type of PDB file matches the atom type of Force Field LIB or not!"
      stop
   endif
enddo
do atom_i=1, group(res_i)%cnum2
   if(para(res_i)%rborn2(atom_i)<=0.1) then
      write(*,"(A,A,A,A,A,I0,A,F6.3)") "Atom ", group(res_i)%atype2(atom_i), "in ", group(res_i)%gtype, " of residue ", res_i, " has bad force field parameter", para(res_i)%dielecons2(atom_i)
      write(*,"(A)") "Please check whether the atom type of PDB file matches the atom type of Force Field LIB or not!"
      stop
   endif
enddo
do atom_i=1, group(res_i)%cnum3
   if(para(res_i)%rborn3(atom_i)<=0.1) then
      write(*,"(A,A,A,A,A,I0,A,F6.3)") "Atom ", group(res_i)%atype3(atom_i), "in ", group(res_i)%gtype, " of residue ", res_i, " has bad force field parameter", para(res_i)%dielecons3(atom_i)
      write(*,"(A)") "Please check whether the atom type of PDB file matches the atom type of Force Field LIB or not!"
      stop
   endif
enddo  
return

end subroutine load_res_params_from_library

subroutine groupinfo(AA, group_name, flag, res_i)
implicit none
integer                     :: flag, res_i
character*4                 :: AA, group_name(3)

if (res_i.eq.1) then
    flag = 2
    group_name(1) = AA(2:4)
    group_name(2) = "N"//AA(2:4)
    group_name(3) = "C"//AA(2:4)
elseif (res_i.eq.pep_res) then
    flag = 3
    group_name(1) = AA(2:4)
    group_name(2) = "N"//AA(2:4)
    group_name(3) = "C"//AA(2:4)
else
    flag = 1
    group_name(1) = AA(1:3)
    group_name(2) = "N"//AA(1:3)
    group_name(3) = "C"//AA(1:3)
endif

return
end subroutine groupinfo

subroutine sidechain_category(res_i, group, sc_coords_storage, num_sc_angles, sc_groups, index, pivots)
implicit none
integer                          :: num_sc_angles, sc_groups(6), pivots(6), i, res_i
type(groupdetails)               :: group(gnum)
type(index4sidechain)            :: index(60)
type(conformer4sidechain)        :: sc_coords_storage(6)

!this subroutine gets the sc_groups (i.e. number of sidechain dihedral angles) and atom locations for sidechain
!each amino acid type has to be treated uniquely
sc_groups=0
if(group(res_i)%gtype=="VAL".or.group(res_i)%gtype=="NVAL".or.group(res_i)%gtype=="CVAL") then
    num_sc_angles=1
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        else
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        endif
    enddo
elseif(group(res_i)%gtype=="LEU".or.group(res_i)%gtype=="NLEU".or.group(res_i)%gtype=="CLEU") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
            sc_groups(2)=sc_groups(2)+1
            sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
            index(i)%class_No=2; index(i)%member_No=sc_groups(2)
            if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
            else
            sc_groups(3)=sc_groups(3)+1
            sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
            index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="ILE".or.group(res_i)%gtype=="NILE".or.group(res_i)%gtype=="CILE") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB".or.group(res_i)%atype2(i)=="CG2".or.group(res_i)%atype2(i)=="HG21" &
        .or.group(res_i)%atype2(i)=="HG22".or.group(res_i)%atype2(i)=="HG23".or.group(res_i)%atype2(i)=="CG1") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG1") pivots(2)=sc_groups(2)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="PHE".or.group(res_i)%gtype=="NPHE".or.group(res_i)%gtype=="CPHE") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="TRP".or.group(res_i)%gtype=="NTRP".or.group(res_i)%gtype=="CTRP") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="TYR".or.group(res_i)%gtype=="NTYR".or.group(res_i)%gtype=="CTYR") then
    num_sc_angles=3
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(group(res_i)%atype2(i)=="HH") then
        sc_groups(4)=sc_groups(4)+1
        sc_coords_storage(4)%member(1:3,sc_groups(4))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        if(group(res_i)%atype2(i)=="OH") pivots(3)=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="TYX".or.group(res_i)%gtype=="NTYX".or.group(res_i)%gtype=="CTYX") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        if(group(res_i)%atype2(i)=="OH") pivots(3)=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="SER".or.group(res_i)%gtype=="NSER".or.group(res_i)%gtype=="CSER") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="OG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="OG") pivots(2)=sc_groups(2)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="THR".or.group(res_i)%gtype=="NTHR".or.group(res_i)%gtype=="CTHR") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HG1") then
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        else
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="OG1") pivots(2)=sc_groups(2)
        endif
    enddo
elseif(group(res_i)%gtype=="CYS".or.group(res_i)%gtype=="NCYS".or.group(res_i)%gtype=="CCYS") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="SG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="SG") pivots(2)=sc_groups(2)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="CYT".or.group(res_i)%gtype=="NCYT".or.group(res_i)%gtype=="CCYT") then
    num_sc_angles=1
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="SG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="SG") pivots(2)=sc_groups(2)
        endif
    enddo
elseif(group(res_i)%gtype=="MET".or.group(res_i)%gtype=="NMET".or.group(res_i)%gtype=="CMET") then
    num_sc_angles=3
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(group(res_i)%atype2(i)=="HG2".or.group(res_i)%atype2(i)=="HG3".or.group(res_i)%atype2(i)=="SD") then
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        if(group(res_i)%atype2(i)=="SD") pivots(3)=sc_groups(3)
        else
        sc_groups(4)=sc_groups(4)+1
        sc_coords_storage(4)%member(1:3,sc_groups(4))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        endif
    enddo
elseif(group(res_i)%gtype=="ASN".or.group(res_i)%gtype=="NASN".or.group(res_i)%gtype=="CASN") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="GLN".or.group(res_i)%gtype=="NGLN".or.group(res_i)%gtype=="CGLN") then
    num_sc_angles=3
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(group(res_i)%atype2(i)=="HG2".or.group(res_i)%atype2(i)=="HG3".or.group(res_i)%atype2(i)=="CD") then
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        if(group(res_i)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        else
        sc_groups(4)=sc_groups(4)+1
        sc_coords_storage(4)%member(1:3,sc_groups(4))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        endif
    enddo
elseif(group(res_i)%gtype=="ASP".or.group(res_i)%gtype=="NASP".or.group(res_i)%gtype=="CASP") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="ASH".or.group(res_i)%gtype=="NASH".or.group(res_i)%gtype=="CASH") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="GLU".or.group(res_i)%gtype=="NGLU".or.group(res_i)%gtype=="CGLU") then
    num_sc_angles=3
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(group(res_i)%atype2(i)=="HG2".or.group(res_i)%atype2(i)=="HG3".or.group(res_i)%atype2(i)=="CD") then
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        if(group(res_i)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        else
        sc_groups(4)=sc_groups(4)+1
        sc_coords_storage(4)%member(1:3,sc_groups(4))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        endif
    enddo
elseif(group(res_i)%gtype=="GLH".or.group(res_i)%gtype=="NGLH".or.group(res_i)%gtype=="CGLH") then
    num_sc_angles=3
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(group(res_i)%atype2(i)=="HG2".or.group(res_i)%atype2(i)=="HG3".or.group(res_i)%atype2(i)=="CD") then
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        if(group(res_i)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        else
        sc_groups(4)=sc_groups(4)+1
        sc_coords_storage(4)%member(1:3,sc_groups(4))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        endif
    enddo
elseif(group(res_i)%gtype=="HIE".or.group(res_i)%gtype=="NHIE".or.group(res_i)%gtype=="CHIE") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="HIP".or.group(res_i)%gtype=="NHIP".or.group(res_i)%gtype=="CHIP") then
    num_sc_angles=2
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        else
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        endif
    enddo
elseif(group(res_i)%gtype=="LYS".or.group(res_i)%gtype=="NLYS".or.group(res_i)%gtype=="CLYS") then
    num_sc_angles=4
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(group(res_i)%atype2(i)=="HG2".or.group(res_i)%atype2(i)=="HG3".or.group(res_i)%atype2(i)=="CD") then
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        if(group(res_i)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        elseif(group(res_i)%atype2(i)=="HD2".or.group(res_i)%atype2(i)=="HD3".or.group(res_i)%atype2(i)=="CE") then
        sc_groups(4)=sc_groups(4)+1
        sc_coords_storage(4)%member(1:3,sc_groups(4))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        if(group(res_i)%atype2(i)=="CE") pivots(4)=sc_groups(4)
        else
        sc_groups(5)=sc_groups(5)+1
        sc_coords_storage(5)%member(1:3,sc_groups(5))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=5; index(i)%member_No=sc_groups(5)
        endif
    enddo
elseif(group(res_i)%gtype=="LYN".or.group(res_i)%gtype=="NLYN".or.group(res_i)%gtype=="CLYN") then
    num_sc_angles=4
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(group(res_i)%atype2(i)=="HG2".or.group(res_i)%atype2(i)=="HG3".or.group(res_i)%atype2(i)=="CD") then
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        if(group(res_i)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        elseif(group(res_i)%atype2(i)=="HD2".or.group(res_i)%atype2(i)=="HD3".or.group(res_i)%atype2(i)=="CE") then
        sc_groups(4)=sc_groups(4)+1
        sc_coords_storage(4)%member(1:3,sc_groups(4))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        if(group(res_i)%atype2(i)=="CE") pivots(4)=sc_groups(4)
        else
        sc_groups(5)=sc_groups(5)+1
        sc_coords_storage(5)%member(1:3,sc_groups(5))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=5; index(i)%member_No=sc_groups(5)
        endif
    enddo
elseif(group(res_i)%gtype=="ARG".or.group(res_i)%gtype=="NARG".or.group(res_i)%gtype=="CARG") then
    num_sc_angles=4
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(group(res_i)%atype2(i)=="HG2".or.group(res_i)%atype2(i)=="HG3".or.group(res_i)%atype2(i)=="CD") then
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        if(group(res_i)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        elseif(group(res_i)%atype2(i)=="HD2".or.group(res_i)%atype2(i)=="HD3".or.group(res_i)%atype2(i)=="NE") then
        sc_groups(4)=sc_groups(4)+1
        sc_coords_storage(4)%member(1:3,sc_groups(4))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        if(group(res_i)%atype2(i)=="NE") pivots(4)=sc_groups(4)
        else
        sc_groups(5)=sc_groups(5)+1
        sc_coords_storage(5)%member(1:3,sc_groups(5))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=5; index(i)%member_No=sc_groups(5)
        endif
    enddo
elseif(group(res_i)%gtype=="ARN".or.group(res_i)%gtype=="NARN".or.group(res_i)%gtype=="CARN") then
    num_sc_angles=4
    do i=1, group(res_i)%cnum2
        if(group(res_i)%atype2(i)=="CB") then
        sc_groups(1)=sc_groups(1)+1
        sc_coords_storage(1)%member(1:3,sc_groups(1))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=1; index(i)%member_No=sc_groups(1)
        pivots(1)=sc_groups(1)
        elseif(group(res_i)%atype2(i)=="HB2".or.group(res_i)%atype2(i)=="HB3".or.group(res_i)%atype2(i)=="CG") then
        sc_groups(2)=sc_groups(2)+1
        sc_coords_storage(2)%member(1:3,sc_groups(2))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=2; index(i)%member_No=sc_groups(2)
        if(group(res_i)%atype2(i)=="CG") pivots(2)=sc_groups(2)
        elseif(group(res_i)%atype2(i)=="HG2".or.group(res_i)%atype2(i)=="HG3".or.group(res_i)%atype2(i)=="CD") then
        sc_groups(3)=sc_groups(3)+1
        sc_coords_storage(3)%member(1:3,sc_groups(3))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=3; index(i)%member_No=sc_groups(3)
        if(group(res_i)%atype2(i)=="CD") pivots(3)=sc_groups(3)
        elseif(group(res_i)%atype2(i)=="HD2".or.group(res_i)%atype2(i)=="HD3".or.group(res_i)%atype2(i)=="NE") then
        sc_groups(4)=sc_groups(4)+1
        sc_coords_storage(4)%member(1:3,sc_groups(4))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=4; index(i)%member_No=sc_groups(4)
        if(group(res_i)%atype2(i)=="NE") pivots(4)=sc_groups(4)
        else
        sc_groups(5)=sc_groups(5)+1
        sc_coords_storage(5)%member(1:3,sc_groups(5))=group(res_i)%coo2(1:3,i)
        index(i)%class_No=5; index(i)%member_No=sc_groups(5)
        endif
    enddo
endif

return
end subroutine sidechain_category

subroutine load_library
implicit none

call load_energy_parameter_library !load energy parameters for all amino acids used for peptide design
call load_rotamer_reference_library !load rotamers for all amino acids
call load_sc_dihedrals_library
call load_ramachandran_map !load ramachandran map
!call load_atom_links_library

end subroutine load_library

end module database