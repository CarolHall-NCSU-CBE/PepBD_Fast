module utilities
use datatypes
use sys_vars
use math
use omp_lib

contains

! ~~~~~~~~  SUBROUTINES FOR SIMPLE OPERATIONS ~~~~~~~~~~~
subroutine read_sequences_file(sequences, count)
implicit none
integer                     :: count, i, ios
character*4,allocatable     :: sequences(:,:)

count = 0
!count number of entries in file
open(101, file=sequences_file)

do 
read (101, '(A)', iostat=ios)
if (ios .ne. 0) exit
count = count + 1
enddo

rewind(unit=101)
allocate(sequences(pep_res,count))

do i=1, count
    read(101,*) sequences(:,i)
enddo

close(101)

end subroutine read_sequences_file

subroutine read_conformations_file(conformation_files, num_conformations)
implicit none
integer                      :: num_conformations, i, ios
character*50,allocatable     :: conformation_files(:)

num_conformations = 0

!count number of entries in file
open(101, file=backbones_path//backbones_list_file)

do 
    read (101, '(A)', iostat=ios)
    if (ios .ne. 0) exit
    num_conformations = num_conformations + 1
enddo

rewind(unit=101)
allocate(conformation_files(num_conformations))

do i=1, num_conformations
    read(101,*) conformation_files(i)
enddo

close(101)

end subroutine read_conformations_file

subroutine write_design_statistics()
implicit none
integer         :: res_i

!write out probability data
open(102, file='output.txt', access='append')
write(102,*); write(102,"(A)") "********************"
write(102, "(A)") "Probalities of Accepting Peptide Changes"
if (SEQ_SWAP_attempts.eq.0) SEQ_SWAP_attempts = 1
write(102,705) "Swap Mutations", real(SEQ_SWAP_success)*1./real(SEQ_Swap_attempts)
if (SEQ_POINT_attempts.eq.0) SEQ_POINT_attempts = 1
write(102,705) "Point Mutations", real(SEQ_POINT_success)*1./real(SEQ_POINT_attempts)
if (CONF_N2C_attempts.eq.0) CONF_N2C_attempts = 1
write(102,705) "N and C termini CONROT moves", real(CONF_N2C_success)*1./real(CONF_N2C_attempts)
if (CONF_N_attempts.eq.0) CONF_N_attempts = 1
write(102,705) "N terminus CONROT moves", real(CONF_N_success)*1./real(CONF_N_attempts)
if (CONF_C_attempts.eq.0) CONF_C_attempts = 1
write(102,705) "C terminus CONROT moves", real(CONF_C_success)*1./real(CONF_C_attempts)
if (CONF_Internal_attempts.eq.0) CONF_Internal_attempts = 1
write(102,705) "Internal CONROT moves", real(CONF_Internal_success)*1./real(CONF_Internal_attempts)
write(102, *); write(102,"(A)") "Per Residue probabilities of successful sequence changes"
do res_i=1, pep_res
    if (SEQ_PerRes_attempts(res_i).eq.0) SEQ_PerRes_attempts(res_i) = 1
    write(102,706) "Residue", res_i, real(SEQ_PerRes_success(res_i))*1./real(SEQ_PerRes_attempts(res_i))
enddo
close(102)

705 format(a30, f8.3)
706 format(a8, i3, f8.3)

end subroutine write_design_statistics

subroutine write_RMSD_data(group_pep, original_pep, SA_cycle, step, rmsd)
implicit none 
integer                          :: SA_cycle, step
real                             :: rmsd      
type(groupdetails)               :: group_pep(:), original_pep(:)

if (rmsd_flag .eq. 1) then !only calculate
    call calc_rmsd(group_pep, original_pep, rmsd)
    rmsd_flag = 0
endif 

open(5, file="rmsd.txt", access="append")
    write(5,703) SA_cycle, step, rmsd
close(5)
703 format(i3, i5, f7.3)

end subroutine write_RMSD_data

subroutine random_rotation_matrix(dir, rot_m)
! this subroutine performs a random rotatation for peptide in either x, y, or z direction. Receptor does not move.
implicit none
integer                         :: dir
real                            :: theta, s, c, rot_m(3,3), m(3,3)

!get random rotation angle
call RANDOM_NUMBER(theta)
theta = PI*(theta*2 - 1)

s = sin(theta); c = cos(theta)

!get rotation matrix
if (dir.eq.1) then
m = reshape((/ 1.,   0.,     0., &
            0.,     c,          s, &
            0.,    -s,            c/), shape(m))
elseif(dir.eq.2) then
m = reshape((/ s,      0.,   0.,      c, &
            0.,  1.,   0., &
            c,        0.,     -s/), shape(m))
else
m = reshape((/ c    ,   s,      0., &
               -s,        c,      0., &
              0.,  0.,  1./), shape(m))
endif

!multiply current rotation matrix by additional matrix
rot_m = MATMUL(m, rot_m)
end subroutine random_rotation_matrix

subroutine backbone_rsmd_check(rmsd, feedback)
implicit none
integer                     :: feedback
real                        :: rmsd

feedback=0
if(rmsd.le.rmsd_max.and.rmsd.gt.rmsd_min) feedback=1

return
end subroutine backbone_rsmd_check

subroutine find_hydration_category(AA_name, hyd_cat)
implicit none
character*3         :: AA_name
integer             :: hyd_cat, i

do hyd_cat=1,6
    do i=1, num_AAs_available(hyd_cat)
        if (AA_name .eq. AAs_available(i,hyd_cat)) return
    enddo
enddo

!if this point is reacjhed, then a hydration category could not be determined --> through an error
write(*,*) "Unable to determine the hydration type of a residue in the peptide!"
write(*,*) "This should not normally happen. Terminating program!"
stop 

end subroutine find_hydration_category

subroutine transfer_group_coords(group_source, group_dest, res)
implicit none
integer                 :: res
type(groupdetails)      :: group_source(:), group_dest(:)

group_dest(res)%coo1 = group_source(res)%coo1
group_dest(res)%coo2 = group_source(res)%coo2
group_dest(res)%coo3 = group_source(res)%coo3
return

end subroutine transfer_group_coords

subroutine update_backup_coords(group_pep, backbone_backup)

implicit none   
type(groupdetails)      :: group_pep(:)
type(databackup)        :: backbone_backup(:)
integer                 :: i,j 

do i=1,pep_res
    do j=1,group_pep(i)%cnum1
        if(group_pep(i)%atype1(j)=="H".or.group_pep(i)%atype1(j)=="H1") then
        backbone_backup(i)%coo(1:3)=group_pep(i)%coo1(1:3,j)
        endif
    enddo
enddo

end subroutine update_backup_coords

subroutine pick_dihedral_pair(phi, psi)
implicit none
integer                     :: index
real                        :: ran, phi, psi

call RANDOM_NUMBER(ran)
index = 1+INT(ran*flavoredregion_number)
phi = REAL(flavored_region(index,1))
psi = REAL(flavored_region(index,2))

return
end subroutine pick_dihedral_pair

subroutine find_replacement_amino_acids(group_pep, res_i, res_avail, res_avail_count, hyd_cat_old, hyd_cat_new)
implicit none
integer                     :: res_i, i, hyd_cat
integer                     :: hyd_cat_old, hyd_cat_new, res_avail_count
character*4                 :: res_avail(20), AA_name
type(groupdetails)          :: group_pep(gnum)

if (res_i.eq.1 .or. res_i.eq.pep_res) then
    AA_name = group_pep(res_i)%gtype(2:4)
else
    AA_name = group_pep(res_i)%gtype(1:3)
endif

!determine what type of amino acid is being replaced
call find_hydration_category(AA_name, hyd_cat_old)

!determine which amino acid types can replace the selected amino acid
hyd_cat_new = 0
if (below_hyd(hyd_cat_old).eq.0) then !Must replace the amino acid with one of the same type to stay within hydration range
    hyd_cat = hyd_cat_old
    hyd_cat_new = hyd_cat_old

    if (hyd_cat_old.eq.2) then
        if (trp_count.ge.trp_limit .and. AA_name.ne."TRP") then 
            res_avail(1:num_AAs_available(hyd_cat)-1) = AAs_available(1:num_AAs_available(hyd_cat)-1, hyd_cat)
            res_avail_count = num_AAs_available(hyd_cat)-1
        else
            res_avail(1:num_AAs_available(hyd_cat)) = AAs_available(1:num_AAs_available(hyd_cat), hyd_cat)
            res_avail_count = num_AAs_available(hyd_cat)
        endif
    else
        res_avail(1:num_AAs_available(hyd_cat)) = AAs_available(1:num_AAs_available(hyd_cat), hyd_cat)
        res_avail_count = num_AAs_available(hyd_cat)
    endif

    !since we are in the same hydration category type, remove the current amino acid from available list (otherwise we aren't changing the peptide)
    do i=1, res_avail_count
        if (res_avail(i) .eq. AA_name) then
            res_avail(i) = res_avail(res_avail_count)
            exit
        endif
    enddo
    res_avail_count = res_avail_count - 1

!don't need to replace with same hydration category, so add all residues from hydration categories that can be increased
else 
    res_avail_count = 0  
    do hyd_cat=1,6
        if (above_hyd(hyd_cat).lt.0 .or. (above_hyd(hyd_cat).eq.0 .and. hyd_cat.eq.hyd_cat_old)) then
            if (hyd_cat .eq.2) then !special rules for hydrophobic amino acids due to tryptophan limit
                if (trp_count.ge.trp_limit .and. AA_name.ne."TRP") then
                    res_avail(res_avail_count+1:res_avail_count+num_AAs_available(hyd_cat)-1) = AAs_available(1:num_AAs_available(hyd_cat)-1,hyd_cat)
                    res_avail_count = res_avail_count + num_AAs_available(hyd_cat) - 1 
                else
                    res_avail(res_avail_count+1:res_avail_count+num_AAs_available(hyd_cat)) = AAs_available(1:num_AAs_available(hyd_cat), hyd_cat)
                    res_avail_count = res_avail_count + num_AAs_available(hyd_cat)
                endif
            else
                res_avail(res_avail_count+1:res_avail_count+num_AAs_available(hyd_cat)) = AAs_available(1:num_AAs_available(hyd_cat), hyd_cat)
                res_avail_count = res_avail_count + num_AAs_available(hyd_cat)
            endif

            !if in same hydration category as current amino acid, hthen remove current amino acid from list to ensure that we actually modify the peptide
            if (hyd_cat .eq. hyd_cat_old) then 
                do i=1, res_avail_count
                    if (res_avail(i) .eq. AA_name) then
                        res_avail(i) = res_avail(res_avail_count)
                        exit
                    endif
                enddo
                res_avail_count = res_avail_count - 1
            endif
        endif
    enddo
endif

return 

end subroutine find_replacement_amino_acids

subroutine mc_choose_aminoacid(res_i, group_pep, AA_name_new, hyd_cat_old, hyd_cat_new, trp_delta)
implicit none
integer                     :: res_i, trp_delta
integer                     :: hyd_cat_old, hyd_cat_new, res_avail_count
real                        :: ran2
character*4                 :: AA_name_new, res_avail(20), AA_name_old
type(groupdetails)          :: group_pep(gnum)

!get list of all possible amino acid replacements
call find_replacement_amino_acids(group_pep, res_i, res_avail, res_avail_count, hyd_cat_old, hyd_cat_new)

!now pick one of the possible amino acids randomly
call RANDOM_NUMBER(ran2)
AA_name_new = res_avail(1+int(ran2*res_avail_count))

!figure out the type of the replacement residue, if not already known
if (hyd_cat_new.eq.0) call find_hydration_category(AA_name_new, hyd_cat_new)

!Check if tryptophan count is changing
if (res_i.eq.1 .or. res_i.eq.pep_res) then
    AA_name_old = group_pep(res_i)%gtype(2:4) 
else
    AA_name_old = group_pep(res_i)%gtype(1:3) 
endif 

trp_delta = 0
if (AA_name_old.eq."TRP")        trp_delta = trp_delta - 1
if (AA_name_new.eq."TRP") trp_delta = trp_delta + 1

!if we are at one of the peptide termini, then add an N or C to amino acid name
if (res_i.eq.1) then
    AA_name_new = "N" // AA_name_new(1:3)
elseif (res_i.eq.pep_res) then
    AA_name_new = "C" // AA_name_new(1:3)
endif

return
end subroutine mc_choose_aminoacid

! ~~~~~~~~  SUBROUTINES FOR CALCULATING PEPTIDE OR SYSTEM PROPERTIES ~~~~~~~~~~~

subroutine get_pep_sequence(group_pep)
implicit none
type(groupdetails)            :: group_pep(:)
integer                       :: i

write(pep_seq,"(150A)") (group_pep(i)%AA, i=1, pep_res)

end subroutine get_pep_sequence

subroutine load_res_cutoffs(group_pep)
implicit none
integer                         :: natom, res_i
type(groupdetails)              :: group_pep(:)

natom = 0
do res_i=1, pep_res
    res_starts(res_i) = natom+1
    sc_starts(res_i) = res_starts(res_i) + group_pep(res_i)%cnum1
    sc_ends(res_i) = sc_starts(res_i) + group_pep(res_i)%cnum2-1
    res_ends(res_i) = sc_ends(res_i) + group_pep(res_i)%cnum3
    atoms_per_res(res_i) = res_ends(res_i) - res_starts(res_i) + 1
    natom = res_ends(res_i)
enddo

end subroutine load_res_cutoffs

subroutine calc_peptide_hydration_props(group_pep, pep_hyd_array)
implicit none
integer                     :: res_i, hyd_cat, pep_hyd_array(pep_res, 6)
character*3                 :: AA_name
type(groupdetails)          :: group_pep(pep_res)

cur_hyd=0
pep_hyd_array=0
!determine number of amino acids in the six categories used by PepBD. 
!Have different checks for different pH ranges

do res_i=1, pep_res
    if (res_i.eq.1 .or. res_i.eq.pep_res) then
        AA_name = group_pep(res_i)%gtype(2:4)
    else
        AA_name = group_pep(res_i)%gtype(1:3)
    endif

    call find_hydration_category(AA_name, hyd_cat)
    cur_hyd(hyd_cat)=cur_hyd(hyd_cat)+1
    pep_hyd_array(cur_hyd(hyd_cat),hyd_cat)=res_i
    group_pep(res_i)%hyd_cat = hyd_cat
enddo

!for each hydration type, calculate how far current number is from minimum and maximum limit
!A positive number means hydration category is outside bound (either min or max)
!A negative number means the hydration category is within the bounds
below_hyd = min_hyd - cur_hyd
above_hyd = cur_hyd - max_hyd

end subroutine calc_peptide_hydration_props

subroutine min_peptide_z(group_pep)
implicit none
integer                 :: res, atom
type(groupdetails)      :: group_pep(pep_res)
 
pep_min_z = 1000000
do res=1,pep_res
    do atom=1,group_pep(res)%cnum1
        pep_min_z = min(group_pep(res)%coo1(3,atom), pep_min_z)
    enddo

    do atom=1,group_pep(res)%cnum2
        pep_min_z = min(group_pep(res)%coo2(3,atom), pep_min_z)
    enddo

    do atom=1,group_pep(res)%cnum3
        pep_min_z = min(group_pep(res)%coo3(3,atom), pep_min_z)
    enddo
enddo 

end subroutine min_peptide_z

subroutine min_peptide_z_backbone(group_pep)
implicit none
integer                 :: res, atom
type(groupdetails)      :: group_pep(pep_res)
 
pep_min_z = 1000000
do res=1,pep_res
    do atom=1,group_pep(res)%cnum1
        pep_min_z = min(group_pep(res)%coo1(3,atom), pep_min_z)
    enddo

    do atom=1,group_pep(res)%cnum3
        pep_min_z = min(group_pep(res)%coo3(3,atom), pep_min_z)
    enddo
enddo 

end subroutine min_peptide_z_backbone

subroutine max_receptor_z(group_rec)
implicit none
integer                 :: res, atom
type(groupdetails)      :: group_rec(rec_res)

rec_max_z = -100000
do res=1,rec_res
    do atom=1,group_rec(res)%cnum1
        rec_max_z = max(group_rec(res)%coo1(3,atom), rec_max_z)
    enddo

    do atom=1,group_rec(res)%cnum2
        rec_max_z = max(group_rec(res)%coo2(3,atom), rec_max_z)
    enddo

    do atom=1,group_rec(res)%cnum3
        rec_max_z = max(group_rec(res)%coo3(3,atom), rec_max_z)
    enddo
enddo 

end subroutine max_receptor_z

subroutine calc_sidechain_dihedrals(group, res_i, dihedrals, num_dihedrals)
!this subroutine calculates the dihedrals of residue "res_i" in peptide "group" 
!NOTE: The final dihedral angle for proline are NOT calculated correctly at moment, I'm not sure what atoms used to define this dihedral
implicit none
type(groupdetails)              :: group(:)
real                            :: atom_locs(3,9), angle
integer                         :: dihedrals(:,:), res_i, num_dihedrals, atom_i, i
character*4                     :: res_name

!first get the Calpha and N positions (always used for sidechain dihedrals)
do atom_i=1, group(res_i)%cnum1
    if (group(res_i)%atype1(atom_i) .eq. "N") then
        atom_locs(1:3,1) = group(res_i)%coo1(1:3,atom_i) !nitrogen goes into position 1 of atom locs
    elseif(group(res_i)%atype1(atom_i) .eq. "CA") then
        atom_locs(1:3,2) = group(res_i)%coo1(1:3,atom_i) !alpha carbon goes into position 2 of atom locs
    endif
enddo

res_name = trim(group(res_i)%gtype)
if (res_i.eq.1 .or. res_i .eq. pep_res) res_name = res_name(2:4) !trim residue names if at N- or C-terminus

!now get dihedral angles (this is amino acid specific)
if (res_name.eq.'ALA' .or. res_name.eq.'GLY') then
    num_dihedrals = 0  !these residues have no sidechains

else if (res_name.eq.'ARG') then
    num_dihedrals = 4 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CD") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "NE") then
            atom_locs(:,6) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CZ") then
            atom_locs(:,7) = group(res_i)%coo2(:,atom_i)
        endif
    enddo
    
else if (res_name.eq.'HIE') then 
    num_dihedrals = 2!total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "ND1") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'LYS') then
    num_dihedrals = 5!total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CD") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CE") then
            atom_locs(:,6) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "NZ") then
            atom_locs(:,7) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "HZ1") then 
            atom_locs(:,8) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'ASP') then
    num_dihedrals = 2 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "OD1") then 
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'GLU') then
    num_dihedrals = 3 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CD") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "OE1") then 
            atom_locs(:,6) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'SER') then
    num_dihedrals = 2 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "OG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "HG") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'THR') then
    num_dihedrals = 2 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "OG1") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "HG1") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'ASN') then
    num_dihedrals = 2 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "OD1") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'GLN') then
    num_dihedrals = 3 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CD") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "OE1") then
            atom_locs(:,6) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'CYS') then
    num_dihedrals = 2 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "SG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "HG") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'PRO') then
    num_dihedrals = 3 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    atom_locs(:,6) = atom_locs(:,1) !last dihedral wraps back around to nitrogen
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CD") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'ILE') then
    num_dihedrals = 2 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG1") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CD1") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'LEU') then
    num_dihedrals = 2 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CD1") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'MET') then
    num_dihedrals = 4 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "SD") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CE") then
            atom_locs(:,6) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "HE1") then
            atom_locs(:,7) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'PHE') then
    num_dihedrals = 2 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CD1") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'TRP') then 
    num_dihedrals = 2 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CD1") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'TYR') then
    num_dihedrals = 3 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CD1") then
            atom_locs(:,5) = group(res_i)%coo2(:,atom_i)    
        elseif (group(res_i)%atype2(atom_i) .eq. "CE1") then
            atom_locs(:,6) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "CZ") then
            atom_locs(:,7) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "OH") then
            atom_locs(:,8) = group(res_i)%coo2(:,atom_i)
        elseif (group(res_i)%atype2(atom_i) .eq. "HH") then
            atom_locs(:,9) = group(res_i)%coo2(:,atom_i)
        endif
    enddo

else if (res_name.eq.'VAL') then
    num_dihedrals = 1 !total number of sidechain dihedral angles

    !get position of relevant sidechain atoms that define dihedral angles
    do atom_i=1, group(res_i)%cnum2
        if (group(res_i)%atype2(atom_i) .eq. "CB") then
            atom_locs(:,3) = group(res_i)%coo2(:,atom_i) 
        elseif (group(res_i)%atype2(atom_i) .eq. "CG1") then
            atom_locs(:,4) = group(res_i)%coo2(:,atom_i) 
        endif
    enddo
    
else
    write(*,*) "Did not recognize residue when trying to calculate sidechain dihedrals!"
    write(*,*) "This error should not normally happen, there is likely a problem with the code."
    write(*,*) "Terminating program."
endif

!now calculate the dihedral angles
if (res_name .eq. 'ARG') then !have a special case for arginine as order for final dihedral atoms is reversed to align with values in rotamer file
    do i=1, num_dihedrals-1
        call calc_dihedral(atom_locs(:,i), atom_locs(:,i+1), atom_locs(:,i+2), atom_locs(:,i+3), angle)
        dihedrals(i, res_i) = -1*NINT(angle) !flip sign of angle to align with tabulated values
    enddo

    call calc_dihedral(atom_locs(:,7), atom_locs(:,6), atom_locs(:,5), atom_locs(:,4), angle)
    dihedrals(num_dihedrals, res_i) = -1*NINT(angle) !flip sign of angle to align with tabulated values
elseif(res_name .eq. 'PRO') then !have special case for proline

    write(*,*) "NOTE: the last dihedral angle for proline is NOT correct!"
    write(*,*) "I can't find out what combination of atoms is used to define this angle..."
    do i=1, num_dihedrals
        call calc_dihedral(atom_locs(:,i), atom_locs(:,i+1), atom_locs(:,i+2), atom_locs(:,i+3), angle)
        dihedrals(i, res_i) = -1*NINT(angle) !flip sign of angle to align with tabulated values
    enddo

    call calc_dihedral(atom_locs(:,6), atom_locs(:,5), atom_locs(:,4), atom_locs(:,3), angle)
    dihedrals(num_dihedrals, res_i) = -1*NINT(angle) !flip sign of angle to align with tabulated values
elseif(res_name .eq. 'TRP') then !have special case for tryptophan 
    do i=1, num_dihedrals
        call calc_dihedral(atom_locs(:,i), atom_locs(:,i+1), atom_locs(:,i+2), atom_locs(:,i+3), angle)
        dihedrals(i, res_i) = -1*NINT(angle) !flip sign of angle to align with tabulated values
    enddo
elseif(res_name .eq. 'TYR') then !have special case for tyrosine
    do i=1, num_dihedrals-1
        call calc_dihedral(atom_locs(:,i), atom_locs(:,i+1), atom_locs(:,i+2), atom_locs(:,i+3), angle)
        dihedrals(i, res_i) = -1*NINT(angle) !flip sign of angle to align with tabulated values
    enddo

    call calc_dihedral(atom_locs(:,9), atom_locs(:,8), atom_locs(:,7), atom_locs(:,6), angle)
    dihedrals(num_dihedrals, res_i) = -1*NINT(angle) !flip sign of angle to align with tabulated values
else !general case that works for most amino acids
    do i=1, num_dihedrals
        call calc_dihedral(atom_locs(:,i), atom_locs(:,i+1), atom_locs(:,i+2), atom_locs(:,i+3), angle)
        dihedrals(i, res_i) = -1*NINT(angle) !flip sign of angle to align with tabulated values
    enddo

endif

end subroutine calc_sidechain_dihedrals

subroutine calc_backbone_dihedrals(group, phis, psis)
implicit none
integer                     :: res_i, k
real                        :: phi, psi, phis(pep_res), psis(pep_res), C_prev(3), N(3), CA(3), C(3), N_next(3)
type(groupdetails)          :: group(pep_res)

do res_i=1, pep_res
    !!get coordinates of C_prev, if not residue 1 
    if (res_i.eq.1) then
        phi = 100000 !1st residue does not have this atom, so does not have a phi angle
    else 
        do k=1, group(res_i-1)%cnum3
            if(group(res_i-1)%atype3(k)=="C") then
                C_prev=group(res_i-1)%coo3(:,k)
            endif
        enddo
    endif

    !get coordinate of N and alpha carbon
    do k=1, group(res_i)%cnum1
        if(group(res_i)%atype1(k)=="N") then
            N=group(res_i)%coo1(:,k)
        elseif(group(res_i)%atype1(k)=="CA") then
            CA=group(res_i)%coo1(:,k)
        endif
    enddo

    !Get coordinate of current C atom
    do k=1, group(res_i)%cnum3
        if(group(res_i)%atype3(k)=="C") then
            C=group(res_i)%coo3(:,k)
        endif
    enddo

    !get coordinate of next N atom if not the final residue
    if (res_i.eq.pep_res) then
        psi = 100000
    else
        do k=1, group(res_i+1)%cnum1
            if(group(res_i+1)%atype1(k)=="N") then
                N_next=group(res_i+1)%coo1(:,k)
            endif
        enddo
    endif

    !calculate phi and psi
    if (res_i.ne.1) call calc_dihedral(C_prev, N, CA, C, phi)
    if (res_i.ne.pep_res) call calc_dihedral(N, CA, C, N_next, psi)

    !store the dihedral angles
    phis(res_i) = phi
    psis(res_i) = psi
enddo
return

end subroutine calc_backbone_dihedrals

! ~~~~~~~~  SUBROUTINES FOR CHECKING SUITABILITY OF PEPTIDE ~~~~~~~~~~~

subroutine check_overlap(flag, res1, res2, group_pep, para_pep, feedback)
!flags and their functions:
    !flag=0: check sidechain of res num1 with rest of system
    !flag=1: check sidechain of res num1 with rest of system, while ignoring sidechain-sidechain interactions between residues num1 and num2
    !flag=2: check for overlaps between all residue pairs
    !flag=3: check for overlaps between peptide and receptor (peptide-peptide overlaps NOT checked)
    !flag=4: check for overlaps between peptide backbone and receptor (excludes sidechains, peptide-peptide overlaps not checked)
implicit none
integer                         :: atom_i, atom_j, i, res1, res2, res_i, res_j, flag, feedback
real                            :: rij, cur_r(3)
real                            :: r_i, r_j, r_ij2
type(groupdetails)              :: group_pep(:)
type(energyparameters)          :: para_pep(:)

feedback=1
if(flag.eq.0 .or. flag.eq.1) then
    do atom_i=1, group_pep(res1)%cnum2
        cur_r = group_pep(res1)%coo2(:,atom_i)
        r_i = para_pep(res1)%r2(atom_i)
        do res_j=1, pep_res
            if (res_j.ne.res1) then
                do atom_j=1, group_pep(res_j)%cnum1
                    if(res_j==(res1+1).and.group_pep(res1)%atype2(atom_i)=="CB".and.group_pep(res_j)%atype1(atom_j)=="N") goto 53
                    if(group_pep(res1)%gtype=="PRO".or.group_pep(res1)%gtype=="NPRO".or.group_pep(res1)%gtype=="CPRO") then
                        if(res_j==(res1-1).and.group_pep(res1)%atype2(atom_i)=="CD".and.group_pep(res_j)%atype1(atom_j)=="CA") then
                            goto 53
                        endif
                    endif
                    call DIST_SQUARE(cur_r, group_pep(res_j)%coo1(1:3,atom_j), rij)
                    r_j = para_pep(res_j)%r1(atom_j)
                    if(rij<2.4025) then !2.4025 = 1.55^2
                        feedback=0
                        return
                    endif  
                53   continue
                enddo

                do atom_j=1, group_pep(res_j)%cnum3
                    if(res_j==(res1-1).and.group_pep(res1)%atype2(atom_i)=="CB".and.group_pep(res_j)%atype3(atom_j)=="C") goto 57
                    if((group_pep(res1)%gtype=="PRO".or.group_pep(res1)%gtype=="NPRO".or.group_pep(res1)%gtype=="CPRO").and.res_j==(res1-1)) then
                        if(group_pep(res1)%atype2(atom_i)=="CD") then
                            goto 57
                        elseif(group_pep(res1)%atype2(atom_i)=="HD2".or.group_pep(res1)%atype2(atom_i)=="HD3") then
                            if(group_pep(res_j)%atype3(atom_j)=="C") goto 57
                        endif
                    endif
                    call DIST_SQUARE(cur_r, group_pep(res_j)%coo3(:,atom_j), rij)
                    r_j = para_pep(res_j)%r3(atom_j)
                    if(rij<2.4025) then !2.4025 = 1.55^2
                        feedback=0
                        return
                    endif  
                57 continue
                enddo

                if (flag.eq.0 .or. res_j.ne.res2) then
                    do atom_j=1, group_pep(res_j)%cnum2
                        call DIST_SQUARE(cur_r, group_pep(res_j)%coo2(:,atom_j), rij)
                        r_j = para_pep(res_j)%r2(atom_j)
                        if(rij<2.4025) then !2.4025 = 1.55^2
                            feedback=0
                            return
                        endif  
                    enddo
                endif
            endif
        enddo

        !now check for overlaps with receptor 
        do atom_j=1, atom_num_rec
            r_j = r_rec(atom_j)
            r_ij2 = (r_j + r_i)**2
            call DIST_SQUARE(cur_r, mdcrd_rec(:,atom_j), rij)
            if(rij<2.4025) then !2.4025 = 1.55^2
                feedback=0
                return
            endif 
        enddo
    enddo

elseif (flag.eq.2 .or. flag.eq.3 .or. flag.eq.4) then
    do res_i=1, pep_res
        !go through group 1 atoms of residue
        do atom_i=1, group_pep(res_i)%cnum1
            cur_r = group_pep(res_i)%coo1(:,atom_i)
            r_i = para_pep(res_i)%r1(atom_i)

            !first check for overlaps with other peptide residues (only if flag is 2)
            if (flag.eq.2) then
                do res_j=res_i+1, pep_res 
                    do atom_j=1, group_pep(res_j)%cnum2
                        call DIST_SQUARE(cur_r, group_pep(res_j)%coo2(:,atom_j), rij)
                        r_j = para_pep(res_j)%r2(atom_j)
                        if(rij<2.4025) then !2.4025 = 1.55^2
                            feedback=0
                            return
                        endif  
                    enddo

                    do i=1, helix_num
                        if(res_i.ge.helix_start(i).and.res_i.le.helix_end(i).and.res_j.ge.helix_start(i).and.res_j.le.helix_end(i)) goto 97
                    enddo

                    if (res_j .ne. res_i+1) then
                        do atom_j=1, group_pep(res_j)%cnum1
                            call DIST_SQUARE(cur_r, group_pep(res_j)%coo1(:,atom_j), rij)
                            r_j = para_pep(res_j)%r1(atom_j)
                            if(rij<2.4025) then !2.4025 = 1.55^2
                                feedback=0
                                return
                            endif  
                        enddo
                    endif

                    do atom_j=1, group_pep(res_j)%cnum3
                        call DIST_SQUARE(cur_r, group_pep(res_j)%coo3(:,atom_j), rij)
                        r_j = para_pep(res_j)%r3(atom_j)
                        if(rij<2.4025) then !2.4025 = 1.55^2
                            feedback=0
                            return
                        endif  
                    enddo
                97 continue
                enddo
            endif

            !now check for overlaps with receptor 
            do atom_j=1, atom_num_rec
                r_j = r_rec(atom_j)
                r_ij2 = (r_j + r_i)**2
                call DIST_SQUARE(cur_r, mdcrd_rec(:,atom_j), rij)
                if(rij<2.4025) then !2.4025 = 1.55^2
                    feedback=0
                    return
                endif 
            enddo
        enddo

        !now move onto sidechain of residue i
        if (flag.ne.4) then
            do atom_i=1, group_pep(res_i)%cnum2
                r_i = para_pep(res_i)%r2(atom_i)
                cur_r = group_pep(res_i)%coo2(:,atom_i)

                !first check for overlaps with peptide (only if flag is 2)
                if (flag.eq.2) then
                    do res_j=res_i+1, pep_res
                        do atom_j=1, group_pep(res_j)%cnum1
                            if(res_j==(res_i+1).and.group_pep(res_i)%atype2(atom_i)=="CB".and.group_pep(res_j)%atype1(atom_j)=="N") goto 100
                            call DIST_SQUARE(cur_r, group_pep(res_j)%coo1(:,atom_j), rij)
                            r_j = para_pep(res_j)%r1(atom_j)
                            if(rij<2.4025) then !2.4025 = 1.55^2
                                feedback=0
                                return
                            endif  
                        100 continue
                        enddo

                        do atom_j=1, group_pep(res_j)%cnum2
                            call DIST_SQUARE(cur_r, group_pep(res_j)%coo2(:,atom_j), rij)
                            r_j = para_pep(res_j)%r2(atom_j)
                            if(rij<2.4025) then !2.4025 = 1.55^2
                                feedback=0
                                return
                            endif  
                        enddo

                        do atom_j=1, group_pep(res_j)%cnum3
                            call DIST_SQUARE(cur_r, group_pep(res_j)%coo3(:,atom_j), rij)
                            r_j = para_pep(res_j)%r3(atom_j)
                            if(rij<2.4025) then !2.4025 = 1.55^2
                                feedback=0
                                return
                            endif  
                        enddo
                    enddo
                endif

                !now check for overlaps with receptor 
                do atom_j=1, atom_num_rec
                    r_j = r_rec(atom_j)
                    r_ij2 = (r_j + r_i)**2
                    call DIST_SQUARE(cur_r, mdcrd_rec(:,atom_j), rij)
                    if(rij<2.4025) then !2.4025 = 1.55^2
                        feedback=0
                        return
                    endif 
                enddo
            enddo
        endif

        !now move onto carbonyl group of residue i
        do atom_i=1, group_pep(res_i)%cnum3
            r_i = para_pep(res_i)%r3(atom_i)
            cur_r = group_pep(res_i)%coo3(:,atom_i)

            !check for overlaps with peptide 
            if (flag.eq.2) then
                do res_j=res_i+1, pep_res
                    do atom_j=1, group_pep(res_j)%cnum2
                        if(res_j==(res_i+1)) goto 110
                        call DIST_SQUARE(cur_r, group_pep(res_j)%coo2(:,atom_j), rij)
                        r_j = para_pep(res_j)%r2(atom_j)
                        if(rij<2.4025) then !2.4025 = 1.55^2
                            feedback=0
                            return
                        endif  
                    110 continue
                    enddo

                    do i=1, helix_num
                        if(res_i.ge.helix_start(i).and.res_i.le.helix_end(i).and.res_j.ge.helix_start(i).and.res_j.le.helix_end(i)) goto 120
                    enddo

                    do atom_j=1, group_pep(res_j)%cnum1
                        if(res_j==(res_i+1)) goto 105
                        call DIST_SQUARE(cur_r, group_pep(res_j)%coo1(:,atom_j), rij)
                        r_j = para_pep(res_j)%r1(atom_j)
                        if(rij<2.4025) then !2.4025 = 1.55^2
                            feedback=0
                            return
                        endif  
                    105  continue
                    enddo
                    
                    do atom_j=1, group_pep(res_j)%cnum3
                        if(res_j==(res_i+1)) goto 115
                        call DIST_SQUARE(cur_r, group_pep(res_j)%coo3(:,atom_j), rij)
                        r_j = para_pep(res_j)%r3(atom_j)
                        if(rij<2.4025) then !2.4025 = 1.55^2
                            feedback=0
                            return
                        endif  
                    115  continue
                    enddo
                120 continue
                enddo
            endif

            !check for overlaps with receptor 
            do atom_j=1, atom_num_rec
                r_j = r_rec(atom_j)
                r_ij2 = (r_j + r_i)**2
                call DIST_SQUARE(cur_r, mdcrd_rec(:,atom_j), rij)
                if(rij<2.4025) then !2.4025 = 1.55^2
                    feedback=0
                    return
                endif 
            enddo
        enddo
    enddo
endif

return
end subroutine check_overlap

subroutine check_backbone_overlap(group_pep, para_pep, feedback)
!this subroutine looks for steric clashes between peptide backbone with either itself or the receptor. Feedback is 0 if no clashes, 1 if there is a clash
implicit none
integer                 :: feedback
integer                 :: i, j, res_i, res_j
real                    :: rij, r_i, r_j, r_ij2, cur_r(3)
type(groupdetails)      :: group_pep(pep_res)
type(energyparameters)  :: para_pep(pep_res)

!update peptide info
call load_peptide_info(group_pep, para_pep)

feedback=1
do res_i=1, pep_res
    do i=1, group_pep(res_i)%cnum1
        r_i = para_pep(res_i)%r1(i)
        cur_r = group_pep(res_i)%coo1(1:3,i)
        
        !first check clashes with other peptide residues
        do res_j=res_i+2, pep_res !skip two residues ahead when looking for overlaps (backbone atoms for adjacent residues will always be within cutoff distance)
            do j=1, helix_num
                if(res_i.ge.helix_start(j).and.res_i.le.helix_end(j).and.res_j.ge.helix_start(j).and.res_j.le.helix_end(j)) goto 20
            enddo

            do j=1, group_pep(res_j)%cnum1
                r_j = para_pep(res_j)%r1(j)
                r_ij2 = (r_j + r_i)**2
                call DIST_SQUARE(cur_r, group_pep(res_j)%coo1(:,j), rij)
                if (rij*min_rij2_ratio < r_ij2) then
                    feedback=0
                    return
                endif
            enddo

            do j=1, group_pep(res_j)%cnum3
                r_j = para_pep(res_j)%r3(j)
                r_ij2 = (r_j + r_i)**2
                call DIST_SQUARE(cur_r, group_pep(res_j)%coo3(:,j), rij)
                if (rij*min_rij2_ratio < r_ij2) then
                    feedback=0
                    return
                endif
            enddo

20      continue
        enddo

        !now check for clashes with the receptor
        do j=1, atom_num_rec
            r_j = r_rec(j)
            r_ij2 = (r_j + r_i)**2
            call DIST_SQUARE(cur_r, mdcrd_rec(:,j), rij)
            if (rij*min_rij2_ratio < r_ij2) then
                feedback=0
                return
            endif
        enddo
    enddo

    do i=1, group_pep(res_i)%cnum3
        r_i = para_pep(res_i)%r3(i)
        cur_r = group_pep(res_i)%coo3(:,i)

        !first check clashes with other peptide residues
        do res_j=res_i+2, pep_res
            do j=1, helix_num
                if(res_i.ge.helix_start(j).and.res_i.le.helix_end(j).and.res_j.ge.helix_start(j).and.res_j.le.helix_end(j)) goto 30
            enddo

            do j=1, group_pep(res_j)%cnum1
                r_j = para_pep(res_j)%r1(j)
                r_ij2 = (r_j + r_i)**2
                call DIST_SQUARE(cur_r, group_pep(res_j)%coo1(:,j), rij)
                if (rij*min_rij2_ratio < r_ij2) then
                    feedback=0
                    return
                endif
            enddo

            do j=1, group_pep(res_j)%cnum3
                r_j = para_pep(res_j)%r3(j)
                r_ij2 = (r_j + r_i)**2
                call DIST_SQUARE(cur_r, group_pep(res_j)%coo3(:,j), rij)
                if (rij*min_rij2_ratio < r_ij2) then
                    feedback=0
                    return
                endif
            enddo

30      continue
        enddo

        !now check for clashes with the receptor
        do j=1, atom_num_rec
            r_j = r_rec(j)
            r_ij2 = (r_j + r_i)**2
            call DIST_SQUARE(cur_r, mdcrd_rec(:,j), rij)
            if (rij*min_rij2_ratio < r_ij2) then
                feedback=0
                return
            endif
        enddo
    enddo
enddo


return
end subroutine check_backbone_overlap

! ~~~~~~~~ SUBROUTINES FOR CONVERTING DATA FROM type(groupdetails) TO ARRAY FORMAT TO SIMPLIFY ENERGY CALCULATIONS ~~~~~~~~ 

subroutine load_res_params_to_array(group, group_para, flag, natom, res_i)
implicit none
integer                         :: natom, atom_offset
integer                         :: res_i, j, flag
type(groupdetails)              :: group(:)
type(energyparameters)          :: group_para(:)

if (flag.eq.1) then !loading parameters for peptide 
    natom = 0
    if (res_i.eq.1) then
        atom_offset = 0
    else
        atom_offset = res_ends(res_i-1)
    endif   
    res_params_flags(res_i) = 0
    do j=1, group(res_i)%cnum1
        natom=natom+1
        epsion_pep(natom, res_i)=group_para(res_i)%epsion1(j)
        r_pep(natom, res_i)=group_para(res_i)%r1(j)
        charge_pep(natom, res_i)=group_para(res_i)%charge1(j)
        rborn_pep(natom, res_i)=group_para(res_i)%rborn1(j)
        fs_pep(natom, res_i)=group_para(res_i)%fs1(j)
        dielecons_pep(natom, res_i)=group_para(res_i)%dielecons1(j)
        atomid_pep(natom, res_i)=atom_offset+group_para(res_i)%atomid1(j)
    enddo

    do j=1, group(res_i)%cnum2
        natom=natom+1
        epsion_pep(natom, res_i)=group_para(res_i)%epsion2(j)
        r_pep(natom, res_i)=group_para(res_i)%r2(j)
        charge_pep(natom, res_i)=group_para(res_i)%charge2(j)
        rborn_pep(natom, res_i)=group_para(res_i)%rborn2(j)
        fs_pep(natom, res_i)=group_para(res_i)%fs2(j)
        dielecons_pep(natom, res_i)=group_para(res_i)%dielecons2(j)
        atomid_pep(natom, res_i)=atom_offset+group_para(res_i)%atomid2(j)
    enddo

    do j=1, group(res_i)%cnum3
        natom=natom+1
        epsion_pep(natom, res_i)=group_para(res_i)%epsion3(j)
        r_pep(natom, res_i)=group_para(res_i)%r3(j)
        charge_pep(natom, res_i)=group_para(res_i)%charge3(j)
        rborn_pep(natom, res_i)=group_para(res_i)%rborn3(j)
        fs_pep(natom, res_i)=group_para(res_i)%fs3(j)
        dielecons_pep(natom, res_i)=group_para(res_i)%dielecons3(j)
        atomid_pep(natom, res_i)=atom_offset+group_para(res_i)%atomid3(j)
    enddo
    
else !loading parameters receptor
    atom_offset = natom
    do j=1, group(res_i)%cnum1 
        natom=natom+1
        epsion_rec(natom)=group_para(res_i)%epsion1(j)
        r_rec(natom)=group_para(res_i)%r1(j)
        charge_rec(natom)=group_para(res_i)%charge1(j)
        rborn_rec(natom)=group_para(res_i)%rborn1(j)
        fs_rec(natom)=group_para(res_i)%fs1(j)
        dielecons_rec(natom)=group_para(res_i)%dielecons1(j)
        !atomid not needed for receptor, don't need to worry about atom bonding
    enddo

    do j=1, group(res_i)%cnum2
        natom=natom+1
        epsion_rec(natom)=group_para(res_i)%epsion2(j)
        r_rec(natom)=group_para(res_i)%r2(j)
        charge_rec(natom)=group_para(res_i)%charge2(j)
        rborn_rec(natom)=group_para(res_i)%rborn2(j)
        fs_rec(natom)=group_para(res_i)%fs2(j)
        dielecons_rec(natom)=group_para(res_i)%dielecons2(j)
        !atomid not needed for receptor, don't need to worry about atom bonding
    enddo

    do j=1, group(res_i)%cnum3
        natom=natom+1
        epsion_rec(natom)=group_para(res_i)%epsion3(j)
        r_rec(natom)=group_para(res_i)%r3(j)
        charge_rec(natom)=group_para(res_i)%charge3(j)
        rborn_rec(natom)=group_para(res_i)%rborn3(j)
        fs_rec(natom)=group_para(res_i)%fs3(j)
        dielecons_rec(natom)=group_para(res_i)%dielecons3(j)
        !atomid not needed for receptor, don't need to worry about atom bonding
    enddo
endif

end subroutine load_res_params_to_array

subroutine load_params_to_array(group, group_para, flag)
implicit none
integer                         :: natom
integer                         :: res_i, flag
type(groupdetails)              :: group(:)
type(energyparameters)          :: group_para(:)

natom=0
if (flag.eq.1) then !loading parameters for peptide
    do res_i=1,pep_res
        call load_res_params_to_array(group, group_para, flag, natom, res_i)
    enddo
    atom_num_pep = natom
else !loading parameters for receptor
    do res_i=1,rec_res
        call load_res_params_to_array(group, group_para, flag, natom, res_i)
    enddo
endif

end subroutine load_params_to_array

subroutine load_coords_single(group, flag, natom, res_i)
implicit none
integer                         :: res_i, j, flag, natom
type(groupdetails)              :: group(:)

if (flag.eq.1) then !store coordinates for peptide
    natom = 0
    res_coords_flags(res_i) = 0
    do j=1, group(res_i)%cnum1  
        natom=natom+1
        mdcrd_pep(:,natom, res_i)=group(res_i)%coo1(:,j)
    enddo
    
    do j=1, group(res_i)%cnum2
        natom=natom+1
        mdcrd_pep(:,natom, res_i)=group(res_i)%coo2(:,j)
    enddo
    
    do j=1, group(res_i)%cnum3
        natom=natom+1
        mdcrd_pep(:,natom, res_i)=group(res_i)%coo3(:,j)
    enddo
else !load coordinates for the receptor
    do j=1, group(res_i)%cnum1  
        natom=natom+1
        mdcrd_rec(:,natom)=group(res_i)%coo1(:,j)
    enddo
    
    do j=1, group(res_i)%cnum2
        natom=natom+1
        mdcrd_rec(:,natom)=group(res_i)%coo2(:,j)
    enddo
    
    do j=1, group(res_i)%cnum3
        natom=natom+1
        mdcrd_rec(:,natom)=group(res_i)%coo3(:,j)
    enddo
endif

end subroutine load_coords_single

subroutine load_coords(group, flag)
implicit none
integer                         :: natom
integer                         :: res_i, flag
type(groupdetails)              :: group(:)

if (flag.eq.1) then !loading coordinates for peptide
    call load_res_cutoffs(group)
    atom_num_pep = res_ends(pep_res)
    do res_i=1, pep_res
        natom=0
        call load_coords_single(group,flag, natom, res_i)
    enddo
else !loading coordinates for receptor
    natom=0
    do res_i=1, rec_res
        call load_coords_single(group,flag, natom, res_i)
    enddo
endif

end subroutine load_coords

subroutine load_peptide_info(group_pep, para_pep)
implicit none
integer                         :: res_i, natom
type(groupdetails)              :: group_pep(pep_res)
type(energyparameters)          :: para_pep(pep_res)

!get starts/ends for whole peptide and sidechain of peptide residues
call load_res_cutoffs(group_pep)
atom_num_pep = res_ends(pep_res)
do res_i=1, pep_res
    if (res_coords_flags(res_i).eq.1) then 
        call load_coords_single(group_pep,1, natom, res_i)
        res_coords_flags(res_i) = 1
    endif
    if (res_params_flags(res_i).eq.1) then
        call load_res_params_to_array(group_pep,para_pep, 1, natom, res_i)
    endif
enddo

do res_i=1, pep_res
    if (res_coords_flags(res_i).eq.1) then 
        call calc_pairwise_distances(res_i)
        res_coords_flags(res_i) = 0
    endif
enddo

!form atom links for peptide
if (atom_links_flag.eq.1) then
    call atom_links(group_pep)
    atom_links_flag = 0
endif

end subroutine load_peptide_info

subroutine check_peptide_info_loaded(group, group_para, res_i)
!NOTE: this subroutine is only needed for debugging purposes 
implicit none
integer                         :: res_i, j
type(groupdetails)              :: group(:)
type(energyparameters)          :: group_para(:)

do j=1, group(res_i)%cnum1 
    if (group_para(res_i)%epsion1(j).eq.0 .or. group_para(res_i)%rborn1(j).eq.0) then
        write(*,*) "Parameter loading issue in group 1 of ", res_i
    endif
enddo

do j=1, group(res_i)%cnum2
    if (group_para(res_i)%epsion2(j).eq.0 .or. group_para(res_i)%rborn2(j).eq.0) then
        write(*,*) "Parameter loading issue in group 2 of ", res_i
    endif
enddo

do j=1, group(res_i)%cnum3
    if (group_para(res_i)%epsion3(j).eq.0 .or. group_para(res_i)%rborn3(j).eq.0) then
        write(*,*) "Parameter loading issue in group 3 of ", res_i
    endif
enddo

end subroutine check_peptide_info_loaded

subroutine calc_pairwise_distances(res_i)
!!NOTE: could optimize this if we knew which residue pairs require distance calculations, as the current method may calculate distances twice
implicit none
integer         :: res_i, atom_i, atom_j, res_j, i_index, j_index
real            :: rij, i_loc(3)

do atom_i=1, atoms_per_res(res_i)
    i_index = atom_i
    i_loc = mdcrd_pep(:,atom_i, res_i)

    do res_j = 1, pep_res
        do atom_j=1, atoms_per_res(res_j)
            j_index = atom_j

            !get intermolecular distance
            call DIST_SQUARE(i_loc, mdcrd_pep(:,atom_j, res_j), rij)
            if (rij.eq.0 .and. atom_i .ne. atom_j) then
                write(*,*) 'UH OH'
            endif
            rij_matrix_pep(j_index, i_index, res_j, res_i) = rij 
            rij_matrix_pep(i_index, j_index, res_i, res_j) = rij
        enddo
    enddo

    !get peptide-receptor distances
    do atom_j=1, atom_num_rec
        call DIST_SQUARE(i_loc, mdcrd_rec(:,atom_j), rij)
        rij_matrix_comp(atom_j, i_index, res_i) = rij 
    enddo
enddo
end subroutine calc_pairwise_distances

subroutine calc_pairwise_distances_iso_rec
implicit none
integer         :: i_index, j_index
real            :: i_loc(3), rij

do i_index=1, atom_num_rec
    i_loc = mdcrd_rec(:,i_index)
    do j_index=i_index+1, atom_num_rec
        !get intermolecular distances
        call DIST_SQUARE(i_loc, mdcrd_rec(:,j_index), rij)
        rij_matrix_rec(j_index, i_index) = rij 
        rij_matrix_rec(i_index, j_index) = rij
    enddo
enddo
end subroutine calc_pairwise_distances_iso_rec

subroutine atom_links(group_pep)
implicit none
integer              :: status, linkindex(4), anum, resnum, z
integer              :: linknum
integer              :: res_i, res_j, atom_i, atom_j, link_i, link_j, link_i_2, atom_i_ex, atom_i_ex2
type(groupdetails)   :: group_pep(:)

!this is a confusing subroutine that can be easily messed up; change at your own peril

!first read in the atom_links info for each residue in the peptide
do res_i=1, pep_res !only need to create atom_links for peptide (atom_links control whether van der Waals or Coloumbic interactions measured, and these are never calculated for receptor-receptor atom pairs)
    open(10, file=trim(lib_path)//'/Atomlink/'//trim(group_pep(res_i)%gtype), status="old")
    do while(.true.)
        read(10, 20, iostat=status) atom_i, linknum, (linkindex(z), z=1, linknum)
        if(status.ne.0) goto 30
        atom(atom_i, res_i)%linknum=linknum
        do link_i=1, linknum
            anum=linkindex(link_i) 
            if (anum.lt.0) then
                resnum = res_i-1
                anum = atoms_per_res(resnum) - group_pep(resnum)%cnum3 + 1 !index ensures the atom corresponds to the carboon in the carboxyl group of previous residue 
            elseif (anum.gt.atoms_per_res(res_i)) then
                resnum = res_i+1
                anum = 1
            else
                resnum = res_i
            endif
            atom(atom_i, res_i)%linkindex(:,link_i)=(/anum, resnum/)
        enddo
    enddo
30      continue
    close(10)
enddo
20  format(i6, i7, 4i3)

do res_i=1, pep_res !go through peptide residues
    do atom_i=1, atoms_per_res(res_i) !go through all atoms in the current peptide

        !find atoms that are only one bond away from current atom, and to numex (excluded list for VDW and ELE interactions)
        numex_pep(atom_i, res_i)=0
        do link_i=1, atom(atom_i, res_i)%linknum
            numex_pep(atom_i, res_i)=numex_pep(atom_i, res_i)+1
            inb_pep(:, numex_pep(atom_i, res_i), atom_i, res_i)=atom(atom_i, res_i)%linkindex(:, link_i)
        enddo

        !find atoms that are two bonds away from current atom, and to numex (excluded list for VDW and ELE interactions)
        do link_i=1, atom(atom_i, res_i)%linknum
            atom_j=atom(atom_i, res_i)%linkindex(1, link_i)
            res_j=atom(atom_i, res_i)%linkindex(2, link_i)
            do link_j=1, atom(atom_j, res_j)%linknum
                if(atom(atom_j, res_j)%linkindex(1, link_j).eq.atom_i .and. atom(atom_j, res_j)%linkindex(2, link_j).eq.res_i) goto 40 !we went back to atom_i, so don't bother evaluating its neighbors
                do link_i_2=1, atom(atom_i, res_i)%linknum !make sure this isn't an atom that both atom_i and atom_j are directly bonded to
                    if(atom(atom_j, res_j)%linkindex(1,link_j).eq.atom(atom_i, res_i)%linkindex(1,link_i_2) .and. &
                    atom(atom_j, res_j)%linkindex(2,link_j).eq.atom(atom_i, res_i)%linkindex(2,link_i_2)) goto 40
                enddo
                numex_pep(atom_i, res_i)=numex_pep(atom_i, res_i)+1
                inb_pep(:, numex_pep(atom_i, res_i), atom_i, res_i)=atom(atom_j, res_j)%linkindex(:, link_j)
                40 continue
            enddo
        enddo
    enddo
enddo

!find atoms that are three bond away from current atom, and to numex4 (1-4 list for VDW and ELE interactions)
do res_i=1, pep_res !go through peptide residues
    do atom_i=1, atoms_per_res(res_i) !go through all atoms in the current peptide
        numex4_pep(atom_i, res_i)=0
        do atom_i_ex=1, numex_pep(atom_i, res_i)
            atom_j=inb_pep(1, atom_i_ex, atom_i, res_i)
            res_j=inb_pep(2, atom_i_ex, atom_i, res_i)
            do link_j=1, atom(atom_j, res_j)%linknum
                if(atom(atom_j, res_j)%linkindex(1, link_j).eq.atom_i .and. atom(atom_j, res_j)%linkindex(2, link_j).eq.res_i) goto 50
                do atom_i_ex2=1, numex_pep(atom_i, res_i)
                    if(atom(atom_j, res_j)%linkindex(1,link_j).eq.inb_pep(1,atom_i_ex2, atom_i,res_i) .and. &
                    atom(atom_j, res_j)%linkindex(2,link_j).eq.inb_pep(2,atom_i_ex2, atom_i,res_i)) goto 50
                enddo
                numex4_pep(atom_i, res_i)=numex4_pep(atom_i, res_i)+1
                inb4_pep(:,numex4_pep(atom_i, res_i), atom_i, res_i)=atom(atom_j, res_j)%linkindex(:,link_j)
            50  continue
            enddo
        enddo
    enddo
enddo

return
end subroutine atom_links

subroutine res_atom_indices(group, res_i, res_i_start, res_i_end, res_i_sc_start, res_i_sc_end)
implicit none
integer                    :: res_i_start, res_i_end, res_i_sc_start, res_i_sc_end
integer                    :: natom, i, res_i
type(groupdetails)         :: group(:)

natom=0
do i=1, res_i-1
    natom = natom + group(i)%cnum1+group(i)%cnum2+group(i)%cnum3
enddo
res_i_start = natom+1
res_i_sc_start = res_i_start + group(res_i)%cnum1
res_i_sc_end = res_i_sc_start + group(res_i)%cnum2-1
res_i_end = res_i_sc_end + 1 + group(res_i)%cnum3

end subroutine res_atom_indices

subroutine update_rotamer_coords(aa_group, group, res_i)
implicit none
integer                           :: res_i, i
type(groupdetails)                :: group(:), aa_group

do i=1, group(res_i)%cnum2
    aa_group%coo2(:,i) = group(res_i)%coo2(:,i)
enddo

end subroutine update_rotamer_coords

! ~~~~~~~~  SUBROUTINES FOR MODIFYING THE PEPTIDE ~~~~~~~~~~~

subroutine sidechain_rotation(num_sc_angles, sc_groups, dihedrals, sc_coords, CA, group_pep, monitor, index, res_i)
implicit none       

integer                         :: num_sc_angles, sc_groups(6), monitor(6), i, j, k, res_i
real                            :: dihedrals(:), sin_angle, cos_angle, CA(3), m(3,3), rotaxis(3)
type(conformer4sidechain)       :: sc_coords(6)
type(groupdetails)              :: group_pep(:)
type(index4sidechain)           :: index(60)

do i=1, num_sc_angles
    cos_angle=cosd(dihedrals(i)); sin_angle=sind(dihedrals(i))
    if(i==1) then
        rotaxis=sc_coords(i)%member(:,monitor(i))-CA
    else
        rotaxis=sc_coords(i)%member(:,monitor(i))-sc_coords(i-1)%member(:,monitor(i-1))
    endif

    !normalize the rotation axis
    call normalize_vector(rotaxis)
    call axisrotation(rotaxis, cos_angle, sin_angle, m)

    do j=(i+1), (num_sc_angles+1)
        do k=1, sc_groups(j)
            sc_coords(j)%member(:,k)=matmul(m,sc_coords(j)%member(:,k)-sc_coords(i)%member(:,monitor(i)))+sc_coords(i)%member(:,monitor(i))
        enddo
    enddo
enddo

do j=1, group_pep(res_i)%cnum2
    group_pep(res_i)%coo2(:,j)=sc_coords(index(j)%class_No)%member(:,index(j)%member_No)
enddo
!res_coords_flags(res_i)=1 !! As this routine is called when creating all possible rotamers for an amino acid, don't want to always set this flag to 1

end subroutine sidechain_rotation

subroutine sidechain_rotation_4_gradient(num_sc_angles, sc_angle, sc_groups, theta, sc_coords, CA, group_pep, monitor, index, res_i)
implicit none       
integer                         :: num_sc_angles, sc_angle, sc_groups(6), monitor(6), j, k, res_i
real                            :: theta, cos_angle, sin_angle, CA(3), rotaxis(3), m(3,3)
type(conformer4sidechain)       :: sc_coords(6)
type(index4sidechain)           :: index(60)
type(groupdetails)              :: group_pep(:)

!first get rotation axis
if(sc_angle==1) then !special case since one reference point is alpha carbon
    rotaxis(:)=sc_coords(sc_angle)%member(:,monitor(sc_angle))-CA
else !more general case where both atoms are stored in "monitor"
    rotaxis(:)=sc_coords(sc_angle)%member(:,monitor(sc_angle))-sc_coords(sc_angle-1)%member(:,monitor(sc_angle-1))
endif

!normalize the rotation axis
call normalize_vector(rotaxis)

cos_angle=cosd(theta); sin_angle=sind(theta)
call axisrotation(rotaxis, cos_angle, sin_angle, m) !get matrix that corresponds to rotation about rotation axis by delta_chi

!rotate all atoms affected by the rotation (i.e. all atoms farther away from peptide backbone)
do j=(sc_angle+1), (num_sc_angles+1)
    do k=1, sc_groups(j)
        sc_coords(j)%member(:,k)=matmul(m, sc_coords(j)%member(:,k)-sc_coords(sc_angle)%member(:,monitor(sc_angle)))+sc_coords(sc_angle)%member(:,monitor(sc_angle)) 
    enddo
enddo

do j=1, group_pep(res_i)%cnum2
    group_pep(res_i)%coo2(:,j)=sc_coords(index(j)%class_No)%member(:,index(j)%member_No) !put atom positions into group_pep
enddo
! res_coords_flags(res_i) = 1 !Just to avoid confusion, also commenting this out so it matches the "sidechain_rotation" subroutine

end subroutine sidechain_rotation_4_gradient

subroutine position_peptide(group_pep, coords, moments)
implicit none

real                        :: coords(6), delta_z
real, parameter             :: PI = 3.141592653589793238462643383, abserr = 0.00001
real                        :: rot_m(3,3), obj_axes(3,3), shift(3), r, moments(3)
integer                     :: i
type(groupdetails)          :: group_pep(pep_res)

res_coords_flags = 1

!!! STEP ONE: get random orientation and location of peptide over polymer surface

!calculate peptide's center of mass
call calc_com(group_pep, pep_com, pep_res)

!get matrix corresponding to three random rotations about x, y, then z axis
rot_m= reshape((/1,0,0, &
        0,1,0, &
        0,0,1/), shape(rot_m))
do i=1,3
    call random_rotation_matrix(i, rot_m)
enddo

!rotate the peptide
call rotate_peptide(group_pep, rot_m, pep_com)

!calculate vector to shift peptide to system origin
shift(1:2) = -pep_com(1:2)
shift(3) = rec_max_z - pep_com(3) !note this places the peptide directly on the surface. The extra shift above the polymer surface to z_min is done in the do loop below

!add a random additional translation to the "shift" vector
do i=1,3
    call RANDOM_NUMBER(r)
    coords(i) = r
    shift(i) = shift(i) + limits(1,i) + r*(limits(2,i)-limits(1,i))
enddo

!determine if additional offset in z-direction needed to avoid steric clash
call min_peptide_z(group_pep)
delta_z = (pep_min_z + shift(3)) - (rec_max_z + z_min)  !if delta_z is less than or equal to 0, then the distance between peptide and receptor is below the allowed limit and an extra shift is needed!
if (delta_z .lt. 0) then
    shift(3) = shift(3) - delta_z
    coords(3) = coords(3) - delta_z/(limits(2,3)-limits(1,3))
endif 

!translate peptide by the shift vector
call translate_group(group_pep, shift, pep_res)
pep_com = pep_com+shift

!!! STEP TWO: Get coordinates of peptide in terms of (x,y,z) location and Euler angles
!!! NOTE: I use radius of gyration axis and x,y,z axis of system to define the Euler angles
call calc_Euler_angles(group_pep, coords(4:6), obj_axes, moments)

return
end subroutine position_peptide

subroutine reposition_peptide(group_pep, phis, psis, loc, ori, moments)
implicit none
integer                         :: res_i, cutoff
real                            :: loc(3), ori(3), moments(3)
real                            :: phis(pep_res), psis(pep_res), phis_init(pep_res), psis_init(pep_res)
real                            :: zshift1, zshift2
real                            :: shift(3), obj_axes(3,3)
type(groupdetails)              :: group_pep(:)

!     .. Intrinsic Functions ..
INTRINSIC                       :: INT, ABS, SQRT

!debug variables
real                            :: angle_cur(3)

res_coords_flags = 1

!!STEP ONE: put the desired dihedrals into the peptide
!calculate the current peptide dihedrals
call calc_backbone_dihedrals(group_pep, phis_init, psis_init)

!insert the target phi and psis into the peptide
cutoff = pep_res/2
do res_i=1, pep_res
    call insert_dihedral(group_pep, res_i, phis(res_i), psis(res_i), phis_init(res_i), psis_init(res_i), cutoff)
enddo

!confirm the dihedrals are correct, if debugging
if (debug_flag.eq.1) call calc_backbone_dihedrals(group_pep, phis_init, psis_init)

!!STEP TWO: put the peptide in the desired orientation 
!now rotate peptide so Euler angles match those in input (following Euler angle definitions on wikipedia page here: https://en.wikipedia.org/wiki/Euler_angles)
call align_euler_angles(group_pep, obj_axes, ori)

!if debugging, then verify the peptide's Euler angles now match the target values
if (debug_flag.eq.1) then
    write (*,*) "***Checking Euler angle rotation correct***"
    call calc_Euler_angles(group_pep, angle_cur, obj_axes, moments)
    if (abs(angle_cur(1)-ori(1)) > 0.1 .or. abs(angle_cur(2)-ori(2)) > 0.1 .or. abs(angle_cur(3)-ori(3)) > 0.1) then
        write (*,*) "Rotation to target Euler angles not done properly!"
    else
        write (*,*) "Rotation to target Euler angles successful!"
    endif
endif

!!STEP THREE: translate peptide to the desired position
shift(1) = -pep_com(1) + limits(1,1) + ranges(1)*loc(1)
shift(2) = -pep_com(2) + limits(1,2) + ranges(2)*loc(2)

call min_peptide_z_backbone(group_pep)
zshift1 = (rec_max_z - pep_com(3)) + limits(1,3) + ranges(3)*loc(3)
zshift2 = rec_max_z + limits(1,3) - (pep_min_z + zshift1)
if (zshift2.gt.0) zshift1 = zshift1 + zshift2
shift(3) = zshift1
call translate_group(group_pep, shift, pep_res)

return
end subroutine reposition_peptide

subroutine reposition_peptide_gridsearch(group_pep, group_rec, loc, ori)   !, phis, psis, ori, moments)
implicit none
!integer                         :: cutoff, res_i 
!real                            :: phis_init(pep_res), psis_init(pep_res)
real                            :: shift(3), obj_axes(3,3), loc(3), ori(3)
type(groupdetails)              :: group_pep(:), group_rec(:)

!     .. Intrinsic Functions ..
INTRINSIC                       :: INT, ABS, SQRT

!debug variables
real                            :: angle_cur(3), moments(3)

res_coords_flags = 1

!!!STEP ONE: put the desired dihedrals into the peptide, 
!!calculate the current peptide dihedrals
!!call calc_backbone_dihedrals(group_pep, phis_init, psis_init)
!
!!insert the target phi and psis into the peptide
!cutoff = pep_res/2
!do res_i=1, pep_res
!    if (phis(res_i).gt.-200 .and. psis(res_i).gt.-200) then
!        call insert_dihedral(group_pep, res_i, phis(res_i), psis(res_i), phis_init(res_i), psis_init(res_i), cutoff)
!    endif
!enddo
!
!!confirm the dihedrals are correct, if debugging
!if (debug_flag.eq.1) call calc_backbone_dihedrals(group_pep, phis_init, psis_init)

!!STEP TWO: put the peptide in the desired orientation, if an orientation is specified
! Euler angle definitions follow those on wikipedia page here: https://en.wikipedia.org/wiki/Euler_angles)
if (alpha.ge.-100 .and. beta.ge.-100 .and. gamma.ge.-100) then
    call align_euler_angles(group_pep, obj_axes, ori)

    !if debugging, then verify the peptide's Euler angles now match the target values
    if (debug_flag.eq.1) then
        write (*,*) "***Checking Euler angle rotation correct***"
        call calc_Euler_angles(group_pep, angle_cur, obj_axes, moments)
        if (abs(angle_cur(1)-ori(1)) > 0.1 .or. abs(angle_cur(2)-ori(2)) > 0.1 .or. abs(angle_cur(3)-ori(3)) > 0.1) then
            write (*,*) "Rotation to target Euler angles not done properly!"
        else
            write (*,*) "Rotation to target Euler angles successful!"
        endif
    endif
endif

!!STEP THREE: translate peptide to the desired position
if (z_target.eq.-100) then
    shift(3) = 0 
else 
    call max_receptor_z(group_rec)
    call calc_com(group_pep, pep_com, pep_res)
    shift(3) = -pep_com(3) + rec_max_z  + loc(3)
endif

if (x_target.eq.-100) then
    shift(1) = 0
else
    shift(1) = loc(1)
endif

if (y_target.eq.-100) then
    shift(2) = 0
else
    shift(2) = loc(2)
endif

call translate_group(group_pep, shift, pep_res)

if (debug_flag.eq.1) call calc_com(group_pep, pep_com, pep_res)

return
end subroutine reposition_peptide_gridsearch

subroutine align_euler_angles(group_pep, obj_axes, ori)
implicit none
real                            :: rot_m(3,3), angles_cur(3), ori(3), obj_axes(3,3)
real                            :: moments(3)
type(groupdetails)              :: group_pep(:)

INTRINSIC       :: TRANSPOSE, MATMUL

!debug variables
!real                            :: z_axis(3) = (/0.,0.,1./), x_axis(3) = (/1.,0.,0./),y_axis(3) = (/0.,1.,0./), alt_m(3,3)

!get decomposition of moment of inertia tensor
call decompose_mom_tensor(group_pep, obj_axes, moments)

!if debugging, do an initial rotation to align peptide axes with system axes
if (debug_flag .eq.1) then
    rot_m = TRANSPOSE(obj_axes)
    call rotate_peptide(group_pep, rot_m, pep_com)
    call calc_Euler_angles(group_pep, angles_cur, obj_axes, moments)
endif

!calculate rotation matrix to align Euler angles
call Euler_Rotation_Matrix(ori, rot_m)

!do the rotation
if (debug_flag.eq.1) then
    call rotate_peptide(group_pep, rot_m, pep_com)
    !call calc_Euler_angles(group_pep, angles_cur, obj_axes, moments)
else
    rot_m = MATMUL(rot_m, TRANSPOSE(obj_axes)) 
    call rotate_peptide(group_pep, rot_m, pep_com)
endif

end subroutine align_euler_angles

subroutine insert_dihedral(group_pep, res, phi, psi, phi_init, psi_init, cutoff)
implicit none
integer                     :: res, cutoff
real                        :: phi, psi, phi_init, psi_init, delta_phi, delta_psi
type(groupdetails)          :: group_pep(pep_res)

!debug variables
real                        :: phis_new(pep_res), psis_new(pep_res)

if (debug_flag.eq.1) then
    call calc_backbone_dihedrals(group_pep, phis_new, psis_new)
endif

delta_phi = phi - phi_init
delta_psi = psi - psi_init
if (res .lt. cutoff) then
    call backbone_rotation_Nterm(group_pep, res, delta_phi, delta_psi)
else
    call backbone_rotation_Cterm(group_pep, res, delta_phi, delta_psi)
endif

if (debug_flag.eq.1) then
    call calc_backbone_dihedrals(group_pep, phis_new, psis_new)
endif

end subroutine insert_dihedral

subroutine backbone_rotation_Cterm(group_pep, res, delta_phi, delta_psi)
implicit none
integer                             :: res, j, k, l, temp_num
real                                :: N(3), CA(3), C(3)
real                                :: rotaxis(3), m(3,3)
real                                :: delta_phi, delta_psi
real                                :: cos_angle, sin_angle
type(groupdetails)                  :: group_pep(:)

res_coords_flags(res:pep_res) = 1 !tell system to reload peptide coordinates into array format prior to calculating energies
!first rotate by phi
cos_angle=COS(deg_2_rad*delta_phi)
sin_angle=SIN(deg_2_rad*delta_phi)

!get N and CA positions
do k=1, group_pep(res)%cnum1
    if(group_pep(res)%atype1(k)=="N") then
        N=group_pep(res)%coo1(:,k)
    elseif(group_pep(res)%atype1(k)=="CA") then
        CA=group_pep(res)%coo1(:,k)
    endif
enddo

!get rotation matrix about the CA-N bond (the rotation axis)
rotaxis=N-CA    
call normalize_vector(rotaxis)
call axisrotation(rotaxis, cos_angle, sin_angle, m)

!move all atoms to reference frame where N is at the origin
temp_num=0
do j=1, group_pep(res)%cnum1
    if(group_pep(res)%atype1(j)=="HA".or.group_pep(res)%atype1(j)=="HA2" &
    .or.group_pep(res)%atype1(j)=="HA3") then
        group_pep(res)%coo1(:,j)=matmul(m,group_pep(res)%coo2(:,j) - N) + N
    endif
enddo

do j=1, group_pep(res)%cnum2
    group_pep(res)%coo2(:,j)=matmul(m,group_pep(res)%coo2(:,j) - N) + N
enddo
do j=1, group_pep(res)%cnum3
    group_pep(res)%coo3(:,j)=matmul(m,group_pep(res)%coo3(:,j) - N) + N
enddo

!now move all atoms for residues up to the C-terminus
do j=res+1, pep_res
    !move atoms to reference frame where N is at origin
    do l=1, group_pep(j)%cnum1
        group_pep(j)%coo1(:,l)=matmul(m,group_pep(j)%coo1(:,l)-N)+N
    enddo
    do l=1, group_pep(j)%cnum2
        group_pep(j)%coo2(:,l)=matmul(m,group_pep(j)%coo2(:,l)-N)+N
    enddo
    do l=1, group_pep(j)%cnum3
        group_pep(j)%coo3(:,l)=matmul(m,group_pep(j)%coo3(:,l)-N)+N
    enddo
enddo

!now repeat for the psi angle
!exit if we are at the C-terminus (no psi defined here)
if (res .eq. pep_res) return

!get sine and cosine values of delta_psi
cos_angle=COS(deg_2_rad*delta_psi)
sin_angle=SIN(deg_2_rad*delta_psi)

!get location of C coordinate
do k=1, group_pep(res)%cnum3
    if(group_pep(res)%atype3(k)=="C") then
        C=group_pep(res)%coo3(:,k)
    endif
enddo

!get rotation matrix about C-CA bond (the axis of rotation)
rotaxis=CA-C
call normalize_vector(rotaxis)
call axisrotation(rotaxis, cos_angle, sin_angle, m)

!perform rotation for group3 atoms in current residue
do j=1, group_pep(res)%cnum3
    group_pep(res)%coo3(:,j)=matmul(m,group_pep(res)%coo3(:,j)-CA)+CA
enddo

!do rotation for all residues, moving towards C-terminus
do j=res+1, pep_res
    !move atoms to reference frame where CA is at origin
    do l=1, group_pep(j)%cnum1
        group_pep(j)%coo1(:,l)=matmul(m,group_pep(j)%coo1(:,l)-CA)+CA
    enddo
    do l=1, group_pep(j)%cnum2
        group_pep(j)%coo2(:,l)=matmul(m,group_pep(j)%coo2(:,l)-CA)+CA
    enddo
    do l=1, group_pep(j)%cnum3
        group_pep(j)%coo3(:,l)=matmul(m,group_pep(j)%coo3(:,l)-CA)+CA
    enddo
enddo

return
end subroutine backbone_rotation_Cterm

subroutine backbone_rotation_Nterm(group_pep, res, delta_phi, delta_psi)
implicit none
integer                 :: res, j, k, l, temp_num
real                    :: N(3), CA(3), C(3)
real                    :: rotaxis(3), m(3,3)
real                    :: delta_phi, delta_psi
real                    :: cos_angle, sin_angle
type(groupdetails)      :: group_pep(pep_res)

res_coords_flags(1:res) = 1 !tell system to reload peptide coordinates into array format prior to calculating energies

!get cosine and sine values for delta_psi
cos_angle=COS(deg_2_rad*delta_psi) 
sin_angle=SIN(deg_2_rad*delta_psi)

!get C and CA positions, which is axis for doing psi rotation
do k=1, group_pep(res)%cnum3
    if(group_pep(res)%atype3(k)=="C") then
        C=group_pep(res)%coo3(:,k)
        exit
    endif
enddo
do k=1, group_pep(res)%cnum1
    if(group_pep(res)%atype1(k)=="CA") then
        CA=group_pep(res)%coo1(:,k)
        exit
    endif
enddo

!get rotation rotation axis about CA-C bond
rotaxis = C - CA
call normalize_vector(rotaxis)
call axisrotation(rotaxis, cos_angle, sin_angle, m)

!rotate atoms in current residue
!Don't need to do this for group 3 atoms, since they aren't being moved by this rotation
do j=1, group_pep(res)%cnum2
    group_pep(res)%coo2(:,j)=matmul(m,group_pep(res)%coo2(:,j)-C)+C
enddo
do j=1, group_pep(res)%cnum1
    group_pep(res)%coo1(:,j)=matmul(m,group_pep(res)%coo1(:,j)-C)+C
enddo

!repeat the rotation procedure for all residues going to N-terminus. Note that we need to do this for group 3 atoms now, since they WILL be rotated
do j=res-1, 1, -1
    do l=1, group_pep(j)%cnum3
        group_pep(j)%coo3(:,l)=matmul(m,group_pep(j)%coo3(:,l)-C)+C
    enddo
    do l=1, group_pep(j)%cnum2
        group_pep(j)%coo2(:,l)=matmul(m,group_pep(j)%coo2(:,l)-C)+C
    enddo
    do l=1, group_pep(j)%cnum1
        group_pep(j)%coo1(:,l)=matmul(m,group_pep(j)%coo1(:,l)-C)+C
    enddo
enddo

!now do the rotation for the phi change, if not at the N-terminus
if (res.eq.1) return 
cos_angle=COS(deg_2_rad*delta_phi)
sin_angle=SIN(deg_2_rad*delta_phi)

!get the location of the N atom
do k=1, group_pep(res)%cnum1
    if(group_pep(res)%atype1(k)=="N") then
        N = group_pep(res)%coo1(:,k)
        exit
    endif
enddo

!get the rotation axis about the N-CA bond
rotaxis = CA - N 
call normalize_vector(rotaxis)
call axisrotation(rotaxis, cos_angle, sin_angle, m)

!move group1 atoms on current residue to frame where CA carbon is at origin
temp_num=0
do j=1, group_pep(res)%cnum1
    if(group_pep(res)%atype1(j)=="N".or.group_pep(res)%atype1(j)=="H".or.group_pep(res)%atype1(j)=="H1".or. &
    group_pep(res)%atype1(j)=="H2".or.group_pep(res)%atype1(j)=="H3") then
        group_pep(res)%coo1(:,j) = matmul(m,group_pep(res)%coo1(:,j)-CA)+CA
    endif
enddo

!now repeat rotation for all atoms until N-terminus is reached
do j=res-1, 1, -1
    do l=1, group_pep(j)%cnum3
        group_pep(j)%coo3(:,l)=matmul(m,group_pep(j)%coo3(:,l)-CA)+CA
    enddo
    do l=1, group_pep(j)%cnum2
        group_pep(j)%coo2(:,l)=matmul(m,group_pep(j)%coo2(:,l)-CA)+CA
    enddo
    do l=1, group_pep(j)%cnum1
        group_pep(j)%coo1(:,l)=matmul(m,group_pep(j)%coo1(:,l)-CA)+CA
    enddo
enddo

return
end subroutine backbone_rotation_Nterm

subroutine backbone_rotation_Nterm_multiangle(group_pep, backbone_backup, ran_resi, delta_psi3, delta_phi3, &
    delta_psi2, delta_phi2, Tgroup, Tbackbone_backup)
implicit none
integer                             :: ran_resi(3), i, j, k, l, temp_num, ic
real                                :: ran2
real                                :: CA1(3), C1(3), N(3), CA(3), C(3)
real                                :: rotaxis(3), m(3,3)
real                                :: delta_psi3, delta_phi3, delta_psi2, delta_phi2, delta_psi1
real                                :: delta_psi(3), delta_phi(3), cos_angle, sin_angle
REAL                                :: coo(3,20)
character*4                         :: atype(20)
type(groupdetails)                  :: group_pep(pep_res), Tgroup(pep_res)
type(databackup)                    :: backbone_backup(pep_res), Tbackbone_backup(pep_res)


res_coords_flags(1:ran_resi(3)) = 1 !tell system to reload peptide coordinates into array format prior to calculating energies
delta_psi(3)=-delta_psi3; delta_psi(2)=-delta_psi2
delta_phi(3)=-delta_phi3; delta_phi(2)=-delta_phi2

!transfer data to temporary group
Tgroup=group_pep
Tbackbone_backup=backbone_backup

!do the following for the first two psi/phi pairs
do i=3, 2, -1
    !### first do the rotation for the psi angle ###
    cos_angle=cosd(delta_psi(i))
    sin_angle=sind(delta_psi(i))
    !get CA-C axis
    do k=1, Tgroup(ran_resi(i))%cnum3
        if(Tgroup(ran_resi(i))%atype3(k)=="C") then
            C=Tgroup(ran_resi(i))%coo3(:,k)
        endif
    enddo
    do k=1, Tgroup(ran_resi(i))%cnum1
        if(Tgroup(ran_resi(i))%atype1(k)=="CA") then
            CA=Tgroup(ran_resi(i))%coo1(:,k)
            exit
        endif
    enddo
    rotaxis=CA-C
    call normalize_vector(rotaxis)
    call axisrotation(rotaxis, cos_angle, sin_angle, m)

    !move current residue into reference frame where C is at the origin, rotate peptide, then go back to original reference frame
    do j=1, Tgroup(ran_resi(i))%cnum2
        Tgroup(ran_resi(i))%coo2(:,j)=matmul(m,Tgroup(ran_resi(i))%coo2(:,j)-C)+C
    enddo
    do j=1, Tgroup(ran_resi(i))%cnum1
        Tgroup(ran_resi(i))%coo1(:,j)=matmul(m,Tgroup(ran_resi(i))%coo1(:,j)-C)+C
    enddo
    Tbackbone_backup(ran_resi(i))%coo=matmul(m,Tbackbone_backup(ran_resi(i))%coo-C)+C

    !now do the rotation for all residues, moving towards first pivot in CONROT (same procedure as above)
    do j=ran_resi(i)-1, ran_resi(1), -1
        do l=1, Tgroup(j)%cnum3   
            Tgroup(j)%coo3(:,l)=matmul(m,Tgroup(j)%coo3(:,l)-C)+C
        enddo
        do l=1, Tgroup(j)%cnum2
            Tgroup(j)%coo2(:,l)=matmul(m,Tgroup(j)%coo2(:,l)-C)+C
        enddo
        do l=1, Tgroup(j)%cnum1
            Tgroup(j)%coo1(:,l)=matmul(m,Tgroup(j)%coo1(:,l)-C)+C
        enddo
        Tbackbone_backup(j)%coo=matmul(m,Tbackbone_backup(j)%coo-C)+C
    enddo

    !### now do the rotation for the phi angle ###
    cos_angle=cosd(delta_phi(i))
    sin_angle=sind(delta_phi(i))

    do k=1, Tgroup(ran_resi(i))%cnum1
        if(Tgroup(ran_resi(i))%atype1(k)=="N") then
            N=Tgroup(ran_resi(i))%coo1(:,k)
            exit
        endif
    enddo

    rotaxis=N-CA
    call normalize_vector(rotaxis)
    call axisrotation(rotaxis, cos_angle, sin_angle, m)

    temp_num=0
    do j=1, Tgroup(ran_resi(i))%cnum1
        if(Tgroup(ran_resi(i))%atype1(j)=="N".or.Tgroup(ran_resi(i))%atype1(j)=="H".or.& 
        Tgroup(ran_resi(i))%atype1(j)=="H1".or.Tgroup(ran_resi(i))%atype1(j)=="H2".or.&
        Tgroup(ran_resi(i))%atype1(j)=="H3") then
            temp_num=temp_num+1
            atype(temp_num)=Tgroup(ran_resi(i))%atype1(j)
            coo(:,temp_num)=Tgroup(ran_resi(i))%coo1(:,j)-CA
        endif
    enddo
    Tbackbone_backup(ran_resi(i))%coo=matmul(m,Tbackbone_backup(ran_resi(i))%coo-CA)+CA
    coo=matmul(m,coo) !don't add +CA here since we don't need all the terms in coo usually

    do l=1, temp_num
        do j=1, Tgroup(ran_resi(i))%cnum1
            if(atype(l)==Tgroup(ran_resi(i))%atype1(j)) then
                Tgroup(ran_resi(i))%coo1(:,j)=coo(:,l)+CA
            endif
        enddo
    enddo

    do j=ran_resi(i)-1, ran_resi(1), -1
        do l=1, Tgroup(j)%cnum3
            Tgroup(j)%coo3(:,l)=matmul(m,Tgroup(j)%coo3(:,l)-CA)+CA
        enddo
        do l=1, Tgroup(j)%cnum2
            Tgroup(j)%coo2(:,l)=matmul(m,Tgroup(j)%coo2(:,l)-CA)+CA
        enddo
        do l=1, Tgroup(j)%cnum1
            Tgroup(j)%coo1(:,l)=matmul(m,Tgroup(j)%coo1(:,l)-CA)+CA
        enddo
        Tbackbone_backup(j)%coo=matmul(m,Tbackbone_backup(j)%coo-CA)+CA
    enddo
enddo

do i=1, Tgroup(ran_resi(1))%cnum3
    if(Tgroup(ran_resi(1))%atype3(i)=="C") then
        C1=Tgroup(ran_resi(1))%coo3(:,i)
        exit
    endif
enddo

do i=1, Tgroup(ran_resi(1))%cnum1
    if(Tgroup(ran_resi(1))%atype1(i)=="CA") then
        CA1=Tgroup(ran_resi(1))%coo1(:,i)
        exit
    endif
enddo

call RANDOM_NUMBER(ran2)
ic=anint(ran2*180.)
delta_psi1=-(ic-90)
cos_angle=cosd(delta_psi1)
sin_angle=sind(delta_psi1)

rotaxis=CA1-C1
call normalize_vector(rotaxis)
call axisrotation(rotaxis, cos_angle, sin_angle, m)

do j=1, Tgroup(ran_resi(1))%cnum2
    Tgroup(ran_resi(1))%coo2(:,j)=matmul(m,Tgroup(ran_resi(1))%coo2(:,j)-C1)+C1
enddo
do j=1, Tgroup(ran_resi(1))%cnum1
    Tgroup(ran_resi(1))%coo1(:,j)=matmul(m,Tgroup(ran_resi(1))%coo1(:,j)-C1)+C1
enddo
Tbackbone_backup(ran_resi(1))%coo=matmul(m,Tbackbone_backup(ran_resi(1))%coo-C1)+C1

return
end subroutine backbone_rotation_Nterm_multiangle

subroutine backbone_rotation_Cterm_multiangle(group, backbone_backup, ran_resi, delta_phi1, delta_psi1,  &
delta_phi2, delta_psi2, Tgroup, Tbackbone_backup)
implicit none
integer                             :: ran_resi(3), i, j, k, l, temp_num, ic
real                                :: ran2
real                                :: N3(3), CA3(3), C3(3), N(3), CA(3), C(3)
real                                :: rotaxis(3), m(3,3)
real                                :: delta_phi1, delta_psi1, delta_phi2, delta_psi2, delta_phi3, delta_psi3
real                                :: delta_phi(2), delta_psi(2), cos_angle, sin_angle
real                                :: coo(3,20)
character*4                         :: atype(20)
type(groupdetails)                  :: group(pep_res), Tgroup(pep_res)
type(databackup)                    :: backbone_backup(pep_res), Tbackbone_backup(pep_res)


res_coords_flags(ran_resi(1):pep_res) = 1 !tell system to reload peptide coordinates into array format prior to calculating energies
delta_phi(1)=-delta_phi1; delta_phi(2)=-delta_phi2
delta_psi(1)=-delta_psi1; delta_psi(2)=-delta_psi2

Tgroup=group
Tbackbone_backup=backbone_backup

do i=1, 2
    cos_angle=cosd(delta_phi(i))
    sin_angle=sind(delta_phi(i))

    do k=1, Tgroup(ran_resi(i))%cnum1
        if(Tgroup(ran_resi(i))%atype1(k)=="N") then
            N=Tgroup(ran_resi(i))%coo1(:,k)
        elseif(Tgroup(ran_resi(i))%atype1(k)=="CA") then
            CA=Tgroup(ran_resi(i))%coo1(:,k)
        endif
    enddo

    rotaxis=CA-N
    call normalize_vector(rotaxis)
    call axisrotation(rotaxis, cos_angle, sin_angle, m)

    temp_num=0
    do j=1, Tgroup(ran_resi(i))%cnum1
        if(Tgroup(ran_resi(i))%atype1(j)=="HA".or.Tgroup(ran_resi(i))%atype1(j)=="HA2" &
        .or.Tgroup(ran_resi(i))%atype1(j)=="HA3") then
            temp_num=temp_num+1
            atype(temp_num)=Tgroup(ran_resi(i))%atype1(j)
            coo(:,temp_num)=Tgroup(ran_resi(i))%coo1(:,j)-N
        endif
    enddo

    coo=matmul(m,coo)
    do l=1, temp_num
        do j=1, Tgroup(ran_resi(i))%cnum1
            if(atype(l)==Tgroup(ran_resi(i))%atype1(j)) then
                Tgroup(ran_resi(i))%coo1(:,j)=coo(:,l)+N
            endif
        enddo
    enddo

    do j=1, Tgroup(ran_resi(i))%cnum2
        Tgroup(ran_resi(i))%coo2(:,j)=matmul(m,Tgroup(ran_resi(i))%coo2(:,j)-N)+N
    enddo
    do j=1, Tgroup(ran_resi(i))%cnum3
        Tgroup(ran_resi(i))%coo3(:,j)=matmul(m,Tgroup(ran_resi(i))%coo3(:,j)-N)+N
    enddo

    do j=ran_resi(i)+1, ran_resi(3)
        do l=1, Tgroup(j)%cnum1
            Tgroup(j)%coo1(:,l)=matmul(m,Tgroup(j)%coo1(:,l)-N)+N
        enddo
        do l=1, Tgroup(j)%cnum2
            Tgroup(j)%coo2(:,l)=matmul(m,Tgroup(j)%coo2(:,l)-N)+N
        enddo
        do l=1, Tgroup(j)%cnum3
            Tgroup(j)%coo3(:,l)=matmul(m,Tgroup(j)%coo3(:,l)-N)+N
        enddo
        Tbackbone_backup(j)%coo=matmul(m,Tbackbone_backup(j)%coo-N)+N
    enddo

    cos_angle=cosd(delta_psi(i))
    sin_angle=sind(delta_psi(i))

    do k=1, Tgroup(ran_resi(i))%cnum3
        if(Tgroup(ran_resi(i))%atype3(k)=="C") then
            C=Tgroup(ran_resi(i))%coo3(:,k)
        endif
    enddo

    rotaxis=C-CA
    call normalize_vector(rotaxis)
    call axisrotation(rotaxis, cos_angle, sin_angle, m)

    do j=1, Tgroup(ran_resi(i))%cnum3
        Tgroup(ran_resi(i))%coo3(:,J)=matmul(m,Tgroup(ran_resi(i))%coo3(:,j)-CA)+CA
    enddo

    do j=ran_resi(i)+1, ran_resi(3)
        do l=1, Tgroup(j)%cnum1
            Tgroup(j)%coo1(:,l)=matmul(m,Tgroup(j)%coo1(:,l)-CA)+CA
        enddo
        do l=1, Tgroup(j)%cnum2
            Tgroup(j)%coo2(:,l)=matmul(m,Tgroup(j)%coo2(:,l)-CA)+CA
        enddo
        do l=1, Tgroup(j)%cnum3
            Tgroup(j)%coo3(:,l)=matmul(m,Tgroup(j)%coo3(:,l)-CA)+CA
        enddo
        Tbackbone_backup(j)%coo=matmul(m,Tbackbone_backup(j)%coo-CA)+CA
    enddo
enddo

do i=1, Tgroup(ran_resi(3))%cnum1
    if(Tgroup(ran_resi(3))%atype1(i)=="N") then
        N3=Tgroup(ran_resi(3))%coo1(:,i)
    elseif(Tgroup(ran_resi(3))%atype1(i)=="CA") then
        CA3=Tgroup(ran_resi(3))%coo1(:,i)
    endif
enddo

if(Tgroup(ran_resi(3))%gtype.ne."CPRO") then
    call RANDOM_NUMBER(ran2)
    ic=anint(ran2*180)
    delta_phi3=-(ic-90)
    cos_angle=cosd(delta_phi3)
    sin_angle=sind(delta_phi3)

    rotaxis=CA3-N3
    call normalize_vector(rotaxis)
    call axisrotation(rotaxis, cos_angle, sin_angle, m)

    temp_num=0
    do j=1, Tgroup(ran_resi(3))%cnum1
        if(Tgroup(ran_resi(3))%atype1(j)=="HA".or.Tgroup(ran_resi(3))%atype1(j)=="HA2" & 
        .or.Tgroup(ran_resi(3))%atype1(j)=="HA3") then
            temp_num=temp_num+1
            atype(temp_num)=Tgroup(ran_resi(3))%atype1(j)
            coo(:,temp_num)=Tgroup(ran_resi(3))%coo1(:,j)-N3
        endif
    enddo

    coo=matmul(m,coo)

    do l=1, temp_num
        do j=1, Tgroup(ran_resi(3))%cnum1
            if(atype(l)==Tgroup(ran_resi(3))%atype1(j)) then
                Tgroup(ran_resi(3))%coo1(:,j)=coo(:,l)+N3
            endif
        enddo
    enddo

    do j=1, Tgroup(ran_resi(3))%cnum2
        Tgroup(ran_resi(3))%coo2(:,j)=matmul(m,Tgroup(ran_resi(3))%coo2(:,j)-N3)+N3
    enddo
    do j=1, Tgroup(ran_resi(3))%cnum3
        Tgroup(ran_resi(3))%coo3(:,j)=matmul(m,Tgroup(ran_resi(3))%coo3(:,j)-N3)+N3
    enddo
endif

do i=1, Tgroup(ran_resi(3))%cnum3
    if(Tgroup(ran_resi(3))%atype3(i)=="C") then
        C3=Tgroup(ran_resi(3))%coo3(:,i)
        exit
    endif
enddo

call RANDOM_NUMBER(ran2)
ic=anint(ran2*180)
delta_psi3=-(ic-90)
cos_angle=cosd(delta_psi3)
sin_angle=sind(delta_psi3)

rotaxis=C3-CA3
call normalize_vector(rotaxis)
call axisrotation(rotaxis, cos_angle, sin_angle, m)

do j=1, Tgroup(ran_resi(3))%cnum3
    Tgroup(ran_resi(3))%coo3(:,j)=matmul(m,Tgroup(ran_resi(3))%coo3(:,j)-CA3)+CA3
enddo

return
end subroutine backbone_rotation_Cterm_multiangle

subroutine backbone_rotation_center_multiangle(group_pep, backbone_backup, ran_resi, phi1, psi1, &
    phi2, psi2, Tgroup_pep, Tbackbone_backup)
implicit none
integer                 :: ran_resi(3), i, j, k, l, temp_num
real                    :: C0(3), N1(3), CA1(3), C1(3), N2(3), CA2(3), C2(3), N3(3), N(3), CA(3), C(3)
REAL                    :: rotaxis(3), m(3,3)
real                    :: phi_old(2), psi_old(2), phi_new(2), psi_new(2), phi1, psi1, phi2, psi2
real                    :: delta_phi, delta_psi, cos_angle, sin_angle
real                    :: coo(3,20)
character*4             :: atype(20)
type(groupdetails)      :: group_pep(pep_res), Tgroup_pep(pep_res)
type(databackup)        :: backbone_backup(pep_res), Tbackbone_backup(pep_res)


res_coords_flags(ran_resi(1):ran_resi(3)) = 1 !tell system to reload peptide coordinates into array format prior to calculating energies
phi_new(1)=phi1; phi_new(2)=phi2
psi_new(1)=psi1; psi_new(2)=psi2

do i=1, group_pep(ran_resi(1)-1)%cnum3
    if(group_pep(ran_resi(1)-1)%atype3(i)=="C") then
        C0=group_pep(ran_resi(1)-1)%coo3(:,i)
        exit
    endif
enddo

do i=1, group_pep(ran_resi(1))%cnum1
    if(group_pep(ran_resi(1))%atype1(i)=="N") then
        N1=group_pep(ran_resi(1))%coo1(:,i)
    elseif(group_pep(ran_resi(1))%atype1(i)=="CA") then
        CA1=group_pep(ran_resi(1))%coo1(:,i)
    endif
enddo

do i=1, group_pep(ran_resi(1))%cnum3
    if(group_pep(ran_resi(1))%atype3(i)=="C") then
        C1=group_pep(ran_resi(1))%coo3(:,i)
        exit
    endif
enddo

do i=1, group_pep(ran_resi(2))%cnum1
    if(group_pep(ran_resi(2))%atype1(i)=="N") then
        N2=group_pep(ran_resi(2))%coo1(:,i)
    elseif(group_pep(ran_resi(2))%atype1(i)=="CA") then
        CA2=group_pep(ran_resi(2))%coo1(:,i)
    endif
enddo

do i=1, group_pep(ran_resi(2))%cnum3
    if(group_pep(ran_resi(2))%atype3(i)=="C") then
        C2=group_pep(ran_resi(2))%coo3(:,i)
        exit
    endif
enddo

do i=1, group_pep(ran_resi(3))%cnum1
    if(group_pep(ran_resi(3))%atype1(i)=="N") then
        N3=group_pep(ran_resi(3))%coo1(:,i)
        exit
    endif
enddo

call calc_dihedral(C0, N1, CA1, C1, phi_old(1))
call calc_dihedral(N1, CA1, C1, N2, psi_old(1))
call calc_dihedral(C1, N2, CA2, C2, phi_old(2))
call calc_dihedral(N2, CA2, C2, N3, psi_old(2))

Tgroup_pep=group_pep
Tbackbone_backup=backbone_backup

do i=1, 2
    delta_phi=-(phi_new(i)-phi_old(i))

    cos_angle=cosd(delta_phi)
    sin_angle=sind(delta_phi)

    do k=1, Tgroup_pep(ran_resi(i))%cnum1
        if(Tgroup_pep(ran_resi(i))%atype1(k)=="N") then
            N=Tgroup_pep(ran_resi(i))%coo1(:,k)
        elseif(Tgroup_pep(ran_resi(i))%atype1(k)=="CA") then
            CA=Tgroup_pep(ran_resi(i))%coo1(:,k)
        endif
    enddo

    rotaxis=CA-N
    call normalize_vector(rotaxis)
    call axisrotation(rotaxis, cos_angle, sin_angle, m)

    temp_num=0
        do j=1, Tgroup_pep(ran_resi(i))%cnum1
        if(Tgroup_pep(ran_resi(i))%atype1(j)=="HA".or.Tgroup_pep(ran_resi(i))%atype1(j)=="HA2".or.Tgroup_pep(ran_resi(i))%atype1(j)=="HA3") then
            temp_num=temp_num+1
            atype(temp_num)=Tgroup_pep(ran_resi(i))%atype1(j)
            coo(:,temp_num)=Tgroup_pep(ran_resi(i))%coo1(:,j)-N
        endif
    enddo

    coo=matmul(m,coo)
    do l=1, temp_num
        do j=1, Tgroup_pep(ran_resi(i))%cnum1
            if(atype(l)==Tgroup_pep(ran_resi(i))%atype1(j)) then
                Tgroup_pep(ran_resi(i))%coo1(:,j)=coo(:,l)+N
            endif
        enddo
    enddo

    do j=1, Tgroup_pep(ran_resi(i))%cnum2
        Tgroup_pep(ran_resi(i))%coo2(:,j)=matmul(m,Tgroup_pep(ran_resi(i))%coo2(:,j)-N)+N
    enddo
    do j=1, Tgroup_pep(ran_resi(i))%cnum3
        Tgroup_pep(ran_resi(i))%coo3(:,j)=matmul(m,Tgroup_pep(ran_resi(i))%coo3(:,j)-N)+N
    enddo

    do j=ran_resi(i)+1, ran_resi(3)
        do l=1, Tgroup_pep(j)%cnum1
            Tgroup_pep(j)%coo1(:,j)=matmul(m,Tgroup_pep(j)%coo1(:,j)-N)+N
        enddo
        do l=1, Tgroup_pep(j)%cnum2
            Tgroup_pep(j)%coo2(:,j)=matmul(m,Tgroup_pep(j)%coo2(:,j)-N)+N
        enddo
        if(j.ne.ran_resi(3)) then
            do l=1, Tgroup_pep(j)%cnum3
                Tgroup_pep(j)%coo3(:,j)=matmul(m,Tgroup_pep(j)%coo3(:,j)-N)+N
            enddo
        endif
        Tbackbone_backup(j)%coo=matmul(m,Tbackbone_backup(j)%coo-N)+N
    enddo

    delta_psi=-(psi_new(i)-psi_old(i))

    cos_angle=cosd(delta_psi)
    sin_angle=sind(delta_psi)

    do k=1, Tgroup_pep(ran_resi(i))%cnum3
        if(Tgroup_pep(ran_resi(i))%atype3(k)=="C") then
            C=Tgroup_pep(ran_resi(i))%coo3(:,k)
            exit
        endif
    enddo

    rotaxis=C-CA
    call normalize_vector(rotaxis)
    call axisrotation(rotaxis, cos_angle, sin_angle, m)

    do j=1, Tgroup_pep(ran_resi(i))%cnum3
        Tgroup_pep(ran_resi(i))%coo3(:,j)=matmul(m,Tgroup_pep(ran_resi(i))%coo3(:,j)-CA)+CA
    enddo

    do j=ran_resi(i)+1, ran_resi(3)
        do l=1, Tgroup_pep(j)%cnum1
            Tgroup_pep(j)%coo1(:,j)=matmul(m,Tgroup_pep(j)%coo1(:,j)-CA)+CA
        enddo
        do l=1, Tgroup_pep(j)%cnum2
            Tgroup_pep(j)%coo2(:,j)=matmul(m,Tgroup_pep(j)%coo2(:,j)-CA)+CA
        enddo
        if(j.ne.ran_resi(3)) then
            do l=1, Tgroup_pep(j)%cnum3
                Tgroup_pep(j)%coo3(:,j)=matmul(m,Tgroup_pep(j)%coo3(:,j)-CA)+CA
            enddo
        endif
        Tbackbone_backup(j)%coo=matmul(m,Tbackbone_backup(j)%coo-CA)+CA
    enddo
enddo

return
end subroutine backbone_rotation_center_multiangle

subroutine backbone_backup_file(backbone_backup, SA_cycle, step)
implicit none
type(databackup)                :: backbone_backup(:)
integer                         :: res_i, step, SA_cycle

open(5, file="backup4backbone.txt", status="replace")
do res_i=1, pep_res
    write(5,704) backbone_backup(res_i)%coo(1), backbone_backup(res_i)%coo(2), backbone_backup(res_i)%coo(3)
enddo
write(5,"(f10.3)") energy_arr_best(1)
write(5,"(a, i0)") "cycle: ", SA_cycle
write(5,"(a, i0)") "step: ", step
close(5)

704 format(3f10.3)

end subroutine backbone_backup_file

subroutine residue_replace(res_i, group, backbone_backup, ip, aa_group, temp_group)
implicit none
integer                         :: res_i, ip, i, j, flag
type(groupdetails)              :: group(:), temp_group(:), aa_group(40)
type(databackup)                :: backbone_backup(:)

temp_group(res_i)=group(res_i)
res_coords_flags(res_i) = 1
if (temp_group(res_i)%gtype.ne.aa_group(ip)%gtype) then
    res_params_flags(res_i) = 1
    atom_links_flag = 1
endif
if(temp_group(res_i)%gtype=="PRO".or.temp_group(res_i)%gtype=="NPRO".or.temp_group(res_i)%gtype=="CPRO") then
    if(aa_group(ip)%gtype=="PRO".or.aa_group(ip)%gtype=="NPRO".or.aa_group(ip)%gtype=="CPRO") then
        temp_group(res_i)%gtype=aa_group(ip)%gtype
        temp_group(res_i)%cnum2=aa_group(ip)%cnum2
        do i=1, aa_group(ip)%cnum2
            temp_group(res_i)%atype2(i)=aa_group(ip)%atype2(i)
            temp_group(res_i)%coo2(1:3,i)=aa_group(ip)%coo2(1:3,i)
        enddo
    elseif(aa_group(ip)%gtype=="GLY".or.aa_group(ip)%gtype=="NGLY".or.aa_group(ip)%gtype=="CGLY") then
        temp_group(res_i)%gtype=aa_group(ip)%gtype
        flag=0
        do i=1, temp_group(res_i)%cnum1
            if(temp_group(res_i)%atype1(i)=="H2".or.temp_group(res_i)%atype1(i)=="H3") then
                flag=1
            endif
        enddo

        do i=1, aa_group(ip)%cnum1
            if(aa_group(ip)%atype1(i)=="H") then
                temp_group(res_i)%cnum1=temp_group(res_i)%cnum1+1
                do j=(temp_group(res_i)%cnum1-1), 1, -1
                    if(temp_group(res_i)%atype1(j)=="N") then
                        if(flag==1) then
                            temp_group(res_i)%atype1(j+1)="H1"
                        else
                            temp_group(res_i)%atype1(j+1)=aa_group(ip)%atype1(i)
                        endif
                        temp_group(res_i)%coo1(1:3,(j+1))=backbone_backup(res_i)%coo(1:3)
                        goto 10
                    else
                        temp_group(res_i)%atype1(j+1)=temp_group(res_i)%atype1(j)
                        temp_group(res_i)%coo1(1:3,(j+1))=temp_group(res_i)%coo1(1:3,j)
                    endif
                enddo
            elseif(aa_group(ip)%atype1(i)=="HA2") then
                temp_group(res_i)%cnum1=temp_group(res_i)%cnum1+1
                do j=(temp_group(res_i)%cnum1-1), 1, -1
                    if(temp_group(res_i)%atype1(j)=="CA") then
                        temp_group(res_i)%atype1(j+1)=aa_group(ip)%atype1(i)
                        temp_group(res_i)%coo1(1:3,(j+1))=aa_group(ip)%coo1(1:3,i)
                        goto 10
                    else
                        temp_group(res_i)%atype1(j+1)=temp_group(res_i)%atype1(j)
                        temp_group(res_i)%coo1(1:3,(j+1))=temp_group(res_i)%coo1(1:3,j)
                    endif
                enddo
            elseif(aa_group(ip)%atype1(i)=="HA3") then
                temp_group(res_i)%cnum1=temp_group(res_i)%cnum1+1
                do j=(temp_group(res_i)%cnum1-1), 1, -1
                    if(temp_group(res_i)%atype1(j)=="HA2") then
                        temp_group(res_i)%atype1(j+1)=aa_group(ip)%atype1(i)
                        temp_group(res_i)%coo1(1:3,(j+1))=aa_group(ip)%coo1(1:3,i)
                        goto 10
                    else
                        temp_group(res_i)%atype1(j+1)=temp_group(res_i)%atype1(j)
                        temp_group(res_i)%coo1(1:3,(j+1))=temp_group(res_i)%coo1(1:3,j)
                    endif
                enddo
            endif
10            continue
        enddo
        temp_group(res_i)%cnum1=temp_group(res_i)%cnum1-1
        temp_group(res_i)%cnum2=aa_group(ip)%cnum2
    else
        temp_group(res_i)%gtype=aa_group(ip)%gtype
        flag=0
        do i=1, temp_group(res_i)%cnum1
            if(temp_group(res_i)%atype1(i)=="H2".or.temp_group(res_i)%atype1(i)=="H3") then
                flag=1
            endif
        enddo

        do i=1, aa_group(ip)%cnum1
            if(aa_group(ip)%atype1(i)=="H") then
                temp_group(res_i)%cnum1=temp_group(res_i)%cnum1+1
                do j=(temp_group(res_i)%cnum1-1), 1, -1
                    if(temp_group(res_i)%atype1(j)=="N") then
                        if(flag==1) then
                            temp_group(res_i)%atype1(j+1)="H1"
                        else
                            temp_group(res_i)%atype1(j+1)=aa_group(ip)%atype1(i)
                        endif
                        temp_group(res_i)%coo1(1:3,(j+1))=backbone_backup(res_i)%coo(1:3)
                        goto 20
                    else
                        temp_group(res_i)%atype1(j+1)=temp_group(res_i)%atype1(j)
                        temp_group(res_i)%coo1(1:3,(j+1))=temp_group(res_i)%coo1(1:3,j)
                    endif
                enddo
            endif
        enddo
20         continue
        temp_group(res_i)%cnum2=aa_group(ip)%cnum2
        do i=1, aa_group(ip)%cnum2
            temp_group(res_i)%atype2(i)=aa_group(ip)%atype2(i)
            temp_group(res_i)%coo2(1:3,i)=aa_group(ip)%coo2(1:3,i)
        enddo
    endif
elseif(temp_group(res_i)%gtype=="GLY".or.temp_group(res_i)%gtype=="NGLY".or.temp_group(res_i)%gtype=="CGLY") then
    if(aa_group(ip)%gtype=="PRO".or.aa_group(ip)%gtype=="NPRO".or.aa_group(ip)%gtype=="CPRO") then
        temp_group(res_i)%gtype=aa_group(ip)%gtype
        flag=0
        do i=1, (temp_group(res_i)%cnum1-1)
            if(temp_group(res_i)%atype1(i)=="H1".or.temp_group(res_i)%atype1(i)=="H".or.flag==1) then
                temp_group(res_i)%atype1(i)=temp_group(res_i)%atype1(i+1)
                temp_group(res_i)%coo1(1:3,i)=temp_group(res_i)%coo1(1:3,(i+1))
                flag=1
            endif
        enddo
        temp_group(res_i)%cnum1=temp_group(res_i)%cnum1-1

        flag=0
        do i=1, (temp_group(res_i)%cnum1-1)
            if(temp_group(res_i)%atype1(i)=="HA2") then
                temp_group(res_i)%atype1(i)="HA"
            elseif(temp_group(res_i)%atype1(i)=="HA3".or.flag==1) then
                temp_group(res_i)%atype1(i)=temp_group(res_i)%atype1(i+1)
                temp_group(res_i)%coo1(1:3,i)=temp_group(res_i)%coo1(1:3,(i+1))
                flag=1
            endif
        enddo
        temp_group(res_i)%cnum1=temp_group(res_i)%cnum1-1
        temp_group(res_i)%cnum2=aa_group(ip)%cnum2
        do i=1, aa_group(ip)%cnum2
            temp_group(res_i)%atype2(i)=aa_group(ip)%atype2(i)
            temp_group(res_i)%coo2(1:3,i)=aa_group(ip)%coo2(1:3,i)
        enddo
    elseif(aa_group(ip)%gtype=="GLY".or.aa_group(ip)%gtype=="NGLY".or.aa_group(ip)%gtype=="CGLY") then
        temp_group(res_i)%gtype=aa_group(ip)%gtype
        temp_group(res_i)%cnum2=aa_group(ip)%cnum2
        do i=1, aa_group(ip)%cnum2
            temp_group(res_i)%atype2(i)=aa_group(ip)%atype2(i)
            temp_group(res_i)%coo2(1:3,i)=aa_group(ip)%coo2(1:3,i)
        enddo
    else
        temp_group(res_i)%gtype=aa_group(ip)%gtype
        flag=0
        do i=1, (temp_group(res_i)%cnum1-1)
            if(temp_group(res_i)%atype1(i)=="HA2") then
                temp_group(res_i)%atype1(i)="HA"
            elseif(temp_group(res_i)%atype1(i)=="HA3".or.flag==1) then
                temp_group(res_i)%atype1(i)=temp_group(res_i)%atype1(i+1)
                temp_group(res_i)%coo1(1:3,i)=temp_group(res_i)%coo1(1:3,(i+1))
                flag=1
            endif
        enddo
        temp_group(res_i)%cnum1=temp_group(res_i)%cnum1-1
        temp_group(res_i)%cnum2=aa_group(ip)%cnum2
        do i=1, aa_group(ip)%cnum2
            temp_group(res_i)%atype2(i)=aa_group(ip)%atype2(i)
            temp_group(res_i)%coo2(1:3,i)=aa_group(ip)%coo2(1:3,i)
        enddo
    endif
else
    if(aa_group(ip)%gtype=="PRO".or.aa_group(ip)%gtype=="NPRO".or.aa_group(ip)%gtype=="CPRO") then
        temp_group(res_i)%gtype=aa_group(ip)%gtype
        flag=0
        do i=1, (temp_group(res_i)%cnum1-1)
            if(temp_group(res_i)%atype1(i)=="H1".or.temp_group(res_i)%atype1(i)=="H".or.flag==1) then
                temp_group(res_i)%atype1(i)=temp_group(res_i)%atype1(i+1)
                temp_group(res_i)%coo1(1:3,i)=temp_group(res_i)%coo1(1:3,(i+1))
                flag=1
            endif
        enddo
        temp_group(res_i)%cnum1=temp_group(res_i)%cnum1-1
        temp_group(res_i)%cnum2=aa_group(ip)%cnum2
        do i=1, aa_group(ip)%cnum2
            temp_group(res_i)%atype2(i)=aa_group(ip)%atype2(i)
            temp_group(res_i)%coo2(1:3,i)=aa_group(ip)%coo2(1:3,i)
        enddo
    elseif(aa_group(ip)%gtype=="GLY".or.aa_group(ip)%gtype=="NGLY".or.aa_group(ip)%gtype=="CGLY") then
        temp_group(res_i)%gtype=aa_group(ip)%gtype
        do i=1, aa_group(ip)%cnum1
            if(aa_group(ip)%atype1(i)=="HA2") then
                temp_group(res_i)%cnum1=temp_group(res_i)%cnum1+1
                do j=(temp_group(res_i)%cnum1-1), 1, -1
                    if(temp_group(res_i)%atype1(j)=="CA") then
                        temp_group(res_i)%atype1(j+1)=aa_group(ip)%atype1(i)
                        temp_group(res_i)%coo1(1:3,(j+1))=aa_group(ip)%coo1(1:3,i)
                        goto 30
                    else
                        temp_group(res_i)%atype1(j+1)=temp_group(res_i)%atype1(j)
                        temp_group(res_i)%coo1(1:3,(j+1))=temp_group(res_i)%coo1(1:3,j)
                    endif
                enddo
            elseif(aa_group(ip)%atype1(i)=="HA3") then
                temp_group(res_i)%cnum1=temp_group(res_i)%cnum1+1
                do j=(temp_group(res_i)%cnum1-1), 1, -1
                    if(temp_group(res_i)%atype1(j)=="HA2") then
                        temp_group(res_i)%atype1(j+1)=aa_group(ip)%atype1(i)
                        temp_group(res_i)%coo1(1:3,(j+1))=aa_group(ip)%coo1(1:3,i)
                        goto 30
                    else
                        temp_group(res_i)%atype1(j+1)=temp_group(res_i)%atype1(j)
                        temp_group(res_i)%coo1(1:3,(j+1))=temp_group(res_i)%coo1(1:3,j)
                    endif
                enddo
            endif
30      continue
        enddo
        temp_group(res_i)%cnum1=temp_group(res_i)%cnum1-1
        temp_group(res_i)%cnum2=aa_group(ip)%cnum2
    else
        temp_group(res_i)%gtype=aa_group(ip)%gtype
        temp_group(res_i)%cnum2=aa_group(ip)%cnum2
        do i=1, aa_group(ip)%cnum2
            temp_group(res_i)%atype2(i)=aa_group(ip)%atype2(i)
            temp_group(res_i)%coo2(1:3,i)=aa_group(ip)%coo2(1:3,i)
        enddo
    endif
endif

return
end subroutine residue_replace

subroutine residue_replace_inplace(res_i, group_pep, backbone_backup, new_res)
!!!
! This subroutine inserts "new_res" into "res_i" of "group_pep"
! NOTE: DO NOT CALL THIS SUBROUTINE FOR BACKBONE CHANGES
!!!
implicit none
integer                         :: i, res_i, N_term_flag
character*3                     :: AA_name_prev, AA_name_new
type(groupdetails)              :: group_pep(pep_res), new_res, scratch_res
type(databackup)                :: backbone_backup(pep_res)

if (res_i.eq.1) then
    AA_name_new = new_res%gtype(2:4)
    AA_name_prev = group_pep(res_i)%gtype(2:4)
    N_term_flag = 1
elseif (res_i.eq.pep_res) then
    AA_name_new = new_res%gtype(2:4)
    AA_name_prev = group_pep(res_i)%gtype(2:4)
    N_term_flag = 0
else
    AA_name_new = new_res%gtype(1:3)
    AA_name_prev = group_pep(res_i)%gtype(1:3)
    N_term_flag = 0 
endif 

!determine if the replacement residue is same or different from current residue in peptide
if ( AA_name_new.ne.AA_name_prev ) then
    res_params_flags(res_i) = 1
    atom_links_flag = 1
endif
res_coords_flags(res_i) = 1

!if we are changing residue from proline to something else, then use backbone_backup to add the hydrogen coordinates back in
if(AA_name_new=="PRO" .and. AA_name_prev.ne."PRO") then
    do i=1, new_res%cnum1
        if (new_res%atype1(i).eq."H1" .or. new_res%atype1(i).eq."H") then
            new_res%coo1(:,i)=backbone_backup(res_i)%coo
            exit
        endif
    enddo      
endif

!Do some extra work for group 1 data if the residue is at the N-terminus (due to how glycine and proline are treated)
if (N_term_flag .eq. 1) then
    !store coordinates and atom types in scratch_res (this ensures the data in "new_res" is not altered - important since this can be used multiple times)
    scratch_res%coo1 = new_res%coo1
    scratch_res%atype1 = new_res%atype1
    scratch_res%cnum1 = new_res%cnum1

    !the big if/else blocks below are specific to certain residue exchanges; note that the indices vary for different residue pairs 
    if (AA_name_prev=="PRO") then
        if (AA_name_new.eq."GLY") then
            scratch_res%coo1(:,5:7) = new_res%coo1(:,3:5)
            scratch_res%coo1(:,3:4) = group_pep(res_i)%coo1(:,2:3)
            scratch_res%coo1(:,2) = backbone_backup(res_i)%coo

            scratch_res%atype1(5:7) = new_res%atype1(3:5)
            scratch_res%atype1(3:4) = group_pep(res_i)%atype1(2:3)
            scratch_res%atype1(2) = "H1"

            scratch_res%cnum1 = 7
        elseif (AA_name_new.eq."PRO") then 
            scratch_res%coo1(:,4:5) = new_res%coo1(:,2:3)
            scratch_res%coo1(:,2:3) = group_pep(res_i)%coo1(:,2:3)

            scratch_res%atype1(4:5) = new_res%atype1(2:3)
            scratch_res%atype1(2:3) = group_pep(res_i)%atype1(2:3)

            scratch_res%cnum1 = 5
        else 
            scratch_res%coo1(:,5:6) = new_res%coo1(:,3:4)
            scratch_res%coo1(:,3:4) = group_pep(res_i)%coo1(:,2:3)
            scratch_res%coo1(:,2) = backbone_backup(res_i)%coo

            scratch_res%atype1(5:6) = new_res%atype1(3:4)
            scratch_res%atype1(3:4) = group_pep(res_i)%atype1(2:3)
            scratch_res%atype1(2) = "H1"

            scratch_res%cnum1 = 6
        endif
    elseif (AA_name_prev=='GLY') then
        if(AA_name_new.eq."GLY") then
            scratch_res%coo1(:,5:7) = new_res%coo1(:,3:5)
            scratch_res%coo1(:,2:4) = group_pep(res_i)%coo1(:,2:4)

            scratch_res%atype1(5:7) = new_res%atype1(3:5)
            scratch_res%atype1(2:4) = group_pep(res_i)%atype1(2:4)

            scratch_res%cnum1 = 7
        elseif (AA_name_new=="PRO") then
            scratch_res%coo1(:,4:5) = new_res%coo1(:,2:3)
            scratch_res%coo1(:,2:3) = group_pep(res_i)%coo1(:,3:4)

            scratch_res%atype1(4:5) = new_res%atype1(2:3)
            scratch_res%atype1(2:3) = group_pep(res_i)%atype1(3:4)

            scratch_res%cnum1 = 5
        else
            scratch_res%coo1(:,5:6) = new_res%coo1(:,3:4)
            scratch_res%coo1(:,2:4) = group_pep(res_i)%coo1(:,2:4)

            scratch_res%atype1(5:6) = new_res%atype1(3:4)
            scratch_res%atype1(2:4) = group_pep(res_i)%atype1(2:4)

            scratch_res%cnum1 = 6
        endif
    else
        if (AA_name_new=="GLY") then 
            scratch_res%coo1(:,5:7) = new_res%coo1(:,3:5)
            scratch_res%coo1(:,2:4) = group_pep(res_i)%coo1(:,2:4)

            scratch_res%atype1(5:7) = new_res%atype1(3:5)
            scratch_res%atype1(2:4) = group_pep(res_i)%atype1(2:4)

            scratch_res%cnum1 = 7
        elseif (AA_name_new=="PRO")  then
            scratch_res%coo1(:,4:5) = new_res%coo1(:,2:3)
            scratch_res%coo1(:,2:3) = group_pep(res_i)%coo1(:,3:4)

            scratch_res%atype1(4:5) = new_res%atype1(2:3)
            scratch_res%atype1(2:3) = group_pep(res_i)%atype1(3:4)

            scratch_res%cnum1 = 5    
        else
            scratch_res%coo1(:,5:6) = new_res%coo1(:,3:4)
            scratch_res%coo1(:,2:4) = group_pep(res_i)%coo1(:,2:4)

            scratch_res%atype1(5:6) = new_res%atype1(3:4)
            scratch_res%atype1(2:4) = group_pep(res_i)%atype1(2:4)

            scratch_res%cnum1 = 6   
        endif
    endif
    group_pep(res_i)%coo1(:,1:scratch_res%cnum1) = scratch_res%coo1(:,1:scratch_res%cnum1)
    group_pep(res_i)%atype1(1:scratch_res%cnum1) = scratch_res%atype1(1:scratch_res%cnum1)
    group_pep(res_i)%cnum1 = scratch_res%cnum1
else 
    group_pep(res_i)%coo1(:,1:new_res%cnum1) = new_res%coo1(:,1:new_res%cnum1)
    group_pep(res_i)%atype1(1:new_res%cnum1) = new_res%atype1(1:new_res%cnum1)
    group_pep(res_i)%cnum1 = new_res%cnum1
endif

group_pep(res_i)%coo2(:,1:new_res%cnum2) = new_res%coo2(:,1:new_res%cnum2)
group_pep(res_i)%atype2(1:new_res%cnum2) = new_res%atype2(1:new_res%cnum2)
group_pep(res_i)%cnum2 = new_res%cnum2
group_pep(res_i)%gtype = new_res%gtype

!assign correct hydration category to amino acid
call find_hydration_category(AA_name_new, group_pep(res_i)%hyd_cat)

return
end subroutine residue_replace_inplace

subroutine translate_group(group, vector, num_res)
type(groupdetails)            :: group(:)
real                          :: vector(3)
integer                       :: i,j, num_res

if (num_res.eq.pep_res) then
    do i=1,pep_res
        do j=1, group(i)%cnum1
            group(i)%coo1(:,j) = group(i)%coo1(:,j) + vector
        enddo
    
        do j=1, group(i)%cnum2
            group(i)%coo2(:,j) = group(i)%coo2(:,j) + vector
        enddo
    
        do j=1, group(i)%cnum3
            group(i)%coo3(:,j) = group(i)%coo3(:,j) + vector
        enddo
    enddo
else
    do i=1,num_res
        do j=1, group(i)%cnum1
            group(i)%coo1(:,j) = group(i)%coo1(:,j) + vector
        enddo

        do j=1, group(i)%cnum2
            group(i)%coo2(:,j) = group(i)%coo2(:,j) + vector
        enddo

        do j=1, group(i)%cnum3
            group(i)%coo3(:,j) = group(i)%coo3(:,j) + vector
        enddo
    enddo
endif

end subroutine translate_group

subroutine rotate_peptide(group_pep, m, com)
implicit none
integer                     :: i, j
real                        :: m(3,3), com(3)
type(groupdetails)          :: group_pep(pep_res)

!rotate the peptide
do i=1, pep_res
    do j=1,group_pep(i)%cnum1
        group_pep(i)%coo1(:,j) = matmul(m,group_pep(i)%coo1(:,j)-com)+com
    enddo
    do j=1,group_pep(i)%cnum2
        group_pep(i)%coo2(:,j) = matmul(m,group_pep(i)%coo2(:,j)-com)+com
    enddo
    do j=1,group_pep(i)%cnum3
        group_pep(i)%coo3(:,j) = matmul(m,group_pep(i)%coo3(:,j)-com)+com
    enddo
enddo

res_coords_flags = 1
end subroutine rotate_peptide

subroutine rotate_translate_peptide(group_pep, m, vec, com)
implicit none
real                        :: m(3,3), vec(3), com(3)
type(groupdetails)          :: group_pep(:)

call rotate_peptide(group_pep, m, com)
call translate_group(group_pep, vec, pep_res)

end subroutine rotate_translate_peptide

subroutine random_peptide_translation(group_pep)
implicit none
type(groupdetails)      :: group_pep(pep_res)
real                    :: translate_vec(3), val1, val2, val3
REAL                    :: lims(3,2), ran, mag, com(3)
integer                 :: i, sel_index, scalar

!*******NOTE**********!
!in future, may want to change this function so translation occurs only in one direction at at time, similar to rotation function

!generate random numbers between -1 and 1
call RANDOM_NUMBER(val1)
val1 = val1*2 - 1
call RANDOM_NUMBER(val2)
val2 = val2*2 - 1
call RANDOM_NUMBER(val3)
val3 = val3*2 - 1

!determine current center of mass of peptide (current value may not be accurate since center of mass not calculated after backbone or sequence changes)
call calc_com(group_pep, com, pep_res)

!determine max translation in each direction allowed while still being within cutoff of starting center of mass position
lims(1,:)= (/com(1) - start_pep_com(1) + max_dev_from_center, start_pep_com(1) - com(1) + max_dev_from_center/)
lims(2,:)= (/com(2) - start_pep_com(2) + max_dev_from_center, start_pep_com(2) - com(2) + max_dev_from_center/)
lims(3,:)= (/com(3) - start_pep_com(3) + max_dev_from_center, start_pep_com(3) - com(3) + max_dev_from_center/)

translate_vec = 0; scalar=0
do i =1,3
    sel_index = 0

    !pick directions of translations, only moving in sladirections where minimum translation distance is permissible
    if (lims(i,1).gt.translate_min .and. lims(1,2).gt.translate_min) then

        !either direction works, pick one randomly
        call RANDOM_NUMBER(ran)
        if (ran.lt.0.5) then !go in negative direction
            sel_index = 1
            scalar = -1
        else !go in positive direction
            sel_index = 2
            scalar = 1
        endif

    elseif(lims(i,1).gt.translate_min) then
        sel_index = 1
        scalar = -1
    elseif(lims(i,2).gt.translate_min) then
        sel_index = 2
        scalar = 1
    endif

    !now calculate translation vector (if possible to move in this direction).
    !This translation is done such that a random distance is picked in negative/postive direction (selected above) between
    !translate_min and the minimum of translate_max and limit of peptide displacement from starting center of mass
    if (sel_index.ne.0) then
        mag = min(translate_max, lims(i,sel_index))
        call RANDOM_NUMBER(ran) 
        translate_vec(i) = translate_min + scalar*ran*(mag-translate_min)
    endif
enddo

!translate peptide using translation vector calculated in above loop
call translate_group(group_pep, translate_vec, pep_res)

end subroutine random_peptide_translation

subroutine random_peptide_rotation(group_pep)
implicit none
type(groupdetails)          :: group_pep(pep_res)
real                        :: ran, theta, m(3,3)
integer                     :: dir

!pick an axis to rotate about: x, y, or z
call RANDOM_NUMBER(ran)
if (ran.lt.0.3333) then
    dir = 0 ! x-direction
elseif(ran.lt.0.66667) then
    dir = 1 !y-direction
else
    dir = 2 !z-direction
endif

!get rotation matrix
call RANDOM_NUMBER(theta)
theta = rotate_max*(theta*2 - 1)
call rotation_matrix(dir, theta, m)

!get peptide center of mass (axis of rotation passes through this point)
call calc_com(group_pep, pep_com, pep_res)

!perform rotation
call rotate_peptide(group_pep, m, pep_com)

end subroutine random_peptide_rotation

subroutine shift_to_origin(group,num_res)
implicit none

real                        :: com(3)
integer                     :: num_res
type(groupdetails)          :: group(:)

call calc_com(group, com, num_res)
com = -1*com
call translate_group(group, com, num_res)

end subroutine shift_to_origin

!!!! subroutines used if the peptide side chain is coarse-grained

subroutine load_res_params_to_array_cg(group, group_para, atom_offset, res_i, cg_flag)
!load parameters for peptide, using coarse-grained bead at beta-carbon if cg_flag is 0
implicit none
integer                         :: natom, atom_offset
integer                         :: res_i, j, cg_flag
type(groupdetails)              :: group(:)
type(energyparameters)          :: group_para(:)

res_params_flags(res_i) = 0
natom = 0
do j=1, group(res_i)%cnum1 
    natom=natom+1
    epsion_pep(natom, res_i)=group_para(res_i)%epsion1(j)
    r_pep(natom, res_i)=group_para(res_i)%r1(j)
    charge_pep(natom, res_i)=group_para(res_i)%charge1(j)
    rborn_pep(natom, res_i)=group_para(res_i)%rborn1(j)
    fs_pep(natom, res_i)=group_para(res_i)%fs1(j)
    dielecons_pep(natom, res_i)=group_para(res_i)%dielecons1(j)
    atomid_pep(natom, res_i)=atom_offset+group_para(res_i)%atomid1(j)
enddo

if (cg_flag.eq.0) then !we are not coarse-graining this residue's sidechain
    do j=1, group(res_i)%cnum2
        natom=natom+1
        epsion_pep(natom, res_i)=group_para(res_i)%epsion2(j)
        r_pep(natom, res_i)=group_para(res_i)%r2(j)
        charge_pep(natom, res_i)=group_para(res_i)%charge2(j)
        rborn_pep(natom, res_i)=group_para(res_i)%rborn2(j)
        fs_pep(natom, res_i)=group_para(res_i)%fs2(j)
        dielecons_pep(natom, res_i)=group_para(res_i)%dielecons2(j)
        atomid_pep(natom, res_i)=atom_offset+group_para(res_i)%atomid2(j)
    enddo
else !we are coarse graining the sidechain, so load parameters for the coarse-grained bead
    natom=natom+1
    epsion_pep(natom, res_i)=cg_epsilon 
    r_pep(natom, res_i)=cg_r 
    charge_pep(natom, res_i)= cg_q 
    rborn_pep(natom, res_i)=cg_rborn 
    fs_pep(natom, res_i)=cg_f 
    dielecons_pep(natom, res_i)=cg_dielec
    atomid_pep(natom, res_i)=atom_offset+group_para(res_i)%atomid2(1)
endif

do j=1, group(res_i)%cnum3
    natom=natom+1
    epsion_pep(natom, res_i)=group_para(res_i)%epsion3(j)
    r_pep(natom, res_i)=group_para(res_i)%r3(j)
    charge_pep(natom, res_i)=group_para(res_i)%charge3(j)
    rborn_pep(natom, res_i)=group_para(res_i)%rborn3(j)
    fs_pep(natom, res_i)=group_para(res_i)%fs3(j)
    dielecons_pep(natom, res_i)=group_para(res_i)%dielecons3(j)
    atomid_pep(natom, res_i)=atom_offset+group_para(res_i)%atomid3(j)
enddo

!update atom offset
atom_offset = atom_offset + natom

end subroutine load_res_params_to_array_cg

subroutine load_coords_single_cg(group, res_i, cg_flag)
implicit none
integer                         :: natom
integer                         :: res_i, j, cg_flag
type(groupdetails)              :: group(:)

natom = 0
do j=1, group(res_i)%cnum1  
    natom=natom+1
    mdcrd_pep(:, natom, res_i)=group(res_i)%coo1(:,j)
enddo

sc_starts(res_i) = natom+1
if (cg_flag.eq.0) then !store coordinates for all atoms in the sidechain
    do j=1, group(res_i)%cnum2
        natom=natom+1
        mdcrd_pep(:,natom, res_i)=group(res_i)%coo2(:,j)
    enddo
else !we are coarse-graining the sidechain, so only store coordinates of the beta-carbon
    do j=1, group(res_i)%cnum2
        if (group(res_i)%atype2(j).eq."CB") then
            natom=natom+1
            mdcrd_pep(:,natom, res_i)=group(res_i)%coo2(:,j)
            exit
        endif
    enddo
endif
sc_ends(res_i) = natom

do j=1, group(res_i)%cnum3
    natom=natom+1
    mdcrd_pep(:,natom, res_i)=group(res_i)%coo3(:,j)
enddo

res_ends(res_i)=natom

end subroutine load_coords_single_cg

subroutine load_peptide_info_cg(group_pep, para_pep, cg_flags)
implicit none
integer                         :: res_i, cg_flags(pep_res), atom_offset
type(groupdetails)              :: group_pep(pep_res)
type(energyparameters)          :: para_pep(pep_res)

!call load_res_cutoffs(group_pep, cg_flags)
atom_offset = 0
do res_i=1, pep_res
    if (res_coords_flags(res_i).eq.1) then 
        call load_coords_single_cg(group_pep, res_i, cg_flags(res_i))
        res_coords_flags(res_i) = 1 !if we are reloading coordinates, then also need to recalculate pairwise distances. Do this in a separate loop to ensure the correct coordinates are used
    endif
    if (res_params_flags(res_i).eq.1) then
        call load_res_params_to_array_cg(group_pep,para_pep, atom_offset, res_i, cg_flags(res_i))
    endif
enddo
atom_num_pep = res_ends(pep_res)

do res_i=1, pep_res
    if (res_coords_flags(res_i).eq.1) then 
        call calc_pairwise_distances(res_i)
        res_coords_flags(res_i) = 0
    endif
enddo

if (atom_links_flag.eq.1) then
    !call atom_links(group_pep, cg_flags)
    atom_links_flag = 0
endif

end subroutine load_peptide_info_cg

end module utilities