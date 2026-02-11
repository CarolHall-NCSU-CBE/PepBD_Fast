module advanced_function

use datatypes
use sys_vars
use math
use utilities
use input
use database
use energy_calculation

contains

subroutine replace_extra_tryptophans(group_pep, para_pep, backbone_backup)
implicit none
integer                     :: non_trp_count=0, trp_locs(40), non_trp_locs(40) 
integer                     :: i, j, k, num_over, index_trp=0, flag, flag1, rotanum, feedback
integer                     :: res_i
type(groupdetails)          :: group_pep(pep_res)
real                        :: ran
character*4                 :: group_name(3), aminoacid_name_1
type(databackup)            :: backbone_backup(pep_res)
type(energyparameters)      :: para_pep(pep_res)

!calculate number of tryptophans in mutable peptide residues
trp_count = 0
do i=1, num_pep_mutate_sites
    res_i = pep_mutate_sites(i)
    if (group_pep(res_i)%gtype == "NTRP".or.group_pep(res_i)%gtype == "TRP".or.group_pep(res_i)%gtype == "CTRP") then
        trp_locs(trp_count+1) = res_i
        trp_count = trp_count + 1
    else
        non_trp_locs(non_trp_count+1) = res_i
        non_trp_count = non_trp_count + 1
    endif
enddo

num_over = trp_count - trp_limit
Tgroup_pep = group_pep
do i=1, num_over
   !pick a tryptophan randomly and replace with a valine (use valine since it is of same hydation category as tryptophan, and its small side chain ideally shouldn't have overlaps)
   call RANDOM_NUMBER(ran)
   index_trp=int(ran*trp_count-1.0e-3)+1
   if (index_trp.gt.trp_count) index_trp=trp_count

   flag=0

   call groupinfo("VAL ", group_name, flag1, trp_locs(index_trp))
   aminoacid_name_1=group_name(flag1)
   call load_rotamer_from_library(trp_locs(index_trp), Tgroup_pep, aminoacid_name_1, rotanum, aa_group_i)

    do j=1, rotanum
        call residue_replace(trp_locs(index_trp), group_pep, backbone_backup, j, aa_group_i, Tgroup_pep)
        if (j.eq.1) call load_res_params_from_library(Tgroup_pep, para_pep, trp_locs(index_trp), aa_lib, 3*num_AAs_total) 
        call check_overlap(0, i, 0, Tgroup_pep, para_pep, feedback)

        if(feedback==1) then
            !once we find a rotamer without steric clashes, accept the transplant and move on after updating tryptophan info
            group_pep=Tgroup_pep
            non_trp_locs(non_trp_count+1) = trp_locs(index_trp)
            do k=index_trp, trp_count-1
                trp_locs(k) = trp_locs(k+1)
            enddo
            trp_count = trp_count - 1
            non_trp_count = non_trp_count + 1
            goto 10
        endif
    enddo

    !if we reach this part, then we couldn't replace the tryptophan with valine
    ! I don't expect this to happen often; will create solution if it becomes a problem.
    write(*,"(A)") "Unable to replace tryptophan with valine! Terminating program."
    stop
   10 continue
enddo

return
end subroutine replace_extra_tryptophans

subroutine replace_excluded_AAs(group_pep, para_pep, backbone_backup)
implicit none 
integer                 :: i, j, k, l, flag, rotanum, feedback
integer                 :: res_j
character*4             :: group_name(3), current_AA, new_AA, new_AA_options(20)
integer                 :: hyd_cat, new_hyd, num_replacements, replacement_types(20)
type(energyparameters)  :: para_pep(pep_res)
type(databackup)        :: backbone_backup(pep_res)
type(groupdetails)      :: group_pep(pep_res) 

Tgroup_pep = group_pep
do i=1,num_ex_AAs
   do j=1, num_pep_mutate_sites
        res_j = pep_mutate_sites(j)
        if (res_j.eq.1 .or. res_j.eq.pep_res) current_AA = group_pep(res_j)%gtype(2:4)

        if (current_AA(1:3).eq.excluded_AAs(i)) then
            !find type of amino acid that is in exclusion list
            call find_hydration_category(current_AA(1:3), hyd_cat)

            !find possible replacements for amino acids
            replacement_types = 0

            !first type of replacement is amino acids of same type
            num_replacements = num_AAs_available(hyd_cat)
            new_AA_options(1:num_replacements) = AAs_available(1:num_replacements,hyd_cat)
            replacement_types(1:num_replacements) = hyd_cat

            !now go through all other hydration categories and append to list, if possible
            do k=1,6
                if (k.ne.hyd_cat.and.above_hyd(k).lt.0) then
                    new_AA_options(num_replacements+1: num_replacements+num_AAs_available(k)) = AAs_available(1:num_AAs_available(k),k)
                    replacement_types(num_replacements+1: num_replacements+num_AAs_available(k)) = k
                    num_replacements = num_replacements + num_AAs_available(k)
                endif
            enddo

            !now go through replacement AA options one at a time and try replace amino acid. Stop once a good replacement is found
            do k=1, num_replacements
                new_AA = new_AA_options(k)
                call groupinfo(new_AA, group_name, flag, res_j)
                new_AA = group_name(flag)
                call load_rotamer_from_library(j, Tgroup_pep, new_AA, rotanum, aa_group_i)

                do l=1, rotanum
                    call residue_replace(res_j, group_pep, backbone_backup, l, aa_group_i, Tgroup_pep)
                    if (l.eq.1) then
                        call load_res_params_from_library(Tgroup_pep, para_pep, j, aa_lib, 3*num_AAs_total) !loads the force field parameters for new residue
                    endif
                    call check_overlap(0, res_j, 0, Tgroup_pep, para_pep, feedback)
                    if(feedback==1) then
                        !once we find a rotamer without steric clashes, accept the transplant and move on after updating tryptophan info
                        group_pep=Tgroup_pep
                        cur_hyd(hyd_cat) = cur_hyd(hyd_cat) - 1
                        above_hyd(hyd_cat) = above_hyd(hyd_cat) - 1
                        below_hyd(hyd_cat) = below_hyd(hyd_cat) + 1

                        new_hyd = replacement_types(k)
                        cur_hyd(new_hyd) = cur_hyd(new_hyd) + 1
                        above_hyd(new_hyd) = above_hyd(new_hyd) + 1
                        below_hyd(new_hyd) = below_hyd(new_hyd) - 1
                        goto 11
                    endif
                enddo
            enddo

            !If we get here, then none of the replacements worked. Don't expect this to happen often.
            write(*,"(A)") "Unable to remove all excluded amino acids from the peptide prior to design! Terminating program."
            stop

        endif

    11  continue      

   enddo
enddo

return
end subroutine replace_excluded_AAs

subroutine fit_to_hydration_range(group_pep, para_pep, backbone_backup)
!NOTE: this subroutine can almost certainly be improved to make sure it always finds a solution, but it seems to be working for all cases so far
implicit none
integer                 :: replacement_rounds, i, j, k, l, flag
integer                 :: above_count, below_count, rotanum, feedback
integer                 :: pep_hyd_array(pep_res, 6), above_types(pep_res), below_types(pep_res)
integer                 :: insert_hyd_types(20), replace_hyd_types(20), hyd_incr, hyd_decr
character*4             :: AA_names(20)
type(groupdetails)      :: group_pep(pep_res), res_backup
type(databackup)        :: backbone_backup(pep_res)
integer                 :: above_vs_below_flag !1 if pos > neg, 0 if pos < neg
integer                 :: insert_options, replace_options, replace_locs(pep_res)
type(energyparameters)  :: para_pep(pep_res), para_backup

!calculate current hydration properties of the peptide
call calc_peptide_hydration_props(group_pep, pep_hyd_array)

!figure out total count of residues above/below hydration limit
above_count=0
below_count=0
do i=1,6
    if (above_hyd(i).gt.0) then
        above_types(1+above_count:above_count+above_hyd(i)) = i
        above_count = above_count + above_hyd(i)
    elseif (below_hyd(i).gt.0) then
        below_types(1+below_count:below_count+below_hyd(i)) = i
        below_count = below_count + below_hyd(i)
    endif
enddo

!figure out if we are more above the limit than below the limit
if (above_count >= below_count) then
   replacement_rounds = above_count
   above_vs_below_flag = 1
else      
   replacement_rounds = below_count
   above_vs_below_flag = 0
endif

!Loop that actually replaces amino acids that are outside the allowable hydration range
do i=1, replacement_rounds

    !create array of replacement locations, and replacement options
    insert_options = 0
    replace_options = 0
    if (above_vs_below_flag.eq.1) then !there are more amino acids over hydration limit than under
        above_count = above_count - 1
        replace_hyd_types = above_types(i)
        replace_options = cur_hyd(above_types(i))
        replace_locs(1:replace_options) = pep_hyd_array(1:cur_hyd(above_types(i)),above_types(i))

        !select replacement residue types 
        if (below_count.gt.0) then  !selecting from residue type that is below hydration limit (first priority)
            insert_hyd_types = below_types(i)
            insert_options = num_AAs_available(below_types(i))
            below_count = below_count - 1
            AA_names(1:insert_options) = AAs_available(1:insert_options,below_types(i))
        else !selecting random type that can be increased by 1 without being over hydration limit
            do j=1,6 !iterate through all hydration types and see which ones can be increased by 1 without exceeding hydration limits
                if (above_hyd(j) < 0) then
                AA_names(insert_options+1:insert_options+num_AAs_available(j)) = AAs_available(1:num_AAs_available(j),j)
                insert_hyd_types(insert_options+1:insert_options+num_AAs_available(j)) = j
                insert_options = insert_options + num_AAs_available(j)
                endif
            enddo
        endif

    else !there are more amino acids over hydration limit than under
        !select residue that is to be added
        below_count = below_count - 1
        insert_options = num_AAs_available(below_types(i))
        AA_names(1:insert_options) = AAs_available(1:insert_options,below_types(i))
        insert_hyd_types = below_types(i)

        !select residue that is to be replaced by...  
        if (above_count.gt.0) then !selecting from residue type that is over hydration limit (first priority)
            replace_hyd_types = above_types(i)
            above_count = above_count - 1
            replace_options = cur_hyd(above_types(i))
            replace_locs(1:replace_options) = pep_hyd_array(:,above_types(i))
        else !selecting random type that can be decreased by 1 without being under hydration limit
            replace_options = 0
            do j=1,6 !iterate through all hydration types and see which ones can be decreased by 1 without exceeding hydration limits
                if (below_hyd(j) < 0) then
                    replace_hyd_types(replace_options+1:replace_options+cur_hyd(j)) = j
                    replace_locs(replace_options+1:replace_options+cur_hyd(j)) = pep_hyd_array(1:cur_hyd(j), j)
                    replace_options = replace_options + cur_hyd(j)
                endif
            enddo
        endif
    endif

    flag=0
    l=1

    !now attempt to do the replacement, accepting the first one that suceeds 
    do while(l<=replace_options) !iterate through all members of amino acid type(s) that is to be replaced, stopping once one works
        para_backup = para_pep(replace_locs(l)) !store energy parameters of amino acid being replaced
        res_backup = group_pep(replace_locs(l))
        j=1
        do while(j<=insert_options) !try replacing with all possible amino acids in the replacement group type(s), stopping once one works
            if (replace_locs(l).eq.1) then
                AA_name_i = 'N' // AA_names(j)(1:3)
            elseif (replace_locs(l).eq.pep_res) then
                AA_name_i = 'C' // AA_names(j)(1:3)
            else
                AA_name_i = AA_names(j)
            endif

            call load_rotamer_from_library(replace_locs(l), group_pep, AA_name_i, rotanum, aa_group_i)
            do k=1, rotanum !go through all rotamers of replacement amino acid to see if one can fit without steric clash with receptor or peptide
                call residue_replace_inplace(replace_locs(l), group_pep, backbone_backup, aa_group_i(k))
                if (k.eq.1) call load_res_params_from_library(group_pep, para_pep, replace_locs(l), aa_lib, 3*num_AAs_total) !loads the energy parameters for replacement amino acid
                call check_overlap(0, replace_locs(l), 0, group_pep, para_pep, feedback)
                if(feedback==1) then !replacement was successful!
                    hyd_decr = replace_hyd_types(l)
                    hyd_incr = insert_hyd_types(j)
                    flag=1
                    goto 10
                endif
            enddo
            j=j+1
        enddo

        !If this point is reached, then thereplacement not successful. Restore energy parameters of old residue and go to a new replacement location
        para_pep(replace_locs(l)) = para_backup
        group_pep(replace_locs(l)) = res_backup
        l=l+1
    enddo

    10  continue

    if(flag==1) then
        !now fix pep_hyd_arrays so the amino acid types are correct
        pep_hyd_array(cur_hyd(hyd_incr)+1, hyd_incr) = replace_locs(l)

        do k=1, cur_hyd(hyd_decr)
            if (pep_hyd_array(k,hyd_decr).eq.replace_locs(l)) then
                pep_hyd_array(k,hyd_decr) = pep_hyd_array(cur_hyd(hyd_decr),hyd_decr)
            endif
        enddo

        !update hydration properties
        cur_hyd(hyd_decr)=cur_hyd(hyd_decr) - 1
        cur_hyd(hyd_incr)=cur_hyd(hyd_incr) + 1 

        above_hyd(hyd_incr) = above_hyd(hyd_incr) + 1
        below_hyd(hyd_incr) = below_hyd(hyd_incr) - 1

        above_hyd(hyd_decr) = above_hyd(hyd_decr) - 1
        below_hyd(hyd_decr) = below_hyd(hyd_decr) + 1
    else
        write(*,"(A)") "Unable to make substitution to satisfy hydration properties without a steric clash!" 
        write(*,"(A)") "Either adjust the hydration properties to permit this amino acid, or provide a different staring structure!"
        stop
    endif
enddo

return
end subroutine fit_to_hydration_range

subroutine dihedral_gradient(group_pep, para_pep, res_i, sc_coords_orig, num_sc_angles, sc_groups, &
    sc_pivots, index, delta_chi, GB_flag, CA, energy_forward, energy_backward, gradient, efunction)
implicit none
integer                                         :: num_sc_angles, sc_groups(6), sc_pivots(6)
integer                                         :: i, res_i, GB_flag
real                                            :: delta_chi
real                                            :: CA(3)
character*4                                     :: efunction    
double precision                                :: energy_forward(:), energy_backward(:), energy_arr(6)
double precision                                :: gradient(:,:)
type(groupdetails)                              :: group_pep(pep_res)
type(index4sidechain)                           :: index(60)
type(conformer4sidechain)                       :: sc_coords(6), sc_coords_orig(6)
type(energyparameters)                          :: para_pep(:)

do i=1, num_sc_angles !for each dihedral angle (i.e. "num_sc_angles"), will calculate energy change due to increasing dihedral by this amount
    sc_coords=sc_coords_orig !reset coordinates of sidechain to original values
    call sidechain_rotation_4_gradient(num_sc_angles, i, sc_groups, delta_chi, sc_coords, CA, group_pep, sc_pivots, index, res_i) !perform rotation of sidechain
    res_coords_flags(res_i) = 1
    if (efunction .eq. 'RES') then
        call bindingenergy_singleRes(group_pep, para_pep, res_i, GB_flag, energy_forward(i)) !get energy at new sidechain position
    elseif (efunction .eq. 'FULL') then
        call bindingenergy_full(group_pep, para_pep, energy_arr)
        energy_forward(i) = energy_arr(1)
    endif
enddo

!will now repeat the entire process, but with a negative angle change
do i=1, num_sc_angles
    sc_coords=sc_coords_orig !reset coordinates of sidechain to original values
    call sidechain_rotation_4_gradient(num_sc_angles, i, sc_groups, -delta_chi, sc_coords, CA, group_pep, sc_pivots, index, res_i) !perform rotation of sidechain
    res_coords_flags(res_i) = 1
    if (efunction .eq. 'RES') then
        call bindingenergy_singleRes(group_pep, para_pep, res_i, GB_flag, energy_backward(i))
    elseif (efunction .eq. 'FULL') then
        call bindingenergy_full(group_pep, para_pep, energy_arr)
        energy_backward(i) = energy_arr(1)
    endif
enddo

!calculate numerical derivative for each dihedral angle
gradient(1:num_sc_angles,1) = (energy_forward(1:num_sc_angles)-energy_backward(1:num_sc_angles))/(2*delta_chi)

end subroutine dihedral_gradient

subroutine CONROT_center(group_pep, original_pep, backbone_backup, ran_resi, phipsi_num, &
            CONROT_candidates, backbone_backup_candidates)
implicit none
integer                     :: ran_resi(3), atom_i, psi_i, j, k, count, res_i
integer                     :: phipsi_num, psi_num, H, feedback, flag
real                        :: C0(3), N1(3), CA1(3), C1(3), N2(3), CA2(3), C2(3) 
real                        :: N3(3), CA3(3), C3(3), N4(3), CA3_target(3)
real                        :: C10_temp(3), N1_temp(3), CA1_temp(3), C1_temp(3), N12_temp(3)
real                        :: C20_temp(3), N2_temp(3), CA2_temp(3), C2_temp(3), N22_temp(3)
real                        :: C30_temp(3), N3_temp(3), CA3_temp(3)
real                        :: c11, c22, c33, c44, dist, rmsd, ran2
real                        :: omg1, omg2, theta_omg0, theta_phi1, theta_psi1 
real                        :: theta_omg1, theta_phi2, theta_psi2, theta_omg2
real                        :: l_omg0, l_phi1, l_psi1, l_omg1, l_phi2, l_psi2, l_omg2, l_phi3
real                        :: U_phi(3), U_psi(3), U_omg(3), U_omg0(3), U_phi1(3), U_psi1(3)
real                        :: U_omg1(3), U_phi2(3), U_psi2(3), U_omg2(3), U_phi3(3)
real                        :: Lomg1(3), Lomg2(3), Q_omg1(3), Q_omg2(3), e(3), t(3) 
real                        :: t_prime(3), q2(3), q2_prime(3), m(3), n(3)
real                        :: Tlab(3,3), Tlab_inverse(3,3), Tphi1(3,3), Tpsi1(3,3), Tomg1(3,3)
real                        :: r_CA_N(3), r1(3), r1_old(3), r1_new(3), r_old_temp(3), r_new_temp(3)
real                        :: delta_theta, theta_old_temp, theta_new_temp
real                        :: delta_phi, phi1_old, phi1, phi2, phi(2), psi(2), psi1(2)
real                        :: phi1_temp, psi1_temp, phi2_temp, psi2_temp, phi3_temp, psi3_temp
type(groupdetails)          :: group_pep(pep_res), original_pep(pep_res), CONROT_candidates(pep_res, 20), Tgroup(pep_res), Tgroup_new(pep_res)
type(databackup)            :: backbone_backup(pep_res), backbone_backup_candidates(pep_res, 20) 
type(databackup)            :: Tbackbone_backup(pep_res), Tbackbone_backup_new(pep_res)

Tgroup=group_pep
Tbackbone_backup=backbone_backup

phipsi_num=0

!get coordinates of the N, CA, C and atoms in the first pivot
do atom_i=1, Tgroup(ran_resi(1))%cnum1
   if(Tgroup(ran_resi(1))%atype1(atom_i)=="N") then
      N1=Tgroup(ran_resi(1))%coo1(:,atom_i)
   elseif(Tgroup(ran_resi(1))%atype1(atom_i)=="CA") then
      CA1=Tgroup(ran_resi(1))%coo1(:,atom_i)
   endif
enddo
do atom_i=1, Tgroup(ran_resi(1))%cnum3
   if(Tgroup(ran_resi(1))%atype3(atom_i)=="C") then
      C1=Tgroup(ran_resi(1))%coo3(:,atom_i)
   endif
enddo

U_phi1=CA1-N1 !vector between CA1 and N1 (axis for phi angles)
U_psi1=C1-CA1 !vector between C1 and CA1 (axis for psi angles)
call normalize_vector(U_phi1)
call normalize_vector(U_psi1)

theta_phi1=acosd(dot_product(U_phi1, U_psi1)) !get phi1 angle
Tlab(1,:)=U_phi1(:)

Tlab(3,1)=(U_phi(2)*U_psi(3)-U_phi(3)*U_psi(2))/sind(theta_phi1)
Tlab(3,2)=(U_phi(3)*U_psi(1)-U_phi(1)*U_psi(3))/sind(theta_phi1)
Tlab(3,3)=(U_phi(1)*U_psi(2)-U_phi(2)*U_psi(1))/sind(theta_phi1)

Tlab(2,1)=Tlab(3,2)*Tlab(1,3)-Tlab(3,3)*Tlab(1,2)
Tlab(2,2)=Tlab(3,3)*Tlab(1,1)-Tlab(3,1)*Tlab(1,3)
Tlab(2,3)=Tlab(3,1)*Tlab(1,2)-Tlab(3,2)*Tlab(1,1)

Tlab_inverse=transpose(Tlab)

!get angle between 60 and 74 (where delta_theta is between -4 and 4)
count=0
do while(count.le.20)
    call RANDOM_NUMBER(ran2)
    delta_theta=ran2*8.0-4.0
    if((theta_phi1+delta_theta).ge.60.0.and.(theta_phi1+delta_theta).le.74.0) exit
    count=count+1
    if(count.eq.21) goto 20
enddo

!I'm not sure why this rotation is performed
do res_i=ran_resi(1), ran_resi(3)
    if(res_i.ne.ran_resi(1)) then
        do atom_i=1, Tgroup(res_i)%cnum1
            r_old_temp=Tgroup(res_i)%coo1(:,atom_i)-CA1
            r1_old=matmul(Tlab, r_old_temp)
            theta_old_temp=acosd(r1_old(1)/sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2)))
            if(r1_old(2).lt.0.0) then
                theta_old_temp=360.00-theta_old_temp
            endif
            theta_new_temp=theta_old_temp+delta_theta
            r1_new(1)=sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2))*cosd(theta_new_temp)
            r1_new(2)=sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2))*sind(theta_new_temp)
            r1_new(3)=r1_old(3)
            r_new_temp=matmul(Tlab_inverse, r1_new)
            Tgroup(res_i)%coo1(:,atom_i)=r_new_temp(1)+CA1
        enddo

        do atom_i=1, Tgroup(res_i)%cnum2
            r_old_temp=Tgroup(res_i)%coo2(:,atom_i)-CA1
            r1_old=matmul(Tlab, r_old_temp)
            theta_old_temp=acosd(r1_old(1)/sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2)))
            if(r1_old(2).lt.0.0) then
                theta_old_temp=360.00-theta_old_temp
            endif
            theta_new_temp=theta_old_temp+delta_theta
            r1_new(1)=sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2))*cosd(theta_new_temp)
            r1_new(2)=sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2))*sind(theta_new_temp)
            r1_new(3)=r1_old(3)
            r_new_temp=matmul(Tlab_inverse, r1_new)
            Tgroup(res_i)%coo2(:,atom_i)=r_new_temp+CA1
        enddo

        r_old_temp=Tbackbone_backup(res_i)%coo-CA1
        r1_old=matmul(Tlab, r_old_temp)
        theta_old_temp=acosd(r1_old(1)/sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2)))
        if(r1_old(2).lt.0.0) then
            theta_old_temp=360.00-theta_old_temp
        endif
        theta_new_temp=theta_old_temp+delta_theta
        r1_new(1)=sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2))*cosd(theta_new_temp)
        r1_new(2)=sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2))*sind(theta_new_temp)
        r1_new(3)=r1_old(3)
        r_new_temp=matmul(Tlab_inverse, r1_new)
        Tbackbone_backup(res_i)%coo=r_new_temp+CA1
    endif

    if(res_i.ne.ran_resi(3)) then
        do atom_i=1, Tgroup(res_i)%cnum3
            r_old_temp=Tgroup(res_i)%coo3(:,atom_i)-CA1
            r1_old=matmul(Tlab, r_old_temp)
            theta_old_temp=acosd(r1_old(1)/sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2)))
            if(r1_old(2).lt.0.0) then
                theta_old_temp=360.00-theta_old_temp
            endif
            theta_new_temp=theta_old_temp+delta_theta
            r1_new(1)=sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2))*cosd(theta_new_temp)
            r1_new(2)=sqrt(r1_old(1)*r1_old(1)+r1_old(2)*r1_old(2))*sind(theta_new_temp)
            r1_new(3)=r1_old(3)
            r_new_temp=matmul(Tlab_inverse, r1_new)
            Tgroup(res_i)%coo3(:,atom_i)=r_new_temp+CA1
        enddo
    endif
enddo

!get position of C before N in first pivot
do atom_i=1, Tgroup(ran_resi(1)-1)%cnum3
   if(Tgroup(ran_resi(1)-1)%atype3(atom_i)=="C") then
      C0=Tgroup(ran_resi(1)-1)%coo3(:,atom_i)
      exit
   endif
enddo

!get position of N and alpha carbon in first pivot
do atom_i=1, Tgroup(ran_resi(1))%cnum1
   if(Tgroup(ran_resi(1))%atype1(atom_i)=="N") then
      N1=Tgroup(ran_resi(1))%coo1(:,atom_i)
   elseif(Tgroup(ran_resi(1))%atype1(atom_i)=="CA") then
      CA1=Tgroup(ran_resi(1))%coo1(:,atom_i)
   endif
enddo

!get position of C in first pivot
do atom_i=1, Tgroup(ran_resi(1))%cnum3
   if(Tgroup(ran_resi(1))%atype3(atom_i)=="C") then
      C1=Tgroup(ran_resi(1))%coo3(:,atom_i)
      exit
   endif
enddo

!get position of N and alpha carbon in second pivot
do atom_i=1, Tgroup(ran_resi(2))%cnum1
   if(Tgroup(ran_resi(2))%atype1(atom_i)=="N") then
      N2=Tgroup(ran_resi(2))%coo1(:,atom_i)
   elseif(Tgroup(ran_resi(2))%atype1(atom_i)=="CA") then
      CA2=Tgroup(ran_resi(2))%coo1(:,atom_i)
   endif
enddo

!get position of C in second pivot
do atom_i=1, Tgroup(ran_resi(2))%cnum3
   if(Tgroup(ran_resi(2))%atype3(atom_i)=="C") then
      C2=Tgroup(ran_resi(2))%coo3(:,atom_i)
      exit
   endif
enddo

!get position of N and alpha carbon in third pivot
do atom_i=1, Tgroup(ran_resi(3))%cnum1
   if(Tgroup(ran_resi(3))%atype1(atom_i)=="N") then
      N3=Tgroup(ran_resi(3))%coo1(:,atom_i)
   elseif(Tgroup(ran_resi(3))%atype1(atom_i)=="CA") then
      CA3=Tgroup(ran_resi(3))%coo1(:,atom_i)
   endif
enddo

!get position of C in third pivot
do atom_i=1, Tgroup(ran_resi(3))%cnum3
   if(Tgroup(ran_resi(3))%atype3(atom_i)=="C") then
      C3=Tgroup(ran_resi(3))%coo3(:,atom_i)
      exit
   endif
enddo

!get position of N in residue after third pivot
do atom_i=1, Tgroup(ran_resi(3)+1)%cnum1
   if(Tgroup(ran_resi(3)+1)%atype1(atom_i)=="N") then
      N4=Tgroup(ran_resi(3)+1)%coo1(:,atom_i)
      exit
   endif
enddo

!get bond vectors and bond lengths for all rotations
U_omg0=N1-C0
l_omg0=sqrt(U_omg0(1)**2+U_omg0(2)**2+U_omg0(3)**2)

!calculate bond vectors
U_phi1 = CA1 - N1
U_psi1 = C1  - CA1
U_omg1 = N2  - C1
U_phi2 = CA2 - N2
U_psi2 = C2  - CA2
U_omg2 = N3  - C2
U_phi3 = CA3 - N3

!get bond vector lengths and normalize vectors
call vec_norm(U_phi1, l_phi1); U_phi1 = U_phi1/l_phi1
call vec_norm(U_psi1, l_psi1); U_psi1 = U_psi1/l_psi1
call vec_norm(U_omg1, l_omg1); U_omg1 = U_omg1/l_omg1
call vec_norm(U_phi2, l_phi2); U_phi2 = U_phi2/l_phi2
call vec_norm(U_psi2, l_psi2); U_psi2 = U_psi2/l_psi2
call vec_norm(U_omg2, l_omg2); U_omg2 = U_omg2/l_omg2
call vec_norm(U_phi3, l_phi3); U_phi3 = U_phi3/l_phi3

!get dihedrals for phi1, omega1, and omega2
call calc_dihedral(C0, N1, CA1, C1, phi1_old)
call calc_dihedral(CA1, C1, N2, CA2, omg1)
call calc_dihedral(CA2, C2, N3, CA3, omg2)

!get all other current dihedral angles
theta_omg0=acosd(dot_product(U_omg0, U_phi1))
theta_phi1=acosd(dot_product(U_phi1, U_psi1))
theta_psi1=acosd(dot_product(U_psi1, U_omg1))
theta_omg1=acosd(dot_product(U_omg1, U_phi2))
theta_phi2=acosd(dot_product(U_phi2, U_psi2))
theta_psi2=acosd(dot_product(U_psi2, U_omg2))
theta_omg2=acosd(dot_product(U_omg2, U_phi3))

!get matrix to express coordinates in "lab frame" for first pivot
Tlab(1,:)=U_phi1

Tlab(3,1)=(U_phi(2)*U_omg(3)-U_phi(3)*U_omg(2))/sind(theta_omg0)
Tlab(3,2)=(U_phi(3)*U_omg(1)-U_phi(1)*U_omg(3))/sind(theta_omg0)
Tlab(3,3)=(U_phi(1)*U_omg(2)-U_phi(2)*U_omg(1))/sind(theta_omg0)
Tlab(2,1)=Tlab(3,2)*Tlab(1,3)-Tlab(3,3)*Tlab(1,2)
Tlab(2,2)=Tlab(3,3)*Tlab(1,1)-Tlab(3,1)*Tlab(1,3)
Tlab(2,3)=Tlab(3,1)*Tlab(1,2)-Tlab(3,2)*Tlab(1,1)

!store final target location for the alpha carbon of the third pivot point
do atom_i=1, group_pep(ran_resi(3))%cnum1
   if(group_pep(ran_resi(3))%atype1(atom_i)=="CA") then
      CA3_target=group_pep(ran_resi(3))%coo1(:,atom_i)
   endif
enddo

r_CA_N = CA3_target - N1 !vector point from N in first pivot to alpha carbon in third pivot
r1=matmul(Tlab,r_CA_N) !transform vector into "lab frame" coordinate space
r1 = r1 - l_phi1

!see page 6 of SI for CONROT paper
Lomg1(1)=l_omg1+l_phi2*cosd(theta_omg1)
Lomg1(2)=-l_phi2*sind(theta_omg1)*cosd(omg1)
Lomg1(3)=l_phi2*sind(theta_omg1)*sind(omg1)

Lomg2(1)=l_omg2+l_phi3*cosd(theta_omg2)
Lomg2(2)=-l_phi3*sind(theta_omg2)*cosd(omg2)
Lomg2(3)=l_phi3*sind(theta_omg2)*sind(omg2)

Q_omg1(1)=l_psi1*cosd(theta_psi1)+Lomg1(1)
Q_omg1(2)=l_psi1*sind(theta_psi1)+Lomg1(2)
Q_omg1(3)=Lomg1(3)

Q_omg2(1)=l_psi2*cosd(theta_psi2)+Lomg2(1)
Q_omg2(2)=l_psi2*sind(theta_psi2)+Lomg2(2)
Q_omg2(3)=Lomg2(3)

e(1)=1; e(2)=0; e(3)=0

!test different phi values to see if any lead to an acceptable backbone
do delta_phi = delta_phi_min+delta_phi_step, delta_phi_max, delta_phi_step
    if(abs(delta_phi).le.2.0) goto 10
    phi1=REAL(phi1_old+delta_phi)
    call transformatrix(theta_phi1, phi1, Tphi1)
    t=matmul(transpose(Tphi1), r1)

    t_prime(1)=(t(1)**2+t(2)**2+t(3)**2)+(Q_omg1(1)**2+Q_omg1(2)**2+Q_omg1(3)**2)-(Q_omg2(1)**2+Q_omg2(2)**2+ & 
                Q_omg2(3)**2)-2*t(1)*(cosd(theta_psi1)*Q_omg1(1)+sind(theta_psi1)*Q_omg1(2))

    t_prime(2)=2*t(2)*(cosd(theta_psi1)*Q_omg1(2)-sind(theta_psi1)*Q_omg1(1))+2*t(3)*Q_omg1(3)
    t_prime(3)=2*t(3)*(cosd(theta_psi1)*Q_omg1(2)-sind(theta_psi1)*Q_omg1(1))-2*t(2)*Q_omg1(3)

    c11=t_prime(1)/sqrt(t_prime(2)**2+t_prime(3)**2)
    if(abs(c11).le.1) then
        if(t_prime(3).gt.0) then
            H=0
        else
            H=180
        endif
        psi(1)=atand(t_prime(2)/t_prime(3))-asind(c11)+H
        psi(2)=atand(t_prime(2)/t_prime(3))+asind(c11)-180.0+H
        do j=1, 2
            do while (psi(j).le.(-179.5).or.psi(j).gt.(180.5))
                if(psi(j).le.(-179.5)) then
                psi(j)=psi(j)+360.0
                elseif(psi(j).gt.(180.5)) then
                psi(j)=psi(j)-360.0
                endif
            end do
        enddo

        psi_num=0
        do j=1, 2
            psi_num=psi_num+1
            psi1(psi_num)=psi(j)
        enddo
    else
        goto 10
    endif

    do psi_i=1, psi_num
        call transformatrix(theta_psi1, psi1(psi_i), Tpsi1)
        q2=matmul(transpose(Tpsi1), t)
        q2=q2-Q_omg1
        call transformatrix(theta_omg1, omg1, Tomg1)
        q2_prime=matmul(transpose(Tomg1), q2)

        m(1)=sind(theta_phi2)*(sind(theta_psi2)*Q_omg2(1)-cosd(theta_psi2)*Q_omg2(2))
        m(2)=sind(theta_phi2)*Q_omg2(3)
        m(3)=cosd(theta_phi2)*(cosd(theta_psi2)*Q_omg2(1)+sind(theta_psi2)*Q_omg2(2))-q2_prime(1)
        c22=m(3)/sqrt(m(1)**2+m(2)**2)
        if(abs(c22).le.1) then
            if (m(2).eq.0) then
                psi(1) = 90 - asind(c22)
                psi(2) = -90 + asind(c22)
            else
                if(m(2).gt.0) then
                H=0
                else
                H=180
                endif
                psi(1)=atand(m(1)/m(2))-asind(c22)+H
                psi(2)=atand(m(1)/m(2))+asind(c22)-180.0+H
            endif
            do j=1, 2
                do while (psi(j).le.(-179.5).or.psi(j).gt.(180.5))
                if(psi(j).le.(-179.5)) then
                    psi(j)=psi(j)+360.0
                elseif(psi(j).gt.(180.5)) then
                    psi(j)=psi(j)-360.0
                endif
                end do
            enddo

            do j=1, 2
                n(1)=(sind(theta_phi2)*cosd(theta_psi2)+cosd(theta_phi2)*sind(theta_psi2)*cosd(psi(j)))*Q_omg2(1)
                n(1)=n(1)+(sind(theta_phi2)*sind(theta_psi2)-cosd(theta_phi2)*cosd(theta_psi2)*cosd(psi(j)))*Q_omg2(2)
                n(1)=n(1)-cosd(theta_phi2)*sind(psi(j))*Q_omg2(3)
                n(2)=sind(theta_psi2)*sind(psi(j))*Q_omg2(1)-cosd(theta_psi2)*sind(psi(j))*Q_omg2(2)+cosd(psi(j))*Q_omg2(3)
                n(3)=-q2_prime(2)
                c33=n(3)/sqrt(n(1)**2+n(2)**2)
                c44=q2_prime(3)
                if(abs(c33).le.1) then
                if(n(2).gt.0) then
                    H=0
                else
                    H=180
                endif
                phi(1)=atand(n(1)/n(2))-asind(c33)+H
                phi(2)=atand(n(1)/n(2))+asind(c33)-180.0+H
                do k=1, 2
                    do while (phi(k).le.(-179.5).or.phi(k).gt.(180.5))
                        if(phi(k).lt.(-179.5)) then
                            phi(k)=phi(k)+360.0
                        elseif(phi(k).gt.(180.5)) then
                            phi(k)=phi(k)-360.0
                        endif
                    end do
                enddo

                flag=0
                do k=1, 2
                    if(abs((n(1)*sind(phi(k))+n(2)*cosd(phi(k)))-c44).le.0.005) then
                        phi2=phi(k)
                        flag=1
                    endif
                enddo

                if(flag==0) goto 40
                call backbone_rotation_center_multiangle(Tgroup, Tbackbone_backup, ran_resi, phi1, psi1(psi_i), &
                        phi2, psi(j), Tgroup_new, Tbackbone_backup_new)

                do k=1, Tgroup_new(ran_resi(1)-1)%cnum3
                    if(Tgroup_new(ran_resi(1)-1)%atype3(k)=="C") then
                        C10_temp=Tgroup_new(ran_resi(1)-1)%coo3(:,k)
                    endif
                enddo
                do k=1, Tgroup_new(ran_resi(1))%cnum1
                    if(Tgroup_new(ran_resi(1))%atype1(k)=="N") then
                        N1_temp=Tgroup_new(ran_resi(1))%coo1(:,k)
                    elseif(Tgroup_new(ran_resi(1))%atype1(k)=="CA") then
                        CA1_temp=Tgroup_new(ran_resi(1))%coo1(:,k)
                    endif
                enddo
                do k=1, Tgroup_new(ran_resi(1))%cnum3
                    if(Tgroup_new(ran_resi(1))%atype3(k)=="C") then
                        C1_temp=Tgroup_new(ran_resi(1))%coo3(:,k)
                    endif
                enddo
                do k=1, Tgroup_new(ran_resi(1)+1)%cnum1
                    if(Tgroup_new(ran_resi(1)+1)%atype1(k)=="N") then
                        N12_temp=Tgroup_new(ran_resi(1)+1)%coo1(:,k)
                    endif
                enddo

                do k=1, Tgroup_new(ran_resi(2)-1)%cnum3
                    if(Tgroup_new(ran_resi(2)-1)%atype3(k)=="C") then
                        C20_temp=Tgroup_new(ran_resi(2)-1)%coo3(:,k)
                    endif
                enddo
                do k=1, Tgroup_new(ran_resi(2))%cnum1
                    if(Tgroup_new(ran_resi(2))%atype1(k)=="N") then
                        N2_temp=Tgroup_new(ran_resi(2))%coo1(:,k)
                    elseif(Tgroup_new(ran_resi(2))%atype1(k)=="CA") then
                        CA2_temp=Tgroup_new(ran_resi(2))%coo1(:,k)
                    endif
                enddo
                do k=1, Tgroup_new(ran_resi(2))%cnum3
                    if(Tgroup_new(ran_resi(2))%atype3(k)=="C") then
                        C2_temp=Tgroup_new(ran_resi(2))%coo3(:,k)
                    endif
                enddo
                do k=1, Tgroup_new(ran_resi(2)+1)%cnum1
                    if(Tgroup_new(ran_resi(2)+1)%atype1(k)=="N") then
                        N22_temp=Tgroup_new(ran_resi(2)+1)%coo1(:,k)
                    endif
                enddo

                do k=1, Tgroup_new(ran_resi(3)-1)%cnum3
                    if(Tgroup_new(ran_resi(3)-1)%atype3(k)=="C") then
                        C30_temp=Tgroup_new(ran_resi(3)-1)%coo3(:,k)
                    endif
                enddo
                do k=1, Tgroup_new(ran_resi(3))%cnum1
                    if(Tgroup_new(ran_resi(3))%atype1(k)=="N") then
                        N3_temp=Tgroup_new(ran_resi(3))%coo1(:,k)
                    elseif(Tgroup_new(ran_resi(3))%atype1(k)=="CA") then
                        CA3_temp=Tgroup_new(ran_resi(3))%coo1(:,k)
                    endif
                enddo

                !check if the new backbone bone angles satisfy the ramachandran map
                call calc_dihedral(C10_temp, N1_temp, CA1_temp, C1_temp, phi1_temp)
                call calc_dihedral(N1_temp, CA1_temp, C1_temp, N12_temp, psi1_temp)
                if(rama_map(NINT(phi1_temp),NINT(psi1_temp))==1.or.rama_map(NINT(phi1_temp),NINT(psi1_temp))==2) then
                    call calc_dihedral(C20_temp, N2_temp, CA2_temp, C2_temp, phi2_temp)
                    call calc_dihedral(N2_temp, CA2_temp, C2_temp, N22_temp, psi2_temp)
                    if(rama_map(NINT(phi2_temp),NINT(psi2_temp))==1.or.rama_map(NINT(phi2_temp),NINT(psi2_temp))==2) then

                        !check the target positions are very close to the actual positions (i.e. residues that weren't supposed to move did not actually move)
                        dist=sqrt((CA3_temp(1)-CA3_target(1))**2+(CA3_temp(2)-CA3_target(2))**2+(CA3_temp(3)-CA3_target(3))**2)
                        if(dist.le.(0.05)) then
                            call calc_dihedral(C30_temp, N3_temp, CA3_temp, C3, phi3_temp)
                            call calc_dihedral(N3_temp, CA3_temp, C3, N4, psi3_temp)
                            if(rama_map(NINT(phi3_temp),NINT(psi3_temp))==1.or.rama_map(NINT(phi3_temp),NINT(psi3_temp))==2) then
                                call calc_rmsd(Tgroup_new, original_pep, rmsd)
                                call backbone_rsmd_check(rmsd, feedback) !check RMSD is within allowable range
                                if(feedback==1) then
                                    !all checks passed, so add to possible list!
                                    phipsi_num=phipsi_num+1
                                    do k=1, pep_res
                                        CONROT_candidates(k,phipsi_num)=Tgroup_new(k)
                                        backbone_backup_candidates(k,phipsi_num)%coo=Tbackbone_backup_new(k)%coo
                                    enddo
                                    if(phipsi_num.eq.20) goto 20
                                endif
                            endif
                        endif
                    endif
                endif
                endif
    40                continue
            enddo
        endif
    enddo
10      continue

enddo
20   continue

return
end subroutine CONROT_center

subroutine CONROT_whole(group_pep, original_pep, backbone_backup, ran_resi, phipsi_num, CONROT_candidates, backbone_backup_candidates)
implicit none
integer                         :: ran_resi(3), k
integer                         :: phipsi_num, flag1, flag2
type(groupdetails)              :: group_pep(pep_res), CONROT_candidates(pep_res, 20)
type(databackup)                :: backbone_backup(pep_res), backbone_backup_candidates(pep_res,20)
type(groupdetails)              :: Tgroup1(pep_res), Tgroup2(pep_res), original_pep(pep_res)
type(databackup)                :: Tbackbone_backup1(pep_res), Tbackbone_backup2(pep_res)

phipsi_num=0
call CONROT_N2Cterm(group_pep, original_pep, backbone_backup, ran_resi, flag1, Tgroup1, Tbackbone_backup1)
if(flag1.ne.0) then
    call CONROT_C2Nterm(Tgroup1, original_pep, Tbackbone_backup1, ran_resi, flag2, Tgroup2, Tbackbone_backup2)
    if(flag2.ne.0) then
        phipsi_num=phipsi_num+1
        do k=1, pep_res
            CONROT_candidates(k,phipsi_num)=Tgroup2(k)
            backbone_backup_candidates(k,phipsi_num)%coo=Tbackbone_backup2(k)%coo
        enddo
    endif
endif

call CONROT_C2Nterm(group_pep, original_pep, backbone_backup, ran_resi, flag1, Tgroup1, Tbackbone_backup1)
if(flag1.ne.0) then
    call CONROT_N2Cterm(Tgroup1, original_pep, Tbackbone_backup1, ran_resi, flag2, Tgroup2, Tbackbone_backup2)
    if(flag2.ne.0) then
        phipsi_num=phipsi_num+1
        do k=1, pep_res
            CONROT_candidates(k,phipsi_num)=Tgroup2(k)
            backbone_backup_candidates(k,phipsi_num)%coo=Tbackbone_backup2(k)%coo
        enddo
    endif
endif

return
end subroutine CONROT_whole

subroutine CONROT_Nterm(group_pep, original_pep, backbone_backup, ran_resi, psiphi_num, CONROT_candidates, backbone_backup_candidates)
implicit none
integer                             :: ran_resi(3), i, k, atom_i, res_i
integer                             :: psiphi_num, feedback, Tresinum
real                                :: N30(3), C3(3), CA3(3), N3(3), C32(3)
real                                :: N20(3), C2(3), CA2(3), N2(3), C22(3)
real                                :: rmsd, ran2, delta_psi3, delta_phi3, delta_psi2, delta_phi2
real                                :: psi3, phi3, psi2, phi2, Tpsi3, Tphi3, Tpsi2, Tphi2
type(groupdetails)                  :: group_pep(pep_res), CONROT_candidates(pep_res, 20), Tgroup(pep_res), original_pep(pep_res)
type(databackup)                    :: backbone_backup(pep_res), backbone_backup_candidates(pep_res, 20), Tbackbone_backup(pep_res)

do atom_i=1, group_pep(ran_resi(3)+1)%cnum1
    if(group_pep(ran_resi(3)+1)%atype1(atom_i)=="N") then
        N30=group_pep(ran_resi(3)+1)%coo1(:,k)
    endif
enddo
do atom_i=1, group_pep(ran_resi(3))%cnum3
    if(group_pep(ran_resi(3))%atype3(atom_i)=="C") then
        C3=group_pep(ran_resi(3))%coo3(:,k)
    endif
enddo
do atom_i=1, group_pep(ran_resi(3))%cnum1
    if(group_pep(ran_resi(3))%atype1(atom_i)=="CA") then
        CA3=group_pep(ran_resi(3))%coo1(:,k)
    elseif(group_pep(ran_resi(3))%atype1(atom_i)=="N") then
        N3=group_pep(ran_resi(3))%coo1(:,k)
    endif
enddo
do atom_i=1, group_pep(ran_resi(3)-1)%cnum3
    if(group_pep(ran_resi(3)-1)%atype3(atom_i)=="C") then
        C32=group_pep(ran_resi(3)-1)%coo3(:,k)
    endif
enddo

do atom_i=1, group_pep(ran_resi(2)+1)%cnum1
    if(group_pep(ran_resi(2)+1)%atype1(atom_i)=="N") then
        N20=group_pep(ran_resi(2)+1)%coo1(:,k)
    endif
enddo
do atom_i=1, group_pep(ran_resi(2))%cnum3
    if(group_pep(ran_resi(2))%atype3(atom_i)=="C") then
        C2=group_pep(ran_resi(2))%coo3(:,k)
    endif
enddo
do atom_i=1, group_pep(ran_resi(2))%cnum1
    if(group_pep(ran_resi(2))%atype1(atom_i)=="CA") then
        CA2=group_pep(ran_resi(2))%coo1(:,k)
    elseif(group_pep(ran_resi(2))%atype1(atom_i)=="N") then
        N2=group_pep(ran_resi(2))%coo1(:,k)
    endif
enddo
do atom_i=1, group_pep(ran_resi(2)-1)%cnum3
    if(group_pep(ran_resi(2)-1)%atype3(atom_i)=="C") then
        C22=group_pep(ran_resi(2)-1)%coo3(:,k)
    endif
enddo

call calc_dihedral(N30, C3, CA3, N3, psi3)
call calc_dihedral(C3, CA3, N3, C32, phi3)

call calc_dihedral(N20, C2, CA2, N2, psi2)
call calc_dihedral(C2, CA2, N2, C22, phi2)

psiphi_num=0
Tresinum=ran_resi(3)-ran_resi(1)
do i=1, 20
    if(Tresinum.le.4) then
        call RANDOM_NUMBER(ran2)
        res_i=int(ran2*flavoredregion_number)+1

        Tpsi3=flavored_region(res_i,2)
        Tphi3=flavored_region(res_i,1)

        delta_psi3=Tpsi3-psi3
        delta_phi3=Tphi3-phi3

        call RANDOM_NUMBER(ran2)
        res_i=int(ran2*flavoredregion_number)+1

        Tpsi2=flavored_region(res_i,2)
        Tphi2=flavored_region(res_i,1)

        delta_psi2=Tpsi2-psi2
        delta_phi2=Tphi2-phi2
    else
        call RANDOM_NUMBER(ran2); delta_psi3=ran2*6.9-3.45
        call RANDOM_NUMBER(ran2); delta_phi3=ran2*6.9-3.45
        Tpsi3=psi3+delta_psi3; Tphi3=phi3+delta_phi3
        if(Tpsi3.ge.180.5) then
            Tpsi3=Tpsi3-360.0
            delta_psi3=Tpsi3-psi3
        elseif(Tpsi3.le.(-179.5)) then
            Tpsi3=Tpsi3+360.0
            delta_psi3=Tpsi3-psi3
        endif
        if(Tphi3.ge.180.5) then
            Tphi3=Tphi3-360.0
            delta_phi3=Tphi3-phi3
        elseif(Tphi3.le.(-179.5)) then
            Tphi3=Tphi3+360.0
            delta_phi3=Tphi3-phi3
        endif
        if(rama_map(NINT(Tphi3), NINT(Tpsi3))==0) goto 20

        call RANDOM_NUMBER(ran2); delta_psi2=ran2*10.9-5.45
        call RANDOM_NUMBER(ran2); delta_phi2=ran2*10.9-5.45
        Tpsi2=psi2+delta_psi2; Tphi2=phi2+delta_phi2
        if(Tpsi2.ge.180.5) then
            Tpsi2=Tpsi2-360.0
            delta_psi2=Tpsi2-psi2
        elseif(Tpsi2.le.(-179.5)) then
            Tpsi2=Tpsi2+360.0
            delta_psi2=Tpsi2-psi2
        endif
        if(Tphi2.ge.180.5) then
            Tphi2=Tphi2-360.0
            delta_phi2=Tphi2-phi2
        elseif(Tphi2.le.(-179.5)) then
            Tphi2=Tphi2+360.0
            delta_phi2=Tphi2-phi2
        endif
        if(rama_map(NINT(Tphi2), NINT(Tpsi2))==0) goto 20
    endif

    call backbone_rotation_Nterm_multiangle(group_pep, backbone_backup, ran_resi, delta_psi3, delta_phi3, &
    delta_psi2, delta_phi2, Tgroup, Tbackbone_backup)

    call calc_rmsd(Tgroup, original_pep, rmsd)
    call backbone_rsmd_check(rmsd, feedback)
    if(feedback==1) then
        psiphi_num=psiphi_num+1
        do k=1, pep_res
            CONROT_candidates(k,psiphi_num)=Tgroup(k)
            backbone_backup_candidates(k,psiphi_num)%coo=Tbackbone_backup(k)%coo
        enddo
        if(psiphi_num.eq.number4peptide_candidates) goto 10
    endif
20  continue
enddo
10 continue

return
end subroutine CONROT_Nterm

subroutine CONROT_C2Nterm(group_pep, original_pep,  backbone_backup, ran_resi, flag, Tgroup, Tbackbone_backup)
implicit none
integer                             :: ran_resi(3), i, k
integer                             :: flag, feedback
real                                :: N20(3), C2(3), CA2(3), N2(3), C22(3)
real                                :: rmsd, ran2, delta_psi3, delta_phi3, delta_psi2, delta_phi2
real                                :: psi2, phi2, Tpsi2, Tphi2
type(groupdetails)                  :: group_pep(pep_res), Tgroup(pep_res), original_pep(pep_res)
type(databackup)                    :: backbone_backup(pep_res), Tbackbone_backup(pep_res)

do k=1, group_pep(ran_resi(2)+1)%cnum1
    if(group_pep(ran_resi(2)+1)%atype1(k)=="N") then
        N20=group_pep(ran_resi(2)+1)%coo1(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(2))%cnum3
    if(group_pep(ran_resi(2))%atype3(k)=="C") then
        C2=group_pep(ran_resi(2))%coo3(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(2))%cnum1
    if(group_pep(ran_resi(2))%atype1(k)=="CA") then
        CA2=group_pep(ran_resi(2))%coo1(:,k)
    elseif(group_pep(ran_resi(2))%atype1(k)=="N") then
        N2=group_pep(ran_resi(2))%coo1(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(2)-1)%cnum3
    if(group_pep(ran_resi(2)-1)%atype3(k)=="C") then
        C22=group_pep(ran_resi(2)-1)%coo3(:,k)
    endif
enddo

call calc_dihedral(N20, C2, CA2, N2, psi2)
call calc_dihedral(C2, CA2, N2, C22, phi2)

flag=0
do i=1, 20
    delta_psi3=0.0
    call RANDOM_NUMBER(ran2); delta_phi3=ran2*4.9-2.45
    call RANDOM_NUMBER(ran2); delta_psi2=ran2*6.9-3.45
    call RANDOM_NUMBER(ran2); delta_phi2=ran2*6.9-3.45
    Tpsi2=psi2+delta_psi2; Tphi2=phi2+delta_phi2
    if(Tpsi2.ge.180.5) then
        Tpsi2=Tpsi2-360.0
        delta_psi2=Tpsi2-psi2
    elseif(Tpsi2.le.(-179.5)) then
        Tpsi2=Tpsi2+360.0
        delta_psi2=Tpsi2-psi2
    endif
    if(Tphi2.ge.180.5) then
        Tphi2=Tphi2-360.0
        delta_phi2=Tphi2-phi2
    elseif(Tphi2.le.(-179.5)) then
        Tphi2=Tphi2+360.0
        delta_phi2=Tphi2-phi2
    endif
    if(rama_map(NINT(Tphi2), NINT(Tpsi2))==0) goto 20

    call backbone_rotation_Nterm_multiangle(group_pep, backbone_backup, ran_resi, delta_psi3, delta_phi3, &
    delta_psi2, delta_phi2, Tgroup, Tbackbone_backup)

    call calc_rmsd(Tgroup, original_pep, rmsd)
    call backbone_rsmd_check(rmsd, feedback)
    if(feedback==1) then
        flag=flag+1
        goto 10
    endif
20  continue
enddo
10 continue

return
end subroutine CONROT_C2Nterm

subroutine CONROT_Cterm(group_pep, original_pep, backbone_backup, ran_resi, phipsi_num, &
   CONROT_candidates, backbone_backup_candidates)
implicit none
integer                             :: ran_resi(3), i, k, ic
integer                             :: phipsi_num, feedback, Tresinum
real                                :: C10(3), N1(3), CA1(3), C1(3), N12(3)
real                                :: C20(3), N2(3), CA2(3), C2(3), N22(3)
real                                :: rmsd, ran2, delta_phi1, delta_psi1, delta_phi2, delta_psi2
real                                :: phi1, psi1, phi2, psi2, Tphi1, Tpsi1, Tphi2, Tpsi2
type(groupdetails)                  :: group_pep(pep_res), CONROT_candidates(pep_res, 20), Tgroup(pep_res), original_pep(pep_res)
type(databackup)                    :: backbone_backup(pep_res), backbone_backup_candidates(pep_res, 20), Tbackbone_backup(pep_res)

do k=1, group_pep(ran_resi(1)-1)%cnum3
    if(group_pep(ran_resi(1)-1)%atype3(k)=="C") then
        C10=group_pep(ran_resi(1)-1)%coo3(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(1))%cnum1
    if(group_pep(ran_resi(1))%atype1(k)=="N") then
        N1=group_pep(ran_resi(1))%coo1(:,k)
    elseif(group_pep(ran_resi(1))%atype1(k)=="CA") then
        CA1=group_pep(ran_resi(1))%coo1(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(1))%cnum3
    if(group_pep(ran_resi(1))%atype3(k)=="C") then
        C1=group_pep(ran_resi(1))%coo3(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(1)+1)%cnum1
    if(group_pep(ran_resi(1)+1)%atype1(k)=="N") then
        N12=group_pep(ran_resi(1)+1)%coo1(:,k)
    endif
enddo

do k=1, group_pep(ran_resi(2)-1)%cnum3
    if(group_pep(ran_resi(2)-1)%atype3(k)=="C") then
        C20=group_pep(ran_resi(2)-1)%coo3(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(2))%cnum1
    if(group_pep(ran_resi(2))%atype1(k)=="N") then
        N2=group_pep(ran_resi(2))%coo1(:,k)
    elseif(group_pep(ran_resi(2))%atype1(k)=="CA") then
        CA2=group_pep(ran_resi(2))%coo1(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(2))%cnum3
    if(group_pep(ran_resi(2))%atype3(k)=="C") then
        C2=group_pep(ran_resi(2))%coo3(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(2)+1)%cnum1
    if(group_pep(ran_resi(2)+1)%atype1(k)=="N") then
        N22=group_pep(ran_resi(2)+1)%coo1(:,k)
    endif
enddo

call calc_dihedral(C10, N1, CA1, C1, phi1)
call calc_dihedral(N1, CA1, C1, N12, psi1)
call calc_dihedral(C20, N2, CA2, C2, phi2)
call calc_dihedral(N2, CA2, C2, N22, psi2)

phipsi_num=0
Tresinum=ran_resi(3)-ran_resi(1)
do i=1, 20
    if(Tresinum.le.4) then
        call RANDOM_NUMBER(ran2)
        ic=int(ran2*flavoredregion_number)+1
        Tphi1=flavored_region(ic,1)
        Tpsi1=flavored_region(ic,2)

        delta_phi1=Tphi1-phi1
        delta_psi1=Tpsi1-psi1

        call RANDOM_NUMBER(ran2)
        ic=int(ran2*flavoredregion_number)+1
        Tphi2=flavored_region(ic,1)
        Tpsi2=flavored_region(ic,2)

        delta_phi2=Tphi2-phi2
        delta_psi2=Tpsi2-psi2
    else
        call RANDOM_NUMBER(ran2); delta_phi1=ran2*6.8-3.4
        call RANDOM_NUMBER(ran2); delta_psi1=ran2*6.8-3.4
        Tphi1=phi1+delta_phi1; Tpsi1=psi1+delta_psi1
        if(Tphi1.ge.180.5) then
            Tphi1=Tphi1-360.0
            delta_phi1=Tphi1-phi1
        elseif(Tphi1.le.(-179.5)) then
            Tphi1=Tphi1+360.0
            delta_phi1=Tphi1-phi1
        endif
        if(Tpsi1.ge.180.5) then
            Tpsi1=Tpsi1-360.0
            delta_psi1=Tpsi1-psi1
        elseif(Tpsi1.le.(-179.5)) then
            Tpsi1=Tpsi1+360.0
            delta_psi1=Tpsi1-psi1
        endif
        if(rama_map(NINT(Tphi1), NINT(Tpsi1))==0) goto 20

        call RANDOM_NUMBER(ran2); delta_phi2=ran2*10.8-5.4
        call RANDOM_NUMBER(ran2); delta_psi2=ran2*10.8-5.4
        Tphi2=phi2+delta_phi2; Tpsi2=psi2+delta_psi2
        if(Tphi2.ge.180.5) then
            Tphi2=Tphi2-360.0
            delta_phi2=Tphi2-phi2
        elseif(Tphi2.le.(-179.5)) then
            Tphi2=Tphi2+360.0
            delta_phi2=Tphi2-phi2
        endif
        if(Tpsi2.ge.180.5) then
            Tpsi2=Tpsi2-360.0
            delta_psi2=Tpsi2-psi2
        elseif(Tpsi2.le.(-179.5)) then
            Tpsi2=Tpsi2+360.0
            delta_psi2=Tpsi2-psi2
        endif
        if(rama_map(NINT(Tphi2), NINT(Tpsi2))==0) goto 20
    endif

    call backbone_rotation_Cterm_multiangle(group_pep, backbone_backup, ran_resi, delta_phi1, delta_psi1,  & 
    delta_phi2, delta_psi2, Tgroup, Tbackbone_backup)

    call calc_rmsd(Tgroup, original_pep, rmsd)
    call backbone_rsmd_check(rmsd, feedback)
    if(feedback==1) then
        phipsi_num=phipsi_num+1
        do k=1, pep_res
            CONROT_candidates(k,phipsi_num)=Tgroup(k)
            backbone_backup_candidates(k,phipsi_num)%coo=Tbackbone_backup(k)%coo
        enddo
        if(phipsi_num.eq.number4peptide_candidates) goto 10
    endif
20  continue
enddo
10    continue

return
end subroutine CONROT_Cterm

subroutine CONROT_N2Cterm(group_pep, original_pep, backbone_backup, ran_resi, flag, Tgroup, Tbackbone_backup)
implicit none
integer                         :: ran_resi(3), i, k
integer                         :: flag, feedback
real                            :: C20(3), N2(3), CA2(3), C2(3), N22(3)
real                            :: rmsd, ran2, delta_phi1, delta_psi1, delta_phi2, delta_psi2
real                            :: phi2, psi2, Tphi2, Tpsi2
type(groupdetails)              :: group_pep(pep_res), Tgroup(pep_res), original_pep(pep_res)
type(databackup)                :: backbone_backup(pep_res), Tbackbone_backup(pep_res)

do k=1, group_pep(ran_resi(2)-1)%cnum3
    if(group_pep(ran_resi(2)-1)%atype3(k)=="C") then
        C20=group_pep(ran_resi(2)-1)%coo3(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(2))%cnum1
    if(group_pep(ran_resi(2))%atype1(k)=="N") then
        N2=group_pep(ran_resi(2))%coo1(:,k)
    elseif(group_pep(ran_resi(2))%atype1(k)=="CA") then
        CA2=group_pep(ran_resi(2))%coo1(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(2))%cnum3
    if(group_pep(ran_resi(2))%atype3(k)=="C") then
        C2=group_pep(ran_resi(2))%coo3(:,k)
    endif
enddo
do k=1, group_pep(ran_resi(2)+1)%cnum1
    if(group_pep(ran_resi(2)+1)%atype1(k)=="N") then
        N22=group_pep(ran_resi(2)+1)%coo1(:,k)
    endif
enddo

call calc_dihedral(C20, N2, CA2, C2, phi2)
call calc_dihedral(N2, CA2, C2, N22, psi2)

flag=0
do i=1, 20
    delta_phi1=0.0
    call RANDOM_NUMBER(ran2); delta_psi1=ran2*4.9-2.45
    call RANDOM_NUMBER(ran2); delta_phi2=ran2*6.9-3.45
    call RANDOM_NUMBER(ran2); delta_psi2=ran2*6.9-3.45
    Tphi2=phi2+delta_phi2; Tpsi2=psi2+delta_psi2
    if(Tphi2.ge.180.5) then
        Tphi2=Tphi2-360.0
        delta_phi2=Tphi2-phi2
    elseif(Tphi2.le.(-179.5)) then
        Tphi2=Tphi2+360.0
        delta_phi2=Tphi2-phi2
    endif
    if(Tpsi2.ge.180.5) then
        Tpsi2=Tpsi2-360.0
        delta_psi2=Tpsi2-psi2
    elseif(Tpsi2.le.(-179.5)) then
        Tpsi2=Tpsi2+360.0
        delta_psi2=Tpsi2-psi2
    endif
    if(rama_map(NINT(Tphi2), NINT(Tpsi2)).ne.0) then
        call backbone_rotation_Cterm_multiangle(group_pep, backbone_backup, ran_resi, delta_phi1, delta_psi1, &
        delta_phi2, delta_psi2, Tgroup, Tbackbone_backup)

        call calc_rmsd(Tgroup, original_pep, rmsd)
        call backbone_rsmd_check(rmsd, feedback)
        if(feedback==1) then
            flag=1
            return
        endif
    endif
enddo

return
end subroutine CONROT_N2Cterm

end module advanced_function