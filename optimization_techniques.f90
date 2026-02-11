module optimization_techniques

use datatypes
use sys_vars
use math
use utilities
use pdbfile
use database
use energy_calculation
use advanced_function
use omp_lib

contains

subroutine sidechain_optimization(group_pep, para_pep, res_i, GB_flag, energy_arr_min, efunction)
!Use BFGS algorithm to optimize sidechain of res_i in peptide
implicit none
integer                                             :: num_sc_angles, sc_groups(6), sc_pivots(6)
integer                                             :: i, j, res_i, account_num, flag, trial_count, dihedral_num_options
integer                                             :: stage, GB_flag
real                                                :: delta_chi
double precision                                    :: energy_arr_min(6), error, energy_arr(6)
real                                                :: CA(3)
character*4                                         :: efunction  
double precision                                    :: h2_denominator, h3_denominator
double precision, dimension(:), allocatable         :: energy_forward, energy_backward
double precision, dimension(:,:), allocatable       :: gradient_old, gradient_new
double precision, dimension(:,:), allocatable       :: Hessian_old, Hessian_new
double precision, dimension(:,:), allocatable       :: H2, H3, H31
double precision, dimension(:,:), allocatable       :: d, y
real, dimension(:,:), allocatable                   :: s, Tchi
type(groupdetails)                                  :: group_pep(pep_res), Tgroup_pep(pep_res)
type(index4sidechain)                               :: index(60)
type(conformer4sidechain)                           :: sc_coords_start(6), sc_coords_trial(6), sc_coords_min(6)
type(dihedralparameters)                            :: dihedral
type(energyparameters)                              :: para_pep(:)

!get sidechain info
call sidechain_category(res_i, group_pep, sc_coords_start, num_sc_angles, sc_groups, index, sc_pivots)
call load_sc_dihedral_data_from_library(group_pep(res_i)%gtype, dihedral_num_options, dihedral)
sc_coords_min = sc_coords_start

!allocate memory
allocate(energy_forward(num_sc_angles)); allocate(energy_backward(num_sc_angles))
allocate(gradient_old(num_sc_angles,1)); allocate(gradient_new(num_sc_angles,1))
allocate(Hessian_old(num_sc_angles,num_sc_angles)); allocate(Hessian_new(num_sc_angles,num_sc_angles))
allocate(H2(num_sc_angles,num_sc_angles)); allocate(H3(num_sc_angles,num_sc_angles)); allocate(H31(num_sc_angles,1))
allocate(d(num_sc_angles,1)); allocate(y(num_sc_angles,1)); allocate(s(num_sc_angles,1))
allocate(Tchi(num_sc_angles,1)) 

Tgroup_pep=group_pep !store group data in temporary structure

!search for alpha carbon position in residue
do i=1, Tgroup_pep(res_i)%cnum1
    if(Tgroup_pep(res_i)%atype1(i)=="CA") then
        CA(:)=Tgroup_pep(res_i)%coo1(1:3,i)
    endif
enddo

!determine magnitude of change to side chain angle. big changes used for coarse optimization, small changes used for fine tuning
if (efunction(1:3).eq.'RES') then
    delta_chi=5.0
    stage=0
elseif (efunction(1:4).eq.'FULL') then
    delta_chi=1.0
    stage=1
endif

!get energy of starting side chain conformation
if (efunction(1:3).eq.'RES') then
    energy_arr_min(2:6) = 0; energy_arr(2:6) = 0
    call bindingenergy_singleRes(Tgroup_pep, para_pep, res_i, GB_flag, energy_arr_min(1))
elseif (efunction(1:4).eq.'FULL') then
    call bindingenergy_full(Tgroup_pep, para_pep, energy_arr_min)
endif

s=0.0 !the net "s"tep change for each dihedral angle, accumulated over the entire sidechain optimization process

30   continue

!get numerical derivative of binding energy for each side chain dihedral angle
call dihedral_gradient(Tgroup_pep, para_pep, res_i, sc_coords_start, num_sc_angles, sc_groups, &
sc_pivots, index, delta_chi, GB_flag, CA, energy_forward, energy_backward, gradient_new, efunction)

!initialize Hessian matrix as identity matrix
do i=1, num_sc_angles
    do j=1, num_sc_angles
        if(i==j) then
            Hessian_new(i,j)=1
        else
            Hessian_new(i,j)=0
        endif
    enddo
enddo

!the main loop of BFGS algorithm 
account_num=0 !tracks how often angles exceed the max dihedral change limits 
do while(.true.)
    !set old values to the values generated in previous iteration (used to assess convergence)
    Hessian_old=Hessian_new 
    gradient_old=gradient_new

    !get direction to perform line search
    d=-matmul(Hessian_old, gradient_old)  

    !take steps in this direction until minimum is found
    trial_count=0 !number of steps attempted
    do while(.true.) !the inner loop of BFGS algorithm. Performs linear search to find optimal rotation angle given current search direction
        sc_coords_trial=sc_coords_start !restore to original sidechain values

        Tchi=d*delta_chi !take step along current direction

        !check if changes to the dihedral are within the specified limits defined by current stage
        flag=0
        do i=1, num_sc_angles
            if(Tchi(i,1).gt.delta_chi) then
                Tchi(i,1)=delta_chi
                flag=1
            elseif(Tchi(i,1).lt.-delta_chi) then
                Tchi(i,1)=-delta_chi
                flag=1
            endif
        enddo
        if(flag==1) account_num=account_num+1 !increase counter if dihedral found outside limits

        s=s+Tchi !the new change to dihedrals

        !rotate the entire sidechain by the new dihedral change, then calculate energy
        call sidechain_rotation(num_sc_angles, sc_groups, s(:,1), sc_coords_trial, CA, Tgroup_pep, sc_pivots, index, res_i)
        res_coords_flags(res_i) = 1

        !get energy of starting side chain conformation
        if (efunction(1:3).eq.'RES') then
            call bindingenergy_singleRes(Tgroup_pep, para_pep, res_i, GB_flag, energy_arr(1))
        elseif (efunction(1:4).eq.'FULL') then
            call bindingenergy_full(Tgroup_pep, para_pep, energy_arr)
        endif

        !check if change to dihedrals led to a better binding energy
        if(energy_arr(1) - energy_arr_min(1) < -0.01) then !change to dihedral was an improvement, accept change and keep marching
            energy_arr_min=energy_arr
            sc_coords_min=sc_coords_trial
            trial_count=trial_count+1
        else !score did not improve, so backtrack to previous coordinates and exit inner loop
            if (energy_arr_min(1) < energy_arr(1)) s=s-Tchi 
            exit
        endif
    enddo

    !if we tried to exceed the bounds too many times, then exit (the sidechain is deviating siginificantly from starting rotamer, so it is likely not good)
    if(stage.eq.0 .and. account_num.gt.20) exit
    if(stage.eq.1 .and. account_num.gt.40) exit
    if(trial_count.eq.0) exit  !if we never found a better score during last iteration, then exit because we converged

    !check if we have converged, and exit if we have (convergence happens when magnitude of d (dot product of gradient and Hessian) is very small)
    error=0.0   
    do i=1, num_sc_angles
        error=error+abs(d(i,1))
    enddo
    if(error.lt.0.01) exit 

    !get gradient at new position
    call dihedral_gradient(Tgroup_pep, para_pep, res_i, sc_coords_min, num_sc_angles, sc_groups, &
    sc_pivots, index, delta_chi, GB_flag, CA, energy_forward, energy_backward, gradient_new, efunction)

    !get change in gradient from previous iteration
    y=gradient_new-gradient_old

    !update Hessian per the BFGS algorithm
    H2=matmul(s, transpose(s))
    h2_denominator=0.0
    do i=1, num_sc_angles
        h2_denominator=h2_denominator+s(i,1)*y(i,1)
    enddo

    H3=matmul(Hessian_old, matmul(y, matmul(transpose(y), Hessian_old)))
    H31=matmul(Hessian_old, y)
    h3_denominator=0.0
    do i=1, num_sc_angles
        h3_denominator=h3_denominator+y(i,1)*H31(i,1)
    enddo

    Hessian_new=Hessian_old+H2/h2_denominator-H3/h3_denominator
enddo

if(stage.eq.0 .and. energy_arr_min(1).lt.100.0) then
    !continue optimization with smaller sidechain change
    stage=1
    delta_chi=1.0
    goto 30
endif

!store energy, if a good change to dihedral angles was found
if(stage.eq.0) energy_arr_min(1)=1000.0

!deallocate memory
deallocate(energy_forward); deallocate(energy_backward)
deallocate(gradient_old); deallocate(gradient_new)
deallocate(Hessian_old); deallocate(Hessian_new)
deallocate(H2); deallocate(H3); deallocate(H31)
deallocate(d); deallocate(y); deallocate(s)
deallocate(Tchi)

!store the final coordinates into group
res_coords_flags(res_i) = 1
do i=1, group_pep(res_i)%cnum2
    group_pep(res_i)%coo2(1:3,i)=sc_coords_min(index(i)%class_No)%member(1:3,index(i)%member_No)
enddo

return
end subroutine sidechain_optimization

subroutine find_best_rotamer(res_i, group_pep, para_pep, backbone_backup, aa_group_i, rotanum_i, best_rot_i, AA_name_short_i)
implicit none
integer                     :: i, rotanum_i, res_i, best_rot_i, GB_flag
character*3                 :: AA_name_short_i
character*50                :: pdb_name
double precision            :: energy_arr(6), energy_min
type(energyparameters)      :: para_pep(pep_res)
type(groupdetails)          :: group_pep(pep_res), aa_group_i(40)
type(databackup)            :: backbone_backup(pep_res)

!initialize search parameters
best_rot_i = 0; energy_min = 100

!turn off GB solvent model for rotamer search
GB_flag = 0

!iterate over all rotamers for the residue 
do i=1, rotanum_i
    call residue_replace_inplace(res_i, group_pep, backbone_backup, aa_group_i(i))
    if(i.eq.1) call load_res_params_from_library(group_pep, para_pep, res_i, aa_lib, 3*num_AAs_total)

    if (debug_flag .eq. 1) then
        write(pdb_name, "(A)") "pep"
        call writepdb_pep(group_pep, pdb_name)
    endif

    !if residue is ALA, GLY, or PRO, then skip side chain optimization
    if (AA_name_short_i.eq."ALA" .or. AA_name_short_i.eq."GLY" .or. AA_name_short_i.eq."PRO") then
        call bindingenergy_singleRes(group_pep, para_pep, res_i, GB_flag, energy_arr(1))
        if(energy_arr(1).lt.energy_min) then 
            energy_min = energy_arr(1)
            best_rot_i=i
        endif
    else !perform side chain optimization 
        call sidechain_optimization(group_pep, para_pep, res_i, GB_flag, energy_arr, "RES ")
        if (energy_arr(1) .lt. energy_min) then
            energy_min = energy_arr(1)
            best_rot_i=i
            aa_group_i(i)%coo2 = group_pep(res_i)%coo2 !store optimized rotamer coordinates
        endif
    endif
enddo
return
end subroutine find_best_rotamer

subroutine Eval_1body_energies(group_pep, para_pep, backbone_backup, aa_groups, rot_per_res, GB_flag, net_score, E_i)
implicit none
double precision        :: net_score, best_res_score, best_rot_score, E_i(40,pep_res), energy, energy_arr(6)
integer                 :: res_i, rot_per_res(:), rot_i, GB_flag, num_good_rotamers
type(groupdetails)      :: group_pep(pep_res)
type(groupdetails)      :: aa_groups(:,:)
type(energyparameters)  :: para_pep(pep_res)
type(databackup)        :: backbone_backup(pep_res)

E_i = 0

net_score = 0
do res_i = 1, pep_res !for all residue positions, do...
    if (verbose.eq.1) write(*,"(A,I0)") "Calculating one-body energies for residue ", res_i
    best_res_score = e_keep_sc_cutoff

    !get the name of the residue
    AA_name_i = group_pep(res_i)%gtype(1:4)
    if (res_i.eq.1 .or. res_i.eq.pep_res) AA_name_i = AA_name_i(2:4)
    
    !go through all rotamers and find the one with the lowest interaction energy between itself and the receptor
    best_rot_score=e_keep_sc_cutoff
    num_good_rotamers = 0
    do rot_i=1, rot_per_res(res_i)
        !insert rotamer i into residue i
        call residue_replace_inplace(res_i, group_pep, backbone_backup, aa_groups(rot_i,res_i))

        !optimize sidechain (if applicable) and calculate binding energy
        if (AA_name_i.eq.'ALA' .or. AA_name_i.eq.'GLY' .or. insert_pep_rigor.eq.0) then
            call bindingenergy_oneBody(group_pep, para_pep, res_i, GB_flag, energy)
        else
            call sidechain_optimization(group_pep, para_pep, res_i, GB_flag, energy_arr, "RES ")
            energy = energy_arr(1) !get the energy from the array
            aa_groups(rot_i,res_i)%coo2 = group_pep(res_i)%coo2 !udpate sidechain coordinates in aa_groups to optimized values
        endif

        if (energy.lt.e_keep_sc_cutoff) then !keep rotamer as option if energy is below a threshold value or if rotamers are not being removed
        
            !update rotamer info
            num_good_rotamers = num_good_rotamers + 1
        
            !store updated coordinates of rotamer
            call update_rotamer_coords(aa_groups(num_good_rotamers,res_i), group_pep, res_i)
        
            !store single body energy
            E_i(num_good_rotamers, res_i) = energy
        endif
    enddo

    !check if at least one good rotamer found for residue
    if (num_good_rotamers.eq.0) then
        if (verbose.eq.1) write(*,"(A, I2, A)") "!!!!!! All rotamers at residues at ", res_i, " have a steric overlap with the receptor !!!!!!"
        net_score = net_score + 100000
    else
        !add best rotamer energy to the net score for the peptide
        net_score = net_score + MINVAL(E_i(1:num_good_rotamers, res_i))
    endif


    !Update rotamer count to number that can be inserted without steric overlap with receptor
    rot_per_res(res_i) = num_good_rotamers
enddo

end subroutine Eval_1body_energies

subroutine Eval_2body_energies(group_pep, para_pep, backbone_backup, aa_groups, rot_per_res, GB_flag, E_ij)
implicit none
double precision        :: E_ij(40,40,pep_res,pep_res), energy, energy_arr(6), vdw_energy
integer                 :: res_i, res_j, rot_i, rot_j, rot_per_res(:), GB_flag, overlap_flag
integer                 :: good_rot_check(pep_res)
type(groupdetails)      :: group_pep(pep_res), aa_groups(:,:)
type(energyparameters)  :: para_pep(pep_res)
type(databackup)        :: backbone_backup(pep_res)

E_ij = 0
do res_i = 1, pep_res !for all residues in peptide
    if (verbose.eq.1) write(*,"(A,I0)") "Calculating two-body energies for residue ", res_i
    res_name = trim(group_pep(res_i)%gtype)
    if (res_i.eq.1 .or. res_i.eq.pep_res) res_name = res_name(2:4)
    overlap_flag = 1
    do rot_i=1, max(1,rot_per_res(res_i))  !for all rotamers at this residue (use the max statement since ALA and GLY listed as having 0 rotamers)
        good_rot_check = 0
        if (rot_per_res(res_i).gt.1) call residue_replace_inplace(res_i, group_pep, backbone_backup, aa_groups(rot_i,res_i)) !insert rotamer i into residue i
        do res_j=res_i+1, pep_res !for all other residues in the peptide upstream of current residue 
            do rot_j=1, max(1,rot_per_res(res_j)) !For all possible rotamers at this position, do... NOTE: use max statement to ensure pairwise energy is still calculated for residues with one rotamer option

                !insert rotamer j into residue j
                if (rot_per_res(res_j).gt.1) call residue_replace_inplace(res_j, group_pep, backbone_backup, aa_groups(rot_j,res_j)) 

                !calculate interaction energy between the two residues
                call bindingenergy_twoBody(group_pep, para_pep, res_i, res_j, GB_flag, energy, vdw_energy)

                !check if there is a steric overlap; if so, try to optimize the sidechain to remove the overlap
                if (vdw_energy.gt.1000) then 
                    if (res_name .ne. 'ALA' .and. res_name .ne. 'GLY') then
                        call sidechain_optimization(group_pep, para_pep, res_i, GB_flag, energy_arr, "RES ")
                        energy = energy_arr(1)
                        aa_groups(rot_i,res_i)%coo2 = group_pep(res_i)%coo2 !udpate sidechain coordinates in aa_groups to optimized values
                        call bindingenergy_twoBody(group_pep, para_pep, res_i, res_j, GB_flag, energy, vdw_energy)
                    endif
                endif

                !store energy in matrix
                E_ij(rot_i, rot_j, res_i, res_j) =  energy 
                E_ij(rot_j, rot_i, res_j, res_i)  = energy

                !if energy below threshold, then indicate we found a pair of rotamers between residues with an overlap
                if (energy.lt.e_keep_sc_cutoff) good_rot_check(res_j) = 1
            enddo
        enddo
        !check if current rotamer could be inserted without any steric overlaps
        if (sum(good_rot_check(res_i+1:pep_res)).eq.pep_res-res_i) overlap_flag = 0
        
    enddo
    !check if ANY rotamer could be inserted without any steric overlaps
    if (overlap_flag.eq.1 .and. verbose.eq.1) write(*,"(A, I2, A, I2, A)") "!!!!!! All rotamer pairs between residues ", res_i, " and ", res_j, " have a steric overlap !!!!!!"
enddo

end subroutine Eval_2body_energies

subroutine insert_pep_sequence(group_pep, para_pep, backbone_backup, sequence)
implicit none
integer                     :: rotanum, res_i
character*4                 :: sequence(:)
type(groupdetails)          :: group_pep(pep_res)
type(databackup)            :: backbone_backup(pep_res)
type(energyparameters)      :: para_pep(pep_res)

res_coords_flags = 1
do res_i=1, pep_res
    if (sequence(res_i).ne.group_pep(res_i)%gtype) call load_res_params_from_library(group_pep, para_pep, res_i, aa_lib, 3*num_AAs_total) 

    !insert a random rotamer into the peptide
    call load_rotamer_from_library(res_i, group_pep, sequence(res_i), rotanum, aa_group_i)
    call insert_random_rotamer(group_pep, para_pep, backbone_backup, res_i, aa_group_i, rotanum)
enddo

end subroutine insert_pep_sequence

subroutine insert_random_rotamer(group_pep, para_pep, backbone_backup, res_i, aa_group_i, rotanum)
implicit none
integer                     :: rotanum, rot_i, rot_arr(40)
integer                     :: res_i
double precision            :: energy_arr(6)
type(groupdetails)          :: group_pep(pep_res), aa_group_i(:)
type(databackup)            :: backbone_backup(pep_res)
type(energyparameters)      :: para_pep(pep_res)

!generate random ordering of rotamers
do rot_i=1,rotanum
    rot_arr(rot_i) = rot_i
enddo
call shuffle_array_int(rot_arr(1:rotanum))

!go through list of rotamer options and insert one at at time until one can be inserted without a steric overlap 
do rot_i=1, rotanum
    res_coords_flags(res_i) = 1

    !insert rotamer and optimize it
    call residue_replace_inplace(res_i, group_pep, backbone_backup, aa_group_i(rot_arr(rot_i)))
    call sidechain_optimization(group_pep, para_pep, res_i, solvation_flag, energy_arr, "RES ")
    if (energy_arr(1) .lt. 200) exit !found a good rotamer!
enddo

return
end subroutine insert_random_rotamer

subroutine randomize_peptide_rotamers(group_pep, para_pep, backbone_backup)
implicit none
integer                     :: rotanum, res_i
type(groupdetails)          :: group_pep(pep_res)
type(databackup)            :: backbone_backup(pep_res)
type(energyparameters)      :: para_pep(pep_res)

do res_i=1,pep_res
    call load_rotamer_from_library(res_i, group_pep, group_pep(res_i)%gtype, rotanum, aa_group_i) 
    call insert_random_rotamer(group_pep, para_pep, backbone_backup, res_i, aa_group_i, rotanum)
enddo

end subroutine randomize_peptide_rotamers

subroutine MC_check(new_Es, cur_Es, ekt, feedback)
implicit none
integer                     :: feedback
real                        :: rand_num, ekt
double precision            :: new_Es(6), cur_Es(6), energy_change

feedback=0
energy_change=new_Es(1) - cur_Es(1)
if(energy_change.le.0) then
    cur_Es = new_Es
    feedback   = 1
else
    call RANDOM_NUMBER(rand_num)
    if(rand_num.le.exp(-energy_change/ekt)) then
        cur_Es = new_Es
        feedback   = 1
    endif
endif

return
end subroutine MC_check

subroutine SCMF_optimization_pairwise(rotanum_i, rotanum_j, u, uij, i1_max, j2_max)
implicit none
integer                     :: i, j, rotanum_i, rotanum_j
integer                     :: i1_max, j2_max
double precision            :: u(2,40), uij(40,40), pmatrix_max
double precision            :: pmatrix_old(2,40), pmatrix_new(2,40), effenergy(2,40), effenergy_total, error

i1_max=0
j2_max=0
do i=1, rotanum_i
    pmatrix_old(1,i)=1.0/REAL(rotanum_i)
enddo
do j=1, rotanum_j
    pmatrix_old(2,j)=1.0/REAL(rotanum_j)
enddo

10   continue
pmatrix_new=pmatrix_old
effenergy=0.0
do i=1, rotanum_i
    effenergy(1,i)=u(1,i)
    do j=1, rotanum_j
        effenergy(1,i)=effenergy(1,i)+pmatrix_new(2,j)*uij(i,j)
    enddo
enddo
effenergy_total=0.0000001 !making slightly greater than 0 to prevent divide by 0 errors
do i=1, rotanum_i
    effenergy_total=effenergy_total+exp(-effenergy(1,i)/ekt_scmf)
enddo
do i=1, rotanum_i
    pmatrix_new(1,i)=exp(-effenergy(1,i)/ekt_scmf)/effenergy_total
enddo

do j=1, rotanum_j
    effenergy(2,j)=u(2,j)
    do i=1, rotanum_i
        effenergy(2,j)=effenergy(2,j)+pmatrix_new(1,i)*uij(i,j)
    enddo
enddo
effenergy_total=0.0000001 !making slightly greater than 0 to prevent divide by 0 errors
do j=1, rotanum_j
    effenergy_total=effenergy_total+exp(-effenergy(2,j)/ekt_scmf)
enddo
do j=1, rotanum_j
    pmatrix_new(2,j)=exp(-effenergy(2,j)/ekt_scmf)/effenergy_total
enddo

error=0.0
do i=1, rotanum_i
    error=error+abs(pmatrix_new(1,i)-pmatrix_old(1,i))
enddo
do j=1, rotanum_j
    error=error+abs(pmatrix_new(2,j)-pmatrix_old(2,j))
enddo

if(error.gt.0.01) then
    pmatrix_old=lampda*pmatrix_new+(1-lampda)*pmatrix_old
    goto 10
endif

pmatrix_max=-1.0
do i=1, rotanum_i
    if(pmatrix_max.le.pmatrix_new(1,i)) then
        pmatrix_max=pmatrix_new(1,i)
        i1_max=i
    endif
enddo

pmatrix_max=-1.0
do j=1, rotanum_j
    if(pmatrix_max.le.pmatrix_new(2,j)) then
        pmatrix_max=pmatrix_new(2,j)
        j2_max=j
    endif
enddo

return
end subroutine SCMF_optimization_pairwise

subroutine SCMF_optimization_full(rot_per_res, u, uij, best_rotamers)
implicit none
integer                             :: res_i, res_j, rot_i, rot_j, rot_per_res(pep_res), num_iters, best_rotamers(pep_res)
double precision                    :: u(40,pep_res), uij(40,40,pep_res,pep_res), effenergy_total, error, temp
double precision                    :: pmatrix_old(40,pep_res), pmatrix_new(40,pep_res), effenergy(40,pep_res)
real            , parameter         :: threshold=0.01
double precision                    :: shift

!initially set probability matrix to uniform probability for all residue rotamers
do res_i=1, pep_res
    if (rot_per_res(res_i).gt.1) then
        pmatrix_old(1:rot_per_res(res_i),res_i) =1.0/REAL(rot_per_res(res_i))
    else
        pmatrix_old(:, res_i) = 1 !if only one rotamer for residue, then set p matrix to 1 since this rotamer HAS to exist
    endif
enddo

error=1.0
num_iters = 0
do while (error.gt.threshold) !main SCMF loop
    pmatrix_new=pmatrix_old !set probability matrix to last iteration values
    effenergy=0.0 !set energy matrix to 0

    !get the single body energy for each residue
    do res_i=1, pep_res
        if (rot_per_res(res_i).gt.1) then
            effenergy(1:rot_per_res(res_i), res_i) = u(1:rot_per_res(res_i),res_i)
        endif
    enddo

    !get two-body energy for each residue pairing. Note that we don't skip residues with one rotamer here, as doing so would mess up calculation for other residue
    do res_i=1, pep_res-1
        do res_j=res_i+1, pep_res
            do rot_i=1, max(1,rot_per_res(res_i))
                do rot_j=1, max(1,rot_per_res(res_j))
                    effenergy(rot_i,res_i) = effenergy(rot_i,res_i) + pmatrix_new(rot_j,res_j)*uij(rot_j,rot_i, res_j, res_i)
                    effenergy(rot_j,res_j) = effenergy(rot_j,res_j) + pmatrix_new(rot_i,res_i)*uij(rot_i,rot_j, res_i, res_j) 
                enddo
            enddo
        enddo
    enddo

    !use energies to get probabilities for each rotamer
    do res_i=1, pep_res
        if (rot_per_res(res_i).gt.1) then !skip residues with only one rotamer option
            effenergy_total=0.0000001 !making slightly greater than 0 to prevent divide by 0 errors
            shift = MINVAL(effenergy(1:rot_per_res(res_i),res_i))
            do rot_i=1, rot_per_res(res_i)
                temp = effenergy(rot_i,res_i)-shift

                !have a check below to prevent overflow errors
                if (temp.lt.50) then
                    temp = exp(-(effenergy(rot_i,res_i)-shift)/ekt_scmf)
                    pmatrix_new(rot_i, res_i) = temp
                    effenergy_total=effenergy_total+temp
                else
                    pmatrix_new(rot_i, res_i) = 0 !if energy if 50kcal/mol greater, then essentially 0 probability of this state existing
                endif
            enddo
            pmatrix_new(1:rot_per_res(res_i), res_i) = pmatrix_new(1:rot_per_res(res_i), res_i)/effenergy_total
        endif
    enddo

    !check if SCMF has converged
    error=0.0
    do res_i=1, pep_res
        if (rot_per_res(res_i).gt.1) then !skip residues with only one rotamer option
            do rot_i=1, rot_per_res(res_i)
                error=error+abs(pmatrix_new(rot_i,res_i)-pmatrix_old(rot_i,res_i))
            enddo
        endif
    enddo

    num_iters = num_iters + 1
    if(error.gt.0.01) then
        pmatrix_old=lampda*pmatrix_new+(1-lampda)*pmatrix_old
    endif
enddo

!now that SCMF has converged, find most likely rotamer for each residue
do res_i=1, pep_res
    if (rot_per_res(res_i).gt.1) then
        best_rotamers(res_i) = MAXLOC(pmatrix_new(1:rot_per_res(res_i), res_i), 1)
    else
        best_rotamers(res_i) = -1
    endif
enddo

return
end subroutine SCMF_optimization_full

subroutine sidechain_repacking_MC(group_pep, para_pep, backbone_backup, rot_per_res, energy_arr_min)
integer                                         :: i, res_i, rot_i, rot_per_res(:), sc_repeat, sc_step
double precision                                :: energy_arr(6), energy_arr_min(6)
real                                            :: rand_num
character*20                                    :: outfile = 'SC_Repack_Data.csv'
type(groupdetails)                              :: group_pep(:), res_i_backup
type(energyparameters)                          :: para_pep(:)
type(databackup)                                :: backbone_backup(:) 


!this subroutine does not work well for repacking side chains; turning off at the moment
return 

!load the rotamers for all amino acids
do res_i=1, pep_res
    call load_rotamer_from_library(res_i, group_pep, group_pep(res_i)%gtype, rot_per_res(res_i), aa_groups(:,res_i)) 
enddo

!calculate the initial system energy; offers a reference of peptide energy after side chain repacking
call bindingenergy_full(group_pep, para_pep, energy_arr_min)
open(101, file=outfile, access="append")

!*************************************************
! BEGINNING OF SIDE CHAIN OPTIMIZATION PROCEDURE
!*************************************************
do sc_repeat=1,sc_repack_num_repeats
    if (sc_repeat.gt.1 .and. sc_randomize_flag.eq.1) then
        !randomize the peptide rotamers
        call randomize_peptide_rotamers(group_pep, para_pep, backbone_backup)
        res_coords_flags = 1
    endif

    do sc_step=1, sc_repack_num_steps
        !if there a residue has a steric clash, then choose that for optimization
        if (sum(res_overlap_flags) .gt. 1) then
            do i=1, pep_res
                if (res_overlap_flags(i) .eq. 1) then
                    res_i = i
                    exit
                endif
            enddo
        else
            call RANDOM_NUMBER(rand_num)
            res_i = CEILING(rand_num*pep_res)
        endif
        
        !pick random side chain for the amino acid and insert into the peptide
        call RANDOM_NUMBER(rand_num)
        rot_i = CEILING(rand_num*rot_per_res(res_i))

        !insert rotamer into the peptide
        res_i_backup = group_pep(res_i)
        call residue_replace_inplace(res_i, group_pep, backbone_backup, aa_groups(rot_i,res_i))
            
        !optimize sidechains of each residue using BFGS until score no longer changes significantly
        call sidechain_optimization(group_pep, para_pep, res_i, solvation_flag, energy_arr, "FULL")

        !use metropolis criterion to either accept or reject SC change 
        call RANDOM_NUMBER(rand_num)
        if(rand_num.le.exp(-(energy_arr(1)-energy_arr_min(1))/ekt_seq)) then
            energy_arr_min = energy_arr
        else 
            group_pep(res_i) = res_i_backup
            res_coords_flags(res_i) = 1
        endif

        !output data to verbose file
        if (sc_repack_verbose.eq.1) then
            call get_pep_sequence(group_pep)
            write(101,4) pep_seq, ',', sc_repeat, '_', sc_step, ',', energy_arr_min(1), ',', energy_arr_min(2), ',', energy_arr_min(3), ',', &
            energy_arr_min(4), ',', energy_arr_min(5), ',', energy_arr_min(6)
        endif
    enddo
enddo

close(101)
4 format(I0, A1, I0, A1, I0, F12.3, A1, F12.3, A1, F12.3, A1, F12.3, A1, F12.3, A1, F12.3)

return

end subroutine sidechain_repacking_MC

subroutine sidechain_repacking_rapid(group_pep, para_pep, Tresista, Tresiend)
implicit none
integer                       :: attempt, feedback
integer                       :: res_i, res_j, rotanum, best_rot_i
integer                       :: Tresista, Tresiend, Tresinum, rounds
character*3                   :: AA_name
real                          :: rand_num
type(groupdetails)            :: group_pep(pep_res)
type(groupdetails)            :: coords_i_backup, coords_j_backup
type(energyparameters)        :: para_pep(pep_res)
type(databackup)              :: backbone_backup(pep_res)

!select number of rounds for rotamer optimization
Tresinum=Tresiend-Tresista+1
rounds = MIN(Tresinum*3,pep_res*2)

do attempt=1, rounds 

    !choose two residues for optimizing sidechains (Original PepBD optimized side chains in pairs; not sure why, but sticking with it for consistency)
    call RANDOM_NUMBER(rand_num)
    res_i = CEILING(rand_num*Tresinum)+Tresista-1

    res_j = res_i
    do while (res_j.eq.res_i) 
        call RANDOM_NUMBER(rand_num)
        res_j = CEILING(rand_num*Tresinum)+Tresista-1
    enddo

    !get amino acid names 
    if (res_i.eq.1 .or. res_i.eq.pep_res) then
        AA_name = group_pep(res_i)%gtype(2:4)
    else
        AA_name = group_pep(res_i)%gtype(1:3)
    endif

    !load rotamers for the amino acid
    call load_rotamer_from_library(res_i, group_pep, group_pep(res_i)%gtype, rotanum, aa_group_i)  !find rotamers for the selected amino acid

    coords_i_backup = group_pep(res_i)
    if(AA_name=="GLY" .or. AA_name=="ALA" .or. AA_name=="PRO") then !no side chain to optimize
        feedback = 1
    else
        !search rotamers to find best option
        call find_best_rotamer(res_i, group_pep, para_pep, backbone_backup, aa_group_i, rotanum, best_rot_i, AA_name)
        if (best_rot_i.gt.0) then
            !found a good rotamer
            feedback = 1
            call residue_replace_inplace(res_i, group_pep, backbone_backup, aa_group_i(best_rot_i))
        else 
            !no good rotamers found
            group_pep(res_i) = coords_i_backup 
            feedback = 0
        endif

        !no matter what, indicate that residue coordinates need to be reloaded
        res_coords_flags(res_i) = 1
    endif

    if(feedback.eq.1) then !found a good rotamer at res_i, so now move on to res_j (this is how original PepBD was organized, so sticking with this)

        !backup coordinates for residue j
        coords_j_backup = group_pep(res_j)

        !get shortened name of amino acid
        if (res_j.eq.1 .or. res_j.eq.pep_res) then
            AA_name = group_pep(res_j)%gtype(2:4)
        else
            AA_name = group_pep(res_j)%gtype(1:3)
        endif

        !load rotamers
        call load_rotamer_from_library(res_j, group_pep, group_pep(res_j)%gtype, rotanum, aa_group_j)

        if(AA_name=="GLY" .or. AA_name=="ALA" .or. AA_name=="PRO") then !no side chain to optimize
            continue
        else  
            !find best rotamer for res_j
            call find_best_rotamer(res_j, group_pep, para_pep, backbone_backup, aa_group_j, rotanum, best_rot_i, AA_name)
            if (best_rot_i.gt.0) then
                call residue_replace_inplace(res_j, group_pep, backbone_backup, aa_group_j(best_rot_i))
            else 
                group_pep(res_j) = coords_j_backup 
            endif
            res_coords_flags(res_j) = 1
        endif
    endif
enddo

return
end subroutine sidechain_repacking_rapid

subroutine sidechain_repacking_finetune(group_pep, para_pep, Tresista, Tresiend, GB_flag, energy_arr_min)
implicit none
integer                       :: attempt, GB_flag
integer                       :: res_i, res_j, res
integer                       :: Tresista, Tresiend, Tresinum, rounds
character*3                   :: AA_name
real                          :: rand_num
double precision              :: energy_arr_min(6), energy_arr(6), energy_arr_cur(6)
type(groupdetails)            :: group_pep(pep_res), group_pep_min(pep_res)
type(groupdetails)            :: coords_i_backup, coords_j_backup
type(energyparameters)        :: para_pep(pep_res)

!calculate initial binding energy
call bindingenergy_full(group_pep, para_pep, energy_arr_min)
energy_arr_cur = energy_arr_min

do res=Tresista, Tresiend
    call transfer_group_coords(group_pep, group_pep_min, res) 
enddo

!select number of rounds for rotamer optimization
Tresinum=Tresiend-Tresista+1
rounds = MIN(Tresinum*5,pep_res*4)

do attempt=1, rounds 

    !choose two residues for optimizing sidechains (Original PepBD optimized side chains in pairs; not sure why, but sticking with it for consistency)
    call RANDOM_NUMBER(rand_num)
    res_i = CEILING(rand_num*Tresinum)+Tresista-1

    if (res_i.eq.1 .or. res_i.eq.pep_res) then
        AA_name = group_pep(res_i)%gtype(2:4)
    else
        AA_name = group_pep(res_i)%gtype(1:3)
    endif

    coords_i_backup = group_pep(res_i)
    if(AA_name=="GLY" .or. AA_name=="ALA" .or. AA_name=="PRO") then !no side chain to optimize
        energy_arr(1) = 0
    else
        call sidechain_optimization(group_pep, para_pep, res_i, GB_flag, energy_arr, "FULL")
    endif

    if(energy_arr(1).lt.100) then !first rotamer optimized without a steric overlap, so move on to res_j
        
        res_j = res_i
        do while (res_j.eq.res_i) 
            call RANDOM_NUMBER(rand_num)
            res_j = CEILING(rand_num*Tresinum)+Tresista-1
        enddo

        coords_j_backup = group_pep(res_j)
        if (res_j.eq.1 .or. res_j.eq.pep_res) then
            AA_name = group_pep(res_j)%gtype(2:4)
        else
            AA_name = group_pep(res_j)%gtype(1:3)
        endif
        if(AA_name=="GLY" .or. AA_name=="ALA" .or. AA_name=="PRO") then !no side chain to optimize
            call bindingenergy_full(group_pep, para_pep, energy_arr)
        else
            call sidechain_optimization(group_pep, para_pep, res_j, GB_flag, energy_arr, "FULL")
        endif

        !accept or reject the change using the metropolis criterion
        call RANDOM_NUMBER(rand_num)
        if(rand_num.le.exp(-(energy_arr(1)-energy_arr_cur(1))/ekt_seq)) then
            energy_arr_cur = energy_arr
            if (energy_arr_cur(1).lt.energy_arr_min(1)) then
                energy_arr_min = energy_arr_cur
                do res=Tresista, Tresiend
                    call transfer_group_coords(group_pep, group_pep_min, res)
                enddo
            endif
        else 
            group_pep(res_i) = coords_i_backup
            group_pep(res_j) = coords_j_backup 
            res_coords_flags(res_i) = 1
            res_coords_flags(res_j) = 1
        endif
    else !failed at insertion of rotamer of residue i, so go back to original rotamers
        group_pep(res_i) = coords_i_backup 
        res_coords_flags(res_i) = 1
    endif
enddo

do res=Tresista, Tresiend
    call transfer_group_coords(group_pep_min, group_pep, res) 
enddo
return
end subroutine sidechain_repacking_finetune

subroutine sequence_randomization(group_pep, para_pep, backbone_backup)
implicit none
integer                                          :: i, rotanum_i, success, num_res_avail
integer                                          :: res_i, rot_i, hyd_cat_old, hyd_cat_new, GB_flag, new_res_i
double precision                                 :: energy, energy_cutoff=20.0
character*4                                      :: res_avail(20), AA_name_long
character*3                                      :: AA_name_short
type(groupdetails)                               :: group_pep(pep_res), res_backup
type(databackup)                                 :: backbone_backup(pep_res)
type(energyparameters)                           :: para_pep(pep_res), para_backup

GB_flag = 0
do i=1, num_pep_mutate_sites !go through each mutable site in the peptide
    res_i = pep_mutate_sites(i)

    !get list of all possible replacement amino acids
    call find_replacement_amino_acids(group_pep, res_i, res_avail, num_res_avail, hyd_cat_old, hyd_cat_new)

    !scramble amino acid list
    call shuffle_array_char(res_avail(1:num_res_avail))

    !backup up current residue coordinates and parameters
    res_backup = group_pep(res_i)
    para_backup = para_pep(res_i)

    !keep inserting amino acid types until one works
    success = 0
    do new_res_i=1,num_res_avail

        !get information for the new residue
        AA_name_short = res_avail(new_res_i)(1:3)
        if (res_i.eq.1) then
            AA_name_long = "N" // AA_name_short
        elseif (res_i.eq.pep_res) then
            AA_name_long = "C" // AA_name_short
        else
            AA_name_long = AA_name_short
        endif

        call find_hydration_category(AA_name_short, hyd_cat_new)
        call load_rotamer_from_library(res_i, group_pep, AA_name_long, rotanum_i, aa_group_i)  !find rotamers for the selected amino acid

        !go through all rotamers of residue to see if one fits in the peptide
        do rot_i=1, rotanum_i
            call residue_replace_inplace(res_i, group_pep, backbone_backup, aa_group_i(rot_i)) 

            !load parameters for residue, if this is the first rotamer
            if(rot_i==1) call load_res_params_from_library(group_pep, para_pep, res_i, aa_lib, 3*num_AAs_total)

            call bindingenergy_singleRes(group_pep, para_pep, res_i, GB_flag, energy)
            if(energy.lt.energy_cutoff) then !if the calculated energy is lower than the previous minimum, this stores the new minimum and also stores the index to the chosen rotamer
                !rotamer meets energy threshold, so accept the replacement 
                success = 1
    
                cur_hyd(hyd_cat_old) = cur_hyd(hyd_cat_old) - 1
                above_hyd(hyd_cat_old) = above_hyd(hyd_cat_old) - 1
                below_hyd(hyd_cat_old) = below_hyd(hyd_cat_old) + 1

                cur_hyd(hyd_cat_new) = cur_hyd(hyd_cat_new) + 1
                above_hyd(hyd_cat_new) = above_hyd(hyd_cat_new) + 1
                below_hyd(hyd_cat_new) = below_hyd(hyd_cat_new) - 1

                !update tryptophan count
                if (AA_name_short.eq."TRP") trp_count = trp_count + 1
                if (res_backup%gtype.eq."NTRP" .or. res_backup%gtype.eq."TRP" .or. res_backup%gtype.eq."CTRP")trp_count = trp_count - 1
                exit
            endif
        enddo
        if (success.eq.1) exit
    enddo
    if (success.eq.0) then
        write(*,"(A,I0)") "Unable to radomize amino acid at position at residue ", res_i
        write(*,"(A)") "Will not randomize this residue"
    endif
enddo

return
end subroutine sequence_randomization

subroutine insert_random_dihedrals(group_pep, para_pep, temp_group, aa_groups, aa_groups_temp, cutoff, rot_per_res)
implicit none
integer                         :: i, res_i, res_j, feedback, flag, start, end, GB_flag
real                            :: phi, psi
integer                         :: cutoff
integer                         :: rot_per_res(pep_res)
type(groupdetails)              :: group_pep(pep_res), temp_group(pep_res), aa_groups(40, pep_res), aa_groups_temp(40,pep_res)
type(energyparameters)          :: para_pep(pep_res)

!debug variables
!real                            :: phis_post(pep_res), psis_post(pep_res)
!real                            :: phis_pre(pep_res), psis_pre(pep_res)
GB_flag = 0  !do not consider polar solvation energy when inserting random dihedrals

do i=1, num_pep_mutate_sites
    res_i = pep_mutate_sites(i)
    flag = 0
    do while (flag.eq.0) !will keep trying dihedrals at current residue until we find one that works

        call pick_dihedral_pair(phi,psi) !pick a random pair of dihedral angles 
        
        !modify backbone angles per selected dihedral angles
        call insert_dihedral(temp_group, res_i, phi, psi, phis(res_i), psis(res_i), cutoff)

        !identify residues affected by rotation, so the rotamers for the residues can be updated
        if (res_i.le.cutoff) then 
            start = 1
            end = res_i
        else
            start = res_i
            end = pep_res
        endif

        !check for backbone overlaps
        call check_backbone_overlap(temp_group, para_pep, feedback)
        if (feedback.eq.0) then !backbone has overlap :'( undo change
            temp_group = group_pep
        else
            !adjust rotamers for amino acids that were affected by backbone rotation
            do res_j=start, end
                AA_name_j = group_pep(res_j)%gtype(1:4)
                call load_rotamer_from_library(res_j, temp_group, AA_name_j, rot_per_res(res_j), aa_groups_temp(:,res_j))
            enddo

            !repack sidechains
            call sidechain_repacking_rapid(group_pep, para_pep, 1, pep_res)
            call check_overlap(2, 0, 0, group_pep, para_pep, feedback)

            !determine if sidechains could be repacked
            if (feedback .eq. 1) then 
                group_pep = temp_group
                aa_groups = aa_groups_temp
                flag = 1
                phis(res_i) = phi
                psis(res_i) = psi
            
            else !we failed to repack the sidechains :'( Undo change 
                temp_group = group_pep
                aa_groups_temp = aa_groups
            endif
        endif
    enddo
enddo

end subroutine insert_random_dihedrals



subroutine sequence_optimization(group_pep, group_rec, para_pep, backbone_backup, step, cycle, energy_arr_cur)
implicit none
integer                    :: step, attempt, rotanum_i, rotanum_j, MC_feedback, cycle !, search_flag !basic variables and iterators
integer                    :: res_i, res_j, flag1, flag2, hyd_cat_old, hyd_cat_new, trp_delta !basic variables
integer                    :: best_rot_i, best_rot_j
real                       :: rand_num
double precision           :: energy_arr_cur(6), energy_arr(6) !stores energies of peptide before/after mutation. Entry order is TOTAL, VDW, ELE, GB, NP, PEPTIDE_ENERGY
character*4                :: group_name_1(3), group_name_2(3) !names of amino acids
character*3                :: AA_name_short_i, AA_name_short_j
character*50               :: pdb_name
integer                    :: pdb_flag
type(groupdetails)         :: group_pep(pep_res), group_rec(rec_res) !, SA_best_pep(pep_res) !stores system coordinates 
type(databackup)           :: backbone_backup(pep_res)    !backup needed for proline residues 
type(groupdetails)         :: coords_i_backup, coords_j_backup !these variables backup original coordinates of residue i and residue j before attempting mutation
type(energyparameters)     :: para_pep(pep_res),  para_i_backup, para_j_backup !, SA_best_para(pep_res) !these variables backup original parameters of residue i and residue j before attempting mutation

!open output file for writing results
open(3, file="energydetails.csv",  access="append")

print ("(A,I0,A)"), "~~~~~ Step ", step, ": Sequence optimization ~~~~~"
do attempt=1, num_pep_mutate_sites  !each sequence optimization step attempts as many modifications as there are mutable sites in the peptide
    pdb_flag = 0
    MC_feedback = 0

    !determine if we are doing a point mutation or swapping two amino acids
    call RANDOM_NUMBER(rand_num)
    if(rand_num.le.res_mutate_prob) then !we will attempt a point mutation

        !randomly select residue to mutate
        call RANDOM_NUMBER(rand_num)
        res_i=pep_mutate_sites(CEILING(rand_num*num_pep_mutate_sites))

        !update tally of how often we tried to mutate certain amino acids
        SEQ_POINT_attempts = SEQ_POINT_attempts + 1
        SEQ_PerRes_attempts(res_i) = SEQ_PerRes_attempts(res_i) + 1

        !pick a replacement residue and get its rotamers
        call mc_choose_aminoacid(res_i, group_pep, AA_name_i, hyd_cat_old, hyd_cat_new, trp_delta)
        call load_rotamer_from_library(res_i, group_pep, AA_name_i, rotanum_i, aa_group_i)

        !load short name of amino acid
        if (res_i.eq.1 .or. res_i.eq.pep_res) then
            AA_name_short_i = AA_name_i(2:4)
        else
            AA_name_short_i = AA_name_i(1:3)
        endif    

        !print information, if being verbose
        if (verbose.eq.1) then
            write(*,"(A,A,I2,A,A,I2)") "     ", group_pep(res_i)%gtype, res_i, " -> ", AA_name_i, res_i
        endif

        !backup coordinates and parameters of residue before mutation
        coords_i_backup = group_pep(res_i) 
        para_i_backup = para_pep(res_i)

        !find best rotamer of replacement amino acid
        call find_best_rotamer(res_i, group_pep, para_pep, backbone_backup, aa_group_i, rotanum_i, best_rot_i, AA_name_short_i)
        
        !keep going if we found a good rotamer (i.e. no steric overlaps)
        if(best_rot_i.gt.0) then 

            !put the best rotamer back into the peptide
            call residue_replace_inplace(res_i, group_pep, backbone_backup, aa_group_i(best_rot_i))

            if (debug_flag.eq.1) call bindingenergy_singleRes(group_pep, para_pep, res_i, 0, energy_arr(1))

            !optimize side chain of best rotamer, now using full PepBD score for optimization
            if (AA_name_short_i.ne."ALA" .and. AA_name_short_i.ne."GLY" .and. AA_name_short_i.ne."PRO") then
                call sidechain_optimization(group_pep, para_pep, res_i, solvation_flag, energy_arr, "FULL")
            else !no side chain to optimize for this residue
                call bindingenergy_full(group_pep, para_pep, energy_arr)
            endif 

            !use metropolis criterion to accept/reject mutation
            call MC_check(energy_arr, energy_arr_cur, ekt_seq, MC_feedback)
            if (MC_feedback.eq.1) then ! the change is accepted!
                print ("(A,I0,A)"), "     Attempt ", attempt, " Mutation Accepted"
                
                !update the peptide hydration properties
                cur_hyd(hyd_cat_old) = cur_hyd(hyd_cat_old) - 1
                above_hyd(hyd_cat_old) = above_hyd(hyd_cat_old) - 1
                below_hyd(hyd_cat_old) = below_hyd(hyd_cat_old) + 1
        
                cur_hyd(hyd_cat_new) = cur_hyd(hyd_cat_new) + 1
                above_hyd(hyd_cat_new) = above_hyd(hyd_cat_new) + 1
                below_hyd(hyd_cat_new) = below_hyd(hyd_cat_new) - 1
        
                !update tryptophan count
                trp_count = trp_count + trp_delta
        
                !update mutation attempt probabilities
                SEQ_POINT_success = SEQ_POINT_success + 1
                SEQ_PerRes_success(res_i) = SEQ_PerRes_success(res_i) + 1
        
                !if this is the best peptide we have found so far, store the energy values and write a pdb file
                if (energy_arr(1) .lt. energy_arr_best(1)) then
                    energy_arr_best = energy_arr
                    write(pdb_name, "(I0,A1,I0,A1,I0)")  cycle, '_', step, '_', attempt
                    call writepdb_sys(group_pep, group_rec, pdb_name) 
                endif

            else !replacement failed at monte carlo step
                print ("(A,I0,A)"), "     Attempt ", attempt, " Mutation Rejected"
                
                !replace original amino acid parameters and coordinates
                para_pep(res_i) = para_i_backup 
                group_pep(res_i) = coords_i_backup
        
                !tell program that peptide parameters and coordinates need to be reloaded
                res_coords_flags(res_i) = 1
                res_params_flags(res_i) = 1
                atom_links_flag = 1
            endif
        else !replacement failed at sidechain_optimization step 
            print ("(A,I0,A)"), "     Attempt ", attempt, " Mutation Rejected"

            !replace original amino acid parameters and coordinates
            para_pep(res_i) = para_i_backup 
            group_pep(res_i) = coords_i_backup
        
            !tell program that peptide parameters and coordinates need to be reloaded
            res_coords_flags(res_i) = 1
            res_params_flags(res_i) = 1
            atom_links_flag = 1
        endif

        !output result of sequence optimization attempt
        call get_pep_sequence(group_pep)
        if (MC_feedback .eq. 0) then
            write(3,4) cycle, ",", step, ",", attempt, ",", energy_arr_cur(1), ",", energy_arr_cur(2), ",", energy_arr_cur(3), ",", energy_arr_cur(4), ",", &
            energy_arr_cur(5), ",", energy_arr_cur(6), ",", pep_seq(1:pep_res), ",Mutation Rejected"
        else
            write(3,4) cycle, ",", step, ",", attempt,  ",", energy_arr_cur(1), ",", energy_arr_cur(2), ",", energy_arr_cur(3), ",", energy_arr_cur(4), ",", &
            energy_arr_cur(5), ",", energy_arr_cur(6), ",", pep_seq(1:pep_res),",Mutation Accepted"
        endif

    else !we are going to swap two amino acids already in the peptide

        !pick first residue to swap
        call RANDOM_NUMBER(rand_num)
        res_i = pep_mutate_sites(CEILING(rand_num*num_pep_mutate_sites))

        !pick second residue to swap
        do while(.true.)
            call RANDOM_NUMBER(rand_num)
            res_j = pep_mutate_sites(CEILING(rand_num*num_pep_mutate_sites)) !res_j selection
            if(res_i.ne.res_j) exit
        enddo

        !update move attempts for res_i and res_j
        SEQ_SWAP_attempts = SEQ_SWAP_attempts + 1
        SEQ_PerRes_attempts(res_i) = SEQ_PerRes_attempts(res_i) + 1
        SEQ_PerRes_attempts(res_j) = SEQ_PerRes_attempts(res_j) + 1

        !store backups for coordinates and parameters at two selected residues
        coords_i_backup = group_pep(res_i)
        coords_j_backup = group_pep(res_j)
        para_i_backup = para_pep(res_i) !store energy parameters for residue i
        para_j_backup = para_pep(res_j) !store energy parameters for residue j

        !get amino acid names for the two residues
        call groupinfo(group_pep(res_i)%gtype, group_name_1, flag1, res_i)
        call groupinfo(group_pep(res_j)%gtype, group_name_2, flag2, res_j)
        AA_name_i=group_name_2(flag1) 
        AA_name_j=group_name_1(flag2)

        !get short names of each amino acid
        if (res_i.eq.1 .or. res_i.eq.pep_res) then
            AA_name_short_i = AA_name_i(2:4)
        else
            AA_name_short_i = AA_name_i(1:3)
        endif

        if (res_j.eq.1 .or. res_j.eq.pep_res) then
            AA_name_short_j = AA_name_j(2:4)
        else
            AA_name_short_j = AA_name_j(1:3)
        endif

        !load rotamers for each amino acid
        call load_rotamer_from_library(res_i, group_pep, AA_name_i, rotanum_i, aa_group_i)
        call load_rotamer_from_library(res_j, group_pep, AA_name_j, rotanum_j, aa_group_j)

        !if verbose, then print details
        if (verbose.eq.1) then
            write(*,"(A,A,I2,A,A,I2,A,A,I2,A,A,I2)") "     ", AA_name_short_i, res_i, ", ", AA_name_short_j, res_j, " --> ", AA_name_short_j, res_i, ", ", AA_name_short_i, res_j
        endif

        !find the best rotamer of new residue at first position
        call find_best_rotamer(res_i, group_pep,para_pep, backbone_backup, aa_group_i, rotanum_i, best_rot_i, AA_name_short_i)

        !if we found one good rotamer at the first position, then keep going
        if(best_rot_i.gt.0) then 

            !insert best rotamer
            call residue_replace_inplace(res_i, group_pep, backbone_backup, aa_group_i(best_rot_i)) 

            !optimize side chain of best rotamer, now using full PepBD score for optimization  
            if (AA_name_short_i.ne."ALA" .and. AA_name_short_i.ne."GLY" .and. AA_name_short_i.ne."PRO") then
                call sidechain_optimization(group_pep, para_pep, res_i, solvation_flag, energy_arr, "FULL")
            endif 

            !find best rotamer of new residue at second position
            call find_best_rotamer(res_j, group_pep, para_pep, backbone_backup, aa_group_j, rotanum_j, best_rot_j, AA_name_short_j)

            !if we found one good rotamer at the second position, then keep going
            if (best_rot_j.gt.0) then 

                !insert best rotamer
                call residue_replace_inplace(res_j, group_pep, backbone_backup, aa_group_j(best_rot_j))

                !optimize side chain of best rotamer, now using full PepBD score for optimization
                if (AA_name_short_j.ne."ALA" .and. AA_name_short_j.ne."GLY" .and. AA_name_short_j.ne."PRO") then
                    call sidechain_optimization(group_pep, para_pep, res_j, solvation_flag, energy_arr, "FULL")
                else !no side chain to optimize for this residue
                    call bindingenergy_full(group_pep, para_pep, energy_arr)
                endif 

                !use metropolis criterion to accept/reject change
                call MC_check(energy_arr, energy_arr_cur, ekt_seq, MC_feedback)
                if (MC_feedback.eq.1) then ! The change is accepte!

                    print ("(A,I0,A)"), "     Attempt ", attempt, " Swap Accepted"
                    !update mutation attempt probabilities
                    SEQ_SWAP_success = SEQ_SWAP_success + 1
                    SEQ_PerRes_success(res_i) = SEQ_PerRes_success(res_i) + 1
                    SEQ_PerRes_success(res_j) = SEQ_PerRes_success(res_j) + 1

                    !if this is the best scoring peptide thus far, then write pdb and update best energies
                    if (energy_arr(1) .lt. energy_arr_best(1)) then
                        energy_arr_best = energy_arr
                        write(pdb_name, "(I0,A1,I0,A1,I0)")  cycle, '_', step, '_', attempt
                        call writepdb_sys(group_pep, group_rec, pdb_name)
                    endif
                else !swap rejected at Monte Carlo step
                    print ("(A,I0,A)"), "     Attempt ", attempt, " Swap Rejected"

                    !restore energy parameters and coordinates
                    para_pep(res_i) = para_i_backup
                    group_pep(res_i) = coords_i_backup

                    para_pep(res_j) = para_j_backup
                    group_pep(res_j) = coords_j_backup

                    !tell program that peptide parameters and coordinates need to be reloaded
                    res_coords_flags(res_i) = 1
                    res_params_flags(res_i) = 1

                    res_coords_flags(res_j) = 1
                    res_params_flags(res_j) = 1
                    
                    atom_links_flag = 1
                endif
            else !unable to find a rotamer of residue j that fits at position i
                print ("(A,I0,A)"), "     Attempt ", attempt, " Swap Rejected"
                !restore energy parameters and coordinates
                para_pep(res_i) = para_i_backup
                para_pep(res_j) = para_j_backup
                group_pep(res_i) = coords_i_backup
                group_pep(res_j) = coords_j_backup

                !tell program that peptide parameters and coordinates need to be reloaded
                res_coords_flags(res_i) = 1
                res_params_flags(res_i) = 1

                res_coords_flags(res_j) = 1
                res_params_flags(res_j) = 1

                atom_links_flag = 1
            endif
        else !unable to find a rotamer of residue i that fits at position j
            print ("(A,I0,A)"), "     Attempt ", attempt, " Swap Rejected"
            !restore energy parameters and coordinates
            para_pep(res_i) = para_i_backup
            group_pep(res_i) = coords_i_backup

            para_pep(res_j) = para_j_backup
            group_pep(res_j) = coords_j_backup

            !tell program that peptide parameters and coordinates need to be reloaded
            res_coords_flags(res_i) = 1
            res_params_flags(res_i) = 1

            res_coords_flags(res_j) = 1
            res_params_flags(res_j) = 1

            atom_links_flag = 1
        endif

        !output result of sequence optimization attempt
        call get_pep_sequence(group_pep)
        if (MC_feedback .eq. 0) then
            write(3,4) cycle, ",", step, ",", attempt,  ",", energy_arr_cur(1), ",", energy_arr_cur(2), ",", energy_arr_cur(3), ",",&
            energy_arr_cur(4), ",", energy_arr_cur(5), ",", energy_arr_cur(6), ",", pep_seq(1:pep_res),", Swap Rejected"
        else
            write(3,4) cycle, ",", step, ",", attempt,  ",", energy_arr_cur(1), ",", energy_arr_cur(2), ",", energy_arr_cur(3), ",",&
            energy_arr_cur(4), ",", energy_arr_cur(5), ",", energy_arr_cur(6), ",", pep_seq(1:pep_res),", Swap Accepted"
        endif
    endif
enddo

close(3)
4   format(i0, a1, i0, a1, i0, a1, f0.4, a1, f0.4, a1, f0.4, a1, f0.4, a1, f0.4, a1, f0.4, a1, a, a)

return
end subroutine sequence_optimization

subroutine backbone_optimization(group_pep, original_pep, group_rec, para_pep, backbone_backup, step, cycle, energy_arr_cur)
implicit none
integer                    :: step, attempt, i, j, k, phipsi_num, cycle
integer                    :: bb_feedback, MC_feedback, flag, flag_Nterm, flag_Cterm
integer                    :: ic(3), ic_min, ic_flag, res_pivots(3)
integer                    :: new_min_flag, best_bb
integer                    :: GB_flag, feedback 
character*10               :: move_type
character*50               :: pdb_name
double precision           :: energy_arr(6), energy_arr_min(6), energy_arr_cur(6)
real                       :: rand_num
type(groupdetails)         :: group_pep(pep_res), group_rec(rec_res)
type(databackup)           :: backbone_backup(pep_res) 
type(databackup)           :: backbone_backup_candidates(pep_res, 20)
type(groupdetails)         :: CONROT_candidates(pep_res, 20)
type(groupdetails)         :: pep_backup(pep_res), original_pep(pep_res)
type(energyparameters)     :: para_pep(pep_res)

new_min_flag = 0
attempt=1

!disable polar solvation energy
GB_flag = 0

!decide what kind of CONROT move to do (all internal, one termini, or both termini)
call RANDOM_NUMBER(rand_num)
if(rand_num.le.CONROT_two_term) then !two of the pivots for CONROT are the peptide termini
    print ("(A,I0,A)"), "~~~~~ Step ", step, ": Backbone Full ~~~~~"
    flag_Nterm=1
    flag_Cterm=1
    ic(1)=1
    ic(2)=fragmentnum
    ic(3)=int(rand_num*(fragmentnum-2))+2 !this expression picks any residue not at N- or C-terminus

elseif(rand_num.le.CONROT_one_term)   then  !one of the pivots will be a terminus
    call RANDOM_NUMBER(rand_num)
    if(rand_num.le.0.5) then  !will use the N-terminus for the terminal pivot
        print ("(A,I0,A)"), "~~~~~ Step ", step, ": Backbone N-terminus ~~~~~"
        flag_Nterm=1
        flag_Cterm=0
        ic(1)=1
    else !will use the C-terminus for the terminal pivot
        print ("(A,I0,A)"), "~~~~~ Step ", step, ": Backbone C-terminus ~~~~~"
        flag_Nterm=0
        flag_Cterm=1
        ic(1)=fragmentnum
    endif

    call RANDOM_NUMBER(rand_num)
    ic(2)=int(rand_num*(fragmentnum-2))+2 !this expression picks any residue not at N- or C-terminus
    flag = 0
    do while(flag.eq.0)
        call RANDOM_NUMBER(rand_num)
        ic(3)=int(rand_num*(fragmentnum-2))+2
        if (ic(3).ne.ic(2)) then
            flag = 1 
        endif
    enddo

else  !pick three internal peptide residues randomly
    print ("(A,I0,A)"), "~~~~~ Step ", step, ": Backbone Internal ~~~~~"
    flag_Nterm=0
    flag_Cterm=0
    call RANDOM_NUMBER(rand_num)
    ic(1)=int(rand_num*(fragmentnum-2))+2 !this expression picks any residue not at N- or C-terminus
    flag = 0 
    do while(flag.eq.0)
        call RANDOM_NUMBER(rand_num)
        ic(2)=int(rand_num*(fragmentnum-2))+2 !this expression picks any residue not at N- or C-terminus
        if (ic(2).ne.ic(1)) then
            flag = 1
        endif
    enddo

    flag = 0
    do while(flag.eq.0)
        call RANDOM_NUMBER(rand_num)
        ic(3)=int(rand_num*(fragmentnum-2))+2 !this expression picks any residue not at N- or C-terminus
        if(ic(3).ne.ic(1).and.ic(3).ne.ic(2)) then
            flag=1
        endif
    enddo
endif

!order the three residues in res_i from smallest to largest
do i=1, 2
    ic_min=ic(i)
    ic_flag=i
    do j=i+1, 3
        if(ic_min.gt.ic(j)) then
        ic_min=ic(j)
        ic_flag=j
        endif
    enddo
    ic(ic_flag)=ic(i)
    ic(i)=ic_min
enddo

do i=1, 3
    res_pivots(i)=residuesite(ic(i))
enddo

if(flag_Nterm.ne.1.and.flag_Cterm.ne.1) then !internal CONROT move
    CONF_Internal_attempts = CONF_Internal_attempts+1
    move_type = "Conf_mid  "
    call CONROT_center(group_pep, original_pep, backbone_backup, res_pivots, phipsi_num, CONROT_candidates, backbone_backup_candidates)
elseif(flag_Nterm.eq.1.and.flag_Cterm.eq.1) then !CONROT move with both termini
    CONF_N2C_attempts = CONF_N2C_attempts + 1
    move_type = "Conf_whole"
    call CONROT_whole(group_pep,original_pep, backbone_backup, res_pivots, phipsi_num, CONROT_candidates, backbone_backup_candidates)
elseif(flag_Nterm.eq.1.and.flag_Cterm.ne.1) then !CONROT move with N-terminus
    CONF_N_attempts = CONF_N_attempts + 1
    move_type = "Conf_Nterm"
    call CONROT_Nterm(group_pep, original_pep, backbone_backup, res_pivots, phipsi_num, CONROT_candidates, backbone_backup_candidates)
elseif(flag_Nterm.ne.1.and.flag_Cterm.eq.1) then !CONROT move with C-terminus
    CONF_C_attempts = CONF_C_attempts + 1
    move_type = "Conf_Cterm"
    call CONROT_Cterm(group_pep, original_pep, backbone_backup, res_pivots, phipsi_num, CONROT_candidates, backbone_backup_candidates)
endif

if(phipsi_num.gt.0) then !found a possible CONROT move(s), so keep going
    energy_arr_min(1) = 100
    flag = 0

    !backup current peptide coordinates
    pep_backup(res_pivots(1) : res_pivots(3)) = group_pep(res_pivots(1) : res_pivots(3))

    !iterate over all possibilities to find best option
    do k=1, phipsi_num

        !insert CONROT candidate into peptide
        group_pep(res_pivots(1):res_pivots(3)) = CONROT_candidates(res_pivots(1):res_pivots(3),k) 
        res_coords_flags(res_pivots(1):res_pivots(3)) = 1

        !check no overlaps in the backbone 
        call check_backbone_overlap(group_pep, para_pep, bb_feedback)
        if(bb_feedback.ne.0 ) then

            !do rapid backbone packing, no GB energy
            call sidechain_repacking_rapid(group_pep, para_pep, res_pivots(1), res_pivots(3))
            call check_overlap(2, 0, 0, group_pep, para_pep, feedback)
           
            ! if no overlaps, then do fine tuned side chain packing
            if(feedback.eq.1) then
                call sidechain_repacking_finetune(group_pep, para_pep, res_pivots(1), res_pivots(3), GB_flag, energy_arr)

                !check if this is the best CONROT candidate so far 
                if (energy_arr(1).lt.energy_arr_min(1)) then
                    !store the packed side chain coordinates for future use
                    CONROT_candidates(res_pivots(1):res_pivots(3),k) = group_pep(res_pivots(1):res_pivots(3))
                    
                    !other bookkeeping
                    flag = 1
                    best_bb = k
                    energy_arr_min = energy_arr
                endif
            endif
        endif
    enddo

    if (flag.eq.1) then !a good option found in the CONROT moves
        
        !Metropolis criterion check 
        call MC_check(energy_arr_cur, energy_arr_min, ekt_backbone, MC_feedback)
        if(MC_feedback.eq.1) then
            print ("(A)"), "     Backbone Change Accepted"

            !insert the conformation into the peptide 
            group_pep(res_pivots(1):res_pivots(3)) = CONROT_candidates(res_pivots(1):res_pivots(3),best_bb)
            res_coords_flags(res_pivots(1):res_pivots(3)) = 1

            !store backup coordinates for new backbone
            backbone_backup = backbone_backup_candidates(:,best_bb)

            !generate pdb (always do this when a conformation change is accepted)
            write(pdb_name, "(I0,A1,I0,A1,I0)")  cycle, '_', step, '_', attempt
            call writepdb_sys(group_pep, group_rec, pdb_name)

            !update probabilities of making successful CONROT move
            if(flag_Nterm.ne.1.and.flag_Cterm.ne.1) then 
                CONF_Internal_success = CONF_Internal_success+1
            elseif(flag_Nterm.eq.1.and.flag_Cterm.eq.1) then
                CONF_N2C_success = CONF_N2C_success + 1
            elseif(flag_Nterm.eq.1.and.flag_Cterm.ne.1) then 
                CONF_N_success = CONF_N_success + 1
            elseif(flag_Nterm.ne.1.and.flag_Cterm.eq.1) then
                CONF_C_success = CONF_C_success + 1
            endif

            !check if this is the best score found so far
            if (energy_arr_min(1).lt.energy_arr_best(1)) then
                energy_arr_best = energy_arr_min
                write(pdb_name, "(I0,A1,I0,A1,I0)")  cycle, '_', step, '_', 1
                call writepdb_sys(group_pep, group_rec, pdb_name)
            endif

        else !Metropolis criterion failed
            !restore original coordinates
            group_pep(res_pivots(1) : res_pivots(3)) = pep_backup(res_pivots(1) : res_pivots(3))  
            res_coords_flags(res_pivots(1):res_pivots(3)) = 1
        endif

    else !none of the CONROT options were good
        MC_feedback = 0
        group_pep(res_pivots(1) : res_pivots(3)) = pep_backup(res_pivots(1) : res_pivots(3))  
        res_coords_flags(res_pivots(1):res_pivots(3)) = 1
    endif
else !no CONROT options found
    MC_feedback = 0
endif

!write result of CONROT move
open(3, file="energydetails.csv",  access="append")
if (MC_feedback .eq. 0) then
    write(3,4) cycle, ",", step, ",", attempt, ",", energy_arr_cur(1), ",", energy_arr_cur(2), ",", energy_arr_cur(3), ",", &
    energy_arr_cur(4), ",", energy_arr_cur(5), ",", energy_arr_cur(6), ",", pep_seq(1:pep_res), ",", move_type, " Rejected"
else
    print ("(A)"), "     Backbone Change Rejected"
    write(3,4) cycle, ",", step, ",", attempt, ",", energy_arr_cur(1), ",", energy_arr_cur(2), ",", energy_arr_cur(3), ",", &
    energy_arr_cur(4), ",", energy_arr_cur(5), ",", energy_arr_cur(6), ",", pep_seq(1:pep_res), ",", move_type, " Accepted"
endif
close(3)

4   format(i0, a1, i0, a1, i0, a1, f0.4, a1, f0.4, a1, f0.4, a1, f0.4, a1, f0.4, a1, f0.4, a1, a, a1, a, a)
return
end subroutine backbone_optimization

subroutine rigid_body_optimization(group_pep, group_rec, para_pep, backbone_backup, step, cycle, cur_Es)
    !NOTE: This subroutine is not currently used
implicit none

integer                      :: step, j, cycle
integer                      :: feedback
integer                      :: move_type
character*50                 :: pdb_name
double precision             :: cur_Es(6)
double precision             :: new_Es(6)
real                         :: rand_num
type(groupdetails)           :: group_pep(pep_res), group_rec(rec_res), pep_backup(pep_res) !, SA_best_pep(pep_res)
type(databackup)             :: backbone_backup(pep_res) 
type(energyparameters)       :: para_pep(pep_res)

pep_backup = group_pep(1:pep_res)

!pick either a translation or rotation rigid body move
call RANDOM_NUMBER(rand_num)
if (rand_num.lt.rotation_switch) then
    call random_peptide_translation(group_pep)
    move_type=1
else
    call random_peptide_rotation(group_pep)
    move_type=2
endif

!create atom links for proper evaluation of binding energy
atom_links_flag = 1

!calculate new binding energy and determine if rigid body move should be accepted
call bindingenergy_full(group_pep, para_pep, new_Es)
call MC_check(new_Es, cur_Es, ekt_backbone, feedback)

if (feedback.eq.1) then !change accepted
    !update backup coordinates (necessary for mutations involving proline)
    call update_backup_coords(group_pep, backbone_backup)

    !write a pdb file
    write(pdb_name, "(I0,A1,I0,A1,I0)")  cycle, '_', step, '_', 1
    call writepdb_sys(group_pep, group_rec, pdb_name)

    !check if we found the minimum energy during design
    if (cur_Es(1).lt.energy_arr_best(1)) then
        energy_arr_best = cur_Es
    endif
else
    group_pep = pep_backup
endif   

open(3, file="energydetails.csv",  access="append")
    if(move_type.eq.1) then
        write(3,4) cycle, step, cur_Es(1), (cur_Es(1) - cur_Es(6)), "        TRANSLATE" 
    else
        write(3,4) cycle, step, cur_Es(1), (cur_Es(1) - cur_Es(6)), "        ROTATE" 
    endif
    write(3,"(150A)") (group_pep(j)%gtype, j=1, pep_res)
close(3)
4   format(i4, i7, 2f20.13, a15)

end subroutine rigid_body_optimization

end module optimization_techniques