Program PepBD

use datatypes
use sys_vars
use utilities
use input
use pdbfile
use database
use energy_calculation
use advanced_function
use optimization_techniques
use omp_lib

implicit none
integer                                         :: step, res_i
real                                            :: ran2, rmsd=0.0
double precision                                :: energy_arr_cur(6)
integer                                         :: SA_cycle = 1
character*100                                   :: pdb_name
integer, allocatable                            :: cg_flags(:)
type(databackup), allocatable                   :: backbone_backup(:) 
type(groupdetails), allocatable                 :: group_pep(:), group_rec(:), original_pep(:)
type(energyparameters), allocatable             :: para_pep(:), para_rec(:)
                                              
call inputfile !read in the input file
call calc_system_size !determine size of system

!seed random number generator
if (ran_seed(1).eq.-1) then
    call RANDOM_SEED()
else
    call RANDOM_SEED(put=[ran_seed,ran_seed,ran_seed,ran_seed,ran_seed,ran_seed,ran_seed,ran_seed])
endif

!#### BIG BLOCK OF MEMORY ALLOCATIONS #####

!peptide parameters
allocate(backbone_backup(pep_res))
allocate(group_pep(pep_res))
allocate(Tgroup_pep(pep_res))
allocate(para_pep(pep_res))
allocate(residuesite(pep_res))
allocate(res_starts(pep_res))
allocate(res_ends(pep_res))
allocate(sc_starts(pep_res))
allocate(sc_ends(pep_res))
allocate(original_pep(pep_res))
allocate(atom(atom_per_pep_res, pep_res))
allocate(numex_pep(atom_per_pep_res, pep_res))
allocate(numex4_pep(atom_per_pep_res, pep_res))
allocate(inb_pep(2,20,atom_per_pep_res, pep_res))
allocate(inb4_pep(2,60,atom_per_pep_res, pep_res))
allocate(atomid_pep(atom_per_pep_res, pep_res))
allocate(mdcrd_pep(3,atom_per_pep_res, pep_res))
allocate(charge_pep(atom_per_pep_res, pep_res)) 
allocate(epsion_pep(atom_per_pep_res, pep_res))
allocate(r_pep(atom_per_pep_res, pep_res))
allocate(rborn_pep(atom_per_pep_res, pep_res))
allocate(fs_pep(atom_per_pep_res, pep_res))
allocate(dielecons_pep(atom_per_pep_res, pep_res))
allocate(phis(pep_res))
allocate(psis(pep_res))
allocate(energy_per_res(pep_res, 4))
allocate(res_coords_flags(pep_res))
allocate(res_params_flags(pep_res))
allocate(aa_groups(40,pep_res))
allocate(cg_flags(pep_res))
allocate(atoms_per_res(pep_res))
allocate(res_overlap_flags(pep_res))

!Receptor parameters
allocate(group_rec(rec_res))
allocate(para_rec(rec_res))
allocate(mdcrd_rec(3, atom_num_rec))
allocate(charge_rec(atom_num_rec)) 
allocate(epsion_rec(atom_num_rec))
allocate(r_rec(atom_num_rec))
allocate(rborn_rec(atom_num_rec))
allocate(fs_rec(atom_num_rec))
allocate(dielecons_rec(atom_num_rec))

!GB Solvation parameters
if (solvation_flag.eq.1) then
    allocate(alpha_pep_comp(atom_per_pep_res, pep_res))
    allocate(alpha_pep_iso(atom_per_pep_res, pep_res))
    allocate(integrals_rec_iso(atom_num_rec))
    allocate(alpha_rec_comp(atom_num_rec))
    allocate(alpha_rec_iso(atom_num_rec))
    allocate(integrals_comp_rec_from_pep(atom_num_rec, pep_res)) 
    allocate(integrals_comp_pep_from_rec(atom_per_pep_res, pep_res))
endif

!pairwise distances
allocate(rij_matrix_pep(atom_per_pep_res, atom_per_pep_res, pep_res, pep_res))
allocate(rij_matrix_comp(atom_num_rec, atom_per_pep_res, pep_res))
allocate(rij_matrix_rec(atom_num_rec, atom_num_rec))

!General PepBD parameters
allocate(SEQ_PerRes_attempts(pep_res))
allocate(SEQ_PerRes_success(pep_res))
allocate(lbres(atom_num))
if (NP_flag .eq. 1) allocate(LCPO_indices(atom_num))
SEQ_PerRes_attempts = 0; SEQ_PerRes_success = 0

!#### END OF : BIG BLOCK OF MEMORY ALLOCATIONS #####

!#### SYSTEM PREPARATION #####
call prep_output !prepare output files
call load_system(group_pep, group_rec, original_pep, backbone_backup) !read pdb file for system
call PH_checking(group_pep, pep_res) !check amino acid names in pdb file match with pH of design
if (receptor_name=="protein") call PH_checking(group_rec, rec_res) 
call load_library !load all parameters from PepBD library files 

!load parameters for receptor 
call load_rec_params_from_library(group_rec, para_rec, rec_res_lib, num_rec_res_types)
call load_coords(group_rec, 2)
call load_params_to_array(group_rec, para_rec, 2)
if (solvation_flag.eq.1) call calc_rec_iso_GB_energy !calculate GB and NP energy of receptor (note that NP energy is currently not calculated)

!load parameters for initial peptide
do res_i=1, pep_res
    call load_res_params_from_library(group_pep, para_pep, res_i, aa_lib, 3*num_AAs_total)
enddo

!tell program that before an energy calculation, need to form atom links and load peptide coords/params into array format
atom_links_flag = 1; res_params_flags = 1; res_coords_flags = 1 

!setup important variables
cg_flags = 0 !turn off coarse-graining of sidechains for all design (not fully implemented into PepBD yet) 

!#### END OF: SYSTEM PREPARATION #####

if (check_init_structure.eq.1) then !verify there are no steric overlaps in the starting structure
    call check_backbone_overlap(group_pep, para_pep, res_i)
    if (res_i.eq.0) then
        write(5,"(A)") "Starting structure has steric overlap with receptor!"
        write(5,"(A)") "Please fix the input structure and restart PepBD"
        stop
    endif
endif

if (restart_flag.eq.0) then
    if (initial_randomize.eq.1) then !do a short design before randomizing peptide sequence to get baseline for a "good" peptide binder
        call bindingenergy_full(group_pep, para_pep, energy_arr_cur)
        energy_arr_best = energy_arr_cur

        !If we are using simulated annealing for design, then use the final temperature for this design stage
        if (SA_flag.eq.1) then
            ekt_seq = SA_T_end
            ekt_backbone = SA_T_end
        endif
        
        do step=1,steps_before_randomize
            call sequence_optimization(group_pep, group_rec, para_pep, backbone_backup, step, 0, energy_arr_cur)
        enddo

        write(pdb_name, "(I0,A,I0,A,I0)") 0, "_", step+1, "_", 0
        call writepdb_sys(group_pep, group_rec, pdb_name)

        !store coordinates of backbone 
        call backbone_backup_file(backbone_backup, 0, 0)
    endif

    !prepare peptide for PepBD
    call fit_to_hydration_range(group_pep, para_pep, backbone_backup) !adjust hydration properties of peptide to match input file specifications
    call replace_extra_tryptophans(group_pep, para_pep, backbone_backup) !replace tryptophans with valine if above the tryptophan limit
    call replace_excluded_AAs(group_pep, para_pep, backbone_backup) !replace all amino acids excluded in design
    call sequence_randomization(group_pep, para_pep, backbone_backup) !randomize the amino acid sequence 
endif

!*********************************
!    THE MAIN DESIGN PROCESS    
!*********************************

!if we doing simulated annealing, then specify starting annealing temperature
if (SA_flag.eq.1) then
    !if peptide designe being started from intermediate point, then reduce the temperature based on how far annealing progressed in previous design
    if (restart_flag.eq.1) then
        ekt_seq = ekt_seq * (SA_fraction)**(SA_start_cycle-1)
        ekt_backbone = ekt_seq
    else
        ekt_seq = SA_T_start
        ekt_backbone = SA_T_start
    endif
endif

call bindingenergy_full(group_pep, para_pep, energy_arr_cur) !get binding energy of initial complex

!The main design loop. Very pretty.
write (*,"(A)") "Beginning peptide design!"
do SA_cycle=SA_start_cycle, SA_num_cycles

    !write pdbfile for peptide
    write(pdb_name, "(I0,A,I0,A,I0)") SA_cycle, "_", 0, "_", 0
    call writepdb_sys(group_pep, group_rec, pdb_name)
    
    !determine number of steps, depending on whether using simulated annealing or constant temperature design
    if (SA_flag.eq.0) then
        step = nstep_start
        open(5, file="output.txt", access="append")
            write(5,"(A, I0, A, F5.3)") "Simulated annealing cycle: ", SA_Cycle, ", kT:", ekt_seq
        close(5)
    else
        step = 1
    endif

    write(*,"(A,I0)") "Starting design cycle ", SA_cycle

    !design peptide for N steps at current system temperature!
    do while (step.le.steps_per_cycle)
        if(SA_cycle.eq.1. .and. step.le.steps_before_conf_change) then !don't do conformation changes at beginning of design --> we just randomized the sequence, so there is no point in optimizing the structure yet
            call sequence_optimization(group_pep, group_rec, para_pep, backbone_backup, step, SA_cycle, energy_arr_cur)
        else
            !either change sequence o backbone
            call RANDOM_NUMBER(ran2)
            if(ran2.lt.seq_switch) then 
                call sequence_optimization(group_pep,               group_rec, para_pep, backbone_backup, step, SA_cycle, energy_arr_cur)
            else
                call backbone_optimization(group_pep, original_pep, group_rec, para_pep, backbone_backup, step, SA_cycle, energy_arr_cur)
            endif
        endif

        !write RMSD of peptide to output file
        call write_RMSD_data(group_pep, original_pep, SA_cycle, step, rmsd)

        !backup backbone coordinates
        call backbone_backup_file(backbone_backup, SA_cycle, step)

        !periodically write the system into a pdb file
        if(mod(step,PDB_gen_freq).eq.0) then
            write(pdb_name, "(I0,A,I0,A,I0)") SA_cycle, "_", step+1, "_", 0
            call writepdb_sys(group_pep, group_rec, pdb_name)
        endif
        step = step + 1
    enddo

    !do simulated annealing bookkeeping
    if (SA_flag.eq.1) then
        ekt_seq = ekt_seq * SA_fraction
        ekt_backbone = ekt_backbone * SA_fraction
    endif
enddo

!write out probability data
call write_design_statistics

!deallocate memory and end program
deallocate(backbone_backup)
deallocate(group_pep)
deallocate(Tgroup_pep)
deallocate(para_pep)
deallocate(residuesite)
deallocate(res_starts)
deallocate(res_ends)
deallocate(sc_starts)
deallocate(sc_ends)
deallocate(original_pep)
deallocate(atom)
deallocate(numex_pep)
deallocate(numex4_pep)
deallocate(inb_pep)
deallocate(inb4_pep)
deallocate(atomid_pep)
deallocate(mdcrd_pep)
deallocate(charge_pep) 
deallocate(epsion_pep)
deallocate(r_pep)
deallocate(rborn_pep)
deallocate(fs_pep)
deallocate(dielecons_pep)
deallocate(res_overlap_flags)
deallocate(phis)
deallocate(psis)
deallocate(energy_per_res)
deallocate(res_coords_flags)
deallocate(res_params_flags)
deallocate(aa_groups) 
deallocate(cg_flags)

!Receptor parameters
deallocate(group_rec)
deallocate(para_rec)
deallocate(mdcrd_rec)
deallocate(charge_rec) 
deallocate(epsion_rec)
deallocate(r_rec)
deallocate(rborn_rec)
deallocate(fs_rec)
deallocate(dielecons_rec)

!pairwise distances
deallocate(rij_matrix_pep)
deallocate(rij_matrix_comp)
deallocate(rij_matrix_rec)

!General simulation parameters
deallocate(SEQ_PerRes_attempts)
deallocate(SEQ_PerRes_success)
if (NP_flag .eq. 1) deallocate(LCPO_indices)
deallocate(lbres)

!GB Solvation parameters
if (solvation_flag.eq.1) then
    deallocate(alpha_pep_comp)
    deallocate(alpha_pep_iso)
    deallocate(alpha_rec_comp)
    deallocate(alpha_rec_iso)
    deallocate(integrals_rec_iso)
    deallocate(integrals_comp_rec_from_pep)
    deallocate(integrals_comp_pep_from_rec)
endif

end program PepBD