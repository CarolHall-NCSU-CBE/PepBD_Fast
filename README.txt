~~~ COMPILING PepBD
1. Download files from Github: https://github.ncsu.edu/HallGroup/PepBD/
    -Only the "Main" directory is needed

2. Upload files to HPC

3. Compile the Fortran program using compile.sh
    -first load intel environment  (e.g. module load intel)
    -execute bash script via "bash compile.sh"

4. Organize the files
    - Make directory named "PepBD" in my home directory (path is "~/PepBD/")
    - move lib.zip to "~/PepBD/" and unzip


~~~ RUNNING PepBD
1. Navigate to desired directory

1. Prepare the pdb file of the system
	- Reorder so the peptide to be designed comes first in the file, followed by the receptor
	- Remove any lines that do not have atomic coordinates, including TER
    - FOR PROTEIN RECEPTOR ONLY: if residue is N-terminal or C-terminal version of amino acid, then add "N" or "C" to residue name in pdb file (e.g. ASN --> NASN)

2. Make a directory name "pdbfiles" 

3. Modify input.txt file as necessary, using example input file in the Github as template
    - Be sure to change path to lib directory if it is not located at ~/PepBD/

4. Submit the job using commands appropriate to your HPC system

~~~ ANALYZING PepBD RESULTS
PepBD outputs the following files
	-energyprofile.txt: contains the score and energies at each PepBD step
	-energydetails.txt: contains the sequence, energy, and move type for each peptide modification
    -minimumenergy.txt: contains the lowest scoring energies and associated design step over the PepBD trajectory
	-output.txt: contains parameters used by PepBD, likelihood of accepting move types, likelihood of accepting mutations at different positions of the peptide
	-pdbfiles: directory containing pdbs generated both periodically and for lowest scoring peptides
	-rmsd.txt: RMSD of peptide backbone relative to the starting peptide backbone

The directory "Python" contains some scripts that can analyze the PepBD results. You will likely need to modify to specify the location to your PepBD files.