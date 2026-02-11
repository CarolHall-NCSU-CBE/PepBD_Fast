ifx -c -O2 datatypes.f90
ifx -c -O2 sys_vars.f90
ifx -c -O2 input.f90
ifx -c -O2 math.f90
ifx -c -O2 utilities.f90
ifx -c -O2 pdbfile.f90
ifx -c -O2 database.f90 -diag-disable 8291
ifx -c -O2 surface_area.f90
ifx -c -O2 energy_calculation.f90
ifx -c -O2 advanced_function.f90
ifx -c -O2 optimization_techniques.f90
ifx -c -O2 PepBD.f90
ifx -O2 -o main *.o -qmkl=sequential
rm *.o *.mod *f90