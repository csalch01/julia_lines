<img width="354" height="228" alt="absorption" src="https://github.com/user-attachments/assets/e0d13053-df84-4bff-be8a-5f1a678d8103" />
# julia_lines
I wrote this subroutine as part of my undergraduate thesis for 1D atmospheric radiative transfer calculations. It makes use of the HITRAN API (HAPI) through the Atmosphericabsorption.jl package to compute total line-by-line spectral opacity (standard, collision-induced absorption, water vapor continuum, aggregate) at layer midpoints over a desired wavenumber range.

<img width="354" height="228" alt="absorption" src="https://github.com/user-attachments/assets/e0d13053-df84-4bff-be8a-5f1a678d8103" />

# Prerequisites
Install Julia and Atmosphericabsorption.jl in alignment with:
https://remotesensingtools.github.io/AtmosphericAbsorption.jl/dev/getting_started
I did the above through WSL, but you could use a variety of different environments.

Also ensure that your Julia environment includes the ```DelimitedFiles```, ```HDF5```, and ```Printf``` packages.

# Input
**Config**\
```julia_lines``` requires you to supply the initial atmospheric structure in the form of a ```.dat``` file. You can use the ```structure.m``` MATLAB script for this purpose:
1. Import an atmospheric chemistry file with pressure (bar), temperature (K), total number density ($cm^{-3}$), and species-specific volume mixing ratios (VMR) to MATLAB in alignment with the attached ```chemistry.dat``` example with the workspace name "```chemistry```" as a table. This script automatically uses the output file from the chemical equilibrium code ```Fastchem``` (https://github.com/newstrangeworlds/fastchem), but you can use or create whatever file you like, so long as it follows the same scheme, or you re-program the ```hapi_atm``` lines to correspond with your columns. Ensure that your column headers for species VMR are in Hill Notation (ex. H2O1 rather than H2O).
2. Specify your desired list of chemical species in ```mol``` in Hill Notation. Ensure that your species exist in the HITRAN database: https://hitran.org/lbl/. If including collision-induced absoYou must also configrption or the water vapor continuum, ensure that this data exists as well.
3. Specify your altitude layer interfaces (km) in ```z_init```. Note that while the output will be at layer midpoints, the code requires interface input to interpolate between.
4. Specify the output file path for the config in ```outfile```. Note that ```julia_lines``` will need to point to and read from this path in order to function.

**Script**\
In ```julia_lines.jl```:
1. Specify ```atm_file_path``` as identical to ```outfile``` from the config.
2. Specify ```output_h5_path``` as the directory for your opacity output.
3. Specify ```nu_min```, ```nu_max```, and ```nu_step``` as the minimum, maximum, and step wavenumbers for your spectrum.
4. Specify ```species_list``` as the same list of chemical species from the config's ```mol``` parameter.
5. If including collision-induced absorption, list the collision pairs under ```cia_list``` as demonstrated, including the CIA filenames for each pair found at: https://hitran.org/cia/
6. Specify ```lineprofile``` as the type of lineshape that you would like to use in your calculation. I recommend Voigt (default), as it includes the optimal combination of accuracy and data availability.
7. Specify ```wing_cutoff``` as the margin outside of which you will clip a line profile to zero.

# Citing HITRAN
Line data come from the HITRAN database. If you publish results computed with them through this package, please cite the HITRAN edition you used (HITRAN2024 for current downloads) and, where applicable, HAPI.
