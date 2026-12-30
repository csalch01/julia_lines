# julia_lines
I wrote this subroutine as part of my undergraduate thesis for 1D atmospheric radiative transfer calculations. It makes use of the HITRAN API (HAPI) through the Atmosphericabsorption.jl package to compute total line-by-line spectral opacity (standard, collision-induced absorption, water vapor continuum, aggregate) at layer midpoints over a desired wavenumber range.

**Prerequisites**
Install Julia and Atmosphericabsorption.jl in alignment with:
https://remotesensingtools.github.io/AtmosphericAbsorption.jl/dev/getting_started
I did the above through WSL, but you could use a variety of different environments.

Also ensure that your Julia environment includes the ```DelimitedFiles```, ```HDF5```, and ```Printf``` packages.

**Input**
```julia_lines``` requires you to supply the initial atmospheric structure in the form of a ```.dat``` file. You can use the ```structure.m``` MATLAB script for this purpose:
1. Import an atmospheric chemistry file with pressure (bar), temperature (K), total number density ($cm^{-3}), and species-specific volume mixing ratios (VMR) to MATLAB in alignment with the attached ```chemistry.dat``` example with the workspace name "```chemistry```" as a table. This script automatically uses the output file from the chemical equilibrium code ```Fastchem``` (https://github.com/newstrangeworlds/fastchem), but you can use or create whatever file you like, so long as it follows the same scheme, or you re-program the ```hapi_atm``` lines to correspond with your columns. Ensure that your column headers for species VMR are in Hill Notation (ex. H2O1 rather than H2O).
2. Specify your desired list of chemical species in ```mol``` in Hill Notation. Ensure that your species exist in the HITRAN database: https://hitran.org/lbl/. If including collision-induced absoYou must also configrption or the water vapor continuum, ensure that this data exists as well.
3. Specify your altitude layer interfaces (km) in ```z_init```. Note that while the output will be at layer midpoints, the code requires interface input to interpolate between.
4. Specify the output file path for the config in ```outfile```. Note that ```julia_lines``` will need to point to and read from this path in order to function.

In ```julia_lines.jl```:
1. 
