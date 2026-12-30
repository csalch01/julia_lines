mol = {'H2O1', 'C1O2', 'O3', 'N2O1', 'C1O1', 'C1H4', 'O2', 'N1O1', 'N1O2', 'H1N1O3', 'N2', 'H2S1', 'H2'}; % Molecular species list
hapi_atm = zeros(numel(Temp_init_conv),numel(mol)+4);
z_init = flip(0:1:150) % Define altitude vector in km
hapi_atm(:,1) = z_init';
hapi_atm(:,2) = chemistry.x_p_bar_; % Pressure in bar from Fastchem
hapi_atm(:,3) = chemistry.T_K_; % Temperature in Kelvin from Fastchem
hapi_atm(:,4) = chemistry.n_g_cm_3_; % Total number density in cm^-3 from Fastchem

k = 1.380649e-16; % Boltzmann's constant in cm^2 g s^-2
p = 1000 .* hapi_atm(:,2);

for i = 1:numel(mol)
    hapi_atm(:, i+4) = chemistry.n_g_cm_3_ .* chemistry.(mol{i});
end

outfile = 'C:\Users\conno\OneDrive\Desktop\Cadet Things\Pillars\Academics\Research Projects\TRAPPIST Thesis\Phase 3\Opacity Curves\HITRAN\Input\Earth\atm\current.dat';
ncol = size(hapi_atm, 2);
fmt  = [repmat('%16.6e ', 1, ncol-1), '%16.6e\n'];

fid = fopen(outfile, 'w');
if fid == -1, error('Could not open %s for writing', outfile); end
fprintf(fid, fmt, hapi_atm');
fclose(fid);
clear ans fid fmt i k mol ncol outfile p