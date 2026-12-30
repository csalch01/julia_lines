using AtmosphericAbsorption
using DelimitedFiles
using HDF5
using Printf

# ==============================================================================
# --- 1. CONFIGURATION PARAMETERS ---
# ==============================================================================
atm_file_path = "/mnt/c/Users/conno/OneDrive/Desktop/Cadet Things/Pillars/Academics/Research Projects/TRAPPIST Thesis/Phase 3/Opacity Curves/HITRAN/Input/Earth/atm/current.dat"
output_h5_path = "./Output/Earth/mol_abs.h5"

cia_dir = "/mnt/c/Users/conno/OneDrive/Desktop/Cadet Things/Pillars/Academics/Research Projects/TRAPPIST Thesis/Phase 3/Opacity Curves/HITRAN/Input/Earth/CIA"

nu_min = 1300.0
nu_max = 2000.0
nu_step = 0.01

species_list = [
    :H2O, :CO2, :O3, :N2O, :CO, :CH4, :O2, :NO, :NO2, :HNO3, :N2, :H2S, :H2
]

cia_list = [
    (:O2, :O2, "O2-O2_2024.cia"),
    (:N2, :N2, "N2-N2_2021.cia"),
    (:O2, :N2, "O2-N2_2024.cia"),
    (:H2, :H2, "H2-H2_2011.cia"),
    (:H2, :CH4, "H2-CH4_norm_2011.cia"),
    (:CH4, :CH4, "CH4-CH4_2011.cia")
]

line_profile = AtmosphericAbsorption.Voigt()
wing_cutoff = 40.0
partition_function = AtmosphericAbsorption.TIPS2021PF()

# ==============================================================================
# --- PROGRESS BAR FUNCTION ---
# ==============================================================================
function show_progress_bar(layer_idx, total_layers, item_idx, total_items, item_str)
    bar_width = 30
    
    layer_frac = layer_idx / total_layers
    layer_filled = round(Int, bar_width * layer_frac)
    layer_bar = "[" * repeat("=", layer_filled) * repeat(" ", bar_width - layer_filled) * "]"
    
    item_frac = item_idx / total_items
    item_filled = round(Int, bar_width * item_frac)
    item_bar = "[" * repeat("=", item_filled) * repeat(" ", bar_width - item_filled) * "]"
    
    @printf("\rLayer %d/%d %s %3d%% | %-12s %s %3d%%", 
            layer_idx, total_layers, layer_bar, round(Int, layer_frac*100), 
            item_str, item_bar, round(Int, item_frac*100))
end

# ==============================================================================
# --- 2. READ ATMOSPHERE FILE ---
# ==============================================================================
println("Reading atmosphere file...")
atm_data = readdlm(atm_file_path, comments=true)

altitude_km = atm_data[:, 1]
pressure_bar = atm_data[:, 2]
temperature_K = atm_data[:, 3]
number_densities = atm_data[:, 5:4+length(species_list)]

n_levels = length(altitude_km)
n_layers = n_levels - 1
pressure_hPa = pressure_bar * 1000.0

species_idx = Dict(species => i for (i, species) in enumerate(species_list))

# ==============================================================================
# --- 3. PRE-LOAD MODELS ---
# ==============================================================================
models = Dict()
total_species = length(species_list)

println("\nPre-loading LBL models...")
for (idx, species) in enumerate(species_list)
    print("[$(idx)/$(total_species)] Loading $species... ")
    try
        db = AtmosphericAbsorption.load_hitran(species; numin=nu_min, numax=nu_max)
        model = AtmosphericAbsorption.LineByLineModel(
            db, 
            partition_function; 
            profile = line_profile, 
            wing_cutoff = wing_cutoff
        )
        models[species] = model
        println("Done.")
    catch e
        println("WARNING: Could not load $species. Skipping. Error: $e")
    end
end

wavenumber_grid = collect(nu_min:nu_step:nu_max)
cia_models = Dict()
total_cia = length(cia_list)

if total_cia > 0
    println("\nPre-loading CIA models...")
    for (idx, (sp1, sp2, filename)) in enumerate(cia_list)
        print("[$(idx)/$(total_cia)] Loading CIA $sp1-$sp2... ")
        try
            full_cia_path = joinpath(cia_dir, filename)
            tcia = AtmosphericAbsorption.load_cia(full_cia_path, wavenumber_grid)
            cia_models[(sp1, sp2)] = tcia
            println("Done.")
        catch e
            println("WARNING: Could not load CIA file $filename. Error: $e")
        end
    end
end

# Pre-load MT_CKD Table
println("\nPre-loading MT_CKD Continuum Table...")
mtckd_table = AtmosphericAbsorption.load_mtckd()
mtckd_band = AtmosphericAbsorption.build_mtckd_band(mtckd_table, wavenumber_grid)
println("Done.")

# ==============================================================================
# --- 4. MAIN CALCULATION LOOP ---
# ==============================================================================
println("\nStarting absorption coefficient calculation...")

# Initialize matrices
total_lbl_coef = zeros(n_layers, length(wavenumber_grid))      # Total LBL (all gases)
total_h2o_lbl_coef = zeros(n_layers, length(wavenumber_grid))  # Pure H2O LBL
total_cont_coef = zeros(n_layers, length(wavenumber_grid))     # H2O Continuum
total_cia_coef = zeros(n_layers, length(wavenumber_grid))      # CIA
total_abs_coef = zeros(n_layers, length(wavenumber_grid))      # Aggregate

total_items = total_species + total_cia
start_time = time()

for l in 1:n_layers
    T_layer = (temperature_K[l] + temperature_K[l+1]) / 2.0
    P_layer = (pressure_hPa[l] + pressure_hPa[l+1]) / 2.0
    
    current_item = 0
    
    # Get H2O density and partial pressure for this layer
    idx_h2o = species_idx[:H2O]
    n_h2o_layer = (number_densities[l, idx_h2o] + number_densities[l+1, idx_h2o]) / 2.0
    
    # Calculate total air density to get VMR
    n_air_layer = (atm_data[l, 4] + atm_data[l+1, 4]) / 2.0
    
    # Partial pressures in hPa
    vmr_h2o = (n_air_layer > 0) ? (n_h2o_layer / n_air_layer) : 0.0
    p_h2o = vmr_h2o * P_layer
    p_dry = (1.0 - vmr_h2o) * P_layer
    
    # --- 4a. Line-by-Line Species ---
    for (i, species) in enumerate(species_list)
        current_item += 1
        if !haskey(models, species)
            continue 
        end
        
        n_density_layer = (number_densities[l, i] + number_densities[l+1, i]) / 2.0
        if n_density_layer <= 0
            continue
        end
        
        show_progress_bar(l, n_layers, current_item, total_items, string(species))
        
        sigma = AtmosphericAbsorption.compute_cross_section(models[species], wavenumber_grid, P_layer, T_layer)
        
        # Add to total LBL matrix
        total_lbl_coef[l, :] .+= n_density_layer .* sigma
        
        # --- ISOLATE H2O LBL AND ADD MT_CKD CONTINUUM ---
        if species == :H2O
            # Store pure H2O LBL
            total_h2o_lbl_coef[l, :] .+= n_density_layer .* sigma
            
            # Calculate continuum cross-section [cm^2/molecule]
            sigma_cont = AtmosphericAbsorption.h2o_continuum(mtckd_band, T_layer, p_h2o, p_dry)
            
            # Add to continuum matrix
            total_cont_coef[l, :] .+= n_density_layer .* sigma_cont
        end
    end
    
    # --- 4b. CIA Pairs ---
    for (sp1, sp2, _) in cia_list
        current_item += 1
        if !haskey(cia_models, (sp1, sp2))
            println("CIA model for ($sp1, $sp2) NOT loaded. Skipping.")
            continue
        end
        
        if !haskey(species_idx, sp1) || !haskey(species_idx, sp2)
            @warn "CIA pair ($sp1, $sp2) not found in species_list. Skipping."
            continue
        end
        
        idx1 = species_idx[sp1]
        idx2 = species_idx[sp2]
        
        n1_density = (number_densities[l, idx1] + number_densities[l+1, idx1]) / 2.0
        n2_density = (number_densities[l, idx2] + number_densities[l+1, idx2]) / 2.0
        
        if n1_density <= 0 || n2_density <= 0
            continue
        end
        
        show_progress_bar(l, n_layers, current_item, total_items, "$sp1-$sp2")
        
        sigma_cia = AtmosphericAbsorption.cia_cross_section(cia_models[(sp1, sp2)], T_layer)
        
        # Fix negative artifacts from linear interpolation
        sigma_cia = max.(sigma_cia, 0.0)
        
        # Add to CIA matrix
        total_cia_coef[l, :] .+= n1_density .* n2_density .* sigma_cia
    end
    
    show_progress_bar(l, n_layers, total_items, total_items, "DONE")
end

println() 

# Calculate aggregate
total_abs_coef .= total_lbl_coef .+ total_cont_coef .+ total_cia_coef

elapsed = time() - start_time
@printf("\nComputation complete in %.2f seconds.\n", elapsed)

# ==============================================================================
# --- 5. SAVE RESULTS ---
# ==============================================================================
println("Saving results to $output_h5_path...")
altitude_midpoints = (altitude_km[1:end-1] .+ altitude_km[2:end]) ./ 2.0

h5open(output_h5_path, "w") do file
    write(file, "wavenumber", wavenumber_grid)
    write(file, "altitude_layers", altitude_midpoints)
    
    # Save the separate matrices
    write(file, "abs_coef_lbl_total", total_lbl_coef)
    write(file, "abs_coef_h2o_lbl", total_h2o_lbl_coef) # <--- New dataset for pre-MT_CKD H2O
    write(file, "abs_coef_cont", total_cont_coef)
    write(file, "abs_coef_cia", total_cia_coef)
    write(file, "abs_coef_total", total_abs_coef)
end
println("Done! File saved.")