#!/usr/bin/env python3
"""Dimensional reference calculations, not a climate model or inference of reservoir geometry."""
import json, math
from pathlib import Path
src=json.loads(Path(__file__).with_name("SOURCES.json").read_text())
s=src["scenario_assumptions"]; p,g,R,a=s["p_Pa"],s["g_m_s2"],s["R_J_mol_K"],s["planet_radius_m"]
m=p/g; area=4*math.pi*a*a
entries=src["gas_thermochemistry"]["entries"]
cp={name:[x["cp_200"]*1000/x["molar_mass_g_mol"],x["cp_300"]*1000/x["molar_mass_g_mol"]] for name,x in entries.items()}
cv={name:[cp0-R*1000/entries[name]["molar_mass_g_mol"] for cp0 in rng] for name,rng in cp.items()}
all_cp=[min(x[0] for x in cp.values()),max(x[1] for x in cp.values())]
soil=src["soil"]; density=soil["density_kg_m3"]["interquartile_range"]
C=[rho*soil["cp_soil_assumed_J_kg_K"] for rho in density]; k=soil["k_W_m_K"]
kr=[k["central"]-k["one_sigma"],k["central"]+k["one_sigma"]]
alpha=[kr[0]/C[1],kr[1]/C[0]]
sol=s["sol_duration_s"]; yr=sol*s["sols_per_Mars_year"]
rad=src["radiation"]; sig=s["sigma_W_m2_K4"]
out={
"column_mass_kg_m2":m,"spherical_area_m2":area,"uniform_atmospheric_mass_kg":m*area,
"cp_mass_J_kg_K":cp,"cv_mass_J_kg_K":cv,
"CO2_column_heat_capacity_J_m2_K":[m*x for x in cp["CO2"]],
"five_species_unconstrained_mixture_column_heat_capacity_J_m2_K":[m*x for x in all_cp],
"uniform_whole_atmosphere_CO2_heat_capacity_J_K":[m*area*x for x in cp["CO2"]],
"uniform_whole_atmosphere_five_species_heat_capacity_J_K":[m*area*x for x in all_cp],
"soil_conditional_volumetric_heat_capacity_J_m3_K":C,
"soil_conditional_diffusivity_m2_s":alpha,
"homogeneous_diurnal_skin_depth_m":[math.sqrt(x*sol/math.pi) for x in alpha],
"formal_seasonal_skin_depth_m_extrapolation_not_measured":[math.sqrt(x*yr/math.pi) for x in alpha],
"modern_annual_mean_TOA_incident_times_sol_J_m2":rad["global_annual_mean_TOA_incident_W_m2"]*sol,
"modern_annual_mean_emitted_times_sol_J_m2":rad["emitted_W_m2"]*sol,
"surface_blackbody_emission_W_m2":{T:sig*T**4 for T in (200,250,300)},
"absolute_underground_reservoir_energy_J":None
}
print(json.dumps(out,indent=2,allow_nan=False))
