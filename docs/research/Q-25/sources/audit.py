#!/usr/bin/env python3
"""Independent checks of Q25 evidence. No observation used as a Mars coefficient."""
import argparse,json,statistics as st,math
from pathlib import Path
D=Path(__file__).resolve().parent

def calc(j):
 n={r[0]:r[1:] for r in j['nomura_rows']};assert len(n)==9
 f=n['3-E'];s=n['3-D']; assert f[12]==3.5 and f[14]==55.3 and s[12]==136.1 and s[14]==2196.6
 all_saline_deltas=[r[12] for k,r in n.items() if k!='3-E']; all_saline_dic=[r[14] for k,r in n.items() if k!='3-E' and r[14] is not None]
 assert len(all_saline_dic)==6 and f[15]==0
 # Underlying authors' DIC proportions sum to unity as estimated, not our calibrated rejection.
 parts=[.008,.323,.669];assert sum(parts)==1
 g={r[0]:r[1:] for r in j['geilfus_budget_rows']};assert len(g)==29 and g[0][0]==1041
 transfer_pre=[r[-1] for day,r in g.items() if 0<day<26 and r[-1] is not None]
 transfer_melt=[r[-1] for day,r in g.items() if day>=26 and r[-1] is not None]
 growth=g[25.38];first=g[0][0];water_lost=first-growth[0];transfersum=sum(transfer_pre);residual=water_lost-growth[1]-transfersum
 # Do not sum inferred, cumulatively dissolved ikaite with seawater TCO2. Do not repair negative estimates.
 assert len(transfer_melt)==2 and max(transfer_melt)<0 and min(transfer_pre)>0 and 4.5<residual<5.5
 h=j['hu_precipitation_rows']; groups={k:{r[1]:r[2:] for r in h if r[0]==k} for k in ['pH','salinity_ASW','salinity_NaCl','temperature','phosphate']};assert all(len(p)==4 for p in groups.values())
 nacl=groups['salinity_NaCl'];asw=groups['salinity_ASW'];assert groups['temperature'][-10][1] is None
 # For externally forced concentration pump, tau-ts indicates kinetic supersaturation delay; not natural ice formation time.
 delays=[r[3]-r[2] for r in h if r[3] is not None];assert min(delays)>0
 return {
  'status':'laboratory analogues / disproof of universal coefficients; no calibration of IX',
  'nomura':{'observed_natural_seawater_runs':8,'DIC_measured_before_freezing_runs':len(all_saline_dic),'observed_fresh_water_runs':1,'sea_water_delta_headspace_ppm_min_max':[min(all_saline_deltas),max(all_saline_deltas)],'freshwater_delta_headspace_ppm':f[12],'paired_design_but_not_thickness_matched_3D_vs_3E':{'ratio_initial_DIC_concentration':round(s[14]/f[14],6),'ratio_headspace_ppm_difference':round(s[12]/f[12],6),'ice_thickness_mm':[s[9],f[9]],'elapsed_h':[s[13],f[13]],'not_a_partition_coefficient':True},'authors_estimated_DIC_fate_among_frozen_portion':['air 0.008','bulk ice 0.323','drained underlying water 0.669'],'salt_balance_closed':False},
  'geilfus':{'water_DIC_initial_mol':first,'water_DIC_end_growth_mol':growth[0],'ice_DIC_end_growth_mol':growth[1],'water_DIC_change_mol':-water_lost,'published_air_ice_intervals_available_pre_melt':len(transfer_pre),'sum_reported_pre_melt_air_ice_exchange_mol':round(transfersum,5),'unclosed_pre_melt_C_mol_using_reported_intervals':round(residual,5),'authors_rounded_residual_mol':4.9,'one_centimeter_water_height_uncertainty_mol_DIC':4.21,'negative_ikaite_ice_inferred_estimate_count':sum(r[3] is not None and r[3]<0 for r in j['geilfus_budget_rows']),'melt_air_ice_exchange_mol_reported_intervals':transfer_melt,'same_pool_crystals_independent_of_TA_but_not_independent_site':True,'allow_fit_to_close_budget':False},
  'hu':{'table_rows':len(h),'table_rows_with_measured_onset':sum(r[3] is not None for r in h),'identical_base_controls_repeated_in_table':True,'ASW_vs_NaCl_onset_min_at_salinity70':[asw[70][1],nacl[70][1]],'ASW_pH8.5_vs10_onset_min':[groups['pH'][8.5][1],groups['pH'][10][1]],'pH9_salt35_70_105_NaCl_with_PO4_10uM_onset_min':[nacl[i][1] for i in [35,70,105]],'modelled_supersaturation_induction_delay_range_min':[min(delays),max(delays)],'NaCl_no_phosphate_dominant_vaterite':True,'mineral_mass_rate_not_measured_by_onset':True},
  'interpretation':['No unique physical partition into liquid, ice crystal, ice brine, trapped gas and atmosphere follows from these experiments in IX conditions.','Reject assertion that all removed water carbon immediately degasses or remains forever in ice.','Freezing and evaporation concentrate solutes in retained water unless exported; none of those transfers creates or destroys carbon.','Drying eliminates liquid as a solvent reservoir but cannot create unspecified carbonates, and does not prove complete atmosphere escape when adsorption/encapsulation is untested.','Positive growth and negative melt air-ice fluxes (Geilfus) establish reversible possibility under those conditions, not universal sign as a function of water changes.','Ikaite mass requires separately specified finite Ca, C and water/hydrated mineral accounting. pH/alkalinity cannot be inherited from Earth seawater.']}

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);g=p.add_mutually_exclusive_group(required=True);g.add_argument('--check',action='store_true');g.add_argument('--write',action='store_true');a=p.parse_args();o=D/'audit-output.json';s=json.dumps(calc(json.loads((D/'observations.json').read_text())),indent=2,ensure_ascii=False)+'\n'
 if a.write:o.write_text(s)
 else:
  if o.read_text()!=s: raise SystemExit('audit mismatch')
  print('Q25 observation controls verified: 9 runs, 29 budget times, 3 seawater snapshots, 19 Hu onsets (+1 unobserved).')
