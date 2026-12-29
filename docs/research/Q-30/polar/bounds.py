import gzip, json, math, hashlib
from pathlib import Path
here=Path(__file__).resolve().parent
research=here.parent.parent
obs=json.loads((here/'observations.json').read_text())
raw=gzip.decompress((research/'Q-16/polar-air/model-polar.json.gz').read_bytes())
model=json.loads(raw)
# Ratio of radiances at equal wavelength; constants cancel. No Planck spectrum integral claimed.
def b(t,um):
    return 1/math.expm1(14387.76877/(t*um))
cold=obs['manhattan']['T_K']
# Min f even with zero bare reflectance; maximal overlap attained with lowest bright, highest dark.
fmin=1-max(obs['manhattan']['dark_R133'])/min(obs['manhattan']['bright_R133'])
assert abs(fmin-.25)<1e-14
def maxwarm(cold,delta,um,f):
    maxB=(b(cold+delta,um)-(1-f)*b(cold,um))/f
    return 14387.76877/(um*math.log1p(1/maxB))
rows=[]
for warm in [155,160,170,180,190,200,220,240]:
  for delta in [3,5,10]:
    vals=[min(1,(b(cold+delta,um)-b(cold,um))/(b(warm,um)-b(cold,um))) for um in [12.17,12.575,12.98]]
    rows.append(dict(warm_K=warm,tolerance_K=delta,max_warm_fraction=vals[1],spectral_endpoint_range=[min(vals),max(vals)],compatible_at_midpoint=vals[1]>=fmin))
# Q15 band centres, exact nearest observation time with no fitting.
latcols=[float(x.split('_')[1]) for x in model['columns'] if x.startswith('groundK_') and float(x.split('_')[1])<0]
temps={lat:model['columns'].index(f'groundK_{lat}') for lat in latcols}
ices={lat:model['columns'].index(f'iceKgM2_{lat}') for lat in latcols}
sites=[]
for s in obs['sites']:
  # -85 boundary uncertain; include both equal-distance bins.
  dist=min(abs(s['lat']-v) for v in latcols)
  bands=[]
  for lat in latcols:
    if abs(s['lat']-lat)!=dist: continue
    pts=[]
    for ls in [149,160,181.5,193,200,210,219.3,245,250,253,268]:
      r=min(model['rows'],key=lambda x:abs(x[1]-ls))
      pts.append(dict(requested_Ls=ls,Ls=r[1],Ts_K=r[temps[lat]],ice_kg_m2=r[ices[lat]],dry_mbar=r[2]))
    zero=min((r[1] for r in model['rows'] if 193<r[1]<360 and r[ices[lat]]==0),default=None)
    bands.append(dict(lat_mid=lat,points=pts,first_zonal_zero_after_Ls193=zero))
  sites.append(dict(site=s,bands=bands))
# Q17 C3 aggregate at Ls160 already includes Q15 south of 60S. Maximum impossible intervention:
# instantly remove all ice in the 80-90S bands (not physically advocated); only scale comparison.
r160=min(model['rows'],key=lambda x:abs(x[1]-160))
planet_area=144371390882487.03
polar_mass=0
for lat in [-87.5,-82.5]:
    area=planet_area*(math.sin(math.radians(lat+2.5))-math.sin(math.radians(lat-2.5)))/2
    polar_mass+=area*r160[ices[lat]]
q17_mass=8.009e15
budget=dict(Ls=r160[1],Q17_C3_south50_mass_kg=q17_mass,heldout_HEND_central_kg=6.6e15,heldout_HEND_upper_kg=7.2e15,all_80_90S_Q15_mass_kg=polar_mass,hypothetical_remaining_kg=q17_mass-polar_mass,fraction_80_90_mass_needed_central=(q17_mass-6.6e15)/polar_mass,fraction_80_90_mass_needed_upper=(q17_mass-7.2e15)/polar_mass)
output=dict(mass_scale_only=budget,source_model_uncompressed_sha256=hashlib.sha256(raw).hexdigest(),source_series_SHA=model['sourceSHA256'],dark_fraction_lower_bound=fmin,warm_grid=rows,max_compatible_warm_K=[dict(tolerance_K=d,at_midpoint=maxwarm(cold,d,12.575,fmin)) for d in [3,5,10]],zonal_diagnostics=sites)
print(json.dumps(output,indent=2))
