"""Hydrostatic fixed mass diagnostic and primary Viking diurnal pressure controls.
Usage: python run.py /path/to/vl_tbin.dat [--fetch]
"""
import math,json,hashlib,sys,urllib.request
from pathlib import Path
from collections import defaultdict
import numpy as np
path=Path(sys.argv[1]); url="https://pdsatmospheres.nmsu.edu/PDS/data/vl_1001/data/vl_tbin.dat"
if '--fetch' in sys.argv:
 with urllib.request.urlopen(url,timeout=60) as f:path.write_bytes(f.read())
data=path.read_bytes()
assert hashlib.sha256(data).hexdigest()=="0b284e951d0a195e93999bdc81538399b2800593cfcb820f88f2ba37a126f9ff"
days=defaultdict(list)
for s in data.decode().splitlines():
 if not s.strip():continue
 assert len(s)==147
 site=s[:4].strip();year=int(s[4:6]);ls=float(s[6:14]);sol=int(s[14:19]);hb=int(s[19:22])
 if s[82:85].strip() or s[99:102].strip() or int(s[32:37])<=0 or int(s[27:32])<=0:continue
 p=100*float(s[76:82]); T=float(s[85:92])
 if 200<p<1500 and 100<T<350:days[(site,year,sol)].append((ls,hb,p,T))
rows=[]
for key,di in sorted(days.items()):
 a=np.array(di)
 if len(a)<22 or len(set(a[:,1]))!=len(a):continue
 p,T=a[:,2],a[:,3]
 for r in a:rows.append((*key,int(r[0]//90),int(r[1]),r[2]/p.mean()-1,r[3]/T.mean()-1))
cols=['site','year','sol','quarter','hour','x','y']
# x is pressure residual, y is temperature residual.
train=[r for r in rows if r[0]=='VL2' and r[1]==1]
test=[r for r in rows if r[0]=='VL2' and r[1]==2]
# Fixed-volume ideal gas p'/p=T'/T; hydrostatic fixed-area mass p'/p=0.
fit=lambda d:sum(r[5]*r[6] for r in d)/sum(r[6]**2 for r in d)
alpha=fit(train)
# purely observational phase climatology.
phase=defaultdict(list)
for r in train:phase[r[4]].append(r[5])
pred=lambda r:sum(phase[r[4]])/len(phase[r[4]])
held=[r for r in test if r[4] in phase]
def score(d):
 a=np.array([[r[5],r[6],pred(r)] for r in d])
 ref=a[:,0]
 return dict(n=len(d),distinct_sols=len({r[2] for r in d}),pressure_rms_pct=100*np.sqrt(np.mean(ref**2)),temperature_rms_pct=100*np.sqrt(np.mean(a[:,1]**2)),corr=float(np.corrcoef(ref,a[:,1])[0,1]),rmse_pct={k:float(100*np.sqrt(np.mean((ref-v)**2))) for k,v in [('fixed_mass',0),('fixed_volume',a[:,1]),('train_alpha',alpha*a[:,1]),('train_phase',a[:,2])]})
# independent upper-layer pressure and mass budgets, dry CO2 idealized whole isothermal column
g=3.71; R=188.9; cp=735.; pref=636.
def hydro(T,terrain,zref,totalpressure):
 H=[R*t/g for t in T]; w=[math.exp(-(zref-z)/h) for z,h in zip(terrain,H)]
 p00=[totalpressure/2]*2 # equal area initial surface pressure
 pz0=[s*x for s,x in zip(p00,w)]
 pr=totalpressure/sum(1/x for x in w)
 p1=[pr/x for x in w]
 dm=[(q-p)/g for q,p in zip(p1,p00)]
 e=sum(m*(cp*t+g*z) for m,t,z in zip(dm,T,terrain))
 assert abs(sum(dm))<1e-10
 assert max(abs(p*x-pr) for p,x in zip(p1,w))<1e-9
 return dict(T=T,surface_z=terrain,reference_z=zref,scale_height_m=H,initial_surface_pa=p00,initial_pressure_at_reference_pa=pz0,initial_dp_at_reference_pa=pz0[0]-pz0[1],balanced_pressure_reference_pa=pr,balanced_surface_pa=p1,delta_mass_kg_m2=dm,sum_of_two_column_energy_changes_per_one_cell_area_J_m2=e,mean_energy_change_per_combined_area_J_m2=e/2,external_heat_or_work_if_fixed_T=e)
hydros=[hydro(T,z,r,2*pref) for T,z,r in [
 ([210,210],[0,0],2000),([200,230],[0,0],2000),([200,230],[0,0],6000),([210,210],[0,2000],3000),([200,230],[0,2000],3000)]]
result=dict(source=url,label="https://atmos.nmsu.edu/PDS/data/vl_1001/data/vl_tbin.lbl",sha256=hashlib.sha256(data).hexdigest(),paired_days=len({r[:3] for r in rows}),train_n=len(train),train_alpha=alpha,train_quarters=sorted({r[3] for r in train}),heldout_quarters=sorted({r[3] for r in held}),heldout=score(held),heldout_season={q:score([r for r in held if r[3]==q]) for q in sorted({r[3] for r in held})},hydro=hydros,whole_column_heating=dict(initial_pressure_pa=pref,delta_T_K=30,cp_J_kg_K=cp,delta_enthalpy_J_m2=cp*pref/g*30,mean_W_m2_over_sol=cp*pref/g*30/88775))
print(json.dumps(result,indent=2))
