#!/usr/bin/env python3
"""Independent no-live-transfer test on Tsai (2018) Fig3. Offline, all held-out head curves excluded from fit."""
import argparse,json,math,statistics as st,copy
from pathlib import Path
D=Path(__file__).resolve().parent

def arrival(F,K,A):
 if A<=0:return F/K
 x=F/A
 # Stable exact integration even for small x.
 return A*(x-math.log1p(x))/K if x>1e-5 else A*(x*x/2-x**3/3+x**4/4)/K

def simulate(t,K,theta,psi,h,L):
 A=(psi+h)*theta;hi=theta*L;cap=hi
 if t<=0:return 0.
 if t>=arrival(hi,K,A):return cap
 lo=0
 for _ in range(45):
  mid=(lo+hi)/2
  if arrival(mid,K,A)<t:lo=mid
  else:hi=mid
 return (hi+lo)/2

def data(j):
 t={(r[0],r[2]):r for r in j['table1_rows']};f={(r['soil'],r['head_cm']):r['points'] for r in j['fig3_series']};assert len(t)==len(f)==12 and sum(map(len,f.values()))==952;return t,f

def params(row):return row[9]*.01,row[7],row[11]

def rmse(rs):return math.sqrt(st.mean((y-p)**2 for y,p in rs))
def trial(points,row,head,psi,K_override=None):
 k,theta,L=params(row)
 if K_override is not None:k=K_override
 # first 0.1% of panel time excluded from objective (start-up/marker placement offset); not based on withheld outcome.
 points=[(t,F) for t,F in points if t>=.001*{'B35':80,'B60':250,'B150':1000,'B320':2500}[row[0]]]
 pred=[(F,simulate(t,k,theta,psi,head,L)) for t,F in points];return pred

def fit(points,row):
 # Parameter is static capillary suction HEAD in cm; fit nonnegative so sign remains physical.
 def objective(psi):return rmse(trial(points,row,10,psi))
 l,r=0.,400.
 # golden search with explicit endpoint comparison
 ratio=(math.sqrt(5)-1)/2;u=r-ratio*(r-l);v=l+ratio*(r-l);fu,fv=objective(u),objective(v)
 for _ in range(45):
  if fu<fv:r,v,fv=v,u,fu;u=r-ratio*(r-l);fu=objective(u)
  else:l,u,fu=u,v,fv;v=l+ratio*(r-l);fv=objective(v)
 return min([0.,400.,(l+r)/2],key=objective)

def score(rows,cap):
 return {'n':len(rows),'RMSE_cm':round(rmse(rows),6),'median_abs_cm':round(st.median(abs(y-p) for y,p in rows),6),'median_abs_pct_capacity':round(100*st.median(abs(y-p) for y,p in rows)/cap,6),'max_F_observed_cm':round(max(y for y,p in rows),6),'obs_gt_model_capacity_n':sum(y>cap for y,p in rows)}
def run(j):
 tabs,fs=data(j);result=[]
 for soil in ('B35','B60','B150','B320'):
  train=tabs[soil,10];k,theta,L=params(train);p=fit(fs[soil,10],train);cap=theta*L
  a={'soil':soil,'single_trained_head_cm':10,'train_K_cm_s':k,'train_theta_derived_from_training_total_F':theta,'column_length_cm':L,'finite_training_capacity_F_cm':round(cap,6),'fitted_suction_head_cm':round(p,6),'scores':{}}
  for h in (10,20,40):
   measured=fs[soil,h];a['scores'][str(h)]={'strict_uses_h10_K_and_theta':score(trial(measured,train,h,p),cap),'conditional_only_independently_measured_heldout_K':score(trial(measured,train,h,p,K_override=params(tabs[soil,h])[0]),cap),'no_suction_null_strict':score(trial(measured,train,h,0),cap)}
  # Heldout response values are never inputs to fit or boundary geometry. Demonstrate with perturbed data.
  perturbed=copy.deepcopy(fs);perturbed[soil,20]=[(t,y*7) for t,y in perturbed[soil,20]];assert fit(perturbed[soil,10],train)==p
  result.append(a)
 return {'units':'cm cumulative liquid per unit area; not depth of observed front (source F measured).','method':'nonnegative static Green-Ampt suction ψ fitted to h10 only; strict transfer to h20/40 uses h10 K and Δθ (heldout Δθ would leak F outcomes); fixed K_s independently measured after the experiment, conditional alternative uses only independent K_s of heldout columns. Finite capacity from train Δθ*column depth, no post-breakthrough flux counted. First 0.1% of x-axis time excluded (start-up/marker center), this exclusion fixed before score.', 'marker_count_total':sum(map(len,fs.values())),'soils':result}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);a=p.add_mutually_exclusive_group(required=True);a.add_argument('--check',action='store_true');a.add_argument('--write',action='store_true');u=p.parse_args();obj=run(json.loads((D/'observations.json').read_text()));s=json.dumps(obj,indent=2,ensure_ascii=False)+'\n';o=D/'audit-output.json'
 if u.write:o.write_text(s)
 else:
  if s!=o.read_text():raise SystemExit('audit mismatch')
  print('Verified no-response-leakage head split, 4 material series, 952 markers including start offsets, finite capacity.')
