"""Independent checks against Q45 caloric evaluation, Q49 equilibrium and direct archived sources."""
from pathlib import Path
import json,math,hashlib,sys,numpy as np
import model as m
P=m.P;D=m.D; p=m.p;th=m.th
R=json.loads((P/'results.json').read_text());Z=np.load(P/'states.npz');sources=Z['names'];openings=Z['openings'];checks=0;worst={}
def ck(v,name):
 global checks
 checks+=int(np.size(v));assert np.all(v),name
def maxerr(k,v):worst[k]=max(worst.get(k,0.),float(np.max(abs(v))))
for src in R['groups']:
 ck(m.sha(D/src['path'])==src['sha256'],'source hash')
for row in openings:
 f,c,l=map(int,row[:3]);a=np.load(D/str(sources[f]));q=a['post_q'][c,l];ck(np.array_equal(q,row[9:]),'exact source q');ck(abs(row[3]-p.g*(a['post_q'][c,:,0].sum() if l==0 else q[0]))<1e-10,'actual overburden');ck(abs(row[4]-a['post_T'][c,l])<1e-8,'archived actual opening T')
for res in R['cases']:
 key=res['key'];row=openings[res['index']];q=row[9:];a=Z[key];fin=Z[key+'_qfinal'];eq=Z[key+'_eq'];kw=res['kwargs'];N=a[:,5];I=a[:,3];V=a[:,4];T=a[:,2];H=a[:,1];Pa=row[3];w=q[5];d=q[0]-w
 ck(np.all(np.isfinite(a)),'finite');ck(I>=0,'ice nonnegative');ck(V>=0,'vapour nonnegative');ck(abs(I+V-w)<1e-13,'finite water');ck(N>=0,'nuclei nonnegative');ck(a[:,6]>=-1e-8,'unused nuclei');ck(abs(a[:,6]+a[:,7]-a[0,6]-a[0,7])<1e-7,'finite nuclei');ck(abs(a[:,7]-N)<1e-8,'active inventory');ck(np.diff(a[:,0])>0,'time');ck(abs(H-H[0]-a[:,10])<1e-6,'energy external ledger');maxerr('energyLedgerJm2',H-H[0]-a[:,10]);maxerr('waterKgM2',I+V-w)
 Hq=p.cp*d*T+V*th.phase_enthalpy(T,'vapour',p)+I*th.phase_enthalpy(T,'ice',p);ck(abs(Hq-H)<2e-6,'independent Q45 caloric');maxerr('Q45enthalpyJm2',Hq-H)
 p_v=Pa*(V*p.Rv)/(d*p.R+V*p.Rv);S=p_v/th.psat(T,'ice');ck((p_v>=0)&(p_v<Pa),'partial pressure bounded');ck(abs(S-a[:,9])<2e-12,'independent saturation');maxerr('ratio',S-a[:,9])
 mask=N>0;r=a[mask,8];ck(abs(4*math.pi/3*917.*N[mask]*(r**3-kw['r0']**3)-I[mask])<1e-12,'finite spherical ice mantle');ck(a[~mask,8]==0,'inactive radius');ck(I[~mask]==0,'no ice without allocated nuclei')
 if len(r):
  TT=T[mask];Dg=1.654e-5*(TT/273.15)**1.5*101325/Pa;Delta=p_v[mask]-th.psat(TT,'ice')*np.exp(2*.109/(917*p.Rv*TT*r));k=4*math.pi*r*r*kw['alpha']/np.sqrt(2*math.pi*p.Rv*TT);kd=4*math.pi*r*Dg/(p.Rv*TT);expected=N[mask]*Delta*(k*kd/(k+kd));ck(abs(expected-a[mask,11])<1e-12,'independent kinetic resistance');ck(abs(expected)<=N[mask]*abs(Delta)*k+1e-13,'collision flux cap');ck(abs(expected)<=N[mask]*abs(Delta)*kd+1e-13,'diffusion flux cap')
 # interior implicit step equation except when full exhaustion or negligible flat-bounded residue
 dm=np.diff(I);dt=np.diff(a[:,0]);mask=(N[1:]>0)&(I[1:]>1e-12)&(I[1:]<w-1e-12)
 residual=dm[mask]-dt[mask]*a[1:,11][mask];ck(abs(residual)<1e-9,'implicit finite step');maxerr('implicitKgM2',residual if len(residual) else 0)
 first=np.flatnonzero(N>0)
 if len(first) and first[0]>0:
  j=first[0];prev=a[j-1];# exact trigger tests after external heat and before phase update
  Hpre=a[j,1];Tpre=m.temp(Hpre,d,w,prev[3]);Spre=Pa*(w-prev[3])*p.Rv/(d*p.R+(w-prev[3])*p.Rv)/float(th.psat(Tpre,'ice'));g=m.critical(Tpre,kw['gate']);ck(g is not None and Spre>=g-1e-12,'activation threshold');ck(abs(N[j]-.01*(a[0,6]+a[0,7]))<1e-7,'single 1 percent cohort')
 ck(np.array_equal(fin[[0,1,2,3,5,7]],q[[0,1,2,3,5,7]]),'only phase and external H change');ck(abs(fin[6]-V[-1])<1e-13,'final phase');ck(np.array_equal(fin[[0,1,2,3,4,5,7]],eq[[0,1,2,3,4,5,7]]),'matched same equilibrium H');ck(I[-1]<=w+1e-14,'stock')
 # Q49 independently evaluated with effective overburden scaling, not calling model's adapter.
 factor=Pa/(p.g*q[0]);Qe,Te=th.equilibrium((fin*factor)[None],p);ck(abs(Qe[0,6]/factor-eq[6])<1e-13,'Q49 reference');ck(abs(Te[0]-res['eqT'])<1e-10,'Q49 T')
 if kw['n']==0:ck(np.array_equal(I,np.zeros_like(I)),'no nuclei no ice')
 if res['key'].endswith('actual_no_cooling'):ck(np.array_equal(fin,q),'undersaturated actual path exact')
 if res['key'].endswith('reverse'):ck(abs(H[-1]-H[0])<1e-6,'matched cooling/reheat ledger');ck(I[-1]<max(1e-12,1e-4*I.max()),'reversible final ice')
# Independent held-out actual Q126 cell selected by source (not one of five design cells).
a=np.load(D/'Q-126/unseeded_cloud_sol-stage8.npz');j=242;q=a['post_q'][j,1];Pa=p.g*q[0];orig=q.copy();A,b,e,T=m.run(q,Pa,173.,13.,n=.37,r0=1.17e-6,alpha=.4,cool=0.);ck(np.array_equal(b,q) and np.array_equal(q,orig),'heldout undersaturation');ck(A[-1,0]==173,'nondivisible endpoint')
# Fail-closed existing ice without supplied particle ledger, and invalid alpha.
for kw in [dict(n=-1),dict(alpha=1.01),dict(r0=0),dict(seed='none')]:
 try:m.run(openings[-1,9:],openings[-1,3],13.,10.,**kw)
 except ValueError:ck(True,'invalid domain rejected')
 else:raise AssertionError('invalid domain accepted')
(P/'verification.json').write_text(json.dumps(dict(checks=checks,status='PASS',maxResidual=worst,heldoutCell=j),indent=2)+'\n');print(checks,worst)
