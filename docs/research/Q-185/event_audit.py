"""Independent time-of-flight integral at actual warm receiver state, scalar frozen other cohorts."""
from model import *
from scipy.integrate import quad
A=np.load(D/'Q-179/heat_q126_sol_cooled_n02_1.npz');q=A['preHeatQ'][0];I=A['preHeatI'][0];N=A['preHeatN'][0];m=Q.geometry(q);rows=[]
for k in np.flatnonzero(I[0]>0):
 j=0;old=I[j,k];other=I[j].sum()-old;ne=N[j,k];d,w,H,Pa=m['d'][j],q[j,5],m['H'][j],m['P'][j];co=B.coef*ne;r=B.radius(I,N)[j,k]
 def fn(rr):
  ice=co*(rr**3-B.r0**3);T=micro.temp(H,d,w,other+ice);f=micro.flux(T,Pa,d,w-other,ice,ne,B.r0,1.);assert f<0;return -(3*co*rr*rr)/f
 val,err=quad(fn,B.r0,r,epsabs=1e-8,epsrel=1e-8)
 # Independent old implicit release criterion I/(-rate(0)), with all other cohorts frozen.
 f0=micro.flux(micro.temp(H,d,w,other),Pa,d,w-other,0.,ne,B.r0,1.);oldcriterion=-old/f0
 rows.append(dict(bin=int(k),radius=float(r),ice=float(old),N=float(ne),evaporationTime=float(val),quadError=float(err),oldImplicitReleaseThreshold=float(oldcriterion)))
# Full actual state, first processed lower bin in forward or reverse pass is exactly the
# scalar frozen-other problem above. No zeroing or injecting particles for these checks.
for rev,row in [(False,rows[0]),(True,rows[-1])]:
 out=phase_event(q,I,N,np.zeros(2),row['evaporationTime']*1.01,1.,rev);event=float(out[-1][0,row['bin']]);assert event>=0;row['eventODE']=event;row['absError']=abs(event-row['evaporationTime']);assert row['absError']<2e-5
(P/'event-audit.json').write_text(json.dumps(dict(source='Q-179/heat_q126_sol_cooled_n02_1.npz preHeatQ[0]',T=float(m['T'][0]),P=float(m['P'][0]),rows=rows),indent=2));print(rows)
