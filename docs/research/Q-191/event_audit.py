"""Independent actual .2 warm receiver scalar evaporation time; reuse prior .1 test."""
from model import *
from scipy.integrate import quad
R=[]
for var,index in [(.1,1),(.2,2)]:
 a=np.load(D/'Q-179'/('heat_q126_sol_cooled_n02_'+str(index)+'.npz'));q=a['preHeatQ'][0];I=a['preHeatI'][0];N=a['preHeatN'][0];m=Q.geometry(q);rows=[]
 for k in np.flatnonzero(I[0]>0):
  old=I[0,k];other=I[0].sum()-old;ne=N[0,k];d,w,H,Pa=m['d'][0],q[0,5],m['H'][0],m['P'][0];co=B.coef*ne;r=B.radius(I,N)[0,k]
  def fn(rr):
   ice=co*(rr**3-B.r0**3);T=B.micro.temp(H,d,w,other+ice);f=B.micro.flux(T,Pa,d,w-other,ice,ne,B.r0,1.);assert f<0;return -3*co*rr*rr/f
  val,err=quad(fn,B.r0,r,epsabs=1e-8,epsrel=1e-8)
  rows.append(dict(bin=int(k),r=float(r),ice=float(old),N=float(ne),time=float(val),quadError=float(err)))
 for rev,row in [(False,rows[0]),(True,rows[-1])]:
  result=A.phase_event(q,I,N,np.zeros(2),row['time']*1.01,1.,rev);event=float(result[-1][0,row['bin']]);assert event>=0;row['ODE']=event;row['error']=abs(event-row['time']);assert row['error']<4e-5
 R.append(dict(var=var,T=float(m['T'][0]),P=float(m['P'][0]),rows=rows))
(P/'event-audit.json').write_text(json.dumps(R,indent=2));print(R)
