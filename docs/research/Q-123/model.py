"""Q123 conservative finite contact adjustment for Q117 gas/solid columns.
Conditional contact at the common pressure interface; not dynamics or a rate law.
"""
from pathlib import Path
import sys,importlib.util,math,numpy as np, json,hashlib
from scipy.optimize import brentq
P=Path(__file__).parent.resolve();D=P.parent
spec=importlib.util.spec_from_file_location('q123_q117',D/'Q-117/model.py');q=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q;spec.loader.exec_module(q)
TOL=2e-13; STOL=1e-7

def contrast(A):
 z=q.geom(A);return float((z['scale'][0]-z['scale'][1])/max(z['scale']))
def entropy_air(A):
 """Independent of the unchanged ground; precision for contact audit."""
 z=q.geom(A);T=z['t'];n=z['n'];x=z['x'];y=q.gam*A[:,1]/n
 mix=np.zeros(2)
 for a in (x,y):
  b=np.zeros(2);np.log(a,out=b,where=a>0);mix+=a*b
 S=q.CP*z['gas']*np.log(T)-q.R*n*(z['meanLog']+mix)
 for j in range(2):
  if A[j,2]>0:S[j]+=A[j,2]*q.Ssolid(T[j])
 return float(S.sum())
def derivative(A,d):
 """Exact dS/dlambda on fixed total layer weights, including chemical and
 sensible terms and pressure integral. No derivative of fixed pressure terms."""
 z=q.geom(A);out=0.
 for j in range(2):
  T=z['t'][j];L=z['meanLog'][j];n=z['n'][j];x=A[j,0]/n;y=q.gam*A[j,1]/n;dc,di,df,dh=d[j]
  out+=dh/T
  for mass,change,ratio,fac in ((A[j,0],dc,x,1.),(A[j,1],di,y,q.gam)):
   if change==0:continue
   if mass<=0:
    if change>0:return math.inf
    raise ValueError('negative donor in entropy derivative')
   out+=change*(q.CP*np.log(T)-q.R*fac*(L+np.log(ratio))-q.hg(T)/T)
  if df!=0:
   if not 85-1e-10<=T<=200+1e-10:raise ValueError('solid-bearing path outside caloric domain')
   out+=df*(q.Ssolid(T)-q.hs(T)/T)
 return float(out)
def contact_inversion(A):
 return contrast(A)>TOL

def proposal(A,d):
 """Along conservative affine contact, find first resolved zero inversion.
 A failed thermodynamic domain or entropy increase test returns no correction.
 Diagnostic prefix may locate a repair boundary, not accepted as neutral.
 """
 def val(a):
  B=A+a*d;z=q.geom(B);return B,(z['scale'][0]-z['scale'][1])/max(z['scale'])
 ts=np.linspace(0,1,65);vs=[]
 for x in ts:
  try:
   _,c=val(x);vs.append(c)
  except ValueError:
   return None,dict(reason='unsupported caloric/weight contact path',domainFraction=float(ts[len(vs)-1]) if vs else 0.,contrastAtDomain=float(vs[-1])if vs else contrast(A))
  if c<=TOL:break
 if len(vs)==65 and vs[-1]>TOL:return None,dict(reason='neutrality not bracketed',domainFraction=1.,contrastAtDomain=float(vs[-1]))
 lo=ts[len(vs)-2];hi=ts[len(vs)-1]
 # Solve contrast=0 if exact crossing; tol endpoint allowed for roundoff.
 if vs[-1]<0:a=brentq(lambda t:val(t)[1],lo,hi,xtol=5e-15)
 else:a=float(hi)
 B,c=val(a)
 # The smooth fixed-pressure entropy is concave along affine mixing of
 # enthalpy/components; verify derivative monotonicity on 33 samples and
 # require the endpoint derivative not negative (within numerical tol).
 ts=np.linspace(0,a,33);ders=np.array([derivative(val(t)[0],d) for t in ts]);S=np.array([entropy_air(val(t)[0]) for t in ts]);ds0=float(S[-1]-S[0]);mininc=float(np.min(np.diff(S)))
 finite=ders[np.isfinite(ders)];rise=float(np.max(np.diff(finite))) if len(finite)>1 else 0.
 # Scale absolute roundoff, not permission for thermodynamic loss.
 if not len(finite) or np.any(np.isnan(ders)) or rise>1e-6 or mininc<-STOL or ds0<-STOL or ders[-1]<-STOL:
  good=np.flatnonzero((ders>=-STOL)&(S>=S[0]-STOL))
  x=float(ts[good[-1]]) if len(good) else 0.
  return None,dict(reason='entropy-nonmonotone path',neutralFraction=float(a),neutralEntropy=ds0,derivativeEnd=float(ders[-1]),derivativeRise=rise,safeSampleFraction=x,contrastAtSafeSample=float(val(x)[1]),sampleMinSIncrement=mininc)
 return B,dict(neutralFraction=float(a),entropyAir=ds0,derivativeStart=float(ders[0]) if np.isfinite(ders[0]) else None,derivativeEnd=float(ders[-1]) if np.isfinite(ders[-1]) else None,derivativeRise=rise,sampleMinSIncrement=mininc,contrastAfter=float(c))

def adjust(A,U,M,C):
 A=np.asarray(A,float);A0=A.copy();z=q.geom(A);q.soil(U,M,C);d0=contrast(A)
 info=dict(mode='unchanged',status='pass',contrastBefore=d0,contrastAfter=d0,packetKgM2=0.,heatJm2=0.,dS=0.,attempts=[])
 if d0<=TOL:return A0,info
 # Exactly preserve inherited validated Q105 dry contact: same state mapping.
 if np.all(A[:,2]==0):
  try:
   out,meta=q.m.adjust(A[:,[0,1,3]][None],q.gam,tol=TOL);B=A.copy();B[:,[0,1,3]]=out[0];book,ds=q.check(B,U,M,A,U,M,C)
   if contrast(B)>TOL or ds<-STOL:raise ValueError('dry neutrality or full entropy guard')
   info.update(mode='Q105 exact',contrastAfter=contrast(B),packetKgM2=meta['packet'],heatJm2=meta['heatJm2'],dS=ds)
   return B,info
  except ValueError as e:
   info.update(status='fail closed',mode='dry rejected',attempts=[dict(reason=str(e))]);return A0,info
 # Heat-only contact when density inversion is thermally repairable without
 # moving components: lower gas-solid temperature greater AND capacity factor
 # R*n/m_l <= R*n/m_u, so neutrality precedes equal temperature. Solve exact
 # heat equalization bound by two material enthalpy curves, not fixed target.
 rhoR=q.R*z['n']/z['mass'];Tl,Tu=z['t']
 if Tl>Tu and rhoR[0]<=rhoR[1]:
  def hh(t,j):return q.H(t,z['gas'][j],A[j,2])
  def ee(Q):return q.decode(A[0,3]-Q,z['gas'][0],A[0,2])-q.decode(A[1,3]+Q,z['gas'][1],A[1,2])
  try:
   # The two inverse temperatures must remain in their material support.
   a=0.;b=min(hh(Tl,0)-hh(max(Tu,85. if A[0,2]>0 else 80.),0),hh(min(Tl,200. if A[1,2]>0 else 400.),1)-hh(Tu,1))
   if b<=0 or ee(b)>1e-10:raise ValueError('equal-temperature contact unsupported')
   Q=brentq(ee,a,b,xtol=1e-9);d=np.zeros_like(A);d[:,3]=[-Q,Q];B,st=proposal(A,d);info['attempts'].append(dict(path='heat',**st))
   if B is not None:
    book,ds=q.check(B,U,M,A,U,M,C)
    if ds<-STOL or contrast(B)>TOL:raise ValueError('heat total guard')
    zz=q.geom(B);W=z['p'][1]*(zz['z']-z['z']);dh=B[:,3]-A[:,3];de=zz['E']-z['E'];err=float(np.max(abs(de-dh-np.array([-W,W]))))
    if err>2e-6:raise ValueError('heat pressure work ledger')
    info.update(mode='heat',contrastAfter=contrast(B),heatJm2=Q*st['neutralFraction'],dS=ds,workJm2=float(W),energyPartitionResidual=err);return B,info
  except ValueError as e:info['attempts'].append(dict(path='heat',reason=str(e)))
 # Equal MASS complete donor packets. Bound cap=m_l*m_u/(m_l+m_u) so
 # t=1 is exactly equal intensive composition and H, no overshoot. This is
 # only a bracketing limit; choose first density-neutral t, not homogenization.
 mass=z['mass'];cap=mass.prod()/mass.sum();pack=A*(cap/mass)[:,None];d=pack[::-1]-pack
 try:
  B,st=proposal(A,d);info['attempts'].append(dict(path='packet',**st))
  if B is None:info.update(status='fail closed',mode='packet rejected');return A0,info
  book,ds=q.check(B,U,M,A,U,M,C)
  zz=q.geom(B);frac=st['neutralFraction'];transfer=frac*pack
  # Common pressure Pi fixed: E_l=H_l-Pi*z, E_u=H_u+Pi*z. Equal opposite
  # packet mass cancels shared interface geopotential g*z. Thermal packet H
  # includes donor gas enthalpy and solid hs (latent reference). Recomputed
  # hydrostatic interface work is NOT an extra energy source.
  W=z['p'][1]*(zz['z']-z['z']);dh=B[:,3]-A[:,3];de=zz['E']-z['E'];err=float(np.max(abs(de-dh-np.array([-W,W]))))
  # Explicit separate constituent gas sensible, particle sensible and latent.
  # hs=CP*(T-TR)-L(T); both packets move every constituent, same donor fraction.
  gasH=frac*pack[:,:2].sum(1)*q.hg(z['t']);solidSensible=frac*pack[:,2]*q.hg(z['t']);solidLatent=np.array([-frac*pack[j,2]*q.latent(z['t'][j]) if pack[j,2]>0 else 0. for j in range(2)])
  parts=gasH+solidSensible+solidLatent
  if contrast(B)>TOL or ds<-STOL or err>2e-6 or np.max(abs(parts-transfer[:,3]))>2e-6:raise ValueError('packet physical ledger guard')
  info.update(mode='packet',contrastAfter=contrast(B),packetKgM2=frac*cap,dS=ds,packet=transfer.tolist(),packetGasH=gasH.tolist(),packetSolidSensible=solidSensible.tolist(),packetSolidLatent=solidLatent.tolist(),workJm2=float(W),energyPartitionResidual=err)
  return B,info
 except ValueError as e:
  info['attempts'].append(dict(path='packet',reason=str(e)));info.update(status='fail closed',mode='packet rejected');return A0,info

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def initial_cases():
 source=json.loads((D/'Q-117/results.json').read_text())
 for i,r in enumerate(source['cases']):
  if r['status']!='pass':continue
  with np.load(D/'Q-117'/f"case-{r['case']}.npz",allow_pickle=False) as t:
   a=t[r['config']+'_states'][-1].copy()
  yield i,r,a

def unpack(row):return row[:8].reshape(2,4).copy(),float(row[8]),float(row[9])
def main():
 rows=[];raw={}
 for i,r,a in initial_cases():
  A,U,M=unpack(a);B,st=adjust(A,U,M,r['Csoil']);rows.append(dict(case=r['case'],config=r['config'],id=i,C=r['Csoil'],**st));raw[str(i)]=np.stack((a,q.vec(B,U,M)))
 for mode in sorted({v['mode']for v in rows}):
  arr=[v for v in rows if v['mode']==mode];print(mode,len(arr),'dS',min(v['dS']for v in arr),max(v['dS']for v in arr),'c',max(v['contrastAfter']for v in arr))
 for v in rows:
  if v['status']!='pass':print('FAIL',v['case'],v['config'],v['attempts'])
 np.savez_compressed(P/'endpoints.npz',**raw)
 (P/'endpoints.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
if __name__=='__main__':main()
