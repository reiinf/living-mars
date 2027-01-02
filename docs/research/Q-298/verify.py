"""Independent exact packed data decode, conservative raw FV ledger, analytic
Neumann slab control, and independent continuous-time enthalpy/temperature
ODE solve. Does not import production material or timestep/codec."""
from pathlib import Path
import hashlib,json,numpy as np,math
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import diags
P=Path(__file__).resolve().parent;D=P.parent;M=json.loads((P/'measurements.json').read_text());REF=245.;N=0

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def chk(ok,msg):
 global N;N+=np.asarray(ok).size
 if not np.all(ok):raise AssertionError(msg)

def decode(z):
 # Independent byte-axis reconstruction: modular uint64 never quantized.
 sh=tuple(z['Tshape']);flat=np.zeros(sh[0]*sh[1],dtype=np.uint64)
 for i in range(8):flat|=z['Tpacked'][i].astype(np.uint64)<<(8*i)
 a=np.cumsum(flat.reshape(sh),axis=1,dtype=np.uint64);a=np.cumsum(a,axis=0,dtype=np.uint64);out=np.asarray(a,dtype='<u8').view('<f8');chk(hashlib.sha256(out.tobytes()).hexdigest()==str(z['rawTSHA']),'exact raw temperature SHA');return out

def independent_material(rho,Pval,constant):
 cp={r['band']:r for r in M['cp']if r['rho']==rho};k={r['band']:r for r in M['conductivity']if r['rho']==rho};tc,th=cp['cold']['T_K'],cp['warm']['T_K'];kc,kh=np.mean(k['cold']['Tband']),np.mean(k['warm']['Tband']);dcp=(cp['warm']['cp_JkgK']-cp['cold']['cp_JkgK'])/(th-tc);C0=cp['cold']['cp_JkgK']+dcp*(REF-tc)
 # Actual coupon pressure is always a measured point, no pressure interpolation.
 kl=next(a['value']for a in k['cold']['rows']if a['P_Pa']==Pval);ku=next(a['value']for a in k['warm']['rows']if a['P_Pa']==Pval);dk=(ku-kl)/(kh-kc);K0=kl+dk*(REF-kc)
 if constant:C0+=dcp*(268.5-REF);K0+=dk*(268.5-REF);dcp=dk=0.
 return dict(rho=rho,cpRef=C0,cpSlope=dcp,kRef=K0,kSlope=dk,lo=max(tc,kc),hi=min(th,kh))

def H(T,m):v=np.asarray(T,dtype=np.longdouble)-REF;return np.longdouble(m['rho'])*(np.longdouble(m['cpRef'])*v+.5*np.longdouble(m['cpSlope'])*v*v)
def Phi(T,m):v=np.asarray(T,dtype=np.longdouble)-REF;return np.longdouble(m['kRef'])*v+.5*np.longdouble(m['kSlope'])*v*v

def oracle_continuous(T0,dz,nc,m,times):
 d=.5*(dz[:-1]+dz[1:]);rho=m['rho'];a=m['cpRef'];b=m['cpSlope'];k=m['kRef'];q=m['kSlope']
 def rhs(t,T):
  # Independent stable flux from exact temperature integral over each face.
  midpoint=.5*(T[:-1]+T[1:]);f=(T[:-1]-T[1:])*(k+q*(midpoint-REF))/d;net=np.r_[0.,f]-np.r_[f,0.];return net/(dz*rho*(a+b*(T-REF)))
 def jac(t,T):
  v=T-REF;cv=rho*(a+b*v);kv=k+q*v;midpoint=.5*(T[:-1]+T[1:]);f=(T[:-1]-T[1:])*(k+q*(midpoint-REF))/d;net=np.r_[0.,f]-np.r_[f,0.];z=np.zeros(len(T));z[:-1]-=kv[:-1]/d;z[1:]-=kv[1:]/d;diag=z/(dz*cv)-net*rho*b/(dz*cv**2);lo=kv[:-1]/d/(dz[1:]*cv[1:]);hi=kv[1:]/d/(dz[:-1]*cv[:-1]);return diags([lo,diag,hi],[-1,0,1],format='csc')
 r=solve_ivp(rhs,[0,float(times[-1])],T0,method='BDF',jac=jac,t_eval=times,rtol=2e-10,atol=2e-10,max_step=300.)
 chk(r.success,'independent MOL BDF');chk(r.y>=m['lo']-1e-8,'BDF domain');chk(r.y<=m['hi']+1e-8,'BDF domain');return r.y.T,r.nfev,r.njev

def oracle_analytic(dz,nc,m,times):
 L=float(sum(dz));a=float(sum(dz[:nc]));cold=245.;hot=292.;mean=cold+(hot-cold)*(L-a)/L;edges=np.r_[0.,np.cumsum(dz)];n=np.arange(1,2049);wave=n*np.pi/L;C=-2*(hot-cold)/(n*np.pi)*np.sin(wave*a);bar=(np.sin(wave[:,None]*edges[1:])-np.sin(wave[:,None]*edges[:-1]))/(wave[:,None]*dz[None,:]);alpha=m['kRef']/(m['rho']*m['cpRef']);return mean+np.exp(-alpha*times[:,None]*wave[None,:]**2)@(C[:,None]*bar)

def main():
 results={};maxs={k:0. for k in ('node','wholeE','source','faceMark','netMark','contactT')}
 for f in sorted(P.glob('*.json')):
  if f.name in ('measurements.json','scope-results.json','verification.json','summary.json','guard-results.json'):continue
  R=json.loads(f.read_text());name=R['name'];p=P/R['file'];chk(sha(p)==R['sha'],'result SHA');z=np.load(p);T=decode(z);dz=z['dz'];nc=int(z['receiverCells']);m=independent_material(R['rho'],R['P_Pa'],R['constant'])
  for k in ('cpRef','cpSlope','kRef','kSlope','lo','hi'):chk(abs(m[k]-R['material'][k])<1e-12,'independent material '+k)
  initial=z['initialT'];chk(np.all(initial[:nc]==245.)and np.all(initial[nc:]==292.),'finite unforced initial');chk(np.allclose(np.array([sum(dz[:nc]),sum(dz[nc:])]),[R['geometry']['receiverThickness'],R['geometry']['sourceThickness']],rtol=0,atol=1e-14),'same geometry');chk(np.array_equal(z['t'],np.cumsum(z['dt'])),'exact time sequence');chk(np.array_equal(z['t'][z['markIndex']],z['requested']),'marked times exact')
  chk(T>=m['lo']-1e-10,'material lower domain');chk(T<=m['hi']+1e-10,'material upper domain');allT=np.r_[initial[None,:],T];chk(np.max(allT[1:],axis=1)<=np.max(allT[:-1],axis=1)+3e-10,'maximum principle');chk(np.min(allT[1:],axis=1)>=np.min(allT[:-1],axis=1)-3e-10,'minimum principle')
  hs=H(allT,m);e=dz[None,:]*(hs[1:]-hs[:-1]);psi=Phi(T,m);d=.5*(dz[:-1]+dz[1:]);flux=(psi[:,:-1]-psi[:,1:])/d[None,:];net=np.c_[np.zeros(len(T)),flux]-np.c_[flux,np.zeros(len(T))];rr=e-z['dt'][:,None]*net;node=float(np.max(abs(rr)));maxs['node']=max(maxs['node'],node);chk(abs(rr)<3e-8,'independent finite volume faces');
  whole=np.sum(dz[None,:]*(hs[1:]-hs[0]),axis=1,dtype=np.longdouble);v=float(max(abs(whole)));maxs['wholeE']=max(maxs['wholeE'],v);chk(abs(whole)<4e-6,'global insulated energy');delivery=np.sum(dz[None,nc:]*(hs[0,nc:]-hs[1:,nc:]),axis=1,dtype=np.longdouble);integ=-np.cumsum(z['dt']*flux[:,nc-1],dtype=np.longdouble);err=abs(delivery-integ);maxs['source']=max(maxs['source'],float(max(err)));chk(err<4e-6,'finite source vs contact integrated');chk(abs(delivery-z['sourceOut'])<2e-6,'exact archived source ledger');
  marks=z['markIndex'];fe=float(np.max(abs(flux[marks]-z['fluxMarks'])));ne=float(np.max(abs(e[marks]-z['netMarks'])));maxs['faceMark']=max(maxs['faceMark'],fe);maxs['netMark']=max(maxs['netMark'],ne);chk(fe<1e-10,'marked raw face reconstruct');chk(ne<1e-8,'marked raw node reconstruct');
  face=(dz[nc]*psi[:,nc-1]+dz[nc-1]*psi[:,nc])/(dz[nc-1]+dz[nc]);forT=float(max(abs(Phi(z['contactT'],m)-face)));maxs['contactT']=max(maxs['contactT'],forT);chk(abs(Phi(z['contactT'],m)-face)<2e-13,'continuous contact Kirchhoff equality');chk(z['contactT']>=np.minimum(T[:,nc-1],T[:,nc])-1e-10,'contact bound');chk(z['contactT']<=np.maximum(T[:,nc-1],T[:,nc])+1e-10,'contact bound')
  item=dict(steps=len(T),cells=len(dz),checks=N,rawTSHA=str(z['rawTSHA']),maxNode=node,maxWhole=float(max(abs(whole))),maxSource=float(max(err)),maxFaceMark=fe,maxNetMark=ne)
  if R['constant'] or name in ('mms-1540-600-r8-dt75','mms-1660-400-r8-dt75'):
   if R['constant']:ref=oracle_analytic(dz,nc,m,z['requested']);oracle='analytical finite insulated homogeneous Neumann heat equation cell averages';extra={}
   else:ref,nfev,njev=oracle_continuous(initial,dz,nc,m,z['requested']);oracle='independent variable material continuous-time MOL BDF same mesh';extra=dict(nfev=nfev,njev=njev)
   diff=T[marks]-ref;delref=np.sum(dz[None,nc:]*(hs[0,nc:]-H(ref[:,nc:],m)),axis=1,dtype=np.longdouble);dels=delivery[marks]-delref;
   item['oracle']=dict(method=oracle,**extra,marks=[dict(t=float(t),maxAbsK=float(max(abs(row))),rmsK=float(np.sqrt(np.mean(row**2))),sourceOutDifferenceJm2=float(d))for t,row,d in zip(z['requested'],diff,dels)])
   # No universal convergence claim. A finite, much tighter analytic/method
   # comparison at late time, after startup sharp gradient smooths.
   chk(max(abs(diff[-1]))<.1,'late temperature benchmark');chk(abs(dels[-1])<.01*float(delref[-1]),'late finite source benchmark')
  results[name]=item;print(name,item['steps'],node,float(max(abs(whole))),flush=True)
 out=dict(totalChecks=N,maxResidual=maxs,cases=results,scope='independent raw thermal balances and analytical/ODE comparison; measured coefficient readout remains conditional')
 (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
