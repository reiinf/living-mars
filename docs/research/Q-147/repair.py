"""Q147: bounded heat-neutral continuation on Q123 failure, exact legacy parity elsewhere."""
from pathlib import Path
import sys,math,json,numpy as np
from scipy.optimize import brentq
P=Path(__file__).parent.resolve()
sys.path.insert(0,str(P.parent/'Q-135'))
import model as x
q129=x.q129;old=q129.x;q=q129.q;OLD=old.adjust
REPAIRS=[];CONTACTNO=0
def bounded_heat(A,U,M,C):
 A=np.asarray(A,float);z=q.geom(A);Tl,Tu=z['t'];r=q.R*z['n']/z['mass']
 if not (old.contrast(A)>old.TOL and Tl>Tu and r[0]<=r[1] and np.any(A[:,2]>0)):raise ValueError('not eligible heat contact')
 loT=85. if A[0,2]>0 else 80.;hiT=200. if A[1,2]>0 else 400.
 def hh(t,j):return q.H(t,z['gas'][j],A[j,2])
 # Actual stored H rather than reconstructed H(T); no outside support,
 # lower cooling and upper warming at strictly conserved layer stocks.
 cap=min(A[0,3]-hh(max(Tu,loT),0),hh(min(Tl,hiT),1)-A[1,3])
 if not cap>0:raise ValueError('empty supported heat path')
 cap=np.nextafter(cap,0.)
 def state(Q):
  B=A.copy();B[:,3]+=np.array([-Q,Q]);return B,q.geom(B)
 def dT(Q):
  _,g=state(Q);return g['t'][0]-g['t'][1]
 if dT(cap)<0:cap=brentq(dT,0.,cap,xtol=1e-10)
 def dif(Q):
  _,g=state(Q);return g['scale'][0]-g['scale'][1]
 if dif(cap)>0:raise ValueError('neutral outside supported spontaneous heat interval')
 Q=brentq(dif,0.,cap,xtol=1e-10)
 B,zz=state(Q);T=zz['t'];book,ds=q.check(B,U,M,A,U,M,C);W=z['p'][1]*(zz['z']-z['z']);dh=B[:,3]-A[:,3];de=zz['E']-z['E'];err=float(np.max(abs(de-dh-np.array([-W,W]))))
 if not np.array_equal(B[:,:3],A[:,:3]) or not np.array_equal(z['p'],zz['p']) or old.contrast(B)>old.TOL or ds<-old.STOL or err>2e-6 or not (Tl>=T[0]>=T[1]>=Tu):raise ValueError('bounded heat total/monotonic guard')
 # Fixed component stocks, positive heat capacities: dDunnorm/dQ =
 # -r_l/(g C_l)-r_u/(g C_u)<0 and dS/dQ=1/Tu-1/Tl>=0.
 # The unchanged Q117 caloric interval has positive capacities; at same
 # stocks no phase change, only heat. Endpoint ordering proves whole path.
 return B,dict(mode='heat',status='pass',contrastBefore=old.contrast(A),contrastAfter=old.contrast(B),packetKgM2=0.,heatJm2=float(Q),dS=float(ds),workJm2=float(W),energyPartitionResidual=err,thermalBound=float(cap),endT=T.tolist(),startT=z['t'].tolist(),entropySlope0=1/Tu-1/Tl,entropySlope1=1/T[1]-1/T[0],book=book.tolist(),attempts=[dict(path='bounded_heat',neutralQ=float(Q))])
def adjust(A,U,M,C):
 B,st=OLD(A,U,M,C)
 if st['status']=='pass':return B,st
 if not any(v.get('path')=='heat' and v.get('reason')=='equal-temperature contact unsupported' for v in st['attempts']):return B,st
 try:
  Y,t=bounded_heat(A,U,M,C);t['legacyAttempts']=st['attempts'];return Y,t
 except ValueError as ex:
  st['attempts'].append(dict(path='bounded_heat',reason=str(ex)));return B,st
def contact(A,U,M,enabled=True):
 global CONTACTNO
 B=A.copy();dS=[];before=[];after=[];counts=[0,0,0];heat=packet=work=0.
 stage=CONTACTNO;CONTACTNO+=1
 for j in range(q129.N):
  D=old.contrast(A[j]);before.append(D)
  if not enabled:after.append(D);dS.append(0.);continue
  Bb,st=adjust(A[j],U[j],M[j],q129.C[j])
  if st['status']!='pass':raise ValueError(f'band{j} contact {st["mode"]}: '+str(st['attempts']))
  if 'thermalBound' in st:REPAIRS.append((stage,j,A[j].copy(),Bb.copy(),float(U[j]),float(M[j]),float(q129.C[j]),st))
  B[j]=Bb;after.append(st['contrastAfter']);dS.append(st['dS']);heat+=q129.W[j]*st['heatJm2'];packet+=q129.W[j]*st['packetKgM2'];work+=q129.W[j]*st.get('workJm2',0.);counts[0]+=st['mode']=='Q105 exact';counts[1]+=st['mode']=='heat';counts[2]+=st['mode']=='packet'
 return B,dict(Smin=float(min(dS)),Sgain=float(q129.W@dS),pre=float(max(before)),post=float(max(after)),counts=counts,heat=float(heat),packet=float(packet),work=float(work))
def step(A,U,M,h,solar,strict=True):
 global CONTACTNO
 CONTACTNO=0; REPAIRS.clear();base=q129.contact;q129.contact=contact
 try:return (*x.step(A,U,M,h,solar,strict=strict),list(REPAIRS))
 finally:q129.contact=base
