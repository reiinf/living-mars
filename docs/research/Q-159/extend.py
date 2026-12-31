"""Q159 conditional equilibrium extension of Q153 into contact and radiation.
Only exact hot-solid/domain barriers; legacy strict finite mode unchanged.
"""
from pathlib import Path
import sys,math,numpy as np
P=Path(__file__).parent.resolve()
sys.path.insert(0,str(P.parent/'Q-153'))
import bridge as y
r=y.r;x=y.x;q=y.q;q129=y.q129
OLD_CONTACT=r.contact;OLD_GEOMETRY=q129.geometry
EVENTS=[];GC=0;PRE=None
def phase_fixed(A,U,M,C,j):
 """Fixed H complete finite donor conversion under conditional equilibrium."""
 A=np.asarray(A,float);z=q.geom(A);T=z['t'][j];f=A[j,2]
 if not (f>0 and 85<=T<=200):raise ValueError('conditional solid phase source outside support')
 E=A.copy();E[j,0]+=f;E[j,2]=0.;g=q.geom(E);Te=g['t'][j]
 # T can differ by one ULP for tiny stock, do not claim physical reversal.
 if not 85<=Te<=200 or Te>T+1e-10:raise ValueError('complete phase fixed H temperature support')
 def affinity(B):
  zz=q.geom(B);return float(math.log(zz['x'][j])+zz['meanLog'][j]-q.log_sat(zz['t'][j]))
 a0=affinity(A);a1=affinity(E)
 if not (a0<=a1+1e-12 and a1<=-1e-11):raise ValueError('complete phase equilibrium not justified')
 book,S=q.check(E,U,M,A,U,M,C);latent=q.CP*z['mass'][j]*(Te-T);exact=-f*q.latent(T);W=z['p'][1]*(g['z']-z['z']);err=float(np.max(abs(g['E']-z['E']-np.array([-W,W]))))
 if S< -1e-7 or abs(latent-exact)>1e-6 or err>2e-6 or abs(E[j,0]-A[j,0]-f)>1e-9:raise ValueError('phase conservation entropy guard')
 return E,dict(layer=j,convertedKg=float(f),phaseEntropy=float(S),latent=float(latent),latentExact=float(exact),initialT=float(T),equilibriumT=float(Te),initialAffinity=a0,endAffinity=a1,pressure=z['p'].tolist(),phaseWork=float(W),phaseWorkResidual=err,ledger=book.tolist(),rateKnown=False,mode='conditional fast phase equilibrium bound')
def contact(A,U,M,enabled=True):
 B=A.copy();dS=[];before=[];after=[];counts=[0,0,0];heat=packet=work=0.
 stage=r.CONTACTNO;r.CONTACTNO+=1
 for j in range(q129.N):
  D=r.old.contrast(A[j]);before.append(D)
  if not enabled:after.append(D);dS.append(0.);continue
  extended=False;Bb,st=r.adjust(A[j],U[j],M[j],q129.C[j])
  if st['status']!='pass' and any(v.get('path')=='bounded_heat' and v.get('reason')=='neutral outside supported spontaneous heat interval' for v in st['attempts']):
   # Only now consider converting one supported solid-bearing layer. For
   # ambiguity, fail closed; no arbitrary mass-selection or phase rate.
   successes=[]
   for layer in (0,1):
    if A[j,layer,2]<=0:continue
    try:
     E,s=phase_fixed(A[j],U[j],M[j],q129.C[j],layer);Y,ss=r.adjust(E,U[j],M[j],q129.C[j])
     if ss['status']!='pass' or ss['mode'] not in ('heat','Q105 exact') or ss['packetKgM2']!=0 or ss['heatJm2']<=0:raise ValueError('phase-contact is not thermal crossing')
     z=q.geom(Y)
     if not (z['t'][layer]>=200. and z['pc'][layer]<=math.exp(q.log_sat(200.)) and Y[layer,2]==0):raise ValueError('phase-contact not crossing supported warm branch')
     book,S=q.check(Y,U[j],M[j],A[j],U[j],M[j],q129.C[j])
     if S< -1e-7:raise ValueError('phase-contact entropy')
     successes.append((Y,E,s,ss,book,S))
    except ValueError:continue
   if len(successes)==1:
    extended=True;Bb,E,s,st,book,S=successes[0];info=dict(**s,stage='C'+str(stage+1),band=j,contactEntropy=float(st['dS']),totalEntropy=float(S),heatJm2=float(st['heatJm2']),postT=q.geom(Bb)['t'].tolist(),postD=float(r.old.contrast(Bb)),book=book.tolist())
    EVENTS.append((A[j].copy(),E.copy(),Bb.copy(),float(U[j]),float(U[j]),float(M[j]),float(q129.C[j]),info));st=st.copy();st['dS']=float(S)
  if st['status']!='pass':raise ValueError(f'band{j} contact {st["mode"]}: '+str(st['attempts']))
  if 'thermalBound' in st and not extended:r.REPAIRS.append((stage,j,A[j].copy(),Bb.copy(),float(U[j]),float(M[j]),float(q129.C[j]),st))
  B[j]=Bb;after.append(st['contrastAfter']);dS.append(st['dS']);heat+=q129.W[j]*st['heatJm2'];packet+=q129.W[j]*st['packetKgM2'];work+=q129.W[j]*st.get('workJm2',0.);counts[0]+=st['mode']=='Q105 exact';counts[1]+=st['mode']=='heat';counts[2]+=st['mode']=='packet'
 return B,dict(Smin=float(min(dS)),Sgain=float(q129.W@dS),pre=float(max(before)),post=float(max(after)),counts=counts,heat=heat,packet=packet,work=work)
def geometry(A,U,M):
 """Intercept only actual Q129 post-radiation geometry (third call).
Retain original radiative energy increments at pre-phase optics.
"""
 global GC,PRE
 GC+=1
 if GC==2:
  PRE=(A.copy(),U.copy(),M.copy());return OLD_GEOMETRY(A,U,M)
 if GC!=3:return OLD_GEOMETRY(A,U,M)
 # Pre-state was actual post-C2 geometry, raw state exact H+external flux.
 aa,uu,mm=PRE
 if not np.array_equal(A[:,:,:3],aa[:,:,:3]) or not np.array_equal(M,mm):raise ValueError('radiative boundary interception state')
 for j in range(q129.N):
  target=A[j].copy();hot=[k for k in (0,1) if target[k,2]>0 and target[k,3]>q.H(200.,target[k,:2].sum(),target[k,2])+1e-6]
  if not hot:continue
  e=aa[j].copy();delta=target[:,3]-aa[j,:,3];preU=uu[j];postU=U[j];C=q129.C[j]
  infos=[]
  for k in hot:
   if delta[k]<=0:raise ValueError('radiative warm phase without heating')
   E,s=phase_fixed(e,preU,M[j],C,k);infos.append((e.copy(),E.copy(),s));e=E
  final=e.copy();final[:,3]=target[:,3];z=q.geom(final)
  for k in hot:
   if not (200.<=z['t'][k]<=400. and z['pc'][k]<=math.exp(q.log_sat(200.))):raise ValueError('radiative complete phase branch unsupported')
  # Frozen actual Q105 radiative H and ground U, not extra compensation.
  stock=q.books(final,postU,M[j])-q.books(aa[j],preU,M[j])-np.array([0.,0.,sum(delta)+postU-preU])
  if max(abs(stock[:2]))>1e-9 or abs(stock[2])>2e-6:raise ValueError('radiative phase total ledger')
  for start,E,s in infos:
   # Final state includes all simultaneous phase events, store separate
   # enthalpy flux vector and ground flux; no radiative entropy claim.
   info=dict(**s,stage='RAD',band=j,radH=delta.tolist(),radGround=float(postU-preU),postT=z['t'].tolist(),book=stock.tolist())
   EVENTS.append((start,E,final.copy(),float(preU),float(postU),float(M[j]),float(C),info))
  A[j]=final
 return OLD_GEOMETRY(A,U,M)
def step(A,U,M,h,solar,strict=True,conditional=False,extend=False):
 global GC,PRE
 EVENTS.clear();GC=0;PRE=None
 if not extend:return (*y.step(A,U,M,h,solar,strict=strict,conditional=conditional),[])
 if not conditional:raise ValueError('extension requires conditional equilibrium')
 a=r.contact;b=q129.geometry;r.contact=contact;q129.geometry=geometry
 try:
  result=y.step(A,U,M,h,solar,strict=strict,conditional=True)
  assert GC==4,GC
  B,V,Z,s,stage,keys,calls,fixes,phase=result
  dm=np.zeros((q129.N,2))
  for _,_,_,_,_,_,_,info in EVENTS:dm[info['band'],info['layer']]+=info['convertedKg']
  s['lowerDm']-=float(q129.W@dm[:,0]);s['upperDm']-=float(q129.W@dm[:,1])
  return B,V,Z,s,stage,keys,calls,fixes,phase,list(EVENTS)
 finally:r.contact=a;q129.geometry=b
