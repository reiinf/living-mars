"""Archive-pinned controls, not a change to Mars initial conditions."""
from model import *
import json,hashlib,dataclasses

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def read(qn,label):
 f=D/f'Q-{qn}'/(label+'.npz');return np.load(f),sha(f)

def serial_contact(c):return dict(F=c.F,E=c.E,W=c.W,H=c.H,d=c.d,P=c.P,Cs=c.Cs)
def row(c):
 s,a=c.decode();return dict(**serial_contact(c),surface=dataclasses.asdict(s),air=dataclasses.asdict(a),S=c.S())
def chamber(Q,S,x):
 a,T,pressure,pv=q.air(Q,x);r=a[0,0];d=float(r[0]-r[5]);W=float(r[5]);H=float(r[4]-.5*float(r[1:4]@r[1:4])/r[0]);c=Contact(float(S[0,0]),float(S[0,1]),W,H,d,pressure);s,b=c.decode()
 assert abs(b.T-T)<1e-9 and abs(b.pv-pv)<1e-9
 return c

def main():
 q214=load('q219_q214','Q-214/experiment.py');x,(Q,S,TD,y,T),src=q214.opening(4);a,h188=read(188,'large_hot');assert np.array_equal(a['S'],S) and np.array_equal(a['Q'],Q)
 a0,h0=read(208,'none');Q0,S0,y0=[a0['steps_'+k][-1] for k in ('Q','S','y')]
 banks=[('q214-opening',Q,S,y),('q208-none-final',Q0,S0,y0)]
 opens=[];cycles=[];paths=[];guards=[];seals=[]
 for label,qa,sa,ya in banks:
  c=chamber(qa,sa,x);opens.append(dict(label=label,chamber=row(c),pore=ya.tolist(),V=x['V'],K=x['poreK']))
  # Reversible state-path encoding only: each E offset explicitly declared;
  # no heat source/forcing asserted. Demonstrate plateau at actual trace F.
  sequence=[('initial',c.E),('ice_at_TM',encode(c.F,TM,0.)),('quarter',encode(c.F,TM,.25)),('half',encode(c.F,TM,.5)),('three_quarters',encode(c.F,TM,.75)),('all_liquid_TM',encode(c.F,TM,1.)),('warm_280',encode(c.F,280.)),('warm_310',encode(c.F,310.)),('half_return',encode(c.F,TM,.5)),('ice_return',encode(c.F,TM,0.)),('original',c.E)]
  ent=c.E;cr=[]
  for name,H in sequence:
   s1=surface(c.F,H,pressure=c.P);cr.append(dict(name=name,E=H,externalHeat=H-ent,Ts=s1.T,I=s1.I,L=s1.L,S=S_surface(c.F,H)));ent=H
  cycles.append(dict(label=label,F=c.F,pressure=c.P,rows=cr))
  # Holdout controls use exact finite surface and gas stock, actual dry
  # capacity, pressure, contact K and inherited conditional k=3e-7. The
  # opening surface heat is changed only in these separately labeled tests.
  for name,ts,frac,K,k,dt,seconds in [('cold_actual',None,None,x['poreK'],3e-7,1.,30.),('plateau_evap',TM,.5,0.,3e-7,.01,2.),('plateau_heat',TM,.5,x['poreK'],0.,.1,60.),('warm_evap',280.,1.,0.,3e-7,.01,2.),('warm_combined',280.,1.,x['poreK'],3e-7,.05,30.),('cold_deposition',190.,0.,0.,3e-7,.1,10.)]:
   cc=dataclasses.replace(c,E=c.E if ts is None else encode(c.F,ts,frac));before=cc;rr=[row(cc)];trans=[];t=0.
   while t<seconds-1e-12:
    h=min(dt,seconds-t)
    cc,st=contact(cc,h,K,k);trans.append(dict(dt=h,**st));rr.append(row(cc));t+=h
   paths.append(dict(label=label,name=name,dt=dt,duration=t,K=K,k=k,openingHeat=before.E-c.E,rows=rr,trans=trans))
  # Pressure failure below triple: explicitly reject condensed TP rather than
  # silently boiling. Dry state at low pressure remains valid.
  for P0 in (600.,611.657,18704.7):
   for ts in (TM,280.,310.):
    E=encode(c.F,ts,1.);why=None
    try:out=surface(c.F,E,pressure=P0)
    except ValueError as ex:why=str(ex);out=None
    guards.append(dict(label=label,pressure=P0,T=ts,F=c.F,accepted=out is not None,rejected=why))
  # Actual sealed pore finite-contact tests using Q218 new EOS; no movement or
  # replenishment of pore water. Warm initial conditions are explicitly
  # changed H only for controlled tests. Legacy Q182 still the cold path.
  wp=load('q219_q218','Q-218/model.py')
  for name,ts,frac,pt,pf,micro,seconds in [('plateau_surface_cold_pore',TM,.5,None,0.,.1,10.),('plateau_surface_warm_pore',TM,.5,280.,1.,.1,10.),('both_warm',280.,1.,290.,1.,1.,30.),('cold_opening_overlap',None,0.,None,0.,1.,10.)]:
   yc=ya.copy();se=c.E if ts is None else encode(c.F,ts,frac)
   if pt is not None:yc[2]=wp.at(pt,float(yc[0]),float(yc[1]),x['V'],pf)['U']
   Eout,yout,meta=sealed_micro(c.F,se,yc,x['V'],c.P,x['poreK'],seconds,micro,pore_phase=wp.phase,pore_entropy=lambda y,V:wp.decode(y,V)['S'])
   seals.append(dict(label=label,name=name,F=c.F,V=x['V'],pressure=c.P,K=x['poreK'],micro=micro,seconds=seconds,openingHeat=se-c.E,openingPoreHeat=float(yc[2]-ya[2]),openingE=se,openingY=yc.tolist(),openingPore=wp.phase(yc,x['V']).tolist(),endingE=Eout,endingY=yout.tolist(),**meta))
 # Replay actual Q182 accepted archived ordered cold preQ/preS states; no
 # recalculation of the expensive preceding atmosphere radiation operator.
 ar,arsha=read(182,'sealed');replays=[];beforey=ar['y'].copy()
 for n,rec in enumerate(ar['records']):
  sq=ar['steps_preS'][n];F=float(sq[0,0]);En=float(sq[0,1]);_,_,Pr,_=q.air(ar['steps_preQ'][n],x)
  kw=dict(F=F,E=En,y=beforey,V=x['V'],pressure=Pr,K=x['poreK'],seconds=float(rec[0]),micro=10.)
  e1,y1,m1=sealed_micro(**kw,old=True);e2,y2,m2=sealed_micro(**kw)
  assert e1==e2 and np.array_equal(y1,y2) and e2==float(ar['steps_s'][n,0,1]) and np.array_equal(y2,ar['steps_y'][n])
  replays.append(dict(index=n,micros=m1['steps'],oldNewArchiveBitwise=True,F=F,openingE=En,endingE=e2,openingY=beforey.tolist(),endingY=y2.tolist(),P=Pr,heat=m2['heat']));beforey=ar['steps_y'][n].copy()
 # Source links and immutable archive pin. Q218 dependency checked when published.
 results=dict(archives={'Q-188/large_hot.npz':h188,'Q-208/none.npz':h0,'Q-182/sealed.npz':arsha},opening=opens,cycles=cycles,guards=guards,sealedReplays=replays,counts=dict(cycles=len(cycles),paths=len(paths),seals=len(seals),coldReplayMicros=sum(r['micros'] for r in replays)))
 (P/'results.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
 # Split compact trajectory data by scenario to cap file size without
 # intermediates hidden in one giant archive.
 for path in paths:(P/f"path-{path['label']}-{path['name']}.json").write_text(json.dumps(path,separators=(',',':'),allow_nan=False)+'\n')
 for seal in seals:(P/f"seal-{seal['label']}-{seal['name']}.json").write_text(json.dumps(seal,separators=(',',':'),allow_nan=False)+'\n')
 print(results['counts'])
if __name__=='__main__':main()
