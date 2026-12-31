from model import *
import json,io,zipfile

def archive(path,ar):
 with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as zz:
  for k,v in sorted(ar.items()):
   b=io.BytesIO();np.save(b,np.asarray(v),allow_pickle=False);zi=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));zi.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(zi,b.getvalue())
 assert path.stat().st_size<800000
 return dict(file=path.name,bytes=path.stat().st_size,sha256=sha(path))

def run(label,source,phase='post',dt=60.,steps=60,enabled=True,contact=False,condition=False):
 old=np.load(D/source,allow_pickle=False);is134=source.startswith('Q-134')
 if is134:
  fp=q116.footprint('valles');A=old['contact_A'];z=old['contact_zfine'];C=old['contact_groundCapacity'];T,I,L=[old[k]for k in ('T1','I1','L1')if phase=='post'] if phase=='post' else [old[k]for k in ('TContact','IContact','LContact')]
  tag=old['fine_fineDepositKg'] if phase=='post' else np.zeros_like(A)
  omega=next(c['config']['omega']for c in json.load(open(D/'Q-134/results.json'))['cases']if source.split('/')[-1].startswith(c['label']+'-step'))
 else:
  assert phase=='post';fp=q116.footprint('hellas',shift=(2,-2));A=old['A'];z=old['z'];C=old['substrateC'];T,I,L=[old[k]for k in ('Tf','I','remainingSurfaceL')];tag=np.zeros_like(A);omega=0.
 assert np.array_equal(A,fp['A']) and np.array_equal(z,fp['z'])
 originalT,originalI,originalL=T.copy(),I.copy(),L.copy()
 if condition:
  # Energy-neutral *opening* sensitivity, not a dynamically predicted cold
  # patch. This recipient is selected by actual previously observed face.
  actual=np.load(P/'warm0_post.npz');ev=actual['events'];r=int(ev[np.argmax(ev[:,5]),4]);W=I+L;E=q122.solidH(T,I,L,C,A);new=E.copy()
  new.flat[r]=q122.solidH(260.,W.flat[r],0.,C.flat[r],A.flat[r])
  shift=E.flat[r]-new.flat[r];mask=np.ones(A.shape,bool);mask.flat[r]=False;new[mask]+=shift*C[mask]/C[mask].sum()
  T=T.copy();I=I.copy();L=L.copy()
  for idx in np.ndindex(A.shape):
   T[idx],L[idx],_,_,_=q80.phase(float(W[idx]),float(new[idx]),float(C[idx]),float(A[idx]),G);I[idx]=W[idx]-L[idx]
  energyConditionResidual=float(np.sum((q122.solidH(T,I,L,C,A)-E).astype(np.longdouble)))
 else:r=-1;shift=0.;energyConditionResidual=0.
 ar,row=route(fp,T,I,L,C,tag,dt,steps,omega,enabled);ar.update(T0=T,I0=I,L0=L,originalT=originalT,originalI=originalI,originalL=originalL)
 row.update(conditionedOpening=condition,coldRecipient=r,redistributedExistingHeatJ=float(shift),energyConditionResidualJ=energyConditionResidual)
 row.update(label=label,source=source,sourceSha=sha(D/source),phase=phase,enabled=enabled,omega=omega,site=fp['site'],MOLA_SHA=fp['sha'],areaM2=float(A.sum()),depositedPacketKg=float(tag.sum()),openingTagDepthM=float(np.max(tag/(RHO*A))),parent=fp['parent'])
 if contact:
  assert is134 and phase=='post';q=old['q_final'];s=old['s1'];za=old['contact_parent_z'];m=fp['m'];e,j=old['regionExtraEJ'];e+=row['faceDissJ'];j+=row['groundAngularRemap']
  before=q134.base.book(q,s,za,m,ar['T1'],ar['I1'],ar['L1'],C,fp,omega,e,j)
  qf,Tf,If,Lf,rr,aa=q134.gc.gas_step(q,za,m,fp,ar['T1'],ar['I1'],ar['L1'],C,dt=17.,omega=omega,contact_on=True,access=True)
  e+=rr['relativeKEtoGroundJ'];j+=rr['angularGroundRelative'];after=q134.base.book(qf,s,za,m,Tf,If,Lf,C,fp,omega,e,j)
  qrep,hd=q134.gc.atm.step(aa['parent_q1'],za,m,17.,omega);qrep,_=q134.gc.atm.geometry(qrep,za);assert np.array_equal(qf,qrep)
  residual=after-before;residual[3]-=np.longdouble(17.)*np.sum(hd['St'],dtype=np.longdouble)
  np.testing.assert_array_less(np.abs(residual),np.maximum(1.,np.abs(before))*2e-10)
  ar.update(**{'contact_'+k:v for k,v in aa.items()},contact_book0=np.asarray(before,float),contact_book1=np.asarray(after,float),contact_residual=np.asarray(residual,float),bank=old['bank'],bank0=old['bank0'])
  row['contact']=rr;row['contactWholeResidual']=np.asarray(residual,float).tolist()
 row['archive']=archive(P/(label+'.npz'),ar);print(label,row['openingLiquidKg'],row['grossKg'],row['grossUpperBracketKg'],row['tagGrossKg'],row['maxDepthM'],row.get('contact',{}).get('netVaporKg'),flush=True);return row

def main():
 rows=[]
 for n in range(3):
  for phase in ('pre','post'):
   rows.append(run(f'warm{n}_{phase}',f'Q-134/warm_mixed-step{n}.npz',phase,contact=n==2 and phase=='post'))
 rows.extend([run('cold_actual','Q-134/mixed_strong-step2.npz',contact=True),run('cold_closed','Q-134/mixed_closed-step2.npz'),run('cold_no_settle','Q-134/mixed_no_settle-step2.npz'),run('warm_route_sealed','Q-134/warm_mixed-step2.npz',enabled=False),run('warm_short','Q-134/warm_mixed-step2.npz',dt=17.,steps=1),run('cold_heldout','Q-134/heldout-step1.npz'),run('hellas_heldout','Q-116/hellas_heldout.npz'),run('conditional_freeze','Q-134/warm_mixed-step0.npz',condition=True)])
 (P/'results.json').write_text(json.dumps(dict(modelSha=sha(P/'model.py'),cases=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
