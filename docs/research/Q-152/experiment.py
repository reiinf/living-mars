from model import *
import zipfile,io
def arch(name,ar):
 path=P/name
 with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as zz:
  for k,v in sorted(ar.items()):
   b=io.BytesIO();np.save(b,np.asarray(v),allow_pickle=False);zi=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));zi.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(zi,b.getvalue())
 assert path.stat().st_size<800000
 return dict(file=name,bytes=path.stat().st_size,sha256=sha(path))
def digest(q,s):return hashlib.sha256(q.tobytes()+s.tobytes()).hexdigest()
def run(native,label,source='warm_mobile',case='held',site='hellas',active=True,warm=True,k=1e-13,Pc=1000.,mode='open',dt=60.,steps=6,fraction=.2):
 x=load_open(source,case,site,active,warm);q,s,T,I,L=[x[k].copy()for k in('q','s','T','I','L')];e=x['extraE'];jg=x['extraJ'];m=x['m'];fp=x['fp'];A=fp['A'];z=fp['z'];shape=A.shape;tag,pore,front,pH,pT=[np.zeros(shape)for _ in range(5)];bank=x['bank'];orig=x['bank0'];inactive=x['inactive'];B0=base.book(q,s,x['z'],m,T,I,L,x['C'],fp,OMEGA,e,jg);W0=(I+L).sum(dtype=np.longdouble);series=[];archives=[];terrain=0.;fall=ev=dep=tagEv=gross=0.;before=np.array([float(e),float(jg)])
 opening=dict(T0=T,I0=I,L0=L,C=x['C'],A=A,z=z,book0=np.asarray(B0,float),extra0=before)
 archives.append(arch(label+'-opening.npz',opening));failure=None
 for n in range(steps):
  try:
   out=step(native,x,q,s,T,I,L,tag,pore,front,pH,pT,e,jg,k,Pc,mode,dt,fraction)
  except (ValueError,RuntimeError,ArithmeticError)as err:
   failure=dict(step=n,error=str(err),type=type(err).__name__);print('REJECT',label,n,failure,flush=True);break
  qn,sn,Tn,In,Ln,tn,pn,fn,pHn,pTn,en,jn,r,meta,info,ar=out
  if n==steps-1:ar.update(globalQ0=q,globalS0=s,globalQ1=qn,globalS1=sn)
  qi,s0=digest(q,s),digest(qn,sn);q,s,T,I,L,tag,pore,front,pH,pT,e,jg=qn,sn,Tn,In,Ln,tn,pn,fn,pHn,pTn,en,jn
  terrain+=r['terrainTorque'];fall+=r['ground']['fineActualIceKg'];ev+=float(np.maximum(ar['contact_dm'],0.).sum());dep+=float(-np.minimum(ar['contact_dm'],0.).sum());tagEv+=float(ar['tagEvap'].sum());gross+=info['grossKg']
  B=base.book(q,s,x['z'],m,T,I,L,x['C'],fp,OMEGA,e,jg);B[1]+=pore.sum(dtype=np.longdouble);res=B-B0;res[3]-=np.longdouble(terrain);rel=np.asarray(abs(res)/np.maximum(1.,abs(B0)),float)
  if max(rel)>2e-11 or abs(float((I+L+pore).sum(dtype=np.longdouble)-W0)-fall+ev-dep)>1e-5 or abs(tag.sum()+pT.sum()+tagEv-fall)>1e-6:raise ArithmeticError(('finite cumulative ledger',rel))
  ar.update(extra=np.array([float(e),float(jg)]),book=np.asarray(B,float),residual=np.asarray(res,float));archives.append(arch(label+f'-step{n}.npz',ar))
  row=dict(index=n,qInSHA=qi,qOutSHA=s0,trap=meta,route=info,contact=r['contact'],ground=r['ground'],terrainTorque=r['terrainTorque'],cumulativeRelative=rel.tolist(),mobileLiquidKg=float(L.sum()),surfaceIceKg=float(I.sum()),trappedKg=float(pore.sum()),fallKg=fall,evapKg=ev,condensedKg=dep,tagEvapKg=tagEv,surfaceTagKg=float(tag.sum()),mobileTagKg=float((tag*np.divide(L,I+L,out=np.zeros_like(L),where=I+L>0)).sum()),poreTagKg=float(pT.sum()),grossKg=gross,maxFilmM=float((L/(1000*A)).max()))
  series.append(row);print(label,n,'pore',pore.sum(),'mobile',L.sum(),'gas',ev,'gross',gross,flush=True)
 B=base.book(q,s,x['z'],m,T,I,L,x['C'],fp,OMEGA,e,jg);bookWater=B[1]+pore.sum(dtype=np.longdouble)+np.longdouble(inactive)+bank.astype(np.longdouble).sum();bankRes=float(bookWater-orig.astype(np.longdouble).sum());assert abs(bankRes)<.25
 return dict(label=label,source=source,sourceSha=x['sourceSha'],case=case,site=site,config=dict(active=active,warm=warm,k=k,Pc=Pc,mode=mode,dt=dt,steps=steps,fraction=fraction),areaM2=float(A.sum()),poreCapacityKg=float((A*fraction*.25*.1*1000).sum()),initialSurfaceWaterKg=float(W0),inactiveKg=inactive,closingBankResidualKg=bankRes,accepted=len(series),failure=failure,archives=archives,series=series,finalMobileKg=float(L.sum()),finalTrappedKg=float(pore.sum()),finalIceKg=float(I.sum()),cumulativeEvapKg=ev,cumulativeGrossKg=gross,cumulativeFallKg=fall,finalSurfaceTagKg=float(tag.sum()),finalMobileTagKg=float((tag*np.divide(L,I+L,out=np.zeros_like(L),where=I+L>0)).sum()),finalPoreTagKg=float(pT.sum()),maxFinalFilmM=float((L/(1000*A)).max()),areaOver1mmFraction=float(A[L/(1000*A)>=.001].sum()/A.sum()))
def heldout_q116(native):
 cases=[]
 for name,site,shift in [('hellas_heldout','hellas',(2,-2)),('valles_fine','valles',(0,0))]:
  f=D/'Q-116'/(name+'.npz');a=np.load(f);fp=q116.footprint(site,shift=shift);m=fp['m'];j=fp['parent'];q,geom=atm.geometry(a['parent_q2'],a['parent_z']);pressure=float(geom['Pb'][j]);inputs=[dict(T=float(a['Tf'][i]),area=float(a['A'][i]*.2),pond=float(a['A'][i]),water=float(a['remainingSurfaceL'][i]),pore=0.,pressure=pressure,k=1e-13,Pc=1000.,dt=3600.,mode='open')for i in np.ndindex(a['A'].shape)];out=native.run(inputs);tensionInputs=[dict(x,Pc=20000.)for x in inputs];tensionOut=native.run(tensionInputs)
  cases.append(dict(source=name,sourceSha=sha(f),site=site,pressure=pressure,inputs=inputs,outputs=out,trapKg=sum(x['dm']for x in out),tensionInputs=tensionInputs,tensionOutputs=tensionOut,tensionTrapKg=sum(x['dm']for x in tensionOut),interpretation='standalone unchanged Q116 archive; phase/tension gate may reject, not forecast'))
 return cases
def main():
 native=Native();rows=[]
 try:
  cfgs=[dict(label='off',mode='off'),dict(label='slow',k=1e-15),dict(label='mid'),dict(label='fast',k=1e-11),dict(label='sealed',mode='sealed'),dict(label='weak_suction',Pc=100.),dict(label='cold',source='cold_actual',active=False,warm=False,steps=3),dict(label='heldout',source='pericold_heldout',case='pericold',active=False,warm=True,dt=75.,steps=3),dict(label='limited_contact',fraction=.02,k=1e-11)]
  controls=heldout_q116(native)
  for cfg in cfgs:
   rows.append(run(native,**cfg));(P/'results.json').write_text(json.dumps(dict(modelSHA=sha(P/'model.py'),nativeSHA=sha(P/'native.mjs'),Q26SHA=sha(D/'Q-26/solver/infiltration.mjs'),Q26FluidSHA=sha(D/'Q-26/solver/fluid.mjs'),heldoutQ116=controls,cases=rows),separators=(',',':'),allow_nan=False)+'\n')
 finally:native.close()
 if sum(f.stat().st_size for f in P.iterdir()if f.is_file())>=3000000:raise ValueError('compact package budget')
if __name__=='__main__':main()
