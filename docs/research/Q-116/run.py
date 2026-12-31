from model import *
import zipfile,io
HERE=P

def compact(fp,fields):
 with zipfile.ZipFile(fp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for k,v in sorted(fields.items()):
   x=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(x));b=io.BytesIO();np.save(b,x,allow_pickle=False);zi=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));zi.compress_type=zipfile.ZIP_DEFLATED;z.writestr(zi,b.getvalue(),compresslevel=9)
 assert fp.stat().st_size<800000
 return dict(file=fp.name,sha=sha(fp),bytes=fp.stat().st_size,fields={k:dict(shape=list(np.shape(v)),sha=hashlib.sha256(np.asarray(v,dtype='<f8').tobytes()).hexdigest())for k,v in fields.items()})
def main():
 opts=[('valles_fine',dict(site='valles')),('valles_coarse',dict(site='valles',group=2)),('valles_fine_dt15',dict(site='valles',dt=15.)),('valles_cold',dict(site='valles',T=260.)),('valles_zero',dict(site='valles',f=0.)),('valles_source_access_off',dict(site='valles',source_on=False,access=False,percolation=False)),('valles_pore_off',dict(site='valles',percolation=False)),('valles_pure104',dict(site='valles',method='Q104-pure')),('hellas_heldout',dict(site='hellas',shift=(2,-2))),('valles_1280',dict(site='valles',n=1280))]
 result={}
 for name,opt in opts:
  r,f=run(**opt);r['archive']=compact(HERE/(name+'.npz'),f);result[name]=r;print(name,{k:r[k]for k in ('singleDebitedPacketKg','sourceDebitKg','grossFaceWaterKg','iceGroundKg','liquidGroundKg','poreRetainedKg','exportedVaporKg','horizontalOutsideParentKg','analyticBridgeEnergyResidualJ','parentBookBridgeEnergyResidualJ','parentEnergyULPBoundJ')},flush=True)
 (HERE/'results.json').write_text(json.dumps(dict(scope='Q110 explicit conditional GRS lineage, actual Q86/Q104 pure surface/rigid gas, Q48 conditional pore sink, actual Q108 transfer and subsequent horizontal step; no IX',inputs={p:sha(D/p)for p in ('Q-110/model.py','Q-108/model.py','Q-86/model.py','Q-104/model.py','Q-92/model.py','Q-80/model.py','Q-74/model.py','Q-48/runoff/model.py','Q-46/watershed/model.py','Q-53/mesh-320.npz','Q-53/mesh-1280.npz','Q-59/terrain-320.npz','Q-59/terrain-1280.npz')},cases=result),indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
