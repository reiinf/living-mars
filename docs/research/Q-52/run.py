"""Reproduce actual Q48 prefill case on pinned MESA inputs and Q52 controls."""
import json,sys,hashlib,time,math,resource
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from model import *
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2]
Q46=HERE.parent/'Q-46/watershed/results.json';Q48=HERE.parent/'Q-48/runoff/results.json';MESA=Path('/tmp/q52-mesa')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
r46=json.loads(Q46.read_text());r48=json.loads(Q48.read_text());out={'input_q46_sha256':sha(Q46),'input_q48_sha256':sha(Q48),'q48_model_sha256':sha(Q48.parent/'model.py'),'sources':{},'cases':{}}
outfile=HERE/'results.json'
hybrid_only='--hybrid-only' in sys.argv
if hybrid_only:
    existing=json.loads(outfile.read_text());assert existing['input_q46_sha256']==out['input_q46_sha256'] and existing['input_q48_sha256']==out['input_q48_sha256'];out=existing
out['q52_model_sha256']=sha(HERE/'model.py')
def flush():
    x=outfile.with_suffix('.tmp');x.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n');x.replace(outfile)
def save(name,result,meta,mask=None):
    f=np.asarray(result.pop('final'));fdict=dict(state_sha256=hashlib.sha256(f.astype('<f8').tobytes()).hexdigest(),final_shape=list(f.shape),final_total_m3=float(f.sum()))
    if f.size<=30:fdict['final_values_m3']=f.tolist()
    for k in ('infiltration','evaporation'):result.pop(k,None)
    out['cases'][name]=dict(**result,**meta,**fdict);flush()
    x=result['rows'][-1];print(name,'sec',round(result['seconds'],3),'outside',x.get('outside_mask_m3',x.get('outside_initial_basin_m3')),'edge',x['edge_stock_m3'],'res',x.get('volume_residual_m3'),flush=True)
    return f
def rect(z,dx=10,dy=10):return q48.Grid.rectangular(np.array([z],float),dx,dy)
def simple(z,V):
    g=rect(z);v=np.zeros(g.shape);v[0,1]=V;return g,v
# Analytic sill/cascade control; pools of one cell initially, optional second pool
# includes equal dry connected floor cells, third remains raster.
z=[5,0,.2,.05,.4,.1,.6,0,5]
for name,V in [('dry',0.),('subthreshold',15.),('first',55.),('cascade',160.)]:
    g,v=simple(z,V);a=np.zeros(g.shape,bool);a[0,1]=True;b=np.zeros_like(a);b[0,3]=True
    for dt in (10.,2.5):
        h=Hybrid(g,[a,b],v);q=h.evolve(900.,dt,mask=a)
        save('synthetic-'+name+'-'+str(dt),q,{'bed_m':z,'initial_stock_m3':V,'area_m2':100.})
# Multiple-cell hydrostatic pool, 2-cell exact slab, equal head control.
g=rect([1,0,.1,.4,.2,.2,1.]);m=np.zeros(g.shape,bool);m[0,1:3]=True;b=np.zeros_like(m);b[0,4:6]=True
v=np.zeros(g.shape);v[0,1:3]=[30.,20.]
save('synthetic-two-cells-rest',Hybrid(g,[m,b],v).evolve(300.,5.,mask=m),{'initial':v.tolist(),'initial_head':.3})
v[0,1:3]=[50.,40.] # stage .5, first sill .4
save('synthetic-wide-pool-spill',Hybrid(g,[m,b],v).evolve(900.,2.5,mask=m),{'initial':v.tolist(),'pool_initial_head':.5})
# Finite sink contact in pool at high bed removes only water above contact.
v=np.zeros(g.shape);v[0,1:3]=[30.,20.]
for frozen in (False,True):
    save('synthetic-finite-sink-'+str(frozen),Hybrid(g,[m,b],v,mobile=not frozen).evolve(1000.,10.,mask=m,sinks=[(2,.001,1.,1.)]),{'capacity_m3':1.,'initial':v.tolist(),'frozen':frozen})
# Reconstruct Q48 exact region, area, basin membership, and prefilled stock.
def bounds_subset(b,shape,ys,xs,h,w):
    dy=(b['north']-b['south'])/shape[0];dx=(b['east']-b['west'])/shape[1]
    return dict(north=b['north']-ys*dy,south=b['north']-(ys+h)*dy,west=b['west']+xs*dx,east=b['west']+(xs+w)*dx)
def subset(z,b,y0,y1,x0,x1):
    b1=bounds_subset(b,z.shape,y0,x0,y1-y0,x1-x0);zz=z[y0:y1,x0:x1];lat,dy,dx0,area=geo.geom(zz.shape,b1)
    return q48.Grid(zz,area,dx0*np.cos(np.radians(lat)),dy),b1

def prep(site):
    name=site+'-mesa-512';meta=r46[name];fpaths={k:MESA/f'{site}-{k}.bin' for k in ('dem','mask','p90')};checksums={k:sha(p) for k,p in fpaths.items()};assert checksums==meta['source']['fileSHA256']
    z=np.fromfile(fpaths['dem'],'<f4').reshape(2048,2048).astype(float);mask=np.fromfile(fpaths['mask'],'u1').reshape(z.shape);p90=np.fromfile(fpaths['p90'],'<f4').reshape(z.shape)
    assert np.all((mask==0)&np.isfinite(z)&(z>-9000)&(z<22000)&np.isfinite(p90)&(p90>=0))
    z=z.reshape(512,4,512,4).mean(axis=(1,3));del mask,p90
    b=meta['bounds'];out['sources'][site]={'sha256':checksums,'source':meta['source']}
    _,a=geo.analyze(z,np.isfinite(z),b);meta=r46[name]['largest_local_basin'];iy,ix=meta['cell'];rid=iy*z.shape[1]+ix;cap=float(meta['capacity_m3']);saddle=meta['first_saddle_m']
    basin=a['root']==rid;zz=z[basin];aa=a['area'][basin];base=float(z[iy,ix]);off=zz-base
    by,bx=np.where(basin);pad=6;y0,y1=max(0,int(by.min())-pad),min(z.shape[0],int(by.max())+pad+1);x0,x1=max(0,int(bx.min())-pad),min(z.shape[1],int(bx.max())+pad+1)
    g,b1=subset(z,b,y0,y1,x0,x1);m=basin[y0:y1,x0:x1];sub=z[y0:y1,x0:x1];areas=g.area.reshape(g.shape)
    def volume(level):return float(np.sum(aa*np.maximum(0,level-off)))
    frac=1.01;V=cap*frac;level=brentq(lambda x:volume(x)-V,0.,max(saddle-base,1.)*3+100,xtol=1e-11);v=np.where(m,areas*np.maximum(0,level-(sub-base)),0.)
    old=r48['cases'][name+'-prefill-1.01-7.5']
    assert float(v.sum())==old['initial_volume_m3'] and old['bounds']==b1 and old['initial_stage_m']==base+level and old['grid_shape']==list(g.shape)
    return g,v,m,cap,saddle,base+level,b1,old
for s in ('valles','hellas'):
    g,v,m,cap,saddle,stage,b,old=prep(s);g2,pr=prune(g,v)
    info={'dataset':s+'-mesa-512','grid_shape':list(g.shape),'bounds':b,'Q46_capacity_m3':cap,'initial_stock_m3':float(v.sum()),'first_sill_m':saddle,'initial_stage_m':stage,'unused_q46_packet_m3':2*cap-float(v.sum()),'prune':pr}
    if not hybrid_only:
        # Exact Q48 overlap, same initial finite state; prune does not change model.
        r=q48.evolve(g2,v,q48.Friction(),3600.,7.5,record=6,mask=m)
        f=save(s+'-pruned-7.5',r,dict(**info,archive_state_sha256=old['state_sha256'],archive_seconds=old['seconds']))
        assert hashlib.sha256(f.astype('<f8').tobytes()).hexdigest()==old['state_sha256']
        for dt in (3.75,1.875,.9375,.46875):
            q=q48.evolve(g2,v,q48.Friction(),3600.,dt,record=6,mask=m)
            f=save(s+'-pruned-'+str(dt),q,info)
            # Exact restart field for finest reference, compressed file held locally and included below.
            if dt==.46875:
                np.savez_compressed(HERE/(s+'-reference.npz'),z=g.z.reshape(g.shape),area=g.area.reshape(g.shape),dx=g.dx,dy=g.dy,mask=m,initial=v,final=f)
    for dt in (120.,30.,7.5,1.875):
        name=s+'-hybrid-'+str(dt)
        try:
            h=Hybrid(g,[m],v);q=h.evolve(3600.,dt,mask=m)
        except ValueError as ex:
            out['cases'][name]=dict(**info,rejected=str(ex));flush();print(name,'REJECT',ex,flush=True)
            if dt==1.875:(HERE/(s+'-hybrid.npz')).unlink(missing_ok=True)
        else:
            f=save(name,q,info)
            if dt==1.875:np.savez_compressed(HERE/(s+'-hybrid.npz'),final=f)
    # Subthreshold and exact saddle test on reduced pool; no water crosses.
    c=Curve(g.z[m.ravel()],g.area[m.ravel()])
    for frac in (.1,1.):
        H=c.level(cap*frac);v2=np.where(m,np.maximum(0,H-g.z.reshape(g.shape))*g.area.reshape(g.shape),0.)
        name=s+'-hybrid-sub-'+str(frac);info2={'input_volume_m3':float(v2.sum()),'first_sill_m':saddle,'conditional_stage_m':H+g.z0,'bounds':b}
        try:q=Hybrid(g,[m],v2).evolve(3600.,120.,mask=m)
        except ValueError as ex:out['cases'][name]=dict(**info2,rejected=str(ex));flush();print(name,'REJECT',ex,flush=True)
        else:save(name,q,info2)
out['process_peak_rss_mib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024;flush();print('complete',len(out['cases']))
