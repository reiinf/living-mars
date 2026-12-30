"""Reproduce synthetic controls and existing Q46 water packet geometry, Q48 only."""
import numpy as np, math, sys, json, hashlib, importlib.util
from pathlib import Path
from scipy.optimize import brentq
from model import *
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[3];Q46=HERE.parents[1]/'Q-46/watershed';MESA=Path('/tmp/q48-mesa')
spec=importlib.util.spec_from_file_location('q46_geo',Q46/'model.py');geo=importlib.util.module_from_spec(spec);sys.modules[spec.name]=geo;spec.loader.exec_module(geo)
source=json.loads((Q46/'results.json').read_text());manifest=json.loads((ROOT/'assets/regional-atlas/manifest.json').read_text());snapshot=json.loads((HERE.parents[1]/'Q-44/context/snapshot.json').read_text());book={r['siteId']:r for r in snapshot['rows']}
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
OUT=HERE/'results.json';out={'source_q46_results_sha256':sha(Q46/'results.json'),'source_snapshot_sha256':sha(HERE.parents[1]/'Q-44/context/snapshot.json'),'snapshot_utc':snapshot['utc'],'cases':{},'sources':{}}
def flush():
    tmp=OUT.with_suffix('.tmp');tmp.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n');tmp.replace(OUT)
def record(name,result,extra=None):
    arrays={k:result.pop(k) for k in ('final','infiltration','evaporation')}
    fin=arrays['final'];arrsum=float(fin.sum());ref=max(1.,result['initial_volume_m3']);assert result['max_abs_volume_residual_m3']<1e-9*ref
    out['cases'][name]=dict(**result,**(extra or {}),final_nonzero=np.argwhere(fin>0).tolist() if fin.size<=20 else None,final_volumes=fin.tolist() if fin.size<=20 else None,state_sha256=hashlib.sha256(np.asarray(fin,dtype='<f8').tobytes()).hexdigest())
    flush();print(name,'sec',round(result['seconds'],3),'res',result['max_abs_volume_residual_m3'],'end',result['rows'][-1],flush=True)
    return arrays
def initial(g,i,vol):
    v=np.zeros(g.shape);v.ravel()[i]=vol;return v

# A 1-D cascade with three real geometric sills in a synthetic oracle profile (m).
z=np.array([[5.,0.,.2,.05,.4,.10,.6,0.,5.]])
g=Grid.rectangular(z,10.,10.);p=Friction()
for k,V in [('dry',0.),('subthreshold',15.),('first',55.),('cascade',160.)]:
    v=initial(g,1,V)
    for dt in ([10.,5.,2.5] if k in ('first','cascade') else [10.]):
        a=evolve(g,v,p,900.,dt,record=6)
        record('synthetic-'+k+'-'+str(dt),a,{'bed_m':z.tolist(),'cell_area_m2':100.,'source_cell':1,'first_sill_m':.2,'second_sill_m':.4,'third_sill_m':.6})
# True horizontal equal free surface, asymmetric bed; exact lake-at-rest.
z=np.array([[0.,.1,.2,.3]])
g=Grid.rectangular(z,10.,10.);v=(.5-z)*100
record('synthetic-lake-at-rest',evolve(g,v,p,600.,20.),{'bed_m':z.tolist(),'initial':v.tolist()})
# A single uniform film on flat two-cell area; used by independent continuous ODE.
g=Grid.rectangular(np.array([[0.,0.]]),1.,1.)
for dt in (20.,10.,5.,2.5):
    record('two_cell-'+str(dt),evolve(g,np.array([[.01,0.]]),p,100.,dt))
# Explicit finite sink capacities on one contact patch (not a spatial soil model).
g=Grid.rectangular(np.array([[0.,.5]]),10.,10.);v=np.array([[1.,0.]])
ia=np.array([[1.,0.]]);ic=np.array([[.2,0.]]);ec=np.array([[.1,0.]])
for rate in (0.,8e-6,.001968):
    record('synthetic-sink-'+str(rate),evolve(g,v,p,36000.,600.,infiltration_area=ia,infiltration_capacity=ic,infiltration_rate=rate,evaporation_area=ia,evaporation_capacity=ec,evaporation_rate=1e-5),{'infiltration_rate_m_s':rate,'infiltration_contact_m2':1.,'finite_infiltration_capacity_m3':.2,'finite_evap_capacity_m3':.1,'evaporation_prescribed_m_s':1e-5})
record('synthetic-immobile',evolve(g,v,p,3600.,60.,mobile=False,infiltration_area=ia,infiltration_rate=.001968,infiltration_capacity=ic))

# Spherical geographic cell geometry from Q46.
def bounds_subset(b,shape,ys,xs,h,w):
    dy=(b['north']-b['south'])/shape[0];dx=(b['east']-b['west'])/shape[1]
    return dict(north=b['north']-ys*dy,south=b['north']-(ys+h)*dy,west=b['west']+xs*dx,east=b['west']+(xs+w)*dx)
def subset(z,b,y0,y1,x0,x1):
    b1=bounds_subset(b,z.shape,y0,x0,y1-y0,x1-x0);zz=z[y0:y1,x0:x1];lat,dy,dx0,area=geo.geom(zz.shape,b1)
    return Grid(zz,area,dx0*np.cos(np.radians(lat)),dy),b1

def center_cases(name,site,z,b):
    # A finite model stock of one hypothetical m² at the study center. Never scaled.
    h,w=z.shape;cy,cx=h//2,w//2;rr=16;y0,y1,x0,x1=cy-rr,cy+rr+1,cx-rr,cx+rr+1
    g,b1=subset(z,b,y0,y1,x0,x1);ci=rr*g.shape[1]+rr;vol=book[site]['liquidOutsidePoreBookKgM2']/1000.;T=book[site]['groundTempC']
    v=initial(g,ci,vol)
    extra={'dataset':name,'bounds':b1,'original_source_cell':[cy,cx],'source_area_hypothesis_m2':1.,'source_temperature_C':T,'book_outside_pores_kg':vol*1000.,'Q46_center_raw_static':source[name]['center_raw'],'Q46_center_filled_static':source[name]['center_filled'],'source_cell_resolution_m':[g.dx[rr],g.dy],'source_cell_area_m2':g.area[ci],'conditional_equivalent_initial_depth_m':float(v.ravel()[ci]/g.area[ci]),'dry_boundary':'closed crop; edge stock is diagnostic'}
    for d in (1800.,900.):
        a=evolve(g,v,p,88775.,d,mobile=T>=0,record=5)
        record(name+'-1m2-'+str(d),a,extra)
    if vol>0:
        ia=np.zeros(g.shape);ia.ravel()[ci]=1.;ic=ia*vol*.5
        a=evolve(g,v,p,88775.,900.,mobile=True,infiltration_area=ia,infiltration_capacity=ic,infiltration_rate=8e-6,record=5)
        record(name+'-1m2-finite-sink',a,dict(**extra,infiltration_rate_m_s=8e-6,receiving_capacity_m3=vol*.5,explicit_contact_area_m2=1.))

def reservoir(name,site,z,b):
    # Actual Q46 largest basin. A strictly conditional prefilled finite test
    # (not current Mars); use ≤ Q46's 2×capacity input and reserve rest separately.
    _,a=geo.analyze(z,np.isfinite(z),b);meta=source[name]['largest_local_basin'];iy,ix=meta['cell'];rid=iy*z.shape[1]+ix;cap=float(meta['capacity_m3']);saddle=meta['first_saddle_m']
    basin=a['root']==rid;zz=z[basin];aa=a['area'][basin];base=float(z[iy,ix]);off=zz-base
    # Subset includes entire basin and 4-cell halo; closed crop, no claim outside.
    by,bx=np.where(basin);pad=6;y0,y1=max(0,int(by.min())-pad),min(z.shape[0],int(by.max())+pad+1);x0,x1=max(0,int(bx.min())-pad),min(z.shape[1],int(bx.max())+pad+1)
    g,b1=subset(z,b,y0,y1,x0,x1);m=basin[y0:y1,x0:x1];sub=z[y0:y1,x0:x1];areas=g.area.reshape(g.shape)
    # Minimum cardinal saddle across the Q46 D8 label, not a diagonal spill.
    card=[]
    for y,x in zip(by,bx):
        for dy,dx in ((1,0),(-1,0),(0,1),(0,-1)):
            yy,xx=y+dy,x+dx
            if 0<=yy<z.shape[0] and 0<=xx<z.shape[1] and not basin[yy,xx]:card.append(max(float(z[y,x]),float(z[yy,xx])))
    cardinal=min(card)
    def volume(level):return float(np.sum(aa*np.maximum(0,level-off)))
    for frac in (.1,1.,1.01):
        V=cap*frac;level=brentq(lambda x:volume(x)-V,0.,max(saddle-base,1.)*3+100,xtol=1e-11)
        v=np.where(m,areas*np.maximum(0,level-(sub-base)),0.)
        extra={'dataset':name,'Q46_capacity_m3':cap,'Q46_D8_first_saddle_m':saddle,'cardinal_first_saddle_m':cardinal,'conditional_preloaded_basin_m3':float(v.sum()),'unused_part_of_2capacity_packet_m3':2*cap-float(v.sum()),'initial_stage_m':base+level,'basin_minimum_m':base,'initial_wet_raster_cells':int(np.count_nonzero(v)),'bounds':b1,'grid_shape':list(g.shape),'scenario':'prefilled finite Q46 geometric packet, NOT actual IX reservoir'}
        for d in ([120.,60.,30.,15.,7.5] if frac==1.01 else [120.]):
            a1=evolve(g,v,p,3600.,d,record=6,mask=m)
            record(name+'-prefill-'+str(frac)+'-'+str(d),a1,extra)
        if frac==1.01:
            for n in (.02725,.109):
                a1=evolve(g,v,Friction(n=n),3600.,120.,record=6,mask=m)
                record(name+'-prefill-'+str(frac)+'-roughness-'+str(n),a1,dict(**extra,Manning_n_s_m_neg_one_third=n))

for s in manifest['sites']:
    site=s['id'];name=site+'-mola-512';fp=ROOT/'assets/regional-atlas'/f'{site}-mola.bin';checksum=sha(fp);assert checksum==s['files'][fp.name]['sha256']
    z=np.fromfile(fp,'<i2').reshape(512,512).astype(float);b=s['bounds'];out['sources'][name]={'sha256':checksum,'dataset':source[name]['source']}
    center_cases(name,site,z,b)
for site in ('valles','hellas'):
    name=site+'-mesa-512';meta=source[name];fpaths={k:MESA/f'{site}-{k}.bin' for k in ('dem','mask','p90')}
    checksums={k:sha(p) for k,p in fpaths.items()};assert checksums==meta['source']['fileSHA256']
    z0=np.fromfile(fpaths['dem'],'<f4').reshape(2048,2048).astype(float);mask=np.fromfile(fpaths['mask'],'u1').reshape(z0.shape);p90=np.fromfile(fpaths['p90'],'<f4').reshape(z0.shape)
    assert np.all((mask==0)&np.isfinite(z0)&(z0>-9000)&(z0<22000)&np.isfinite(p90)&(p90>=0))
    z=z0.reshape(512,4,512,4).mean(axis=(1,3));del z0,mask,p90
    b=meta['bounds'];out['sources'][name]={'sha256':checksums,'dataset':meta['source']}
    center_cases(name,site,z,b);reservoir(name,site,z,b)
print('complete',len(out['cases']))
