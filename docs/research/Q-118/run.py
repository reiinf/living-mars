"""Actual full Q108 trajectories, per-stage parity, triplicate timing and exact snapshot packing."""
import accelerated as opt
from pathlib import Path
import numpy as np
import hashlib,json,time,statistics,zlib,cProfile,pstats,io,contextlib
m=opt.m;x=opt.x;HERE=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
CONFIGS=[
 ('rest320',2,'rest',3600.,100.),
 ('source_off',2,'contrast_source_off',3600.,100.),
 ('source_off1280',3,'contrast_source_off',3600.,50.),
 ('wet320',2,'contrast',3600.,100.),
 ('wet1280',3,'contrast',3600.,50.),
 ('cold_cloud',2,'cold_cloud',1800.,100.)
]
def hash_fields(fields):
    h=hashlib.sha256()
    for k in sorted(fields):
        v=np.asarray(fields[k]);h.update(k.encode()+b'\0'+str(v.dtype).encode()+b'\0'+str(v.shape).encode()+b'\0'+np.ascontiguousarray(v).tobytes())
    return h.hexdigest()
def snapshot(q,a,mesh,omega=m.OMEGA):
    return x.snapshot(q,a,mesh,omega)
def stage_fields(k,dt,previous,after,d):
    cells={'stage':k,'dt':dt,**{'pre_'+v:a for v,a in previous.items()},**{'post_'+v:a for v,a in after.items()}}
    flux={v:d[v]for v in ('F','FE','Fspecies','FJP','FJA','St','Si','work','phi','phase_delta','rawstock','rawconst','iterations','forces')}
    return cells,{'stage':k,'dt':dt,**flux}
def bits_equal(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return a.dtype==b.dtype and a.shape==b.shape and a.tobytes()==b.tobytes()
def check_archive(name,q0,q1,stages):
    path=opt.Q108/(name+'-cells.npz')
    if not path.exists():return None
    with np.load(path)as a:
        for v,f in q0.items():assert bits_equal(np.asarray(f,dtype='<f8'),a['initial_'+v]),(name,'initial',v)
        for v,f in q1.items():assert bits_equal(np.asarray(f,dtype='<f8'),a['final_'+v]),(name,'final',v)
    hashes={path.name:sha(path.read_bytes())}
    for i,(cs,fs) in enumerate(stages):
        for suffix,fields in [('cells',cs),('flux',fs)]:
            p=opt.Q108/f'{name}-stage{i}-{suffix}.npz'
            with np.load(p)as a:
                for k,v in fields.items():assert bits_equal(np.asarray(v,dtype='<f8'),a[k]),(name,'sample',i,k)
            hashes[p.name]=sha(p.read_bytes())
    return hashes

def trajectory(initial,seconds,dt,*,digest=False,profile=False):
    q,z,mesh,p0,bank,ground,*_=initial;q=q.copy()
    pr=cProfile.Profile() if profile else None
    start=time.process_time();wall=time.perf_counter();q,a=m.geometry(q,z,p0);physical_cpu=0.;geom_cpu=time.process_time()-start
    g0=snapshot(q,a,mesh) if digest else None
    t=0.;n=int(np.ceil(seconds/dt));selected={0,n//2,n-1};stages=[];hashes=[];res={}
    if pr:pr.enable()
    for k in range(n):
        h=min(seconds-t,dt);assert h>0
        pre=snapshot(q,a,mesh) if digest and k in selected else None
        now=time.process_time();q,d=m.step(q,z,mesh,h,p0=p0);physical_cpu+=time.process_time()-now
        now=time.process_time();q,a=m.geometry(q,z,p0);geom_cpu+=time.process_time()-now
        t+=h
        if digest:
            hashes.append(dict(q=hash_fields({'q':q}),geometry=hash_fields(a),ledger=hash_fields(d)))
            if k in selected:stages.append(stage_fields(k,h,pre,snapshot(q,a,mesh),d))
            for v in ('supersatPa','cloudSaturationRelative','local_E','local_J','work_product','species_representation','local_dry','acoustic'):
                res[v]=max(res.get(v,0.),d[v])
    if pr:pr.disable()
    measurement=dict(total_cpu_s=time.process_time()-start,step_cpu_s=physical_cpu,geometry_cpu_s=geom_cpu,wall_s=time.perf_counter()-wall)
    assert t==seconds
    end=snapshot(q,a,mesh)
    info=dict(final_sha=hash_fields(end),measurement=measurement,stage_hashes=hashes,stages=stages,initial=g0,final=end,max_local_residual=res)
    if pr:
        stats=pstats.Stats(pr);target={'equilibrium','fast_equilibrium','vapour_offset','offset','geometry','fast_geometry','step','fast_step','project_layer','candidate','sat_v','phase_enthalpy','logp','derivatives','_T','replace','transport','accumulate'}
        aggregates={}
        for (f,l,name),(cc,nc,tt,ct,_) in stats.stats.items():
            if name in target:
                v=aggregates.setdefault(name,dict(calls=0,self_s=0.,inclusive_s=0.));v['calls']+=nc;v['self_s']+=tt;v['inclusive_s']+=ct
        info['profile']=dict(total_calls=stats.total_calls,wall_profile_s=stats.total_tt,functions=aggregates)
    return info

def packet(q,a):
    # Exact display-field extraction, not interpolation or a renderer.
    species=m.constituent(q);speed=np.linalg.norm(a['u'],axis=2)
    return np.ascontiguousarray(np.column_stack((a['T'],a['Pi'],a['h'],species[:,:,1:].sum(axis=(1,2)),species[:,:,2:].sum(axis=(1,2)),speed)),dtype='<f8')
def snapshot_cost(q,a,mesh):
    timings=[];compress=[];decompress=[]
    for _ in range(128):
        st=time.perf_counter_ns();p=packet(q,a);raw=p.tobytes();timings.append(time.perf_counter_ns()-st)
        st=time.perf_counter_ns();z=zlib.compress(raw,1);compress.append(time.perf_counter_ns()-st)
        st=time.perf_counter_ns();r=zlib.decompress(z);decompress.append(time.perf_counter_ns()-st)
        assert r==raw
    return dict(raw_bytes=len(raw),zlib1_bytes=len(z),snapshot_sha=sha(raw),shape=p.shape,field_names=['Tl_K','Tu_K','Pi_Pa','h_m','column_water_kg_m2','column_condensate_kg_m2','wind_lower_m_s','wind_upper_m_s'],repeats=128,pack_ns=timings,compress_ns=compress,decompress_ns=decompress,static_xyz_bytes=mesh.xyz.nbytes,static_area_bytes=mesh.area.nbytes),p

def archive(name,initial,fields,stages,packet):
    q,z,mesh,p0,bank,ground,*_=initial
    f={} 
    for k,v in fields.items():f.update({k+'_'+i:a for i,a in v.items()})
    f.update(area=mesh.area,xyz=mesh.xyz,z=z,bank=bank,ground=ground,edge_left=mesh.l,edge_right=mesh.r,packet=packet)
    out=[x.write_npz(HERE/(name+'-cells.npz'),f)]
    for i,(cs,fs) in enumerate(stages):
        # Full exact 3-stage comparison against existing Q108 archive remains;
        # save only representative middle raw stage for those archived cases.
        # New dry1280 case has no upstream archive, so retain all three.
        if name!='source_off1280' and i!=1:continue
        out.append(x.write_npz(HERE/(name+f'-stage{i}-cells.npz'),cs));out.append(x.write_npz(HERE/(name+f'-stage{i}-flux.npz'),fs))
    return out

def main():
    report={'sourceSHA':opt.EXPECTED,'cases':{},'environment':{'numpy':np.__version__,'threadSetting':'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1','scope':'Python actual Q108, no browser/phone, radiation/vertical/surface off'}}
    for name,level,scenario,sec,dt in CONFIGS:
        initial=x.init(level=level,scenario=scenario);p0=initial[3];mesh=initial[2]
        baseline=trajectory(initial,sec,dt,digest=True)
        with opt.exact_session(p0,probe=True) as counts:candidate=trajectory(initial,sec,dt,digest=True)
        assert candidate['stage_hashes']==baseline['stage_hashes'] and candidate['final_sha']==baseline['final_sha'],name
        for k in ('initial','final'):
            for f,v in baseline[k].items():assert bits_equal(v,candidate[k][f]),(name,k,f)
        for (bcs,bfs),(ccs,cfs) in zip(baseline['stages'],candidate['stages']):
            for u,v in ((bcs,ccs),(bfs,cfs)):
                for k in u:assert bits_equal(u[k],v[k]),(name,k)
        oldhash=check_archive(name,baseline['initial'],baseline['final'],baseline['stages'])
        # Paired timings do not hash, serialize, profile or save any stage.
        measured={'baseline':[],'candidate':[]}
        for rep in range(3):
            methods=['baseline','candidate'] if rep%2==0 else ['candidate','baseline']
            for meth in methods:
                if meth=='candidate':
                    with opt.exact_session(p0):r=trajectory(initial,sec,dt)
                else:r=trajectory(initial,sec,dt)
                assert r['final_sha']==baseline['final_sha']
                measured[meth].append(r['measurement'])
        # Separate 6-stage per-variant profile to show actual call costs.
        profilebase=trajectory(initial,6*dt,dt,profile=True)
        with opt.exact_session(p0):profilefast=trajectory(initial,6*dt,dt,profile=True)
        assert profilebase['final_sha']==profilefast['final_sha']
        final=candidate['final'];q=final['q'];q2,a=m.geometry(q,initial[1],p0)
        assert bits_equal(q,q2)
        pc,pbuf=snapshot_cost(q2,a,mesh)
        files=archive(name,initial,dict(initial=candidate['initial'],final=final),candidate['stages'],pbuf)
        med={k:{f:statistics.median(v[f]for v in vs)for f in ('total_cpu_s','step_cpu_s','geometry_cpu_s','wall_s')}for k,vs in measured.items()}
        ratio=med['candidate']['total_cpu_s']/med['baseline']['total_cpu_s']
        report['cases'][name]=dict(level=level,scenario=scenario,cells=mesh.n,seconds=sec,dt=dt,steps=len(candidate['stage_hashes']),stage_hashes=candidate['stage_hashes'],final_sha=candidate['final_sha'],archive=files,original_Q108_archive=oldhash,probe=counts,measurements=measured,medians=med,total_ratio=ratio,profile={'baseline':profilebase['profile'],'candidate':profilefast['profile']},snapshot=pc,max_local_residual=candidate['max_local_residual'])
        (HERE/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
        print(name,med,ratio,counts,pc['raw_bytes'],pc['zlib1_bytes'],flush=True)
if __name__=='__main__':main()
