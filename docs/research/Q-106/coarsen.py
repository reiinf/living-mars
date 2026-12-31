"""Strict reverse remap experiment. Only 2x2 uniform dormant base cells.
Conservative snapshot storage does not prove unchanged future active routing.
"""
from pathlib import Path
import math,json
import numpy as np
from cache import m,qrun,Q100
EXT=('W','L','I','V','E','C','Vg','Md');INT=('T','h')
def bits(a):
    return np.asarray(a,dtype='<f8').tobytes()
def equal(a):
    # Signed-zero distinction: no tolerance, rounding, or average accepted.
    a=np.asarray(a,dtype='<f8').reshape(-1)
    return bool(len(a) and all(bits(x)==bits(a[0]) for x in a))
def proposals(mesh,ext,ints,source_ij):
    if set(ext)!=set(EXT) or set(ints)!=set(INT):raise ValueError('fields')
    n=len(mesh.area);allf={**ext,**ints}
    if any(np.asarray(v).shape!=(n,) or not np.all(np.isfinite(v)) for v in allf.values()):raise ValueError('shape or finite')
    if any(np.any(ext[k]<0)for k in ('W','L','I','V','Vg','Md')) or np.any(ext['C']<=0) or np.max(abs(ext['W']-ext['L']-ext['I']-ext['V']))>1e-9:raise ValueError('stocks')
    ny,nx=mesh.base_shape;source=int(mesh.mapping[source_ij]);adj=[set()for _ in range(n)]
    for a,b,*_ in mesh.edges:adj[a].add(b);adj[b].add(a)
    report=dict(complete_groups=0,uniform_groups=0,dormant_accepted=0,nonuniform_groups=0,rejected_active_or_source=0)
    groups=[]
    for y in range(0,ny-1,2):
        for x in range(0,nx-1,2):
            if x<mesh.split<x+2:continue
            ids=mesh.mapping[y:y+2,x:x+2].ravel()
            if len(set(ids))!=4 or any((mesh.rect[j,1]-mesh.rect[j,0])*(mesh.rect[j,3]-mesh.rect[j,2])!=1 for j in ids):continue
            report['complete_groups']+=1
            if not all(equal(v[ids])for v in (*allf.values(),mesh.area,mesh.z)):
                report['nonuniform_groups']+=1;continue
            report['uniform_groups']+=1
            nb=set(ids).union(*(adj[j] for j in ids))
            # Deliberately stronger than merely zero liquid: no condensate in
            # tile or native-neighbor halo and source outside this halo.
            if source in nb or any(ext['L'][j]!=0 or ext['I'][j]!=0 for j in nb):
                report['rejected_active_or_source']+=1;continue
            groups.append(((x,x+2,y,y+2),tuple(map(int,ids))))
            report['dormant_accepted']+=1
    return groups,report

def merge(mesh,ext,ints,source_ij):
    groups,report=proposals(mesh,ext,ints,source_ij)
    if not groups:return mesh,ext,ints,report
    old_source=int(mesh.mapping[source_ij])
    removed={j for _,ids in groups for j in ids}
    rect=[tuple(map(int,r))for j,r in enumerate(mesh.rect)if j not in removed]+[r for r,_ in groups]
    new=m.Mesh(mesh.base_z,mesh.dx,mesh.dy,np.array(rect,np.int64),mesh.split,mesh.cut)
    out={k:np.empty(len(new.area),float)for k in EXT};ins={k:np.empty(len(new.area),float)for k in INT}
    parent=np.empty(len(mesh.area),np.int64)
    for i,(x0,x1,y0,y1) in enumerate(new.rect):
        old=np.unique(mesh.mapping[y0:y1,x0:x1]);parent[old]=i
        if len(old)==1:
            j=old[0]
            if bits(new.area[i])!=bits(mesh.area[j])or bits(new.z[i])!=bits(mesh.z[j]):raise ValueError('unchanged datum')
            for k in EXT:out[k][i]=ext[k][j]
            for k in INT:ins[k][i]=ints[k][j]
        else:
            assert len(old)==4
            j=old[0]
            if bits(new.area[i])!=bits(mesh.area[j]*4)or bits(new.z[i])!=bits(mesh.z[j]):raise ValueError('exact parent geometry not representable')
            for k in EXT:
                out[k][i]=ext[k][j]*4
                if not math.isfinite(out[k][i]) or bits(out[k][i]*.25)!=bits(ext[k][j]):raise ValueError('inexact reverse scaling')
            for k in INT:ins[k][i]=ints[k][j]
    back,bints,errs,parents=m.remap(new,mesh,out,ins)
    for k in EXT:
        assert bits(back[k])==bits(ext[k]),('round trip',k)
    for k in INT:assert bits(bints[k])==bits(ints[k]),('round trip',k)
    assert np.array_equal(parent,parents) and parent[old_source]==new.mapping[source_ij]
    assert mesh.interface_width==new.interface_width
    report.update(old_cells=len(mesh.area),new_cells=len(new.area),old_faces=len(mesh.edges),new_faces=len(new.edges),source_old=old_source,source_new=int(new.mapping[source_ij]),remap_error=errs)
    return new,out,ins,report

def archive_check():
    D=json.loads((Q100/'results.json').read_text())['cases'];raw=np.load(Q100/'remap-reference.npz')
    out=[]
    for name,v in D.items():
        for i,event in enumerate(v['regrids']):
            original,*_=qrun.setup(v['dx'],v['factor'],v['cut'],v['mode'])
            for stage in ('old','new'):
                rect=np.array(event[stage+'_rect'],np.int64);mesh=m.Mesh(original.base_z,original.dx,original.dy,rect,original.split,original.cut)
                ext={k:raw[f'{name}_{i}_{stage}_{k}']for k in EXT};ins={k:raw[f'{name}_{i}_{stage}_{k}']for k in INT}
                new,e,t,report=merge(mesh,ext,ins,tuple(v['source_ij']))
                out.append(dict(case=name,event=i,time=event['t'],stage=stage,cells=len(mesh.area),**report))
    return out

def controlled():
    # 8x4 actual Q100 native graph; flat left, differing right beds. Only
    # identical 2x2 dormant children accepted. Two isolated phase variants;
    # zero heat means finite source cannot release, so future front inactive.
    ny,nx=4,8;dx,dy=.17,.23;z=np.zeros((ny,nx));z[:,4:]=np.arange(4)[None,:]*.011+.1
    mesh=m.Mesh.initial(z,dx,dy,1,4,False);N=len(mesh.area);ij=(1,6)
    src=m.b.Ice(int(mesh.mapping[ij]),1.4,.15,.6,100.,270.,.01);T=np.where(mesh.left,260.,280.);C=mesh.area*np.where(mesh.left,5000.,1000.)
    results=[];arrays={}
    for mode in ('thermal','air'):
        Vg=mesh.area*8 if mode=='air' else np.zeros(N)
        rh=np.where(mesh.left,.7,.1) if mode=='air'else np.zeros(N)
        o=m.simulate(mesh,src,ij,[],0.,9.,3.,.31,T,C,0.,0.,volume=Vg,RH=rh,adaptive=False,adapt_dt=3.)
        f=o['fields'];ext={k:f[k]for k in EXT};ints={'T':f['T'],'h':np.zeros(N)}
        new,e,t,report=merge(mesh,ext,ints,ij)
        assert report['dormant_accepted']>0 and report['new_faces']<report['old_faces']
        from dataclasses import replace
        src2=replace(src,cell=int(new.mapping[ij]))
        # Reproduce identical initial intensive gas stock (same P and RH).
        T2=new.uniform(T[mesh.mapping]);rh2=new.uniform(rh[mesh.mapping]);C2=new.agg(C[mesh.mapping]);Vg2=new.agg(Vg[mesh.mapping])
        r=m.simulate(new,src2,ij,[],0.,9.,3.,.31,T2,C2,0.,0.,volume=Vg2,RH=rh2,adaptive=False,adapt_dt=3.)
        fine=o['fields'];coarse=r['fields'];difference={}
        for k in EXT:
            expanded=new.expand(coarse[k]);difference[k]=float(np.max(abs(expanded-fine[k][mesh.mapping])))
            assert bits(expanded)==bits(fine[k][mesh.mapping]),k
        assert bits(coarse['T'][new.mapping])==bits(fine['T'][mesh.mapping])
        assert r['rows'][-1]['cross_water_signed']==o['rows'][-1]['cross_water_signed']==0.
        assert r['face_visits']<o['face_visits']
        assert r['phase_calls']<o['phase_calls']
        results.append(dict(mode=mode,report=report,field_max_difference=difference,fine_face_visits=o['face_visits'],merged_face_visits=r['face_visits'],fine_phase_calls=o['phase_calls'],merged_phase_calls=r['phase_calls'],fine_rows=o['rows'],merged_rows=r['rows'],fine_max_error=o['max_error'],merged_max_error=r['max_error']))
        arrays.update({mode+'_fine_'+k:v for k,v in fine.items()});arrays.update({mode+'_merged_'+k:v for k,v in coarse.items()})
        arrays[mode+'_fine_mapping']=mesh.mapping;arrays[mode+'_merged_mapping']=new.mapping
        # Held-out strict gate: a single nextafter in a temperature defeats
        # the eligible exact group even if its tolerance difference is tiny.
        g,_=proposals(mesh,ext,ints,ij);u=g[0][1][0];delta={k:v.copy()for k,v in ints.items()};delta['T'][u]=np.nextafter(delta['T'][u],np.inf)
        g2,rr=proposals(mesh,ext,delta,ij);assert len(g2)==len(g)-1
    return results,arrays
if __name__=='__main__':
    a=archive_check();b,c=controlled()
    totals={k:sum(r[k]for r in a)for k in ('complete_groups','uniform_groups','dormant_accepted','nonuniform_groups','rejected_active_or_source')}
    np.savez_compressed('coarsen-reference.npz',**c)
    Path('coarsen.json').write_text(json.dumps(dict(actual_snapshots=a,actual_totals=totals,controlled=b),sort_keys=True,separators=(',',':'),allow_nan=False)+'\n')
    print(totals,[(r['mode'],r['report'],r['fine_face_visits'],r['merged_face_visits'],r['fine_phase_calls'],r['merged_phase_calls'])for r in b])
