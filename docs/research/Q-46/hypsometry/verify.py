"""Independent label/DSU oracle for periodic longitude and spherical geometry."""
import numpy as np,math,json
from scipy.ndimage import label
from model import load,pieces,at,inverse,connected,LO,STEP,R,W,H
from pathlib import Path
def oracle(z,a,level,diag):
    depth=np.maximum(0,level-(LO+STEP*z.astype(float)))
    field=depth>0
    structure=np.ones((3,3),int) if diag else np.array([[0,1,0],[1,1,1],[0,1,0]])
    lab,n=label(field,structure=structure);parent=list(range(n+1))
    def root(x):
        while parent[x]!=x:x=parent[x]
        return x
    for i in range(len(a)):
        if not lab[i,0]:continue
        for j in (range(max(0,i-1),min(len(a),i+2)) if diag else [i]):
            if lab[j,-1]:parent[root(lab[j,-1])]=root(lab[i,0])
    result={}
    for i,j in zip(*np.where(field)):
        k=root(lab[i,j]);p=result.get(k,(0.,0.,0))
        result[k]=(p[0]+a[i]*depth[i,j],p[1]+a[i],p[2]+1)
    return sorted(result.values(),reverse=True)
rng=np.random.default_rng(20261230);checks=0;worst=0.
for k in range(160):
    z=rng.integers(0,8,(9,13));area=rng.uniform(1,5,9);L=LO+STEP*(k%8+.2)
    for diag in (False,True):
        v=connected(z,area,L,diag);o=oracle(z,area,L,diag);assert len(v)==len(o)
        if v:
            assert np.array_equal(np.array(v)[:,2],np.array(o)[:,2])
            err=np.max(abs(np.array(v)-np.array(o))/np.maximum(1,abs(np.array(o))))
            assert err<1e-12;worst=max(worst,float(err))
        checks+=1
raw,z,area=load();e,a=pieces(z,area);A=4*np.pi*R**2
res=json.loads((Path(__file__).parent/'results.json').read_text())
for row in res['hypothetical']:
 L=row['levelM'];V=row['waterVolumeM3']
 expected=float(np.sum(np.maximum(0,L-(LO+STEP*z.astype(float)))*area[:,None]))
 assert abs(expected-V)/V<1e-7
 for diag,k in [(False,'adjacency4'),(True,'adjacency8')]:
    v=oracle(z,area,L,diag)
    assert len(v)==row[k]['count'] and abs(v[0][0]/V-row[k]['largestVolumeFraction'])<1e-10
    checks+=1
out=dict(seed=20261230,checks=checks,worstRandomRelative=worst,scope='independent connected components, periodic longitude, no artificial pole connection')
print(json.dumps(out,indent=2))
