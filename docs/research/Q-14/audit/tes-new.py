#!/usr/bin/env python3
"""Independent same-season TES rows from MY24 and MY27, using pinned Q13 decoder.
No duplication of the old source archive or training data."""
from pathlib import Path
import argparse, gzip, hashlib, importlib.util, io, json, math, os, struct, tarfile
H=Path(__file__).resolve().parent
candidates=[Path(os.environ['MARS_ROOT'])/'docs/research/Q-13/audit/tes-sw.py'] if 'MARS_ROOT' in os.environ else []
candidates += [H.parent/'Q-13/audit/tes-sw.py',H.parent/'mars-live-method/docs/research/Q-13/audit/tes-sw.py',H.parent/'mars-q13-audit/tes-sw.py']
# Standard portable Q14/audit -> research/Q13.
candidates.insert(0,H.parent.parent/'Q-13/audit/tes-sw.py')
Q=next(p for p in candidates if p.is_file())
SHA='f4f265071f989f77840b13726e90f88afa9d1e5579113653c847401bed7b6ee7'
sha=lambda x: hashlib.sha256(x).hexdigest()
assert sha(Q.read_bytes())==SHA
spec=importlib.util.spec_from_file_location('q13_decoder',Q);q=importlib.util.module_from_spec(spec);spec.loader.exec_module(q)
PINNED={1384:('2004-06-08','cf7ef6bd82b924cb598668d12d488e7b5be9f3d94043fe26588062a716c62ab1','495da1b52196a9a19931492a1616b830f21e095ac1aac4883c214efbfa591a70'),
1106:('1999-05-06','86a5ca3e2368c6eae927d1713f8a4f05d8a67609ac8f98227589e2b5dd062c1d','8b1d0dc5d5081dd9b5ae49765465147a269c820aafde3bf2106f09164eecd86b'),
1144:('1999-10-14','ee0fe1664b4cd17a3bb43ede1e74d2d89e9ab69a03aedbd62f5fec3383f3577f','7663580ca9aa04395e74e5854476f64ed059621b53965b56429c15b42bf9adff'),
1176:('2000-03-08','e78258f2b34f011aae70a11aa2d08b370e053b25af732c95b2e4ae43518ef30a','0f4a9c7104b155a3ab9c7aa757632f9ac9811f31355b7a2f8822855eb2492d20')}
MYS={1384:27,1106:24,1144:24,1176:24}
q.FILES=PINNED
def extract(work,fetch):
    files={};index={}
    for v,(target,gh,bh) in PINNED.items():
        g,gu=q.getfile(work,v,'geo',gh,fetch);b,bu=q.getfile(work,v,'bol',bh,fetch)
        gl,G,gm=q.label(g,43);bl,B,bm=q.label(b,30)
        out,counts=q.choose(v,G,B)
        files[f'geo{v}.label']=gl;files[f'bol{v}.label']=bl
        files[f'pairs{v}.bin']=b''.join(struct.pack('>II',i,j)+g+b for i,j,g,b in out)
        index[str(v)]={'targetDate':target,'group':'newHoldout','my':MYS[v],
            'geo':{'url':gu,'sha256':gh,'bytes':len(g),'label':gm},
            'bol':{'url':bu,'sha256':bh,'bytes':len(b),'label':bm},'counts':counts}
    files['index.json']=json.dumps(index,indent=2).encode()+b'\n'
    # Actual source schemas already pinned in Q13, same V2.0 label format.
    raw=io.BytesIO()
    with gzip.GzipFile(fileobj=raw,mode='wb',mtime=0,filename='') as z:
        with tarfile.open(fileobj=z,mode='w') as t:
            for n,x in sorted(files.items()):
                ti=tarfile.TarInfo(n);ti.size=len(x);ti.mtime=0;ti.mode=0o644;t.addfile(ti,io.BytesIO(x))
    return raw.getvalue()
def relative_phi(i,e,phase):
    R=math.pi/180;a=i*R;b=e*R;p=phase*R
    denom=math.sin(a)*math.sin(b)
    if denom<1e-8:return None,abs(phase-i)<=.03
    cos=(math.cos(p)-math.cos(a)*math.cos(b))/denom
    phi=math.degrees(math.acos(max(-1,min(1,cos))))
    # PDS angles quantized .01°: validate reconstructed phase, not arbitrary clamp.
    recon=math.degrees(math.acos(max(-1,min(1,math.cos(a)*math.cos(b)+denom*math.cos(phi*R)))))
    return phi,abs(recon-phase)<=.03
def read(path):
    out=q.reduce(path)
    out['decoderSHA256']=SHA
    for z in out['rows']:
        z['my']=MYS[z['v']];z['eastLon']=((180-z['lon'])%360)-180
        z['muView']=math.cos(math.radians(z['emission']))
        z['relativeAzimuthDeg'],z['angularClosure']=relative_phi(z['incidence'],z['emission'],z['phase'])
    for v,p in out['products'].items():
        z=[r for r in out['rows'] if r['v']==int(v)]
        p['angularClosure']={'rows':len(z),'unresolvedAzimuth':sum(r['relativeAzimuthDeg'] is None for r in z),'inconsistentGeometry':sum(not r['angularClosure'] for r in z)}
    return out
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--extract',action='store_true');a.add_argument('--fetch',action='store_true');a.add_argument('--summary',action='store_true');a.add_argument('--archive',type=Path,default=H/'tes-new-rows.tar.gz');a.add_argument('--work',type=Path,default=H/'working');p=a.parse_args()
    if p.extract:p.archive.write_bytes(extract(p.work,p.fetch))
    out=read(p.archive)
    if p.summary:out.pop('rows')
    print(json.dumps(out,indent=2))

