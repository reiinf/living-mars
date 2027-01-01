"""Chronological per-band seasonal transitions, exact uncached replay.
No inference from endpoint sign to unobserved timing inside operators."""
import json,numpy as np
from audit import P,q,ext,SCALARS
from retention import read,sha

def run():
    j=json.loads((P/'continue-index.json').read_text())
    old=json.loads((P.parent/'Q-263/transitions.json').read_text())
    prev=None;events={};replay={};counts=0;daily=[];track=np.zeros((q.N,5))
    for c in j['chunks']:
        s,r,route=read(P,c)
        assert prev is None or np.array_equal(prev,s[0]);prev=s[-1].copy();counts+=1
        pre=np.stack((s[:-1,:,9],s[:-1,:,9]+route[:,0,:,1:].sum(2)),axis=1)
        post=pre+route[:,:,:,1:].sum(3)
        assert np.max(abs(post[:,1]-s[1:,:,9]))<1e-9;counts+=s.shape[1]*(s.shape[0]-1)
        for b in range(q.N):
            direct=route[:,:,b,2];snow=route[:,:,b,1]
            for name,mask in [('directLossPositive',(pre[:,:,b]>0)&(direct<0)),('newPositive',(pre[:,:,b]==0)&(post[:,:,b]>0)),('exhaustion',(pre[:,:,b]>0)&(post[:,:,b]==0))]:
                track[b,('directLossPositive','newPositive','exhaustion').index(name)]+=mask.sum()
                k=(name,b)
                if k in events or not np.any(mask):continue
                i,h=map(int,np.argwhere(mask)[0])
                events[k]=dict(kind=name,band=b,latitude=float(q.lat[b]),sol=c['sol'],localStep=i,globalStartingStep=int(r[i,4]),half=h,activeLs=float(q.END[int(r[i,2])]),preKgM2=float(pre[i,h,b]),postKgM2=float(post[i,h,b]),snowKgM2=float(snow[i,h]),directKgM2=float(direct[i,h]))
            mask=(s[:-1,b,9]>0)&(s[1:,b,9]<s[:-1,b,9]);track[b,3]+=mask.sum()
            if ('netNegativeMacro',b) not in events and np.any(mask):
                i=int(np.flatnonzero(mask)[0]);events['netNegativeMacro',b]=dict(kind='netNegativeMacro',band=b,latitude=float(q.lat[b]),sol=c['sol'],localStep=i,globalStartingStep=int(r[i,4]),activeLs=float(q.END[int(r[i,2])]),preKgM2=float(s[i,b,9]),postKgM2=float(s[i+1,b,9]),snowKgM2=float(snow[i].sum()),directKgM2=float(direct[i].sum()))
            delta=float(s[-1,b,9]-s[0,b,9]);track[b,4]+=bool(s[0,b,9]>0 and delta<0)
            if ('netNegativeSol',b) not in events and s[0,b,9]>0 and delta<0:events['netNegativeSol',b]=dict(kind='netNegativeSol',band=b,latitude=float(q.lat[b]),sol=c['sol'],preKgM2=float(s[0,b,9]),postKgM2=float(s[-1,b,9]),snowKgM2=float(snow.sum()),directKgM2=float(direct.sum()))
            counts+=6*len(r)
        daily.append(dict(sol=c['sol'],groundNetKgM2=(s[-1,:,9]-s[0,:,9]).tolist()))
    for event in events.values():
        if 'localStep' not in event:continue
        sol,i=event['sol'],event['localStep'];key=(sol,i)
        if key in replay:continue
        c=j['chunks'][sol-1];f=c.get('entryPrefix','')
        with np.load(P/c['file'],allow_pickle=False) as a:
            before=a[f+'states'][i].copy();after=a[f+'states'][i+1].copy();record=a[f+'records'][i].copy();saved=a[f+'stats'][i].copy()
        A,U,M=q.unpack(before);B,V,Z,stats,*_=ext.step(A,U,M,float(record[1]),q.SOL[int(record[2])],strict=True,conditional=True,extend=True)
        assert np.array_equal(q.pack(B,V,Z),after) and np.array_equal(np.array([stats[k]for k in SCALARS]+stats['contacts']),saved);counts+=2
        replay[key]=dict(sol=sol,localStep=i,globalStartingStep=int(record[4]),exactEndpoint=True,exactStats=True)
    tr=json.loads((P/'transitions.json').read_text())
    bands=[]
    for b in range(q.N):
        t=tr['bands'][b];o=old['bands'][b]
        assert list(track[b,:3])==[t['positiveBankDirectLossHalfCount'],t['bareBankNewPositiveHalfCount'],t['positiveBankExhaustionHalfCount']];counts+=3
        bands.append(dict(latitude=float(q.lat[b]),directLossPositive=int(track[b,0]),newPositive=int(track[b,1]),exhaustion=int(track[b,2]),netNegativeMacro=int(track[b,3]),netNegativeSol=int(track[b,4]),directLossNewRelativeToQ263=bool(track[b,0]>0 and o['positiveBankDirectLossHalfCount']==0)))
    out=dict(scope='per-band first actual accepted route event; compares previous 22-sol Q263, not entire year; full uncached selected-step endpoint/stat replay',checks=counts,previousTransitionsSha=sha(P.parent/'Q-263/transitions.json'),events=list(events.values()),replay=list(replay.values()),bands=bands,daily=daily)
    (P/'band-events.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print('band events',counts,len(events),len(replay),[x for x in bands if x['directLossPositive'] or x['newPositive'] or x['exhaustion']])
if __name__=='__main__':run()
