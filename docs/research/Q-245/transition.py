"""Actual phase-route transition detection, no seasonal outcome forced.
Report any direct negative exchange from ground banks already positive before
snow arrives, independently from transient snowfall on bare ground. A selected
first event receives exact independent raw replay by settling.py if present.
"""
from pathlib import Path
import sys,json,numpy as np
from retention import read,sha
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-165'));from cached import q129 as q

def run():
    doc=json.loads((P/'continue-index.json').read_text());prev=None;checks=0;summary=[];firstLoss=None;firstOnset=None;firstExhaustion=None;band=np.zeros((q.N,8),dtype=np.int64);amount=np.zeros((q.N,3));
    for c in doc['chunks']:
        states,rec,rt=read(P,c);assert prev is None or np.array_equal(states[0],prev);checks+=1;prev=states[-1].copy();pre=np.stack((states[:-1,:,9],states[:-1,:,9]+rt[:,0,:,1:].sum(2)),axis=1);post=pre+rt[:,:,:,1:].sum(3);assert np.max(abs(post[:,1]-states[1:,:,9]))<1e-9;checks+=len(rec)*q.N
        direct=rt[:,:,:,2];snow=rt[:,:,:,1];pos=pre>0
        types=[pos&(direct<0),pos&(direct>0),pos&(post<pre),~pos&(direct>0),~pos&(snow>0)&(post==0),~pos&(post>0),pos&(post==0),~pos&(snow>0)]
        x=np.stack([m.sum((0,1))for m in types],axis=1);band+=x
        directPositiveLoss=np.where(types[0],-direct,0).sum((0,1));newBareDirect=np.where(types[3],direct,0).sum((0,1));bareTransient=np.where(types[4],snow,0).sum((0,1));amount+=np.stack([directPositiveLoss,newBareDirect,bareTransient],axis=1)
        for name,mask in [('directLoss',types[0]),('newPositive',types[5]),('exhaustion',types[6])]:
            value=firstLoss if name=='directLoss' else firstOnset if name=='newPositive' else firstExhaustion
            if value is not None or not np.any(mask):continue
            i,h,b=map(int,np.argwhere(mask)[0]);v=dict(sol=c['sol'],localStep=i,globalStartingStep=int(rec[i,4]),half=h,latitude=float(q.lat[b]),band=b,activeLs=float(q.END[int(rec[i,2])]),preGroundKgM2=float(pre[i,h,b]),postGroundKgM2=float(post[i,h,b]),snowKgM2=float(snow[i,h,b]),directKgM2=float(direct[i,h,b]))
            if name=='directLoss':firstLoss=v
            elif name=='newPositive':firstOnset=v
            else:firstExhaustion=v
        summary.append(dict(sol=c['sol'],directLossPositiveHalfCount=int(x[:,0].sum()),netLossPositiveHalfCount=int(x[:,2].sum()),directFrostBareHalfCount=int(x[:,3].sum()),bareTransientSnowHalfCount=int(x[:,4].sum()),newPositiveHalfCount=int(x[:,5].sum()),exhaustionHalfCount=int(x[:,6].sum())))
        checks+=8*len(rec)*2*q.N
    settling=json.loads((P/'settling.json').read_text());selected=[r for r in settling['selected'] if 'positiveBankFirstDirectLoss'in r['selectedFor']]
    if firstLoss:
        assert len(selected)==1;v=selected[0];assert v['sol']==firstLoss['sol'] and v['localStep']==firstLoss['localStep'] and v['firstLossBand']==firstLoss['band'] and v['firstLossHalf']==firstLoss['half'] and v['firstLossKgM2']==firstLoss['directKgM2'];checks+=6
        p=[x for x in v['suboperators']if x['operator']=='surface' and x['band']==firstLoss['band'] and x['half']==firstLoss['half']];assert len(p)==1 and p[0]['amount']==firstLoss['directKgM2'];checks+=2
    else:assert not selected;checks+=1
    p=json.loads((P/'pathway-verification.json').read_text());assert len(p['bands'])==q.N
    for i,b in enumerate(p['bands']):assert amount[i,0]<=-b['directSublimationKgM2']+1e-9 and amount[i,1]<=b['directDepositionKgM2']+1e-9 and amount[i,2]<=b['groundSnowKgM2']+1e-9;checks+=3
    out=dict(scope='all accepted macro/half ground routes only; first direct loss at already positive bank before snow, not transient snowfall on bare ground; zero means no event on sampled accepted stages, not forever; possible physical transition separately replayed',checks=checks,firstPositiveBankDirectLoss=firstLoss,firstNewPositiveHalf=firstOnset,firstExhaustedHalf=firstExhaustion,perSol=summary,bands=[dict(latitude=float(q.lat[i]),positiveBankDirectLossHalfCount=int(band[i,0]),positiveBankDirectGainHalfCount=int(band[i,1]),positiveBankNetLossHalfCount=int(band[i,2]),bareBankDirectGainHalfCount=int(band[i,3]),bareBankTransientSnowHalfCount=int(band[i,4]),bareBankNewPositiveHalfCount=int(band[i,5]),positiveBankExhaustionHalfCount=int(band[i,6]),bareBankSnowHalfCount=int(band[i,7]),positiveBankDirectLossKgM2=float(amount[i,0]),bareBankDirectGainKgM2=float(amount[i,1]),bareBankTransientSnowKgM2=float(amount[i,2]))for i in range(q.N)])
    (P/'transitions.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('transition',checks,firstLoss,firstOnset,firstExhaustion)
if __name__=='__main__':run()
