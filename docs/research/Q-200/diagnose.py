"""Actual Q192 global event discrepancy and exact between-phase replenishment."""
from recover import *
def main():
    a,b,c=[recover(n) for n in ('coarse-first','refined-first','refined-last')]
    area=m.area[:,None,None]
    totals=[float(np.sum(x['release']*area)) for x in (a,b,c)]
    globalN=[float(np.sum((x['N'].sum(axis=2)+x['U'].sum(axis=(2,3)))*m.area[:,None])) for x in (a,b,c)]
    ids=np.argwhere(a['release']>0);top=[]
    for i,j,k in sorted(ids,key=lambda t:a['release'][tuple(t)]*m.area[t[0]],reverse=True):
        if len(top)>=10:break
        row=dict(cell=int(i),layer=int(j),bin=int(k),planetRelease=float(a['release'][i,j,k]*m.area[i]),planetShare=float(a['release'][i,j,k]*m.area[i]/totals[0]),stages=[])
        for name,x in [('coarse',a),('refined-first',b),('refined-last',c)]:
            I,N=[float(x[key][i,j,k]) for key in ('I','N')]
            row['stages'].append(dict(stage=name,I=I,N=N,radiusUm=float(K.radius(np.array(I),np.array(N))*1e6),event=float(x['eventTime'][i,j,k]),endI=float(x['endI'][i,j,k]),endN=float(x['endN'][i,j,k]),released=float(x['release'][i,j,k])))
        row['refinedTransportNetMantle']=float(c['I'][i,j,k]-b['endI'][i,j,k]);row['refinedTransportNetCount']=float(c['N'][i,j,k]-b['endN'][i,j,k])
        top.append(row)
    result=dict(planetReleaseTotals=totals,relativeRefinedVsCoarse=(totals[1]+totals[2])/totals[0],localOpeningAtmosphericCount=globalN,dominantThreeFraction=sum(x['planetShare'] for x in top[:3]),top=top)
    (P/'diagnosis.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='top'},indent=2));print(json.dumps(top[:3],indent=2))
if __name__=='__main__':main()
