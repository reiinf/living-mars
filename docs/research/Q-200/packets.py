"""One-stage provenance-resolved packet counterfactual, holding actual Q192 transport coefficients fixed."""
from transfers import *
from joint import bank
def packets(x,c,l):
    F=x['faceF'][:,l];don=np.where(F>=0,m.l,m.r);rec=np.where(F>=0,m.r,m.l)
    coeff=x['dt']*abs(F)/x['localQ'][don,l,0]
    remain=1.-float(np.sum(coeff[don==c]))/m.area[c]
    assert remain>=0.
    local={c:remain}
    for face in np.flatnonzero(rec==c):
        a=int(don[face]);local[a]=local.get(a,0.)+coeff[face]/m.area[c]
    out=[]
    for a,hc in local.items():
        r0,r1=x['mixMass'][a]/x['q0'][a,:,0];ff=x['fallFrac'][a];gf=x['groundFrac'][a]
        if l==1:co=(r0*(1.-ff),(1.-r1)*(1.-ff))
        else:co=((1.-r0+r0*ff)*(1.-gf),(r1+(1.-r1)*ff)*(1.-gf))
        for ll in range(2):
            for k in range(6):
                w=hc*co[ll][k];assert w>=0
                i=w*x['openingI'][a,ll,k];n=w*x['openingN'][a,ll,k]
                if n>0:
                    assert i>0
                    out.append((a,ll,k,float(i),float(n)))
                else: assert i==0.
    for k in range(6):
        for j,key in [(3,'preI'),(4,'preN')]:
            a=sum(p[j] for p in out if p[2]==k);b=x[key][c,l,k];assert abs(a-b)<=1e-12*max(abs(b),1e-100),(c,l,k,key,a,b)
    return out
def main():
    out=[]
    for name in ['coarse-first','refined-first','refined-last']:
        x=detail(name);actual=recover(name);_,g=K.K138.geom(actual['q'],z,K.p);pp=np.column_stack((g['Pb'],g['Pi']))
        for c,l in [(318,1),(243,1)]:
            p=packets(x,c,l);I=np.array([v[3] for v in p]);N=np.array([v[4] for v in p]);a=bank(actual['q'][c,l],pp[c,l],I,N,x['dt'])
            b=bank(actual['q'][c,l],pp[c,l],I,N,x['dt'],'DOP853')
            assert np.array_equal(a['release'],b['release'])
            rs=[float(sum(a['release'][j] for j,v in enumerate(p) if v[2]==k)) for k in range(6)]
            chunks=[dict(sourceCell=v[0],sourceLayer=v[1],bin=v[2],I=v[3],N=v[4],released=float(a['release'][j]),lifetime=float(a['times'][j])) for j,v in enumerate(p)]
            row=dict(name=name,cell=c,layer=l,packetCount=len(p),archivedRelease=actual['release'][c,l].tolist(),packetRelease=rs,packets=chunks,independentSolverEventError=float(np.max(abs(a['times']-b['times']))))
            out.append(row);print(name,c,'archive',sum(row['archivedRelease']),'packet',sum(rs),len(p),flush=True)
    (P/'packets.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
