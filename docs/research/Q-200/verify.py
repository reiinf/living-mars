"""Independent archived ledger and packet projection checks, separate from phase solver."""
from packets import *
def main():
    report=[];checks=0
    for name in ['coarse-first','refined-first','refined-last']:
        x=detail(name);a=recover(name);area=m.area[:,None]
        # Independent local origin ledger: free count gains exactly equal active mantle release.
        active_delta=a['N']-a['endN']
        for k in range(6):
            np.testing.assert_array_equal(active_delta[:,:,k],a['release'][:,:,k]);checks+=640
        for oo in range(2):
            expected=a['release'][:,:,oo*3:oo*3+3].sum(axis=2)
            observed=a['endU'][:,:,oo,0]-a['U'][:,:,oo,0]
            np.testing.assert_allclose(observed,expected,rtol=1e-8,atol=1e-5);checks+=640
        # Independently integrate actively transported counts plus the recorded ground removal.
        i0=x['openingI'];n0=x['openingN'];pI=x['preI'];pN=x['preN'];G=x['groundI'];Gn=x['groundN']
        for initial,end,ground in [(i0,pI,G),(n0,pN,Gn)]:
            start=np.sum(initial*m.area[:,None,None],axis=(0,1));remaining=np.sum(end*m.area[:,None,None],axis=(0,1));land=np.sum(ground*area,axis=0)
            np.testing.assert_allclose(start,remaining+land,rtol=3e-13,atol=1e-100);checks+=len(start)
        count=0;worst=0.
        for c in range(len(m.area)):
            for l in range(2):
                p=packets(x,c,l);count+=len(p)
                for k in range(6):
                    for j,key in [(3,'preI'),(4,'preN')]:
                        value=sum(v[j] for v in p if v[2]==k);ref=x[key][c,l,k];e=abs(value-ref)/max(abs(ref),1e-100)
                        worst=max(worst,e);assert e<=1e-12;checks+=1
        report.append(dict(name=name,packetCount=count,worstRelativeProjectionResidual=worst))
        print(name,count,worst,checks,flush=True)
    (P/'verification.json').write_text(json.dumps(dict(checks=checks,stages=report),indent=2)+'\n')
if __name__=='__main__':main()
