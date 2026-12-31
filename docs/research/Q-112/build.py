"""Generate candidate from exact Q64 solver without touching upstream."""
from pathlib import Path
import hashlib
HERE=Path(__file__).resolve().parent
src=HERE.parent/'Q-64/model.mjs'
expected='259f659bbec5267d9f9086da76f0ae892b49fc5b5749257d99e9dfa67873fb8f'
assert hashlib.sha256(src.read_bytes()).hexdigest()==expected,'Q64 source changed; re-audit exact derivation'
text=src.read_text()
begin=text.index('function sweep(');end=text.index('export class Solver',begin)
new='''// Q112: retain exact Q64 arithmetic/order; reuse coefficient only if
// consecutive positive binary64 h values are equal inside one face.
function sweep(v,z,A,c,dt,nu,n,g,acc){
 const {a,b,d,w}=c;let diss=0,moved=0,transfers=0;
 const aa=3*nu,aa2=aa*aa,gNN=g*n*n;
 for(let i=0;i<a.length;i++){
   let s=a[i],t=b[i],hs=v[s]/A[s],ht=v[t]/A[t];let D=(z[s]-z[t])+(hs-ht);
   if(D<0){const s0=s;s=t;t=s0;const h0=hs;hs=ht;ht=h0;D=-D;}
   const h=hs-Math.max(0,z[t]-z[s]);
   if(!(D>0&&h>0&&v[s]>0))continue;
   const As=A[s],At=A[t],inv=1/As+1/At,eq=D/inv,di=d[i],wi=w[i];
   let previousH=h,cc=gNN*Math.pow(h,2/3);
   let bb=g*h*h*(D/di);
   const initialFlux=wi*h*(2*bb/(aa+Math.sqrt(aa2+4*cc*bb)));
   let hi=Math.min(v[s],eq,h*As,dt*initialFlux),lo=0;
   for(let k=0;k<37;k++){
     const x=(lo+hi)/2,hh=Math.max(0,h-x/As),dd=Math.max(0,D-x*inv);
     let flux=0;
     if(hh>0&&dd>0){
       if(hh!==previousH){previousH=hh;cc=gNN*Math.pow(hh,2/3);}
       bb=g*hh*hh*(dd/di);
       flux=wi*hh*(2*bb/(aa+Math.sqrt(aa2+4*cc*bb)));
     }
     if(x<dt*flux)lo=x;else hi=x;
   }
   let x=(lo+hi)/2;const old=v[s],dest=v[t],quant=Math.max(spacing(old),spacing(dest+x));
   x=Math.floor(x/quant)*quant;const debit=old-(old-x);
   if(!(debit>=0&&debit<=eq&&debit<=h*As&&debit<=old))continue;
   v[s]=old-debit;v[t]=dest+debit;diss+=D*debit-0.5*debit*debit*inv;moved+=debit;transfers+=(debit>0);
 }
 acc[0]+=diss;acc[1]+=moved;acc[2]+=transfers;
}
'''
candidate=text[:begin]+new+text[end:]
(HERE/'model.mjs').write_text(candidate)
# Separate instrumented variant used only for the mechanism counts, never
# benchmarked against uninstrumented Q64. Counters do not affect return values.
profile=candidate.replace('function sweep(v,z,A,c,dt,nu,n,g,acc){','''export const profile={positiveFaces:0,positiveFluxCalls:0,powCalls:0};
function sweep(v,z,A,c,dt,nu,n,g,acc){''').replace('let previousH=h,cc=gNN*Math.pow(h,2/3);','profile.positiveFaces++;profile.positiveFluxCalls++;profile.powCalls++;\n   let previousH=h,cc=gNN*Math.pow(h,2/3);').replace('if(hh>0&&dd>0){','if(hh>0&&dd>0){profile.positiveFluxCalls++;').replace('if(hh!==previousH){previousH=hh;cc=gNN*Math.pow(hh,2/3);}','if(hh!==previousH){profile.powCalls++;previousH=hh;cc=gNN*Math.pow(hh,2/3);}')
(HERE/'profile-model.mjs').write_text(profile)
print('Q64 SHA256',hashlib.sha256(src.read_bytes()).hexdigest())
print('candidate SHA256',hashlib.sha256((HERE/'model.mjs').read_bytes()).hexdigest())
