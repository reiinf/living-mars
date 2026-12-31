/** Authentic Q14/Q167 finite partial-wave equations. No RI lookup, no raw source.
 * Input from authorized external compiled-RI/quad provider. Not yet production solver.
 * Bounded scratch; no approximation beyond existing tiny-x Rayleigh branch.
 */
const MAXK=100000,MAXPOINTS=200000,finite=Number.isFinite;
export const limits={maxX:20000,maxK:MAXK,maxPoints:MAXPOINTS,maxScratchBytes:2*(MAXK+1)*8};
function req(x,m){if(!x)throw Error(m)}
export class Direct{
 constructor(){this.dr=new Float64Array(1);this.di=new Float64Array(1)}
 reserve(K){req(K<=MAXK,'Mie scratch bound');if(K>=this.dr.length){const size=Math.min(MAXK+1,Math.max(K+1,2*this.dr.length));this.dr=new Float64Array(size);this.di=new Float64Array(size)}}
 point(x,mr,mi,fine,out,off){
  req(finite(x)&&x>0&&x<=20000&&finite(mr)&&mr>0&&finite(mi)&&mi>=0&&(fine===0||fine===1),'finite Mie domain');
  const mm=mr*mr+mi*mi;req(finite(mm)&&mm>0,'complex input');
  let E,A,G;
  if(x<.001){
   const rr=mr*mr-mi*mi,ii=2*mr*mi,ar=rr-1,br=rr+2,den=br*br+ii*ii;
   const fr=(ar*br+ii*ii)/den,fi=(ii*br-ar*ii)/den;
   A=4*x*fi;const S=8/3*x**4*(fr*fr+fi*fi);E=A+S;G=0;
  }else{
   const N=Math.ceil(x+(fine?6:4)*Math.cbrt(x)+(fine?10:2)),pad=fine?160:30,K=Math.max(N+pad,Math.ceil(Math.hypot(x*mr,x*mi)+pad));
   req(Number.isSafeInteger(N)&&N>0&&K>=N,'finite recurrence length');this.reserve(K);
   const dr=this.dr,di=this.di;dr[K]=0;di[K]=0;
   const zr=x*mr,zi=x*mi,zz=zr*zr+zi*zi;
   // Same complex inward recurrence D[n-1]=n/z-1/(D[n]+n/z).
   // Explicit scalar real/imaginary arithmetic avoids transient allocations.
   for(let n=K;n>=1;n--){
    const tr=n*zr/zz,ti=-n*zi/zz,rr=dr[n]+tr,ii=di[n]+ti,den=rr*rr+ii*ii;
    dr[n-1]=tr-rr/den;di[n-1]=ti+ii/den;
   }
   let p0=Math.sin(x),cx=Math.cos(x),p1=p0/x-cx,z0r=p0,z0i=-cx,z1r=p1,z1i=-cx/x-p0;
   let ext=0,sca=0,cross=0,adj=0,par=0,pai=0,pbr=0,pbi=0;
   for(let n=1;n<=N;n++){
    const ar=(dr[n]*mr+di[n]*mi)/mm+n/x,ai=(di[n]*mr-dr[n]*mi)/mm;
    const br=mr*dr[n]-mi*di[n]+n/x,bi=mr*di[n]+mi*dr[n];
    const anr=ar*p1-p0,ani=ai*p1,adr=ar*z1r-ai*z1i-z0r,adi=ar*z1i+ai*z1r-z0i,ad=adr*adr+adi*adi;
    const bnr=br*p1-p0,bni=bi*p1,bdr=br*z1r-bi*z1i-z0r,bdi=br*z1i+bi*z1r-z0i,bd=bdr*bdr+bdi*bdi;
    const aa=(anr*adr+ani*adi)/ad,ab=(ani*adr-anr*adi)/ad,ba=(bnr*bdr+bni*bdi)/bd,bb=(bni*bdr-bnr*bdi)/bd;
    ext+=(2*n+1)*(aa+ba);sca+=(2*n+1)*(aa*aa+ab*ab+ba*ba+bb*bb);
    cross+=(2*n+1)/(n*(n+1))*(aa*ba+ab*bb);
    if(n>1)adj+=(n-1)*(n+1)/n*(par*aa+pai*ab+pbr*ba+pbi*bb);
    par=aa;pai=ab;pbr=ba;pbi=bb;
    const f=(2*n+1)/x,p2=f*p1-p0,z2r=f*z1r-z0r,z2i=f*z1i-z0i;p0=p1;p1=p2;z0r=z1r;z0i=z1i;z1r=z2r;z1i=z2i;
   }
   E=2*ext/x/x;const s=2*sca/x/x;A=E-s;G=2*(cross+adj)/sca;
   req(E>0&&A>=-1e-7&&finite(G)&&Math.abs(G)<=1.00001,'Mie physical guard');
   A=Math.max(0,A);G=Math.max(-1,Math.min(1,G))
  }
  const S=E-A;req(finite(E)&&finite(A)&&finite(G)&&E>0&&A>=0&&S>=0&&Math.abs(G)<=1,'Mie passivity');
  out[off]=E;out[off+1]=S;out[off+2]=S*G
 }
 broadband(buf,fine,points=false){
  req(buf instanceof Float64Array&&buf.length>=42&&(buf.length-38)%4===0,'native quadrature packet');
  const n=(buf.length-38)/4;req(n>0&&n<=MAXPOINTS,'bounded spectral packet');
  const edge=buf.subarray(0,38);req(edge[0]===0&&edge[37]===n,'band edges');
  const x=buf.subarray(38,38+n),nr=buf.subarray(38+n,38+2*n),ni=buf.subarray(38+2*n,38+3*n),w=buf.subarray(38+3*n);
  const moment=new Float64Array(111),scratch=new Float64Array(3),spectra=points?new Float64Array(3*n):null;
  for(let b=0;b<37;b++){
   const a=edge[b],e=edge[b+1];req(Number.isInteger(a)&&Number.isInteger(e)&&a>=0&&e>a&&e<=n,'band partition');
   let den=0,s0=0,s1=0,s2=0;
   for(let i=a;i<e;i++){
    const wt=w[i];req(finite(wt)&&wt>=0,'positive quadrature weights');
    this.point(x[i],nr[i],ni[i],fine,scratch,0);
    den+=wt;s0+=wt*scratch[0];s1+=wt*scratch[1];s2+=wt*scratch[2];
    if(spectra)spectra.set(scratch,i*3)
   }
   req(den>0&&finite(den),'positive band weight');
   moment[3*b]=s0/den;moment[3*b+1]=s1/den;moment[3*b+2]=s2/den;
   req(finite(moment[3*b])&&finite(moment[3*b+1])&&finite(moment[3*b+2])&&moment[3*b]>0&&moment[3*b+1]>=0&&moment[3*b+1]<=moment[3*b]+1e-14&&Math.abs(moment[3*b+2])<=moment[3*b+1]+1e-14,'passive band');
  }
  return {moment,spectra,scratchBytes:this.dr.byteLength+this.di.byteLength}
 }
}
