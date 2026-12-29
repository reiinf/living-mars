// Warm controls only. All S1 are in mol/kg SOLVENT/atm of CO2, not per kg solution.
// Harned & Davis JACS (1943), doi:10.1021/ja01250a059, evaluated Table 3
// in IUPAC-NIST 62_158. pCO2=1 atm; 0–50 C, 0/.2/.5/1/2/3 m NaCl.
// Per molality fit: -log10 S1 = -A/T + D - C*T. Linear interpolation in log S
// between adjacent *measured molality profiles*, not fresh coefficients outside support.
export const warmSeries=Object.freeze([[0,2385.73,14.0184,.0152642],[.2,2347.16,13.8090,.0149259],
 [.5,2309.60,13.6316,.0146492],[1,2195.84,12.9875,.0136050],
 [2,1912.43,11.2968,.0108268],[3,1622.96,9.5253,.0078770]]);
export function warmK0(tC,m){
 if(!(Number.isFinite(tC)&&tC>=0&&tC<=50&&Number.isFinite(m)&&m>=0&&m<=3))return null;
 const T=tC+273.15, v=r=>r[1]/T-r[2]+r[3]*T, i=warmSeries.findIndex(r=>r[0]>=m);
 if(i===0)return 10**v(warmSeries[0]);
 const a=warmSeries[i-1],b=warmSeries[i],f=(m-a[0])/(b[0]-a[0]);return 10**(v(a)*(1-f)+v(b)*f);
}
// Millero et al., GCA 2007 doi:10.1016/j.gca.2006.08.041. Warm only.
// Apparent free-molality scale. Base pure constants Harned-Davis and Harned-Scholes.
export function warmAcid(tC,m){
 if(!(Number.isFinite(tC)&&tC>=0&&tC<=50&&Number.isFinite(m)&&(m===0||m>=.1)&&m<=6))return null;
 const T=tC+273.15,s=Math.sqrt(m),lg=Math.log(T);
 const p1=3404.71/T-14.8435+.032786*T+s*(35.2911-1583.09/T-5.4366*lg)+.8491*m-.32*m*s+.055*m*m;
 const p2=2902.39/T-6.4980+.02379*T+s*(38.2746-1738.16/T-6.0346*lg)+1.6057*m-.647*m*s+.113*m*m;
 return {K1:10**-p1,K2:10**-p2};
}
// Apparent water ion product in NaCl; Harned & Mannweiler (1935), Table II,
// doi:10.1021/ja01313a034. Input is *background ionic strength*, approximated here by
// NaCl molality for dilute trace carbonate/proton charge carriers. No independent multiplication by aw.
// Values tabulate gamma_H gamma_OH / a_H2O (near ambient pressure); Kw_m=Kw_standard / product.
// Use a verified subset of measured nodes; m=0 ratio=1 by definition. Bilinear log interpolation
// is our numerical choice (NOT precision, electrode pH, or a microscopic Martian composition).
const wt=[0,10,20,25,30,40,50],kwRef=[.1134,.2919,.681,1.007,1.470,2.914,5.482].map(x=>x*1e-14);
const wr=[[0,1,1,1,1,1,1,1],[.02,.761,.763,.760,.759,.759,.752,.751],
 [.03,.723,.732,.726,.725,.725,.717,.715],[.21,.560,.559,.557,.556,.553,.544,.538],
 [.51,.517,.520,.516,.514,.513,.502,.497],[1.01,.540,.542,.537,.535,.531,.517,.507],
 [2.01,.691,.699,.691,.686,.681,.654,.629],[3.01,.971,.985,.972,.962,.948,.898,.855]];
function interpLog(y,x,a){let j=x.findIndex(v=>v>=a);if(j===0||x[j]===a)return y[j];let f=(a-x[j-1])/(x[j]-x[j-1]);return Math.exp(Math.log(y[j-1])*(1-f)+Math.log(y[j])*f);}
export function warmKw(tC,m){
 if(!(Number.isFinite(tC)&&tC>=0&&tC<=50&&Number.isFinite(m)&&m>=0&&m<=3.01))return null;
 const gamma=interpLog(wr.map(r=>interpLog(r.slice(1),wt,tC)),wr.map(r=>r[0]),m);
 return interpLog(kwRef,wt,tC)/gamma;
}
export function warmConstants(tC,m,{kw=undefined}={}){
 const K0=warmK0(tC,m),acid=warmAcid(tC,m),Kw=kw===undefined?warmKw(tC,m):kw;
 return K0===null||acid===null||!(Kw>0)?null:{K0,...acid,Kw};
}
