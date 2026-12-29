// Jones & Christian 1937, JACS Table I/II, molarity c=mol/L solution (not m=mol/kg solvent).
// Only 0 and 25°C coefficients; interpolation between those endpoints and pure-water
// reference viscosities is a scenario approximation, not a measured low-pressure brine law.
const rho0=[.99987,.04605,-.00307],rho25=[.997074,.041882,-.001878],
      visc0=[.00448,.018923,.025284],visc25=[.00670,.07620,.01291];
export function warmFluid(tempC,m){
 if(!(Number.isFinite(tempC)&&tempC>=0&&tempC<=25&&Number.isFinite(m)&&m>=0&&m<=1))return null;
 const x=tempC/25,blend=(a,b)=>a.map((v,i)=>v+(b[i]-v)*x),a=blend(rho0,rho25),b=blend(visc0,visc25);
 const rho=c=>a[0]+a[1]*c+a[2]*c**1.5; // kg/L
 const massFactor=1+.05844277*m;
 // c=m*rho(c)/(1+MS*m). A molality numerical value is not a molarity.
 let l=0,r=2;for(let i=0;i<80;i++){const c=(l+r)/2;if(c===l||c===r)break;if(c<m*rho(c)/massFactor)l=c;else r=c;}
 const c=m===0?0:(l+r)/2,rel=1+b[0]*Math.sqrt(c)+b[1]*c+b[2]*c*c;
 const pureViscosityPaS=.00179*(.00089/.00179)**x;
 return {densityKgM3:1000*rho(c),viscosityPaS:pureViscosityPaS*rel,molarityMolL:c,relativeViscosity:rel,pureViscosityPaS,pureDensityKgM3:1000*rho(0)};
}
// Native IX near-triple-point constant latent heat convention, pure-water saturation.
// Conservative for the single warm brine liquid gate (no actual phase change computed).
export function pureVaporPa(tempC){return 611.657*Math.exp((2.5/.0004615)*(1/273.16-1/(273.15+tempC)));}
