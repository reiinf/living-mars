// Q-02F. A deliberately PARTIAL dry-gas escape budget; never debit ordinary O2
// for measured hot O. Particle fluxes are modern analogues, NOT a forecast or
// a lower bound for a different Mars. Application step = 86,400 SI seconds.
const SEC = 86400, U = 1.66053906660e-27, R = 3389500, G_SURF = 3.71;
const GM = 4.282837e13, R_EXO = R + 200000;
export const ESCAPE_KG_PER_MBAR = 100 * 4 * Math.PI * R**2 / G_SURF;
const mbarPerKgS = SEC / ESCAPE_KG_PER_MBAR;
export const ESCAPE_GAS_MASS_U = Object.freeze({co2:44.0095,n2:28.0134,ar:39.948,o2:31.9988,co:28.0101,other:40});
const gases = Object.keys(ESCAPE_GAS_MASS_U);
const gasMap = (fn) => Object.fromEntries(gases.map(k => [k,fn(k)]));
const sum = (v) => gases.reduce((s,k)=>s+v[k],0);
const channels = [
  // id, weather power source, debited parent, escaping fragments/s, mass/fragment.
  ['co2Sputter','wind','co2',9.6e22,44.0095],
  ['coSputter','wind','co',4.7e23,28.0101],
  ['n2Sputter','wind','n2',1.2e23,28.0134],
  ['arSputter','wind','ar',4.2e22,39.948],
  ['nSputter','wind','n2',5.4e23,28.0134/2],
  ['nPhoto','euv','n2',3.3e23,28.0134/2]
];
export const V6_ESCAPE_METHOD='resolved-neutral-v1';
export const ESCAPE_REFERENCE_PARAMETERS=Object.freeze({
  method:V6_ESCAPE_METHOD,stepSeconds:SEC,atomicMassUnitKg:U,
  surfaceGravityMs2:G_SURF,radiusM:R,referenceEscapeRadiusM:R_EXO,gravityParameterM3s2:GM,
  windFluxWm2:0.0002,euvFluxWm2:0.002,assumedPowerEfficiencyCeiling:1,
  energyPerEscapingKgJ:GM/R_EXO,collectionAreaM2:Math.PI*R_EXO**2,
  unresolvedDonors:Object.freeze(['o2','other'])
});
const check = (v,name) => {
  if(typeof v!=='number'|| !Number.isFinite(v)||v<0) throw new RangeError(name);
  return v;
};
/** Actual losses in weight-mbar per 86,400 s. Optional knobs are for bounded
 * sensitivity/zero-energy controls; do not connect them to playback speed.
 * No assumed linear dependence on surface pressure or fictitious supply source.
 */
export function v6Escape(air,{
  rateMultiplier=1, windFluxWm2=ESCAPE_REFERENCE_PARAMETERS.windFluxWm2,
  euvFluxWm2=ESCAPE_REFERENCE_PARAMETERS.euvFluxWm2
}={}){
  if(!air)throw new TypeError('Нужны шесть сухих запасов');
  for(const k of gases)check(air[k],k);
  check(sum(air),'суммарный запас');
  check(rateMultiplier,'rateMultiplier');check(windFluxWm2,'windFluxWm2');check(euvFluxWm2,'euvFluxWm2');
  const currentKgS=channels.map(([, , ,f,m])=>check(f*U*m*rateMultiplier,'поток массы'));
  const energy={}, work=ESCAPE_REFERENCE_PARAMETERS.energyPerEscapingKgJ;
  const need=gasMap(()=>0), eq=[];
  for(const [driver,flux] of [['wind',windFluxWm2],['euv',euvFluxWm2]]){
    const interceptedW=check(flux*ESCAPE_REFERENCE_PARAMETERS.collectionAreaM2,'мощность');
    const capKgS=interceptedW/work;
    const requestedKgS=check(channels.reduce((s,c,i)=>s+(c[1]===driver?currentKgS[i]:0),0),'потребность');
    energy[driver]={interceptedW,capKgS,requestedKgS,
      powerScale:requestedKgS?Math.min(1,capKgS/requestedKgS):1,actualKgS:0,minimumWorkW:0};
  }
  channels.forEach(([,driver,k],i)=>{
    eq[i]=currentKgS[i]*energy[driver].powerScale*mbarPerKgS;
    need[k]+=eq[i];
  });
  const removed=gasMap(k=>Math.min(air[k],need[k]));
  const supplyScale=gasMap(k=>need[k]?removed[k]/need[k]:1);
  const channelKgS={};
  channels.forEach(([id,driver,k],i)=>{
    const actual=currentKgS[i]*energy[driver].powerScale*supplyScale[k];
    channelKgS[id]=actual;energy[driver].actualKgS+=actual;
  });
  for(const d of Object.values(energy))d.minimumWorkW=d.actualKgS*work;
  const actualMbarEqPerDay=sum(removed);
  // In a well-mixed atmosphere a fixed O2 mass need not mean fixed surface pO2.
  // Stable exact formula for p_after-p_before with NO O2 removed; avoids
  // subtracting nearly equal partial pressures. For a vacuum pO2 is always 0.
  const P=sum(air), n=gases.reduce((a,k)=>a+air[k]/ESCAPE_GAS_MASS_U[k],0);
  const nAfter=gases.reduce((a,k)=>a+(air[k]-removed[k])/ESCAPE_GAS_MASS_U[k],0);
  const mean=n?P/n:0;
  const oxygenPartialDeltaMbar=air.o2>0&&nAfter>0
    ?(air.o2/ESCAPE_GAS_MASS_U.o2)/nAfter*
      gases.reduce((a,k)=>a+removed[k]*(mean/ESCAPE_GAS_MASS_U[k]-1),0)
    :0;
  return {removed, diagnostics:{
    method:V6_ESCAPE_METHOD,coverage:'resolved-neutral-subset',stepSeconds:SEC,
    actualKgS:actualMbarEqPerDay/mbarPerKgS,actualMbarEqPerDay,oxygenPartialDeltaMbar,
    unresolvedDonors:ESCAPE_REFERENCE_PARAMETERS.unresolvedDonors,channelKgS,energy
  }};
}
