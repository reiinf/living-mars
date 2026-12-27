// Q-04C. Stand-alone, closed abiotic test cell. Nothing here is imported by the site.
// Amounts: mol in ONE hypothetical pore + its connected seasonal water/cold trap.
// Not mineral speciation, an energy source for organisms, or a climate prediction.
const F = {
  ice:{H:2,O:1}, water:{H:2,O:1}, vapor:{H:2,O:1}, feo:{Fe:1,O:1},
  magnetite:{Fe:3,O:4}, h2:{H:2}, caco3:{Ca:1,C:1,O:3},
  cement:{Ca:1,C:1,O:3}, silicate:{Ca:1,Si:1,O:3}, silica:{Si:1,O:2},
  co2:{C:1,O:2}, ca:{Ca:1,z:2}, bicarbonate:{H:1,C:1,O:3,z:-1}
};
const KEYS = Object.keys(F);
export const CHEM_REACTIONS = Object.freeze(Object.fromEntries(Object.entries({
  redox:{feo:-3,water:-1,magnetite:1,h2:1},
  weather:{silicate:-1,co2:-2,water:-1,ca:1,bicarbonate:2,silica:1},
  precip:{ca:-1,bicarbonate:-2,caco3:1,co2:1,water:1},
  bury:{caco3:-1,cement:1}
}).map(([k,v])=>[k,Object.freeze(v)])));

export function elementAndChargeAmounts(amounts) {
  const sums={H:0,O:0,C:0,Ca:0,Fe:0,Si:0,z:0};
  for (const k of KEYS) for (const [e,n] of Object.entries(F[k])) sums[e] += n*(amounts[k]??0);
  return sums;
}
const BASE = {
  // stocks per illustrative cell, not a local Martian measurement
  waterMol:55.5, feoMol:1.2, silicateMol:0.80, co2Mol:0.90,
  initialOpening:1, outletBlockedByMol:0.20, protectedVolumeMol:0.065, captureFraction:0.20,
  // unknown effective kinetic coefficients, per Mars year of FULL contact
  kFe:0.20, kWeather:0.64, kPrecip:19, kDissolve:11,
  // a conservative, finite near-saturation surrogate, mol Ca-equivalent / kg liquid
  solubilityMolKg:0.035, co2HalfMol:0.20,
  // effective phase-change heat after sensible heat/losses, J available per active orbit
  phaseBudgetJ:3.0e6, stepsPerYear:120, years:1000, regime:'seasonal'
};
export const LONG_CHEM_DEFAULTS=Object.freeze({...BASE});
const PHASE=Object.freeze({ice:0,water:6010,vapor:51060}); // reference near 0 °C, J/mol H2O
const KG_PER_MOL=0.01801528;
const stages = [[0.15,1,0],[0.08,0.12,0.88],[0.25,0,1],[0.52,0,0]];
// Dose-matched control: same 0.23 year wet and same integrated liquid fraction
// (0.1596 year), but no concentration swing within the wet interval.
const mixedFraction=(0.15+0.08*0.12)/0.23;
const constantFilmStages=[[0.15,mixedFraction,0],[0.08,mixedFraction,0],...stages.slice(2)];
export const CHECKPOINT_YEARS=Object.freeze([1,3,10,100,1000]);
function optionsFor(overrides) {
  if (!overrides || typeof overrides!=='object' || Array.isArray(overrides)) throw new TypeError('object expected');
  for (const k of Object.keys(overrides)) if (!Object.hasOwn(BASE,k)) throw new RangeError('unknown: '+k);
  const c={...BASE,...overrides};
  for (const k of Object.keys(BASE)) if (k!=='regime' && (!Number.isFinite(c[k])||c[k]<0))
    throw new RangeError('nonnegative finite '+k+' required');
  if (!['dry','single','seasonal','isodose'].includes(c.regime) || c.initialOpening>1 || c.captureFraction>1
     || c.outletBlockedByMol<=0 || c.co2HalfMol<=0
     || !Number.isInteger(c.years) || c.years<1 || c.years>10000
     || !Number.isInteger(c.stepsPerYear) || c.stepsPerYear<4 || c.stepsPerYear>500000)
    throw new RangeError('invalid regime, fraction, positive scale or resolution');
  return c;
}
function apply(s,row,x) {
  for (const [key,n] of Object.entries(row)) s[key] += n*x;
}
function access(s,c) {
  return c.initialOpening*Math.max(0,1-s.cement/c.outletBlockedByMol)**3;
}
function fraction(k,dt) { return -Math.expm1(-k*dt); }
function phaseWater(s) { return s.ice+s.water+s.vapor; }
function hasLiquid(s) { return s.water>32*Number.EPSILON*Math.max(1,phaseWater(s)); }
function latent(s) { return s.water*PHASE.water+s.vapor*PHASE.vapor; }
const MARS_YEAR_EARTH_DAYS=686.98;
// Explicit phase targets are forcing from outside this test cell, not predicted weather.
// Positive latent costs debit one finite annual allowance; rejected heat never refills it.
// Unmet targets stay in their actual phase, not silently deleted or converted to liquid.
function phaseStep(s,fl,fv,ledger) {
  const n=phaseWater(s);
  const target={ice:n*(1-fl-fv),water:n*fl,vapor:n*fv};
  for (const to of ['ice','water','vapor']) for (const from of ['vapor','water','ice']) {
    if (to===from) continue;
    const h=PHASE[to]-PHASE[from];
    const x=Math.min(Math.max(0,target[to]-s[to]),Math.max(0,s[from]-target[from]),h>0 ? ledger.left/h : Infinity);
    if (!x) continue;
    s[from]-=x;s[to]+=x;
    if (h>0) { const j=Math.min(ledger.left,x*h);ledger.left-=j;ledger.in+=j; }
    else ledger.out-=x*h;
  }
}
function reactionStep(s,c,dt,flows) {
  if (!hasLiquid(s) || c.initialOpening===0) return;
  const wet=s.water/phaseWater(s);
  const inner=access(s,c);
  flows.wetYears+=dt;
  const fe=Math.min(s.feo/3*fraction(c.kFe*inner*wet,dt),s.water);
  apply(s,CHEM_REACTIONS.redox,fe);flows.redox+=fe;
  const w=Math.min(s.silicate*fraction(c.kWeather*inner*wet*s.co2/(s.co2+c.co2HalfMol),dt),
                   s.co2/2,s.water);
  apply(s,CHEM_REACTIONS.weather,w);flows.weather+=w;
  if (!hasLiquid(s)) return;
  // Salt excess is treated as an ion-pair inventory. When no liquid is left these
  // are FROZEN/TRAPPED equivalents, never "dissolved at infinite concentration".
  const mobile=Math.min(s.ca,s.bicarbonate/2);
  const held=c.solubilityMolKg*KG_PER_MOL*s.water;
  if (mobile>held) {
    const p=(mobile-held)*fraction(c.kPrecip*c.initialOpening,dt);
    apply(s,CHEM_REACTIONS.precip,p);flows.precip+=p;
    const b=Math.min(c.captureFraction*p,Math.max(0,c.protectedVolumeMol-s.cement));
    apply(s,CHEM_REACTIONS.bury,b);
  } else {
    const d=Math.min((held-mobile)*fraction(c.kDissolve*c.initialOpening,dt),s.caco3,s.co2,s.water);
    apply(s,CHEM_REACTIONS.precip,-d);flows.dissolve+=d;
  }
}
export function runLongCycleChemistry(overrides={}) {
  const c=optionsFor(overrides);
  const s=Object.fromEntries(KEYS.map(k=>[k,0]));
  Object.assign(s,{ice:c.waterMol,feo:c.feoMol,silicate:c.silicateMol,co2:c.co2Mol});
  const initial=elementAndChargeAmounts(s);
  const points=[], yearsWanted=new Set([...CHECKPOINT_YEARS,c.years]);
  const total={redox:0,weather:0,precip:0,dissolve:0,wetYears:0};
  let latentInJ=0,latentOutJ=0,maxElementResidualMol=0,maxChargeResidualMol=0,maxPhaseResidualJ=0;
  let transitions=0,firstCarbonateYear=null,firstSealYear=null;
  for (let year=1;year<=c.years;year++) {
    const flows={redox:0,weather:0,precip:0,dissolve:0,wetYears:0};
    const ledger={left:c.phaseBudgetJ,in:0,out:0},initialLatent=latent(s);
    const available=c.regime==='seasonal' || c.regime==='isodose' || (c.regime==='single' && year===1);
    // One "dry" control has the same initial frozen H2O, never placed into liquid contact.
    if (available) {
      for (const [time,fl,fv] of (c.regime==='isodose'?constantFilmStages:stages)) {
        phaseStep(s,fl,fv,ledger);
        if (!hasLiquid(s) || c.initialOpening===0) continue;
        const steps=Math.max(1,Math.ceil(c.stepsPerYear*time)), dt=time/steps;
        for (let j=0;j<steps;j++) reactionStep(s,c,dt,flows);
      }
    } else phaseStep(s,0,0,ledger);
    for (const k of Object.keys(total)) total[k]+=flows[k];
    if (flows.wetYears>0) transitions++;
    if (firstCarbonateYear===null && s.caco3+s.cement>1e-12) firstCarbonateYear=year;
    if (firstSealYear===null && c.initialOpening>0 && access(s,c)===0) firstSealYear=year;
    latentInJ+=ledger.in;latentOutJ+=ledger.out;
    const actual=elementAndChargeAmounts(s);
    for (const k of Object.keys(initial)) {
      const error=Math.abs(actual[k]-initial[k]);
      if (k==='z') maxChargeResidualMol=Math.max(maxChargeResidualMol,error);
      else maxElementResidualMol=Math.max(maxElementResidualMol,error);
    }
    const deltaChemWater=flows.precip-flows.dissolve-flows.weather-flows.redox;
    maxPhaseResidualJ=Math.max(maxPhaseResidualJ,Math.abs((latent(s)-initialLatent)-
      (ledger.in-ledger.out+PHASE.water*deltaChemWater)));
    if (yearsWanted.has(year)) points.push({year,stocks:{...s},gainH2Mol:flows.redox,
      carbonateNetMol:flows.precip-flows.dissolve,redissolvedMol:flows.dissolve,
      reprecipitatedMol:flows.precip,opening:access(s,c),yearsWithLiquidContact:transitions,
      wetDays:flows.wetYears*MARS_YEAR_EARTH_DAYS,latentInJ:ledger.in,latentOutJ:ledger.out});
  }
  return {assay:'Q-04C',independentOfWorld:true,modelYears:c.years,regime:c.regime,
    initial,final:{...s},total,points,firstCarbonateYear,firstSealYear,
    maxElementResidualMol,maxChargeResidualMol,maxPhaseResidualJ,latentInJ,latentOutJ,
    // These are UNKNOWN, not zero. Neither enthalpies/activities of real minerals nor
    // DeltaG of an acceptor reaction are inputs. Do not book generated H2 as usable energy.
    chemicalFreeEnergyJ:null,chemicalHeatJ:null,planetaryImpact:null};
}
