// Diagnostic-only finite C state ledger. All carbon stocks are mol of elemental C per
// one hypothetical native 1 m² packet. Unknown cold species are NOT modeled as bicarbonate,
// solid carbonate, CO2 ice, or any named mineral. Native W/salt/heat is imposed (not coupled).
const nn=x=>Number.isFinite(x)&&x>=0;
const frac=x=>nn(x)&&x<=1;
const tiny=1e-12;
export const FLOOR=1e-6;
const requireNN=(v,n)=>{if(!nn(v))throw new RangeError(n);};
const requireFraction=(v,n)=>{if(!frac(v))throw new RangeError(n);};
export function phaseLabel(row,warmConstants){
 const W=row.packet.waterKg;
 requireNN(W,'liquid mass');
 if(W===0)return 'dry';
 if(W<FLOOR)return 'trace';
 if(!warmConstants(row.groundC,row.saltMolal))return 'unresolved-wet';
 return 'warm';
}
const sumC=s=>s.gasCO2Mol+s.activeDICMol+s.unresolvedWetMol+s.unresolvedNonliquidMol+s.exportedCO2Mol;
const defaultOpts={loss:'closure',retention:0,reaccess:'warm',exposurePerDay:Infinity,selectiveVent:0,initialWetMol:0,initialNonliquidMol:0};
function opts(user){
 const o={...defaultOpts,...user};
 if(!['closure','pro-rata'].includes(o.loss)||!['warm','none'].includes(o.reaccess))throw new RangeError('unknown scenario');
 requireFraction(o.retention,'retention scenario fraction');requireFraction(o.selectiveVent,'vent fraction');
 if(o.exposurePerDay!==Infinity)requireNN(o.exposurePerDay,'exposure/day');
 requireNN(o.initialWetMol,'initial wet C');requireNN(o.initialNonliquidMol,'initial nonliquid C');
 return o;
}
function validate(row){
 requireNN(row.age,'age');requireNN(row.packet.waterKg,'water');requireNN(row.packet.waterVaporMol,'water vapour');
 requireNN(row.packet.gasCO2Mol,'native snapshot C');requireNN(row.packet.nonCO2DryMol,'native snapshot inert');
 for(const x of ['NaOHmol','HClmol','liquidCarbonMol'])
   if(row.packet[x]!==undefined&&row.packet[x]!==0)throw new RangeError('undeclared initial/reactive stock: '+x);
 requireNN(row.packet.dissolvedSaltKg,'salt');requireNN(row.packet.drySaltKg,'salt');
 if(row.packet.waterKg===0&&row.packet.dissolvedSaltKg!==0)throw new RangeError('dissolved salt without liquid');
 if(!(Number.isFinite(row.packet.pressureAtm)&&row.packet.pressureAtm>0))throw new RangeError('pressure');
}
const emptyTransfers=()=>({warmUptakeMol:0,warmOutgasMol:0,coldRejectMol:0,coldIsolateMol:0,reaccessMol:0,exportMol:0});
function init(row,phase,o){
 if(!(row.packet.nonCO2DryMol>0))throw new RangeError('Q25 requires an initial nonreacting dry gas spectator parcel');
 if(phase==='dry'&&o.initialWetMol>0)throw new RangeError('initial aqueous carbon without liquid');
 // Explicit additional initial C in non-gaseous form may be passed for synthetic controls.
 // Native runs have zero; salt is not a carbon source.
 return {age:row.age,phase,gasCO2Mol:row.packet.gasCO2Mol,otherDryMol:row.packet.nonCO2DryMol,
   activeDICMol:phase==='warm'?o.initialWetMol:0,unresolvedWetMol:phase==='warm'?0:o.initialWetMol,
   unresolvedNonliquidMol:o.initialNonliquidMol,exportedCO2Mol:0,totalInitialCMol:row.packet.gasCO2Mol+o.initialWetMol+o.initialNonliquidMol,
   waterKg:row.packet.waterKg,totalInitialOtherDryMol:row.packet.nonCO2DryMol,transfer:emptyTransfers(),targetDICMol:null,pHm:null};
}
function vent(s,amount,o){
 if(amount<=0)return;
 const e=amount*o.selectiveVent;s.gasCO2Mol-=e;s.exportedCO2Mol+=e;s.transfer.exportMol+=e;
}
function advance(p,row,phase,o,{solve,warmConstants}){
 const dt=row.age-p.age;
 if(!(Number.isFinite(dt)&&dt>0))throw new RangeError('nonincreasing sample age');
 const W=row.packet.waterKg;
 let s={...p,age:row.age,phase,waterKg:W,transfer:emptyTransfers(),targetDICMol:null,pHm:null};
 let wet=p.activeDICMol+p.unresolvedWetMol;
 s.activeDICMol=0;s.unresolvedWetMol=0;
 if(phase==='warm'){
   if(o.reaccess==='warm'&&s.unresolvedNonliquidMol>0){
     // Permissive re-access assumption, only once the separated stock has actually
     // become accessible by this assumed gate. Not proof it is ice or physically thawed.
     s.transfer.reaccessMol=s.unresolvedNonliquidMol;wet+=s.unresolvedNonliquidMol;s.unresolvedNonliquidMol=0;
   }
   const k=warmConstants(row.groundC,row.saltMolal);
   // One finite initial dry gas inventory; native pressure and H₂Ov are independent
   // prescribed mechanical/water forcings. Do not copy today's native carbon amount.
   const target=solve({pressureAtm:row.packet.pressureAtm,waterKg:W,waterVaporMol:row.packet.waterVaporMol,
     dissolvedSaltKg:row.packet.dissolvedSaltKg,drySaltKg:row.packet.drySaltKg,
     gasCO2Mol:s.gasCO2Mol,nonCO2DryMol:s.otherDryMol,liquidCarbonMol:wet},k);
   // Right-endpoint quadrature over the sampled interval, not resolved in-phase exposure.
   let f=o.exposurePerDay===Infinity?1:-Math.expm1(-o.exposurePerDay*dt);
   const d=(target.aqMol-wet)*f;
   const safe=Math.max(-wet,Math.min(s.gasCO2Mol,d));
   s.gasCO2Mol-=safe;s.activeDICMol=wet+safe;s.targetDICMol=target.aqMol;
   if(safe>=0)s.transfer.warmUptakeMol=safe;
   else {s.transfer.warmOutgasMol=-safe;vent(s,-safe,o);}
   // Non-equilibrium partition or a vent invalidates pH from the closed equilibrium.
   // Even equilibrium values are conditional controls; no pH is ever emitted for
   // unsupported phases or any unknown material in the isolated pool.
   if(f===1&&o.selectiveVent===0&&s.unresolvedNonliquidMol===0)s.pHm=target.pHm;
 } else {
   // No unsupported equilibrium. Two explicitly hypothetical ways a disappearing
   // solvent-associated stock can become separated from the remaining wet phase.
   // 1) closure: preserve association until exact liquid exhaustion.
   // 2) pro-rata: lose association proportionally to *net* W decrease; not a mixing
   //    law, not gross freezing/evaporation, and not identifiable from IX.
   const loss=phase==='dry'?wet:o.loss==='pro-rata'&&p.waterKg>0?wet*Math.max(0,1-W/p.waterKg):0;
   const kept=loss*o.retention,rejected=loss-kept;
   s.unresolvedWetMol=wet-loss;s.unresolvedNonliquidMol+=kept;s.gasCO2Mol+=rejected;
   s.transfer.coldIsolateMol=kept;s.transfer.coldRejectMol=rejected;
   vent(s,rejected,o);
 }
 // Test the local ledger at every sample; dry and trace are distinct. A signed
 // correction is not applied to close the ledger artificially.
 for(const n of ['gasCO2Mol','activeDICMol','unresolvedWetMol','unresolvedNonliquidMol','exportedCO2Mol','otherDryMol'])
   requireNN(s[n],n);
 if(Math.abs(sumC(s)-s.totalInitialCMol)>tiny*Math.max(1,s.totalInitialCMol))throw Error('carbon budget leak');
 if(s.otherDryMol!==p.otherDryMol)throw Error('native dry parcel reloaded');
 if(phase==='dry'&&(s.activeDICMol!==0||s.unresolvedWetMol!==0))throw Error('dry aqueous carbon');
 if(phase!=='warm'&&(s.activeDICMol!==0||s.pHm!==null||s.targetDICMol!==null))throw Error('unsupported cold chemistry');
 return s;
}
export function runCycle(rows,options,deps){
 const o=opts(options);
 if(!rows.length||typeof deps?.solve!=='function'||typeof deps?.warmConstants!=='function')throw new Error('need rows and Q24 functions');
 const out=[];let p;
 for(const row of rows){validate(row);const phase=phaseLabel(row,deps.warmConstants);
   const s=p?advance(p,row,phase,o,deps):init(row,phase,o);
   s.carbonClosureMol=sumC(s)-s.totalInitialCMol;out.push(s);p=s;}
 return out;
}
