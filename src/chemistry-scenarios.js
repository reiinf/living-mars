// Q04: finite closed-column abiotic bookkeeping, OFFLINE ONLY. A formula/phase
// carrier is not a nutrient, a redox pair is not an energy source without data.
// Independent of the world tick. No rates, equilibrium, biological gates or heat.
const rows={
 C:['Углерод','CO₂ атмосферы и органический углерод в древних отложениях Гейла','Eigenbrode et al. (2018), SAM','https://doi.org/10.1126/science.aas9185','Газ и связанный углерод не равны растворённому запасу или доступному питанию.'],
 N:['Азот','Азотсодержащие соединения, эквивалентные нитрату, в пробах кратера Гейла','Stern et al. (2015), SAM','https://doi.org/10.1073/pnas.1420932112','Молекулярный N₂ и нитрат имеют разные химические свойства; их обмен неизвестен.'],
 P:['Фосфор','Вероятные фторапатиты в части пород кратера Гейла','Forni et al. (2015), ChemCam','https://doi.org/10.1002/2014GL062742','Состав минерала, скорость растворения и количество растворённого фосфора в нашей колонке неизвестны.'],
 S:['Сера','Различные сульфатные фазы в породах Vera Rubin Ridge','Rampe et al. (2020), CheMin','https://doi.org/10.1029/2019JE006306','Сера в сульфате и в восстановленных соединениях не взаимозаменяема.'],
 Fe:['Железо','Различные железосодержащие фазы, в том числе гематит, в породах Vera Rubin Ridge','Rampe et al. (2020), CheMin','https://doi.org/10.1029/2019JE006306','Минеральный запас не определяет количество реакционно-доступного Fe(II)/Fe(III).']
};
// Return real-world analogues separately from gas carrier names in the supplied
// *selected* snapshot. No observations of a real site are imported into the world.
export function chemistryInventoryContext(geochemistry=null){
  return {scope:'reference-only',observed:geochemistry?.elements!=null,rows:Object.entries(rows).map(([element,[label,realMarsCarrier,sourceTitle,sourceUrl,limitation]])=>({
    element,label,localGasSpecies:geochemistry?.elements?.[element]?.gasSpecies?.slice()??null,
    localAvailableMolM2:null,realMarsCarrier,sourceTitle,sourceUrl,limitation
  })),localRedoxAvailable:null,localChemicalEnergyJm2:null};
}
const carrier=(phase,charge,atoms)=>Object.freeze({phase,charge,atoms:Object.freeze(atoms)});
// mol species (or mol mineral formula units) per m² of ONE assumed column.
// FeO and FeS are idealised formula endmembers rather than measured Martian phases;
// Ca3(PO4)2 is a bookkeeping phosphate analogue, NOT an identified apatite phase.
export const CARRIERS=Object.freeze({
  co2g:carrier('gas',0,{C:1,O:2}),cog:carrier('gas',0,{C:1,O:1}),o2g:carrier('gas',0,{O:2}),n2g:carrier('gas',0,{N:2}),
  feo:carrier('solid',0,{Fe:1,O:1}),fe2o3:carrier('solid',0,{Fe:2,O:3}),fes:carrier('solid',0,{Fe:1,S:1}),
  calcite:carrier('solid',0,{Ca:1,C:1,O:3}),orthophosphate:carrier('solid',0,{Ca:3,P:2,O:8}),calciumNitrate:carrier('solid',0,{Ca:1,N:2,O:6}),calciumSulfate:carrier('solid',0,{Ca:1,S:1,O:4}),
  hplus:carrier('aqueous',1,{H:1}),ca2:carrier('aqueous',2,{Ca:1}),hco3:carrier('aqueous',-1,{H:1,C:1,O:3}),
  hpo4:carrier('aqueous',-2,{H:1,P:1,O:4}),no3:carrier('aqueous',-1,{N:1,O:3}),no2:carrier('aqueous',-1,{N:1,O:2}),
  fe2:carrier('aqueous',2,{Fe:1}),so4:carrier('aqueous',-2,{S:1,O:4}),
  cl:carrier('aqueous',-1,{Cl:1}),na:carrier('aqueous',1,{Na:1}),h2o:carrier('aqueous',0,{H:2,O:1})
});
const reaction=(requiresLiquid,redox,electronsPerExtent,nu)=>Object.freeze({requiresLiquid,redox,electronsPerExtent,nu:Object.freeze(nu)});
// Integer stoichiometry. Requesting extent tests its resource ceiling, not
// kinetic feasibility or occurrence. Electron transfer is internal bookkeeping.
export const ABIOTIC_REACTIONS=Object.freeze({
  ironOxidation:reaction(false,true,4,{feo:-4,o2g:-1,fe2o3:2}), // 4 Fe(II) -> 4 Fe(III)
  carbonOxidation:reaction(false,true,4,{cog:-2,o2g:-1,co2g:2}), // 2 C(+II) -> 2 C(+IV)
  sulfideOxidation:reaction(true,true,8,{fes:-1,o2g:-2,fe2:1,so4:1}), // S(-II) -> S(+VI)
  nitrateReduction:reaction(true,true,2,{cog:-1,no3:-1,co2g:1,no2:1}), // formal CO/NO3 coupling
  carbonateRelease:reaction(true,false,0,{calcite:-1,hplus:-1,ca2:1,hco3:1}),
  phosphateRelease:reaction(true,false,0,{orthophosphate:-1,hplus:-2,ca2:3,hpo4:2}),
  nitrateRelease:reaction(true,false,0,{calciumNitrate:-1,ca2:1,no3:2}),
  sulfateRelease:reaction(true,false,0,{calciumSulfate:-1,ca2:1,so4:1})
});
const KEYS=Object.keys(CARRIERS), ELEMENTS=[...new Set(KEYS.flatMap(k=>Object.keys(CARRIERS[k].atoms)))];
const nonnegative=(name,x)=>{if(!Number.isFinite(x)||x<0)throw new RangeError(name+': expected finite nonnegative number');return x;};
const finite=(name,x)=>{if(!Number.isFinite(x))throw new RangeError(name+': expected finite number');return x;};
const entries=Object.entries;
const checkKeys=(object,allowed)=>{
 if(!object||typeof object!=='object'||Array.isArray(object)||Object.keys(object).some(k=>!allowed.includes(k)))throw new TypeError('Unknown or invalid inventory field');
};
/** EXPLICIT hypothetical initialization: absent carriers are known ZERO solely in this experiment. */
export function closedScenarioColumn(overrides){
 checkKeys(overrides,KEYS);
 return Object.fromEntries(KEYS.map(k=>[k,nonnegative(k,Object.hasOwn(overrides,k)?overrides[k]:0)]));
}
function validateInventory(stock){
 checkKeys(stock,KEYS);if(Object.keys(stock).length!==KEYS.length)throw new TypeError('All scenario stocks must be explicit, including known zeros');
 for(const k of KEYS)nonnegative(k,stock[k]);
}
export function chemicalLedger(stock){
 validateInventory(stock);
 const byElement=Object.fromEntries(ELEMENTS.map(e=>[e,{gas:0,solid:0,aqueous:0,total:0}]));
 let charge=0;
 for(const k of KEYS){const {phase,atoms,charge:q}=CARRIERS[k],n=stock[k];charge=finite('charge',charge+n*q);
  for(const [e,v] of entries(atoms)){const amount=n*v;byElement[e][phase]=finite(e,byElement[e][phase]+amount);byElement[e].total=finite(e,byElement[e].total+amount);}
 }
 return {byElement,chargeMolEquivalentsM2:charge};
}
export function stoichiometryCheck(reactionId){
 const r=ABIOTIC_REACTIONS[reactionId];if(!Object.hasOwn(ABIOTIC_REACTIONS,reactionId))throw new TypeError('Unknown reaction');
 let charge=0;const atoms=Object.fromEntries(ELEMENTS.map(e=>[e,0]));
 for(const [k,n] of entries(r.nu)){charge+=n*CARRIERS[k].charge;for(const [e,v] of entries(CARRIERS[k].atoms))atoms[e]+=n*v;}
 return {charge,atoms,balanced:charge===0&&Object.values(atoms).every(v=>v===0)};
}
// Thermodynamic *bookkeeping only*: supplied Gibbs free energy of a reaction at
// explicitly assumed chemical activities and temperature, constant or averaged
// over the extent; varying chemical activities would require integration. Not enthalpy/heat;
// no prediction of reaction velocity or extraction efficiency. Unknown != zero.
export function conditionalFreeEnergy(extentMolM2,deltaGJPerMolReaction=null){
 const extent=nonnegative('extent',extentMolM2);
 if(deltaGJPerMolReaction==null)return {deltaGJm2:null,reversibleWorkCeilingJm2:null,reversibleInputFloorJm2:null};
 const delta=finite('free energy',extent*finite('molar Gibbs free energy',deltaGJPerMolReaction));
 return {deltaGJm2:delta,reversibleWorkCeilingJm2:Math.max(0,-delta),reversibleInputFloorJm2:Math.max(0,delta)};
}
/**
 * Conservative allocation of REQUESTED extents. No newly made product may
 * participate in the same step. Shared reactants are proportionally rationed
 * from opening stocks; this may leave reagents unused (not optimal allocation).
 * requiresLiquid is an explicit scenario condition, not inferred from climate.
 * No claim the reactions occur; no pH equilibrium, release rate, phase model,
 * spontaneity or actual energy extraction. No mutation of world or arguments.
 */
export function allocateClosedReactions(opening,requests,{liquidContact}={}){
 validateInventory(opening);checkKeys(requests,Object.keys(ABIOTIC_REACTIONS));
 if(typeof liquidContact!=='boolean')throw new TypeError('Declare liquid contact for the scenario');
 // A neutral column must explicitly contain counterions; no hidden net charge.
 const before=chemicalLedger(opening),scale=KEYS.reduce((a,k)=>a+Math.abs(opening[k]*CARRIERS[k].charge),0);
 if(Math.abs(before.chargeMolEquivalentsM2)>1e-12*Math.max(1,scale))throw new RangeError('Opening charge is not balanced');
 const demand=Object.fromEntries(KEYS.map(k=>[k,0])), planned=Object.fromEntries(Object.keys(ABIOTIC_REACTIONS).map(id=>{
  const amount=nonnegative(id,Object.hasOwn(requests,id)?requests[id]:0),r=ABIOTIC_REACTIONS[id];
  const permitted=!r.requiresLiquid||(liquidContact&&opening.h2o>0), eligible=permitted?amount:0;
  for(const [k,n] of entries(r.nu))if(n<0)demand[k]=finite(k,demand[k]-n*eligible);
  return [id,{requestedExtentMolM2:amount,eligibleExtentMolM2:eligible,phaseBlocked:!permitted&&amount>0}];
 }));
 const ration=Object.fromEntries(KEYS.map(k=>[k,demand[k]>0?Math.min(1,opening[k]/demand[k]):1]));
 const consumed=Object.fromEntries(KEYS.map(k=>[k,0])),formed=Object.fromEntries(KEYS.map(k=>[k,0]));
 let electrons=0;
 for(const [id,p] of entries(planned)){
  const r=ABIOTIC_REACTIONS[id],factor=Math.min(...entries(r.nu).filter(([,n])=>n<0).map(([k])=>ration[k]));
  const extent=p.eligibleExtentMolM2*factor;
  p.allocatedExtentMolM2=extent;p.electronTransferMolM2=finite(id,r.electronsPerExtent*extent);
  electrons=finite('electron transfer',electrons+p.electronTransferMolM2);
  for(const [k,n] of entries(r.nu)){if(n<0)consumed[k]=finite(k,consumed[k]-n*extent);else formed[k]=finite(k,formed[k]+n*extent);}
 }
 const closing=Object.fromEntries(KEYS.map(k=>{
  const remaining=opening[k]-consumed[k];if(remaining< -1e-12*Math.max(1,opening[k]))throw new RangeError('Overspent '+k);
  return [k,finite(k,Math.max(0,remaining)+formed[k])];
 }));
 return {scope:'offline-stoichiometric-envelope',closing,planned,consumed,formed,totalInternalElectronTransferMolM2:electrons,before,after:chemicalLedger(closing),
  localActualDeltaGJm2:null,heatToWorldJm2:null};
}
