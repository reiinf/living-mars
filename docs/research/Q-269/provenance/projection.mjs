/** Narrow observable projection of Q266/Q252-safe existing UI. Exact retained
 * numbers/strings/booleans/null; no rounding, no invented fields, no physics. */
const pick=(o,keys)=>o==null?o:Object.fromEntries(Object.keys(o).filter(k=>keys.includes(k)).map(k=>[k,o[k]]));
const map=(o,fn)=>o==null?o:Object.fromEntries(Object.entries(o).map(([k,v])=>[k,fn(v,k)]));
const replace=(o,k,v)=>{if(o!=null&&Object.hasOwn(o,k))o[k]=v;};
export function projectState(s){
 const out={...s};
 // laboratory.renderChemistry + chemistryInventoryContext. No UI reads redox,
 // nutrient ledger internals, gas moles or donor quantities.
 if(s.geochemistry!=null){const g=pick(s.geochemistry,['sites']);g.sites=s.geochemistry.sites.map(c=>{
  const v=pick(c,['siteId','waterActivity','dissolvedSaltKgM2','saltMassFraction','saltMolKgWater','liquidState','pH','gasPartialsMbar','photons','elements']);
  replace(v,'photons',pick(c.photons,['upperWm2','surfaceWm2','poreWm2']));replace(v,'elements',map(c.elements,e=>pick(e,['gasSpecies'])));return v;
 });out.geochemistry=g;}
 // laboratory.renderAtmosphere, comparison, journal: no UI uses raw carried mass state.
 if(s.atmosphere!=null){const a=s.atmosphere,v=pick(a,['fromDay','diagnostics','flows','escapeMethod']),d=pick(a.diagnostics,['meanMolarMass','species','totals','oxygenBindingRemainingMbarEq']);
  replace(d,'species',map(a.diagnostics?.species,e=>pick(e,['weightMbarEq','partialMbar','moleFraction'])));replace(d,'totals',pick(a.diagnostics?.totals,['deep','bound','escaped']));replace(v,'diagnostics',d);
  if(a.escapeMethod!=null){const e=pick(a.escapeMethod,['id','fromDay','diagnostics']);replace(e,'diagnostics',pick(a.escapeMethod.diagnostics,['actualKgS']));replace(v,'escapeMethod',e);}out.atmosphere=v;
 }
 // Hydrology display, observation, causes, ground slice and exact heat audit.
 if(s.hydrology!=null){out.hydrology={...s.hydrology,sites:s.hydrology.sites.map(h=>{const v={...h};replace(v,'numericalBoundary',pick(h.numericalBoundary,['temperatureC','pressureMbar']));replace(v,'diagnostics',pick(h.diagnostics,['localPressureMbar','meltPointC','waterActivity','poreRetainedKgM2','exposedLiquidKgM2','coverage','vaporPartialMbar','saltTotal','saltDissolved','reason','localTempC']));return v;})};}
 return out;
}
export function projectWindows(w){
 // chartGeometry only uses liquid and row.ms; trace threshold uses outside;
 // selected final row labels/square use all current reading fields.
 return map(w,a=>a.map(win=>({...win,rows:win.rows.map((r,i)=>i===win.rows.length-1?r:{...r,reading:pick(r.reading,['liquid','outside'])})})));
}
export function projectInterval(r){
 const x=pick(r,['start','end','utcStart','utcEnd','modelMs','clipped','atHorizon','global','heat','early','gas','water']);
 replace(x,'early',pick(r.early,['gasAdded']));
 if(r.gas!=null){const a=pick(r.gas,['from','supplied','escaped','bound','escapeParts','oxygenBound','oxygenEscaped','partial']);replace(x,'gas',a);}
 if(r.water!=null){const w=pick(r.water,['from','fullSteps','columns']);w.columns=r.water.columns.map(c=>{const v=pick(c,['site','phases','flows']);v.phases=map(c.phases,(p,k)=>pick(p,k==='liquid'?['start','end','min','max','maxAt']:['start','end']));return v});replace(x,'water',w);}
 return x;
}
export function projectRow(r){return {modelMs:r.modelMs,utcMs:r.utcMs,s:projectState(r.s),interval:projectInterval(r.interval),windows:projectWindows(r.windows)}}
