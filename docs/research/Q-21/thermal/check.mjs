/** Q21 independent verifier. Run from this directory: node check.mjs --base ../mars-live-q20 --candidate ../mars-q21-hydrology --output ./results.json. */
import {resolve,join} from 'node:path';
import {pathToFileURL} from 'node:url';
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
const opts=Object.fromEntries(Array.from({length:Math.floor((process.argv.length-2)/2)},(_,i)=>process.argv.slice(2+2*i,4+2*i)));
const base=resolve(opts['--base']??'../mars-live-q20'), cand=resolve(opts['--candidate']??'../mars-q21-hydrology');
const sha=f=>createHash('sha256').update(readFileSync(f)).digest('hex');
const load=(root,name)=>import(pathToFileURL(join(root,'src',name)).href);
const w=JSON.parse(readFileSync(join(base,'data/world.json')));
const C=await load(base,'hydrology.js'), M=await load(cand,'hydrology.js'), W=await load(base,'world.js');
const {stepHydrologyTimed:step,vaporExchangeFractionForSeconds:frac,HYDROLOGY_SITES:sites}=M;
// Observability-only source probe: insert a counter at the unchanged fast-branch
// decision, preserve the original expression and all return objects. The actual
// candidate is still called separately and its complete outputs must match.
const raw=readFileSync(join(cand,'src/hydrology.js'),'utf8'), marker='    const frac=dir>0&&P<pEq?1:';
assert.equal(raw.split(marker).length,2,'review/reinstrument candidate if its branch changes');
const instrumented=raw.replace("'./nacl-liquidus.js'",JSON.stringify(pathToFileURL(join(cand,'src/nacl-liquidus.js')).href))
  .replace(marker,`    if(dir>0){ __stats.attempts++; const ratio=pEq/P; if(ratio>__stats.peakRatio){__stats.peakRatio=ratio;__stats.at={siteId,T,P,pEq,isLiquid};} if(P<pEq)__stats.fast++; }\n${marker}`)
  +'\nlet __stats={attempts:0,fast:0,peakRatio:0,at:null};export function takeProbe(){const result=__stats;__stats={attempts:0,fast:0,peakRatio:0,at:null};return result;}';
const probe=await import('data:text/javascript;base64,'+Buffer.from(instrumented).toString('base64'));
const world=W.createWorld(w), tDay=86_400_000, LF=.334, LV=2.500, LS=LF+LV, RV=.0004615;
const out={scope:'Numerical verification, no new forcing; no pressure or water/heat source changed. Not a physical validation.',baseHead:'480cb8af97021f72783ec83c651c8dc3b34334a1',sha:{base:sha(join(base,'src/hydrology.js')),candidate:sha(join(cand,'src/hydrology.js')),world:sha(join(base,'data/world.json'))}};
const keys=['ice','liquid','vapor','groundTempC'];
const force=(temp,pressure,siteId='valles')=>({siteId,localTempC:temp,pressureMbar:pressure,liquidus:'bodnar-1993'});
const S=(s)=>s.ice+s.liquid+s.vapor;
const H=(s,p)=>p.heatCapacityMJ*s.groundTempC+LF*s.liquid+LS*s.vapor;
const near=(a,b,tol=1e-10)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol,`${a} vs ${b}`);
const maxerr=(a,b)=>Object.fromEntries(keys.map(k=>[k,Math.abs(a[k]-b[k])]));
const getState=x=>Object.fromEntries(keys.map(k=>[k,x[k]]));
const add=(a,b)=>Object.keys(b).forEach(k=>a[k]=(a[k]??0)+b[k]);
// independent ledger on every actual call. Six gross transfers must reproduce net stock separately from latent ΔH.
function audit(a,r,p){
  const b=r.state,f=r.flows;
  near(S(b),S(a)); near(H(b,p)-H(a,p),r.diagnostics.boundaryHeatMJ,1e-9);
  near(b.ice-a.ice,-f.melt+f.freeze-f.sublimation+f.deposition);
  near(b.liquid-a.liquid,f.melt-f.freeze-f.evaporation+f.condensation);
  near(b.vapor-a.vapor,f.sublimation-f.deposition+f.evaporation-f.condensation);
  const grossLatent=LF*(f.melt-f.freeze)+LS*(f.sublimation-f.deposition)+LV*(f.evaporation-f.condensation);
  near(grossLatent,r.diagnostics.latentHeatMJ);
  for(const k of keys) assert.ok(Number.isFinite(b[k]));
  assert.ok(b.groundTempC> -273.15&&['ice','liquid','vapor'].every(k=>b[k]>=0));
  assert.ok(Object.values(f).every(x=>Number.isFinite(x)&&x>=0));
}
function advance(a,f,h,o={},method=step){
  let s={...a},heat=0,flows={},maxM=0,maxH=0;const p={...sites[f.siteId],...o};
  for(let i=0;i<24/h;i++){
    const r=method(s,f,3600*h,o);audit(s,r,p);maxM=Math.max(maxM,Math.abs(S(r.state)-S(a))); heat+=r.diagnostics.boundaryHeatMJ;add(flows,r.flows);s=r.state;maxH=Math.max(maxH,Math.abs(H(s,p)-H(a,p)-heat));
  }
  return {state:s,heat,flows,maxM,maxH};
}
const sat=(T,l=LS)=>6.11657*Math.exp((l/RV)*(1/273.16-1/(T+273.15)));
const bisect=(fn,lo,hi)=>{assert.ok(fn(lo)<=0&&fn(hi)>=0);for(let n=0;n<100;n++){const x=(lo+hi)/2;if(fn(x)>0)hi=x;else lo=x;}return (lo+hi)/2;};
function analytical(){
  const rows=[];
  // Empty finite reservoir, no phase movement even under above-freezing forcing.
  for(const [Ta,P] of [[-60,6],[12,160],[50,0]]){
    const a={ice:0,liquid:0,vapor:0,groundTempC:Ta};
    const b=step(a,force(Ta,P),43200); audit(a,b,sites.valles);assert.equal(S(b.state),0);assert.ok(Object.values(b.flows).every(v=>v===0));
  }
  // Frozen root and phase: no heat, pure ice, constant P; own root of coupled mass/sensible/latent residual.
  for(const [ice0,v0,T0,Tenv,P] of [[8,0,-55,-55,40],[7.95,.05,-55,-55,40],[1/10000,0,-45,-45,60]]){
    let a={ice:ice0,liquid:0,vapor:v0,groundTempC:T0},f=force(Tenv,P),o={saltKgM2:0,conductanceWPerK:0};
    const p={...sites.valles,...o},total=S(a),Teq=v=>T0-LS*(v-v0)/p.heatCapacityMJ,g=v=>P*v/(p.dryGasMolM2*.01801528+v)-sat(Teq(v));
    const target=g(total)<0?total:bisect(g,0,total);
    const end=target+(v0-target)*(1-p.vaporExchangeFraction),truth={vapor:end,ice:total-end,liquid:0,groundTempC:Teq(end)};
    const actual=[24,12,6,3,.75].map(h=>({h,...advance(a,f,h,o)}));
    for(const z of actual)for(const k of keys)near(z.state[k],truth[k],1e-8);
    rows.push({kind:'fixed-phase root, finite donor, insulated',input:a,f,target,truth,actual});
  }
  // Pure sensible exact solution, no phase movement.
  let a={ice:8,liquid:0,vapor:0,groundTempC:-80},f=force(-45,40),o={saltKgM2:0,vaporExchangeFraction:0};
  let p={...sites.valles,...o};let tEnd=-45+(-80+45)*Math.exp(-86400e-6*p.conductanceWPerK/p.heatCapacityMJ);
  let truth={...a,groundTempC:tEnd};for(const h of [24,12,6,3,.75]){const r=advance(a,f,h,o);for(const k of keys)near(r.state[k],truth[k]);near(r.heat,p.heatCapacityMJ*(tEnd+80));}
  rows.push({kind:'no phase, fixed boundary',truth});
  // Insulated pure fusion at fixed H; no gas exchange (instantaneous projection, even for tiny dt).
  a={ice:8,liquid:0,vapor:0,groundTempC:1};o={saltKgM2:0,vaporExchangeFraction:0,conductanceWPerK:0,heatCapacityMJ:.5};f=force(40,40);
  truth={ice:8-.5/.334,liquid:.5/.334,vapor:0,groundTempC:0};let r=step(a,f,1e-6,o);for(const k of keys)near(r.state[k],truth[k]);rows.push({kind:'instantaneous fusion even dt=1 microsecond',truth});
  for(const fday of [0,.001,.22,.30,.36,.95,1]){
    near(frac(fday,86400),fday,0);near(frac(fday,0),0,0);
    for(const n of [2,4,8,32,1440]) near(1-Math.pow(1-frac(fday,86400/n),n),fday,1e-12);
  }
  for(const invalid of [-1,0,86400.001,NaN,Infinity,'86400']) assert.throws(()=>step(a,f,invalid,o));
  // Legacy duplicated call: also analytic, demonstrably erroneous subdivision kinetics.
  a={ice:8,liquid:0,vapor:0,groundTempC:-40};f=force(-40,30);o={saltKgM2:0,conductanceWPerK:0};
  const wrong=[];for(const h of [24,12,6,3]){const got=advance(a,f,h,o,(s,c,t,over)=>C.stepHydrology(s,c,over));wrong.push({h,state:got.state});}
  rows.push({kind:'deliberately wrong use: old daily routine per substep (warm pure ice)',actual:wrong});
  return rows;
}
function continuousOracle(){
  // An explicit hypothetical continuous limit of the NORMAL pure-ice branch.
  // y=[enthalpy MJ/m², vapor kg/m²]; independent RK4, no operator splitting.
  // For a fixed condensed phase and no override, v* depends only on H, P, total.
  // This is a transport law interpretation of the existing numerical coefficient,
  // not experimental justification. Chosen test T always subfreezing; P>p_eq.
  const inputs=[{a:{ice:8,liquid:0,vapor:0,groundTempC:-55},f:force(-25,40)},
                {a:{ice:7.95,liquid:0,vapor:.05,groundTempC:-25},f:force(-60,40)}];
  const o={saltKgM2:0},p={...sites.valles,...o},lambda=-Math.log1p(-p.vaporExchangeFraction)/86400;
  return inputs.map(({a,f})=>{
    const total=S(a),P=f.pressureMbar,temp=(h,v)=>(h-LS*v)/p.heatCapacityMJ;
    function g(h,v){return P*v/(p.dryGasMolM2*.01801528+v)-sat(temp(h,v));}
    function rhs([h,v]){
      const T=temp(h,v);assert.ok(T<0&&P>sat(T));
      const vstar=g(h,total)<0?total:bisect(x=>g(h,x),0,total);
      return [p.conductanceWPerK*1e-6*(f.localTempC-T),lambda*(vstar-v)];
    }
    function rk4(dt){let q=[H(a,p),a.vapor];const shift=(v,k,t)=>v.map((x,i)=>x+t*k[i]);
      for(let j=0;j<86400/dt;j++){
        const k1=rhs(q),k2=rhs(shift(q,k1,dt/2)),k3=rhs(shift(q,k2,dt/2)),k4=rhs(shift(q,k3,dt));
        q=q.map((x,i)=>x+dt/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]));
      }
      return {ice:total-q[1],liquid:0,vapor:q[1],groundTempC:temp(...q)};
    }
    const t120=rk4(120),t60=rk4(60),t30=rk4(30);
    for(const k of keys)near(t60[k],t30[k],1e-9);
    const compare=[24,12,6,3,1.5,.75].map(h=>{const r=advance(a,f,h,o);return {h,state:r.state,absErrors:maxerr(r.state,t30)};});
    for(let i=1;i<compare.length;i++)for(const k of ['ice','vapor','groundTempC'])assert.ok(compare[i].absErrors[k]<compare[i-1].absErrors[k]);
    return {input:a,forcing:f,reference:{...t30},timeRefinements:{'120s-60s':maxerr(t120,t60),'60s-30s':maxerr(t60,t30)},compare};
  });
}
function fast(){
  // Pressure deliberately straddles the guard. Use pure ice with insufficient P
  // to retain exposed water and H/T constant during initial thermal transfer.
  const a={ice:8,liquid:0,vapor:0,groundTempC:-30},o={saltKgM2:0,conductanceWPerK:0};const T=a.groundTempC,peq=sat(T); let rows=[];
  for(const mult of [1-1e-7,1,1+1e-7]){
    const b=force(T,peq*mult); const doses=[];
    for(const h of [24,12,6,3,.01,1e-6/3600]){const r=step(a,b,h*3600,o);audit(a,r,{...sites.valles,...o});doses.push({seconds:h*3600,vapor:r.state.vapor,T:r.state.groundTempC});}
    rows.push({pressure:peq*mult,mult,doses});
  }
  // On both sides finite stocks and signed latent are preserved, but no limit dt→0 on the low-P side.
  // At P=0 all condensed phase may vanish within one arbitrarily short step while sensible heat is available.
  const corner=step(a,force(T,0),1e-6,o);audit(a,corner,{...sites.valles,...o});
  // Known zero vapor rate must fully disable both normal and fast transfer.
  assert.deepEqual(step(a,force(T,0),1e-6,{...o,vaporExchangeFraction:0}).state,a);
  assert.ok(rows[0].doses.at(-1).vapor>1e-3&&rows[2].doses.at(-1).vapor<1e-9);
  return {satIceMbar:peq,rows,zeroPressure:corner};
}
out.oracle=analytical();out.continuousNormalPhaseOracle=continuousOracle();out.fast=fast();
const hours=[24,12,6,3,1.5,.75];
const count=+opts['--days']||687;
function makeAgg(a){return {maxM:0,maxH:0,heat:0,flows:{},stats:{},probe:{attempts:0,fast:0,peakRatio:0,peak:null},s:{...a},enthalpy0:0,series:[]};}
const aggs=new Map(),initial=world.sample(world.epoch);let rows=[];const days=Array.from({length:count+1},(_,d)=>world.sample(world.epoch+d*tDay));
for(const [i,g] of W.SITES.entries()){
  const gamma=sites[g.id],start=getState(initial.hydrology.sites[i]);const maps=Object.fromEntries(hours.map(h=>[h,makeAgg(start)]));
  for(const m of Object.values(maps))m.enthalpy0=H(m.s,gamma);
  for(const h of hours)maps[h].series.push({...start});
  function stats(s,stats,day){
    for(const key of ['vapor','liquid']){let max=stats[`${key}Max`]??{value:-1};if(!(max.value>=s[key])) stats[`${key}Max`]={value:s[key],day};}
    const exposed=Math.max(0,s.liquid-gamma.poreRetentionKgM2),coverage=Math.min(gamma.maxWetFraction,exposed/gamma.filmDepthKgM2);
    for(const [k,v] of [['condensed_liquid',s.liquid>=1e-6],['exposed',exposed>1e-6],['wet_2_5pct',coverage>=.025]])if(v){stats[k+'_first']??=day; stats[k+'_last']=day;stats[k+'_n']=(stats[k+'_n']??0)+1;}
  }
  for(let d=0;d<count;d++){
    const s=days[d],d1=days[d+1];const r=s.daily.regions[i],f=force(r.localTemp,r.localPressureMbar,g.id);
    // exact input from canonical computed daily forcing, no subday synthesis.
    const a=getState(s.hydrology.sites[i]),b=getState(d1.hydrology.sites[i]);
    // Strict 24 h identity including diagnostics and gross phase flows with previous code.
    assert.deepEqual(step(a,f,86400),C.stepHydrology(a,f));
    for(const h of hours){const m=maps[h];
      const z=advance(m.s,f,h,{},(a,forcing,dt,over)=>{let r=step(a,forcing,dt,over),q=probe.stepHydrologyTimed(a,forcing,dt,over);assert.deepEqual(r,q);return r;});
      const point=probe.takeProbe(); m.probe.attempts+=point.attempts;m.probe.fast+=point.fast;
      if(point.peakRatio>m.probe.peakRatio){m.probe.peakRatio=point.peakRatio;m.probe.peak={fromDay:d,...point.at};}
      m.s=z.state;m.maxM=Math.max(m.maxM,z.maxM,Math.abs(S(m.s)-S(start)));m.heat+=z.heat;add(m.flows,z.flows);m.maxH=Math.max(m.maxH,z.maxH,Math.abs(H(m.s,gamma)-m.enthalpy0-m.heat));stats(m.s,m.stats,d+1);m.series.push({...m.s});}
    // Day 24 is canonical, not retuned. At an exact stored boundary, interpolation must be irrelevant.
    for(const k of keys)near(maps[24].s[k],b[k],1e-11);
    if([0,7,30,67,180,365,686].includes(d))rows.push({site:g.id,day:d,forcing:f,canonical:b,oneDay:hours.map(h=>({h,...advance(a,f,h)}))});
  }
  aggs.set(g.id,maps);
}
function diff(a,b){
  const out={};for(const k of keys){let best={abs:-1};for(let d=0;d<a.length;d++){const delta=a[d][k]-b[d][k];if(Math.abs(delta)>best.abs)best={abs:Math.abs(delta),signed:delta,day:d};}out[k]=best;}
  return out;
}
function endPoints(m){let {series,enthalpy0,...x}=m;return x;}
out.replay={days:count,hours,probe:'diagnostic fast-branch attempts per substep, verified byte-identical result of instrumented and actual candidate calls',boundaries:'VIII integer days only, repeated endpoint T/P inside each day',singleDay:rows,sites:Object.fromEntries([...aggs].map(([id,maps])=>[id,{initial:maps[24].series[0],runs:Object.fromEntries(hours.map(h=>[h,endPoints(maps[h])])),differences:Object.fromEntries(hours.slice(0,-1).map((h,i)=>[`${h}-${hours[i+1]}`,diff(maps[h].series,maps[hours[i+1]].series)])),againstFinest:Object.fromEntries(hours.slice(0,-1).map(h=>[h,diff(maps[h].series,maps[hours.at(-1)].series)]))}]))};
// Explicitly re-start the worst days found from the archived opening state; marked post-hoc diagnostics.
out.replay.worstDayRestarts=Object.entries(out.replay.sites).map(([id,q])=>{
 const idx=W.SITES.findIndex(x=>x.id===id),d1=q.againstFinest[24].liquid.day,d=Math.max(0,d1-1);
 const a=getState(days[d].hydrology.sites[idx]),r=days[d].daily.regions[idx],f=force(r.localTemp,r.localPressureMbar,id);
 return {id,selectedBy:'largest cumulative 24 vs 0.75-hour liquid discrepancy',fromAge:d,toAge:d+1,a,f,restarts:hours.map(h=>({h,...advance(a,f,h)}))};
});
// Calendar-tail branch guard audit on the canonical 24-hour stored state only.
// This is read-only, not a 0.75-hour replay for the rest of the century.
const last=+opts['--guard-tail-last']||count;
if(last>count){
 const tail=Object.fromEntries(W.SITES.map(g=>[g.id,{fast:0,attempts:0,peakRatio:0,peak:null}]));
 for(let d=count;d<last;d++){
   const a=world.sample(world.epoch+d*tDay); for(const [i,g] of W.SITES.entries()){
    const f=force(a.daily.regions[i].localTemp,a.daily.regions[i].localPressureMbar,g.id),st=getState(a.hydrology.sites[i]);
    const s=probe.stepHydrologyTimed(st,f,86400);assert.deepEqual(s,C.stepHydrology(st,f));
    const point=probe.takeProbe(),p=tail[g.id];p.fast+=point.fast;p.attempts+=point.attempts;if(point.peakRatio>p.peakRatio){p.peakRatio=point.peakRatio;p.peak={fromDay:d,...point.at};}
   }
 }
 out.canonical24hTail={fromAge:count,toAge:last,scope:'fast-branch audit, only original 24h; no conclusions about fine runs in this tail',sites:tail};
}
const res=JSON.stringify(out,null,2)+'\n';if(opts['--output'])writeFileSync(opts['--output'],res);else console.log(res);
