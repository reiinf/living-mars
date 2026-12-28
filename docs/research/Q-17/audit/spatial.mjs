// Independent, predeclared Q17 optical spatial-position challenge (not a mass inversion).
const sum=a=>a.reduce((z,x)=>z+x,0),mean=a=>sum(a)/a.length;
const secIndex=(ss,lo,west)=>ss.findIndex(s=>(s.bandIndex===6?-60:s.bandIndex===7?-55:NaN)===lo&&((s.lonEastDeg+345)%360)===west);
const clean=x=>Number.isFinite(x)?x:null;
export function seasonalPresence(data,key,t){
 const c=data.cases[key],ls=data.Ls;if(!c?.m15)throw Error('afternoon mass unavailable');
 const n=Array.from({length:36},()=>Array(24).fill(0)),yes=n.map(a=>[...a]);
 for(let d=0;d<ls.length;d++){const b=Math.floor((((ls[d]%360)+360)%360)/10);for(let i=0;i<24;i++){
   const m=c.m15[d][i];if(m===null)continue;if(!Number.isFinite(m)||m<0)throw Error('afternoon mass invalid');n[b][i]++;yes[b][i]+=m>t;
 }}return yes.map((a,b)=>a.map((v,i)=>n[b][i]?v/n[b][i]:null));
}
export function scorePairs(rows){
 if(!rows.length)return {n:0,MAE:null,RMSE:null,withinBeltSeasonMAE:null,withinBeltSeasonRMSE:null};
 const r=rows.map(({o,p})=>p-o),groups=new Map();for(const e of rows){const a=groups.get(e.g)??[];a.push(e);groups.set(e.g,a);}
 let v=[];for(const a of groups.values()){
  // Singletons have no geographical contrast; require four sampled longitude sectors (>=120° support count, not necessarily contiguous).
  if(a.length<4)continue;const ob=mean(a.map(x=>x.o)),mb=mean(a.map(x=>x.p));for(const e of a)v.push((e.p-mb)-(e.o-ob));
 }const dist=a=>a.length?{mae:mean(a.map(Math.abs)),rmse:Math.sqrt(mean(a.map(x=>x*x)))}:{mae:null,rmse:null};const dd=dist(v),d=dist(r);
 return {n:rows.length,nWithin:v.length,nClusters:groups.size,MAE:d.mae,RMSE:d.rmse,meanModelMinusObserved:mean(r),withinBeltSeasonMAE:dd.mae,withinBeltSeasonRMSE:dd.rmse};
}
export function opticalAudit(data,obs,{keys=['C1','Cmean','C3'],thresholds=[0,.1,1,10],minimumSubcells=0}={}){
 const raw=Array.isArray(obs)?obs:obs.rows??obs.cells;if(!Array.isArray(raw))throw Error('CRISM rows missing');const rows=[];const seen=new Set();
 for(const a of raw){if(a.localHour!==15||a.lon1E!==a.lon0E+30||a.lat1!==a.lat0+5||a.Ls1!==a.Ls0+10)throw Error('mismatched observation geometry');
 const i=secIndex(data.sectors,a.lat0,a.lon0E),b=a.Ls0/10;if(i<0||!Number.isInteger(b)||b<0||b>=36)throw Error('unmatched cell');const id=b+':'+i;if(seen.has(id))throw Error('duplicate CRISM cell');seen.add(id);
 if(a.pMean===null||a.nValid===0||minimumSubcells>0&&!(a.nSubcells>=minimumSubcells))continue;if(!(a.nValid>0)||!Number.isFinite(a.pMean)||a.pMean<0||a.pMean>1)throw Error('invalid CRISM probability, no data is not zero');rows.push({b,i,g:b+':'+a.lat0,o:a.pMean});}
 let out={};for(const t of thresholds){const surfaces=Object.fromEntries(keys.map(k=>[k,seasonalPresence(data,k,t)])),support=rows.filter(({i,b})=>keys.every(k=>surfaces[k][b][i]!==null));out[t]={};
 for(const k of keys){let p=surfaces[k];const scored=scorePairs(support.map(e=>({...e,p:p[e.b][e.i]})));
 // Rotate model field (not valid-observation mask) around each latitude by all integer 30° offsets; for paired diagnostics retain only records with every rotated cell available.
 const both=support.filter(e=>Array.from({length:12},(_,s)=>p[e.b][Math.floor(e.i/12)*12+(e.i%12+s)%12]!==null).every(Boolean));
 const rot=Array.from({length:12},(_,s)=>scorePairs(both.map(e=>({...e,p:p[e.b][Math.floor(e.i/12)*12+(e.i%12+s)%12]}))).withinBeltSeasonRMSE);
 out[t][k]={...scored,rigidRotationCommonRows:both.length,withinRmseAtShift0To11:rot,countShift0StrictlyBetterThanOf11:rot[0]===null?null:rot.slice(1).filter(x=>x!==null&&rot[0]<x-1e-12).length};}}
 return {comparison:'CRISM retrieved visible CO2 occurrence probability vs time-fraction of sector afternoon frost mass > fixed threshold. Different measures; cells get equal weight and only observed support. Within-latitude/season removes common-mode seasonality; rotation rank descriptive only (12 circular arrangements, not 864 independent tests).',minimumSubcells,counts:{totalPotential:24*36,validObservedRows:rows.length},byThreshold:out};
}
