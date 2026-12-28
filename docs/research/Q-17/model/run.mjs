import fs from 'node:fs'; import path from 'node:path'; import {gunzipSync,gzipSync} from 'node:zlib'; import {createHash} from 'node:crypto'; import {pathToFileURL,fileURLToPath} from 'node:url';
import {project,DAY,SOL,RAD,AREA,L,G,dailySun,subSolar,flux,tf} from './radiation.mjs';import {newColumn,step,thickness} from './column.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),sum=a=>a.reduce((s,x)=>s+x,0),min=a=>Math.min(...a),max=a=>Math.max(...a),mean=a=>sum(a)/a.length,sha=b=>createHash('sha256').update(b).digest('hex');
export const readFixture=()=>{const r=gunzipSync(fs.readFileSync(path.join(here,'forcing.json.gz')));if(sha(r)!=='d954ab3032bb974683d0cd8e92a1c204f9971f448ae93cfc45ef76056d748998')throw Error('forcing SHA changed');return JSON.parse(r);};
const precision=x=>x===null?null:Math.round(x*1e7)/1e7;
function caseOpts(mode){return [
 {name:'I0',grid:0,n:1,mode:'none'}, {name:'C0',grid:1,n:1,mode:'none'},{name:'C1',grid:1,n:48,mode:'none'},
 {name:'C2',grid:1,n:1,mode:'all'}, {name:'C3',grid:1,n:48,mode:'all'},{name:'Cmean',grid:1,n:48,mode:'mean'},
 {name:'Ponly',grid:1,n:48,mode:'p'}, {name:'Aonly',grid:1,n:48,mode:'a'}, {name:'Ionly',grid:1,n:48,mode:'i'},
 {name:'C3phase',grid:1,n:48,phase:6,mode:'all'}, {name:'C3halfstep',grid:1,n:96,mode:'all'},
 {name:'C3halfgrid',grid:2,n:48,mode:'all'}, {name:'C3halfgridstep',grid:2,n:96,mode:'all'},
 {name:'C3NoP',grid:1,n:48,mode:'allNoP'},{name:'C3Href',grid:1,n:48,mode:'fixedH'},
 {name:'Cflat48',grid:1,n:48,flat:true,mode:'none'},{name:'Mflat48',grid:1,n:48,flat:true,mode:'all'},
 {name:'C3skin03',grid:1,n:48,depth:.03,mode:'all'},{name:'C3skin06',grid:1,n:48,depth:.06,mode:'all'},
 {name:'C3hardNight',grid:1,n:48,mode:'all',hardNight:true}].filter(v=>!mode||mode.includes(v.name));}
function avgInBand(s,bi,k){const v=s.filter(t=>t.bandIndex===bi);return sum(v.map(t=>t[k]*t.bandWeight));}
function build(f,sectors,opt){
 const d=Object.assign({phase:0},opt);d.sectors=sectors.map((m,i)=>{
  const band=m.bandIndex-6,base=f.bands[band],materialA=['all','mean','a','allNoP','fixedH'].includes(d.mode),materialI=['all','mean','i','allNoP','fixedH'].includes(d.mode);
  const a=materialA?(d.mode==='mean'?avgInBand(sectors,m.bandIndex,'ab'):m.ab):.3,I=materialI?(d.mode==='mean'?avgInBand(sectors,m.bandIndex,'I'):m.I):100;
  const pf=['p','all','fixedH'].includes(d.mode)?m.pFactorRelative:1;
  return {band,i,lonIndex:i%12,w:m.weight,ab:a,I,pf,hf:d.mode==='fixedH'?1:pf,c:newColumn(base.openingGround,base.openingMass,{grid:d.grid,inertia:I,dt:DAY/d.n,materialDepth:d.depth??.12})};
 });d.gas0=f.gas0KgGlobalM2;d.gas=d.gas0;d.total0=d.gas+f.otherIce0KgGlobalM2+sum(d.sectors.map(t=>t.w*t.c.m));
 d.b={maxMassResidual:0,maxSurfaceResidualJm2:0,maxLocalCumulativeResidualJm2:0,maxZonalMeanInputWm2:0,maxC0RefMassError:null,maxC0RefTsError:null,minGasKgM2:d.gas,maxImpliedPressureDeltaMbar:0,perSectorResidual:Array(24).fill(0),phaseCondKgGlobalM2:0,phaseSublKgGlobalM2:0,solarJglobal:0,lwJglobal:0,sensibleJglobal:0,phaseSensibleJglobal:0,latentJglobal:0,groundJglobal:0,iceSensibleJglobal:0,weightedResidualJm2:0,m15Missing:0,topCellThicknessM:d.sectors[0].c.dzTop};
 d.rows={m:[],m15:[],T02:[],T14:[],shadowGasKgM2:[],regionalIncomingWm2:[],diurnalMaxT:[],diurnalMinT:[]};d.area=sum(d.sectors.map(t=>t.w));return d;
}
function enforceSectors(f,geo){const maps=[...geo.sectors].sort((a,b)=>a.bandIndex-b.bandIndex||a.lonEastDeg-b.lonEastDeg);
 if(maps.length!==24)throw Error('expected two bands ×12 sectors');
 return maps.map((m,i)=>{const F=f.bands[m.bandIndex-6];if(!F||m.bandIndex!==6+Math.floor(i/12)||Math.abs(m.lonEastDeg-(15+30*(i%12)))>1e-8||Math.abs(m.bandWeight-1/12)>1e-12||Math.abs(m.globalAreaFraction-F.meta.w/12)>1e-12||!(m.pFactorRelative>0))throw Error('sector geometry '+i);
  const mix=(v,c,orig)=>{if(!(c>=0&&c<=1)||((v===null||!Number.isFinite(v))&&c>0))throw Error('unsupported map coefficient');return (c>0?v*c:0)+(1-c)*orig;};
  return {...m,ab:mix(m.bareAlbedo,m.bareAlbedoCoverage,.3),I:mix(m.thermalInertia,m.thermalInertiaCoverage,100),weight:m.globalAreaFraction};
 });
}
export function run({geo,selection=null,forcing=readFixture(),nDays=687}){
 if(!Number.isInteger(nDays)||nDays<1||nDays>687)throw Error('nDays must be 1..687');
 const unknown=(selection??[]).filter(n=>!caseOpts(null).some(c=>c.name===n));if(unknown.length)throw Error('unknown Q17 case: '+unknown.join(','));
 const f=forcing,ss=enforceSectors(f,geo);for(const bi of [6,7])if(Math.abs(avgInBand(ss,bi,'pFactorRelative')-1)>1e-10)throw Error('non-conservative input pressure factors');
 const cfgs=caseOpts(selection).map(opt=>build(f,ss,opt)),rowsI0=[],daySecs=DAY;
 for(let day=0;day<nDays;day++){
  const cache=new Map();
  for(const z of cfgs){
   const {n,phase,b}=z,dt=DAY/n,flat=n===1||z.flat===true,key=flat?'flat':[n,phase,z.hardNight===true].join('/');let light=cache.get(key);
   if(!light){light=f.bands.map(g=>flat?dailySun(g.meta,f.ls[day],day,g.rows[day][5]):subSolar(g.meta,f.ls[day],day,g.rows[day][5],n,phase,z.hardNight===true));cache.set(key,light);}
   const data=f.bands.map(g=>g.rows[day]),ext0=day===0?f.otherIce0KgGlobalM2:f.otherIceKgGlobalM2[day-1],ext1=f.otherIceKgGlobalM2[day],de=(ext1-ext0)/n,refGas0=day?f.gasRefKgGlobalM2[day-1]:f.gas0KgGlobalM2,refGas1=f.gasRefKgGlobalM2[day];
   const m15=Array(24).fill(null),T02=Array(24).fill(null),T14=Array(24).fill(null),minT=Array(24).fill(Infinity),maxT=Array(24).fill(-Infinity),swin=[0,0],get15=n!==1;
   let t0=(day*DAY/SOL+phase/24);
   for(let s=0;s<n;s++){
    let dq=0,localM=0;
    for(const t of z.sectors){const {c,i,band:w,w:weight}=t,v=data[w],ray=light[w],k=flat?0:8*(s*12+t.lonIndex);
     // Daily pressure and air are Q15 implicit-day boundary values, not subdiurnal retrievals.
     const solar=flux(ray.q,k,ray.op,t.ab,c.m),eps=(.96+.87*c.m)/(1+c.m),Tstar=tf(v[2]*t.pf),X=step(c,{solar,down:v[6],H:v[3]*t.hf,air:v[4],Tf:Tstar,eps});
     dq+=weight*X.dm;localM+=weight*c.m;b.perSectorResidual[i]+=X.residual;b.maxLocalCumulativeResidualJm2=Math.max(b.maxLocalCumulativeResidualJm2,Math.abs(b.perSectorResidual[i]));
     b.maxSurfaceResidualJm2=Math.max(b.maxSurfaceResidualJm2,Math.abs(X.residual));b.phaseCondKgGlobalM2+=weight*Math.max(0,X.dm);b.phaseSublKgGlobalM2+=weight*Math.max(0,-X.dm);
     b.solarJglobal+=weight*X.solar*dt;b.lwJglobal+=weight*X.lw*dt;b.sensibleJglobal+=weight*X.sens*dt;b.phaseSensibleJglobal+=weight*X.sensibleTransfer;b.latentJglobal+=weight*X.latent;b.groundJglobal+=weight*X.dG;b.iceSensibleJglobal+=weight*X.dIce;b.weightedResidualJm2+=weight*X.residual;
     swin[w]+=(ray.q[k]+ray.q[k+4])/(12*n);minT[i]=Math.min(minT[i],X.Ts);maxT[i]=Math.max(maxT[i],X.Ts);
     if(get15){const lt=t0+(s+1)*dt/SOL+(t.lonIndex+.5)/12,found=h=>Math.abs(lt-h/24-Math.round(lt-h/24))<.5*dt/SOL; if(found(15))m15[i]=c.m;if(found(2))T02[i]=X.Ts;if(found(14))T14[i]=X.Ts;}else{T02[i]=X.Ts;T14[i]=X.Ts;}
     if(z.name==='I0'||z.name==='C0'){b.maxC0RefMassError=Math.max(b.maxC0RefMassError,Math.abs(v[1]-c.m));b.maxC0RefTsError=Math.max(b.maxC0RefTsError,Math.abs(v[0]-X.Ts));}
    }
    z.gas-=de+dq;if(z.gas < -1e-9)throw Error('finite shared CO2 inventory exhausted; prescribing this pressure would be impossible');
    b.minGasKgM2=Math.min(b.minGasKgM2,z.gas);b.maxMassResidual=Math.max(b.maxMassResidual,Math.abs(z.total0-z.gas-(ext0+(s+1)*de)-localM));
    b.maxImpliedPressureDeltaMbar=Math.max(b.maxImpliedPressureDeltaMbar,Math.abs(z.gas-(refGas0+(refGas1-refGas0)*(s+1)/n))*G/100);
   }
   for(let q=0;q<2;q++)b.maxZonalMeanInputWm2=Math.max(b.maxZonalMeanInputWm2,Math.abs(data[q][5]-swin[q]));
   const M=z.sectors.map(t=>precision(t.c.m));z.rows.m.push(M);z.rows.m15.push(m15.map(precision));z.rows.T02.push(T02.map(precision));z.rows.T14.push(T14.map(precision));z.rows.shadowGasKgM2.push(precision(z.gas));z.rows.regionalIncomingWm2.push(swin.map(precision));
   z.rows.diurnalMaxT.push(precision(max(maxT)));z.rows.diurnalMinT.push(precision(min(minT)));
   if(get15)b.m15Missing+=m15.filter(x=>x===null).length;
  }
 }
 const cases={},stats={};for(const z of cfgs){const factor=z.area,byDay=z.rows.m.map(row=>sum(row.map((m,i)=>m*ss[i].weight))/factor),ix=byDay.indexOf(max(byDay)),ilo=byDay.indexOf(min(byDay)),sample=deg=>{const del=f.ls.slice(0,nDays).map(x=>Math.abs(((x-deg+540)%360)-180)),j=del.indexOf(min(del));return{day:j+1,ls:f.ls[j],kgM2:byDay[j]};};
   delete z.b.perSectorResidual;stats[z.name]={n:z.n,grid:z.grid,phaseH:z.phase,mode:z.mode,mappedMaterialDepthM:z.depth??.12,strictAllNightMask:z.hardNight===true,illumination:z.n===1||z.flat?'continuous daily mean':'rotating physical sol',checks:z.b,peak:{day:ix+1,ls:f.ls[ix],kgM2:byDay[ix]},minimum:{day:ilo+1,ls:f.ls[ilo],kgM2:byDay[ilo]},seasonalIncrementKgM2:max(byDay)-min(byDay),atLs160:sample(160),atLs135:sample(135),atLs145:sample(145),minSectorPeakKgM2:min(ss.map((_,i)=>max(z.rows.m.map(r=>r[i])))),maxSectorPeakKgM2:max(ss.map((_,i)=>max(z.rows.m.map(r=>r[i])))),};
   if(['C0','C1','C2','C3','Cmean','I0'].includes(z.name)||process.env.Q17_ALL_SERIES==='1')cases[z.name]=z.rows;
 }const sectorOutput=ss.map(s=>({id:s.id,bandIndex:s.bandIndex,lonEastDeg:s.lonEastDeg,weight:s.weight,bareAlbedoUsed:s.ab,inertiaUsed:s.I,pFactorRelative:s.pFactorRelative}));
 return {stats,series:{units:'m and m15: kg dry ice per local m²; m at end of model Earth day, m15 nearest solver endpoint to 15h local solar time within half timestep (null if none, always null for daily); T02/T14 Kelvin sampled at 02/14h within half substep; daily-only controls repeat end-day temperature as proxy, NOT local time; shadowGasKgM2 gaseous CO₂ per GLOBAL m²; solar W/m² per belt; temperatures extrema K',digits:7,Ls:f.ls.slice(0,nDays),sectors:sectorOutput,cases}};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 const geoPath=process.env.Q17_MAP??[path.join(here,'../map/sectors.json'),path.join(here,'../mars-q17-map/sectors.json')].find(x=>fs.existsSync(x));if(!geoPath)throw Error('Q17_MAP required');
 const graw=fs.readFileSync(geoPath),geo=JSON.parse(graw),sel=process.env.Q17_CASES?.split(','),runDays=+(process.env.Q17_DAYS??687);
 if(sha(graw)!=='bec7649b6e7c4086f806da44c644b23dba7d0bda58fb3d0e52ea5e11b6c1537f')throw Error('Q17 published geography changed; use run({geo}) for an explicitly different scientific experiment');
 const x=run({geo,selection:sel,nDays:runDays}),series=(JSON.stringify(x.series)+'\n'),meta={method:'Research-only 2×12 subcolumns; continuous physical sol, prescribed atmospheric boundary, finite global debit; no atmospheric feedback or global prediction.',mapSHA:sha(graw),forcingSHA:'d954ab3032bb974683d0cd8e92a1c204f9971f448ae93cfc45ef76056d748998',nDays:runDays,seriesRawSHA:sha(series),cases:x.stats};
 const pref=process.env.Q17_OUT??here;fs.mkdirSync(pref,{recursive:true});fs.writeFileSync(path.join(pref,'sector-daily.json.gz'),gzipSync(series,{level:9}));fs.writeFileSync(path.join(pref,'results.json'),JSON.stringify(meta,null,2)+'\n');
 console.log(JSON.stringify(Object.fromEntries(Object.entries(x.stats).map(([k,v])=>[k,v.peak]))));
}
