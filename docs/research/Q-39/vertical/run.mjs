import fs from 'node:fs';import crypto from 'node:crypto';
import {model,SOL,orbit,E,PERI} from './model.mjs';
const file=p=>new URL(p,import.meta.url),read=p=>JSON.parse(fs.readFileSync(file(p)));
const inputs=read('../../Q-07/meda/bins.json'),q37=read('../../Q-37/forcing/observations-results.json');
const hash=p=>crypto.createHash('sha256').update(fs.readFileSync(file(p))).digest('hex');
const rad=Math.PI/180;
function approxLs(date){
 let d=(Date.parse(date+'T12:00:00Z')-Date.parse('2000-01-01T12:00:00Z'))/86400000;
 let M=((19.3871+.52402073*d)*rad)%(2*Math.PI),ea=M;
 for(let j=0;j<8;j++)ea-=(ea-E*Math.sin(ea)-M)/(1-E*Math.cos(ea));
 let nu=2*Math.atan2(Math.sqrt(1+E)*Math.sin(ea/2),Math.sqrt(1-E)*Math.cos(ea/2)),ls=(nu+PERI+4*Math.PI)%(2*Math.PI);
 let eot=(2.861*Math.sin(2*ls)-.071*Math.sin(4*ls)+.002*Math.sin(6*ls)-(((nu-M+Math.PI)%(2*Math.PI)+2*Math.PI)%(2*Math.PI)-Math.PI)/rad)/15;
 return [ls/rad,eot];
}
// Fixed beforehand; no MEDA values enter any calculation except final scoring.
const settings=[
 ['Q37_reproduction',{lw:'grey',weights:[1]}],
 ['two_grey_equal_SW',{lw:'grey'}],
 ['two_spectral_same_SW',{lw:'spectral'}],
 ['two_spectral_Q15_dust',{lw:'spectral',sw:'q15',vis:.3}],
 ['two_spectral_Q15_dust_deep',{lw:'spectral',sw:'q15',vis:.3,deepCapacity:200000,deepConductance:.5}]
];
function score(rows,series,k){
 let data=rows.filter(x=>x!=null),ys=data.map(x=>x[1]),pred=data.map(row=>{let h=row[0]*12,i=Math.floor(h),f=h-i;return series[Math.min(i,288)][k]*(1-f)+series[Math.min(i+1,288)][k]*f;});
 const err=pred.map((p,i)=>p-ys[i]),avg=a=>a.reduce((s,x)=>s+x,0)/a.length;
 return {n:data.length,observed_range:[Math.min(...ys),Math.max(...ys)],model_range:[Math.min(...pred),Math.max(...pred)],rmse:Math.sqrt(avg(err.map(x=>x*x))),bias:avg(err)};
}
function evaluate(name,cfg,sol,date,dt=120){
 const [ls,eot]=approxLs(date),lsstart=orbit(-12*SOL,ls).ls,lon=180-15*eot,m=model({...cfg,dt});
 const spin=m.run(m.C.map(()=>210),0,12*SOL,18.44,lon,lsstart),series=[spin.T],endLedgers=[];
 for(let i=0;i<288;i++){
    let a=12*SOL+i*SOL/288,b=12*SOL+(i+1)*SOL/288;
    let r=m.run(series.at(-1),a,b,18.44,lon,lsstart);series.push(r.T);endLedgers.push(r);
 }
 const ground=score(inputs.sols[sol].groundK,series,0);
 const airDiagnostics=[...m.c.weights].map((w,i)=>score(inputs.sols[sol].airK,series,i+1));
 const all=[spin,...endLedgers],after=series.at(-1);
 let horizonEnergy=all.reduce((a,r)=>a+r.nearEnergy,0),incident=all.reduce((a,r)=>a+r.ledger.incident,0);
 return {name,sol,dt,ls,eot,ground,airDiagnostics_NOT_sensor_prediction:airDiagnostics,pressure_constant_Pa:m.c.p,spinFinal:spin.T,
  final:after,range:series[0].map((_,k)=>[Math.min(...series.map(t=>t[k])),Math.max(...series.map(t=>t[k]))]),
  capacity:m.C,maxSegmentEnergyResidual:Math.max(...all.map(x=>Math.abs(x.residual))),sumEnergyResidual:all.reduce((s,x)=>s+x.residual,0),
  maxFluxResidual:Math.max(...all.map(x=>x.maxFluxResidual)),clampedSteps:all.reduce((s,r)=>s+r.clamped,0),nSteps:all.reduce((s,r)=>s+r.steps,0),horizonEnergyFraction:horizonEnergy/incident};
}
let results=[];
for(const [name,cfg] of settings){
 for(const [sol,date] of [[34,'2021-03-25'],[35,'2021-03-26']]){
   const r=evaluate(name,cfg,sol,date);results.push(r);console.log(name,sol,r.ground.rmse,r.ground.bias,r.clampedSteps);
 }
}
for(const [name,cfg] of settings.slice(2)){const r=evaluate(name,cfg,34,'2021-03-25',60);results.push(r);console.log(name,34,'half dt',r.ground.rmse);}
const result={sourceHash:{q13:hash('../../Q-13/energy/non-gray.mjs'),opacity:hash('../../Q-13/energy/opacity.json'),q15:hash('../../Q-15/energy/vertical.mjs'),q12:hash('../../Q-12/energy/column.mjs'),meda:hash('../../Q-07/meda/bins.json')},settings,gate:'Q07: RMSE<=5K, abs(bias)<=3K; no parameter selection; air layers not near-surface measurements',q37Reference:{34:q37[34].groundK,35:q37[35].groundK},results};
fs.writeFileSync(file('./results.json'),JSON.stringify(result,null,2)+'\n');
