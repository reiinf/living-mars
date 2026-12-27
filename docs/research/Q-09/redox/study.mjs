import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {props,run,S,R,oneParcel,reactionDG} from './redox.mjs';
export const inputBytes=fs.readFileSync(new URL('./forcing.json',import.meta.url));
export const inputSHA=createHash('sha256').update(inputBytes).digest('hex');
if(inputSHA!=='1c8442d3014588eb236e92eb13bd1efd03ab1391c9756f5c32b9750db4f93817')throw Error('Historical forcing altered; regenerate review, not overwrite');
export const forcing=JSON.parse(inputBytes);
const rows=forcing.rows;
export const branches={
 reference:{},maximum:{complete:true},slow:{ratePerDay:.01},verySlow:{ratePerDay:.0001},faster:{ratePerDay:10},
 delayed:{startDay:365},delayedMaximum:{startDay:365,complete:true},pores:{access:'pores'},
 noWet:{allDry:true},noO2:{noOxygen:true},noFeII:{faG:0},noAccess:{flowLDay:0},
 sameFeMoreAir:{airBudgetL:1000,flowLDay:10,complete:true},dryProduct:{name:'hematite'},smallMineral:{faG:.0001,complete:true}
};
export function study(){
 const a=rows[70],p=a[4],T=a[0],aw=a[3],nOneL=p*.001/(R*T);
 const one=oneParcel('goethite',{T,aw,p,volumeM3:.001,faMol:.001/S.fa.M,accessibleWaterMol:a[1]/S.water.M,captureFraction:1});
 return {status:'research only; no canonical changes',inputSHA,world:forcing.worldSHA256,modelDays:rows.length-1,region:forcing.region,
   actualFrames:Object.fromEntries([0,44,65,70,100,150,365,1000,1290,1400].map(age=>[age,rows[age]])),
   firstSurfaceMgAge:rows.findIndex(r=>r[2]>=1e-6),firstLiquidMgAge:rows.findIndex(r=>r[1]>=1e-6),
   chemistry:{...props('goethite'),deltaG298J:reactionDG('goethite',298.15,1,1e5),conditionalDG70J:reactionDG('goethite',T,aw,p),
    oxygenPerL70Mg:nOneL*S.o2.M*1e6,oneLiterWork70J:one.workJ,litersFor1JAtFixed70:1/one.workJ,
    litersFor1gFayaliteAtFixed70:.001/S.fa.M/2/nOneL},
   outcomes:Object.fromEntries(Object.entries(branches).map(([k,opts])=>[k,run(rows,opts)])),
   canonicalLocalRedox:null,canonicalGlobalFluxChange:0};
}
if(process.argv[1]&&new URL(import.meta.url).pathname===process.argv[1])console.log(JSON.stringify(study(),null,2));
