// Stoichiometric wet-rock redox PARCEL experiment; not a new Mars chemistry engine.
export const R=8.31446261815324,T0=298.15,PBAR=100000;
export const atoms={Fe:55.845,Si:28.085,O:15.999,H:1.008};
const species=(formula,H,S,gas=false,fe2=0,fe3=0)=>({formula,H:H*1000,S,gas,fe2,fe3,M:Object.entries(formula).reduce((v,[a,n])=>v+atoms[a]*n/1000,0)});
export const S=Object.freeze({
 fa:species({Fe:2,Si:1,O:4},-1478.2,151.00,false,2),
 o2:species({O:2},0,205.152,true),
 water:species({H:2,O:1},-285.8,69.95),
 gt:species({Fe:1,O:2,H:1},-562.6,60.4,false,0,1),
 hm:species({Fe:2,O:3},-826.2,87.4,false,0,2),
 qz:species({Si:1,O:2},-910.7,41.46)
});
// Use constant H,S (no extrapolated Cp for goethite). Narrow-temperature sensitivity only.
export const reactions=Object.freeze({goethite:{fa:-2,o2:-1,water:-2,gt:4,qz:2},hematite:{fa:-2,o2:-1,hm:2,qz:2}});
// Ion/electron bookkeeping only, not a local pH or aqueous speciation model.
export function halfReactions(name){
 const anode=name==='goethite'?{fa:-2,water:-4,gt:4,qz:2,Hplus:4,electron:4}:
   name==='hematite'?{fa:-2,water:-2,hm:2,qz:2,Hplus:4,electron:4}:null;
 if(!anode)throw Error('unknown reaction');
 return [anode,{o2:-1,Hplus:-4,electron:-4,water:2}];
}
export function halfLedger(n){
 const b={Fe:0,Si:0,O:0,H:0,charge:0};
 for(const [k,v] of Object.entries(n)){
  if(k==='Hplus'){b.H+=v;b.charge+=v;}
  else if(k==='electron')b.charge-=v;
  else for(const [atom,count] of Object.entries(S[k].formula))b[atom]+=v*count;
 }return b;
}
export function props(name){
 const nu=reactions[name];if(!nu)throw Error('unknown reaction');
 const H=Object.entries(nu).reduce((v,[k,n])=>v+n*S[k].H,0),entropy=Object.entries(nu).reduce((v,[k,n])=>v+n*S[k].S,0);
 return {nu,H,entropy,water:-Math.min(0,nu.water||0)};
}
const requireFinite=(x,min=0)=>{if(!Number.isFinite(x)||x<min)throw Error('Invalid parameter');};
export function reactionDG(name,T,aw,p){
 requireFinite(T,1);if(!(aw>0&&aw<=1&&p>0))throw Error('Invalid activities');
 const {H,entropy,water}=props(name);
 return H-T*entropy-R*T*(Math.log(p/PBAR)+water*Math.log(aw));
}
const u=(k,T)=>S[k].H-(S[k].gas?R*T:0);
export const inventory=(n)=>Object.fromEntries(Object.keys(atoms).map(a=>[a,Object.entries(n).reduce((v,[k,x])=>v+x*(S[k].formula[a]||0),0)]));
const energy=(n,T)=>Object.entries(n).reduce((v,[k,x])=>v+x*u(k,T),0);
const mass=n=>Object.entries(n).reduce((v,[k,x])=>v+x*S[k].M,0);
const add=(a,b,f=1)=>{for(const [k,v] of Object.entries(b))a[k]=(a[k]||0)+v*f;return a;};
export function oneParcel(name,{T,aw,p,volumeM3,faMol,accessibleWaterMol,captureFraction}){
 const {nu,H,entropy,water}=props(name);
 for(const v of [p,volumeM3,faMol,accessibleWaterMol,captureFraction])requireFinite(v);
 if(captureFraction>1||!(T>0)||!(aw>0&&aw<=1))throw Error('Invalid parcel');
 const inMol=volumeM3*p/(R*T);
 const equilibriumPa=PBAR*Math.exp((H-T*entropy)/(R*T)-water*Math.log(aw));
 const allowed=Math.max(0,inMol-equilibriumPa*volumeM3/(R*T));
 const dx=Math.min(allowed,inMol*captureFraction,faMol/2,water?accessibleWaterMol/water:Infinity);
 const before={fa:faMol,water:accessibleWaterMol,o2:inMol},after=add({...before},nu,dx);
 const outMol=after.o2;
 const a=inventory(before),b=inventory(after);
 const maxAtom=Math.max(...Object.keys(atoms).map(k=>Math.abs(a[k]-b[k])));
 let work=0;
 if(dx>0){
   // integral of ln p over oxygen inventory in this finite fixed-volume parcel.
   // Integral at n=0 is the finite limit, NOT log(0).
   const q=R*T/(volumeM3*PBAR),F=n=>n===0?0:n*(Math.log(q*n)-1);
   const integral=F(inMol)-F(outMol);
   work=-(H-T*entropy)*dx+R*T*(integral+water*Math.log(aw)*dx);
 }
 const heat=-(H+R*T)*dx; // isothermal rigid boundary, Δn_g=-1. No work exported in heat ledger.
 return {dx,inMol,outMol,equilibriumPa,workJ:work,heatJ:heat,
   atomResidualMol:maxAtom,massResidualKg:mass(after)-mass(before),energyResidualJ:energy(after,T)-energy(before,T)+heat,
   electronResidualMol:dx*4-(inMol-outMol)*4,chargeResidualMol:dx*Math.max(...halfReactions(name).map(h=>Math.abs(halfLedger(h).charge))),
   fe3Mol:4*dx,boundWaterMol:water*dx,productMoles:Object.fromEntries(Object.entries(nu).filter(([,n])=>n>0).map(([k,n])=>[k,n*dx]))};
}
export function run(rows,{name='goethite',faG=1,airBudgetL=100,flowLDay=1,ratePerDay=1,EaKJ=40,
    access='outside',startDay=0,endDay=1400,complete=false,allDry=false,noOxygen=false}={}){
 for(const x of [faG,airBudgetL,flowLDay,ratePerDay,EaKJ,startDay,endDay])requireFinite(x);
 if(!['outside','pores'].includes(access)||!Number.isInteger(startDay)||!Number.isInteger(endDay)||endDay>rows.length-1||startDay>endDay)throw Error('invalid scenario');
 const stock=faG/1000/S.fa.M,water0=24/S.water.M;
 let faMol=stock,volume=0,oxygenIn=0,oxygenOut=0,boundWater=0,workJ=0,heatJ=0,fe3=0,threshold=null,first=null,last=null,wetDays=0,activeDays=0;
 const peaks={massKg:0,atomMol:0,energyJ:0,electronMol:0,chargeMol:0,relativeWaterDebit:0},samples=[],products={};
 for(let day=startDay;day<=endDay;day++){
  const [T,wet,outside,aw,p0]=rows[day];
  const liquid=Math.max(0,(access==='outside'?outside:wet)-boundWater*S.water.M),p=noOxygen?0:p0;
  if(!allDry&&liquid>=1e-6&&aw!==null){
   wetDays++;
   const vol=Math.min(Math.max(0,airBudgetL-volume),flowLDay);
   // Each selected model-day is one separate finite parcel of ambient gas.
   // Capture is an assumed effective reaction/transfer parameter, not a measured rate.
   const k=ratePerDay*Math.exp(-EaKJ*1000/R*(1/T-1/273.15));
   const capture=complete?1:-Math.expm1(-k*aw*Math.min(1,liquid/1));
   if(vol>0){
    const x=oneParcel(name,{T,aw,p,volumeM3:vol/1000,faMol,
      accessibleWaterMol:Math.min(water0-boundWater,liquid/S.water.M),captureFraction:capture});
    volume+=vol;faMol=Math.max(0,faMol-2*x.dx);boundWater+=x.boundWaterMol;oxygenIn+=x.inMol;oxygenOut+=x.outMol;
    workJ+=x.workJ;heatJ+=x.heatJ;fe3+=x.fe3Mol;add(products,x.productMoles);
    if(x.dx>0){first??=day;last=day;activeDays++;}
    if(threshold===null&&workJ>=1)threshold=day; // unit reporting threshold, not biological
    peaks.massKg=Math.max(peaks.massKg,Math.abs(x.massResidualKg));peaks.atomMol=Math.max(peaks.atomMol,x.atomResidualMol);
    peaks.energyJ=Math.max(peaks.energyJ,Math.abs(x.energyResidualJ));peaks.electronMol=Math.max(peaks.electronMol,Math.abs(x.electronResidualMol));
    peaks.chargeMol=Math.max(peaks.chargeMol,Math.abs(x.chargeResidualMol));
    peaks.relativeWaterDebit=Math.max(peaks.relativeWaterDebit,boundWater*S.water.M/Math.max(wet,1e-6));
   }
  }
  if([44,70,100,150,365,1000,1290,1400].includes(day))samples.push({age:day,workJ,heatJ,usedVolumeL:volume,consumedO2Mg:(oxygenIn-oxygenOut)*S.o2.M*1e6});
 }
 const opening={fa:stock,water:water0,o2:oxygenIn},closing={fa:faMol,water:water0-boundWater,o2:oxygenOut,...products};
 const a=inventory(opening),b=inventory(closing);
 return {name,access,faG,airBudgetL,flowLDay,ratePerDay,EaKJ,startDay,endDay,complete,allDry,noOxygen,status:'hypothetical finite parcel experiment',
  wetDays,activeDays,firstReactionAge:first,lastReactionAge:last,oneJReportingAge:threshold,usedVolumeL:volume,
  suppliedO2Mg:oxygenIn*S.o2.M*1e6,returnedO2Mg:oxygenOut*S.o2.M*1e6,consumedO2Mg:(oxygenIn-oxygenOut)*S.o2.M*1e6,
  feOxidizedMg:fe3*atoms.Fe*1e3,faConsumedMg:(stock-faMol)*S.fa.M*1e6,waterBoundMg:boundWater*S.water.M*1e6,
  productMg:Object.fromEntries(Object.entries(products).map(([k,v])=>[k,v*S[k].M*1e6])),
  chemicalWorkCeilingJ:workJ,heatIfNoWorkJ:heatJ,peakResiduals:peaks,
  cumulativeAtomResidualMol:Math.max(...Object.keys(atoms).map(k=>Math.abs(a[k]-b[k]))),cumulativeMassResidualKg:mass(closing)-mass(opening),
  cumulativeElectronResidualMol:fe3-4*(oxygenIn-oxygenOut),
  unresolvedRealMars:{pH:null,availableFa:null,actualRate:null,actualDissolvedO2:null,actualMineralProducts:null,actualChemicalWork:null},
  samples};
}
