// Read-only model IX snapshots; run: node replay-ix.mjs /path/to/living-mars [lastAge=36525]
import {pathToFileURL} from 'node:url';
import {resolve,join} from 'node:path';
import {readFileSync} from 'node:fs';
const dir=resolve(process.argv[2]||'.');
const {createWorld}=await import(pathToFileURL(join(dir,'src/world.js')));
const {HYDROLOGY_SITES}=await import(pathToFileURL(join(dir,'src/hydrology.js')));
const worldSpec=JSON.parse(readFileSync(join(dir,'data/world.json')));
if(worldSpec.chapters[0].engine!=='climate-v9')throw Error('Requires IX');
const w=createWorld(worldSpec), frames=[0,43,65,101.3046,365,1360,36525], daySeconds=86400000;
const counters={}, samples={}, cells=[];
// g NaCl per kg solution. Convex support only, not calibration nor validation on Mars.
const coldTriangle=(t,s)=>t>=-10&&t<=-1&&s<=151.9&&s>=34.9+(-t-1)*(151.9-34.9)/9;
const box=(t,s)=>t>=-10&&t<=-1&&s>=34.9&&s<=151.9;
const closedThermo=(t,m)=>t>=0&&t<=50&&m>=0&&m<=3;
function sample(age, count=false){
  const snap=w.sample(w.epoch+age*daySeconds);const rows=[];
  for(let i=0;i<3;i++){
    const h=snap.hydrology.sites[i], g=snap.geochemistry.sites[i], id=g.siteId, t=h.groundTempC,s=g.saltMassFraction==null?null:g.saltMassFraction*1000,W=g.liquidKgM2,pC=g.gasPartialsMbar.co2,m=g.saltMolKgWater;
    if(count){
      const a=counters[id]??={wet:0,coldBox:0,coldHull:0,coldHullAlsoPressure:0,hdBox:0,hdBoxDissocMeasuredSaltDomain:0,lowPressurePureWaterTemperatureAndPCO2:0,minimumBoxSHullDelta:null};
      if(W>1e-6){a.wet++; if(box(t,s)){a.coldBox++;const gap=s-(34.9+(-t-1)*(151.9-34.9)/9);a.minimumBoxSHullDelta=a.minimumBoxSHullDelta===null?gap:Math.min(gap,a.minimumBoxSHullDelta);}
        if(coldTriangle(t,s)){a.coldHull++;if(pC/1013.25>=.001309&&pC/1013.25<=.002488)a.coldHullAlsoPressure++;if(cells.length<6)cells.push({age,id,t,s,pC});}
        if(closedThermo(t,m)){a.hdBox++;if(m>=.1)a.hdBoxDissocMeasuredSaltDomain++;}if(t>=0&&t<=50&&pC/1013.25>=.09&&pC/1013.25<=.12)a.lowPressurePureWaterTemperatureAndPCO2++;
      }
    }else{
      const nDry=HYDROLOGY_SITES[id].dryGasMolM2,nC=nDry*pC/g.gasDryPressureMbar,nV=h.vapor/.01801528,B=nDry-nC+nV;
      if(Math.abs(pC-g.localPressureMbar*nC/(B+nC))>1e-6)throw Error('Inconsistent partial pressure closure '+JSON.stringify([id,age,h,g,B,nC]));
      rows.push({id,age,waterKgM2:W,tC:t,saltMolKg:m,gNaClPerKgSolution:s,pMbar:g.localPressureMbar,pCO2Mbar:pC,nCO2InitialMol:nC,otherDryPlusVaporMol:B,pH:g.pH});
    }
  }return rows;
}
const last=+(process.argv[3]||36525);for(let age=0;age<=last;age++)sample(age,true);for(const age of frames.filter(x=>x<=last))samples['age'+age]=sample(age);
console.log(JSON.stringify({reference:'IX 1b15ef4, wet > 1e-6 kg H2O/m²; integer ages inclusive; positive wet not evidence of exposure',last,counters,firstHullExamples:cells,samples},null,2));
