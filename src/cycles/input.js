// Fixed, copy-only projection. A worker cannot see world.sample(), the archive clock,
// daily end-of-step flows, live notes or future weather. The input can be serialized.
const finite=Number.isFinite;
export function cycleSample(s,i){
 const h=s?.hydrology?.sites?.[i],d=h?.diagnostics,a=s?.atmosphere?.diagnostics;
 const temp=s?.temp,age=s?.age;
 const polar={pCO2Mbar:a?.species?.co2?.partialMbar,pressureMbar:a?.pressureMbar,
  meanTemperatureK:finite(temp)?temp+273.15:null,modelDay:age};
 const values=[h?.ice,h?.liquid,h?.vapor,h?.groundTempC,d?.localTempC,d?.localPressureMbar];
 const water=finite(age)&&age>=0&&values.every(finite)&&values.slice(0,3).every(x=>x>=0)&&d.localPressureMbar>=0
     ?{age,ice:h.ice,liquid:h.liquid,vapor:h.vapor,groundTempC:h.groundTempC,t:d.localTempC,p:d.localPressureMbar}:null;
 return {polar,water};
}
export function archiveLabel(age){if(!finite(age)||age<0)return 'момент неизвестен';
 const min=Math.floor((age-Math.floor(age))*1440+1e-8);
 return 'День '+String(Math.floor(age)+1).padStart(2,'0')+' · '+String(Math.floor(min/60)%24).padStart(2,'0')+':'+String(min%60).padStart(2,'0')+' модели';
}
