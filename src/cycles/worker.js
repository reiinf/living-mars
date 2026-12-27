// Only called by a deliberate observation-panel action. Two counterfactuals open
// with identical stocks; there is no clock, storage, network API or future world.sample.
import {previewWaterPair} from './water-preview.js';
import {HYDROLOGY_SITES,stepHydrology} from '../hydrology.js';
export function calculate({site,snapshot,days}){
 if(!site||!Object.hasOwn(HYDROLOGY_SITES,site.id)||![1,30,687].includes(days))throw Error('Неподдерживаемый участок или срок');
 return previewWaterPair({site,profile:HYDROLOGY_SITES[site.id],stepHydrology},snapshot,{days});
}
if(typeof self!=='undefined'&&typeof WorkerGlobalScope!=='undefined'&&self instanceof WorkerGlobalScope)
 self.onmessage=e=>{try{self.postMessage({id:e.data.id,result:calculate(e.data)});}
 catch{self.postMessage({id:e.data.id,error:'Не рассчитано для этого снимка.'});}};
