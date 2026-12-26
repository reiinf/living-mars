// The isolated boundary between real UTC and model time. Model instants are
// epoch-based numeric coordinates for legacy engines, NOT dates to format as UTC.
const DAY=86400000;
export const MAX_MODEL_AGE_MS=36525*DAY;
const finite=n=>Number.isFinite(n)&&Math.abs(n)<=Number.MAX_SAFE_INTEGER;
export function createObservationClock(epoch,policy){
 if(!Number.isSafeInteger(epoch)||policy?.schema!==1||typeof policy.id!=='string'||!policy.id||
    !Number.isInteger(policy.initialRate)||policy.initialRate<1||policy.initialRate>64||!Array.isArray(policy.changes))
   throw new Error('Некорректные часы наблюдения');
 const segments=[{utc:epoch,model:epoch,rate:policy.initialRate}];
 for(const c of policy.changes){
   const t=Date.parse(c?.utc),last=segments.at(-1),r=c?.rate;
   if(typeof c?.utc!=='string'||!Number.isSafeInteger(t)||new Date(t).toISOString()!==c.utc||t<=last.utc||
      !Number.isInteger(r)||r<1||r>64)throw new Error('Некорректная смена темпа');
   const model=last.model+(t-last.utc)*last.rate;
   if(!Number.isSafeInteger(model)||model>epoch+MAX_MODEL_AGE_MS)throw new Error('Темп за пределами модели');
   segments.push({utc:t,model,rate:r});
 }
 function segment(value,key){
   if(!finite(value))throw new Error('Некорректная координата времени');
   let lo=0,hi=segments.length;while(lo+1<hi){const mid=(lo+hi)>>1;if(segments[mid][key]<=value)lo=mid;else hi=mid;}return segments[lo];
 }
 const lastModel=epoch+MAX_MODEL_AGE_MS;
 function modelAtUtc(utc){
   const s=segment(utc,'utc');
   // Negative (pre-epoch) inputs stay negative: journal may not leak genesis.
   return Math.min(lastModel,s.model+(utc-s.utc)*s.rate);
 }
 function inverse(model,round){
   const s=segment(model,'model');
   // Round the RELATIVE displacement, not the combined 13-digit epoch. At ×7
   // some exact model endpoints occur between two integer UTC milliseconds.
   return s.utc+round((model-s.model)/s.rate);
 }
 return Object.freeze({id:policy.id,epoch,modelAtUtc,
   rateAtModel:model=>segment(model,'model').rate,
   // At the earlier millisecond a subsequently published instrument is still unavailable.
   asOfUtc:model=>inverse(model,Math.floor),
   // First real millisecond at which this exact model observation could already be seen.
   firstUtc:model=>inverse(model,Math.ceil)});
}
