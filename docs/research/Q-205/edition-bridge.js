const params=new URLSearchParams(location.search);
const token=params.get('token'),edition=params.get('edition');
if(!/^[a-f0-9]{32}$/.test(token||'')||!/^[a-f0-9]{64}$/.test(edition||'')||parent===window)throw Error('Unbound edition');
export function editionSelection(){
 const mode=params.get('mode'),modelMs=Number(params.get('modelMs'));
 if(mode==='archive'&&!Number.isSafeInteger(modelMs))throw Error('Bad archive cursor');
 if(!['archive','live'].includes(mode))throw Error('Bad mode');
 return {mode,modelMs};
}
export function editionEvent(type,data){
 parent.postMessage({protocol:'Q205',edition,token,type,data},location.origin);
}
