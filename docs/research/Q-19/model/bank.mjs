/** Bank frozen before observation predictions. All controls share matched opening stores. */
const base={transport:true,frost:true,sorb:true,height:100,ratio:10,capGas:.01,contrast:1,dryDepth:.01,dryDensity:1500,mat:'J97',opening:'eq',tauAds:2000,tauMix:10800,fetch:null,groundShift:0,maxStep:300};
export const opt=(o)=>({...base,...o});
const modes={fixed:{transport:false,frost:false,sorb:false},transport:{transport:true,frost:false,sorb:false},frost:{transport:true,frost:true,sorb:false},sorption:{transport:true,frost:false,sorb:true},combined:{transport:true,frost:true,sorb:true}};
export const cases=[
 ...['J97','ZQ97'].flatMap(mat=>['sensor',10,100,500,1000].flatMap(height=>[.001,.01,.05].flatMap(dryDepth=>Object.entries(modes).map(([mode,v])=>opt({name:`${mat}_H${height}_d${dryDepth*1000}_${mode}`,family:`${mat}_H${height}_d${dryDepth*1000}`,height,mat,dryDepth,mode,...v}))))),
 ...['J97','ZQ97'].flatMap(mat=>[
  ...[0,500,10000].map(tauAds=>({name:'tauAds'+tauAds,tauAds})),
  {name:'ratio1',ratio:1},{name:'gas1g',capGas:.001},{name:'gas40g',capGas:.04},{name:'gas50g',capGas:.05},
  {name:'contrast0.3',contrast:.3},{name:'contrast3',contrast:3},
  {name:'mix0.5h',tauMix:1800},{name:'mix12h',tauMix:43200},
  ...[100,1000,10000].map(fetch=>({name:'fetch'+fetch,fetch})),
  {name:'openDry',opening:'dry'},{name:'skinMinus2',groundShift:-2},{name:'skinPlus2',groundShift:2},{name:'refine60s',maxStep:60},{name:'H4000',height:4000}
 ].flatMap(c=>{const family=mat+'_'+c.name;return ['combined','frost','transport'].map(mode=>opt({...c,mat,...modes[mode],name:family+'_'+mode,family,mode}));}))
];
