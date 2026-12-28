/** Registered bank: ordered physical alternatives, not optimization against frost. */
const base={kind:'physical',Cv:1e6,Cv2:1.55e6,n:48,grid:1,scaleI:1,map:'actual',opening:'energy'};
const make=(o)=>({...base,...o});
export const cases=[
 ...[
  {name:'I0',kind:'old',n:1,grid:0,map:'none'},{name:'Q17C0',kind:'old',n:1,map:'none'},
  {name:'Q17C1',kind:'old',map:'none'},{name:'Q17C3',kind:'old'},
  {name:'Q17Cmean',kind:'old',map:'mean'},{name:'Q17skin03',kind:'old',depth:.03},{name:'Q17skin06',kind:'old',depth:.06},
 ].map(x=>make({depth:.12,...x})),
 ...[200,800,1400].flatMap(I2=>[.01,.03,.06,.12,.24,.48].map(depth=>make({name:`L${Math.round(depth*100)}_B${I2}`,depth,I2}))),
 ...[.7,1.3].flatMap(scaleI=>[.06,.12].map(depth=>make({name:`L${Math.round(depth*100)}_B800_S${scaleI}`,depth,I2:800,scaleI}))),
 ...[.55e6,1.55e6].flatMap(Cv=>[.06,.12,.24].map(depth=>make({name:`L${Math.round(depth*100)}_B800_C${Cv/1e6}`,depth,I2:800,Cv}))),
 make({name:'HomogeneousI',depth:16.5,I2:800,Cv2:1e6}),
 make({name:'MeanL12_B800',depth:.12,I2:800,map:'mean'}),
 make({name:'MeanL12_B800_sameP',depth:.12,I2:800,map:'meanP'}),
 make({name:'PQ19Conditional',kind:'pq19',depth:.12,I2:1600,Cv2:1.428e6}),
 make({name:'MeanHomogeneousI',depth:16.5,I2:800,Cv2:1e6,map:'mean'}),
 ...[[.06,.55e6],[.24,1.55e6],[.12,1e6]].map(([depth,Cv])=>make({name:`OpenT_L${Math.round(depth*100)}_B800_C${Cv/1e6}`,depth,Cv,I2:800,opening:'temperature'})),
 ...[[.01,200],[.12,800],[.48,1400]].map(([depth,I2])=>make({name:`Refine_L${Math.round(depth*100)}_B${I2}`,depth,I2,n:96,grid:2})),
];
