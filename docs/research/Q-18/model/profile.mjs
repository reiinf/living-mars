/** Q18 layered material constructor. Imports the exact Q17 phase/energy solver.
 * Finite volume mesh with interfaces at actual cell faces; no new heat sources.
 * Preserve each original parent layer's sensible enthalpy if requested.
 */
export function profileColumn({depth=.12,I=200,Cv=1e6,I2=800,Cv2=1.55e6,grid=1,opening='energy',initial,m,dt,thickness}){
 if(!(depth>0&&Number.isFinite(depth)&&I>0&&Cv>0&&I2>0&&Cv2>0&&[1,2].includes(grid)&&['energy','temperature'].includes(opening)))throw Error('invalid material profile');
 const dz=[],cv=[],k=[],T=[],zface=[],parents=[];let z=0,maxDeltaT=0,baseEnergy=0,openingEnergy=0,Ctotal=0;
 for(let j=0;j<10;j++){
  const n=j===0?32*grid:j===1?8*grid:j===2?4*grid:j===3?2*grid:1,top=z,bot=z+thickness[j],oldCv=j<2?1e6:1.55e6,seg=[];
  const oldE=oldCv*thickness[j]*(initial[j]-150);baseEnergy+=oldE;
  for(let l=0;l<n;l++){const a=top+l*thickness[j]/n,b=top+(l+1)*thickness[j]/n,faces=(depth>a+1e-10&&depth<b-1e-10)?[a,depth,b]:[a,b];
   for(let p=0;p<faces.length-1;p++){let c=faces[p],d=faces[p+1],above=(c+d)/2<depth,cv0=above?Cv:Cv2,I0=above?I:I2;seg.push({dz:d-c,cv:cv0,k:I0*I0/cv0,z:c});}
  }
  const cap=seg.reduce((s,q)=>s+q.cv*q.dz,0),temp=opening==='energy'?150+oldE/cap:initial[j];if(!(temp>=80&&temp<=350))throw Error('opening enthalpy remap outside Q17 physical domain');
  maxDeltaT=Math.max(maxDeltaT,Math.abs(temp-initial[j]));openingEnergy+=cap*(temp-150);Ctotal+=cap;
  for(const s of seg){dz.push(s.dz);cv.push(s.cv);k.push(s.k);zface.push(s.z);parents.push(j);T.push(temp);}
  z=bot;
 }
 const C=Float64Array.from(dz,(d,j)=>d*cv[j]),K=Float64Array.from(dz.slice(1),(d,j)=>1/(dz[j]/(2*k[j])+d/(2*k[j+1]))),n=C.length,D=new Float64Array(n),r=new Float64Array(n),h=new Float64Array(n);
 for(let j=n-1;j>=1;j--){const g=K[j]??0;D[j]=C[j]/dt+K[j-1]+g-g*(r[j+1]??0);r[j]=K[j-1]/D[j];}
 return{C,K,D,r,h,T:Float64Array.from(T),m,dt,kg:K[0]*(1-r[1]),dzTop:dz[0],dh0:0,meta:{depth,I,Cv,I2,Cv2,opening,baseEnergy,openingEnergy,openingDeltaJm2:openingEnergy-baseEnergy,maxDeltaT,Ctotal,nCells:n,interfaces:zface,parents}};
}
