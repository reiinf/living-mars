// Allocate compact map labels after projection. This is purely screen geometry.
// Keep the circular target anchored to the site, even when its label cannot fit.
export const REGION_TARGET_RADIUS=16,REGION_LABEL_GAP=4,REGION_LABEL_HEIGHT=34;
const separated=(a,b)=>a.right+2<=b.left||b.right+2<=a.left||a.bottom+2<=b.top||b.bottom+2<=a.top;
const rect=(x,y,w,h)=>({left:x,top:y,right:x+w,bottom:y+h});
export function layoutRegionLabels(points,{width,height,labelWidth=98,obstacles=[],selected=-1}){
 const r=REGION_TARGET_RADIUS,g=REGION_LABEL_GAP,h=REGION_LABEL_HEIGHT,margin=3;
 const within=a=>a.left>=margin&&a.top>=margin&&a.right<=width-margin&&a.bottom<=height-margin;
 const available=a=>within(a)&&obstacles.every(b=>separated(a,b));
 const targets=points.map(p=>rect(p.x-r,p.y-r,2*r,2*r));
 const result=points.map((p,i)=>({visible:p.visible&&available(targets[i]),side:'hidden'}));
 const order=points.map((_,i)=>i).sort((a,b)=>Number(b===selected)-Number(a===selected));
 const used=targets.filter((_,i)=>result[i].visible);
 // Stable, fixed-size slots; do not make text length move the anchor.
 for(const i of order){
  if(!result[i].visible)continue;
  const {x,y}=points[i],right=rect(x+r+g,y-h/2,labelWidth,h),left=rect(x-r-g-labelWidth,y-h/2,labelWidth,h),
    below=rect(x-labelWidth/2,y+r+g,labelWidth,h),above=rect(x-labelWidth/2,y-r-g-h,labelWidth,h);
  const preferred=x<width/2?[['right',right],['left',left]]:[['left',left],['right',right]];
  for(const [side,a] of [...preferred,['below',below],['above',above]]){
   if(available(a)&&used.every(b=>separated(a,b))){result[i].side=side;used.push(a);break;}
  }
 }
 return result;
}
