// A scale bar is a readout of the current projected, central scale, not a
// measurement of geographic distance everywhere on the curved globe.
const ru=new Intl.NumberFormat('ru-RU',{maximumSignificantDigits:4});
export function scaleBarFor(kmPerCssPixel,targetPx=84){
 if(!Number.isFinite(kmPerCssPixel)||kmPerCssPixel<=0||!Number.isFinite(targetPx)||targetPx<=0)return null;
 const ideal=kmPerCssPixel*targetPx,exp=Math.floor(Math.log10(ideal));let distanceKm=10**exp;
 for(const c of [2,5,10]){const next=c*10**exp;if(Math.abs(next-ideal)<Math.abs(distanceKm-ideal))distanceKm=next;}
 if(!(distanceKm>0))return null;
 return {distanceKm,pixels:distanceKm/kmPerCssPixel,label:distanceKm>=1?ru.format(distanceKm)+' км':ru.format(distanceKm*1000)+' м'};
}
