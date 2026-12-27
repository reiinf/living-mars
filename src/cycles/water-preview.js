import {AREA,advancePair,makePair,validate,waterMass,zeroBudget} from './water.js';
// No world reference, callbacks into a timeline, events, Date.now, or network. A caller passes
// a *copy* of this one archived instant (not end-of-day diagnostic flows or a future frame).
export function snapshotInput(age,hydroSite){
  if(!(Number.isFinite(age)&&age>=0&&hydroSite?.diagnostics))throw Error('Missing archived instant');
  const {ice,liquid,vapor,groundTempC,diagnostics}=hydroSite;
  return {age,ice,liquid,vapor,groundTempC,t:diagnostics.localTempC,p:diagnostics.localPressureMbar};
}
const stock=c=>c.map(x=>({iceKg:AREA*x.ice,liquidKg:AREA*x.liquid,vaporKg:AREA*x.vapor,groundTempC:x.groundTempC}));
export function previewWaterPair(model,snapshot,{days=30,stepHours=3,tiltDeg=30,southVisible=1,
  northVisible=1,exchangeHours=6,albedo=.25,transmission=.75,emissivity=.97,northIceShare=.5}={}){
  if(!(Number.isFinite(days)&&days>0&&days<=687&&Number.isFinite(stepHours)&&stepHours>=1&&stepHours<=24&&
       Number.isFinite(northIceShare)&&northIceShare>=0&&northIceShare<=1&&
       Number.isFinite(snapshot.age)&&snapshot.age>=0))throw Error('Invalid diagnostic interval or initial visible ice distribution');
  const settings={tiltDeg,southVisible,northVisible,exchangeHours,albedo,transmission,emissivity};
  const {ice,liquid,vapor,groundTempC}=snapshot,pair=makePair({ice,liquid,vapor,groundTempC});
  pair[0].ice=ice*northIceShare/AREA;pair[1].ice=ice*(1-northIceShare)/AREA;
  const total=waterMass(pair),start=stock(pair);
  const scenario=(o)=>{
    let c=pair;
    const b=zeroBudget(),n=Math.ceil(days/(stepHours/24));
    const peaks=start.map(x=>({iceKg:x.iceKg,liquidKg:x.liquidKg,vaporKg:x.vaporKg})),
      maxSimultaneous={iceKg:start[0].iceKg+start[1].iceKg,liquidKg:start[0].liquidKg+start[1].liquidKg,vaporKg:start[0].vaporKg+start[1].vaporKg};
    for(let i=0;i<n;i++){
      const a=i*stepHours/24,dt=Math.min(stepHours/24,days-a);
      if(dt<=0)break;
      const next=advancePair(c,model,{t:snapshot.t,p:snapshot.p,day:snapshot.age+a+dt*.5},o,dt);
      c=next.state;
      for(const k in b)b[k]+=next.budget[k];
      for(const phase of ['ice','liquid','vapor']){
        const k=phase+'Kg';
        for(let j=0;j<2;j++)peaks[j][k]=Math.max(peaks[j][k],AREA*c[j][phase]);
        maxSimultaneous[k]=Math.max(maxSimultaneous[k],AREA*(c[0][phase]+c[1][phase]));
      }
    }
    return {closing:stock(c),totalClosingKg:waterMass(c),massErrorKg:waterMass(c)-total,
      toSouthKg:b.northToSouth,toNorthKg:b.southToNorth,netToSouthKg:b.northToSouth-b.southToNorth,
      grossTransferredKg:b.northToSouth+b.southToNorth,retainedIceKg:c.map(x=>AREA*x.ice),
      iceChangeKg:c.map((x,j)=>AREA*x.ice-start[j].iceKg),phaseMaxKgByFacet:peaks,phaseMaxKgSimultaneous:maxSimultaneous,
      liquidAtSampledEndsDays:[b.wetNorthDays,b.wetSouthDays],
      vaporTransferLatentNetMJ:b.latentNorthToSouthMJ,vertical:{meltKg:b.melt,freezeKg:b.freeze,
        sublimationKg:b.sublimation,depositionKg:b.deposition,evaporationKg:b.evaporation,condensationKg:b.condensation},
      boundaryHeatMJ:b.boundaryHeatMJ};
  };
  return {status:'условная диагностика, не история мира',controlAreaM2:1,siteId:model.site.id,
    archivedAge:snapshot.age,durationEarthDays:days,stepHours,northIceShare,settings,
    boundary:'Зафиксированы температура воздуха и давление выбранного снимка; модельный сезон меняет только освещение. Это не прогноз погоды.',
    heldTempC:snapshot.t,heldLocalPressureMbar:snapshot.p,starting: start,startingWaterKg:total,
    withoutWind:scenario(validate({...settings,exchangeHours:Infinity})),withWind:scenario(validate(settings))};
}
