// Vincendon (2013), doi:10.1016/j.pss.2012.12.005, Fig.9 middle panel.
// Direct (no aerosol) curve read at 300dpi to ~0.002 normalized reflectance.
// This is an atmosphere-corrected mean *surface* phase-function sensitivity for
// ordinary dry regolith and solar wavelengths, NOT TES TOA Lambert radiance.
// Zenith endpoints held at 5/85° values, not extrapolated. Frost uncalibrated.
export const directRatios=Object.freeze([[5,.907],[15,.918],[25,.935],[35,.963],[45,1],[55,1.034],[65,1.060],[75,1.091],[85,1.138]].map(Object.freeze));
function unit(x,k){if(!(Number.isFinite(x)&&x>=0&&x<=1))throw RangeError(k);return x;}
export function regolithRatio(mu){unit(mu,'mu');const deg=Math.acos(mu)*180/Math.PI;
 if(deg<=5)return directRatios[0][1];if(deg>=85)return directRatios.at(-1)[1];const i=Math.min(7,Math.floor((deg-5)/10)),a=directRatios[i],b=directRatios[i+1];return a[1]+(deg-a[0])*(b[1]-a[1])/10;}
// Isotropic diffuse irradiance has directional incidence weights 2mu dmu.
// Analytic integral over each incidence interval, plus bounded endpoints.
// In angle θ radians: dW=sin(2θ)dθ, albedo ratio piecewise linear in θ.
function integral(a,b,r0,r1){const slope=(r1-r0)/(b-a),c=r0-slope*a,F=x=>-c*Math.cos(2*x)/2+slope*(Math.sin(2*x)/4-x*Math.cos(2*x)/2);return F(b)-F(a);}
export const diffuseRatio=(()=>{const D=Math.PI/180,r=[[0,directRatios[0][1]],...directRatios,[90,directRatios.at(-1)[1]]];return r.slice(1).reduce((s,z,i)=>s+integral(r[i][0]*D,z[0]*D,r[i][1],z[1]),0);})();
export function angularAlbedo({bareAlbedo,frostAlbedo,frostFraction,amplitude=1}){
 unit(bareAlbedo,'bare A45');unit(frostAlbedo,'frost albedo');unit(frostFraction,'frost fraction');unit(amplitude,'angular sensitivity fraction');
 const ratio=x=>1+amplitude*(x-1);if(bareAlbedo*ratio(directRatios.at(-1)[1])>1)throw RangeError('surface directional >1');
 return mu=>({albedoDirect:(1-frostFraction)*bareAlbedo*ratio(regolithRatio(mu))+frostFraction*frostAlbedo,
  albedoDiffuse:(1-frostFraction)*bareAlbedo*ratio(diffuseRatio)+frostFraction*frostAlbedo});
}
