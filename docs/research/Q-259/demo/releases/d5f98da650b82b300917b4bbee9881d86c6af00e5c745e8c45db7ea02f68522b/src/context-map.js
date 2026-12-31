// Q-00 observational context. Edge bounds of the USGS controlled CTX mosaic
// crop, north-up in a simple-cylindrical map. No simulation or crater rendering.
export const ELYSIUM_CTX=Object.freeze({
 src:'../../../../../../assets/context/elysium-ctx-48m.webp',width:1024,height:1024,pixelMetres:48,
 west:165.18481593516637,east:166.01403990515246,
 south:7.735712186801288,north:8.564936156787367,
 source:'NASA MRO/CTX · USGS Astrogeology',projection:'simple-cylindrical',
 sourceUrl:'https://astrogeology.usgs.gov/search/map/mars_ctx_controlled_equatorial_mosaics',
 doi:'https://doi.org/10.1029/2022EA002443'
});
export function contextPosition({lat,lon},extent=ELYSIUM_CTX){
 if(!Number.isFinite(lat)||!Number.isFinite(lon)||lat<extent.south||lat>extent.north||lon<extent.west||lon>extent.east)return null;
 return {x:(lon-extent.west)/(extent.east-extent.west),y:(extent.north-lat)/(extent.north-extent.south)};
}

// Approximate visible trough axis manually traced against the real USGS CTX
// 12 m crop: a cartographic guide, not a published geological fault geometry.
// It is distinct from FRACTURE_SITE, the unchanged fictional scenario anchor.
// The nearest traced point is about 5 km from that anchor; uncertainty is
// several hundred metres. Stored decimal precision is for projection only.
export const OBSERVED_FISSURE_SITE=Object.freeze({lat:7.918891836780616,lon:165.77837115647483});
export const OBSERVED_FISSURE_TRACE=Object.freeze([
 [8.0564,165.448],[8.0491,165.4682],[8.0426,165.4885],[8.0337,165.5087],[8.024,165.529],[8.0127,165.5492],
 [8.0013,165.5695],[7.9908,165.5897],[7.9762,165.61],[7.9625,165.6302],[7.9503,165.6504],[7.9398,165.6707],
 [7.9325,165.6909],[7.9276,165.7112],[7.9252,165.7314],[7.9244,165.7517],[7.922,165.7638],[7.9195,165.776],
 [7.9163,165.7881],[7.9131,165.8003],[7.909,165.8124],[7.9041,165.8245],[7.8985,165.8367],[7.8936,165.8488],
 [7.8888,165.861],[7.8839,165.8731],[7.875,165.8934],[7.8661,165.9136],[7.858,165.9339],[7.8507,165.9541],[7.8458,165.9744]
].map(([lat,lon])=>Object.freeze({lat,lon})));
