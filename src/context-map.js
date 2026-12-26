// Q-00 observational context. Edge bounds of the USGS controlled CTX mosaic
// crop, north-up in a simple-cylindrical map. No simulation or crater rendering.
export const ELYSIUM_CTX=Object.freeze({
 src:'./assets/context/elysium-ctx-48m.webp',width:1024,height:1024,pixelMetres:48,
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
