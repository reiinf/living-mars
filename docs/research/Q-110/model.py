"""Read-only reservoir provenance/admission gate for Living Mars research.
No physical H2O enters IX. No conflation of unknown with measured zero.
Explicit hypothesis bank is distinct from canonical local columns.
"""
from pathlib import Path
import math,json,sys,importlib.util
import numpy as np
from scipy.spatial import cKDTree
HERE=Path(__file__).resolve().parent;P=HERE.parent;REPO=P.parents[1]
R=3396190.;A=4*np.pi*R**2

def load(name,p):
    z=importlib.util.spec_from_file_location(name,P/p);v=importlib.util.module_from_spec(z);sys.modules[name]=v;z.loader.exec_module(v);return v
q53=load('q110_q53','Q-53/remap.py')
q65=load('q110_q65','Q-65/model.py')
q56=q65.q56

# Identifier, provenance and support determine legal usage. Aliases Q53/56/65
# are the same reservoir lineage, not three stock additions.
REGISTRY={
 'IX_LOCAL_V7_V9':dict(kind='canonical-fictional-local-water',unit='kg/m² on three independent 1m² scenario columns',support='three explicit scenario support areas; geographic locations only, no regional representativeness',allowed='exact local-only diagnostic, no global remap',identity='IX-3-columns',reservoirs=['ice','liquid','vapor'],doubleCount=['poreRetainedKgM2','exposedLiquidKgM2','coverage are partitions/diagnostic, not new stock']),
 'IX_LOCAL_SALT':dict(kind='canonical-fictional-local-mineral',unit='kg/m² on same columns',support='same 1m² columns only',allowed='local salt total/dissolved partition, not water',identity='IX-3-salts'),
 'IX_LOCAL_GAS':dict(kind='canonical-fictional-local-dry parcel',unit='mol/m²',support='same 1m² columns; pressure contact not global humidity',allowed='local pressure diagnostic; no global H2O',identity='IX-local-dry-gas'),
 'IX_AIR':dict(kind='canonical-fictional-global-dry-gas',unit='mbar equivalent mass weight',support='global reference area; no spatial dry distribution initially',allowed='dry mass adapter (Q59/Q103); no global water species',identity='IX-global-dry-gas'),
 'IX_DEEP_GAS':dict(kind='canonical-fictional-global-dry-gas',unit='mbar equivalent mass weight',support='unlocated remaining geological dry mixture',allowed='no water conversion or new degassing',identity='IX-global-dry-gas'),
 'IX_BOUND_GAS':dict(kind='canonical-fictional-global-bound-dry-gas-derived mass',unit='mbar equivalent mass weight',support='global dry-derived ledger, not total mineral oxide',allowed='not water; without paired hydrogen cannot infer H2O',identity='IX-global-dry-gas'),
 'IX_ESCAPED_GAS':dict(kind='canonical-fictional-global-escaped-dry-gas',unit='mbar equivalent mass weight',support='already escaped; global ledger only',allowed='not available, not water',identity='IX-global-dry-gas'),
 'IX_DEEP_HEAT':dict(kind='canonical-fictional-heat proxy',unit='degree-equivalent',support='global scalar not resolved geologic heat',allowed='not kg, not independently measured melt energy',identity='IX-geological-heat'),
 'IX_GLOBAL_H2O_UNDEFINED':dict(kind='missing model state',unit=None,support='no canonical global water ledger, polar/global atmosphere/underground water undefined',allowed='no nonzero H2O admission; tracked imported H2O can be zero in isolated dry control only',identity='no-global-water-in-IX'),
 'GRS_WEH':dict(kind='observed H2O-equivalent H concentration',unit='mass fraction, not kg',support='actual Odyssey gamma 5-degree grid and 10-degree smoothing; unknown material depth/access/chemical form',allowed='spatial observational coefficient only; no automatic water assignment',identity='GRS-source-H-equivalent'),
 'GRS_NEAR_SURFACE_POOL':dict(kind='explicit separate conditional bank',unit='kg from kg/m³×m×fraction×m²',support='covered GRS footprint, spherical exact target area coefficient; no map fill',allowed='conditional stand only with explicit rho,d,f; not actual accessible water or IX',identity='GRS-converted-one-bank'),
 'Q53_BANK':dict(kind='same hypothetical GRS bank alias',unit='kg',support='same measured area and assumed layer',allowed='alternative reference not additive',identity='GRS-converted-one-bank'),
 'Q56_BANK':dict(kind='same hypothetical GRS bank alias',unit='kg',support='same GRS assumption, finite phase exchanges',allowed='alternative numerical history not additive',identity='GRS-converted-one-bank'),
 'Q65_BANK':dict(kind='same hypothetical GRS bank alias',unit='kg',support='same GRS assumption, terrain/vertical exchange',allowed='alternative numerical history not additive',identity='GRS-converted-one-bank'),
 'USGS_POLAR_UNITS':dict(kind='geologic area map',unit='category and m²',support='SIM3292 1:20 million selected polygons rasterized at 0.25 degrees',allowed='geometry descriptive, no thickness/phase or mass; code 2 mostly CO2 not H2O',identity='polar-geometry-observation'),
 'NORTH_SHARAD_POLAR_MATERIAL':dict(kind='radar volume estimate',unit='m³ material',support='northern selected layered deposits; planetary map mass distribution unavailable',allowed='separate Q48 volume sensitivity only, no sum with GRS without 3D overlap/access',identity='Q48-polar-volume'),
 'SOUTH_MARSIS_POLAR_MATERIAL':dict(kind='radar volume estimate',unit='m³ material',support='southern selected layered deposits; planetary map mass distribution unavailable',allowed='separate Q48 volume sensitivity only, no sum with GRS without 3D overlap/access',identity='Q48-polar-volume'),
 'Q48_POLAR_HEAT':dict(kind='conditional mobilization calculation',unit='J and conditional kg',support='same Q48 polar material, assumes ice fraction and delivered heat',allowed='not additive with Q48 polar material or another energy path',identity='Q48-polar-volume'),
 'SWIM':dict(kind='observational ice consistency/possible shallow depth',unit='method-dependent indicator',support='multiinstrument mapping; not new quantitative mass archive in this gate',allowed='future geological access constraint only; no multiply by map probability',identity='SWIM-not-mass'),
 'MOLA':dict(kind='observed topography',unit='m above areoid, reference sphere areas m²',support='MGS altimetry; terrain not liquid/ice volume or stratigraphy',allowed='geometry/pressure reference only',identity='MOLA-geometry'),
 'UNKNOWN_GRS_AREA':dict(kind='missing observations',unit='m²',support='GRS masked cells; includes polar and lower latitude gaps',allowed='retain unknown, no imputation and no inferred zero physical water',identity='unobserved-H-equivalent'),
}
class GateError(ValueError):pass

def number(x):return isinstance(x,(int,float,np.floating,np.integer)) and not isinstance(x,(bool,np.bool_)) and math.isfinite(x)

def area_rows(nlat,nlon):
    lat=np.linspace(np.pi/2,-np.pi/2,nlat+1,dtype=float)
    return R**2*(2*np.pi/nlon)*(np.sin(lat[:-1])-np.sin(lat[1:]))

def source_data():
    data=json.loads((REPO/'assets/ice-context/index.json').read_text());g=data['water'];pol=data['polar']
    assert (g['width'],g['height'],g['cellDeg'],g['west'],g['north'])==(72,36,5,-180,90)
    assert (pol['width'],pol['height'],pol['cellDeg'],pol['west'],pol['north'])==(1440,720,.25,-180,90)
    vals=np.array([[np.nan]*3 if v is None else v for v in g['values']],float).reshape(36,72,3)/100
    valid=np.isfinite(vals[:,:,0]);assert valid.sum()==g['validCells'] and np.array_equal(np.isfinite(vals).all(axis=2),valid)
    if np.any((vals[valid]<0)|(vals[valid]>1)):raise GateError('GRS observation range')
    ar=np.broadcast_to(area_rows(36,72)[:,None],valid.shape).copy()
    return data,vals,valid,ar

def polar_overlap(data,valid):
    # Grids are nested exactly 5deg / .25deg =20, not a resampling guess.
    pol=data['polar'];p=np.zeros((720,1440),np.uint8)
    for i,row in enumerate(pol['rows']):
        last=0
        for l,h,c in zip(row[0::3],row[1::3],row[2::3]):
            if not last<=l<h<=1440 or not 1<=c<=8:raise GateError('invalid polar raster')
            p[i,l:h]=c;last=h
    mask=np.repeat(np.repeat(valid,20,axis=0),20,axis=1);pr=area_rows(720,1440);areas=np.broadcast_to(pr[:,None],p.shape)
    counts=np.bincount(p.ravel(),minlength=9);assert np.array_equal(counts,np.asarray(pol['counts']))
    table=[]
    for i in range(9):
        m=p==i;at=float(areas[m].sum(dtype=np.longdouble));ac=float(areas[m&mask].sum(dtype=np.longdouble));au=float(areas[m&~mask].sum(dtype=np.longdouble));table.append(dict(code=i,areaM2=at,GRSCoveredAreaM2=ac,GRSUnknownAreaM2=au,coverage=(ac/at if at else None)))
    return table,p

def mesh(n):
    if type(n)is not int or n not in (320,1280):raise GateError('actual mesh only')
    with np.load(P/f'Q-53/mesh-{n}.npz')as q,np.load(P/f'Q-59/terrain-{n}.npz')as t:
        m=q53.geo.Mesh(2 if n==320 else 3,R)
        if not (np.array_equal(q['xyz'],t['xyz']) and np.array_equal(m.xyz,q['xyz']) and np.array_equal(m.area,q['meshArea']) and np.array_equal(t['meshArea'],m.area)):raise GateError('mesh provenance mismatch')
        return dict(xyz=q['xyz'].copy(),area=q['meshArea'].copy(),quadratureArea=q['sampledArea'].copy(),support=q['validSupportFraction'].copy(),coefficient=q['coefficientPerExactCellArea'].copy(),low=q['lowPerExactCellArea'].copy(),high=q['highPerExactCellArea'].copy(),terrainM=t['elevationMean'].copy()),m

def admit(mode,sources,n=320,*,density=None,thickness=None,accessible_fraction=None):
    """Strictly distinct scope. Returned water array is kg/m² of full cell.
    Zero imported water does not mean zero native physical water. No direct
    mapping of canonical 3 columns. No simultaneous aliases or stock paths."""
    if mode not in ('dry_shadow','conditional_GRS') or not isinstance(sources,(list,tuple)) or any(not isinstance(s,str)or s not in REGISTRY for s in sources):raise GateError('explicit scope and known source IDs required')
    me,m=mesh(n)
    if mode=='dry_shadow':
        if sources or any(v is not None for v in (density,thickness,accessible_fraction)):raise GateError('dry shadow cannot import a stock or assignment')
        return dict(scope='zero imported tracked H2O only; actual global water undefined',lineage=None,water=np.zeros(n),unknown=me['support']==0,knownSupport=me['support'].copy())
    if len(sources)!=1 or REGISTRY[sources[0]]['identity']!='GRS-converted-one-bank':raise GateError('exactly one GRS conditional lineage; no source merges or aliases together')
    if not all(number(v)for v in (density,thickness,accessible_fraction)) or not(1200<=density<=1600 and 0<=thickness<=1 and 0<=accessible_fraction<=1):raise GateError('explicit scenario 1200..1600 kg/m³, 0..1m, 0..1 availability; not measurement')
    # Same operation order as Q56/Q65; exact coefficient integral, not
    # covered fraction times full area (the latter approximates coverage).
    W=me['coefficient']*density*thickness*accessible_fraction
    if np.any(~np.isfinite(W)|(W<0)) or np.any(W[me['support']==0]!=0):raise GateError('invalid finite bank')
    return dict(scope='separate conditional GRS stand not IX',lineage='GRS-converted-one-bank',water=W,unknown=me['support']==0,knownSupport=me['support'].copy())

def site_cell(lat,lon,m):
    t,l=np.deg2rad([lat,lon]);pt=np.array([[math.cos(t)*math.cos(l),math.cos(t)*math.sin(l),math.sin(t)]])
    return int(q53.locate(pt,m,cKDTree(m.xyz),q53.inward(m))[0])
