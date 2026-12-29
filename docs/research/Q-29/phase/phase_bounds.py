"""Finite-volume geometry counterexamples, not a model or calibrated bound on IX."""
import json, math
from pathlib import Path
src=Path(__file__).resolve().parents[2]/"Q-28/results.json"
q28=json.loads(src.read_text())
rho_s=2160.0  # assumed compact anhydrous NaCl kg/m3
rho_i=917.0 # approximate pure ice kg/m3
Lf=334000.0 # J/kg approximate water latent heat
def topology(v,vp):
    f=v/vp
    assert 0<=f<=1
    # identical cylindrical tubes, common radius, fixed length;
    # reductions in Q and k defined at fixed pressure drop and bulk geometry.
    return {"occupied_fraction":f,"uniform_coating_k_ratio":(1-f)**2,
            "parallel_tubes_closed_k_ratio":1-f,
            "transverse_all_tubes_plug_ratio":float(f==0)}
def evaluate():
    out={}
    for site,r in q28.items():
        w,s=r["w"],r["s"]; vp=r["input"]["gas"]
        v=s/rho_s
        # Extreme all-salt scenario: all solute transfers and all its water evaporates.
        # This is cumulative availability only, not a simultaneous volume.
        entry={"initial_kg":{"water":w,"salt":s},"pore_volume_m3":vp,
               "all_salt_precipitated_kg":s,"water_vapour_kg":w,
               "remaining_liquid_water_kg":0.0,"dissolved_salt_kg":0.0,
               "compact_salt_m3":v,"salt_geometry":topology(v,vp),
               "ice":[]}
        for ice in (0,0.1,1):
            assert ice<=w
            vi=ice/rho_i
            entry["ice"].append({"ice_kg":ice,"water_liquid_elsewhere_kg":w-ice,
                "salt_untransferred_kg":s,"latent_heat_removed_J":ice*Lf,
                "ice_m3":vi,"ice_geometry":topology(vi,vp)})
        out[site]=entry
    return out

if __name__=="__main__":
    r=evaluate()
    for x in r.values():
        assert math.isclose(x['all_salt_precipitated_kg']+x['dissolved_salt_kg'],x['initial_kg']['salt'])
        assert math.isclose(x['water_vapour_kg']+x['remaining_liquid_water_kg'],x['initial_kg']['water'])
        for a in x['ice']:
            assert math.isclose(a['ice_kg']+a['water_liquid_elsewhere_kg'],x['initial_kg']['water'])
    assert topology(0,1)["transverse_all_tubes_plug_ratio"]==1
    assert topology(1,1)["uniform_coating_k_ratio"]==0
    assert topology(.5,1)["uniform_coating_k_ratio"]==.25
    print(json.dumps(r,indent=2,sort_keys=True))
