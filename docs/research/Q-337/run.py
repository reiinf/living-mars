"""Reproduce the conditional cold CIA screen on exact Q336 benchmark fixtures."""
import argparse,hashlib,json
from pathlib import Path
import hdf,transfer as t
HERE=Path(__file__).resolve().parent
PROTOCOL='9924de9062b2c9b87ef81216267f2d4aaee4029dfaad43e6c8dd6d9067a779f1'
FIXTURE='41a6884b9823f485ed8d7b088b66f950c6e7c7d0e94a10dbaddcf374129138fa'
BASE='a187d6e0e990534b6dfb838a77cb6ef4ed1e9f5f'
def run(q336,optical):
    hdf.require(hashlib.sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest()==PROTOCOL,'protocol changed')
    f=(q336/'fixture.json').read_bytes();hdf.require(hashlib.sha256(f).hexdigest()==FIXTURE,'fixture changed')
    fixture=json.loads(f)
    k,c=hdf.load(optical);sp=t.spectral_grid(k,c)
    cases=[]
    for profile in fixture['profiles']:
        coarse=t.profile(k,c,sp,profile,128);fine=t.profile(k,c,sp,profile,256)
        differences={}
        for name in t.MODES:
            a,b=coarse['modes'][name],fine['modes'][name]
            for z in (a,b):hdf.require(abs(z['boundary_flux_identity_residual_W_m2'])<1.e-7,'radiative boundary identity')
            differences[name]={
              'resolution_OLR_W_m2':abs(a['OLR_W_m2']-b['OLR_W_m2']),
              'resolution_down_W_m2':abs(a['down_surface_W_m2']-b['down_surface_W_m2']),
              'numerical_reference_screen_both_within5_on_fine':max(b['abs_OLR_reference_error_W_m2'],b['abs_down_reference_error_W_m2'])<=5.}
            differences[name]['resolution_screen_both_within1']=max(differences[name]['resolution_OLR_W_m2'],differences[name]['resolution_down_W_m2'])<=1.
        both_screen=all(x['numerical_reference_screen_both_within5_on_fine'] for x in differences.values())
        resolution=all(x['resolution_screen_both_within1'] for x in differences.values())
        cases.append(dict(profile=profile['profile'],reference={'OLR_W_m2':profile['source_dry_OLR_W_m2'],'down_surface_W_m2':profile['source_dry_down_surface_W_m2']},
            coarse=coarse,fine=fine,coarse_fine=differences,all_fine_conditional_both_within5=both_screen,
            all_refinement_both_within1=resolution,full_optical_domain_supported=False,
            full_Q336_gate_pass=False,dense_followon_permitted=False))
    return dict(block='Q337',base_commit=BASE,protocol_sha256=PROTOCOL,q336_fixture_sha256=FIXTURE,external_optical_input_pins=hdf.PINS,
        independent_stand_not_vendor_runtime=True,g_constant_m_s2=t.G,co2_vmr=t.X,molar_mass_kg_mol=t.M,
        original_rank_weight_sum=float(k['weights'].sum()),rank_weights_normalized=(k['weights']/k['weights'].sum()).tolist(),
        spectral_subbins=len(sp['mid']),control=t.controls(),profiles=cases,
        decision='Conditional cold CIA stress diagnostic only; not a physical uncertainty bound or validated climate. Missing actual cold CIA support remains. No 144/193/223 mbar follow-on.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--q336',type=Path,default=HERE.parent/'Q-336');a.add_argument('--optical',type=Path,required=True,help='directory with exact tagged vendor HDF names CO2-k.h5 and CO2-CO2-CIA.h5; not committed')
    v=a.parse_args();print(json.dumps(run(v.q336,v.optical),indent=2,ensure_ascii=False,allow_nan=False))
