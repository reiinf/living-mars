"""Portable offline regression: checks research facts, not boilerplate test counts."""
import json, tempfile, unittest, sys
from pathlib import Path
from statistics import median
import resistance, check_operator, transfer_residual
H=Path(__file__).resolve().parent
def other(k):
    for p in (H.parent/k,H.parent/('mars-q20-'+k)):
        if p.is_dir():return p
    raise FileNotFoundError(k)
OBS=other('observations')/'hudson-runs.csv'
class Audit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out=resistance.main(OBS)
    def test_reference_calculations(self):
        gold=json.loads((H/'resistance.json').read_text())
        self.assertEqual(self.out,gold)
    def test_observed_support(self):
        p=self.out['support'];self.assertEqual({k:len(v) for k,v in p.items()},{'development':36,'cold':5,'high_pressure':7})
        self.assertEqual(len(set(sum(p.values(),[]))),48)
        selected=set(sum(p.values(),[])); self.assertEqual({q['gas'] for q in resistance.read(OBS) if q['run_id'] in selected},{'CO2'})
    def test_empirical_controls(self):
        p=self.out['primary'];self.assertGreater(p['const']['metrics']['pressure']['ln_abs'],1)
        self.assertLess(p['fick']['metrics']['pressure']['ln_abs'],p['mixed']['metrics']['pressure']['ln_abs'])
        self.assertLess(p['const']['metrics']['cold']['ln_abs'],p['fick']['metrics']['cold']['ln_abs'])
        self.assertGreater(self.out['same_lab_leave_thickness_out']['nogeom']['equal_L_ln_abs'],.7)
        self.assertLess(self.out['same_lab_leave_thickness_out']['const']['equal_L_ln_abs'],.2)
    def test_radius_gap_nonidentifiability(self):
        z=self.out['geometry_ambiguity']; self.assertLess(z['max_abs_J_disagreement_real_warm_design_fraction'],.025)
        crossed=next(q for q in z['crossed'] if q['p_Pa']==6000 and q['l_m']==.01)
        self.assertGreater(crossed['b_over_a_J'],1.8)
        self.assertGreater(max(v['flux_max_min'] for v in self.out['high_pressure_same_date_pairs'].values()),3.)
    def test_mass_and_scores(self):
        got=check_operator.run(other('model'),OBS)
        self.assertEqual(got['no_target_leak']['held_rows_mutated'],14)
        self.assertGreaterEqual(got['independent_dense']['steps'],1500)
        self.assertLess(got['independent_dense']['max_abs_errors_vs_dense_SI']['water'],3e-13)
        self.assertEqual(len(got['closed_equilibria']),4)
    def test_source_rows(self):
        x=json.loads((H/'source-check.json').read_text()); self.assertEqual(sum(r['numeric_fields_verified'] for r in x['results']),680)
    def test_external_resistance_residual_not_a_new_fit(self):
        r=transfer_residual.run(other('observations'))
        self.assertEqual(r,json.loads((H/'transfer-residual.json').read_text()))
        a,b=r['external_diagnostic'].values()
        self.assertEqual((a['n'],b['n']),(6,3))
        self.assertGreater(a['median_unexplained_s_m'],2*b['median_unexplained_s_m'])
    def test_direct_thickness(self):
        # Date medians avoid counting multiple adjacent samples as independent conditions.
        a=resistance.read(OBS)
        for group,refs in zip(('1','2','5','10'),((35.391,22.51),(50.054,20.50),(133.451,11.14),(213.072,6.885))):
            rows=[r for r in a if r['chamber']=='steel_warm' and r['group']=='warm_CO2_600' and r['lgroup']==group]
            days=sorted({r['date'] for r in rows})
            for f,ref in zip((lambda r:r['delta_rho_kg_m3']/r['J_kg_m2_s'],lambda r:r['J_kg_m2_s']*1e6),refs):
                v=median(median(f(r) for r in rows if r['date']==d) for d in days); self.assertAlmostEqual(v,ref,places=3)
if __name__=='__main__':unittest.main()
