"""Transcription from read-only DOM report, real published browser harness; raw field arrays not exposed by Q142."""
import json
from pathlib import Path
P=Path(__file__).resolve().parent
# Each row: name, three wall milliseconds, three worker milliseconds,
# flux count/exact/maxAbsolute/maxScaled/worst, optional group equivalent.
rows=[
('archive22-both',[15.5,6.1,6.7],[14.7,5.4,6],[418,235,1.9895196601282805e-12,.003138416565208695,194],[30234,28198,2.3283064365386963e-10,.001794527737614318,20467]),
('archive22-clear',[4.8,4.4,4.4],[4.3,4,3.9],[418,280,1.7053025658242404e-13,.000374434308110469,59],[30234,28348,2.3283064365386963e-10,.0002801356391840695,20467]),
('archive22-sw_only',[5.2,5.3,5],[4.7,4.9,4.8],[418,230,1.9895196601282805e-12,.003138416565208695,194],[30234,28322,2.3283064365386963e-10,.001794527737614318,20467]),
('archive22-lw_abs',[8.1,8.7,6.7],[7.3,8.2,6.3],[418,284,8.242295734817162e-13,.0013680724452200146,324],[30234,28355,2.3283064365386963e-10,.0002801356391840695,20467]),
('sphere_cold_seed-both',[51.3,47.5,54.3],[50.6,46.8,53.7],[6080,4162,2.557953848736361e-12,.005242696710076246,4883],[40312,37701,9.313225746154783e-10,.0005607706512766829,10158]),
('sphere_cold_seed-clear',[56.4,50.5,47.6],[55.9,49.8,47.2],[6080,4184,2.557953848736361e-13,.0009315075056588564,457],[40312,37719,9.313225746154783e-10,.0005607706512766829,10158]),
('sphere_cold_seed-sw_only',[44.6,44.4,43.2],[43.9,43.9,42.5],[6080,4151,2.557953848736361e-12,.005242696710076246,4883],[40312,37710,9.313225746154783e-10,.0005607706512766829,10158]),
('sphere_cold_seed-lw_abs',[42.6,74,45],[42.1,72,44.1],[6080,4190,2.557953848736361e-13,.0009315075056588564,457],[40312,37697,9.313225746154783e-10,.0005607706512766829,10158]),
('sphere_cold_surface-both',[52.6,47.4,46.8],[50,46.6,46.2],[6080,4158,2.9274360713316128e-12,.0055932788251580245,5396],[40312,38873,9.313225746154783e-10,.0049963376699588115,20228]),
('sphere_dry-both',[42.9,42.4,45.1],[42.1,41.9,44.6],[6080,4116,3.410605131648481e-13,.0007432272939860202,479],[20156,19336,4.656612873077393e-10,.0005602726031973764,72]),
('seeded_cloud10800-stage0',[22.6,22.1,23.8],[22.1,21.6,23.4],[6080,4976,2.7921487344428897e-10,.007800174606120539,3681],None),
('seeded_cloud10800-stage4',[20.8,20.2,20.8],[20.4,19.7,20.3],[6080,4917,1.7644197214394808e-10,.006148987235124312,4887],None),
('seeded_clear10800-stage0',[19.9,20.2,22.1],[19.4,19.8,21.7],[6080,5037,5.0931703299283975e-11,.0007552456113388354,5397],None),
('seeded_clear10800-stage4',[18.8,17.8,18.5],[18.5,17.5,17.9],[6080,4994,5.820766091346741e-11,.000903597921692755,4656],None),
('seeded_cloud_sol-stage0',[22.1,23,20.3],[21.6,22.7,19.7],[6080,4987,5.384208634495734e-10,.0052117202575665,5191],None),
('seeded_cloud_sol-stage8',[18.9,23.8,25.5],[18.6,23.6,25.1],[6080,4925,4.0745362639427185e-10,.006881490063153163,4598],None)]
labels=['nonfinite','liquid','trace','temp','surfaceTemp','pressure','solarAngle','negativeStock','slant']
errors=['finite optical input','finite water-ice-only cloud; no liquid optics','actual Q101 trace dry optical limits','actual Q101 trace dry optical limits','finite optical boundary','gas table no extrapolation','finite optical boundary','finite constituent stock','finite optical slant numerical support']
fields=['count','exact','maxAbs','maxScaled','worst']
r=dict(scope='Observed served Q142 browser-test DOM, 2026-12-31 UTC; browser wall/worker durations transcribed to 0.1 ms; parity metrics exactly transcribed; no raw array export or HTTP byte digest exposed',url='https://reiinf.github.io/living-mars/docs/research/Q-142/browser-test.html',userAgent='Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/156.0.0.0 Safari/537.36',initMs=300.3,animationFrames=366,guards=[dict(label=k,error=v)for k,v in zip(labels,errors)],cases=[dict(name=k,wallMs=w,workerMs=t,parity=dict(zip(fields,p)),diagnostic=dict(zip(fields,d))if d else None,allRepeatedMetricsIdentical=True)for k,w,t,p,d in rows],limitations=['No frame gap/time distribution, only callbacks count; includes fixture loading and tests.','No browser heap/RSS measurements.','Browser report verifies each reference element within Q142 acceptance, not independent browser raw-field audit.','Resource performance entries inaccessible in read-only browser scope; exact served file digest not measured. Correct case names/counts, all parity and valid local module loading observed.'])
(P/'published-browser.json').write_text(json.dumps(r,indent=2)+'\n')
