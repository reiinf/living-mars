import argparse,run
ap=argparse.ArgumentParser();ap.add_argument('group',choices=['check','mesh','half','all']);a=ap.parse_args()
if a.group in ('check','all'):
 for name in run.GUARDS:
  run.checkpoint(name,'split',1200);run.checkpoint(name,'joint',1200)
 for name in ('contact-shallow-closed','quarter-deep-closed','half-deep-closed'):
  for dt in (600,300):
   run.checkpoint(name,'split',dt);run.checkpoint(name,'joint',dt)
if a.group in ('mesh','all'):
 for conf in run.GEN[:4]:run.genesis(*conf)
if a.group in ('half','all'):
 for conf in run.GEN[4:]:run.genesis(*conf)
