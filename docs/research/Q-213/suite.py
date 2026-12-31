"""Reproducible selected actual banks, independent numerical control."""
from column import run
for m in (1,2):
 for h in (1.5625,.78125,.390625,.1953125):run(m,257,h)
 for h in (1.5625,.78125):
  for c in (114,120,163):run(m,c,h)
 run(m,257,.78125,'LSODA',rtol=5e-10)
