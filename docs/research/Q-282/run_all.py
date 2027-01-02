"""Reproduce the deterministic set of predeclared Q282 comparisons.
This takes many minutes; independent file checks are in verify.py.
"""
import run,model as x
_,_,rec,micro,scope,hashes=x.e.chain()
short={'quarter-shallow-crossing','quarter-shallow-closed','quarter-shallow-mixed','contact-shallow-mixed','quarter-deep-closed','quarter-deep-mixed'}
for case in run.CASES:run.run(case,rec,micro,hashes,24 if case[0] in short else 74)
