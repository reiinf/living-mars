"""Non-deterministic offline microbenchmark; do not treat as phone timing."""
import time,platform
from check import *
for lev in [1,2,3,4]:
    samples=[]
    for _ in range(3):
        t=time.perf_counter(); result=steady(lev,SOL); samples.append(time.perf_counter()-t)
    print(f"{result['cells']} cells, {result['steps']} dynamical steps: median {np.median(samples):.4f}s per model sol, range {min(samples):.4f}..{max(samples):.4f}s")
print(platform.processor(), platform.machine(), platform.python_version(), np.__version__)
