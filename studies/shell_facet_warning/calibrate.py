import json, sys, time
from cases import c1, c2
case, cut = sys.argv[1:3]
for n in (8, 16, 32):
    for rh in (25, 50, 100, 200, 400, 800):
        t = time.time()
        _, r = {"C1": c1, "C2": c2}[case](rh, n, cut)
        print(json.dumps(dict(case=case, cut=cut, n=n, rh=rh, **r, s=round(time.time() - t, 1))), flush=True)
