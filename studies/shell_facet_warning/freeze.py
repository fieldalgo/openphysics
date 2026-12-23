import json, math
import numpy as np
R = [json.loads(l) for l in open("calibration.jsonl")]
def largest(rows):
    rows = sorted(rows, key=lambda r: r["chi"]); best = 0.0
    for r in rows:
        if r["e"] > 0.05: break
        best = r["chi"]
    first = next(r for r in rows if r["e"] > 0.05)
    p = 10 ** (math.floor(math.log10(best)) - 1)
    return best, math.floor(best / p + 1e-9) * p, first
alt = [r for r in R if r["cut"] == "alt"]; one = [r for r in R if r["cut"] == "one"]
a, b = largest(alt), largest(one)
gm = lambda rows, t: float(np.exp(np.mean([np.log(r["e"] / r["chi"]) for r in rows if r["chi"] > t])))
wa = max(r["omega"] for r in alt); wo = min(r["omega"] for r in one)
T = dict(chi_star=round(a[1], 6), chi2_star=round(b[1], 6), omega_star=(wa + wo) / 2, c=gm(alt, a[1]), c2=gm(one, b[1]))
print(T, "omega", wa, wo); print("first above 5 %: alt", a[2]["case"], a[2]["chi"], a[2]["e"], "one", b[2]["case"], b[2]["chi"], b[2]["e"])
for name, rows, t, c in (("alt", alt, T["chi_star"], T["c"]), ("one", one, T["chi2_star"], T["c2"])):
    warn = [r for r in rows if r["chi"] > t]
    print(name, "warn", len(warn), "of", len(rows), "| e<5% that warn", sum(r["e"] < .05 for r in warn), "of", sum(r["e"] < .05 for r in rows),
          "| e>10% silent", sum(r["e"] > .1 and r["chi"] <= t for r in rows), "| estimate within 3x", sum(1/3 <= c*r["chi"]/r["e"] <= 3 for r in warn))
json.dump(T, open("thresholds.json", "w"), indent=1)
