import json, math, sys
R = [json.loads(l) for l in open("calibration2.jsonl")]
hi = [r for r in R if r["e"] > .1]; top = [r for r in R if r["e"] > .2]; lo = [r for r in R if r["e"] < .05]
print(len(R), "runs; e>10%", len(hi), " e>20%", len(top), " e<5%", len(lo))
for k in ("eta", "z", "z_m", "z_b"):
    allowed = len(hi) - math.ceil(.95 * len(hi))
    t = min(sorted(r[k] for r in hi)[allowed], min(r[k] for r in top))      # warn when value > t: just below
    p = 10 ** (math.floor(math.log10(t)) - 1); t = (math.ceil(t / p - 1e-9) - 1) * p
    print(f"{k:4s} t {t:.3g}  e>10% warn {sum(r[k]>t for r in hi)}/{len(hi)}  e>20% {sum(r[k]>t for r in top)}/{len(top)}  e<5% warn {sum(r[k]>t for r in lo)}/{len(lo)} = {100*sum(r[k]>t for r in lo)/len(lo):.0f}%",
          "lowest among e>20%:", [(r["case"], r["cut"], r["n"], r["rh"], round(r["e"], 3), round(r[k], 4)) for r in sorted(top, key=lambda r: r[k])[:3]])
    print("     false:", [(r["case"], r["cut"], r["n"], r["rh"], round(r["e"], 3), round(r[k], 4)) for r in lo if r[k] > t][:14])
