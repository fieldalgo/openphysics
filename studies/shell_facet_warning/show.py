import json,sys
T=json.load(open("thresholds.json"))
for f in sys.argv[1:]:
    for l in open(f):
        r=json.loads(l); w=("1" if r["chi"]>T["chi_star"] else "-")+("2" if r["omega"]>T["omega_star"] and r["chi"]>T["chi2_star"] else "-")
        print(f"{r['case']} {r['cut']} n{r['n']:3d} R/h{r['rh']:4d} chi {r['chi']:7.4f} max {r['chi_max']:7.3f} e {100*r['e']:8.2f}% rms {100*r['rms']:7.2f}% om {r['omega']:.2f} al {r['alike']:+.2f} warn {w}"+(f" away {100*r['e_away']:.2f}%" if "e_away" in r else ""))
