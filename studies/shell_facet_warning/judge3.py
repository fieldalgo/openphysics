import json
P=[]; drop=[]
for l in open("gates3.jsonl"):
    r=json.loads(l)
    if r["gap"] is not None and r["gap"]>.005: drop.append((r["case"],r["rh"],round(r["gap"],4))); continue
    for a,b in (("8","16"),("16","32")): P.append((r["case"],r["rh"],int(a),r["e"][a],r["e"][b],r["change"][a+"-"+b]))
print("pairs",len(P),"dropped",drop)
def g(P,t):
    hi=[p for p in P if p[3]>.1]; top=[p for p in P if p[3]>.2]; lo=[p for p in P if p[3]<.05]; sm=[p for p in P if p[5]<=.05]
    print(t,"G1",sum(p[5]>.05 for p in hi),"/",len(hi)," >20%",sum(p[5]>.05 for p in top),"/",len(top),"G2",sum(p[5]>.05 for p in lo),"/",len(lo),"G3 small",len(sm),"e2>10%",sum(p[4]>.1 for p in sm),"e2<5%",sum(p[4]<.05 for p in sm),"max e2 %.4f"%max(p[4] for p in sm),"| change>5% though e2<5%",sum(p[5]>.05 and p[4]<.05 for p in P),"/",sum(p[4]<.05 for p in P))
g(P,"judged")
for p in P: print("%s R/h%g n%d e1 %.2f%% e2 %.2f%% change %.2f%%"%(p[0],p[1],p[2],100*p[3],100*p[4],100*p[5]))
Q=[]
for l in open("gates3.jsonl"):
    r=json.loads(l)
    for a,b in (("8","16"),("16","32")): Q.append((r["case"],r["rh"],int(a),r["e"][a],r["e"][b],r["change"][a+"-"+b]))
g(Q,"with the dropped (report)")
