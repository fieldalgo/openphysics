import json,glob
from simcase import Document
for f in ["elastic_plate","thermal_regions","fiber"]:
    d=json.load(open(f"../grid2d/examples/simcase/{f}.json"));d.setdefault("results",{})["mesh_check"]=True
    try: Document.from_dict(d).validate();print(f,"accepted")
    except Exception as e: print(f,getattr(e,"code",None),str(e)[:160])
for f in ["multiphysics_heated_slab"]:
    d=json.load(open(f"../grid2d/examples/simcase/{f}.json"));d.setdefault("results",{})["mesh_check"]=True
    try: Document.from_dict(d).validate();print(f,"accepted")
    except Exception as e: print(f,getattr(e,"code",None),str(e)[:160])
import collections;c=collections.Counter()
for f in glob.glob("../grid2d/examples/simcase/*.json"):
    d=json.load(open(f))
    for p in (d.get("physics") or {}).values():
        if p.get("type") in("thermal.steady2d","mechanics.elasticity2d","mechanics.thermoelastic2d"): print(f.split("/")[-1],p["type"],d["mesh"])
