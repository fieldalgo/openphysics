"""The listed slow tests (no CAD files) in N runners of three shares, as argument files for pytest."""
import collections
import pathlib
import sys
sys.path.insert(0, "tools/shards")
import openphysics_shard as o
part, parts = int(sys.argv[1]) - 1, int(sys.argv[2])
root = pathlib.Path(".").resolve()
slow, seconds, cad, mem = o.load_slow_tests()[0], o.load_durations(), o.load_cad_files(), o.load_memory_files()
slow = {n: v for n, v in slow.items() if n.split("::")[0] not in cad and (root / n.split("::")[0]).is_file()}
files = {n.split("::")[0] for n in slow}
weight, split, _ = o.split_large_files(files, seconds, slow, o.load_split_files(), root)
units, stands = set(), {}
w = collections.Counter()
tests = collections.defaultdict(list)
for group in o.load_same_process():
    stands.update({f: group[0] for f in group})
for name, value in slow.items():
    unit = o.unit_of(name, split)
    unit = stands.get(unit, unit)
    # tests of a whole file share work: its own time counts, not the sum of what each takes alone
    w[unit] += value
    tests[unit].append(name)
for unit in w:
    file = unit.split("::")[0]
    w[unit] = min(w[unit], weight.get(unit, seconds.get(file, w[unit])))
plan = o.assign_lanes(list(w), w, parts, 2, mem)
load = collections.Counter()
for unit, lane in plan.items():
    load[lane] += w[unit]
for lane in range(3):
    names = sorted(n for unit, k in plan.items() if k == 3 * part + lane for n in tests[unit])
    pathlib.Path(sys.argv[3], f"args-{lane}.txt").write_text("".join(n + "\n" for n in names), encoding="utf-8")
ends = [(load[3 * i] + max(load[3 * i + 1], load[3 * i + 2])) / 60 for i in range(parts)]
print(len(slow), "tests,", round(sum(w.values()) / 60), "min by the old times; runners", round(min(ends), 1), "to", round(max(ends), 1))
