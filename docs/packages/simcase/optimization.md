# Design optimization

**English** | [한국어](../../locales/ko/pages/packages/simcase/optimization.md)

[simcase overview](overview.md)

`simcase.optimize` turns parameters of a model document into design variables with bounds,
and values of the run's `summary.json` into an objective and constraints. It searches with
`scipy.optimize`. Each evaluation is an ordinary run of an ordinary document: a
[sweep point](sweep_point.md) with each variable's leaf replaced, read by the public reader
and run by `simcase.run`. The document format does not change: the optimization is
described by a separate spec.

```python
from simcase import optimize

result = optimize({
    "model": "slab.json",
    "variables": [{"name": "L", "path": "geometry.parameters.L.value",
                   "lower": "1 mm", "upper": "50 mm", "start": "10 mm"}],
    "objective": {"variable": "L", "goal": "minimize"},
    "constraints": [{"result": "maximum_temperature", "lower": "350 K"}],
})
result.status                      # "converged"
result.optimum["texts"]["L"]       # the optimum as written into the document, in mm
result.history                     # every evaluation
result.save("out")                 # optimization.json and the optimum's model.json
```

```bash
python -m simcase optimize spec.json              # a report; exit 0 converged, 1 not, 2 refused
python -m simcase optimize spec.json --json -o out
```

The [MCP server](mcp_server.md) offers the same as the tool `simcase_optimize`.

## The spec

| Key | Value |
|---|---|
| `model` | the model document: a path (relative to the spec file when the spec is a file), or, from Python, a document dict or `Document` passed as `optimize(spec, model=...)` |
| `variables` | a list of `{"name", "path", "lower", "upper", "start"}` |
| `objective` | `{"variable": name}`, `{"result": path}` or `{"result": path, "target": quantity}`, with `goal` `minimize` (default) or `maximize` |
| `constraints` | optional: a list of `{"result": path, "lower" and/or "upper": quantity}` |
| `method` | `COBYLA` (default), `SLSQP` or `Nelder-Mead` (no constraints) |
| `max_evaluations` | the most runs (default 100) |
| `tolerance` | the stopping tolerance in scaled coordinates (default 1e-6) |
| `max_nodes` | the node limit each design point of a region model meshes under (default 50,000; `null` for none) |

- **A variable's `path`** is what [`sweep_point`](sweep_point.md) takes: a version 1 geometry
  parameter (`geometry.parameters.<name>.value`) or one quantity of a physics entry
  (`physics.heat1.thermal_conductivity`). A dimension of a flat geometry block
  (`geometry.domain.xmax`) and a material value (`materials.<name>.<property>`) are refused by
  name. Give the dimension a version 1 parameter, or write the value in the physics entry.
- **Bounds and `start`** are quantity texts in one unit, of the leaf's quantity (`"1 mm"`,
  `"0.05 m"`). Both bounds are required and finite. `start` defaults to the document's own
  value and must lie within the bounds. Each design point is written in the bounds' unit, as
  the shortest text the reader reads back as the exact value.
- **A result path** is a dotted path of the run's `summary.json` whose entry is one scalar
  `{"value", "unit"}` (or a bare number for a unitless value): for example
  `maximum_temperature` or `balance.maximum_displacement`. Bounds and targets are quantity
  texts in a unit of that entry's quantity. When a unit fits more than one quantity with
  different values (an offset unit such as `degC`), give the quantity with `"quantity"`.
- **A target** objective minimizes ((value − target) / |target|)².

## How it searches

The variables are scaled to [0, 1] between their bounds, exactly, in SI. A model written in
mm and the same model written in m are searched identically, bit for bit. A point is run once:
the driver remembers every point it ran. COBYLA and SLSQP take the constraints; SLSQP uses
finite differences in the scaled coordinates (scipy's default step). No method draws random
numbers, and neither does the driver, so a search repeats exactly. There are no gradients from
the engine.

## The result

| Field | Meaning |
|---|---|
| `status` | `converged`; `not_converged` (the run budget was spent, or scipy reported no success); `infeasible` (no evaluated point meets the constraints); `run_failed` (a run raised; the search stopped there) |
| `message` | why: scipy's message, the budget, or the failed evaluation and its error |
| `optimum` | the best evaluated point that meets the constraints: `variables` (SI), `texts` (as written), `objective`, `constraints`, `document`; None when there is none |
| `history` | every run: `index`, `scaled`, `variables`, `texts`, `objective`, `constraints`, `feasible`, `status` (`ok` or `failed`), `error` |
| `scipy` | `success`, `status`, `message`, `nit` of the scipy call |

A constraint is met when its violation is at most 1e-9 of its bound (of 1 for a zero bound).
A run that raises is recorded with its error, and the search stops with `run_failed`: no
penalty value replaces it. `OptimizationError` (a `DocumentError`) refuses, before any run:

- a variable without both bounds or with an infinite one;
- bounds in two units, or of another quantity;
- `lower` not below `upper`, or `start` outside the bounds;
- a path `sweep_point` refuses, or one that names nothing;
- an unknown method, or Nelder–Mead with constraints;
- an unknown spec key, a repeated variable name, an objective naming no variable;
- a budget below 1.

At the first run it refuses a result path that is missing from `summary.json` or is not one
scalar (`mesh`, `field_shapes.temperature`), and a bound in another unit.

## Validation

Tested in [`tests/simcase/test_optimize.py`](../../../tests/simcase/test_optimize.py) against
closed forms:

- **A heat slab** (version 1 geometry `xmax = L`, k = 50 W/(m K), 300 K on the left,
  1e5 W/m² in on the right). Linear elements are exact here: T_max = 300 K + qL/k.
  - Minimizing L under T_max ≥ 350 K (COBYLA and SLSQP) and maximizing L under T_max ≤ 350 K
    both give L = k·50 K/q = 25 mm, within 1e-4.
  - Minimizing L under T_max ≤ 350 K ends at the lower bound, 1 mm.
  - Bounds written in m give the same history, bit for bit.
- **A conductivity target** on the same slab at L = 10 mm: T_max = 330 K gives
  k = qL/30 K = 33.33 W/(m K), within 1e-4 (Nelder–Mead and COBYLA).
- **A cantilever's thickness** under a deflection limit (plane stress, L = 100 mm,
  E = 200 GPa, ν = 0.3, top traction −1e5 Pa, 0.5 mm elements, deflection ≤ 0.6 mm).
  - The optimum, 4.987 mm, is within 1e-3 of Brent's root of the same finite-element model.
  - It is 0.26 % below Euler–Bernoulli's (3pL⁴/(2Eδ))^(1/3) = 5 mm; the test allows 1 % for
    shear and discretization.
- **Repeat runs:** a re-run and a fresh process give bit-identical histories.
- **Refusals and failures:** each refusal above, a design point the reader refuses, a runner
  that raises, a spent budget, and scipy reporting no success.

## Limits

- **The mesh is rebuilt at each design point.** Where the finite-element answer is not exact,
  a result moves in small steps as the element count changes. On the cantilever this is about
  2e-4 relative. A finite-difference step (SLSQP) on such a result can stop early; the result
  then says `not_converged` with scipy's message, never `converged`. Prefer COBYLA there, and
  check `status`.
- **A design point that needs too fine a mesh fails.** A bound that lets a dimension become far
  smaller than the element size makes the mesher refine that side round after round: a slab
  5 mm tall with 1 mm elements and a width of 1e-6 mm (or 1e-5, 1e-4 mm) doubles its boundary
  vertices each round, and each round's triangulation takes longer than the last. Each design
  point of a region model therefore runs under a node limit, `max_nodes` (default 50,000). Past
  it, meshing stops with `MeshLimitError` and the search ends as `run_failed`, naming the limit;
  the 1e-6 mm slab ends so in about a minute. 1e-9 mm is refused by the mesher by name. Raise
  `max_nodes` for a model that needs more nodes, or set it to `null` for no limit (then such a
  point can run for hours). The limit does not change any mesh it allows: results under it are
  bit-identical to runs without it. Models that are not region documents run without a limit, and
  the [MCP server](mcp_server.md)'s run time limit still applies to every call.
- **Each evaluation is a full run.** The cantilever takes about 21 runs (10 s); the slab cases
  take 4 to 34 runs (under 1 s).
- Not offered:
  - material values as variables (write the value in the physics entry);
  - linked variables (one variable feeding two leaves);
  - several objectives;
  - parallel runs;
  - engine gradients;
  - results other than `summary.json` scalars.
- The methods are those of scipy 1.11 and later; tested with scipy 1.18.1 on Linux.
