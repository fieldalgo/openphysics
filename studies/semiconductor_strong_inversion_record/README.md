# Strong-inversion stopping rule, amendment 2: record (not to be merged)

This branch keeps the code and scripts behind the numbers of the closed piece "a stopping rule for nearly free
carrier levels" (registered, not met). It is a record. The product keeps the quasi-Fermi solver as recorded.

The code in `packages/galerkin/src/galerkin/_drift_diffusion.py` adds:
- rule S;
- condition 1 of amendment 2 (`LEVEL_ROUNDING_C = 16`);
- one step of iterative refinement when the componentwise backward error exceeds 1024 eps (`REFINE`);
- the Armijo line search (`LINE_SEARCH`).

Run from the repository root:

```sh
python studies/semiconductor_strong_inversion_record/backward_error.py 3.9 0 1 out.json   # eps_ox phi_ms level out
python studies/semiconductor_strong_inversion_record/r1.py 3.9,0 11.7,0 3.9,-0.9 11.7,-0.9
python studies/semiconductor_strong_inversion_record/r1_without_line_search.py 3.9,0
```

- `backward_error.py` records the last 10 Newton iterates of every failed Newton call, with the componentwise
  backward error of the solve before and after refinement (rows, or rows and columns equilibrated). It is the
  section 1 diagnosis. The diagnosis was measured on rule S before amendment 2 (condition 1 then compared the
  residual with FLOOR_RATIO eps of its rounding magnitude). With `REFINE = LINE_SEARCH = False` this code keeps the
  amended condition 1, so its stalled iterates can differ from the recorded ones in detail.
- `r1.py` runs gate R1: the G10 MOS strip at gates 1 and 2 V on levels 1, 2 and 4.
- `r1_without_line_search.py` is the post hoc diagnosis.
