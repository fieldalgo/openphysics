# Added

## English

- `galerkin-refsol`: **`refsol.axisymmetric_tm0`, references for grading an axisymmetric TM0 (`H_phi`, `E_r`, `E_z`) frequency-domain solver.** In `exp(-i omega t)`: S of coaxial TEM sections in series (`coax_cascade`), TM0n cutoffs and the S of a coaxial outer-radius step by TM0n mode matching with its static shunt capacitance (`coax_step`, `coax_step_capacitance`), the input impedance of a matched or shorted radial parallel-plate line with the exact Hankel DtN (`radial_line`, `radial_outgoing_fields`), and spherical TM_l0 multipoles with their radiated power and DtN. Derived without the solver; self-checked by an independent Fabry-Perot form, quadrature of the mode overlaps, unitarity, reciprocity, mode-count convergence, static-versus-dynamic step capacitance, finite-difference Maxwell and power flux. [refsol.axisymmetric_tm0](docs/packages/galerkin-refsol/axisymmetric_tm0.md).

## 한국어

- `galerkin-refsol`: **축대칭 TM0(`H_phi`, `E_r`, `E_z`) 주파수 영역 솔버를 판정할 기준해 `refsol.axisymmetric_tm0`.** `exp(-i omega t)`로: 동축 TEM 직렬 구간의 S(`coax_cascade`), TM0n 차단과 TM0n 모드 정합에 의한 동축 바깥 반지름 계단의 S 및 정적 분로 커패시턴스(`coax_step`, `coax_step_capacitance`), 정확한 Hankel DtN의 정합·단락 반경 평행판 선로 입력 임피던스(`radial_line`, `radial_outgoing_fields`), 방사 전력·DtN이 있는 구면 TM_l0 다중극. 솔버 없이 유도했고 독립 Fabry-Perot 식, 모드 겹침의 수치 적분, 유니타리·상반성, 모드 수 수렴, 정적·동적 계단 커패시턴스, 유한차분 맥스웰, 전력 흐름으로 자체 검사합니다. [refsol.axisymmetric_tm0](packages/galerkin-refsol/axisymmetric_tm0.md).
