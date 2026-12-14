# Changed

## English

- `galerkin` tests: the magnetostatic `solver="hx-pcg"` check of the 3D eddy-current suite compares its iteration counts against upper bounds (T1 toroid n = 14 at most 53, S1 solenoid s = 1 at most 75, ceil(1.1 x the measured maximum)) instead of the exact 48 and 67, and still requires the hx-pcg path and exactly one correction. The counts follow the BLAS kernel and thread count: the S1 run took 68 iterations with OpenBLAS's Sandybridge or Nehalem kernel, or Haswell with four threads. Pre-registered criteria, approved 2026-12-14; no tolerance changed. [3D eddy currents](docs/packages/galerkin/eddy_current_3d.md).

## 한국어

- `galerkin` 시험: 3D 와전류 묶음의 정자기 `solver="hx-pcg"` 점검이 반복 횟수를 정확값 48과 67 대신 상한(T1 토로이드 n = 14 최대 53, S1 솔레노이드 s = 1 최대 75, 측정 최댓값의 1.1배 올림)과 비교하고, hx-pcg 경로와 정확히 1회의 보정은 그대로 요구합니다. 횟수는 BLAS 커널과 스레드 수를 따릅니다: S1 실행은 OpenBLAS의 Sandybridge·Nehalem 커널, 또는 4 스레드 Haswell에서 68회였습니다. 사전 등록 후 2026-12-14 승인한 기준이며 허용 오차는 바꾸지 않았습니다. [3D 와전류](packages/galerkin/eddy_current_3d.md).
