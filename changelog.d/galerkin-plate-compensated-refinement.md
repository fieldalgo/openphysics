# Fixed

## English

- `galerkin`: **thin plates and shells solve to the same accuracy on every BLAS kernel.** The Mindlin plate, laminated plate and shell solvers refine their sparse LU solution with a residual accumulated in twice the working precision (compensated float64 sums) after the working-precision steps. At span/thickness 1000 the pure-bending patch's rotation error was 1.10e-10 with OpenBLAS's Haswell kernels and 2.3e-11 with SkylakeX (bound 1e-10); it is now 1.0e-11 on both, with identical results. Results change at rounding level (at most 2.5e-10 of a field). [Reissner–Mindlin plates](docs/packages/galerkin/mindlin_plate.md).

## 한국어

- `galerkin`: **얇은 판과 쉘이 모든 BLAS 커널에서 같은 정확도로 풀립니다.** Mindlin 판, 적층 판, 쉘 솔버가 희소 LU 해를 작업 정밀도 개선 뒤에 작업 정밀도의 두 배로 누적한 잔차(float64 보정 합)로 다시 개선합니다. 폭/두께 1000에서 순수 굽힘 패치의 회전 오차가 OpenBLAS Haswell 커널에서 1.10e-10, SkylakeX에서 2.3e-11(한계 1e-10)이었는데, 이제 둘 다 1.0e-11이고 결과도 같습니다. 결과는 반올림 수준에서 바뀝니다(장의 최대 2.5e-10). [Reissner–Mindlin 판](packages/galerkin/mindlin_plate.md).
