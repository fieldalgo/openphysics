# Changed

## English

- `galerkin`: **2D flows with the velocity prescribed on the whole boundary solve faster.** The zero-mean pressure condition is a dense row and column, and factorizing it with the rest made the sparse LU about four times larger (`64 × 64` Taylor–Hood squares). It is now solved exactly outside the LU, in steady, transient, axisymmetric, moving-mesh and non-Newtonian flow. Results change only by rounding, held to relative `1e-12` in velocity and `1e-11` in pressure against the previous factorization; the refinement steps and the residual check on the whole system are unchanged. Flows with an open boundary are bit-identical. [Stokes flow](docs/packages/galerkin/stokes.md).

## 한국어

- `galerkin`: **경계 전체에 속도를 준 2D 유동을 더 빨리 풉니다.** 압력 평균을 0으로 두는 조건은 빽빽한 행과 열이라, 나머지와 함께 분해하면 희소 LU가 약 네 배로 커졌습니다(`64 × 64` Taylor–Hood 정사각형). 이제 정상·과도·축대칭·움직이는 메시·비뉴턴 유동에서 이 조건을 LU 밖에서 정확히 풉니다. 결과는 반올림만큼만 바뀝니다. 이전 분해와 비교해 상대 차를 속도 `1e-12`, 압력 `1e-11` 안으로 확인하며, 반복 개선과 전체 연립식의 잔차 검사는 그대로입니다. 열린 경계가 있는 유동은 비트까지 같습니다. [Stokes 유동](packages/galerkin/stokes.md).
