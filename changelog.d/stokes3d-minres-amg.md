# Added

## English

- `galerkin`: **3D Stokes reaches a million unknowns with `solver="minres-amg"`.** The new option keeps the MINRES, restart rule and true-residual acceptance of `solver="minres"` and replaces its velocity block, an exact factor whose memory grew about as (unknowns)^1.7, by one PyAMG smoothed-aggregation V-cycle per velocity component (needs the `galerkin[amg]` extra). Registered before the code: it agrees with the direct solve on six cases (1-norm difference ≤ 6.0e-9), its iteration count grows at most 1.36 times per halving of h, and a plane Poiseuille channel of 1,071,949 unknowns solves in 210 s and 4.71 GiB on one thread with velocity and pressure errors 2.2e-10 and 5.9e-9 against the exact flow; that size is the new refusal limit. `solver="direct"` stays the default and `solver="minres"` is unchanged. [3D Stokes](docs/packages/galerkin/stokes3d.md#iterative-solver-minres-with-an-amg-velocity-block).

## 한국어

- `galerkin`: **3D Stokes가 `solver="minres-amg"`로 미지수 백만 개에 닿습니다.** 새 옵션은 `solver="minres"`의 MINRES·재시작 규칙·진짜 잔차 수용을 그대로 두고, 메모리가 대략 (미지수)^1.7로 늘던 정확한 인수 속도 블록을 속도 성분마다 PyAMG smoothed aggregation V-cycle 한 번으로 바꿉니다(`galerkin[amg]` 추가 설치 필요). 코드보다 먼저 등록한 기준대로 사례 여섯 개에서 직접 풀이와 일치하고(1-노름 차이 ≤ 6.0e-9), 반복 수는 h 반감당 최대 1.36배 늘며, 미지수 1,071,949개의 평면 Poiseuille 채널을 1스레드 210 s·4.71 GiB에 풀고 정확한 유동 대비 속도·압력 오차는 2.2e-10, 5.9e-9입니다. 이 크기가 새 거부 한도입니다. 기본값은 계속 `solver="direct"`이고 `solver="minres"`는 바뀌지 않습니다. [3D Stokes](packages/galerkin/stokes3d.md#반복-풀이amg-속도-블록의-minres).
