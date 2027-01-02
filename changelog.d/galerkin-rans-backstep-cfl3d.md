# Added

## English

- `galerkin`: **the RANS-SA page compares the separated backward-facing step (NASA TMR 2DBFS) with CFL3D's answer of the same model on one grid: reattachment x_r 6.049 against 6.066 (−0.3 %), c_f at six stations within 1 %, the inflow layer's momentum thickness 20 % thicker.** The registered grid-change and reference checks are "registered, not measured": the finer grid does not fit in 15 GB. The Limits also give the flat plate's low-viscosity range: ν down to 2e-9 converges on M1–M3, 1e-9 only when continued from the 2e-9 answer, and those wall shears are not usable. [RANS](docs/packages/galerkin/rans.md#backward-facing-step-against-cfl3d-2027-01-02).

## 한국어

- `galerkin`: **RANS-SA 쪽이 박리가 있는 후향 계단(NASA TMR 2DBFS)을 한 격자에서 같은 모형의 CFL3D 답과 비교합니다. 재부착 x_r 6.049 대 6.066(−0.3 %), 여섯 지점의 c_f는 1 % 안, 입구 경계층의 운동량 두께는 20 % 두껍습니다.** 등록한 격자 변화·기준 검사는 «registered, not measured»입니다. 더 고운 격자가 15 GB에 들어가지 않습니다. 한계에는 평판의 낮은 점성 범위도 적었습니다. ν = 2e-9까지는 M1–M3에서 수렴하고, 1e-9는 2e-9의 답에서 이어 갈 때만 수렴하며, 그 벽 전단은 쓸 수 없습니다. [RANS](packages/galerkin/rans.md#cfl3d와-비교한-후향-계단2027-01-02).
