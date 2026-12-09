# Added

## English

- `galerkin`: **permanent magnets and the magnetic force and moment in 3D magnetostatics (internal module).** `solve_magnetostatics_3d(..., permanent_magnet=...)` adds linear magnets `B = mu0 mu_rec H + B_r`, and `magnetic_force_3d` returns the force and moment on a body by shell virtual work (the moment as the exact derivative of the discrete energy). A magnetised sphere's field is within 6.6e-3 of `2 B_r/3`, the torque in a uniform field within 3.7e-3 of `m x B0`, forces between spheres and over an ideal iron plane within 9.3e-3; virtual-work differences agree to 6e-8. Four registered judgements are not met (P2 orders and extrapolation, P3 extrapolation, a zero force's virtual-work ratio) and are recorded. [3D magnetostatics](docs/packages/galerkin/magnetostatics_3d.md#permanent-magnets-and-force).

## 한국어

- `galerkin`: **3D 정자기의 영구 자석과 자기력·모멘트(내부 모듈).** `solve_magnetostatics_3d(..., permanent_magnet=...)`가 선형 자석 `B = mu0 mu_rec H + B_r`를 더하고, `magnetic_force_3d`가 껍질 가상일로 몸체의 힘과 모멘트를 돌려줍니다(모멘트는 이산 에너지의 정확한 미분). 자화 구의 장은 `2 B_r/3`와 6.6e-3, 균일장 속 토크는 `m x B0`와 3.7e-3, 두 구 사이와 이상 철 평면 위의 힘은 9.3e-3 안에서 맞고, 가상일 차분은 6e-8 안에서 일치합니다. 등록 판정 넷(P2 차수·외삽, P3 외삽, 0인 힘의 가상일 비)은 미달로 기록했습니다. [3D 정자기](packages/galerkin/magnetostatics_3d.md#영구-자석과-힘).
