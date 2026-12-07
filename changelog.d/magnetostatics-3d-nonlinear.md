# Added

## English

- `galerkin`: **nonlinear B–H curves in 3D magnetostatics (internal module).** `solve_magnetostatics_3d(..., magnetic_material=...)` takes the `FrohlichBH` and `BHCurve` curves of 2D magnetostatics and solves by Newton with the exact consistent tangent and an Armijo line search; energy, co-energy, the final residual and the tangent are returned. Against an exact saturated toroid core (to 6.4e-3 at 2.5 T), a coax sleeve with an exact answer, the 2D nonlinear engine and finite-difference derivative checks (≤ 9e-9); four registered judgements are not met (Newton order estimate, a 1e-12 linear-curve B match, one energy-identity mesh, one 3D–2D mesh) and are recorded. [3D magnetostatics](docs/packages/galerkin/magnetostatics_3d.md#nonlinear-bh).

## 한국어

- `galerkin`: **3D 정자기의 비선형 B–H 곡선(내부 모듈).** `solve_magnetostatics_3d(..., magnetic_material=...)`가 2D 정자기의 `FrohlichBH`·`BHCurve` 곡선을 받아 정확한 정합 접선과 Armijo 역추적을 쓰는 Newton으로 풉니다. 에너지, 코에너지, 마지막 잔차와 접선을 돌려줍니다. 정확한 포화 토로이드 철심(2.5 T에서 6.4e-3), 정확해가 있는 동축 슬리브, 2D 비선형 엔진, 유한 차분 미분 검사(≤ 9e-9)와 대조했고, 등록 판정 네 가지(Newton 차수 추정, 선형 곡선 B 1e-12 일치, 에너지 항등식 메시 하나, 3D–2D 메시 하나)는 미달로 기록했습니다. [3D 정자기](packages/galerkin/magnetostatics_3d.md#비선형-bh).
