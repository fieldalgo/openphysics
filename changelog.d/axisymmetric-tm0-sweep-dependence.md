# Fixed

## English

- `galerkin`: **an axisymmetric TM0 frequency sweep no longer stops above its tolerance because it dropped part of a sample.** `sweep_axisymmetric_tm0` had the same limit as the 3D sweep: what orthogonalization left of a sampled field was dropped below `1e-10` of the field, whatever residual that left. A coaxial line with a conducting section stopped at `1.9e-8` and an open coaxial flange at `1.2e-6`, both with `converged = False`; they now converge, with 11 samples each. A part is left out only when the residual it leaves is at most a hundredth of the tolerance. The scattering parameters of the flange are unchanged within `1e-14`. [Axisymmetric TM0](docs/packages/galerkin/axisymmetric_tm0.md).

## 한국어

- `galerkin`: **축대칭 TM0 주파수 스윕이 표본의 일부를 버린 탓에 허용값에 못 미치고 멈추는 일이 없어졌습니다.** `sweep_axisymmetric_tm0`에도 3D 스윕과 같은 문턱이 있었습니다. 직교화하고 남은 표본 장이 그 장의 `1e-10`보다 작으면, 남는 잔차와 상관없이 버렸습니다. 전도 구간이 있는 동축선은 `1.9e-8`에서, 열린 동축 플랜지는 `1.2e-6`에서 `converged = False`로 멈췄습니다. 이제 둘 다 표본 11개로 수렴합니다. 버려서 남는 잔차가 허용값의 100분의 1 이하일 때만 버립니다. 플랜지의 산란 계수는 `1e-14` 안에서 그대로입니다. [축대칭 TM0](packages/galerkin/axisymmetric_tm0.md).
