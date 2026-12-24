# Fixed

## English

- `galerkin`: **a 3D frequency sweep no longer stops above its tolerance because it dropped part of a sample.** `sweep_scattering_3d` left out what orthogonalization left of a sampled field when it was below `1e-10` of the field. Where the matrix is large against the loads (1.3e5 times in a coaxial line with a dielectric section) that came back as a residual near `1e-8`, the default tolerance, and whether the sweep converged depended on rounding. A part is now left out only when the residual it leaves is at most a hundredth of the tolerance. The reduced model can hold a few more vectors; the number of full factorizations is unchanged in the tests. [3D Maxwell](docs/packages/galerkin/maxwell3d.md).

## 한국어

- `galerkin`: **3D 주파수 스윕이 표본의 일부를 버린 탓에 허용값에 못 미치고 멈추는 일이 없어졌습니다.** `sweep_scattering_3d`는 직교화하고 남은 표본 장이 그 장의 `1e-10`보다 작으면 버렸습니다. 행렬이 하중보다 크면(유전체 구간이 있는 동축선에서 1.3e5배) 버린 것이 기본 허용값인 `1e-8` 근처의 잔차로 돌아와, 수렴 여부가 반올림에 달려 있었습니다. 이제 버려서 남는 잔차가 허용값의 100분의 1 이하일 때만 버립니다. 축소 모델의 벡터는 몇 개 늘 수 있고, 전체 인수분해의 수는 시험에서 그대로입니다. [3D Maxwell](packages/galerkin/maxwell3d.md).
