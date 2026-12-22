# Added

## English

- `galerkin`: **The converged path of a stopped finite-strain plasticity solve.** `FiniteStrainPlasticityConvergenceError` carries `result`, the `FiniteStrainJ2Plasticity3DResult` of the converged path up to the last converged load factor (`None` before the first). It equals a solve along those converged factors bit for bit. Its other attributes and message are unchanged, and complete solves are bit-identical. [3D finite-strain J2 plasticity](docs/packages/galerkin/finite_strain_plasticity3d.md).

## 한국어

- `galerkin`: **멈춘 대변형 소성 풀이의 수렴한 경로.** `FiniteStrainPlasticityConvergenceError`에 마지막으로 수렴한 하중 계수까지의 `FiniteStrainJ2Plasticity3DResult`인 `result`가 들어갑니다(첫 계수 전이면 `None`). 그 수렴한 계수 열로 푼 결과와 비트 단위로 같습니다. 다른 속성과 메시지는 그대로이고, 끝까지 간 풀이의 결과도 비트 단위로 같습니다. [3D 대변형 J2 소성](packages/galerkin/finite_strain_plasticity3d.md).
