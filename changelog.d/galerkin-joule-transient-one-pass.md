# Changed

## English

- `galerkin`: `solve_transient_joule_heat_3d` takes one pass per interval when no conductivity is a `ConductivityModel`. The first DC solve is then the converged one. Before, every interval repeated it at least once, and a relaxation factor below 1 repeated it about 30 times with the same result. The temperature history, the electric fields and the currents are bit-identical to the old result at `relaxation_factor` 1. [Transient Joule heating in 3D](docs/packages/galerkin/transient_joule_heat3d.md).

## 한국어

- `galerkin`: 전도도가 하나도 `ConductivityModel`이 아니면 `solve_transient_joule_heat_3d`가 구간마다 한 번만 풉니다. 그때는 첫 DC 해가 곧 수렴한 해입니다. 지금까지는 구간마다 적어도 한 번 되풀이했고, 완화 계수가 1보다 작으면 같은 결과로 30번쯤 되풀이했습니다. 온도 이력, 전기장, 전류는 `relaxation_factor` 1에서의 이전 결과와 비트 단위로 같습니다. [3D 과도 Joule 가열](packages/galerkin/transient_joule_heat3d.md).
