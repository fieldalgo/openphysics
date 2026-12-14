# Added

## English

- `galerkin`: **`solve_transient_heat_3d` takes `interval_iteration`, a heat source chosen per interval by iteration.** The callback attempts any number of source densities in an interval against the solve's own factorizations, one per step-size group, and returns the trial it accepts, which becomes the step. This is the mechanism the transient Joule solver already uses. Radiation, a conductivity model, a callable density and a given `heat_source_density` are refused. See [the transient heat page](docs/packages/galerkin/transient_heat3d.md).

## 한국어

- `galerkin`: **`solve_transient_heat_3d`가 구간마다 반복으로 열원을 고르는 `interval_iteration`을 받습니다.** 콜백은 한 구간에서 풀이 자신의 인수분해(스텝 크기 묶음마다 하나)로 열원 밀도를 몇 번이든 시도하고, 받아들인 시도를 돌려주며, 그 시도가 스텝이 됩니다. 과도 Joule 풀이기가 이미 쓰는 방식입니다. 복사, 전도도 모델, 호출 가능한 밀도, 주어진 `heat_source_density`는 거부합니다. [과도 열 문서](packages/galerkin/transient_heat3d.md)를 참고하세요.
