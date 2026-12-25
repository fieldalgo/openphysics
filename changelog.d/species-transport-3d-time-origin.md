# Fixed

## English

- `galerkin`: **the 3D species engine solves a run that starts late or in other time units like one that starts at 0.** It counted the time itself with a step floor of 1e-14·max(|t|, 1 s): a run of 2^-20 s starting at 2^30 s raised `UnboundLocalError`, where the 2D engine solved it. Its steps now count the time from the run's start and the floor is measured by the run's length when it is below 1 s, as in 2D. [3D species transport](docs/packages/galerkin/species_transport3d.md).

## 한국어

- `galerkin`: **3D 화학종 엔진이 늦게 시작하거나 다른 시간 단위의 실행을 0에서 시작하는 실행처럼 풉니다.** 엔진은 시간 자체를 단계 하한 1e-14·max(|t|, 1 s)로 셌기 때문에, 2^30 s에 시작하는 2^-20 s 실행이 `UnboundLocalError`를 냈습니다(2D 엔진은 풀었음). 이제 단계는 실행 시작부터 시간을 세고, 하한은 실행이 1 s보다 짧으면 그 길이로 잽니다(2D와 같음). [3D 화학종 수송](packages/galerkin/species_transport3d.md).
