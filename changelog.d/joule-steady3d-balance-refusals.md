# Changed

## English

- `simcase`: `joule.steady3d` refuses by name the two galerkin balance-check failures an insulator next to a conductor causes, which reached `simcase run` as a bare `ValueError` with no code or path. A conductivity ratio of 1e3 or more between regions is refused at the lowest-conductivity material ("The electrical conductivity ratio between regions is about 1e5 (…); above about 1e3 the solve does not pass its balance checks. Give the insulator a larger conductivity or treat it as void."), and a Joule heat too small for the heat check at the fixed potentials (`E-CONTRACT`). Measured on the three-layer stack: ratios up to 1e3 run (current equal to the series formula to ≤ 2e-15), 1e4–1e6 fail the heat balance and 1e8–1e20 the electric power balance; one test per band. [Steady Joule heating in 3D](docs/packages/simcase/joule_steady3d.md#limits).

## 한국어

- `simcase`: `joule.steady3d`가 도체 옆 절연체 때문에 생기는 galerkin 수지 검사 실패 두 가지를 이름을 밝혀 거부합니다. 지금까지는 코드도 경로도 없는 맨 `ValueError`로 `simcase run`에 나왔습니다. 영역 사이 전도도 비가 1e3 이상이면 전도도가 가장 낮은 재료에서 거부하고("The electrical conductivity ratio between regions is about 1e5 (…); above about 1e3 the solve does not pass its balance checks. Give the insulator a larger conductivity or treat it as void."), 열 검사에 너무 작은 Joule 열은 고정 전위에서 거부합니다(`E-CONTRACT`). 세 층에서 측정: 비 1e3까지 실행(전류가 직렬 공식과 ≤ 2e-15), 1e4~1e6은 열 수지, 1e8~1e20은 전기 전력 수지에서 실패; 구간마다 검사 하나. [3D 정상 Joule 가열](packages/simcase/joule_steady3d.md#한계).
