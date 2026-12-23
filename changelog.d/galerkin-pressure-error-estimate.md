# Added

## English

- `galerkin`, `simcase`: **flow results estimate the error of their pressure and warn when it is large.** Where a very thin channel alone ties a region to the outlet, or viscosities are far apart, rounding can shift the pressure while the velocity is right; nothing said so. The direct Stokes, Navier–Stokes, non-Newtonian and two-phase solves now return `pressure_error_estimate` (Pa, per node; an estimate, not a bound, mostly too large) and give one warning that names the region, the size, and whether only the level or also the pressure differences are uncertain; axisymmetric flows name the reaction forces too. Flow documents save it when it is large, show `maximum_pressure_error_estimate` in the summary and the warning `W-PRESSURE-UNCERTAIN`, also in Studio and in the terminal, and `simcase run --strict` then exits 3 with the results written; so do conjugate heat, species transport and steady fluid–structure documents for the flow they solve. No velocity, pressure or refusal changes. [Page](docs/packages/galerkin/stokes.md#error-of-the-pressure).

## 한국어

- `galerkin`, `simcase`: **유동 결과가 압력의 오차를 추정하고, 크면 경고합니다.** 몹시 얇은 채널로만 출구와 이어진 영역이나 점도가 크게 다른 유체에서는 속도가 맞아도 반올림 때문에 압력이 옮겨질 수 있는데, 지금까지 아무 말이 없었습니다. Stokes, Navier–Stokes, 비뉴턴, 2상 유동의 직접 풀이가 `pressure_error_estimate`(Pa, 절점마다. 추정이며 상한이 아니고, 대개 크게 말함)를 돌려주고, 영역과 크기, 기준 높이만 불확실한지 압력 차이도 그런지를 적은 경고를 하나 냅니다. 축대칭 유동은 반력도 적습니다. 유동 문서는 이 값이 클 때 저장하고, 요약에 `maximum_pressure_error_estimate`와 경고 `W-PRESSURE-UNCERTAIN`을 보이며 Studio와 터미널에도 나옵니다. `simcase run --strict`는 이때 결과를 쓰고 3으로 끝납니다. 복합 열전달, 화학종 수송, 정상 유체–구조 문서도 그 안에서 푸는 유동에 대해 같은 경고를 냅니다. 속도, 압력, 거부는 바뀌지 않습니다. [문서](packages/galerkin/stokes.md#압력의-오차).
