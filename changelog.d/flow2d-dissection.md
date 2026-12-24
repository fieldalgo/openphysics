# Changed

## English

- `galerkin`: **2D flow and buoyant-flow solves factor several times faster.** The Stokes, Navier–Stokes (steady, transient, axisymmetric), non-Newtonian and buoyant-flow solvers now eliminate the unknowns of systems of at least 12,000 unknowns (7,000 when a solver repeats the system), on meshes that are not long and thin, by nested dissection with diagonal pivots, the velocities of every part before its pressures; the order is made once per solve. A buoyant flow of 52,891 unknowns factors in 0.45 s instead of 3.25 s. Results of those systems change by rounding, in 558 compared flows, very thin domains and viscosity contrasts to 1e8 among them, by at most 9e-11 of the largest speed; smaller systems keep the previous factor and the same bits, and so does a system whose solution fails its check or is estimated to be off by more than 1e-10, which a `RuntimeWarning` now says. [2D Stokes](docs/packages/galerkin/stokes.md), [buoyant flow](docs/packages/galerkin/buoyant_flow.md).

## 한국어

- `galerkin`: **2D 유동과 부력 유동의 분해가 몇 배 빨라집니다.** Stokes, Navier–Stokes(정상, 과도, 축대칭), 비뉴턴, 부력 유동 풀이는 이제 미지수가 12,000개 이상이고 메시가 길고 가늘지 않은 계(같은 계를 되풀이하는 풀이에서는 7,000개부터)를 중첩 분할 순서로, 부분마다 속도를 압력보다 먼저 두고 대각 피벗으로 소거합니다. 순서는 풀이마다 한 번만 만듭니다. 미지수 52,891개의 부력 유동은 3.25 s 대신 0.45 s에 분해됩니다. 이런 계의 결과는 반올림만큼 바뀝니다. 아주 얇은 영역과 1e8까지의 점도 대비를 넣어 견준 유동 558개에서 가장 큰 속력의 9e-11 이하입니다. 더 작은 계는 이전 분해와 비트를 그대로 둡니다. 해가 확인을 통과하지 못하거나 1e-10보다 크게 틀렸다고 어림되는 계도 이전 분해로 풀고, 이제 `RuntimeWarning`으로 알립니다. [2D Stokes](packages/galerkin/stokes.md), [부력 유동](packages/galerkin/buoyant_flow.md).
