# Changed

## English

- `galerkin`: **2D flow and buoyant-flow solves factor several times faster.** The Stokes, Navier–Stokes (steady, transient, axisymmetric), non-Newtonian and buoyant-flow solvers now eliminate the unknowns of systems of at least 12,000 unknowns (7,000 when a solver repeats the system) by nested dissection with diagonal pivots, the velocities of every part before its pressures; the order is made once per solve. A buoyant flow of 52,891 unknowns factors in 0.45 s instead of 3.25 s. Results of those systems change by rounding, at most 3e-12 of the largest value in the comparison, with the same number of iterations; smaller systems keep the previous factor and the same bits, and so does a system whose solution fails its check, which a `RuntimeWarning` now says, in 3D too. A large system that was refused for a very large viscosity over mesh size is now solved. The 3D flow solvers share the order: a pressure cut off from its velocities now waits for them. [2D Stokes](docs/packages/galerkin/stokes.md), [buoyant flow](docs/packages/galerkin/buoyant_flow.md).

## 한국어

- `galerkin`: **2D 유동과 부력 유동의 분해가 몇 배 빨라집니다.** Stokes, Navier–Stokes(정상, 과도, 축대칭), 비뉴턴, 부력 유동 풀이는 이제 미지수가 12,000개 이상인 계(같은 계를 되풀이하는 풀이에서는 7,000개)를 중첩 분할 순서로, 부분마다 속도를 압력보다 먼저 두고 대각 피벗으로 소거합니다. 순서는 풀이마다 한 번만 만듭니다. 미지수 52,891개의 부력 유동은 3.25 s 대신 0.45 s에 분해됩니다. 이런 계의 결과는 반올림만큼, 비교에서 최댓값의 3e-12 이하로 바뀌고 반복 수는 같습니다. 더 작은 계와 해가 확인을 통과하지 못한 계는 이전 분해와 비트를 그대로 둡니다. 확인을 통과하지 못하면 3D에서도 이제 `RuntimeWarning`으로 알립니다. 점도를 메시 크기로 나눈 값이 아주 커서 거부되던 큰 계도 이제 풉니다. 3D 유동 풀이도 같은 순서를 씁니다. 속도에서 떨어져 나온 압력은 이제 그 속도가 소거될 때까지 기다립니다. [2D Stokes](packages/galerkin/stokes.md), [부력 유동](packages/galerkin/buoyant_flow.md).
