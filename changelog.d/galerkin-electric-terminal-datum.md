# Fixed

## English

- `galerkin`: `solve_steady_electric_3d` computes the current of each terminal away from the datum from a solve with the datum at that terminal. It uses the same factorization, one back-substitution per such terminal. Before, a good conductor held far from the datum stored potentials near its terminal value, and once a poor conductor in series carried a tiny current its reaction kept a rounding floor of about eps Σ|K||increment|. The power balance then failed from a conductivity ratio of about 1e5 to 1e7, depending on the geometry, although the potentials were right.
  - The potential, the fields, the Joule power density and the temperature are bit-identical.
  - A solution that overflows the range of a double is refused by the solver's own `electric solution or Joule power exceeds floating-point range`, with no numpy `RuntimeWarning` first.
  - The other terminal's current moves by at most about the old rounding bound and now equals minus the datum current to ≤ 1e-14 on two-terminal cases.
  - `joule.steady3d` and `joule.transient3d` run the three-layer stack and the two-layer rod at every gated ratio to 1e14, with the current exact to ≤ 1e-12; a balance that still fails further out (from 1e19 to beyond 1e23, by geometry and mesh) is refused as before, in the words of its class. On the three-layer stack at h = 0.8 mm, a middle layer at 1e-7 S/m, which failed the power balance, now runs.

  [Steady DC conduction in 3D](docs/packages/galerkin/electric_steady3d.md).

## 한국어

- `galerkin`: `solve_steady_electric_3d`가 기준점에서 떨어진 단자의 전류를, 그 단자를 기준점으로 한 풀이에서 구합니다. 같은 분해를 쓰며 그런 단자마다 역대입을 한 번 합니다. 지금까지는 기준점에서 먼 좋은 도체가 단자 값에 가까운 전위를 저장했습니다. 그래서 직렬인 나쁜 도체가 아주 작은 전류를 나르면, 그 반력에 약 eps Σ|K||increment|의 반올림 바닥이 남았습니다. 그 결과 전위가 맞는데도 형상에 따라 전도도 비 약 1e5~1e7부터 전력 수지에서 실패했습니다.
  - 전위, 장, Joule 전력 밀도, 온도는 비트 단위로 같습니다.
  - double의 범위를 넘치는 풀이는 풀이기 자신의 `electric solution or Joule power exceeds floating-point range`로 거부하며, 그 전에 numpy `RuntimeWarning`이 나오지 않습니다.
  - 다른 단자의 전류는 기껏해야 예전 반올림 한계만큼 움직이며, 이제 단자 둘인 경우 기준 단자 전류의 음수와 ≤ 1e-14로 같습니다.
  - `joule.steady3d`와 `joule.transient3d`는 세 층과 두 층 막대를 검사한 모든 비(1e14까지)에서 전류가 ≤ 1e-12로 정확하게 풉니다. 그보다 멀리서(형상과 메시에 따라 1e19부터 1e23 너머까지) 여전히 실패하는 수지는 지금처럼 그 갈래의 문구로 거부합니다. h = 0.8 mm 세 층에서 전력 수지에 실패하던 1e-7 S/m 가운데 층은 이제 실행됩니다.

  [3D 정상 DC 전도](packages/galerkin/electric_steady3d.md).
