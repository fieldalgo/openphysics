# Fixed

## English

- `galerkin`, `simcase`: **steady 3D heat with only prescribed temperatures no longer refuses a small load.** `solve_steady_heat_3d` worked in absolute temperature unless the problem had flux, convection or contact data. At 300 K the rounding of K T (about 1e-15 W) entered the reaction and could exceed the heat balance gate (1e-10) for a small load. A `thermal.steady3d` plate of 10 x 10 x 1 mm with 1 W/m³ (1e-7 W) gave a balance of 1.15e-8 and was refused, and so was the heat stage of a 3D Joule problem whose conductivity ratio of 1e4 to 1e6 left little Joule heat (balance 8.3e-9 and 3.4e-7). The solver now always solves for the increment from each component's reference temperature, as the 2D steady and transient 3D solvers already did. The reproducer gives a balance of 6.6e-17, and its temperature equals the 0 K solve plus 300 K to 1e-12 of 300 K. Solves with flux, convection or contact are bit-identical; a hidden non-conservative sink is still refused. [3D steady heat](docs/packages/galerkin/thermal3d.md#api-and-si-units).

## 한국어

- `galerkin`, `simcase`: **고정 온도만 있는 3차원 정상 열이 작은 부하를 더는 거부하지 않습니다.** `solve_steady_heat_3d`는 열유속, 대류, 접촉 데이터가 없으면 절대 온도로 계산했습니다. 300 K에서 K T의 반올림(약 1e-15 W)이 반력에 들어가 작은 부하에서는 열수지 기준(1e-10)을 넘을 수 있었습니다. 1 W/m³(1e-7 W)의 10 x 10 x 1 mm `thermal.steady3d` 판은 열수지 1.15e-8로 거부되었고, 전기전도도 비 1e4–1e6 때문에 Joule 열이 작은 3차원 Joule 문제의 열 단계도 거부되었습니다(열수지 8.3e-9, 3.4e-7). 이제 솔버는 2차원 정상·3차원 과도 솔버처럼 항상 각 성분의 기준 온도에서의 증분으로 풉니다. 재현 문서의 열수지는 6.6e-17이고, 온도는 0 K 풀이 + 300 K와 300 K의 1e-12 이내로 같습니다. 열유속·대류·접촉이 있는 풀이는 비트까지 같고, 숨은 비보존 흡열은 여전히 거부됩니다. [3차원 정상 열](packages/galerkin/thermal3d.md#api와-si-단위).
