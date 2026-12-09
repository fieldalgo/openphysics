# Added

## English

- galerkin: **both grounded planes of the two-ground panel solvers can be split into x bands.** `panel_electrostatics.solve_two_ground_rectangle_ground_bands` and `solve_two_ground_corner_rectangle_ground_bands` return the edges result of `solve_two_ground_rectangle_edges` and `solve_two_ground_corner_rectangle_edges` bit for bit, plus each band's current Gram and signed current on the bottom and the top plane for 1–64 `ground_breaks` in m (`TwoGroundRectangleGroundBandsResult`). Constant panels integrate each band like the whole plane, in physical space on finer intervals; corner panels integrate each plane's cosine series in closed form, with `ground_modes` defaulting to 512 because 256 modes do not resolve a band to 1e-10 of its own scale. Bands sum to each whole plane within 1e-12. The open box has no grounded plane and is unchanged, as are all existing solvers and results. [Panel electrostatics, ground-plane bands](docs/packages/galerkin/panel_electrostatics.md#both-planes-of-the-two-ground-rectangle).

## 한국어

- galerkin: **양면 접지 패널 계산기의 두 접지면을 x 구간으로 나눌 수 있습니다.** `panel_electrostatics.solve_two_ground_rectangle_ground_bands`와 `solve_two_ground_corner_rectangle_ground_bands`는 `solve_two_ground_rectangle_edges`, `solve_two_ground_corner_rectangle_edges`의 변 전류 결과를 비트 단위로 그대로 돌려주고, `ground_breaks`(m, 1–64개)로 나눈 아래·위 접지면 구간마다 전류 Gram과 부호 있는 전류를 더합니다(`TwoGroundRectangleGroundBandsResult`). 상수 패널은 구간을 전체 면처럼 실공간에서 더 잘게 나눈 구간으로 적분하고, 코너 패널은 면마다 코사인 급수를 닫힌 꼴로 적분합니다. 코너 쪽 `ground_modes` 기본값은 512입니다. 256 모드로는 구간 값을 자기 척도의 1e-10까지 맞추지 못하기 때문입니다. 구간 합은 면마다 전체와 1e-12 안에서 같습니다. 열린 상자는 접지면이 없어 바뀌지 않으며, 기존 계산기와 결과도 바뀌지 않습니다. [패널 정전기, 접지면 구간](packages/galerkin/panel_electrostatics.md#양면-접지-직사각형의-두-접지면).
