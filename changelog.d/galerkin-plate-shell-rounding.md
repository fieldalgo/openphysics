# Changed

## English

- `galerkin`, `simcase`: **rounding no longer moves the answers of very thin plates and shells, and values change in the last digits.** At a span/thickness of 1e6 deflections were 1 to 2 % wrong without a warning, and beyond it 10 % and more: a plate clamped at one edge, 1 µm long with thickness/length of 5e-7, was 13 % off, and a simply supported [0/90] laminate at 1e-7 9 %. `solve_mindlin_plate`, `solve_laminated_plate`, `solve_shell` and `solve_laminated_shell` now correct their answers through the strains, in plain double precision, and these cases are right to 1e-11.
  - **Values change:** by the rounding that the old answers carried, at most 3e-9 of the largest value in the static solves of the tests (fields that are zero up to rounding aside), more for thinner plates. The load factors of `solve_shell_buckling` and `solve_laminated_shell_buckling` under loads change with their static solution: a cylinder clamped at one edge by 7e-11 at a thickness/length of 1e-2 and 1.2e-7 at 1e-3.
  - The results and the summaries of `mechanics.plate2d` and `mechanics.shell3d` have `rounding_error_estimate`, what rounding still leaves in the deflection and rotation. It says nothing about the mesh.
  - Plates and shells too thin for double precision are still refused, but later than before: every case checked is solved down to thickness/length of 1e-6.
  - Large solves are up to 30 % faster: a roof with 20,808 triangles takes 13 s instead of 19 s.
  - [Solving, and rounding](docs/packages/galerkin/mindlin_plate.md#solving-and-rounding).

## 한국어

- `galerkin`, `simcase`: **아주 얇은 판과 쉘의 답이 반올림 때문에 어긋나지 않으며, 값의 마지막 자리들이 바뀝니다.** 폭/두께 1e6에서 처짐이 경고 없이 1–2 % 틀렸고, 더 얇으면 10 % 넘게도 틀렸습니다. 길이 1 µm, 두께/길이 5e-7의 한 변 고정 판은 13 %, 1e-7의 단순지지 [0/90] 적층 판은 9 % 어긋났습니다. `solve_mindlin_plate`, `solve_laminated_plate`, `solve_shell`, `solve_laminated_shell`이 이제 변형률을 거쳐 답을 보정합니다. 보통 배정밀도로 셈하며, 이 경우들이 1e-11까지 맞습니다.
  - **값이 바뀜:** 전의 답이 지니던 반올림만큼 바뀝니다. 시험의 정적 풀이에서는 최댓값의 3e-9 이하이고(반올림만 남은 0인 장은 제외), 더 얇은 판에서는 더 많이 바뀝니다. 하중을 준 `solve_shell_buckling`과 `solve_laminated_shell_buckling`의 하중계수도 정적 풀이를 따라 바뀝니다. 한 변을 고정한 원통에서 두께/길이 1e-2일 때 7e-11, 1e-3일 때 1.2e-7입니다.
  - 결과와 `mechanics.plate2d`, `mechanics.shell3d`의 요약에 `rounding_error_estimate`가 생겼습니다. 반올림이 처짐과 회전에 아직 남긴 만큼이며, 메시의 오차는 말해 주지 않습니다.
  - 배정밀도로 풀기에 너무 얇은 판과 쉘은 지금도 거부하지만 전보다 늦게 거부합니다. 확인한 경우는 두께/길이 1e-6까지 모두 풀립니다.
  - 큰 풀이가 최대 30 % 빨라집니다. 삼각형 20,808개인 지붕이 19초가 아니라 13초에 끝납니다.
  - [풀이와 반올림](packages/galerkin/mindlin_plate.md#풀이와-반올림).
