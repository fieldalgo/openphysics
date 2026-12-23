# Added

## English

- `galerkin`: **RANS warns when the inflow brings no turbulence and when the wall is not resolved, and reports y⁺ per wall edge.** `solve_rans_spalart_allmaras_2d` issues `RansInflowWarning` when the velocity enters through a tag that `prescribed_spalart_allmaras_working_variable` does not name: ν̃ then keeps its zero-flux condition there and the flow can stay laminar (on the flat plate M1 c_f(0.97) is the laminar 3.1e-4, 9 times below the 2.68e-3 with ν̃ = 3ν). The result has `wall_y_plus`, the y⁺ of the first wall vertex of every wall edge, and the solve issues `RansResolutionWarning` above `WALL_Y_PLUS_LIMIT` = 5 (on the flat plate with its first spacing stretched to a largest y⁺ of 3.0 to 11.3, c_f is within 1.4 % of an independent marching solution, and 6.5 % high at y⁺ 20.9). [2D RANS](docs/packages/galerkin/rans.md).

## 한국어

- `galerkin`: **RANS가 유입에 난류가 없을 때와 벽이 해상되지 않을 때 경고하고, 벽 모서리마다 y⁺를 보고합니다.** `solve_rans_spalart_allmaras_2d`는 속도가 들어오는 태그를 `prescribed_spalart_allmaras_working_variable`이 이름으로 대지 않으면 `RansInflowWarning`을 냅니다. 그러면 ν̃는 그곳에서 플럭스 0 조건으로 남고 유동이 층류로 남을 수 있습니다(평판 M1에서 c_f(0.97)이 층류 값 3.1e-4로, ν̃ = 3ν일 때의 2.68e-3보다 9배 작음). 결과에는 벽 모서리마다 첫 벽 꼭짓점의 y⁺인 `wall_y_plus`가 있고, 그것이 `WALL_Y_PLUS_LIMIT` = 5를 넘으면 `RansResolutionWarning`을 냅니다(첫 간격을 늘려 가장 큰 y⁺가 3.0–11.3인 평판에서 c_f는 독립 행진 풀이와 1.4 % 안이고, y⁺ 20.9에서 6.5 % 높음). [2D RANS](packages/galerkin/rans.md).
