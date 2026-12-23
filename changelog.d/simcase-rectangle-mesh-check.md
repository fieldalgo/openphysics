# Added

## English

- `simcase`: **`results.mesh_check` for heat and elasticity rectangles** (`thermal.steady2d`, `mechanics.elasticity2d`, `mechanics.thermoelastic2d`) solves the document on a second grid, twice the cells where it can, and reports how much the temperature or the displacement changed. Above 5 % it warns with `W-MESH-CHANGE` that the grid is not shown to be right and names the next grid. Stresses and heat fluxes are not judged. Off by default, and the results are the same bits with and without it; region documents refuse the key by name. [Is the mesh fine enough?](docs/packages/simcase/mesh_check.md).

## 한국어

- `simcase`: **열·탄성 직사각형 문서의 `results.mesh_check`**(`thermal.steady2d`, `mechanics.elasticity2d`, `mechanics.thermoelastic2d`)는 문서를 두 번째 격자(가능하면 두 배의 칸)에서 다시 풀어 온도나 변위가 얼마나 달라졌는지 알려 줍니다. 5 %를 넘으면 격자가 옳다고 확인되지 않았다고 `W-MESH-CHANGE`로 경고하고 다음 격자를 알려 줍니다. 응력과 열유속은 판정하지 않습니다. 기본값은 꺼짐이고 켜든 끄든 결과는 비트까지 같습니다. 영역 문서는 키를 이름을 밝혀 거부합니다. [메시가 충분히 고운가?](packages/simcase/mesh_check.md).
