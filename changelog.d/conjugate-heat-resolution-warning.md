# Added

## English

- `galerkin`, `simcase`, `physmat`: **conjugate heat transfer says when the mesh does not resolve the temperature.** `solve_conjugate_heat` issues a `ConjugateHeatResolutionWarning` and `solve_conjugate_heat_3d` a `ConjugateHeat3DResolutionWarning` when linear elements meet a cell Péclet number above 1 where the temperature changes, with the number and the cell size to use, and when the temperature leaves the range its data allow. A 300 K stream over a 400 K plate fell to 288 K (3D: 280 K) at cell Péclet number 12.5 without a word; quadratic elements give 294.5 K (3D: 290 K). The documents `thermal.conjugate2d`, `thermal.conjugate3d` and `thermal.buoyant2d` report a temperature outside its data as the new code `W-TEMPERATURE-OUTSIDE-DATA`; the shipped 3D example gets it (299.23 K beside a 300 K inlet). Results are unchanged. [Conjugate heat transfer](docs/packages/galerkin/conjugate_heat.md#limits).

## 한국어

- `galerkin`, `simcase`, `physmat`: **공액 열전달이 메시가 온도를 풀지 못할 때 알립니다.** 온도가 변하는 곳에서 1차 요소의 셀 Péclet 수가 1을 넘거나 온도가 자료가 허용하는 범위를 벗어나면 `solve_conjugate_heat`는 `ConjugateHeatResolutionWarning`을, `solve_conjugate_heat_3d`는 `ConjugateHeat3DResolutionWarning`을 내고, 앞의 경우 그 수와 써야 할 셀 크기를 적습니다. 400 K 판 위의 300 K 유체가 셀 Péclet 수 12.5에서 아무 말 없이 288 K(3D는 280 K)까지 내려갔습니다. 2차 요소에서는 294.5 K(3D는 290 K)입니다. `thermal.conjugate2d`, `thermal.conjugate3d`, `thermal.buoyant2d` 문서는 온도가 자료 범위를 벗어나면 새 코드 `W-TEMPERATURE-OUTSIDE-DATA`로 알리며, 함께 싣는 3D 예제가 이 코드를 받습니다(입구 300 K에 299.23 K). 결과는 바뀌지 않습니다. [공액 열전달](packages/galerkin/conjugate_heat.md#한계).
