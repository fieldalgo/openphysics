# Fixed

## English

- The heat entry of a 2D multiphysics chain whose heat source comes through a coupling (`electric.steady2d` → `thermal.steady2d`) now warns when the mesh is too coarse for that heat, as `joule.steady2d` does for its own: `W-SOURCE-RESOLUTION` at `physics.<heat>.heat_source_density`, with the numbers and the advised element size of the `joule.steady2d` document of the same problem. Before, such a chain said nothing: the example strip at 1 mm, one element across, was 11 % too hot. The check writes no number of the solve; in a loop it is of the last solve. Sides with `radiation`, `natural_convection` or `enclosure_radiation` are left out of it, and it is not made with a temperature-dependent conductivity or in an axisymmetric solve. See [the 2D chain](docs/packages/simcase/multiphysics_document.md#dc-conduction--joule-heating--thermal-expansion).

## 한국어

- 열원이 결합으로 들어오는 2D 다중물리 사슬(`electric.steady2d` → `thermal.steady2d`)의 열 항목이 이제 그 열에 비해 메시가 너무 굵으면 경고합니다. `joule.steady2d`가 자기 열에 대해 하는 것과 같습니다: `physics.<heat>.heat_source_density`의 `W-SOURCE-RESOLUTION`이며, 숫자와 권하는 요소 크기는 같은 문제의 `joule.steady2d` 문서와 같습니다. 전에는 이런 사슬이 아무 말도 하지 않았습니다. 두께에 요소가 하나인 1 mm 예제 스트립은 11 % 더 뜨거웠습니다. 이 검사는 풀이의 숫자를 바꾸지 않으며, 반복 고리에서는 마지막 풀이에 대한 것입니다. `radiation`, `natural_convection`, `enclosure_radiation`이 있는 변은 빼고, 전도도가 온도에 따라 달라지거나 축대칭 풀이면 검사하지 않습니다. [2D 사슬](packages/simcase/multiphysics_document.md#직류-전기전도--줄-발열--열팽창)을 보십시오.
