# Added

## English

- `meshine.generate(periodic=[("left", "right"), ("bottom", "top")])`: **opposite sides with the same nodes.** Each split of a side is made on its partner too, so the coordinates along the sides are equal. Without the option the meshes do not change. [Page](docs/packages/meshine/overview.md#paired-sides).
- `mechanics.homogenization2d` and `thermal.homogenization2d`: **a whole cell without symmetry is no longer refused at some element sizes.** A cell whose sides came out different is meshed again with paired sides; the others keep their results. The summary's new `cell_sides` says which mesh was used and where the repeated cell changes material, so an inclusion drawn on one side only shows. [Page](docs/packages/simcase/homogenization.md#which-cell-to-draw).

## 한국어

- `meshine.generate(periodic=[("left", "right"), ("bottom", "top")])`: **마주 보는 변에 같은 절점.** 변을 나눌 때마다 짝이 되는 변도 함께 나누므로 변을 따르는 좌표가 같습니다. 이 선택 사항을 쓰지 않으면 메시는 바뀌지 않습니다. [문서](packages/meshine/overview.md#짝을-맞춘-변).
- `mechanics.homogenization2d`와 `thermal.homogenization2d`: **대칭이 없는 전체 셀을 요소 크기에 따라 거부하던 일이 없어졌습니다.** 변의 절점이 다르게 나온 셀은 짝을 맞춰 다시 메시하고, 나머지 셀의 결과는 그대로입니다. 요약의 새 항목 `cell_sides`가 어느 메시인지와 반복한 셀의 재료가 바뀌는 곳을 알려 주므로, 한쪽 변에만 그린 개재물이 드러납니다. [문서](packages/simcase/homogenization.md#어떤-셀을-그릴까).
