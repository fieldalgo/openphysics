# Added

## English

- `simcase`: **`thermal.conjugate2d` and `thermal.conjugate3d` say when their pressure drop has no limit as the mesh is refined.** A prescribed velocity jumps where an inlet meets a wall, and the inlet's mean pressure grows by the same amount with every halving of the mesh. The summary's `mesh_dependent_mean_pressure` gives that amount for each boundary, and `W-PRESSURE-DROP-MESH` warns when it is more than 2 % of the pressure drop. No solved value changes. [Conjugate heat](docs/packages/simcase/conjugate_heat.md#the-pressure-drop-at-an-inlet-beside-a-wall).
- `simcase`: the shipped `conjugate_block_duct3d` no longer accepts a flow-rate warning it does not raise, and gives the present size of its temperature warning (0.9 K). An accepted warning of `thermal.conjugate3d` names the document's boundary, not a mesh tag.

## 한국어

- `simcase`: **`thermal.conjugate2d`와 `thermal.conjugate3d`가 메시를 줄여도 수렴하지 않는 압력 강하를 알립니다.** 지정 속도가 벽과 만나는 곳에서 불연속이라, 입구의 평균 압력은 메시를 반으로 줄일 때마다 같은 양만큼 커집니다. 요약의 `mesh_dependent_mean_pressure`가 경계마다 그 양을 주고, 압력 강하의 2 %를 넘으면 `W-PRESSURE-DROP-MESH`가 경고합니다. 푼 값은 바뀌지 않습니다. [복합 열전달](packages/simcase/conjugate_heat.md#벽-옆-입구의-압력-강하).
- `simcase`: 제공하는 `conjugate_block_duct3d`에서 더 이상 나오지 않는 유량 경고의 인정을 지우고, 온도 경고의 크기를 지금 값(0.9 K)으로 고쳤습니다. `thermal.conjugate3d`에서 인정한 경고가 메시의 이름이 아니라 문서의 경계 이름을 보여 줍니다.
