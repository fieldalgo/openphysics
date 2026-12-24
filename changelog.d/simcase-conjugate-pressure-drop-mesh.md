# Added

## English

- `simcase`: **`thermal.conjugate2d` and `thermal.conjugate3d` say when their pressure drop has no limit as the mesh is refined.** A prescribed velocity jumps where an inlet meets a wall, and the inlet's mean pressure grows by the same amount with every halving of the mesh. The summary's `mesh_dependent_mean_pressure` gives that amount for each boundary, and `W-PRESSURE-DROP-MESH` warns when it is more than 2 % of the pressure drop. No solved value changes. [Conjugate heat](docs/packages/simcase/conjugate_heat.md#the-pressure-drop-at-an-inlet-beside-a-wall).

## 한국어

- `simcase`: **`thermal.conjugate2d`와 `thermal.conjugate3d`가 메시를 줄여도 수렴하지 않는 압력 강하를 알립니다.** 지정 속도가 벽과 만나는 곳에서 불연속이라, 입구의 평균 압력은 메시를 반으로 줄일 때마다 같은 양만큼 커집니다. 요약의 `mesh_dependent_mean_pressure`가 경계마다 그 양을 주고, 압력 강하의 2 %를 넘으면 `W-PRESSURE-DROP-MESH`가 경고합니다. 푼 값은 바뀌지 않습니다. [복합 열전달](packages/simcase/conjugate_heat.md#벽-옆-입구의-압력-강하).
