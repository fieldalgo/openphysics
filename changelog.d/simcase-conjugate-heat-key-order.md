# Fixed

## English

- `simcase`: **the flow of `thermal.conjugate2d` and `thermal.conjugate3d` does not depend on the order of the `flow.prescribed_velocity` keys.** A point that an inlet shares with a wall took the velocity of the name written first: in a 2 mm channel with 0.5 mm elements the pressure drop was 1.94 Pa with the inlet written first and 1.67 Pa with the walls first. The smaller velocity now keeps the point, so a wall stays at rest. **Results change** for documents that write an inlet before a wall; the shipped examples do not. `W-PRESCRIBED-FLOW` still reports the flow a coarse inlet loses, and no longer advises to write a 3D inlet before the walls. [Conjugate heat](docs/packages/simcase/conjugate_heat.md).

## 한국어

- `simcase`: **`thermal.conjugate2d`와 `thermal.conjugate3d`의 유동이 `flow.prescribed_velocity` 키의 순서에 따라 달라지지 않습니다.** 입구가 벽과 공유하는 점은 먼저 쓴 이름의 속도를 가졌습니다. 0.5 mm 요소를 쓴 2 mm 통로에서 압력 강하가 입구를 먼저 쓰면 1.94 Pa, 벽을 먼저 쓰면 1.67 Pa였습니다. 이제 더 작은 속도가 그 점을 가지므로 벽은 멈춰 있습니다. 벽보다 입구를 먼저 쓴 문서는 **결과가 바뀝니다**. 제공하는 예제는 그렇지 않습니다. 성긴 입구가 잃는 유량은 지금처럼 `W-PRESCRIBED-FLOW`가 알리며, 3D 입구를 벽보다 먼저 쓰라는 조언은 뺐습니다. [복합 열전달](packages/simcase/conjugate_heat.md).
