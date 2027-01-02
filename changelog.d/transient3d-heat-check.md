# Added

## English

- A `thermal.transient3d` run now says when its mesh is too coarse at its last time: the heat of its last step is solved again with quadratic elements, the heat stored over that step taken off the source (linear inside each tetrahedron), and `W-HEAT-RESOLUTION` of `thermal.steady3d` compares the two, the whole component and each region. It judges the mesh, not the time step, and the last time only; the new `check_resolution` key turns it off. Result arrays are unchanged, bit for bit.

## 한국어

- `thermal.transient3d` 실행은 이제 마지막 시각에 메시가 거칠면 말합니다. 마지막 단계의 열을 그 단계에 저장된 열을 열원에서 뺀 채(사면체 안에서 선형) 2차 요소로 다시 풀고, `thermal.steady3d`의 `W-HEAT-RESOLUTION`이 구성 요소 전체와 영역마다 둘을 견줍니다. 시간 간격이 아니라 메시를, 마지막 시각만 판정합니다. 새 키 `check_resolution`으로 끕니다. 결과 배열은 비트까지 그대로입니다.
