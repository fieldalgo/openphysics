# Changed

## English

- `simcase`: **a second-order structural run shows its stresses read at the nodes.** With the record's `stress_reading` `"nodal_average"` the stress maps are named *(read at the nodes)*, the colour bar ends at the table's largest and smallest values read at the nodes so that the table and the bar agree, the Bodies table lists the principal stress range read at the nodes beside the element mean, and the note says what the colours are. Hiding a body takes each vertex's own body's row, so the other bodies' colours do not change. Comparing a run read at the nodes with one that is not compares the von Mises of both by element means and says so. An older record reads as before. [Workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase`: **2차 구조 실행이 절점에서 읽은 응력을 보입니다.** 기록의 `stress_reading`이 `"nodal_average"`이면 응력 지도 이름에 *(절점에서 읽음)*이 붙고, 색 막대는 표에서 절점에서 읽은 최댓값과 최솟값에서 끝나 표와 막대가 맞으며, 바디 표는 요소 평균 옆에 절점에서 읽은 주응력 범위를 적고, 안내가 색이 무엇인지 알립니다. 바디를 감추면 각 꼭짓점이 그 바디의 행을 쓰므로 다른 바디의 색은 바뀌지 않습니다. 절점에서 읽은 실행을 그렇지 않은 실행과 비교하면 두 실행의 폰 미제스를 요소 평균으로 비교하고 그렇다고 알립니다. 이전 기록은 전처럼 읽습니다. [작업 공간 안내](packages/simcase/workspace.md).
