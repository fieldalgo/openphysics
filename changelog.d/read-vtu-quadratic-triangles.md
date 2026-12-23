# Added

## English

- `simcase.export.read_vtu`: **reads quadratic edges (VTK 21, `line3`) and triangles (VTK 22, `triangle6`)** in VTK's node order: the vertices, then the midpoints of the edges (0, 1), (1, 2) and (2, 0). The other quadratic and higher-order cells are still refused by name.

## 한국어

- `simcase.export.read_vtu`: **2차 모서리(VTK 21, `line3`)와 2차 삼각형(VTK 22, `triangle6`)을 읽습니다.** 절점은 VTK 순서대로 꼭짓점, 그다음 모서리 (0, 1), (1, 2), (2, 0)의 중점입니다. 그 밖의 2차·고차 셀은 여전히 이름을 밝혀 거절합니다.
