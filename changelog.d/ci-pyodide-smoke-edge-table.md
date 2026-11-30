# Added

## English

- CI: **the browser-runtime smoke check also calls the edge table of the 2D mesh check with node numbers near 50,000.** A 32-bit integer key wraps silently there, and only above 46,340 nodes, which the check's own 539-node mesh never reaches; three triangles are enough to show it. With the 64-bit key of `galerkin.core.triangles.edge_table` put back to the triangles' type, the Pyodide run returns edges such as (-35903, 32702) and the check fails. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **브라우저 런타임 스모크 검사가 2차원 메시 검사의 변 표도 노드 번호 50,000 근처로 호출합니다.** 32비트 정수 키는 거기서 소리 없이 감싸지는데, 노드 46,340개를 넘어야만 그렇고 이 검사의 539 노드 메시는 거기에 닿지 않습니다. 삼각형 세 개면 드러납니다. `galerkin.core.triangles.edge_table`의 64비트 키를 삼각형 배열의 형식으로 되돌리면 Pyodide 실행이 (-35903, 32702) 같은 변을 돌려주고 검사가 실패합니다. [개발 안내](development.md#ci가-돌리는-것).
