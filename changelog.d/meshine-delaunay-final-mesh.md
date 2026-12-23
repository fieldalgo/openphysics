# Changed

## English

- `meshine`: **The final mesh is conforming Delaunay, also after smoothing.** The Laplacian smoothing (`smooth=2` by default) now also rejects a move that would make an edge non-Delaunay: every interior edge's opposite angles sum to at most 180° and every boundary or region-interface edge faces an angle of at most 90°, up to a relative 1e-12 of the cotangents and within the rounding of Qhull's own triangulation, which nearly cocircular points or features below `QHULL_SAFE_FRACTION` can break before smoothing (the smoothing then makes no such edge worse). Box-method schemes such as `galerkin.semiconductor` need this. Meshes made with the default smoothing move at a few nodes (median 2.8 % of the nodes, by about 2.6e-3 of the domain size); node and triangle counts, triangle order and connectivity are unchanged, as is every mesh the earlier smoothing already left Delaunay, and every `smooth=0` mesh. The smallest angle never falls below the earlier one or `min_angle`. [How it works](docs/packages/meshine/overview.md#how-it-works).

## 한국어

- `meshine`: **최종 메시는 매끄럽게 하기 뒤에도 conforming Delaunay입니다.** Laplacian 매끄럽게 하기(기본 `smooth=2`)는 이제 변을 Delaunay가 아니게 만드는 이동도 받아들이지 않습니다. 모든 내부 변의 두 대각의 합은 180° 이하이고, 모든 경계 변과 영역 경계면 변이 마주보는 각은 90° 이하입니다(코탄젠트의 상대 1e-12 안에서, 그리고 Qhull 삼각분할 자체의 반올림 안에서. 거의 한 원 위의 점들이나 `QHULL_SAFE_FRACTION`보다 작은 형상은 매끄럽게 하기 전에 이를 깰 수 있으며, 매끄럽게 하기는 그런 변을 더 나쁘게 만들지 않습니다). `galerkin.semiconductor` 같은 box 방법 기법에 이 성질이 필요합니다. 기본 매끄럽게 하기로 만든 메시는 몇몇 노드가 움직입니다(노드의 중앙값 2.8 %, 영역 크기의 약 2.6e-3만큼). 노드 수, 삼각형 수, 삼각형 순서, 연결 관계는 바뀌지 않으며, 이전 매끄럽게 하기가 이미 Delaunay로 남긴 메시와 모든 `smooth=0` 메시도 그대로입니다. 최소각은 이전 값이나 `min_angle`보다 작아지지 않습니다. [동작 방식](packages/meshine/overview.md#동작-방식).
