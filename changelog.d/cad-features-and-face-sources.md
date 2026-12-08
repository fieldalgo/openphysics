# Added

## English

- Studio CAD: **the CAD worker builds extrusions with the new, join, cut and intersect operations and flip, revolves, holes and booleans on one or several bodies**, and names every face from the kernel's exact face history (worker protocol 4: `bodies` with their measures, face tables with surface kinds, and display meshes). Coplanar faces merged by a join and pieces of a split face have no reference; conditions follow faces moved to another body and become unresolved when faces split, merge or are deleted. Meshing refuses models outside the planar one-body class with `CAD_MESH_UNSUPPORTED` and a reason. [Features, bodies and face sources](docs/packages/simcase/workspace.md#features-bodies-and-face-sources).

## 한국어

- Studio CAD: **CAD 작업기가 new, join, cut, intersect 연산과 flip이 있는 돌출, 회전, 구멍, 불리언을 바디 하나나 여럿에 만듭니다**. 모든 면은 커널의 정확한 면 이력으로 이름을 붙입니다(작업기 프로토콜 4: 측정값, 표면 종류가 붙은 면 표, 화면용 메시를 담은 `bodies`). 합치기로 합쳐진 같은 평면의 면과 나뉜 면의 조각은 참조가 없습니다. 조건은 다른 바디로 옮긴 면을 따라가고, 면이 나뉘거나 합쳐지거나 지워지면 미해결이 됩니다. 메시 생성은 평면으로 된 바디 하나가 아닌 모델을 `CAD_MESH_UNSUPPORTED`와 사유로 거부합니다. [피처, 바디, 면 출처](packages/simcase/workspace.md#피처-바디-면-출처).
