# Changed

## English

- meshloom: **the recovered tetrahedra are put in a canonical order before the CDT verifier, refinement and meshing.** Each is turned, keeping its orientation, so that its smallest vertex comes first, and the list is sorted. The tetrahedra themselves are unique; until now their order came from how recovery allocated them. Meshes are the same set of tetrahedra on the same nodes when there is no refinement, but numbered differently. With refinement, the order in which it visits tetrahedra changes, so refined meshes can differ in their points and tetrahedra. Later speedups of recovery no longer change any output.

## 한국어

- meshloom: **복원한 사면체를 CDT 검증기, 세분화, 메시 생성 앞에서 정준 순서로 둡니다.** 각 사면체를 방향을 지키며 돌려 가장 작은 꼭짓점이 앞에 오게 하고, 목록을 정렬합니다. 사면체 자체는 유일하지만, 지금까지는 순서가 복원 단계의 할당 순서를 따랐습니다. 세분화가 없으면 메시는 같은 노드 위의 같은 사면체 집합이고 번호만 다릅니다. 세분화가 있으면 사면체를 찾아가는 순서가 바뀌므로 세분화한 메시의 점과 사면체가 달라질 수 있습니다. 앞으로 복원 단계를 빠르게 해도 출력은 바뀌지 않습니다.
