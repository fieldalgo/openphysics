# Fixed

## English

- meshloom: **a tetrahedron that comes back after its split is split at most 3 times.** Another insertion's cavity can take every tetrahedron around a point refinement has just inserted. The tetrahedron that point removed then comes back with the same vertices, and its circumcentre goes in again at the same place. On a prism set (G1-P seed 33) with fewer points beside unsplit subfacets, two positions took 2,762 points each in turn until the point cap. Such a tetrahedron is now left after 3 splits and counted with `exempt_subsegments`, as for the other retries. No mesh of the defect tests, footprint G1-L seed 112 or G1-P seed 33 changes at the default settings. [meshloom overview](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **나눈 뒤 다시 생긴 사면체는 최대 3번만 나눕니다.** 다른 삽입의 cavity가 세분이 방금 넣은 점 둘레의 사면체를 모두 가져갈 수 있습니다. 그러면 그 점이 없앤 사면체가 같은 꼭짓점으로 다시 생기고, 그 외심이 같은 자리에 다시 들어갑니다. 프리즘 묶음(G1-P seed 33)에서 나누지 않는 subfacet 옆 점을 줄이자, 두 자리가 번갈아 점을 2,762개씩 받다가 점 상한에 닿았습니다. 이제 그런 사면체는 3번 나눈 뒤 그대로 두고, 다른 재시도처럼 `exempt_subsegments`로 셉니다. 기본 설정에서 결함 시험, footprint G1-L seed 112, G1-P seed 33의 메시는 바뀌지 않습니다. [meshloom 개요](packages/meshloom/overview.md).
