# Fixed

## English

- meshloom: **a tetrahedron's circumcentre a few ulps from a vertex is no longer inserted there.** With five nearly cospherical points, two tetrahedra have circumcentres a few ulps apart; when the one next to the first survived that point's insertion (reached only by the cavity's star-shaped growth, and not flippable), splitting it put a point 1e-17 from the vertex and started a cascade of ratio splits. A circumcentre within 2^-40 of the tetrahedron's circumradius of a vertex of the tetrahedron holding it is now that vertex, as on facets: the tetrahedron is left and counted in `stats["rejected_points"]`. No output of the comparison sets changes; the cascade was seen on the M8 exempt-zone prototype's small-angle fan surface. [meshloom](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **꼭짓점에서 몇 ulp 떨어진 사면체 외심을 더는 그 자리에 넣지 않습니다.** 거의 한 구면 위에 있는 다섯 점에서는 두 사면체의 외심이 몇 ulp 다르게 나옵니다. 첫 외심을 넣을 때 옆 사면체가 남으면(공동의 별모양 확장으로만 닿았고 뒤집기로도 지울 수 없을 때), 그 사면체를 나눈 점이 꼭짓점에서 1e-17 떨어져 들어가 비율 분할 연쇄를 일으켰습니다. 이제 사면체 외접 반지름의 2^-40 안에서 그 점을 품은 사면체의 꼭짓점인 외심은 facet과 같이 그 꼭짓점으로 봅니다. 그 사면체는 남기고 `stats["rejected_points"]`에 셉니다. 비교 집합의 출력은 바뀌지 않습니다. 이 연쇄는 M8 면제 구역 시제품의 작은 각 fan 표면에서 보였습니다. [meshloom](packages/meshloom/overview.md).
