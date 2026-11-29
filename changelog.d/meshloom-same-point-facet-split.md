# Fixed

## English

- meshloom: **a facet point a few ulps from a vertex no longer starts a cascade that ends in "subfacet … is degenerate in doubles".** Two subfacets on one circle computed the same circumcentre a few ulps apart; the second was inserted 1e-19 from the vertex the first had placed, and splitting the skinny subfacets on that edge ran until three points met. A facet point within 2^-40 of its subfacet's circumradius of a vertex is now that vertex. The geometry engine's T-junction fuzz seed 4 (extruded polygons with an 8.4 um piece) now meshes. [meshloom](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **꼭짓점에서 몇 ulp 떨어진 facet 점이 더는 "subfacet … is degenerate in doubles"로 끝나는 연쇄를 일으키지 않습니다.** 한 원 위의 두 subfacet이 같은 외심을 몇 ulp 다르게 계산했고, 두 번째 점이 첫 번째가 놓은 꼭짓점에서 1e-19 떨어져 들어갔습니다. 그 변의 skinny subfacet 분할이 세 점이 만날 때까지 이어졌습니다. 이제 subfacet 외접 반지름의 2^-40 안에 있는 facet 점은 그 꼭짓점으로 봅니다. 형상 엔진 T자 접합 fuzz seed 4(8.4 µm 조각이 있는 다각형 압출)가 이제 메시됩니다. [meshloom](packages/meshloom/overview.md).
