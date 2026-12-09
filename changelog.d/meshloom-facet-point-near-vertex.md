# Fixed

## English

- meshloom: **refinement no longer splits a facet into a cluster of points.** Two subfacets on one edge of a facet whose triangulation is not Delaunay can have nearly the same circumcircle; splitting both put two points a ten-thousandth of their size apart and started a cascade of ever smaller splits, which left tetrahedra of about 10⁻¹¹ h³ on a hollow cylinder's flat cap at h = 0.5. A facet point within a tenth of its subfacet's circumradius of a vertex of its cavity is now left out, as a point on a vertex already was; that cap's smallest tetrahedron is 6·10⁻⁶ h³, and meshes without such a pair are unchanged. [meshloom](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **세분이 facet을 점 뭉치로 나누지 않습니다.** 삼각분할이 Delaunay가 아닌 facet에서 한 변을 공유하는 두 subfacet은 외접원이 거의 같을 수 있습니다. 둘을 모두 나누면 크기의 만분의 일 거리에 두 점이 놓여 점점 작아지는 분할이 연쇄되었고, h = 0.5인 속빈 원기둥의 평평한 뚜껑에 약 10⁻¹¹ h³의 사면체가 남았습니다. 이제 공동의 꼭짓점에서 subfacet 외접원 반지름의 10분의 1 안에 드는 facet 점은 넣지 않습니다(이미 꼭짓점과 겹치는 점을 넣지 않던 것과 같음). 그 뚜껑의 가장 작은 사면체는 6·10⁻⁶ h³이고, 그런 쌍이 없는 메시는 바뀌지 않습니다. [meshloom](packages/meshloom/overview.md).
