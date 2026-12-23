# Fixed

## English

- CAD meshing: **a tilted plane put on its lattice late now has its straight edges sampled first.** A tilted planar face stays one facet while its samples are exactly coplanar, and goes on its plane's lattice only once a neighbour's refinement has moved it off that. An edge it shares with another planar face had never been sampled (edges between planes are left to the mesher), so the lattice was laid across one side as long as the edge and refined into thousands of needles from its two ends (the public NIST FTC-07 rd face 730 and STC-07 e3 face 8528 at h 20.32: a 232 mm side, 5,472 triangles, the request out of time). Such an edge is now sampled to the size before the laying, or, on a face narrower than the size, to the face's width. Only an edge no triangle uses and no other body's edge lies along is sampled this way.

## 한국어

- CAD 메시: **늦게 격자에 놓이는 기운 평면은 이제 곧은 모서리를 먼저 표본합니다.** 기운 평면 면은 표본이 정확히 한 평면에 있는 동안 한 면(facet)으로 남고, 이웃의 정제가 그것을 깨뜨린 뒤에야 평면 격자에 놓입니다. 그 면이 다른 평면과 함께 쓰는 모서리는 표본된 적이 없어서(평면 사이의 모서리는 메셔에 맡김), 격자가 모서리만큼 긴 한 변을 가로질러 놓이고 그 두 끝에서 수천 개의 바늘로 정제되었습니다(공개 NIST FTC-07 rd 면 730과 STC-07 e3 면 8528, h 20.32: 232 mm 한 변, 삼각형 5,472개, 요청 시간 초과). 이제 그런 모서리를 놓기 전에 크기로, 크기보다 좁은 면이면 면의 폭으로 표본합니다. 어떤 삼각형도 쓰지 않고 다른 몸체의 모서리가 따라 놓이지 않은 모서리만 이렇게 표본합니다.
