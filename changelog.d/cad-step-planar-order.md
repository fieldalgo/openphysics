# Fixed

## English

- CAD worker: **a planar loop of free edges is no longer reported `planar: false` because of the order of its points.** The section 4.4 planar test (shared by the listing's `loops[].planar` and `repair`'s choice of patch) took a Newell normal over the points in the order a search over unoriented edges gave them, which can cancel for points in one plane; its normal now comes from the point farthest from the centroid and the point farthest from that line. A point off the plane by more than 1e-6 of the loop's size still makes it non-planar.

## 한국어

- CAD 작업기: **자유 모서리의 평면 고리가 점 순서 때문에 `planar: false`로 보고되던 문제를 고쳤습니다.** 4.4절의 평면 판정(목록의 `loops[].planar`와 `repair`의 덧댐 선택이 함께 씀)은 방향 없는 모서리를 탐색한 순서의 점으로 Newell 법선을 구해, 한 평면 위의 점에서도 법선이 상쇄될 수 있었습니다. 이제 법선은 중심에서 가장 먼 점과, 그 점과 중심을 잇는 직선에서 가장 먼 점으로 구합니다. 고리 크기의 1e-6보다 평면에서 먼 점이 있으면 여전히 평면이 아닙니다.
