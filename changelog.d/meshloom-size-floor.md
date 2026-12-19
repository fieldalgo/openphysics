# Changed

## English

- meshloom: **refinement stops splitting at a size floor of 1e-9 × the input's bounding-box diagonal.** No tetrahedron, subfacet or subsegment with an edge shorter than the floor is split, and `stats` counts the splits not made (`floor_skips`). A cascade towards a very small input angle used to run until points met in doubles and end in a `RefineError` naming the vertex. It now stops at the floor and the mesh is returned: the 0.574° corner of the defect tests meshes valid, and its smallest dihedral angle is the input's. The small tetrahedra left near such a vertex show in quality values such as K2's smallest V/h³. The geometry engine's route does not refuse a mesh on quality, so such a mesh goes out silently there; the CAD route refuses it below `SLIVER_RATIO`. A geometry-engine prism set (footprint G1-L seed 112) no longer gives 184 rounding-scale tetrahedra a neighbouring region's label. No split reaches the floor on the 189 part-corpus and cone settings or the 35 G-RP2 meshes.

## 한국어

- meshloom: **세분화는 입력 bounding box 대각선 × 1e-9의 크기 하한에서 나누기를 멈춥니다.** 변 하나라도 하한보다 짧은 사면체, subfacet, subsegment는 나누지 않고, `stats`가 하지 않은 분할을 셉니다(`floor_skips`). 아주 작은 입력 각으로 향하는 폭주는 점들이 doubles에서 만날 때까지 가서 꼭짓점을 대는 `RefineError`로 끝났습니다. 이제는 하한에서 멈추고 메시가 나옵니다. 결함 시험의 0.574° 모서리는 유효한 메시가 되고, 최소 이면각은 입력 각입니다. 그런 꼭짓점 근처에 남는 작은 사면체는 K2의 최소 V/h³ 같은 품질 값에 드러납니다. 형상 엔진 경로는 품질로 메시를 거부하지 않으므로 그런 메시가 조용히 나가고, CAD 경로는 `SLIVER_RATIO` 아래에서 거부합니다. 형상 엔진의 프리즘 묶음(footprint G1-L seed 112)은 반올림 크기의 사면체 184개에 이웃 영역 라벨을 더는 붙이지 않습니다. 부품 코퍼스·원뿔 설정 189개와 G-RP2 메시 35개에서는 하한에 닿는 분할이 없습니다.
