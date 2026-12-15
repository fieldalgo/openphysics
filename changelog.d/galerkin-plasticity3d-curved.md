# Added

## English

- `galerkin`: **Curved (isoparametric) ten-node tetrahedra in J2 plasticity.** `solve_j2_plasticity_3d(..., curved_faces={tag: (center, radius)})` moves the edge midpoints of tagged spherical faces of a `QuadraticMesh3D` onto their spheres. The touching elements use the ten-node isoparametric map: per-point Jacobians, |det J|-weighted element means, tractions on the curved six-node surface map, and refusal of a folding map. The result adds `geometry_nodes`. Measured against criteria registered before the curved geometry: on the thick sphere the elastic-range error of the surface displacements falls at order 2.81 and 2.94 (straight P2: 1.90 and 2.12); Hill's elastoplastic sphere at n = 16 comes within the originally registered 0.2 % (5.0e-4 to 8.6e-4; straight 0.51 to 0.60 %); straight results are unchanged (identical); stored scikit-fem 12.0.2 values on MeshTet2 agree to 2.2e-14; the curved tangent matches central differences to 5.4e-9. Only spheres are supported. [3D J2 plasticity](docs/packages/galerkin/plasticity3d.md#curved-faces).

## 한국어

- `galerkin`: **J2 소성의 곡선(등매개) 10절점 사면체.** `solve_j2_plasticity_3d(..., curved_faces={tag: (center, radius)})`는 `QuadraticMesh3D`의 태그된 구면 면의 변 중점을 구 위로 옮깁니다. 닿는 요소는 10절점 등매개 사상을 씁니다. 점마다 야코비안, |det J| 가중 요소 평균, 곡선 6절점 면 사상 위 표면력을 쓰고, 접히는 사상은 거부합니다. 결과에 `geometry_nodes`가 더해집니다. 곡면 기하 전에 등록한 기준으로 측정한 결과: 두꺼운 구의 탄성 범위 면 변위 오차가 차수 2.81, 2.94로 줄고(곧은 변 P2: 1.90, 2.12), Hill의 탄–소성 구가 n = 16에서 5.0e-4–8.6e-4로 처음 등록한 0.2 % 한계 안에 들어오며(곧은 변 0.51–0.60 %), 곧은 변 결과는 그대로(동일)이며, MeshTet2 위 저장한 scikit-fem 12.0.2 값과 2.2e-14까지 맞고, 곡선 접선은 중앙 차분과 5.4e-9까지 맞습니다. 구면만 지원합니다. [3D J2 소성](packages/galerkin/plasticity3d.md#곡면).
