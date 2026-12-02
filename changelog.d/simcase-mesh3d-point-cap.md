# Changed

## English

- `simcase`: **3D meshing passes meshloom a point cap of `mesh.element_count_limit` / 3, not the limit itself.** The limit counts tetrahedra, but meshloom's `max_points` counts the points it inserts, and meshes have 3.07 to 5.8 tetrahedra per point (measured on meshes over 1,000 tetrahedra). With the limit itself, a thin part needing up to 600,000 points passed meshloom's checks: two boxes overlapping by 1e-4 mm meshed for 278 s and 789 s and were then refused with `E-MESH-COUNT`. Now meshloom's thin gap check refuses them before refinement, in under a second. A meshloom message that names the cap gets one more clause saying where the cap comes from. The limit is still checked against the tetrahedra built. A limit within a few percent of a mesh of a few hundred tetrahedra can be met by the cap first. [3D geometry engine](docs/packages/simcase/geometry_engine3d.md#use).

## 한국어

- `simcase`: **3D 메시는 meshloom에 한도 자체가 아니라 `mesh.element_count_limit` / 3을 점 상한으로 넘깁니다.** 한도는 사면체를 세지만 meshloom의 `max_points`는 삽입한 점을 세고, 메시는 점 하나에 사면체가 3.07–5.8개입니다(사면체 1,000개가 넘는 메시에서 측정). 한도를 그대로 넘기면 점이 600,000개까지 드는 얇은 부분이 meshloom의 검사를 지났습니다. 1e-4 mm 겹친 두 상자는 278 s와 789 s 동안 메시된 뒤에야 `E-MESH-COUNT`로 거부됐습니다. 이제는 meshloom의 thin gap 검사가 정제 전에 1초 안에 거부합니다. 상한을 말하는 meshloom 문구에는 상한의 출처를 밝히는 구절이 하나 더 붙습니다. 만든 사면체 수는 여전히 한도와 비교합니다. 사면체 몇백 개짜리 메시의 수에서 몇 % 안쪽인 한도는 상한에 먼저 걸릴 수 있습니다. [3D 형상 엔진](packages/simcase/geometry_engine3d.md#사용).
