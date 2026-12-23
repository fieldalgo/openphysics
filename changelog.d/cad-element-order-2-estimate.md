# Changed

## English

- `simcase` Studio: **the order 2 unknowns before meshing are counted from measured meshes** (CAD document version 16 section 15.6). Before meshing, `CAD_MESH_LIMIT` `unknowns` now compares 2.5 e + 91.81 e^(2/3) with the 820,000 limit, where e is the estimated tetrahedron count. That sum is at least the counted unknowns of each of the 15 order 2 calibration meshes. It over-counts them 1.11 to 1.26 times above an estimate of 50,000 tetrahedra. Before, 3 (N + (N + T)) from version 12's counts was 9.486 e. That over-counted large meshes 2.2 to 2.7 times, so for example a 382,101-unknown mesh was refused before meshing. It also under-counted the coarsest mesh (0.91 times). The estimate route's `unknowns` and `quadratic_nodes` follow the new count.

## 한국어

- `simcase` Studio: **메시 전 order 2 미지수를 측정한 메시로 셉니다**(CAD 문서 버전 16 15.6절). 메시 전에 `CAD_MESH_LIMIT` `unknowns`는 이제 2.5 e + 91.81 e^(2/3)을 한도 820,000과 비교합니다. e는 추정 사면체 수입니다. 이 값은 order 2 보정 메시 15개 각각의 실제 미지수 이상입니다. 추정 사면체 50,000 위에서는 1.11~1.26배 많게 셉니다. 전에는 버전 12의 개수로 3 (N + (N + T)) = 9.486 e를 썼습니다. 이 값은 큰 메시를 2.2~2.7배 많게 세어, 예를 들어 미지수 382,101인 메시를 메시 전에 거부했습니다. 가장 거친 메시는 0.91배로 적게 세기도 했습니다. 추정 경로의 `unknowns`와 `quadratic_nodes`도 새 계산을 따릅니다.
