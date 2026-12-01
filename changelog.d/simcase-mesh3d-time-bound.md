# Changed

## English

- `simcase`: **The 3D meshing time is stated as an upper estimate of 2 s plus 0.26 ms per estimated tetrahedron, instead of 0.6 ms per tetrahedron.** Measured through Studio's own mesh job on one machine class, the old figure was 2.5–6.1 times the measured mesh time; the new one is 1.34–2.66 times it, at least the slowest repeat in every case of the recorded study (`studies/mesh3d_time_bound_study.py`). It covers the mesh step only, not a whole run, and is an estimate, not a guarantee. The meshloom and builder routes' `estimate_mesh3d(...).seconds` and their `I-MESH-ESTIMATE` now read "up to about N s (an upper estimate: 2 s plus 0.26 ms per estimated tetrahedron; …)"; the extrude route keeps its seconds. Studio's "under a minute" mesh size moves with it (card 1's refusal now offers 9.8 µm instead of 12.9 µm). The count estimate and `mesh.element_count_limit` are unchanged. [Meshing time](docs/packages/simcase/geometry_engine3d.md#meshing-time).

## 한국어

- `simcase`: **3D 메시 시간을 사면체당 0.6 ms 대신 2 s에 추정 사면체당 0.26 ms를 더한 상한 추정으로 밝힙니다.** 한 종류의 기계에서 Studio의 메시 작업으로 재 보니 이전 값은 잰 메시 시간의 2.5–6.1배였고, 새 값은 1.34–2.66배로 기록된 연구(`studies/mesh3d_time_bound_study.py`)의 모든 경우에 가장 느린 반복 이상입니다. 메시 단계만의 시간이며 실행 전체가 아니고, 보장이 아닌 추정입니다. meshloom과 builder 경로의 `estimate_mesh3d(...).seconds`와 `I-MESH-ESTIMATE`는 이제 "up to about N s (an upper estimate: 2 s plus 0.26 ms per estimated tetrahedron; …)"로 읽히며, 압출 경로는 자기 시간을 그대로 둡니다. Studio의 "under a minute" 메시 크기도 함께 바뀝니다(카드 1의 거부가 12.9 µm 대신 9.8 µm를 제안). 개수 추정과 `mesh.element_count_limit`는 바뀌지 않습니다. [메시 시간](packages/simcase/geometry_engine3d.md#메시-시간).
