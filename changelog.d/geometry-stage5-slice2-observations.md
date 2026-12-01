# Changed

## English

- `simcase` docs: **the slice 2 validation numbers say which are guarded and which are observed** (stage 5). The numbers this code decides for a fixed input (the void G1-P seeds, the F seeds refused below the tolerance and their pieces, seed 4's smallest piece, T1's counts and range) are pinned by regression guards. The numbers the mesher decides are observations dated 2026-12-01 with meshloom's kernel version and hash: 198 G1-P sets meshed, 583–35,502 tetrahedra, worst volume error 3.9356e-15; F 55 meshed, 0 fail (seed 4 now meshes). [Validation](docs/packages/simcase/geometry_engine3d.md#validation).

## 한국어

- `simcase` 문서: **슬라이스 2 검증 수치가 가드한 것과 관측한 것을 밝힘**(5단계). 이 코드가 고정 입력에서 정하는 수(빈 G1-P 시드, 허용 오차 미만으로 거부한 F 시드와 그 조각, 시드 4의 가장 작은 조각, T1의 개수와 범위)는 회귀 가드로 고정합니다. 메시 생성기가 정하는 수는 2026-12-01 meshloom 커널 버전과 해시와 함께 적은 관측입니다. G1-P 198개 메시, 사면체 583–35,502개, 가장 큰 부피 오차 3.9356e-15; F 55개 메시, 실패 0개(시드 4가 이제 메시됨). [검증](packages/simcase/geometry_engine3d.md#검증).
