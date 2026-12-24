# Added

## English

- galerkin, simcase: porous absorbers whose frame moves (`MovingFrame`, `"frame": "moving"`) in 3D: `solve_acoustic_pressure_3d` on ten-node tetrahedra and `acoustics.pressure3d` documents, with walls glued or sliding in any direction (`bonded_walls`, `sliding_walls`, `frame_mounting`) and an airtight sheet glued on (`surface_mass_density`, `bonded_sheets`). At most 100,000 unknowns; the saved fields of a document are those at the vertices.

## 한국어

- galerkin, simcase: 골격이 움직이는 다공성 흡음재(`MovingFrame`, `"frame": "moving"`)를 3D에서도 풉니다. 10절점 사면체의 `solve_acoustic_pressure_3d`와 `acoustics.pressure3d` 문서에서 되며, 벽은 어느 방향이든 붙이거나 미끄러지게 하고(`bonded_walls`, `sliding_walls`, `frame_mounting`) 공기가 통하지 않는 시트를 붙일 수 있습니다(`surface_mass_density`, `bonded_sheets`). 미지수는 최대 100,000개이고, 문서는 꼭짓점의 값을 저장합니다.
