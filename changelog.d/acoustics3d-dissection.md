# Changed

## English

- `galerkin`: **3D acoustic solves without a layer factor faster and in less memory too.** `solve_acoustic_pressure_3d` now uses the nested-dissection order with diagonal pivots without `pml` as well, when a section across the mesh's longest side holds about 250 free nodes or more (a cube of 4,000 nodes). Smaller and more slender meshes keep the previous factor and the same bits. The results of the others were bit-identical to earlier versions until 2026-12-23 and now change by rounding: by at most 8.2e-11 of the largest pressure in the tests except on the finest meshes of a narrow duct, and by up to 1.0e-9 there, at the rounding floor of the previous solve, where the new solution is within 3.1e-11 of an iteratively refined one and the previous one within 1.0e-9. A factor that fails its pivot test or check solve is made again with the previous ordering. [3D acoustics](docs/packages/galerkin/acoustics3d.md).

## 한국어

- `galerkin`: **층이 없는 3D 음향 풀이도 더 빨리, 더 적은 메모리로 분해됩니다.** `solve_acoustic_pressure_3d`는 이제 `pml`이 없어도, 메시의 가장 긴 방향에 수직인 단면에 자유 절점이 약 250개 이상이면(정육면체로 4,000개) 중첩 분할 순서와 대각 피벗을 씁니다. 더 작거나 가늘고 긴 메시는 이전의 분해와 비트를 그대로 둡니다. 나머지의 결과는 2026-12-23까지 이전 판과 비트까지 같았고, 이제 반올림만큼 바뀝니다. 시험에서 잰 최대 차는 최대 음압의 8.2e-11이고, 이전 풀이의 반올림 바닥에 있는 좁은 덕트의 가장 잘게 나눈 메시에서만 최대 1.0e-9입니다. 이 덕트에서 반복 보정한 해와의 차는 새 풀이가 3.1e-11, 이전 풀이가 1.0e-9입니다. 피벗 검사나 확인 풀이에서 떨어진 분해는 이전 순서로 다시 합니다. [3D 음향](packages/galerkin/acoustics3d.md).
