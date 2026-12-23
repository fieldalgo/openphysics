# Added

## English

- `galerkin`: **`box_mesh(..., diagonals="alternating")`** mirrors neighbouring cubes, so that the mesh is symmetric for even counts. On the default mesh, which has not changed, the two equal bending frequencies of a square cantilever are 17 % apart on 16 × 2 × 2 cells and 7 % on 32 × 4 × 4. The examples `cantilever_random_vibration_3d.py` and `substructured_frame_3d.py` use it now, so their printed values change. [Cell diagonals](docs/packages/galerkin/mesh_diagonals.md).

## 한국어

- `galerkin`: **`box_mesh(..., diagonals="alternating")`**는 이웃한 정육면체를 거울처럼 뒤집어, 칸 수가 짝수면 메시가 대칭입니다. 바뀌지 않은 기본 메시에서는 정사각 단면 외팔보의 같아야 할 두 굽힘 진동수가 16 × 2 × 2칸에서 17 %, 32 × 4 × 4칸에서 7 % 다릅니다. 예제 `cantilever_random_vibration_3d.py`와 `substructured_frame_3d.py`가 이제 이 옵션을 쓰므로 출력값이 달라집니다. [칸 대각선](packages/galerkin/mesh_diagonals.md).
