# Added

## English

- `galerkin`: **`galerkin.laminate_failure.solve_progressive_shell`, ply discount in every triangle of a laminated shell or plate.** The shell is solved again after each step, so load moves from failed to intact regions, up to collapse. On a uniform patch it follows the section route within 1e-9, and the reactions balance the load at every step. The ultimate load depends on the mesh, because ply discount has no length scale: on a clamped plate it falls at every refinement, still by 9 % at the last one. [A whole shell](docs/packages/galerkin/laminate_failure.md#a-whole-shell).
- `galerkin`: ply discount with Hashin's criterion no longer depends on rounding in shear. Fibre tension ends a ply only where the fibre term is the larger one; otherwise the matrix fails.
- `physmat`: a quantity name, `load_factor_window`.

## 한국어

- `galerkin`: **적층 쉘과 판의 모든 삼각형에 층 강성 저감을 적용하는 `galerkin.laminate_failure.solve_progressive_shell`.** 단계마다 쉘을 다시 풀어 하중이 파손된 곳에서 성한 곳으로 옮겨 가며, 붕괴까지 따라갑니다. 균일 패치에서 단면 경로를 1e-9 이내로 따르고, 단계마다 반력이 하중과 평형입니다. 층 강성 저감에는 길이 척도가 없어 최종 하중은 메시에 따라 달라집니다. 고정 판에서는 메시를 나눌 때마다 떨어지며, 마지막 세분에서도 9 % 떨어집니다. [쉘 전체](packages/galerkin/laminate_failure.md#쉘-전체).
- `galerkin`: Hashin 기준의 층 강성 저감이 전단에서 반올림 오차에 좌우되지 않습니다. 섬유 항이 전단 항보다 클 때만 섬유 인장이 층을 끝내고, 그렇지 않으면 기지가 파손됩니다.
- `physmat`: 물리량 이름 `load_factor_window`.
