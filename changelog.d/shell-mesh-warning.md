# Added

## English

- `simcase`: **a curved shell whose mesh is too coarse is told so.** The buckling load of a tube came out up to 18 times too high on a coarse grid, on the unsafe side, and displacements and frequencies up to several times off, without a word. Where the cells are long for the curve the static, frequency and buckling documents of shells are now solved once more on a finer grid, and the new warning `W-SHELL-MESH` says how far off the answer is, to which side, and which `mesh.subdivision_count` to use. Results do not change. The second solve takes time; `"results": {"mesh_check": false}` leaves it out. [Curved shells](docs/packages/simcase/mechanics_shell.md#curved-shells-solved-again-where-the-cells-are-long).
- `simcase`: `W-PLATE-MESH`, the estimate of a plate's mesh error, now also covers `mechanics.shell3d` on a plane, with layers too.
- `simcase`: four example documents have finer meshes, because the check found them off: `shell_cross_ply_panel` (its displacement was 12 % too large), `shell_laminate_cylinder` (6.8 %), `shell_cylinder_buckling` (load factor 6.8 % too low) and `shell_modes_panel` (second frequency 7.9 % too low). `shell_ply_discount_panel` stays coarse on purpose and says so.

## 한국어

- `simcase`: **메시가 너무 성긴 굽은 셸을 알려 줍니다.** 성긴 격자에서 관의 좌굴 하중이 많게는 18배 높게(위험한 쪽으로) 나오고, 변위와 진동수도 몇 배까지 틀렸는데 아무 말이 없었습니다. 이제 칸이 곡면에 견주어 길면 셸의 정적, 진동수, 좌굴 문서를 더 고운 격자로 한 번 더 풀고, 새 경고 `W-SHELL-MESH`가 답이 얼마나, 어느 쪽으로 틀렸는지와 쓸 `mesh.subdivision_count`를 말합니다. 결과는 바뀌지 않습니다. 두 번째 풀이만큼 시간이 더 들며, `"results": {"mesh_check": false}`로 끌 수 있습니다. [굽은 셸](packages/simcase/mechanics_shell.md#굽은-셸-칸이-길면-한-번-더-풉니다).
- `simcase`: 판의 메시 오차를 추정하는 `W-PLATE-MESH`를 이제 평면 위의 `mechanics.shell3d`에도 냅니다. 층이 있어도 됩니다.
- `simcase`: 이 검사에 걸린 예제 넷의 메시를 곱게 했습니다: `shell_cross_ply_panel`(변위가 12 % 크게 나왔습니다), `shell_laminate_cylinder`(6.8 %), `shell_cylinder_buckling`(하중 배율이 6.8 % 낮게), `shell_modes_panel`(둘째 진동수가 7.9 % 낮게). `shell_ply_discount_panel`은 일부러 성기게 두고 그렇게 적었습니다.
