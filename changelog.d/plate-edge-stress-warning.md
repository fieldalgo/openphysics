# Added

## English

- `simcase`: **a static plate or shell now warns when its lowest reserve factor or largest stress is worse at a side or a corner than the value it reports.** Both are read at the middle of the triangles, so beside a clamped side a reserve factor came out 15 to 20 % too high without a word (1.757 for about 1.51 in `plate_laminate_reserve`). `W-EDGE-STRESS` names the value at the side, from the same solve. No result changes, but `--strict` now stops on it: accept it with a reason, or refine the mesh. Most plates with clamped sides get it on usual meshes. It missed 9 of 385 layered documents that were more than 10 % off. [The stress at a side or a corner](docs/packages/simcase/mechanics_shell.md#the-stress-at-a-side-or-a-corner).

## 한국어

- `simcase`: **정적 판과 셸이, 가장 작은 여유 배수나 가장 큰 응력이 보고한 값보다 변이나 모서리에서 더 나쁘면 이제 경고합니다.** 둘 다 삼각형의 가운데에서 읽으므로, 붙잡은 변에서는 여유 배수가 아무 말 없이 15–20 % 크게 나왔습니다(`plate_laminate_reserve`에서 약 1.51이 1.757). `W-EDGE-STRESS`가 같은 풀이에서 변의 값을 어림해 말합니다. 결과는 바뀌지 않지만 `--strict`는 이제 이 경고에서 멈춥니다. 까닭을 적어 받아들이거나 메시를 더 나누십시오. 변을 붙잡은 판은 보통 쓰는 메시에서 대부분 이 경고를 받습니다. 10 % 넘게 틀린 층 문서 385개 가운데 9개는 놓쳤습니다. [변과 모서리의 응력](packages/simcase/mechanics_shell.md#변과-모서리의-응력).
