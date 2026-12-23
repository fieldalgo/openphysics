# Added

## English

- `simcase`: **`results.mesh_check` for the plate and shell documents** (`mechanics.plate2d`, `mechanics.shell3d`) solves the document on a second grid, half the cells where it can, and reports how much the displacement changed between the two. Above 5 % it warns with `W-MESH-CHANGE` that the grid is not shown to be right, and names the next grid with its estimated time and memory. The verdict is for the displacement only: the change of the largest von Mises stress is given for isotropic sections and not judged, and the 5 % limit is not validated. Off by default, and the results are the same bits with and without it; a curved shell that runs without it says so in one line. A flag or choice in a document that none of its physics reads is now refused instead of ignored. [Is the mesh fine enough?](docs/packages/simcase/mechanics_shell.md#is-the-mesh-fine-enough).

## 한국어

- `simcase`: **판·쉘 문서의 `results.mesh_check`**(`mechanics.plate2d`, `mechanics.shell3d`)는 문서를 두 번째 격자(가능하면 절반의 칸)에서 다시 풀어 변위가 얼마나 달라졌는지 알려 줍니다. 5 %를 넘으면 격자가 옳다고 확인되지 않았다고 `W-MESH-CHANGE`로 경고하고, 다음에 시도할 격자를 예상 시간, 메모리와 함께 알려 줍니다. 판단은 변위에만 해당합니다. 등방 단면의 최대 von Mises 응력 변화는 알려 주되 판정하지 않으며, 5 % 한도는 검증되지 않았습니다. 기본값은 꺼짐이고 켜든 끄든 결과는 비트까지 같습니다. 이것 없이 실행한 곡면 쉘은 한 줄로 그 사실을 적습니다. 문서의 어떤 물리도 읽지 않는 플래그나 선택 키는 이제 무시하지 않고 거부합니다. [메시가 충분히 고운가](packages/simcase/mechanics_shell.md#메시가-충분히-고운가).
