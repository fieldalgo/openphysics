# Added

## English

- `simcase`: **a plate says when its mesh is too coarse for its answer.** `mechanics.plate2d`, `mechanics.plate_modes2d` and `mechanics.plate_buckling2d`, isotropic or laminated, raise `W-PLATE-MESH` when an estimate made from the solution itself puts the deflection or the moments off by more than 3 %, or a frequency or a load factor by more than 2.5 %, and give a `subdivision_count` that is enough. A plate with point forces that may be off is solved once more on twice the cells to decide, and one so thick that the deflection under the force has no limit is told so. Before, a strip with cells 14 times as long as wide was 41 % off without a word. Results are unchanged; the three types take `accept`. Shells are not checked. The criteria registered for its first rule were not met and are listed on the page.

## 한국어

- `simcase`: **판의 메시가 답에 비해 너무 거칠면 알립니다.** 등방이든 적층이든 `mechanics.plate2d`, `mechanics.plate_modes2d`, `mechanics.plate_buckling2d`는 풀이 자체에서 낸 추정으로 처짐이나 모멘트가 3 %, 진동수나 하중 배수가 2.5 % 넘게 틀리면 `W-PLATE-MESH`를 내고 충분한 `subdivision_count`를 말합니다. 점하중 때문에 틀렸을 수 있는 판은 칸을 두 배로 한 번 더 풀어 정하고, 두꺼워서 하중 아래의 처짐에 끝이 없는 판은 그렇다고 말합니다. 전에는 칸의 길이가 너비의 14배인 띠가 말없이 41 % 틀렸습니다. 결과는 그대로이고, 세 유형이 `accept`를 받습니다. 셸은 검사하지 않습니다. 첫 규칙은 등록한 기준을 채우지 못했고, 그 내용을 문서에 적었습니다.
