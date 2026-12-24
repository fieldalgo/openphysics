# Added

## English

- `simcase`: **a plate says when its mesh is too coarse for its answer.** `mechanics.plate2d`, isotropic or laminated, raises `W-PLATE-MESH` when an estimate made from the solution itself puts the deflection or the moments off by more than 3 %, and gives a `subdivision_count` that is enough. Before, a strip with cells 14 times as long as wide was 41 % off without a word. It needs no other solve and is always on; `results.mesh_check` still compares two grids where it is asked for. Results are unchanged. Shells are not judged by it. The criteria registered for its first rule were not met and are listed on the page.

## 한국어

- `simcase`: **판의 메시가 답에 비해 너무 거칠면 알립니다.** 등방이든 적층이든 `mechanics.plate2d`는 풀이 자체에서 낸 추정으로 처짐이나 모멘트가 3 % 넘게 틀리면 `W-PLATE-MESH`를 내고 충분한 `subdivision_count`를 말합니다. 전에는 칸의 길이가 너비의 14배인 띠가 말없이 41 % 틀렸습니다. 다시 풀지 않으며 늘 켜져 있습니다. 두 격자를 견주는 `results.mesh_check`는 그대로 요청할 때 씁니다. 결과는 그대로입니다. 셸은 이것으로 판단하지 않습니다. 첫 규칙은 등록한 기준을 채우지 못했고, 그 내용을 문서에 적었습니다.
