# Changed

## English

- `simcase`: **`results.mesh_check` of the plate and shell documents decides instead of doubting.** When the half grid differs too much, the document is solved on twice the cells too: its grid counts as fine enough when the largest displacement and the size of the stresses there differ by at most 2 %, and otherwise `W-MESH-CHANGE` gives a `subdivision_count` that is enough. The size of the stresses over the whole structure is compared from the start. Before, 12 of 23 curved shells that were right within 1 % were doubted on the half grid. The results are the same bits; a document that differs too much takes several more solves, up to 20,000 triangles; the search for a grid that is enough stops when the check would take more than 2 s or 20 times the document's own solve, and then says that the grid it gives is an extrapolation. The run says before each long solve how long it will take, by the document's own solve, and leaves out one that would take more than 10 minutes, with `W-MESH-CHANGE`.

## 한국어

- `simcase`: **판·쉘 문서의 `results.mesh_check`가 의심만 하지 않고 정합니다.** 절반 격자와 너무 다르면 문서를 두 배의 칸에서도 풉니다. 거기서 최대 변위와 응력의 크기가 2 % 이하로 다르면 격자가 충분하다고 보고, 아니면 `W-MESH-CHANGE`가 충분한 `subdivision_count`를 말합니다. 구조 전체의 응력 크기도 처음부터 견줍니다. 전에는 1 % 안에서 맞은 곡면 쉘 23개 가운데 12개를 절반 격자에서 의심했습니다. 결과는 비트까지 같습니다. 너무 다른 문서는 삼각형 20,000개까지 몇 번 더 풉니다. 충분한 격자를 찾는 일은 확인이 2초나 문서 자신의 풀이의 20배를 넘게 될 때 멈추고, 그때 말하는 격자가 외삽한 값이라고 말합니다. 오래 걸릴 풀이는 하기 전에 문서 자신의 풀이로 어림한 시간을 말하고, 10분이 넘을 풀이는 하지 않고 `W-MESH-CHANGE`로 알립니다.
