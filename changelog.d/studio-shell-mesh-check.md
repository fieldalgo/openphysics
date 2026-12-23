# Added

## English

- Studio: **Plates and shells shows whether the mesh is fine enough.** **Check the mesh on a second grid** under **Grid cells** solves the document twice (`results.mesh_check`) and shows how much the displacement changed, in %. Above 5 % it says that the grid is not shown to be right and names the next grid with its estimated time and memory. A small change speaks for the displacement only, not for stresses. A ply stack gets no stress number, and the page says why. A curved shell run without the check says so. The summary's `mesh_check` gains `too_coarse_limit` and `largest_displacement`. [Plates and shells](docs/packages/simcase/workspace.md#plates-and-shells).

## 한국어

- Studio: **판과 셸 화면이 메시가 충분히 고운지 보여 줍니다.** **Grid cells**의 **Check the mesh on a second grid**는 문서를 두 번 풀어(`results.mesh_check`) 변위가 몇 % 달라졌는지 보여 줍니다. 5 %를 넘으면 격자가 옳다고 확인되지 않았다고 적고 다음 격자를 예상 시간, 메모리와 함께 알려 줍니다. 작은 변화는 변위만 뒷받침하고 응력은 뒷받침하지 않습니다. 플라이 적층에는 응력 수가 없으며 그 이유를 적습니다. 검사 없이 실행한 곡면 셸은 그 사실을 적습니다. 요약의 `mesh_check`에 `too_coarse_limit`과 `largest_displacement`가 생겼습니다. [판과 셸](packages/simcase/workspace.md#판과-셸).
