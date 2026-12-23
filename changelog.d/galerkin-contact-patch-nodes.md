# Changed

## English

- `galerkin`, `simcase`: **2D contact refuses a contact that the mesh misses, and 2D and 3D contact report a patch of too few nodes.** A rigid cylinder pressed 5 µm into a block between the nodes gave 0 N/m at an element size of 2 mm and 1005 at 1 mm, against 2884 on a fine mesh, without a word. The four 2D solvers now raise `MissedContactError` or `MissedContactWarning` by the rule of 3D contact. A `CoarseContactWarning` (`W-CONTACT-COARSE`) in 2D and 3D says when the contact patch is fewer than 3 slave nodes across. Results that are returned are unchanged. [2D limits](docs/packages/galerkin/contact2d.md#limits), [3D limits](docs/packages/galerkin/contact3d.md#limits).

## 한국어

- `galerkin`, `simcase`: **2D 접촉이 메시가 놓친 접촉을 거부하고, 2D·3D 접촉이 노드가 너무 적은 접촉 영역을 알립니다.** 강체 원기둥을 노드 사이에 5 µm 누르면 촘촘한 메시의 2884 N/m 대신 요소 크기 2 mm에서 0, 1 mm에서 1005 N/m이 나왔고 아무 말이 없었습니다. 이제 2D 풀이기 넷이 3D 접촉과 같은 규칙으로 `MissedContactError`나 `MissedContactWarning`을 냅니다. 접촉 영역의 폭이 slave 노드 세 개보다 좁으면 2D와 3D 모두 `CoarseContactWarning`(`W-CONTACT-COARSE`)을 냅니다. 돌려주는 결과는 바뀌지 않습니다. [2D 한계](packages/galerkin/contact2d.md#한계), [3D 한계](packages/galerkin/contact3d.md#한계).
