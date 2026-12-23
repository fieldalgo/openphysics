# Added

## English

- `galerkin`, `simcase`: **2D and 3D contact report a contact that is found only in part, and surfaces that never face each other.** A second bump of a rigid surface that came down between the nodes was missing from the force without a word, and a rigid surface wound the wrong way round gave 0 N. A `MissedContactWarning` (`W-CONTACT-MISSED`) now says when a third or more of the overlap without contact is left, or when no part of the slave surface faces the master. `solve_frictional_contact_3d` no longer stops with an unrelated error on the latter. Results are unchanged. [Limits](docs/packages/galerkin/contact3d.md#limits).

## 한국어

- `galerkin`, `simcase`: **2D·3D 접촉이 일부만 찾은 접촉과 마주 보지 않는 면을 알립니다.** 노드 사이로 내려온 강체 면의 두 번째 돌기가 아무 말 없이 합력에서 빠졌고, 거꾸로 감은 강체 면은 0 N을 냈습니다. 이제 접촉이 없을 때의 겹침이 3분의 1 이상 남거나 slave 면이 master를 한 곳도 마주 보지 않으면 `MissedContactWarning`(`W-CONTACT-MISSED`)을 냅니다. 뒤의 경우 `solve_frictional_contact_3d`가 관계없는 오류로 멈추던 것도 고쳤습니다. 결과는 바뀌지 않습니다. [한계](packages/galerkin/contact3d.md#한계).
