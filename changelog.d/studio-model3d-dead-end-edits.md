# Fixed

## English

- Studio's 3D builder takes along, in the same edit, the `mesh.controls` entries an edit would leave selecting nothing, which the engine refused: a feature made void takes the entries that select it; an entry `{"material": "Cu"}` goes with the last feature or layer of Cu (a changed material is not followed) and stays while any Cu is left; an entry that names a layers region by its material goes when no region of that name is left; and a deleted selection takes the entries that select it. In `{"any": [...]}` only the gone part goes. The notice says what went (*cu deleted, and the mesh size 4 um that selected it; Undo restores both.*), and one Undo brings all back. Before, each of these edits left a document the engine refused, with Undo the only way out.

## 한국어

- Studio의 3D 빌더는 편집 뒤 아무것도 고르지 않게 되어 엔진이 거부하던 `mesh.controls` 항목을 같은 편집에서 함께 지웁니다: 빈 공간(void)이 된 특징은 그 특징을 고르는 항목을, `{"material": "Cu"}` 항목은 Cu의 마지막 특징이나 층과 함께 사라지고(바뀐 재료는 따르지 않음) Cu가 남아 있으면 남습니다. layers 영역을 재료 이름으로 고르는 항목은 그 이름의 영역이 남지 않으면 사라지고, 선택을 지우면 그 선택을 고르는 항목도 지웁니다. `{"any": [...]}` 안에서는 사라진 부분만 빠집니다. 알림이 무엇이 함께 사라졌는지 말하고(*cu deleted, and the mesh size 4 um that selected it; Undo restores both.*), 실행 취소 한 번이면 모두 돌아옵니다. 전에는 이 편집마다 엔진이 거부하는 문서가 남았고, 실행 취소 말고 나갈 길이 없었습니다.
