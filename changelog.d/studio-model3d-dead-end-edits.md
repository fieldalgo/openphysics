# Fixed

## English

- Studio's 3D builder takes along, in the same edit, the `mesh.controls` entries an edit would leave selecting nothing, which the engine refused: a feature made void takes the entries that select it; an entry `{"material": "Cu"}` goes with the last feature or layer of Cu (a changed material is not followed) and stays while any Cu is left; an entry that names a layers region by its material goes when no region of that name is left; and a deleted selection takes the entries that select it. In `{"any": [...]}` only the gone part goes. The notice says what went (*cu deleted, and the mesh size 4 um that selected it; Undo restores both.*), and one Undo brings all back. Before, each of these edits left a document the engine refused, with Undo the only way out.
- A feature renamed in Studio's 3D builder carries along, in the same edit, the other names of it: the physics keys that name it or a name under it (`via.z1` becomes `post.z1` in every physics entry and every map of boundary or region names), the values that do (a conductor's `region`, lists of faces), and the named selections that list it or are `{"of": "via"}`. A name that only shares its start, a selection named like the feature and the names of other features stay. Before, a renamed feature left those names behind, and the engine refused them (*lower.z0 selects no face*).

## 한국어

- Studio의 3D 빌더는 편집 뒤 아무것도 고르지 않게 되어 엔진이 거부하던 `mesh.controls` 항목을 같은 편집에서 함께 지웁니다: 빈 공간(void)이 된 특징은 그 특징을 고르는 항목을, `{"material": "Cu"}` 항목은 Cu의 마지막 특징이나 층과 함께 사라지고(바뀐 재료는 따르지 않음) Cu가 남아 있으면 남습니다. layers 영역을 재료 이름으로 고르는 항목은 그 이름의 영역이 남지 않으면 사라지고, 선택을 지우면 그 선택을 고르는 항목도 지웁니다. `{"any": [...]}` 안에서는 사라진 부분만 빠집니다. 알림이 무엇이 함께 사라졌는지 말하고(*cu deleted, and the mesh size 4 um that selected it; Undo restores both.*), 실행 취소 한 번이면 모두 돌아옵니다. 전에는 이 편집마다 엔진이 거부하는 문서가 남았고, 실행 취소 말고 나갈 길이 없었습니다.
- Studio의 3D 빌더에서 특징의 이름을 바꾸면 같은 편집에서 그 특징의 다른 이름도 따라 바뀝니다: 그 특징이나 그 아래 이름을 가리키는 물리 키(모든 물리 항목과 경계나 영역 이름을 키로 하는 모든 지도에서 `via.z1`이 `post.z1`이 됨), 그런 값(도체의 `region`, 면 목록), 그 특징을 나열하거나 `{"of": "via"}`인 이름 붙은 선택. 앞부분만 같은 이름, 특징과 같은 이름의 선택, 다른 특징의 이름은 그대로 둡니다. 전에는 바뀐 특징의 옛 이름이 남아 엔진이 거부했습니다(*lower.z0 selects no face*).
