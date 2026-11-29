# Added

## English

- `simcase`: **Studio 3D: the server resolves each fixed-temperature name (experimental).**
  - `/api/model3d/check` answers `boundary_keys`: for each `prescribed_temperature` key, the display faces it resolves to on the document's own route (the extrude route's sides `left`, `right`, `bottom`, `top` included), or why it names none. On the builder and extrude routes, named selections answer no entries.
  - After Use for → Fixed temperature and Add picked face, the page compares the server's faces for the written name with the picked face and refuses an edit that would cover other faces (*The name x1 written for face 13 covers faces 11, 12, 13 on the server, not face 13 alone; nothing was changed.*).
  - A feature's Selection list resolves each name on the document's route too: on the extrude route `left` lists its `x0` side's faces instead of none.
  - A picked face is placed in a fixed temperature only on the route the server's mesh estimate names; while the mesh size is refused the page says *The mesh size is refused, so this face's name on the mesh route is not known yet; fix the mesh size, then use the face.* and writes nothing (before the first answer: *Wait for the check to answer, then use the face.*). Until the mesh route is public, a boundary condition cannot be placed by face while the mesh size is refused.

  [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D: 서버가 고정 온도 이름마다 면을 풉니다(실험적).**
  - `/api/model3d/check`는 `boundary_keys`를 답합니다. `prescribed_temperature` 키마다 문서 자신의 경로에서 그 키가 풀리는 표시 면(extrude 경로의 옆면 `left`, `right`, `bottom`, `top` 포함), 또는 아무 면도 가리키지 않는 까닭입니다. builder와 extrude 경로에서 이름 있는 선택은 항목을 답하지 않습니다.
  - Use for → Fixed temperature와 Add picked face 뒤에 페이지는 쓴 이름에 대한 서버의 면을 고른 면과 비교하고, 다른 면을 덮을 편집은 거부합니다(*The name x1 written for face 13 covers faces 11, 12, 13 on the server, not face 13 alone; nothing was changed.*).
  - 특징의 Selection 목록도 문서의 경로에서 이름마다 풉니다. extrude 경로에서 `left`는 아무 면도 없지 않고 그 `x0` 옆면의 면을 나열합니다.
  - 고른 면은 서버의 메시 추정이 가리키는 경로에서만 고정 온도에 놓입니다. 메시 크기가 거부된 동안 페이지는 *The mesh size is refused, so this face's name on the mesh route is not known yet; fix the mesh size, then use the face.*라 말하고 아무것도 쓰지 않습니다(첫 답 전: *Wait for the check to answer, then use the face.*). 메시 경로가 공개될 때까지, 메시 크기가 거부된 동안에는 경계 조건을 면으로 놓을 수 없습니다.

  [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
