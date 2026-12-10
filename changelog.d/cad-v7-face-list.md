# Fixed

## English

- `simcase`: **the CAD condition editor names version 7 faces and highlights whole face groups.** The face list called every face that was not an extrusion side "Extrusion end", so the six faces of an imported box looked alike, and a revolve's caps and a hole's wall and floor were called extrusion faces too. Faces are now worded by the feature that made them: "Face 102" for an imported face, "Round e5" and "Bevel e7" for fillet and chamfer faces, "Revolution start", "Hole wall" and "Hole floor". A reference carried by several faces (a face group) is still one entry in the list; choosing it now lights all of its faces in the 3D view, and the face count and area cover all of them. [CAD document version 7](docs/packages/simcase/cad_document_v7.md#13-implementation-notes).

## 한국어

- `simcase`: **CAD 조건 편집기가 버전 7 면에 이름을 붙이고 면 묶음 전체를 강조합니다.** 면 목록은 돌출 옆면이 아닌 면을 모두 "돌출 끝면"이라 불러 가져온 상자의 여섯 면이 똑같아 보였고, 회전의 끝면과 구멍의 벽면·바닥면도 돌출 면으로 불렀습니다. 이제 면을 만든 피처로 이름 붙입니다. 가져온 면은 "면 102", 필렛과 모따기 면은 "라운드 e5"와 "모따기 e7", 그리고 "회전 시작면", "구멍 벽면", "구멍 바닥면"입니다. 여러 면이 가진 참조(면 묶음)는 여전히 목록의 항목 하나이고, 고르면 3D 보기에서 그 면이 모두 강조되며 면 수와 넓이도 모두 셉니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md#13-구현-노트).
