# Fixed

## English

- `simcase`: **a mesh control's select with a key that is no selector key is refused as an unknown key.** A `mesh.controls` select is read as a region first, and the region reader answered every key it does not take with "'<key>' selects boundaries, not regions", so `{"region": "SiO2"}` or a misspelt key was told it named a boundary. In 2D and 3D it is now "unknown selector key '<key>'", the words the boundary and selections readers already use; `provenance`, `of` and `between` keep their answer. [Geometry document](docs/packages/simcase/geometry_document.md).

## 한국어

- `simcase`: **메시 제어의 select에 선택자 키가 아닌 키를 주면 모르는 키로 거부합니다.** `mesh.controls`의 select는 먼저 영역으로 읽히는데, 영역 읽기가 자기가 받지 않는 모든 키에 "'<key>' selects boundaries, not regions"라고 답해서 `{"region": "SiO2"}`나 철자가 틀린 키가 경계를 가리킨다는 말을 들었습니다. 이제 2D와 3D 모두 경계·선택 읽기가 이미 쓰는 문구 "unknown selector key '<key>'"로 답합니다. `provenance`, `of`, `between`의 답은 그대로입니다. [형상 문서](packages/simcase/geometry_document.md).
