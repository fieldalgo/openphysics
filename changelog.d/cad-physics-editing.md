# Added

## English

- `simcase`: **the document side of CAD document version 6 editing**, in a new `workspace-cad-physics.mjs`: add, rename, change and delete materials (a material that a body uses is refused with `CAD_FEATURE_IN_USE` and the bodies that use it); set or clear the material, heat source density and mesh size of a selection of bodies; set a pair of bodies separated or bonded; and apply, replace or remove a fixed temperature, convection, heat flux or mesh size on a selection of faces, with overlap checked per category (thermal or mesh size). Each is one history entry, and an operation that changes nothing records none. Feature edits keep body entries and interfaces consistent: an edit that ends or consumes a body removes its entry and interfaces and reports them, a renamed body keeps its entry, and undo restores everything byte for byte. `assignRunMaterial` gives the exact run material that the heat route adds to a version 1–5 document. [CAD document version 6](docs/packages/simcase/cad_document_v6.md#13-implementation-notes).

## 한국어

- `simcase`: 새 `workspace-cad-physics.mjs`에 **CAD 문서 버전 6 편집의 문서 쪽**을 더했습니다. 재료를 더하고 이름·열전도율을 바꾸고 지웁니다(바디가 쓰는 재료는 `CAD_FEATURE_IN_USE`와 그 바디들로 거부). 고른 바디들의 재료, 열원 밀도, 메시 크기를 정하거나 지우고, 두 바디를 분리나 접합으로 정하며, 고른 면에 고정 온도, 대류, 열유속, 메시 크기를 적용·교체·제거하고 겹침은 범주(열 또는 메시 크기)별로 검사합니다. 각각 히스토리 한 항목이고, 아무것도 바꾸지 않는 연산은 기록하지 않습니다. 피처 편집은 바디 항목과 경계면을 일관되게 유지합니다. 바디를 없애거나 소비하는 편집은 그 항목과 경계면을 지우고 알리며, 이름이 바뀐 바디는 항목을 지키고, 되돌리기는 모두를 바이트 그대로 되살립니다. `assignRunMaterial`은 열해석 경로가 버전 1–5 문서에 더하는 실행 재료를 정확히 줍니다. [CAD 문서 버전 6](packages/simcase/cad_document_v6.md#13-구현-메모).
