# Changed

## English

- `simcase`: **`em.modes2d` checks its `mesh.controls` selectors at validation, as the 2D region kinds do (behaviour change).** With a version 1 geometry block, a control whose `select` selects nothing (`"core.boundary"` on a rect, `{"any": []}`) was meshed silently as if it were not there (a strip waveguide gave 1,446 nodes with it and without it), and a name that is none of the selectors, or an `element_size` on a boundary, failed only when meshing, as `E-CONTRACT` without a path. They are now refused at validation at `mesh.controls[i].select`: `E-SELECTION-UNKNOWN` for a selector that names or selects nothing, `E-CONTRACT` for a size on a boundary. A named selection marked `optional` still passes, and a selector that names something meshes as before (2,182 nodes with `element_size` 0.02 um on the core, 1,690 with a distance grading on `core.left`). [2D geometry engine](docs/packages/simcase/geometry_engine.md).

## 한국어

- `simcase`: **`em.modes2d`가 2D 영역 종류처럼 검증에서 `mesh.controls` 선택자를 확인합니다(동작 변경).** 버전 1 형상 블록에서 아무것도 고르지 않는 `select`(rect의 `"core.boundary"`, `{"any": []}`)를 가진 제어는 없는 것처럼 조용히 메싱됐고(띠 도파로가 있든 없든 1,446절점), 어느 선택자도 아닌 이름이나 경계에 준 `element_size`는 메싱할 때에야 경로 없는 `E-CONTRACT`로 실패했습니다. 이제 검증에서 `mesh.controls[i].select`로 거부합니다: 아무것도 가리키지 않거나 고르지 않는 선택자는 `E-SELECTION-UNKNOWN`, 경계에 준 크기는 `E-CONTRACT`. `optional`로 표시한 이름 있는 선택은 그대로 통과하고, 무언가를 가리키는 선택자는 전과 같이 메싱합니다(코어에 `element_size` 0.02 um이면 2,182절점, `core.left`에 거리 grading이면 1,690절점). [2D 형상 엔진](packages/simcase/geometry_engine.md).
