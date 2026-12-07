# Fixed

## English

- Docs: **three sentences of the geometry and Studio 3D pages now say what the code does.** The geometry page said `mesh_size` and `mesh.controls` may be expressions; an element size is a length with its unit, and an expression there is `E-UNIT-UNKNOWN`. Its studies note cited unrelated lines of `schema.py`; it now says that a study sweep names a physics value only, cites the refusal in `resolve.py`, and points to `simcase.sweep_point` for sweeping a geometry parameter. The Studio 3D page gave `suggested_minute` as at most 60 s; the code's bound is 45 s. A test reads the pages against the code. [Parameters](docs/packages/simcase/geometry_document.md#parameters-frozen).

## 한국어

- 문서: **형상 문서와 Studio 3D 문서의 세 문장이 코드가 하는 일을 말합니다.** 형상 문서는 `mesh_size`와 `mesh.controls`에 식을 쓸 수 있다고 했지만, 요소 크기는 단위가 붙은 길이이고 거기에 식을 쓰면 `E-UNIT-UNKNOWN`입니다. 스터디 설명은 무관한 `schema.py` 줄을 인용했습니다. 이제 스터디 스윕은 물리 값만 가리킨다고 말하고, `resolve.py`의 거부를 인용하며, 형상 파라미터를 스윕하려면 `simcase.sweep_point`를 쓰라고 안내합니다. Studio 3D 문서는 `suggested_minute`를 60 s 이하라고 했지만 코드의 한도는 45 s입니다. 시험이 문서를 코드와 맞대어 읽습니다. [파라미터](packages/simcase/geometry_document.md#파라미터동결).
