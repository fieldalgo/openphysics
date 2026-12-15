# Fixed

## English

- `simcase`: **an unknown `mesh.controls` selector names its path once.** On a 2D region document (and, since the previous change, on `em.modes2d`), a control whose `select` is neither a selection, a region nor a feature id was refused with its path three times: `mesh.controls[0].select: mesh.controls[0]: mesh.controls: select "nothing": 'nothing' is not a selection, a region or a feature id (E-SELECTION-UNKNOWN)`. It now reads `mesh.controls[0].select: select "nothing": 'nothing' is not a selection, a region or a feature id (E-SELECTION-UNKNOWN)`, the form of the refusal of a select that selects nothing; the code and path are unchanged, and Studio's validate reply gives the message without the path. [2D geometry engine](docs/packages/simcase/geometry_engine.md#meshcontrols).

## 한국어

- `simcase`: **모르는 `mesh.controls` 선택자의 거부가 경로를 한 번만 적습니다.** 2D 영역 문서(그리고 앞 변경부터 `em.modes2d`)에서 선택도 영역도 피처 id도 아닌 `select`를 가진 제어는 경로를 세 번 적어 거부됐습니다: `mesh.controls[0].select: mesh.controls[0]: mesh.controls: select "nothing": 'nothing' is not a selection, a region or a feature id (E-SELECTION-UNKNOWN)`. 이제 `mesh.controls[0].select: select "nothing": 'nothing' is not a selection, a region or a feature id (E-SELECTION-UNKNOWN)`로, 아무것도 고르지 않는 선택자의 거부와 같은 꼴입니다. 코드와 경로는 그대로이고, Studio의 validate 응답은 경로 없이 메시지를 줍니다. [2D 형상 엔진](packages/simcase/geometry_engine.md#meshcontrols).
