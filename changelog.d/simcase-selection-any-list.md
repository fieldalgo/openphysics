# Fixed

## English

- `simcase`: **`any` in a selection takes a list; anything else under it is refused.** A selector walked a string under `any` character by character and an object by its keys, so `{"any": "s"}` selected a region, selection or feature named `s` by accident, `{"any": ""}` and `{"any": {}}` selected nothing, and a number under `any` raised a bare `TypeError` from a 2D document. A 3D mesh control now answers `E-VALUE-FORM` at `mesh.controls[i].select` ("expected a region selection, … got {"any": "s"}"), and the selectors refuse it with `under "any" expected a list of selections, got …`. A list reads as before, an empty one included.

## 한국어

- `simcase`: **선택에서 `any`는 목록을 받으며, 그 아래의 다른 값은 거부됩니다.** 선택자는 `any` 아래의 문자열을 글자 단위로, 객체를 키 단위로 훑었기 때문에 `{"any": "s"}`가 이름이 `s`인 영역·선택·피처를 우연히 선택했고, `{"any": ""}`와 `{"any": {}}`는 아무것도 선택하지 않았으며, 2D 문서에서 `any` 아래의 숫자는 `TypeError`가 그대로 나왔습니다. 이제 3D 메시 컨트롤은 `mesh.controls[i].select`에서 `E-VALUE-FORM`으로 답하고("expected a region selection, … got {"any": "s"}"), 선택자는 `under "any" expected a list of selections, got …`로 거부합니다. 목록은 빈 목록을 포함해 이전처럼 읽힙니다.
