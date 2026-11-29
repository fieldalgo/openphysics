# Fixed

## English

- `simcase`: **a mesh control's or a selection's selector of the wrong shape is refused in the reader's words.** An object selector with no key or two keys, `{"any": …}` without a list (or with such an object inside it) and `{"between": …}` without two selectors raised a Python error, and Studio's `/api/multiphysics/validate` answered 500. They are now refused at their control: *a selector expression is a string or an object with one key* (the selections reader's words), *"any" takes a list of selectors* and *"between" takes two selectors*. [Geometry documents](docs/packages/simcase/geometry_document.md).

## 한국어

- `simcase`: **모양이 틀린 메시 제어나 선택의 선택자를 읽기의 말로 거부합니다.** 키가 없거나 둘인 객체 선택자, 목록이 아니거나(또는 그런 객체가 든) `{"any": …}`, 선택자 둘이 아닌 `{"between": …}`가 Python 오류를 일으켜 Studio의 `/api/multiphysics/validate`가 500을 답했습니다. 이제 그 제어에서 거부합니다: *a selector expression is a string or an object with one key*(선택 읽기의 말), *"any" takes a list of selectors*, *"between" takes two selectors*. [형상 문서](packages/simcase/geometry_document.md).
