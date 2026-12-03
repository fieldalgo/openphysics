# Fixed

## English

- `simcase`: **a mesh control's or a selection's selector of the wrong shape is refused in the reader's words, and a 2D control's select is quoted as the document writes it.** An object selector with no key or two keys, and `{"between": …}` without two selectors, raised a Python error, and Studio's `/api/multiphysics/validate` answered 500. They are now refused at their control: *a selector expression is a string or an object with one key* (the selections reader's words) and *"between" takes two selectors*. The words of a 2D mesh control's refusals quote its select as JSON text (`select {"any": null}`), as the 3D grading's do, not as a Python repr (`select {'any': None}`). [Geometry documents](docs/packages/simcase/geometry_document.md).

## 한국어

- `simcase`: **모양이 틀린 메시 제어나 선택의 선택자를 읽기의 말로 거부하고, 2D 제어의 select를 문서에 쓴 그대로 인용합니다.** 키가 없거나 둘인 객체 선택자와 선택자 둘이 아닌 `{"between": …}`가 Python 오류를 일으켜 Studio의 `/api/multiphysics/validate`가 500을 답했습니다. 이제 그 제어에서 거부합니다: *a selector expression is a string or an object with one key*(선택 읽기의 말), *"between" takes two selectors*. 2D 메시 제어 거부의 말은 select를 Python repr(`select {'any': None}`)이 아니라 3D 등급처럼 JSON 텍스트(`select {"any": null}`)로 인용합니다. [형상 문서](packages/simcase/geometry_document.md).
