# Fixed

## English

- Studio: a deeply nested JSON body sent to `/api/form/convert` answered 500 "Studio failed unexpectedly"; it is now refused with 400, "the request is not readable JSON: the JSON nesting is too deep", as the other body routes refuse it. [Studio: 3D frames](docs/packages/simcase/workspace.md#3d-frames).

## 한국어

- Studio: `/api/form/convert`에 깊게 중첩된 JSON 본문을 보내면 500 "Studio failed unexpectedly"로 답했습니다. 이제 다른 본문 경로처럼 400 "the request is not readable JSON: the JSON nesting is too deep"으로 거부합니다. [Studio: 3D 골조](packages/simcase/workspace.md#3d-골조).
