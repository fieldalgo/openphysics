# Fixed

## English

- `simcase` Studio: **the heat and Joule routes name JSON nested more than 64 deep as such, and refuse it before reading anything else.** `/api/thermal/validate` and `/run`, `/api/thermal/transient/validate` and `/run`, and `/api/joule/validate` and `/run` answered such a body `invalid_json` "malformed finite UTF-8 JSON", the words of a text that is not JSON. They now answer 400 `invalid_json` *the JSON nesting is too deep*, the reader's words, before the envelope check, before the request's numbers are converted and before any document is read. [Steady heat in Studio](docs/packages/simcase/thermal_studio.md).

## 한국어

- `simcase` Studio: **열과 줄 경로가 64단계를 넘게 겹친 JSON을 그 이름으로 부르고, 다른 무엇을 읽기 전에 거부합니다.** `/api/thermal/validate`와 `/run`, `/api/thermal/transient/validate`와 `/run`, `/api/joule/validate`와 `/run`은 그런 본문에 JSON이 아닌 텍스트에 쓰는 말인 `invalid_json` "malformed finite UTF-8 JSON"으로 답했습니다. 이제 envelope 확인, 요청 숫자의 변환, 문서 읽기보다 먼저 읽기의 말 그대로 400 `invalid_json` *the JSON nesting is too deep*으로 답합니다. [Studio의 정상 열](packages/simcase/thermal_studio.md).
