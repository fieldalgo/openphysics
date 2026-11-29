# Fixed

## English

- `simcase` Studio: **the material preview reads its numbers bounded, so it no longer answers 500.** `POST /api/materials/preview` with `point_count` 1e400, 1e999999999, NaN or Infinity answered 500. FastAPI's reader made them a float inf or nan, and the 422 that pydantic gave for them could not be written as JSON. A wavelength bound of 1e400 read *material physmat:Si has no data in [inf, 2e-06] m*. The route now reads the body with the document reader (exact numbers; NaN and Infinity refused) and each number with the 3D routes' bounded reader, before pydantic. Out of range answers 422 *point_count: the number is out of range (at most 64 characters, with a power of ten from -300 to 300)*, and NaN or Infinity 422 *the request is not readable JSON: …*, both in the `detail` list shape of a validation error. Every other answer is as before. [Studio API](docs/packages/simcase/overview.md).

## 한국어

- `simcase` Studio: **재료 미리보기가 수를 범위 안에서 읽으므로 더는 500을 답하지 않습니다.** `point_count`가 1e400, 1e999999999, NaN, Infinity인 `POST /api/materials/preview`는 500을 답했습니다. FastAPI의 읽기가 이를 float inf나 nan으로 만들었고, pydantic이 준 422를 JSON으로 쓸 수 없었기 때문입니다. 파장 경계가 1e400이면 *material physmat:Si has no data in [inf, 2e-06] m*로 읽혔습니다. 이제 경로는 본문을 문서 읽기(정확한 수, NaN과 Infinity 거부)로, 각 수를 3D 경로의 범위 읽기로 pydantic 전에 읽습니다. 범위 밖은 422 *point_count: the number is out of range (at most 64 characters, with a power of ten from -300 to 300)*, NaN이나 Infinity는 422 *the request is not readable JSON: …*로 답하며, 둘 다 검증 오류의 `detail` 목록 모양입니다. 그 밖의 답은 그대로입니다. [Studio API](packages/simcase/overview.md).
