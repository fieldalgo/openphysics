# Changed

## English

- `simcase`: **Studio no longer serves its OpenAPI schema.** `/openapi.json` listed every route and its parameters to anything that could reach the server. Nothing in Studio, its pages, tools or tests reads it, and the pages that used it (`/docs`, `/redoc`) were already off, so it now answers 404 too. [Documentation](docs/security.md#browser-studio).

## 한국어

- `simcase`: **Studio가 더는 OpenAPI 스키마를 보내지 않습니다.** `/openapi.json`은 서버에 닿을 수 있는 누구에게나 모든 경로와 매개변수를 알려 주었습니다. Studio, 그 화면, 도구, 테스트 어디에서도 읽지 않고, 이를 쓰던 페이지(`/docs`, `/redoc`)는 이미 꺼져 있었으므로, 이제 이것도 404를 답합니다. [문서](security.md#브라우저-studio).
