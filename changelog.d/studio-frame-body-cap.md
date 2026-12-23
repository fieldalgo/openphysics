# Fixed

## English

- Studio: `/api/frame/check`, `/api/frame/run` and `/api/form/convert` were outside the server's JSON body guard: they took `text/plain` bodies, and the two frame routes had no size limit. They now take only `application/json` (else 415) up to 32,000,000 bytes (else 413). [Studio: 3D frames](docs/packages/simcase/workspace.md#3d-frames).

## 한국어

- Studio: `/api/frame/check`, `/api/frame/run`, `/api/form/convert`가 서버의 JSON 본문 검사 밖에 있어 `text/plain` 본문을 받았고, 골조 경로 둘은 크기 한도가 없었습니다. 이제 `application/json`만(아니면 415) 32,000,000바이트까지(넘으면 413) 받습니다. [Studio: 3D 골조](packages/simcase/workspace.md#3d-골조).
