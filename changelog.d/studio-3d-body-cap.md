# Security

## English

- `simcase` Studio: **the 3D routes take a request body under Studio's 1 MiB cap.** `POST /api/model3d/display`, `section`, `check`, `selection`, `mesh/estimate`, `mesh`, `run` and a run's `cut` and `probe` read a body of any size and type; a 1,048,646-byte body reached every one of them. They now take only `application/json` (else 415) up to 1,048,576 bytes and answer a larger body with 413 "Studio request bodies are limited to 1048576 bytes." before reading it, as the optical, geometry lab and multiphysics routes do. The largest body the page and the tests send to any of them is 1,825 bytes. The two cancel routes read no body and are unchanged. [3D view, what it sends and answers](docs/packages/simcase/studio_3d.md#what-it-sends-and-answers).

## 한국어

- `simcase` Studio: **3D 경로가 요청 본문을 Studio의 1 MiB 상한 아래에서 받습니다.** `POST /api/model3d/display`, `section`, `check`, `selection`, `mesh/estimate`, `mesh`, `run`과 실행의 `cut`, `probe`는 크기와 종류에 상관없이 본문을 읽었고, 1,048,646바이트 본문이 그 모두에 닿았습니다. 이제 광학, 형상 실험실, 다중 물리 경로처럼 `application/json`만(아니면 415) 1,048,576바이트까지 받고, 더 큰 본문은 읽기 전에 413 "Studio request bodies are limited to 1048576 bytes."로 답합니다. 페이지와 테스트가 이들에 보내는 가장 큰 본문은 1,825바이트입니다. 본문을 읽지 않는 두 취소 경로는 그대로입니다. [3D 보기, 보내는 것과 응답](packages/simcase/studio_3d.md#보내는-것과-응답).
