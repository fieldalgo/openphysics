# 보안

[English](../../../security.md) | **한국어**

의심되는 취약점은 GitHub의
[비공개 취약점 신고](https://github.com/fieldalgo/openphysics/security/advisories/new)를
사용하세요. 공개 이슈에 공격 상세, 인증정보나 기밀 모델을 넣지 마세요.
영향받는 커밋·패키지 버전, 운영체제, 재현 절차, 예상 영향과 민감정보를 제거한
최소 예제를 포함하세요.

OpenPhysics는 개발 중입니다. 보안 수정은 `main`에서 진행하며 과거 패키지
버전의 지원 기간을 보장하지 않습니다. 수치 검증은
[문서 색인](index.md)에, 시험하는 플랫폼은 [개발 안내](development.md)에 설명합니다.

## 브라우저 Studio

`simcase-studio`는 로컬 도구입니다. 기본적으로 loopback(`127.0.0.1`)에 바인딩하고,
계정과 암호화가 없으며 다중 사용자 서비스가 아닙니다. 신뢰할 수 없는 네트워크에
노출하지 마세요. loopback이 아닌 `--host`를 주면 경고를 출력합니다.

같은 브라우저에 열린 다른 웹 페이지도 로컬 서버에 접근을 시도할 수 있습니다.
서버는 어떤 경로도 실행하기 전에 이런 요청을 거부합니다.

- **Host 검사(DNS 재바인딩).** `Host` 헤더가 `127.0.0.1`, `localhost`, `::1`,
  명시한 `--host`, 또는 연결이 들어온 주소 그 자체이고 포트가 서버가 듣는 포트일 때만
  응답합니다. 그 밖에는 403입니다(형식이 잘못된 `Host`는 400). Studio는 `http://127.0.0.1:<port>`나
  `http://localhost:<port>`로 여세요.
- **Origin 검사(교차 사이트 요청).** GET, HEAD, OPTIONS가 아닌 요청(POST 등)의
  `Origin`이 Studio 페이지 자신의 origin이 아니면 403입니다. `Origin`이 없을 때도
  다른 origin의 `Referer`나 `Sec-Fetch-Site: cross-site`/`same-site`면 403입니다.
  이 헤더가 하나도 없는 요청(`curl`, Python 클라이언트 등)은 전과 같이 처리합니다.
  `Origin`과 `Sec-Fetch-Site`를 보내지 않고 `Referer`도 숨기는 오래된 브라우저도
  마찬가지입니다. 최신 브라우저는 모든 POST에 `Origin`을 보냅니다.
- **요청 본문.** 광학 경로(`/api/validate`, `/api/mesh`, `/api/run`,
  `/api/materials/preview`)는 `Content-Type: application/json`만 받고(아니면 415,
  본문을 되돌려 보내지 않음) 크기는 최대 1 MiB입니다(넘으면 413). 열전도 경로는
  자체 한도를 그대로 씁니다.
- **형상 크기.** 버전 1 구성 요소의 계산 비용은 피처 수의 대략 제곱이고, 피처가 겹치면
  더 큽니다. 그래서 Studio는 본문을 `{"doc": ...}` envelope로 읽는 모든 경로에서 2D와
  축대칭 구성 요소의 피처를 최대 64개까지 받습니다. 개수는 매개변수를 계산하거나 피처를
  떨어뜨리기 전의 `features` 목록 길이 그대로입니다. 더 큰 구성 요소는 형상을 계산하기
  전에 `geometry.components.xs.features`에서 *component 'xs': 65 features; Studio takes
  at most 64 per component.*로 거부하며, 문서, 메시, 실행, 다중물리, 형상 실험실, 3D 모델
  경로는 `E-DOMAIN` 진단과 함께 400으로 답합니다.
  - 열전도, 과도 열전도, Joule 경로는 자기 영역 한도인 도형 64개(`geometry_limit_exceeded`,
    413)를 먼저 확인합니다.
  - 이 수는 측정 전에 정한 규칙에서 나왔습니다. 256개 구성 요소의 동기 확인이 60초를 넘으면
    128, 다시 넘으면 64입니다. 2026-12-03 측정(Intel Xeon 2.10 GHz, vCPU 4개, 요청마다 한
    프로세스): 겹친 원은 `/api/multiphysics/validate`에서 256개 524초, 128개 123초였고, 64개에서
    가장 느린 확인은 28초(겹친 원; 교차 막대 2.7초, 떨어진 정사각형 0.3초), 겹친 원 64개의 메시
    미리보기는 46초였습니다.
  - 한도 아래에서도 겹친 곡선 피처가 많은 구성 요소는 확인에 수십 초가 걸릴 수 있습니다.
  - 평면 형상 블록(`version` 없음)은 같은 방식으로 센 도형을 최대 256개까지 받습니다.
    더 많으면 `geometry.shapes`에서 *257 shapes in a flat geometry block; Studio takes at most
    256.*로, `E-DOMAIN`과 함께 400으로 거부합니다. 평면 블록을 풀 때는 각 도형에서 뒤의 모든
    도형을 빼므로 비용이 개수의 제곱으로 늘어납니다. 측정 전에 정한 규칙(문서 경로와 메시 경로가
    각각 10초 안에 답한, 64부터의 가장 큰 2의 거듭제곱)으로, 떨어진 작은 정사각형의 메시는
    256개 3.2초, 512개 12.2초, 1024개 35초, 2048개 148초, 4096개 600초 넘게 걸렸습니다.
  - 이것은 Studio의 한도이며 Python과 명령줄은 더 많이 받습니다.
- **광학 작업.** 광학 작업은 동시에 최대 4개까지 실행합니다(넘으면 429). 끝난 광학
  작업은 최근 16개만 남기고 더 오래된 것은 메모리에서 지웁니다(지운 작업은 404로
  답하며, workspace의 Resume 버튼도 마찬가지입니다). 실패한 작업은 오류
  메시지만 알려 주고 traceback은 서버 로그에만 남깁니다.
- **오류 응답.** 사용자에게 쓴 거절(문서·형상·메시 한도·모드 탐색 거절, meshine의
  `MeshingError`나 `MeshInputError`, 열전도 경로의 코드가 있는 거절)은 메시지를 그대로 둡니다. 그 밖의 광학·열전도 요청, 작업, view 실패는
  상태와 코드를 그대로 두고 고정 메시지 "Studio failed unexpectedly; the details are in
  the server log"로 응답합니다. 예외의 종류, 문구, traceback은 서버 로그(logger
  `simcase.studio`)에만 남습니다.
  어느 경로에서든 경로가 처리하지 못한 예외는 같은 메시지, 코드 `unexpected`,
  `Cache-Control: no-store`, 아래의 헤더와 함께 500을 받습니다. 로그 기록은 메서드,
  경로의 경로 패턴, 예외의 종류(문구는 아님)를 담은 한 줄과 traceback의 가장 안쪽
  20개 프레임입니다.
- **파일.** workspace는 세션, 프로젝트, 3D 모델 파일을 브라우저에서 읽습니다. 읽는 쪽이
  파일의 키를 새 객체로 옮길 때 그 객체에는 프로토타입이 없으므로, 이름이 `__proto__`인 키도
  보통 키로 남습니다. 다른 키처럼 확인하고 파일을 다시 저장할 때 그대로 쓰며, 파일이 읽는 쪽이
  만드는 객체의 프로토타입을 정할 수 없습니다.
- **페이지.** 서버 경로의 응답과 거부 응답 모두에 Content-Security-Policy를 붙입니다. 스크립트는 서버 자신과
  고전 편집기의 해시된 인라인 스크립트 하나만 허용하고, 플러그인과 프레임 삽입은
  막으며(`frame-ancestors 'none'`, `X-Frame-Options: DENY`), 네트워크 요청은 같은
  origin으로만 보냅니다. 인라인 스타일은 계속 허용합니다(`style-src 'unsafe-inline'`).
  고전 편집기는 문서의 글자(이름, 재료, 매개변수)를 글자로만 쓰므로 조작한 모델
  파일이 마크업을 끼워 넣을 수 없습니다. CDN에서 Swagger UI를 읽던 대화형 API
  페이지 `/docs`, `/redoc`과 OpenAPI 스키마 `/openapi.json`은 껐습니다. 유일한 제3자 스크립트인 three.js도 서버 자신에서
  보내며, SHA-256을 기록한 수정 없는 파일입니다([브라우저로 보내는 파일](third-party.md#브라우저로-보내는-파일)).

이 검사는 FastAPI 버전이나 브라우저의 Local Network Access 규칙에 기대지 않습니다.
공유 네트워크나 신뢰할 수 없는 네트워크에서 Studio를 안전하게 만들지는 않습니다.
포트에 닿는 누구나 작업을 실행할 수 있습니다.
