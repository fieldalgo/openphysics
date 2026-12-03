# Fixed

## English

- `simcase`: **an exception that no Studio route handles gets Studio's own JSON 500, inside the security headers, and a short log record.** It used to reach the outermost handler, which answered a plain-text "Internal Server Error" without the Content-Security-Policy, nosniff or no-store headers and logged the whole traceback. One RecursionError made a 220 kB log entry. Now the reply is `{"detail": "Studio failed unexpectedly; the details are in the server log", "code": "unexpected"}` with those headers. The log has one ERROR record: the method, the route's path pattern and the exception's type (not its text, which can carry a path or document text), followed by the innermost 20 frames. Routes that handle their own failures answer as before. [Documentation](docs/security.md#browser-studio).

## 한국어

- `simcase`: **Studio의 어떤 경로도 처리하지 못한 예외는 보안 헤더를 갖춘 Studio 자신의 JSON 500과 짧은 로그 기록을 받습니다.** 전에는 가장 바깥 처리기까지 가서, Content-Security-Policy, nosniff, no-store 헤더 없이 평문 "Internal Server Error"로 답하고 traceback 전체를 로그에 썼습니다. RecursionError 하나가 220 kB의 로그를 남겼습니다. 이제 응답은 그 헤더와 함께 `{"detail": "Studio failed unexpectedly; the details are in the server log", "code": "unexpected"}`입니다. 로그는 ERROR 기록 하나로, 메서드, 경로의 경로 패턴, 예외의 종류(경로나 문서 글자를 담을 수 있는 문구는 아님)와 가장 안쪽 20개 프레임입니다. 자기 실패를 스스로 처리하는 경로는 예전처럼 답합니다. [문서](security.md#브라우저-studio).
