# Added

## English

- Studio CAD: **study runs as jobs.** `POST /api/model3d/cad/runs` starts a run (with `study`, a transient heat, electric or Joule study; without it, the steady heat run of version 6) after answering the refusals that need no mesh; `GET /api/model3d/cad/runs/<run>` reports its phase, the interval reached in a transient solve, the elapsed time and an estimate of the rest, then its record or refusal; `POST .../cancel` ends the solve at once and keeps nothing (`CAD_RUN_CANCELLED`). A run over 15 minutes ends with `CAD_RUN_TIMEOUT`. The steady heat route reads a version 10 document's thermal conditions and ignores its studies and electric conditions.

## 한국어

- Studio CAD: **스터디 실행을 작업으로 돌립니다.** `POST /api/model3d/cad/runs`는 메시가 필요 없는 거부부터 답한 뒤 실행을 시작합니다(`study`가 있으면 과도 열·전기·줄 발열 스터디, 없으면 버전 6의 정상 열해석). `GET /api/model3d/cad/runs/<run>`은 단계, 과도 풀이에서 도달한 구간, 지난 시간, 남은 시간 추정을 알리고, 끝나면 기록이나 거부를 줍니다. `POST .../cancel`은 풀이를 바로 끝내고 아무것도 남기지 않습니다(`CAD_RUN_CANCELLED`). 15분을 넘는 실행은 `CAD_RUN_TIMEOUT`으로 끝납니다. 정상 열해석 경로는 버전 10 문서의 열 조건만 읽고 스터디와 전기 조건은 무시합니다.
