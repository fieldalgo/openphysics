# Fixed

## English

- `simcase`: **an optical job's status and result are sent with `Cache-Control: no-store`, as the thermal, multiphysics and 3D job answers are.** `GET /api/jobs/{job}` and `/api/jobs/{job}/result` for an optical job carried no Cache-Control, so a browser could keep a run's result after the run was gone. Every answer of the two routes says no-store now: the status, the result, and their *no such job* (404) and *job is running* (409) refusals.

## 한국어

- `simcase`: **광학 작업의 상태와 결과를 열·다중물리·3D 작업 답처럼 `Cache-Control: no-store`로 보냅니다.** 광학 작업의 `GET /api/jobs/{job}`와 `/api/jobs/{job}/result`에는 Cache-Control이 없어서, 실행이 사라진 뒤에도 브라우저가 그 결과를 간직할 수 있었습니다. 이제 두 경로의 모든 답이 no-store입니다. 상태, 결과, 그리고 *no such job*(404)와 *job is running*(409) 거부도 그렇습니다.
