# Changed

## English

- Studio: **the server never passes the worker's test-only sampling limit to the worker.** `worker_env` leaves `OPENPHYSICS_CAD_TEST_SAMPLING_LIMIT_S` out, so a server whose environment happens to hold it gives the same answers as any other. Tests that need it run the worker directly.

## 한국어

- Studio: **서버는 작업기의 시험 전용 표본 한도를 작업기에 넘기지 않습니다.** `worker_env`가 `OPENPHYSICS_CAD_TEST_SAMPLING_LIMIT_S`를 빼므로, 서버 환경에 우연히 이 값이 있어도 답은 다른 서버와 같습니다. 이 값이 필요한 시험은 작업기를 직접 부릅니다.
