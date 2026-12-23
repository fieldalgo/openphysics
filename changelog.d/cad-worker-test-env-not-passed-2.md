# Changed

## English

- Studio: **the server also keeps the worker's two older test-only variables from it.** `worker_env` now leaves out `OPENPHYSICS_CAD_DEFEATURE_TEST_CALLS` (a defeature's removal stopped after that many kernel calls) and `OPENPHYSICS_CAD_FORCE_GROUP_FAILURE` (the grouped contact route made to fail), as it does the sampling limit. The defeature test that sets the first now runs the worker directly; its expectations are unchanged.

## 한국어

- Studio: **서버가 작업기의 옛 시험 전용 변수 두 개도 작업기에 넘기지 않습니다.** `worker_env`가 표본 한도처럼 `OPENPHYSICS_CAD_DEFEATURE_TEST_CALLS`(그만큼 커널을 부른 뒤 defeature 제거를 멈춤)와 `OPENPHYSICS_CAD_FORCE_GROUP_FAILURE`(묶음 접촉 길을 실패시킴)도 뺍니다. 앞의 변수를 쓰는 defeature 시험은 이제 작업기를 직접 부르고, 기대값은 그대로입니다.
