# Changed

## English

- `galerkin`: `solve_transient_heat_3d` with `interval_iteration` keeps each trial's step beside the trial instead of in private slots read from outside its class. The accepted steps and every result are unchanged. A trial the callback built by hand (not one `attempt` returned) is now refused with the documented `ValueError` ("interval_iteration must return a trial of interval i") instead of an `AttributeError`.

## 한국어

- `galerkin`: `interval_iteration`을 쓰는 `solve_transient_heat_3d`는 각 시도의 걸음을 클래스 밖에서 읽는 비공개 슬롯 대신 시도 옆에 둡니다. 받아들인 걸음과 모든 결과는 그대로입니다. 콜백이 직접 만든 시도(`attempt`가 돌려준 것이 아닌 것)는 이제 `AttributeError` 대신 문서에 적힌 `ValueError`("interval_iteration must return a trial of interval i")로 거부됩니다.
