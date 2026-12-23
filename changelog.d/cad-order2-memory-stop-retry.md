# Changed

## English

- `simcase` Studio: **an order 2 structural run whose factorization is stopped at the memory limit is solved once more without factoring** (CAD document version 16 sections 15.4 and 15.5). The factor guard can still be low on a shape never measured; the solve child's memory watchdog then stops the factorization. Instead of answering `CAD_RESULT_LIMIT` `memory`, the run (synchronous and job route alike) solves the structure again on the same mesh, with no new import or meshing, with the iteration alone (AMG where PyAMG loads), in the time that remains. The record's `solver` then adds `memory_stop` `{limit_mb, peak_mb, mechanism}` and `factorized` is false; Studio's record reader takes the key, and refuses it with `factorized` true or with an unknown mechanism. With less than 120 s of the run left, the memory refusal stands and says why. Order 1 runs and other studies are unchanged.

## 한국어

- `simcase` Studio: **분해가 메모리 한도에서 멈춘 2차 구조 실행은 분해 없이 한 번 더 풉니다**(CAD 문서 버전 16 15.4절, 15.5절). 잰 적 없는 모양에서는 분해 가드가 여전히 낮을 수 있고, 그러면 풀이 자식의 메모리 감시가 분해를 멈춥니다. 이제 실행은 `CAD_RESULT_LIMIT` `memory`로 답하는 대신(동기 실행과 작업 경로 모두) 같은 메시로, 가져오기나 메시를 다시 하지 않고, 반복만으로(PyAMG를 불러올 수 있으면 AMG) 남은 시간 안에 구조를 다시 풉니다. 기록의 `solver`에 `memory_stop` `{limit_mb, peak_mb, mechanism}`이 붙고 `factorized`는 false입니다. Studio의 기록 판독기가 이 키를 받으며, `factorized`가 true이거나 모르는 방법이면 거부합니다. 실행 시간이 120초보다 적게 남았으면 메모리 거부가 그대로 답이 되고 그 까닭을 말합니다. 1차 실행과 다른 스터디는 그대로입니다.
