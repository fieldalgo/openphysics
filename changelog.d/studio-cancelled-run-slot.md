# Fixed

## English

- Studio: **a run started right after another was cancelled is no longer refused.** A run cancelled just before its mesh or its solve began could still take the server's one place for a computation. The next run was then refused with "A 3D computation is running" until the cancelled one had ended its step. A cancelled run now never takes that place.

## 한국어

- Studio: **실행을 취소한 직후에 시작한 실행이 더는 거절되지 않습니다.** 메시나 풀이가 시작되기 직전에 취소한 실행이, 서버에 하나뿐인 계산 자리를 뒤늦게 차지할 수 있었습니다. 그러면 취소한 실행이 그 단계를 끝낼 때까지 다음 실행이 "A 3D computation is running"으로 거절됐습니다. 이제 취소한 실행은 그 자리를 차지하지 않습니다.
