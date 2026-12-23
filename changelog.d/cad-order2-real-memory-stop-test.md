# Changed

## English

- Tests: a real memory stop of an order 2 factorization on Linux. Under a 1,000 MB limit, with only the factor guard told to answer "fits", the solve child's watchdog stops the factorization of an 87,138-unknown bimetal cantilever (measured: stopped at 951 MB) and the run solves it again with AMG (449 iterations, 684 MB peak, 59 s in all), recording `solver.memory_stop`.

## 한국어

- 시험: Linux에서 2차 분해의 실제 메모리 멈춤. 1,000 MB 한도에서 분해 가드만 «들어간다»고 답하게 하면, 미지수 87,138개인 바이메탈 외팔보의 분해를 풀이 자식의 감시가 멈추고(측정: 951 MB에서 멈춤) 실행은 AMG로 다시 풀어(반복 449회, 최고 684 MB, 전체 59초) `solver.memory_stop`을 기록합니다.
