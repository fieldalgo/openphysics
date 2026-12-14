# Fixed

## English

- Studio CAD: when the CAD worker prepares a PLC, it now finds the face under each face piece's interior point with one kernel query per body instead of one per face. It also reuses the outward normal it computed at that point. The plate of 16 holes patterned 25 times (F = 400) builds its PLC in about 9.6 s instead of 16.4 s; on a slower CI runner it had passed the worker's 20 s limit. The PLC is the same byte for byte.

## 한국어

- Studio CAD: CAD 작업기가 PLC를 준비할 때, 면 조각 내부 점 아래의 면을 면마다 커널에 묻지 않고 바디마다 한 번에 찾습니다. 그 점에서 이미 구한 바깥 법선도 다시 씁니다. 구멍 16개를 25번 패턴한 판(F = 400)의 PLC가 16.4 s 대신 약 9.6 s에 만들어집니다. 느린 CI 실행기에서는 작업기 시간 한도 20 s를 넘던 모형입니다. PLC는 바이트까지 같습니다.
