# Changed

## English

- `simcase`: **The CAD version 14 contract states the memory backstops as built.** On Linux the address-space limit adds the address space reserved but not yet resident when the cap applies; on Windows the provisional commit limit is three times the limit plus 64 MB plus 512 MB; on macOS, which has no backstop, a failed allocation without the watchdog firing is the generic failure.

## 한국어

- `simcase`: **CAD 버전 14 계약이 메모리 뒷받침을 만든 그대로 적습니다.** Linux의 주소 공간 한도는 상한을 걸 때 예약했으나 아직 상주하지 않은 주소 공간을 더합니다. Windows의 잠정 커밋 한도는 한도의 세 배 더하기 64 MB 더하기 512 MB입니다. 뒷받침이 없는 macOS에서 감시가 작동하지 않은 채 실패한 할당은 일반 실패입니다.
