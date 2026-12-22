# Changed

## English

- Studio: **a solid the kernel's check fails shows its volume and area as uncertain.** A listed solid that the worker marks `measure_reliable: false` (contract version 16 section 4.5), such as an IGES box with a vertex 0.01 mm off its edges, shows "uncertain (needs repair)" in place of its volume and area, with a note; its status is "Needs repair (measure uncertain)", and the summary line counts it under that name, never as repaired on import. Studio uses neither value, not even to match the solids of a replaced file.

## 한국어

- Studio: **커널 검사를 통과하지 못한 솔리드는 부피와 넓이를 불확실로 보입니다.** 작업기가 `measure_reliable: false`로 표시한 솔리드(계약 버전 16 4.5절)는, 예를 들어 꼭짓점 하나가 모서리에서 0.01 mm 벗어난 IGES 상자처럼, 부피와 넓이 자리에 "불확실(수리 필요)"을 보이고 알림을 붙입니다. 상태는 "수리 필요(측정 불확실)"이고, 요약 줄도 그 이름으로만 세며 가져올 때 복구된 것으로 세지 않습니다. Studio는 이 값을 어디에도 쓰지 않으며, 바꾼 파일의 솔리드를 맞출 때도 쓰지 않습니다.
