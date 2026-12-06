# Changed

## English

- meshloom: **the exact insphere test keeps its fixed-size expansions in a per-thread scratch area** made once, instead of zeroing about 190 KB of stack arrays on every call. The arithmetic, the capacity checks and the signs are unchanged.

## 한국어

- meshloom: **정확한 insphere 판정이 고정 크기 expansion을 스레드마다 한 번 만든 작업 영역에 둡니다.** 그동안은 호출마다 약 190 KB의 stack 배열을 0으로 채웠습니다. 산술, 용량 검사, 부호는 같습니다.
