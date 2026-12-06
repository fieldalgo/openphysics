# Changed

## English

- meshloom: **the PLC check sorts its grid registrations as packed 64-bit keys** (dense cell number and item) where both fit 32 bits, instead of 16-byte pairs: the same order at half the data. Otherwise the pairs are sorted as before. Results are unchanged.

## 한국어

- meshloom: **PLC 검사가 격자 등록을 64비트 키 하나로 묶어 정렬합니다.** 촘촘히 다시 매긴 칸 번호와 항목이 각각 32비트에 들어갈 때 그렇게 하며, 16바이트 쌍 대신이라 순서는 같고 데이터는 절반입니다. 들어가지 않으면 전처럼 쌍을 정렬합니다. 결과는 같습니다.
