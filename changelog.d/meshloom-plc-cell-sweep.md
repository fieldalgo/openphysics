# Changed

## English

- meshloom: **the PLC check pairs the items of one grid cell by a sweep along x** instead of trying every pair. A fan's cells hold hundreds of items, and the pair loop made 1.35e9 candidate calls on the synthetic fan input at 3e5 faces. With the sweep, the check falls from 21.3 to 15.4 s in one profiled run. The pairs tested are the same, so verdicts, witnesses, counters and meshes are unchanged.

## 한국어

- meshloom: **PLC 검사는 격자 칸 하나의 항목들을 x 방향 sweep으로 짝짓습니다.** 그동안은 모든 짝을 시도했습니다. fan의 칸에는 항목이 수백 개 있어서, 면 3e5개 합성 fan 입력에서 짝 루프가 후보 호출을 13.5억 번 했습니다. sweep으로 바꾼 뒤 검사가 21.3 s에서 15.4 s로 줄었습니다(프로파일 한 번). 시험하는 짝이 같으므로 판정, 증인, 카운터, 메시도 같습니다.
