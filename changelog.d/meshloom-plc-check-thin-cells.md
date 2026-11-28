# Changed

## English

- meshloom: **the PLC check covers a thin piece of a facet or segment that lies along a row of grid cells by that row**, instead of halving it down to cell size. On the synthetic fan input at 3e5 faces the check's facet step falls from 21 to 7 s (one profiled run). The cells are only candidates for exact tests, so verdicts, reported witnesses and meshes are unchanged.

## 한국어

- meshloom: **PLC 검사는 facet이나 선분의 가는 조각이 격자 칸 한 줄을 따라 놓이면 그 줄로 덮습니다.** 그동안은 조각을 칸 크기까지 반씩 나눴습니다. 면 3e5개 합성 fan 입력에서 검사의 facet 단계가 21 s에서 7 s로 줄었습니다(프로파일 한 번). 칸은 정확 판정의 후보일 뿐이어서 판정, 보고하는 증인, 메시는 같습니다.
