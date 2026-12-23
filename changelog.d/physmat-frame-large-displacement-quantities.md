# Added

## English

- `physmat`: **the results of large-displacement frames.** The registry gains `end_force` and `end_moment` (the forces and moments a node applies to a member end, in the member's corotational axes; vectors, place `result`) and `critical_point_load_factor` (the load factor of a limit point or bifurcation on a load path; place `result`). Three warnings join the closed list of diagnostic codes (127): `W-LOAD-ABOVE-LIMIT`, `W-PATH-JUMP` and `W-YIELD-EXCEEDED`; `E-PATH-STOPPED` now names both kinds that raise it.

## 한국어

- `physmat`: **대변위 골조의 결과.** 레지스트리에 `end_force`와 `end_moment`(절점이 부재 끝에 가하는 힘과 모멘트, 부재의 공회전 축 기준; 벡터, 자리 `result`), `critical_point_load_factor`(하중 경로의 극한점이나 분기점의 하중 계수; 자리 `result`)가 더해집니다. 닫힌 진단 코드 목록(127개)에 경고 셋 `W-LOAD-ABOVE-LIMIT`, `W-PATH-JUMP`, `W-YIELD-EXCEEDED`가 더해지고, `E-PATH-STOPPED`는 이 코드를 내는 두 종류를 모두 이름으로 말합니다.
