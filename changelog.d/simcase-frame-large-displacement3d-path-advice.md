# Changed

## English

- simcase docs: **how to check a large-displacement frame path.** The advice to halve `maximum` and trust what agrees is replaced: two step sizes that agree are not proof. Check the end state (`W-PATH-END-UNSTABLE`, `end_state`), compare with load control below the first limit point and with a fine `maximum`; worked on the shallow arch with 12 kN at the crown, whose default path ends on an unstable state that the 5 mm path does not reach. [Large-displacement frames](docs/packages/simcase/frame_large_displacement3d.md).

## 한국어

- simcase 문서: **대변위 골조 경로를 확인하는 법.** `maximum`을 절반으로 하여 맞는 것을 믿으라는 조언을 바꿉니다: 두 단계 크기가 맞는다고 증명이 되지는 않습니다. 끝 상태(`W-PATH-END-UNSTABLE`, `end_state`)를 보고, 첫 극한점 아래의 하중 제어와 작은 `maximum`과 비교하십시오. 정점에 12 kN을 받는 얕은 아치로 풀었으며, 그 기본 경로는 5 mm 경로가 이르지 않는 불안정한 상태에서 끝납니다. [대변위 골조](packages/simcase/frame_large_displacement3d.md).
