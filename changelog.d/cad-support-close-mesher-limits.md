# Changed

## English

- Docs: **the CAD support page records the mesher's size floor and seed 33 as fixed, and EC3's margin as measured.** The size floor stays as a safeguard that no measured input reaches; meshloom's protecting balls end the two cascades that reached it. The prism set of seed 33 meshes in 5.4 s with the bound of 0.2 on points clear of unsplit subfacets. EC3's order is 1.801 against its gate of 1.8; with all sizes scaled by 0.99 to 1.01 it ranges from 1.768 to 2.521 and falls below 1.8 in three of nine runs, and the gate is unchanged. [CAD support](docs/packages/simcase/cad_support.md).

## 한국어

- 문서: **CAD 지원 페이지가 메셔의 크기 하한과 seed 33을 고친 것으로, EC3 여유를 측정한 값으로 적습니다.** 크기 하한은 측정한 입력 중 닿는 것이 없는 안전망으로 남고, 하한에 닿던 두 폭주는 meshloom의 보호 공이 끝냅니다. seed 33의 프리즘 묶음은 나누지 않는 subfacet을 비켜 놓는 점의 상한 0.2로 5.4초에 메시됩니다. EC3 차수는 문 1.8에 대해 1.801이고, 모든 크기를 0.99부터 1.01까지 곱하면 1.768에서 2.521 사이를 오가며 9번 중 3번 1.8 아래입니다. gate는 그대로입니다. [CAD 지원](packages/simcase/cad_support.md).
