# Added

## English

- Studio CAD: **each curved face of a part's boundary description records its boundary sag, `boundary_sag_mm`**, the largest distance of a sampled segment on a curved edge of the face from that curve. `deviation_mm` keeps its meaning, the distance from the surface. The acceptance case T3, a steep cone neck, now runs: its cap-area bound takes the larger of the two, as do T4's and T5's; no other bound and none of Studio's checks change. [CAD document version 9](docs/packages/simcase/cad_document_v9.md).

## 한국어

- Studio CAD: **부품 경계 기술의 곡면마다 경계 처짐 `boundary_sag_mm`을 적습니다.** 면의 곡선 모서리 위 표본 선분이 그 곡선에서 떨어진 가장 큰 거리입니다. `deviation_mm`은 곡면에서 잰 거리 그대로입니다. 가파른 원뿔 목인 인수 사례 T3이 이제 돕니다. T3의 덮개 넓이 한계는 두 값 중 큰 값을 쓰고, T4와 T5도 같습니다. 다른 한계와 Studio의 검사는 바뀌지 않습니다. [CAD 문서 버전 9](packages/simcase/cad_document_v9.md).
