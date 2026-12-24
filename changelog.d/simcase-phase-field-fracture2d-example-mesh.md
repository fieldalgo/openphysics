# Changed

## English

- `simcase`: the shipped `phase_field_edge_crack` example runs without a resolution warning. It takes
  l = 0.1 mm instead of 0.06 mm and no triangle longer than 0.45 l, so the damage band is resolved wherever the
  crack runs: 7,534 triangles, about 6 minutes on one thread. The crack stays put up to load factor 1.4 (top
  reaction 471 kN/m) and is through the ligament at 1.6 (1.8 kN/m). The registered
  document checks keep their own document at l = 0.06 mm.
  [Phase-field fracture documents](docs/packages/simcase/mechanics_phase_field_fracture2d.md).

## 한국어

- `simcase`: 함께 배포되는 `phase_field_edge_crack` 예제가 해상도 경고 없이 돕니다. l을 0.06 mm 대신 0.1 mm로 하고 0.45 l보다 긴
  삼각형을 두지 않아, 균열이 어디로 달려도 손상 띠가 해상됩니다. 삼각형 7,534개, 한 스레드 약 6분입니다. 균열은 하중계수 1.4까지
  멈춰 있고(위쪽 반력 471 kN/m) 1.6에서 리가먼트를 다 지납니다(1.8 kN/m).
  등록한 문서 검사는 l = 0.06 mm의 자기 문서를 그대로 씁니다.
  [상장 파괴 문서](packages/simcase/mechanics_phase_field_fracture2d.md).
