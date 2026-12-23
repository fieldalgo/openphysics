# Changed

## English

- `simcase`: the shipped `phase_field_edge_crack` example runs without a resolution warning. It meshes the whole
  plate at 0.04 mm (longest edge 0.45 l) with l = 0.1 mm instead of 0.06 mm, so the damage band is resolved
  wherever the crack runs: 4,096 triangles, about 10 s on one thread. The crack still stays put at load factors
  0.4 and 0.8 and runs through the ligament at 1.6 (top reaction 162, 304 and then 6.8 kN/m). The registered
  document checks keep their own document at l = 0.06 mm.
  [Phase-field fracture documents](docs/packages/simcase/mechanics_phase_field_fracture2d.md).

## 한국어

- `simcase`: 함께 배포되는 `phase_field_edge_crack` 예제가 해상도 경고 없이 돕니다. l을 0.06 mm 대신 0.1 mm로 하고 판 전체를
  0.04 mm(가장 긴 변 0.45 l)로 메시해, 균열이 어디로 달려도 손상 띠가 해상됩니다. 삼각형 4,096개, 한 스레드 약 10초입니다.
  균열은 여전히 하중계수 0.4와 0.8에서 멈춰 있고 1.6에서 리가먼트를 가로질러 달립니다(위쪽 반력 162, 304, 그다음 6.8 kN/m).
  등록한 문서 검사는 l = 0.06 mm의 자기 문서를 그대로 씁니다.
  [상장 파괴 문서](packages/simcase/mechanics_phase_field_fracture2d.md).
