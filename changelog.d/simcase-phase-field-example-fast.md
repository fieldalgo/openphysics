# Changed

## English

- `simcase`: the shipped `phase_field_edge_crack` example runs in about 35 s on one thread instead of about 6
  minutes, still without a warning. The plate is half as high (1 × 1 mm, top pulled 2.5 µm at factor 1), the mesh
  is graded from 0.02 mm (l/5) instead of 0.01 mm along the crack path, every triangle stays below l/2, and ten
  load factors run from 0.4 to 2.4. It shows the peak (534 kN/m at 2.0), the run (2.2 and 2.3) and the broken
  ligament (2.4). Old → new: triangles 7,534 → 3,280; top reaction 176, 332, 447, 465, 471 kN/m at 0.4 to 1.4,
  240 at 1.5 and 1.8 at 1.6 → 163, 309, 426, 504, 526, 534 kN/m at 0.4 to 2.0, 530 at 2.1, 473 at 2.2, 288 at 2.3
  and 6.8 at 2.4; peak 471 at 1.4 → 534 at 2.0; l = 0.06 mm at 0.8: 355 → 333 kN/m; a uniform 0.04 mm mesh at
  0.8: 327 against 332 → 306 against 309 kN/m (1.3 → 0.9 % low); initial crack energy 1.27 → 1.37 Gc a. The
  strict-mode test of the example takes 35 s and stays on the slow list (over 30 s). The registered checks keep their 1 × 2 mm
  plate. [Phase-field fracture documents](docs/packages/simcase/mechanics_phase_field_fracture2d.md).

## 한국어

- `simcase`: 함께 배포되는 `phase_field_edge_crack` 예제가 한 스레드에서 약 6분 대신 약 35초에 돌며, 여전히 경고가 없습니다. 판
  높이를 절반으로 줄이고(1 × 1 mm, 하중계수 1에서 위쪽을 2.5 µm 당김), 균열 경로를 따라 0.01 mm 대신 0.02 mm(l/5)부터 메시를
  키우며, 모든 삼각형을 l/2 아래로 두고, 하중계수 열 개로 0.4에서 2.4까지 갑니다. 최고점(2.0에서 534 kN/m), 균열 진행(2.2와
  2.3), 끊어진 리가먼트(2.4)를 보여 줍니다. 옛 값 → 새 값: 삼각형 7,534 → 3,280개; 위쪽 반력 0.4–1.4에서 176, 332, 447, 465,
  471 kN/m, 1.5에서 240, 1.6에서 1.8 → 0.4–2.0에서 163, 309, 426, 504, 526, 534 kN/m, 2.1에서 530, 2.2에서 473, 2.3에서 288,
  2.4에서 6.8; 최고점 1.4에서 471 → 2.0에서 534; l = 0.06 mm, 0.8에서 355 → 333 kN/m; 고른 0.04 mm 메시, 0.8에서 327 대 332 →
  306 대 309 kN/m(1.3 → 0.9 % 낮음); 초기 균열 에너지 Gc a의 1.27 → 1.37배. 예제의 엄격 모드 시험은 35 s 걸려
  느린 목록에 남습니다(30 s 초과). 등록한 검사는 자기의 1 × 2 mm 판을 그대로 씁니다.
  [상장 파괴 문서](packages/simcase/mechanics_phase_field_fracture2d.md).
