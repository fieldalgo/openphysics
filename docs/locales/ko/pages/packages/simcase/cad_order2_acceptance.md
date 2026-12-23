# CAD 2차 요소 수용 기준(사전 등록)

[English](../../../../../packages/simcase/cad_order2_acceptance.md) | **한국어**

[CAD 문서 버전 16](cad_document_v16.md) · [검증](../../validation/index.md)

## 상태와 범위

이 페이지는 CAD 경로의 2차 요소(`element_order` 2, 버전 16 15절) 사례를 정합니다. 2026-12-22에
`claude/cad8-prep-grammar` `9eb6d7d8b`에 대해, 구현보다 먼저 등록했습니다.

모음은 [`tests/simcase/cad_order2_cases.json`](../../../../../../tests/simcase/cad_order2_cases.json)이고 사례는 EO1–EO11의
11개입니다. 6b단계 구조 모음([`cad_structure_cases.json`](../../../../../../tests/simcase/cad_structure_cases.json))의 형상, 닫힌 꼴,
등록된 1차 오차와 2차 극한 위에 섭니다. [`test_cad_order2_corpus.py`](../../../../../../tests/simcase/test_cad_order2_corpus.py)가
구현 없이 모든 상한을 사례가 밝힌 규칙대로 6b의 수에서 다시 계산하고 닫힌 꼴을 확인합니다.

## 상한과 그 이유

- **정확(EO1, EO2, EO3, EO7):** 선형 변위장과 균일한 온도는 P2 공간에 들어가므로 6b의 1e-9가 변 절점까지 성립합니다.
- **휨(EO4, EO5):** 엔진이 자기 휨 사례에 등록한 규칙(`mechanics_thermoelastic3d.md` TQ2·TQ3의 e(P2) ≤ e(P1)/5, 띠는 TQ8의
  절반)을 같은 메시에서 6b가 등록한 1차 오차에 적용합니다. 목표는 6b의 2차 극한이고 불확도는 상대 4.3e-4와 1.3e-3으로 모든
  상한보다 작습니다. 2차 오차가 그 불확도보다 작아질 수 있어 감소는 요구하지 않습니다.
- **곡면(EO6):** 15.2절은 변을 곧게 두므로 다각형 안쪽 면의 O(h²) 오차가 남습니다. 상한은 1차 실행의 등록 오차이고, 차수 ≥ 1.5,
  가장 고운 메시는 EL5의 상한입니다. 다섯 배 이득은 기대하지 않습니다.
- 어떤 상한도 2차 실행에서 정하지 않았고, 실행 뒤에 바꾸지 않습니다.

## 사례

| 사례 | 상태 | 제목 | 바탕 | 기대 |
|---|---|---|---|---|
| EO1 | 등록 | 2차의 인장 막대: 1차처럼 모든 절점이 정확 | EL1 | EL1의 모든 기대(1e-9), 끝면 평균 0.02 mm, 변 절점도 막대 장, `mesh.element_order` 2와 `quadratic_nodes` = 메시의 변 수, 일의 항등식 |
| EO2 | 등록 | 2차의 패치 시험: 전단과 오프셋이 있는 선형 장이 정확 | EL2 | EL2의 모든 기대, 변 절점 포함 |
| EO3 | 등록 | 2차의 가열 막대: 자유 팽창과 붙잡힌 막대가 정확 | TE1, TE2 | TE1·TE2의 모든 기대, 모든 절점 온도가 고정값 |
| EO4 | 등록 | 2차의 외팔보: 모든 메시에서 1차 오차의 5분의 1 안 | EL3 | 목표 6b의 2차 극한 −0.20019 mm, 2차 오차 ≤ EL3의 1차 오차 / 5 = 0.0407, 0.0164, 0.00473(h 4, 2, 1), 감소는 요구하지 않음 |
| EO5 | 등록 | 2차의 두 재료 띠: 모든 메시에서 1차 오차의 절반 안 | TE4 | 목표 6b의 극한 −0.69214 mm, 2차 오차 ≤ TE4의 1차 오차 / 2 = 0.157, 0.0510, 0.0132(h 2, 1, 0.5) |
| EO6 | 등록 | 2차의 Lamé: 곧은 변이라 다각형 형상의 h² 오차가 남음 | EL5 | 목표 0.0145 mm, 2차 오차 ≤ EL5의 1차 오차(0.0236, 0.0060, 0.0015), 차수 ≥ 1.5, 가장 고운 메시 ≤ 0.003012 |
| EO7 | 등록 | 2차에서 접합 접촉 하나와 분리 접촉 하나: 당긴 쌍은 정확, 분리된 블록은 정지 | new (stacked_bond's material) | B 끝면 평균 F·40 mm/(E w t) = 0.04 mm(1e-9), C 변위 0, ~A|B 접합(공유 절점), ~B|C 분리(각자 절점), 반력 −F와 0 |
| EO8 | 등록(2026-12-23 고침) | 1차를 적거나 생략: 기록이 비트까지 같음 | EL1, TE4, EL5 | EL1·TE4·EL5에서 키 생략과 1 기록의 fields·values·mesh·key가 비트까지 같음, 요약만 키를 되돌림. 예외(사용자 결정 2026-12-23): 접합으로 표면이 갈라진 기록(`analysis_adapter` 3)에서는 `surface`와 `analysis_adapter`가 달라도 됨; 접합 테두리 밖의 표면 정점은 값이 비트까지 같아야 함. |
| EO9 | 등록 | 키의 읽기 거부 | EL1 | 0·3은 `CAD_RANGE`, 1.5·"2"·true는 `CAD_SCHEMA`, 열 스터디·버전 15·순서 틀림은 `CAD_SCHEMA`, 경로 `/studies/<i>/element_order` |
| EO10 | 등록 | CAD_ELEMENT_ORDER: heat_study, tables, meshes와 먼저 해당하는 이유 | TE4, the 7b and 7d studies | 각 이유의 `CAD_ELEMENT_ORDER`와 params, 둘이 해당하면 heat_study, 메싱 전 |
| EO11 | 2026-12-23 다시 등록 | CAD_MESH_LIMIT unknowns: 1차는 받고 2차는 메싱 전에 거부, 추정은 상한 | EL1 (its plate); EO4–EO6의 메시 | 추정 2.5 e + 91.81 e^(2/3)(15.6절); 현재 한도(820 000, 임시)와 만나는 h보다 0.002 mm 작은 곳에서 2차는 `CAD_MESH_LIMIT` `unknowns`(`estimate`, `limit`, `tetrahedra`, `volume_tetrahedra`), 1차는 통과; 0.002 mm 큰 곳에서 거부 없음; 판(h 2, 1, 0.7)과 EO4–EO6의 모든 실행에서 센 미지수 3 (N + E) ≤ 추정. 이전: 추정 3 (N + (N + T)), 등록 뒤에 바뀜 |
