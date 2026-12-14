# CAD 조립체 수용 기준(사전 등록)

[English](../../../../../packages/simcase/cad_assembly_acceptance.md) | **한국어**

[CAD 문서 버전 13](cad_document_v13.md) · [CAD 매개변수 훑기, 비교, 내보내기 수용 기준](cad_sweep_acceptance.md) · [검증](../../validation/index.md)

## 상태와 범위

이 페이지는 Studio CAD 7단계의 첫 부분(7a)의 수용 기준과 사례 코퍼스를 정한다: 부품 인스턴스의 조립, 배치와 조립 구속, 인스턴스별 물리,
인스턴스 사이 접촉과 간섭, 부품 편집과 교체, 한도를 [계약 버전 13](cad_document_v13.md) 초안(`claude/cad7a-contract` `172233d45`)대로.

코퍼스는 2026-12-14에 7a단계 코드가 나오기 전에 등록했다. 기대값은 뒤에 약하게 하지 않는다.
[`tests/simcase/cad_assembly_cases.json`](../../../../../../tests/simcase/cad_assembly_cases.json)이고 사례 30개다. 사례는 실행기가 Studio
작업과 서버 경로로 돌려 통과할 때까지 **등록**이고, 그 뒤 **연결**이다(연결 0개, 등록 30개).
[`test_cad_assembly_corpus.py`](../../../../../../tests/simcase/test_cad_assembly_corpus.py)가 모든 기대값을 닫힌 형식과 사례에 저장된 배치로
버전 13의 어떤 구현과도 독립적으로 다시 계산한다.

## 독립 값

- **강체 운동.** 배치된 인스턴스는 저장된 축과 각의 Rodrigues 공식으로 돌리고 옮긴 부품 정의다; 평면 부품의 부피·면적은 정확히, 면 법선은 회전의
  반올림 안에서, x·y·z 축 90도 정수배 회전은 정확히 유지된다(계약 4절).
- **P1이 정확한 닫힌 형식.** 결합한 두 인스턴스를 직렬로 지나는 열(k A dT / L), 결합한 두 막대의 전류(저항이 더해짐), 푸아송비를 영률로 나눈 값이
  같은 두 결합 블록의 단축 인장(옆 수축이 맞아 응력이 균일), 한 인스턴스에만 주는 열유속.
- **계약 규칙의 숫자.** 풀이의 배치(모서리의 세 mate, normalize(n x e) 둘레 180도 회전, 가장 짧은 벡터로 옮기는 동심 구멍), 버전 11 형태의 자유
  운동, mate의 잔차, 한도의 개수, 인스턴스에 대해 더한 시간 한도.
- **접촉 구간.** 접촉 값은 7절이 보장하는 구간 안에 둔다(틈 1e-7 mm와 관입 1e-9 mm는 닿음, 1e-6 mm는 contact 거부, 1e-3 mm는 겹침); 구간 사이
  전환점은 시험하지 않는다.

**기준.**

1. 배치된 인스턴스는 저장된 강체 운동으로 옮긴 부품 정의다: 부피·면적·법선·경계가 정확히 따르고, 90도 배수 회전은 반올림을 남기지 않는다.
2. 조건과 몸체 설정은 인스턴스마다다: 한 인스턴스의 조건은 그 인스턴스에만 작용한다.
3. 인스턴스 사이 결합 접촉은 하나로 이어진 몸체처럼 열·전류·응력을 전하고(P1이 해를 담는 곳에서 정확히), 분리 접촉은 아무것도 전하지 않는다.
4. 닿음, 거부되는 얇은 관입, 겹침은 계약이 보장하는 구간을 따른다.
5. 조립 구속은 인스턴스를 결정적으로 놓고, 결정되지 않거나 충돌하거나 만족되지 않는 조립의 거부는 계약의 params를 담는다.
6. 부품 편집은 변경 기록으로 모든 인스턴스를 바꾸고, 교체된 부품의 참조는 unresolved가 되어 다시 붙지 않으며, 무언가 이름하는 것은 지워지지 않는다.
7. 버전 12 문서는 기록을 유지하고, 한 인스턴스 조립은 메시를 유지하며, 재실행은 같고, 부품 훑기는 모든 인스턴스를 바꾼다.
8. 문법의 거부와 한도는 계약대로이고 문서에서 센다.

## 사례

| ID | 상태 | 제목 | 기대 |
|---|---|---|---|
| AS1 | 등록 | 같은 부품의 인스턴스를 떨어뜨려 배치: 부피·면적·외곽 상자 정확 | 20 x 10 x 5 mm 평판의 인스턴스 4개: 항등, (30, 0, 0)과 (0, 20, 0) 평행이동, z 90도 회전 뒤 (70, 0, 0) 평행이동(x 60-70, y 0-20), 각각 fixed, 서로 닿지 않음(계약 버전 13 7절). 각각 start 면 300 K, h = 2 mm 정상 열 실행: 인스턴스 몸체마다 부피 1000 mm3, 인스턴스마다 경계 면적 700 mm2(1e-9 상대; 평면, 4절의 강체 변환), 절점 외곽 상자 [0, 70] x [0, 30] x [0, 5] mm(1e-9 mm), 기록의 instances는 문서의 인스턴스를 순서대로 배치 그대로(10절), 모든 몸체가 300 K(최소·최대 1e-12 상대 안). |
| AS2 | 등록 | 돌리고 옮긴 인스턴스: 면의 법선과 중심이 저장된 배치를 따른다 | 항등 평판과 z 30도 회전 뒤 (40, 0, 0) 이동한 인스턴스, 둘 다 fixed, 떨어져 있음. h = 2 mm 정상 열 실행에서 inst2 side/right의 모든 경계 삼각형은 바깥 법선 R (1, 0, 0) = (cos 30, sin 30, 0)(1e-12 안, 회전의 반올림만), 면적 가중 중심 R (20, 5, 2.5) + (40, 0, 0)(1e-9 mm), 면적 50 mm2(1e-9 상대); side/top도 법선 (-sin 30, cos 30, 0), 중심 R (10, 10, 2.5) + (40, 0, 0), 100 mm2; inst1 side/right 법선은 정확히 (1, 0, 0)(항등은 변환 없음, 4절). |
| AS20 | 등록 | 90도 정수배 회전은 부품을 정확히 놓는다 | 평판을 z 180도(x -20-0, y -10-0), z 90도 뒤 (40, 0, 0) 이동(x 30-40, y 0-20), -z 90도 뒤 (60, 0, 0) 이동(x 60-70, y -20-0), 각각 fixed: x·y·z 축의 90도 정수배는 행렬 성분이 정확히 0, 1, -1(계약 버전 13 4절)이므로 h = 2 mm 정상 열 실행에서 각 몸체 절점의 경계가 정확히 이 값(== 비교, 9.999999999999998 같은 꼬리 없음). |
| AS19 | 등록 | 기운 축으로 돌린 평판: 부피·면적이 정확 | 항등 평판과 축 (1, 2, 3) 37도 회전 뒤 (50, 0, 0) 이동한 인스턴스, 둘 다 fixed, 떨어져 있음; h = 2 mm 정상 열 실행. 면은 어느 좌표축에 대해서도 기울지 않은 평면이라 격자로 표본되지만(계약 버전 13 9절, 버전 7 8절) inst2 부피 1000 mm3와 경계 면적 700 mm2는 1e-9 상대 안. 삼각형 수는 AS19b. *메모:* 계약 버전 13 9절 2차 검토(4da6c7de0) 뒤 AS19b와 나눔: 기운 평면은 7a에서 격자 표본; 부피·면적 확인은 그대로. |
| AS19b | 등록 | 기운 축으로 돌린 평판의 삼각형은 축 정렬의 2배 이하 | AS19의 모델: inst2 각 면의 삼각형 수는 inst1 같은 면(항등)의 2배 이하, 구현 전에 등록한 한도(같은 다각형, 같은 크기로 표본). *메모:* 계약 버전 13 9절·15절(4da6c7de0)은 격자로 표본한 기운 평면을 7a의 한계로 기록한다(B 측정: 같은 평면을 축에 둔 것보다 사면체 1 % 적음-39 % 많음, h는 면 크기의 1/20-1/5). AS19b는 한도를 그대로 두고 그 한계가 풀릴 때까지 등록으로 남으며, 실행기가 처음 돌린 비율을 여기 기록한다. |
| AS3 | 등록 | 한 인스턴스의 조건은 그 인스턴스에만 작용한다 | 평판 둘, inst2를 (0, 0, 10) mm 옮겨 5 mm 틈, 둘 다 fixed. 정상 열: 두 start 면 300 K, inst2 end에만 열유속 1e4 W/m2(k 10 W/(m K), L 5 mm, end 200 mm2): inst2는 300 + qL/k = 305 K까지 선형으로 오르고 2 W를 지난다(start -2 W, end +2 W, 1e-9 상대, P1 정확); inst1은 300 K(1e-12 상대 안), start 열률은 2 W의 1e-9 안에서 0. 구조: 각 인스턴스를 side/left, side/bottom, start에서 법선으로 잡고 inst2 end에만 z로 10 kN: load_work_j = F^2 L / (E A) = 0.0125 J(1e-9 상대), inst2 von Mises F / A = 50 MPa(1e-9 안); inst1 변위·응력은 inst2 값(1.25e-3 mm, 50 MPa)의 1e-12 안에서 0. 조건은 인스턴스마다(계약 버전 13 7절). |
| AS4 | 등록 | 면으로 접합한 두 인스턴스는 직렬로 전도한다: k A dT / L 정확 | z로 쌓은 평판 둘(inst2를 (0, 0, 5) mm 이동: inst1 end와 inst2 start, 200 mm2), 둘 다 fixed; 부품 몸체 기본값 k 10 W/(m K)와 inst2 자체 항목 k 40(인스턴스 항목이 부품 기본값을 필드별로 덮어씀, 계약 버전 13 7절); inst1 start 400 K, inst2 end 300 K, 쌍은 기본값으로 결합(7절). 직렬 R = 2.5 + 0.625 = 3.125 K/W이므로 h = 2 mm 정상 열 실행은 32 W: start -32 W, end +32 W, 계면 ~inst1:body3|inst2:body3는 결합·200 mm2·inst1에서 inst2로 32 W, 계면 온도 400 - 32 x 2.5 = 320 K(inst1 최소, inst2 최대), 각각 1e-9 상대(공유 접촉 절점에서 P1이 조각 선형 장을 담음), balance_w는 32 W의 1e-9 안. |
| AS4R | 등록 | x 30도로 돌린 결합 직렬 쌍: 기운 접촉에서도 같은 32 W | AS4의 쌍을 두 인스턴스 모두 x 30도 돌리고 inst2를 R (0, 0, 5) = (0, -2.4999999999999996, 4.330127018922194) mm 이동(double의 가장 짧은 십진, 계약 버전 13 4절): 접촉은 x 축으로 돌린 평면이며 닿음으로 판정(7절 구간); 좌표축 둘레 회전은 각 면의 꼭짓점을 double에서 동일 평면에 두므로 면마다 평면 facet 하나로 남는다(버전 7 8절; 9절은 다른 축으로 기운 평면만 격자로 표본). 같은 닫힌 형식: start, end, 결합 200 mm2 계면을 지나는 32 W, 계면 320 K, 1e-9 상대. |
| AS5 | 등록 | 같은 쌍을 분리하면 열이 지나지 않는다 | AS4에서 쌍을 separated로(계약 버전 13 7절, 버전 6): 열이 건너지 않으므로 inst1은 400 K, inst2는 300 K(최소·최대 1e-12 상대 안), 두 고정 면은 AS4 32 W의 1e-9 안에서 0 W, 기록의 계면은 separated, 200 mm2, 0 W. |
| AS6 | 등록 | 전도도가 다른 두 결합 막대: 저항이 더해진다 | x로 이어 붙인 평판 둘(inst2를 (20, 0, 0) mm 이동: inst1 side/right와 inst2 side/left, 50 mm2), 둘 다 fixed, 부품 기본 sigma 1e5 S/m와 inst2 자체 4e5 S/m; inst1 side/left 0.1 V, inst2 side/right 0 V, h = 2 mm 전기 연구. R = 0.004 + 0.001 = 0.005 ohm이므로 20 A, 2 W, 결합 계면은 inst1에서 inst2로 20 A, 계면 전위 0.1 - 20 x 0.004 = 0.02 V, 각각 1e-9 상대(전위는 0.1 V의 1e-9 안). |
| AS7 | 등록 | nu / E가 같은 두 결합 블록: 직렬 단축 인장, 정확 | AS6처럼 x로 이어 붙인 평판 둘, 부품 기본 E 2e11 Pa·nu 0.3, inst2 자체 E 1e11 Pa·nu 0.15: nu / E가 같아(Pa당 1.5e-12) 옆으로 같이 줄고 응력은 균일한 200 MPa 인장(P1 정확). inst1 side/left와 두 인스턴스의 side/bottom, start에서 법선으로 잡고 inst2 side/right에 x로 10 kN, h = 2 mm 구조 연구: 늘음 0.02 + 0.04 = 0.06 mm, load_work_j = F x 0.06 mm = 0.6 J(계약 버전 11 10절: 1/2 없음), 변형 에너지 0.3 J, 먼 모서리 변위 |(0.06, -0.003, -0.0015)| = 0.06009367687203039 mm, 각각 1e-9 상대; 두 몸체 von Mises 200 MPa와 반력 x -10 kN은 그 값의 1e-9 안. |
| AS16 | 등록 | 돌린 인스턴스 사이 얇은 관입은 contact로 거부 | 항등 평판과 z 90도 회전 뒤 (29.999999, 0, 0) mm 이동한 인스턴스(x 19.999999-29.999999): 면이 inst1 side/right로 1e-6 mm 들어가며, delta = max(1e-9 D, 1e-9 mm) = 2.29e-8 mm(D = 22.9 mm, 평판 대각선)보다 크고 1e-4 mm보다 작아 계약 버전 13 7절(76d7f2472)이 결정적으로 거부한다. 둘 다 fixed; h = 2 mm 정상 열 실행은 메시 전에 정확히 CAD_MESH_UNSUPPORTED {reason: contact, bodies: [inst1:body3, inst2:body3]}(몸체 순서; 다른 코드·사유·면 이름 없음)로 거부되고 메시는 만들어지지 않음. *메모:* 계약 버전 13 7절 3차 검토(76d7f2472, B 메시 측정: 접촉은 delta 안에서만 메시되고 그 밖은 거부) 뒤 좁힘: 접촉 또는 이 거부를 받던 사례가 이제 거부만 받는다. |
| AS17 | 등록 | 인스턴스 사이 1e-3 mm 관입은 겹침 | AS16에서 inst2를 (29.999, 0, 0) mm 이동: 1e-3 mm 관입, 계약 버전 13 7절이 간섭을 보장하는 1e-4 mm 이상. 실행은 메시 전에 CAD_MESH_UNSUPPORTED {reason: overlap, bodies: [inst1:body3, inst2:body3], instances: [inst1, inst2]}(몸체 순서, 부피 없음)로 거부되고 메시는 만들어지지 않음; Studio도 작업기 답에서 같은 겹침을 보인다. |
| AS18 | 등록 | 1e-9 mm 틈이나 관입은 접촉: AS4의 32 W | AS4의 쌍에서 inst2를 (0, 0, 5.000000001) mm(틈 1e-9 mm), 그다음 (0, 0, 4.999999999) mm(관입 1e-9 mm) 이동: 둘 다 계약 버전 13 7절(76d7f2472)이 접촉으로 메시하는 delta = max(1e-9 D, 1e-9 mm) = 2.29e-8 mm(D = 22.9 mm, 평판 대각선) 안이라 각 실행은 결합 200 mm2 계면, AS4의 32 W, 계면 320 K를 1e-9 상대 안으로 준다(틈은 길이를 최대 2e-10 바꾼다; 그 5배). 이어 inst2를 (0, 0, 30) 옮기면 그 전후 작업기 답의 cadContactNotice가 쌍을 lost로 나열(8절). *메모:* 계약 버전 13 7절 3차 검토(76d7f2472) 뒤 바꿈: B 측정으로 1e-7 mm 틈은 접촉으로 메시되지 않는다(작업기 수정 전 메셔 실패, 지금은 거부). 그래서 틈을 1e-7에서 delta 안의 1e-9 mm로 옮기고 허용오차도 1e-7에서 1e-9 상대로 좁혔다; 1e-7 mm 틈은 AS27의 거부다. 관입 1e-9 mm와 기대 32 W·320 K는 그대로. |
| AS27 | 등록 | 인스턴스 사이 1e-7 mm 틈은 contact로 거부 | AS4의 쌍에서 inst2를 (0, 0, 5.0000001) mm 이동: 틈 1e-7 mm, delta = 2.29e-8 mm보다 크고 max(1e-6 d, 1e-6 mm) = 2.29e-5 mm 이하라 계약 버전 13 7절(76d7f2472)이 결정적으로 거부: h = 2 mm 정상 열 실행은 메시 전에 정확히 CAD_MESH_UNSUPPORTED {reason: contact, bodies: [inst1:body3, inst2:body3]}로 거부되고 메시는 만들어지지 않음. |
| AS11 | 등록 | 세 mate가 인스턴스를 모서리에 놓는다; 풀이와 배치 검사 | inst1(항등 평판, 바닥), (-20, 0, 5)의 inst3, (0, -10, 5)의 inst4는 fixed; (1, 2, 3) 37도 회전·(3, 4, 9) 이동으로 저장된 inst2를 세 mate로 잡음: start를 inst1 end에(z), side/left를 inst3 side/right에(x), side/bottom을 inst4 side/top에(y). 첫 mate가 자유도 3, 둘째가 2, 셋째가 1을 없앰(계약 버전 13 5절): 결정, 충돌·중복 없음. solveCadAssembly는 inst2 배치를 회전 없음과 이동 (0, 0, 5)로(1e-9 mm, 1e-9 rad) 쓰고 추정 경로는 거부하지 않음. 이어 풀이 없이 inst2 이동을 (0, 0.5, 5)로 고치면 실행은 메시 전에 CAD_ASSEMBLY_PLACEMENT {reason: residual, constraint: ac10, residual_mm: 0.5, residual_deg: 0}(y mate의 |(p_b - p_a) . n_a - offset|, 1e-9 안)으로 거부, 바닥·x mate는 만족. |
| AS21 | 등록 | 진단: 자유 운동, 충돌·중복 구속, 실행 거부 | 항등의 fixed inst1과, start를 inst1 end에 맞춘 mate 하나로만 잡힌 (0, 0, 5)의 inst2: cadAssemblyDiagnostics는 자유도 3, free [{inst2, 3, motions: x 이동, y 이동, inst2 중심을 지나는 z 회전, point_mm은 그 선에서 inst2 배치 원점 (0, 0, 5)에 가장 가까운 점 (10, 5, 5), 이동 먼저}](버전 11 9절 형태, 계약 버전 13 5절, 1a7722042·128b3a243 개정)을 주고, 실행은 메시 전에 그 params의 CAD_ASSEMBLY_CONSTRAINTS로 거부(계약 버전 13 5절). inst2에 fixed(유지: mate가 함의하지 않고 남은 3을 잡음), inst1에 두 번째 fixed(중복, 5절), 닿은 면 사이 offset 2 mm mate(유지된 구속과 함께 성립 못함: 충돌)를 더하면: 자유도 0, conflicting [ac7], redundant [ac6], 각각 문서 순서. |
| AS22 | 등록 | 180도 회전이 필요한 mate는 normalize(n x e)로 돈다: 정확한 배치 | 항등의 fixed inst1; 역시 항등인 inst2를 end(바깥 법선 +z)로 inst1 end(+z)에 mate: 법선이 같은 방향이라 정확히 180도가 필요하며 축은 n = (0, 0, 1)과 가장 덜 정렬된 축 x(x와 y 동률, 첫째)로 normalize(n x e) = (0, 1, 0)(계약 버전 13 5절). 회전은 움직이는 면의 배치된 점 p(작업기 면 표의 점) 둘레로 한다(15절, 128b3a243): x는 2 p_x - x, z는 2 p_z - z가 되고, end가 z = 5에 닿도록 법선을 따라 옮기면 전체 이동 z는 정확히 10. solveCadAssembly는 정확히 {translation: [2 p_x, 0, 10], rotation: {axis: [0, 1, 0], angle: 180}}을 쓴다(y 축 90도 배수: 정확, 4절; 면 중심 p_x = 10이면 [20, 0, 10]). |
| AS23 | 등록 | 동심 구멍은 축 둘레 회전과 축 따라 미끄럼을 남긴다; 거부되는 면 | (20, 10)에 8 mm 관통 구멍이 있는 40 x 20 x 6 mm 평판 둘: inst1 fixed; (3, 4, 6)에 저장된 inst2를 두 구멍 벽 동심으로. 풀이는 inst2를 가장 짧은 벡터로 축에 옮김(계약 버전 13 5절): 이동 (0, 0, 6)(1e-9 mm), 회전 없음; 자유도 2, z 미끄럼과 구멍 축 둘레 회전(point_mm은 inst2 배치 원점 (0, 0, 6)에 가장 가까운 축 점 (20, 10, 6)). inst2 start를 inst1 end에 mate하면 미끄럼이 없어져 자유도 1, 구멍 축 둘레 회전. 구멍 벽을 이름한 mate는 CAD_ASSEMBLY_FACE {constraint, face: 그 벽, surface: cylinder}, 평면을 이름한 concentric은 surface plane으로, 더할 때(작업기 면 표를 쓴 addCadConstraint, 8절) 거부(작업기 면 표의 종류), 문서는 그대로. |
| AS28 | 등록 | 맞지 않는 면이 둘: 구속이 놓는 인스턴스의 면을 이름한다 | 8 mm 구멍이 있는 40 x 20 x 6 mm 평판 둘, inst1 fixed, inst2는 (0, 0, 6)에 저장, 두 구멍 벽(둘 다 원통, mate가 받지 못함)의 mate로 잡음. 계약 버전 13 5절(ee1bd5dac)은 풀이 순서로 면을 읽는다: 먼저 구속이 놓는 인스턴스의 면(inst2; inst1은 fixed가 놓음), 그다음 faces[0], faces[1]; 맞지 않는 첫 면을 이름한다. 그래서 faces를 [inst1 벽, inst2 벽]으로, 또 [inst2 벽, inst1 벽]으로 써도 두 번 모두 inst2 벽을 이름한다: CAD_ASSEMBLY_FACE {constraint: ac4, face: inst2:body3/hole7/sketch5/wall/p6, surface: cylinder}, 작업기 면 표를 쓴 Studio addCadConstraint와 추정 경로의 작업기에서 똑같이(CAD_ASSEMBLY_FACE는 CAD_ASSEMBLY_CONSTRAINTS 앞, 11절). |
| AS8 | 등록 | 부품을 편집하면 모든 인스턴스가 바뀌고 조건이 유지된다 | AS4의 쌍에서 editCadPart로 부품 정의 width를 20에서 40 mm로(계약 버전 13 8절): 알림은 두 인스턴스를 이름하고 unresolved 참조는 없다(모든 조건의 면이 유일한 후속, 6절). 이어 h = 2 mm 정상 열 실행은 2000 mm3 몸체 둘과 400 mm2 결합 계면; R = 1.5625 K/W이므로 start와 계면으로 64 W(1e-9 상대), 계면은 여전히 320 K. |
| AS9 | 등록 | 인스턴스의 부품을 바꾸면 참조는 unresolved가 되고 다시 붙지 않는다 | AS4의 쌍을 separated로. (a) duplicateCadPart로 평판 사본 partdef10을 만들고 replaceCadInstancePart로 inst2에 줌(계약 버전 13 6절): inst2 end의 조건은 reason replaced, part partdef1, 후보 하나 inst2:body3/extrude2/sketch1/end(같은 글자가 사본에서 풀림)로 unresolved가 되고 적용되지 않음: 실행은 CAD_UNRESOLVED로 거부; inst2 몸체 항목과 계면은 유지(사본에 body3). (b) 되돌린 뒤 inst2 부품을 다른 ID의 평판(sketch7, extrude8, body9)으로 바꾸면: 후보 없는 같은 unresolved 항목, inst2 몸체 항목과 계면은 삭제되어 알림에 나열(8절). |
| AS24 | 등록 | 무언가 이름하는 것을 지우면 의존자와 함께 거부 | AS4의 쌍. fixed 구속 ac4, 몸체 항목, end 조건이 이름하는 inst2를 지우면 직접 참조자를 문서 순서로(몸체 항목은 body 글자로) 나열한 CAD_FEATURE_IN_USE {instance: inst2, dependents: [ac4, inst2:body3, 그 조건의 ID]}로, 두 인스턴스가 쓰는 partdef1을 지우면 {part: partdef1, dependents: [inst1, inst2]}로 거부(계약 버전 13 6절). 문서는 바뀌지 않는다. |
| AS12 | 등록 | 버전 13 부품 문서는 버전 12 기록을, 그 한 인스턴스 조립은 같은 메시를 준다 | 6c단계 SW3 막대 L = 20 mm(side/left, side/bottom, start 법선 고정, side/right에 x로 10 kN, h = 2 mm 구조 연구)를 버전 12 문서로, 그리고 버전 13으로 올린 같은 문서로(버전만 바뀜, 계약 버전 13 12절): 같은 작업기 빌드에서 두 기록은 run, measured, document.version 말고는 메시 키·versions·장까지 비트 단위로 같다(10절). 버전 13 문서의 makeCadAssembly(8절: 항등의 fixed 인스턴스 하나, 모든 몸체·면 한정)는 같은 PLC로 돌아 절점·사면체·변위·응력이 부품 문서와 비트 단위로 같고, 영역·면 이름은 인스턴스로 한정된 같은 이름, 요약은 한정된 이름 아래 같은 double, 기록의 instances는 배치 없는 항목 하나. |
| AS13 | 등록 | 재실행은 같은 기록; 옮긴 인스턴스는 다른 메시 키 | AS4의 쌍을 한 프로세스에서 두 번: run, measured 말고는 같은 기록(계약 버전 12 10절, 버전 13 10절). 이어 두 인스턴스를 함께 z로 10 mm(inst1 (0, 0, 10), inst2 (0, 0, 15)) 옮기면 같은 닫힌 형식(32 W, 320 K, 1e-9 상대)이 다른 메시 키로 나온다(PLC가 배치된 좌표를 담음, 9절). |
| AS14 | 등록 | 부품 width 훑기는 두 인스턴스를 함께 바꾼다 | AS4의 쌍을 부품 정의 width 20, 40 mm로 훑기(part가 있는 dimension 매개변수, 계약 버전 13 10절): 모든 인스턴스가 바뀌므로 계면은 32, 64 W(1e-9 상대), 두 점의 메시 키는 다르고 각 점은 그 문서의 보통 실행과 같다. part 없는 같은 매개변수는 /studies/<i>/parameter/part의 CAD_SCHEMA로, 모르는 part는 /studies/<i>/parameter/part의 CAD_ID_UNKNOWN으로 Studio 판독기와 서버가 똑같이 거부. |
| AS10 | 등록 | 문법이 허용하지 않는 배치·인스턴스는 두 판독기가 거부 | 평판의 한 인스턴스 조립을 여덟 가지로 잘못 써서 실행 전에 Studio 판독기와 서버 판독기에 주면 둘 다 계약 버전 13의 코드와 경로로 거부: 이동 성분 2e6 mm(그 경로의 CAD_RANGE, 4절), 각 0 또는 200(.../angle의 CAD_SCHEMA), 0 축과 축의 첫 0 아닌 성분이 음수인 180도 회전(.../axis의 CAD_SCHEMA), 33자 인스턴스 ID(2절), 모르는 부품 정의(/instances/0/part의 CAD_ID_UNKNOWN), 조립 자체의 commands(/commands의 CAD_SCHEMA, 1절). |
| AS15 | 등록 | 인스턴스·부품·몸체 한도는 재생 전에 문서에서 센다 | 문서에서 인스턴스, 부품 정의, 몸체 순으로 재생 전에 센 조립(계약 버전 13 9절), 각 인스턴스 fixed, 떨어져 있음: 인스턴스 없는 조립은 CAD_ASSEMBLY_LIMIT {reason: instances, count: 0, limit: 64}, 평판 인스턴스 65개는 CAD_ASSEMBLY_LIMIT {reason: instances, count: 65, limit: 64}, 인스턴스 하나와 부품 정의 33개는 {parts, 33, 32}, 몸체 다섯(new 돌출 다섯)인 부품 인스턴스 52개는 {bodies, 260, 256}로 거부, 51개(몸체 255)는 한도로 거부되지 않는다. 각각 추정 경로로; 판독기(Studio와 작업기)도 같은 문서를 똑같이 거부. |
| AS25 | 등록 | 시간 한도 F는 인스턴스의 부품 정의 F를 더한다 | 1 mm 관통 구멍 여덟 개 구멍 기능 하나를 가진 130 x 22 x 2 mm 평판(6c단계 LM5 평판에서 패턴을 뺀 것: 부품 정의당 F = 8)을 y로 30 mm 간격, 각각 fixed: F는 인스턴스 부품 정의 F의 합(계약 버전 13 9절)이므로 50개(F = 400)는 추정 경로에서 시간으로 거부되지 않고, 51개(F = 408)는 CAD_MESH_LIMIT {reason: time, estimate: 408, limit: 400}로 거부. |
| AS26 | 등록 | 조립은 STEP으로 내보내지 않는다: 작업기·서버·Studio가 똑같이 거부 | 떨어진 평판 인스턴스 둘, 둘 다 fixed: 작업기의 --step-export, 서버의 STEP 내보내기 경로, Studio의 STEP 내보내기가 각각 조립을 CAD_EXPORT, 경로 /kind, params {reason: assembly}로 거부하고 빈 파일이든 일부든 파일을 쓰지 않는다(계약 버전 13 11절·12절, 737e58c0c). 버전 13 부품 문서인 평판은 여전히 버전 7 9절대로 내보낸다: 고체 하나. |
