# CAD 매개변수 훑기, 비교, 내보내기 수용 기준(사전 등록)

[English](../../../../../packages/simcase/cad_sweep_acceptance.md) | **한국어**

[CAD 선형 구조와 열응력 수용 기준](cad_structure_acceptance.md) · [CAD 과도 열과 줄 발열 수용 기준](cad_physics_acceptance.md) · [검증](../../validation/index.md)

## 상태와 범위

이 페이지는 Studio CAD 6단계의 세 번째 부분(6c)의 수용 기준과 사례 코퍼스를 정한다: 모델의 매개변수 하나로 연구를 훑기, 실행 비교, 메시와
결과 내보내기, 크기 한도와 측정 비용, 재실행, 작업기의 고지를, 계약 버전 12 초안(`claude/cad6c-contract` `a9b6071d3`)대로.

코퍼스는 2026-12-14에 6c단계 코드가 나오기 전에 등록했다. 기대값은 뒤에 약하게 하지 않는다.
[`tests/simcase/cad_sweep_cases.json`](../../../../../../tests/simcase/cad_sweep_cases.json)이고 사례 29개다. 사례는 실행기가 Studio의
실행으로 돌려 통과할 때까지 **등록**이고, 그 뒤 **연결**이다(연결 4개, 등록 25개).
[`test_cad_sweep_corpus.py`](../../../../../../tests/simcase/test_cad_sweep_corpus.py)가 값을 닫힌 형식으로 다시 계산한다. Studio와 서버 함수가 함께 내야 하는 요약·점·CSV 쌍둥이는
[`cad_sweep_twins.json`](../../../../../../tests/simcase/cad_sweep_twins.json)이고,
[`cad_sweep_reference.py`](../../../../../../tests/simcase/cad_sweep_reference.py)가 계약 글만으로 만들며
[`test_cad_sweep_twins.py`](../../../../../../tests/simcase/test_cad_sweep_twins.py)가 확인한다. 실행기
[`test_cad_sweep_runner.py`](../../../../../../tests/simcase/test_cad_sweep_runner.py)는 연결된 사례를 서버 경로와
Studio 자체 모듈(Node에서)로 돌리고, 모든 내보내기를
[`cad_export_readers.py`](../../../../../../tests/simcase/cad_export_readers.py)의 독립 판독기로 다시 읽는다.

## 독립 값

- **P1이 정확한 닫힌 형식.** 길이로 훑은 막대의 저항과 늘음, 두께로 훑은 평판 통과 열, 재료 성질·조건 값·유지 온도에 대한 비례(선형 문제는
  정확히 비례한다).
- **보통 실행.** 훑기 점은 그 점 문서의 보통 실행이어야 한다: 그 요약이나 거부를 보통 실행과 비트 단위로 비교하므로 훑기는 점에 자기 것을 더하지
  않는다.
- **독립 판독기.** [`cad_export_readers.py`](../../../../../../tests/simcase/cad_export_readers.py)는 MSH 4.1 ASCII, VTU, PVD, CSV를 형식 자체의
  명세로 표준 라이브러리와 numpy만 써서 읽고, 검사하는 작성기를 하나도 가져오지 않는다;
  [`test_cad_export_readers.py`](../../../../../../tests/simcase/test_cad_export_readers.py)가 손으로 쓴 파일(모든 인라인 VTU 인코딩)로 확인한다.
- **계약이 거부하는 비교**, 비교 함수에 직접 주는 두 입력 포함: 절점 하나를 뺀 사본(같은 메시 키·다른 메시, 처리기가 다르면 생길 수 있음)과
  지도를 뺀 사본.
- **재실행은 한 환경.** 메시의 처리기 의존(6b TE4)은 열린 항목이라 재실행은 한 환경으로 등록한다.

**기준.**

1. 훑기 점의 결과는 그 모델의 닫힌 형식을 만족한다: P1이 해를 담는 곳에서는 정확히.
2. 훑기 점은 보통 실행이다: 그 요약은 점 문서를 보통으로 돌린 요약과 비트 단위로 같다.
3. 재료나 조건의 훑기는 형상을 유지한다: 메시 키 하나, 메시 하나.
4. 거부된 점은 훑기를 멈추지 않는다; 그 점 문서의 보통 실행이 주는 거부로 기록된다.
5. 한도는 메시 전에 알려지고 모든 기록은 측정 비용을 뜻 밖에 담는다.
6. 두 기록은 요약으로, 같은 메시에서만 장으로 비교된다; 다른 비교는 계약의 코드로 거부된다.
7. 내보낸 것은 독립 판독기로 기록의 숫자와 비트 단위로 같게 읽힌다.
8. 같은 환경의 재실행은 같은 기록을 준다.
9. 배포되는 작업기는 링크하는 것의 고지를 나열한다.
10. 계약이 허용하지 않는 훑기 항목은 어떤 실행 전에 Studio 판독기와 서버 판독기가 똑같이 거부한다.

## 사례

| ID | 상태 | 제목 | 기대 |
|---|---|---|---|
| SW1 | 등록 | 길이로 훑은 막대 저항: 모든 점에서 R = L/(σA) | 판(k 10 W/(m K), σ 1e5 S/m)을 side/left 0.1 V와 side/right 0 V 사이 x 방향 도체로, 전기 연구를 스케치 치수 width(막대 길이 L) 10, 20, 40 mm로 훑음, h = 2 mm. 전위가 선형이라 P1에서 정확하므로 모든 점에서 resistance_ohm = L/(σA) = 2, 4, 8 mΩ(A = 50 mm²), side/left로 들어가는 전류 V/R = 50, 25, 12.5 A와 side/right로 같은 양이 나감, power_w V²/R = 5, 2.5, 1.25 W, 각각 1e-9 상대 안; 모든 점 완료; 메시 키 셋이 서로 다름; 각 점의 요약은 그 점 문서(cadSweepPoint)를 보통으로 돌린 요약과 비트 단위로 같다. |
| SW2 | 등록 | 두께로 훑은 평판 통과 열: kAΔT/t, 정상 열 실행을 훑음 | 판의 start(z = 0)를 400 K, end를 300 K로 잡고 나머지 면 단열: 정상 열 실행(연구 없는 훑기)을 돌출 깊이 t = 2, 5, 10 mm로 h = 2 mm에서 훑음. 온도가 z에 선형이라 P1에서 정확하므로 고체 밖으로 나가는 열률(conditions_w, 버전 6)은 start에서 −kAΔT/t = −100, −40, −20 W, end에서 +100, 40, 20 W(A = 200 mm²), 1e-9 상대 안, balance_w는 열률의 1e-9 안; 메시 키가 다름; 각 요약은 보통 실행과 비트 같음. |
| SW3 | 등록 | 길이로 훑은 막대 늘음: δ = FL/(EA) | 6b단계 EL1(판, E 2e11 Pa, ν 0.3, x = 0, y = 0, z = 0에서 법선 고정, side/right에 x로 10 kN)을 구조 연구로 width L = 10, 20, 40 mm, h = 2 mm에서 훑음. P1에서 정확: 가장 큰 절점 변위는 먼 모서리의 |(F/(EA))(L, −νW, −νH)|, W = 10, H = 5 mm(0.010548, 0.020279, 0.040140 mm), load_work_j = Fδ = F²L/(EA)(0.1, 0.2, 0.4 J), von Mises F/A = 200 MPa, 각각 1e-9 상대 안; side/left 반력 −10 kN과 side/right 하중 10 kN(x)은 10 kN의 1e-9 안; 각 요약은 보통 실행과 비트 같음. |
| SW4 | 등록 | 재료 훑기는 메시를 유지한다: δ ∝ 1/E, 메시 키 하나 | SW3의 막대(L = 20 mm)를 재료 young_modulus 5e10, 1e11, 2e11 Pa로 훑음: 형상이 그대로라 모든 점의 메시 키가 같고(계약 버전 12 8절) 메시도 같음(절점·사면체 수 같음); 늘음은 정확히 1/E에 비례: load_work_j 0.8, 0.4, 0.2 J, 모서리 변위 0.081117, 0.040559, 0.020279 mm, 1e-9 상대 안; 요약은 보통 실행과 같음. |
| SW8 | 등록 | 조건 훑기: 전류는 건 전위에 비례, 메시 키 하나 | SW1의 막대(L = 20 mm)를 side/left 전위 조건의 volts 0.05, 0.1, 0.2 V로 훑음: 메시 키 하나; 모든 점에서 resistance_ohm 4 mΩ, 전류 12.5, 25, 50 A, 전력 0.625, 2.5, 10 W, 1e-9 상대 안; 요약은 보통 실행과 같음. |
| SW7 | 등록 | 유지 온도로 훑은 과도 연구는 그에 정확히 비례한다 | TH1d의 평판(판을 300 K에서, start를 t0부터 고정, 나머지 단열)을 0.5 s까지 20 걸음 과도 연구로, start 면 유지 온도 350, 400, 500 K로 h = 2 mm에서 훑음. 문제가 T1 − T0에 선형이라 각 점의 start 통과 마지막 구간 열률(과도 요약의 conditions_w)은 첫 점의 (T1 − 300)/50배와 1e-9 상대 안; 메시 키 하나; 모든 점 완료; 요약은 보통 실행과 비트 같음(훑기 점은 보통 과도 실행). |
| SW5 | 등록 | 거부된 점이 있어도 훑기는 계속된다: 각 거부는 보통 실행이 주는 그대로 기록 | 지름 8 mm 관통 구멍이 있는 40 × 20 × 6 mm 판, side/left 400 K, side/right 300 K: 정상 열 실행을 구멍 중심 x 좌표(sketch5의 p6-x) 2, 20, 30, 60 mm로 h = 2 mm에서 훑음. x = 2 mm에서는 구멍이 side/left를 둘로 잘라 조건의 면이 한 면으로 풀리지 않고, 60 mm에서는 구멍이 판을 벗어난다. claude/cad6b-batch b96a8a37d 경로에서 이 문서들의 보통 실행은 CAD_REF_UNRESOLVED(path·params 없음)와 /commands/3의 CAD_HOLE {reason: apart}로 거부된다. 훑기는 두 점을 보통 실행이 주는 코드·path·params로 거부 기록하고, 첫 거부 뒤에도 다음 점을 돌린다: 20, 30 mm 완료, 각 요약은 보통 실행과 비트 같고 balance_w는 조건 열률의 1e-9 안, 두 조건 열률은 1e-9 안에서 반대. |
| SW6 | 등록 | 판독기는 계약이 허용하지 않는 훑기 항목을 거부한다 | SW1 문서에 연구 하나(study91의 훑기)를 더해 열한 가지로 잘못 쓰고, 각각을 실행 전에 Studio 판독기와 서버 판독기로 읽으면 둘 다 계약 버전 12 5절의 코드와 경로로 거부한다(<i>는 studies에서 훑기의 번호): 값 1개나 17개는 /studies/<i>/values의 CAD_SCHEMA; 반복 값, 줄어드는 값, 문자열 값은 /studies/<i>/values/<k>(그런 첫 값)의 CAD_SCHEMA; −5 mm 깊이는 /studies/<i>/values/0의 CAD_RANGE; 문서에 없는 치수 구속이나 재료는 /studies/<i>/parameter/constraint 또는 …/material의 CAD_ID_UNKNOWN; 돌출이 받지 않는 키(radius)는 /studies/<i>/parameter/key의 CAD_SCHEMA; 없는 기준 연구는 /studies/<i>/study의 CAD_ID_UNKNOWN, 그 자체가 훑기인 기준 연구는 같은 곳의 CAD_SCHEMA. |
| CN1 | 등록 | 취소된 훑기는 끝난 점을 보존한다 | SW1의 막대를 10, 20, 40, 80 mm로 h = 0.5 mm에서 끝까지 한 번 훑고, 다시 두 번 작업으로 돌려 취소한다(계약 버전 12 9절). 첫 점이 끝난 뒤 취소: 기록이 저장되고 그 점들은 처음부터 끝난 점 몇 개(상태, 값, 메시 키, 메시 수, 요약이 전체 훑기의 같은 점과 비트 같음), 그다음 적어도 하나의 {value, status: cancelled}, 그 뒤 점도 모두 cancelled. 어떤 점도 끝나기 전 취소: 기록이 저장되지 않고 실행은 CAD_RUN_CANCELLED로 답한다. |
| LM1 | 등록 | 메시 전 메모리 추정: 한도의 10배 넘는 실행은 거부, 1/10 아래는 실행 | SW2의 평판(20 x 10 x 5 mm)을 h = 2 mm 정상 열 실행으로. 추정 경로는 계약 버전 12 8절의 보정값을 정수로 올림해 답한다: T = 버전 6 8절 예상 사면체의 1.85배(균일 크기장에서 6.3 x 1000 / 2^3 = 787.5, 따라서 T = 1456.875), 사면체 ceil(T) = 1457, 절점 ceil(0.35 T) = 510(15절), memory_mb ceil(115 + 1.851 T / 1000) = 118, 각각 정확히. 서버 한도를 10 MB로 낮추면(OPENPHYSICS_CAD_MEMORY_LIMIT_MB, 계약 버전 12 8절) 보정 배율과 무관하게 10배 이상 넘으므로 실행은 메시 전에 CAD_MESH_LIMIT {reason: memory, estimate: 그 memory_mb, limit: 10}로 거부되고 메시는 만들어지지 않는다(먼저 오는 요소·시간 검사는 통과). 기본 8192 MB에서는 추정이 한도의 1/10 아래라 같은 실행이 돌아간다. *메모:* 요소 한도(예상 사면체 600,000) 안에서 8192 MB의 10배를 넘는 실행은 만들 수 없다: 구조 경로가 8192 MB에 닿는 것은 예상 사면체 약 518,000 또는 절점 약 56,000부터다(8절), 그 10배가 아니다; 그래서 배율과 무관한 거부는 문서화된 낮춘 한도로 한다. 메시 뒤 CAD_RESULT_LIMIT memory는 보정 추정보다 큰 메시가 필요한데 보정 배율(관측 최대비)이 이를 막으려는 것이라 등록하지 않는다. |
| LM2 | 등록 | 요소 한도를 넘는 훑기 점은 홀로 거부된다 | SW2의 평판(5 mm)을 width 20, 4000 mm로 h = 0.5 mm에서 훑음: 첫 점은 메시되고(6b 경로에서 사면체 약 43,000) 둘째 점은 그 약 200배로 추정되어 요소 한도를 넘으므로 메시 전에 CAD_MESH_LIMIT(params의 추정이 한도를 넘음)로 거부, 그 문서의 보통 실행과 같은 거부; 첫 점은 완료, 보통 실행과 같음. |
| LM4 | 등록 | 보정 밖 형상에서 잰 최대 메모리는 모형 안에 있다 | C 트랙이 메모리 모형 맞춤(15절)에 쓰지 않은 네 형상: 구멍 판 4분의 1 h = 0.25 mm, 4분의 1 관 0.5 mm, 반쪽 보 1 mm, 기운 상자 0.5 mm, 각각 정상 열 실행(두 면 400, 300 K)과 구조 연구(한 면 fixed, 다른 면 100 N)로. 실행마다 기록의 measured.max_rss_mb(풀이 자식의 자기 최대, Linux)는 메시 전 추정 경로의 memory_mb 이하이고, 그 실행 자신의 메시 사면체로 계산한 15절 모형(정상 열 115 + 1.851 T/1000, 구조는 galerkin의 두 경로 모두 115 + 9.061 T/1000) 이하다. *메모:* 모형은 Intel 처리기 model 173에서 맞췄다(15절); 이 사례는 처리기가 Intel model 207인 컨테이너에서 등록했다. 최대 메모리는 플랫폼의 할당기에 기대므로 실패하는 사례는 측정값과 함께 기록하고 느슨하게 하지 않는다. 계수는 C의 두 번째 측정(claude/cad6c-solve 14b703795, 첫 구조 계수를 부풀린 지지 검사 수정 뒤)으로 조정이 승인했다; 구조 실행은 그 수정이 든 코드에서 잰다. |
| LM5 | 등록 | 메시 전 시간 추정: 곡면 × 적용 수 F = 400은 통과, 401은 거부 | 버전 9 7절은 메시 전 작업기 재생을 F(곡면 수 × 그 패턴 적용 수)로 묶고 F가 400을 넘으면 CAD_MESH_LIMIT {reason: time, estimate, limit}로 거부한다(계약 버전 12가 이제 정한 순서대로 요소·메모리 검사보다 먼저). 130 × 22 × 2 mm 판에 지름 1 mm 관통 구멍 여덟(중심 x = 1, y = 2–19.5 mm 2.5 mm 간격, 원통 벽 여덟)인 구멍 기능 하나를 x 방향 2.5 mm 간격 선형 패턴 하나(count 50; 버전 8: count는 원본 포함, 최대 64, 적용 49로 버전 8의 256 아래)로 반복: F = 8 × 50 = 400. side/left 400 K, side/right 300 K로 잡고 h = 2 mm 정상 열 실행: 추정 경로는 아무것도 거부하지 않고 실행은 시간으로 거부되지 않으며 메시하고 푼다. 같은 판에 패턴 밖 (127, 11) mm에 지름 1 mm 관통 구멍 하나를 더하면 F = 401; 추정 경로와 실행 모두 메시 전에 CAD_MESH_LIMIT {reason: time, estimate: 401, limit: 400}으로 거부하고 메시는 만들어지지 않는다. *메모:* claude/cad6b-batch b96a8a37d 경로(main, 버전 9 7절 시간 검사 없음)에서 봄: F = 400 판은 h = 2 mm에서 메시되고 풀린다(사면체 74,157, 36 s), F = 401 판도 그렇다(74,249) — 두 판은 그 검사로만 갈린다. 처음 설계(지름 0.4 mm 구멍 1.1 mm 간격)는 메시의 sliver 검사(CAD_MESH_QUALITY)에 걸렸고 count 100은 버전 8의 count 한도 64를 넘었다; 둘 다 등록하지 않았다. |
| CP1 | 연결 | 자기 자신과 비교한 모델: 모든 차가 정확히 0 | SW3의 막대(L = 20 mm)를 같은 문서·설정으로 두 번 돌린 뒤 compareCadRecords(a, b, fields: true): 모든 요약 항목에 두 값이 있고 차는 정확히 0.0, 모든 장 배열 차(절점 변위, 사면체 von Mises와 주응력)는 어디서나 정확히 0.0. 연결(2026-12-14, claude/cad6c-integ fab3ac2cd에서): 요약 22개 항목 모두 두 값이 있고 차이는 정확히 0; 변위·von Mises·주응력 차이는 모든 곳에서 정확히 0. |
| CP2 | 연결 | 강성만 다른 두 실행은 한 메시에서 닫힌 형식대로 비교된다 | SW3의 막대(L = 20 mm)를 E 2e11 Pa(a)로, 다시 E 1e11 Pa(b)로 돌림: 메시 키가 같아 장이 비교된다. 모든 변위가 두 배라 요약 차 b − a는 모서리 변위 0.020279 mm와 하중 일 0.2 J(1e-9 상대), 하중 정확히 0, 반력과 von Mises는 10 kN과 200 MPa의 1e-9 안에서 0; 변위 장의 차는 기록 a의 변위와 그 최댓값의 1e-12 안에서 같다. 연결(2026-12-14, claude/cad6c-integ fab3ac2cd에서): 모서리 변위 차이 0.020279299790673284 mm(오차 3.8e-17 mm, 한도 2.0e-11), 하중 일 차이 0.20000000000000023 J(오차 2.2e-16, 한도 2.0e-10); 하중·반력·von Mises 차이는 정확히 0; 변위장 차이는 기록 a의 변위와 정확히 같다(한도 2.0e-17 m). |
| CP3 | 연결 | 계약이 거부하는 비교: 다른 종류, 다른 메시, 지도 없음 | SW3의 막대를 L = 20, 40 mm로 돌림: 장을 포함하면 compareCadRecords가 CAD_COMPARE {reason: mesh}로 거부(메시 키 다름); 장 없이 하면 요약 차를 준다. 경로가 만든 것이 아니라 비교 함수에 직접 주는 입력 둘: 기록 a와 그 장에서 마지막 절점을 뺀 사본(같은 메시 키·다른 메시, 처리기가 다르면 생길 수 있음, 6b TE4 참조)은 {reason: mesh}로, 지도를 뺀 사본은 {reason: maps}로 거부. 같은 문서의 구조 기록과 전기 기록은 {reason: kind}로 거부. 연결(2026-12-14, claude/cad6c-integ fab3ac2cd에서): 두 길이와 마지막 절점을 뺀 사본은 CAD_COMPARE {reason: mesh}, 장 없는 사본은 {reason: maps}, 구조 대 전기는 {reason: kind}로 거부; 장 없이는 두 길이가 모든 요약 차이를 준다. |
| EX1 | 연결 | 독립 파서로 읽은 MSH 내보내기는 기록의 메시와 비트 같다 | SW3의 막대(L = 20 mm), h = 2 mm: 메시 내보내기(POST /api/model3d/cad/export/msh, MSH 4.1 ASCII)를 cad_export_readers.read_msh(Gmsh 4.1 형식 설명으로 작성; 검사하는 작성기나 판독기를 가져오지 않음)로 읽음: 절점은 태그 순서로 기록의 nodes_m과 비트 같고(미터 좌표를 같은 double로 읽히게 씀), 사면체는 기록의 것과 순서까지 같고, 각 사면체의 부피 물리 그룹은 몸체 ID로 이름 붙고, 면 참조마다 그 이름의 면 물리 그룹 삼각형이 기록의 boundary_faces 항목과 같다(절점 세 짝의 집합). 연결(2026-12-14, claude/cad6c-integ fab3ac2cd에서): 절점 349개는 비트 단위로, 사면체 1017개는 순서와 몸체까지, 면 그룹 6개는 기록과 같다. |
| EX2 | 등록 | MSH 내보내기는 gmshio로 같은 메시로 읽힌다 | EX1의 내보내기를 계약 버전 12 10절대로 gmshio.read_msh로 다시 읽음: 기록과 같은 절점(비트), 사면체, 영역, 경계 면, 그리고 EX1 손 판독기와 같음. |
| EX3 | 등록 | 독립 판독기로 읽은 VTU 내보내기는 기록의 장과 비트 같다 | SW3의 막대(L = 20 mm), h = 2 mm를 VTU로 내보내 cad_export_readers.read_vtu(VTK XML 형식; meshio도 simcase.export도 가져오지 않음)로 읽음. 인코딩은 계약 버전 12 10절대로: UnstructuredGrid, 인라인 binary base64, zlib, UInt32 머리, LittleEndian. 구조 기록: Points는 field.nodes_m, connectivity는 field.tetrahedra(모든 셀 형식 10), 점 배열 displacement는 displacement_m, 셀 배열 von_mises_stress, principal_stress_1, principal_stress_2, principal_stress_3은 von_mises_pa와 principal_stress_pa의 세 열, regions는 field.regions, 모두 비트 같음; FieldData units는 이들에 m와 Pa를 주고 regions는 뺀다. 같은 문서의 전기 기록(side/left 0.1 V, side/right 0 V): electric_potential(점, V)와 current_density(셀, 3성분, A/m²) 비트 같음. 과도 열(start 400 K, 300 K에서, 0.5 s 20 걸음, 10마다 저장이라 저장 시각 3개): time_index 없는 VTU 경로는 정확히 fields_0.vtu, fields_1.vtu, fields_2.vtu, fields.pvd를 담은 ZIP 하나로 답하고(계약 버전 12 10절, 6afd0495c), 그 시간 단계는 기록의 saved_s, 파일들은 export_cad_time_series가 기본 이름으로 쓰는 것과 바이트까지 같음; 각 VTU의 temperature(점, K)는 그 시각 temperature_k와 비트 같음; time_index k면 경로는 그 VTU 하나로 답하고 ZIP의 fields_<k>.vtu와 바이트까지 같음; Content-Disposition은 <모델 이름>-<연구 ID>.zip(또는 .vtu), 그 밖의 문자는 _. 열-구조(기준 300 K, start를 잡은 정상 열): VTU 하나에 하중 온도, 변위, von Mises 비트 같음. |
| EX4 | 등록 | 요약·훑기 CSV는 기록의 숫자로 읽힌다 | SW5의 훑기: cadSweepCsv를 cad_export_readers.read_csv(BOM 없는 UTF-8, \n 줄 끝, RFC 4180)로 읽으면 머리글은 value, status, code와 처음 나온 순서의 모든 요약 이름; 점마다 순서대로 한 행, value 칸은 기록 값과 같은 double; 거부된 행은 status refused, 그 코드, 빈 요약 칸; 완료된 행의 칸은 그 요약의 double로 읽힌다. 첫 완료 점의 보통 실행 기록에 대한 cadSummaryCsv는 머리글 name, value와 요약 항목마다 한 행, 순서대로, 같은 double. 글 자체도 계약대로다: 모든 숫자 칸은 기록 double의 ECMAScript Number::toString과 정확히 같고(cad_export_readers.js_number, Node로 확인), 모든 행 뒤에 \n, 서버 CSV 내보내기는 cadSummaryCsv·cadSweepCsv와 같은 바이트를 준다. |
| EX6 | 등록 | 과도 시계열 CSV는 기록의 열 값으로 읽힌다 | TH1d의 평판을 0.5 s까지 20 걸음(10마다 저장), h = 2 mm: cadTimeSeriesCsv와 서버 CSV 내보내기(table time_series)는 같은 바이트; cad_export_readers.read_csv로 읽으면 머리글은 time_s, conditions_w/<start 조건>, bodies/body3/minimum_k, bodies/body3/maximum_k, bodies/body3/stored_j; 기록 times_s의 시각마다 한 행(21행, 저장 시각만이 아니라 모든 걸음), 시각과 몸체 값은 기록 double을 Number::toString으로 쓴 것, 조건 칸은 첫 행에서 비고 그 밖에는 그 행의 시각에서 끝나는 구간의 열률. |
| EX5 | 등록 | 재현 꾸러미는 문서의 정확한 바이트를 담고 같은 기록으로 다시 돌아간다 | SW3의 막대(L = 20 mm), h = 2 mm: 꾸러미(POST /api/model3d/cad/export/bundle)는 정확히 manifest.json, document.json, record.json의 ZIP. document.json은 기록의 문서를 JSON.stringify가 쓰는 바이트 그대로(cad_export_readers.js_json, Node로 확인); manifest는 {format: openphysics-cad-run, version: 1, result, study, settings, mesh_key, versions, document_sha256}, document_sha256은 document.json 바이트의 SHA-256, result·study·settings·mesh_key는 기록의 것, versions는 기록의 versions를 담음; record.json은 기록으로 읽힌다. document.json을 manifest의 설정으로 같은 환경에서 돌리면 run과 measured를 빼고 record.json과 같은 기록. |
| EX7 | 등록 | 지도 없는 기록은 MSH나 VTU로 내보낼 수 없다 | SW3 막대의 기록에서 지도를 뺀 것(판독기가 지도 없이 받아들이는 기록)을 MSH와 VTU 내보내기 경로에 보내면 둘 다 CAD_EXPORT, params {reason: maps}로 거부한다. |
| EX8 | 등록 | 내보내기 경로는 계약이 허용하지 않는 시각 색인, 표, 본문을 거부한다 | TH1d 평판을 과도 연구(0.5 s 20 걸음, 10마다 저장: 저장 시각 3개)와 정상 열 실행으로, h = 2 mm(계약 버전 12 10절, 6afd0495c). VTU 경로는 과도 기록의 time_index 3(범위 밖), −1(음수 색인 없음), 1.5, "0", true와 정상 기록의 0(−1이나 없음만)을 최상위 path /time_index의 CAD_SCHEMA로(params 없음) 거부하고, 정상 기록의 −1은 VTU 하나로 답한다. CSV 경로는 table fields를 /table의 CAD_SCHEMA로 거부한다. simcase.export.export_cad_record는 같은 색인(그리고 1.0)을 CAD_SCHEMA, params {path: /time_index}인 simcase.export.Refused로 거부하며 아무것도 쓰지 않고, 맞지 않는 접미사(계열에 .vtu)에는 ValueError, 이미 있는 출력에는 FileExistsError를 내며, 접미사보다 time_index를 먼저 본다(틀린 색인과 출력 wrong.txt면 Refused). 내보내기 경로에 256 MiB + 1 바이트 본문을 보내면 Content-Length가 알릴 때와 그 없이 흘려 보낼 때 모두 HTTP 413으로 답한다. |
| LM3 | 등록 | 모든 기록은 측정 비용을 뜻 밖에 담는다 | SW3의 막대를 한 번 돌리고 두 길이로 훑음: 각 기록의 measured는 elapsed_s > 0, 모든 단계 초 ≥ 0이고 그 합은 elapsed_s(+1e-6 s) 이하, max_rss_mb는 null 또는 > 0; 훑기의 measured는 점마다 그런 항목 하나. measured를 뺀 실행 기록도 기록 판독기를 통과한다. |
| RP1 | 등록 | 같은 환경의 재실행은 같은 기록을 준다 | SW3의 막대를 한 기계 한 프로세스에서 두 번 돌림: 두 기록은 run과 measured를 빼면 JSON으로 같다(계약 버전 12 10절), 장 배열도 바이트까지. 한 환경(한 처리기)으로 등록: 메시의 처리기 의존은 열린 항목(6b TE4). |
| PK1 | 등록 | 작업기 고지는 링크하는 모든 크레이트와 라이선스를 나열한다 | tools/studio_cad/build.py가 만든 작업기: 바이너리 옆 notices.txt와 --notices 출력은 같은 글; 대상 플랫폼 빌드의 normal 의존 그래프의 모든 크레이트(시험이 cargo metadata와 lock 파일에서 직접 읽음)와 바이너리가 링크하는 모든 표준 라이브러리 크레이트(std, core, alloc 등 rustc가 알리는 것)가 버전과 라이선스 식과 함께 나오고, solidcore NOTICE 글이 들어 있다. 설치된 휠 점검(계약 버전 12 12절)은 바이너리 배포 결정을 기다린다. *메모:* 설치된 휠 점검 PK2는 바이너리 배포(사용자 결정) 뒤로 남긴다. |
| TW1 | 등록 | Studio의 기록 함수는 쌍둥이 고정 자료를 비트 단위로 낸다 | tests/simcase/cad_sweep_twins.json의 모든 입력을 Studio 기록 모듈(A 트랙의 JavaScript, 기준): cadRecordSummary, cadSummaryUnit, cadSummaryCsv, cadTimeSeriesCsv, cadSweepCsv, cadSweepPoint에 주면: 기록 13개의 요약은 고정 자료의 [name, value] 쌍과 같고(이름과 순서 정확히, 값은 같은 double) cadSummaryUnit은 각 이름의 단위를 고정 자료대로 주고, 요약 CSV와 과도 열 부분이 있는 세 기록의 시계열 CSV는 고정 자료의 글과 바이트까지 같고, 훑기 기록의 CSV는 그 글과 같고, 점 문서 15개(치수, 기능, 있는 재료 성질과 없는 성질, 조건 값, 없는 몸체 heat_source_density)는 고정 자료의 JSON.stringify 글과 같다. 고정 자료는 cad_sweep_reference.py가 계약 버전 12 글(278fce34; 단위는 d7f494aa)만으로 만들었고 모든 기록 종류와 부분 순서를 덮는다. |
| TW2 | 등록 | 서버의 요약, 표, 점 문서는 쌍둥이 고정 자료를 비트 단위로 낸다 | tests/simcase/cad_sweep_twins.json의 모든 입력을 서버의 Python(C 트랙): 요약, CSV 표, 훑기가 돌리는 점 문서에 주면: 기록 13개의 요약은 고정 자료의 [name, value] 쌍과 같고(이름과 순서 정확히, 값은 같은 double), 요약 CSV와 과도 열 부분이 있는 세 기록의 시계열 CSV는 고정 자료의 글과 바이트까지 같고, 훑기 기록의 CSV는 그 글과 같고, 점 문서 15개(치수, 기능, 있는 재료 성질과 없는 성질, 조건 값, 없는 몸체 heat_source_density)는 고정 자료의 JSON.stringify 글과 같다. 고정 자료는 cad_sweep_reference.py가 계약 버전 12 글(278fce34; 단위는 d7f494aa)만으로 만들었고 모든 기록 종류와 부분 순서를 덮는다. |
