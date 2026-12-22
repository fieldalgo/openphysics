# CAD 정리와 영역 수용 기준(사전 등록)

[English](../../../../../packages/simcase/cad_cleanup_acceptance.md) | **한국어**

[CAD 문서 버전 16](cad_document_v16.md) · [검증](../../validation/index.md)

## 상태와 범위

이 페이지는 Studio CAD 8c단계(`repair`, `defeature`)와 8d단계(`enclosure`, `cavity`), 그리고 `repair`의 바탕인 버전 16
4.4절의 열린 껍질 목록의 사례 모음을 정합니다. RA 사례는 계획 중인 조립체 둘러싸기(6.1절 마지막 단락)를 다루며, 읽기와 작업자가 `regions` 키를 알기 전인
2026-12-22에 `claude/cad8-prep-grammar` `096093fc3`의 글에 대해 등록했습니다. 조립 가져오기(IA)와 IGES는 여기서 다루지 않습니다.

모음은 2026-12-22에 `claude/cad8-batch-3` `66b7e552d`(cad_document_v16.md 4.4, 5, 6, 7, 9, 12절)에 대해, 그 절들의 구현보다
먼저 등록했습니다. 기대값은 모두 구성에서 나옵니다: 손으로 만든 STEP 파일, 문서의 치수, 닫힌 꼴입니다. 맞추거나 구현에서 읽은 값은
없습니다. 계약 글의 빈틈은 아래와 모음에 적었고, 빈틈에 기대는 사례는 그렇다고 적습니다.

모음은 [`tests/simcase/cad_cleanup_cases.json`](../../../../../../tests/simcase/cad_cleanup_cases.json)이고 사례
44개입니다: IO1–IO6, CR1–CR11, CD1–CD11, RE1–RE9, RC1–RC3, 그리고 RA1, RA1b, RA2, RA2b.
[`test_cad_cleanup_corpus.py`](../../../../../../tests/simcase/test_cad_cleanup_corpus.py)는 구현 없이 사례의 꼴, STEP 파일이
생성기의 바이트와 같은지, 파일 자체의 꼭짓점에서 구한 자유 모서리·고리·틈·봉합 추정, 그리고 모든 부피·면적·열흐름을 따로 계산해
확인합니다. 실행기는 구현이 착지하면 씁니다.

## 파일

[`cad_cleanup_steps.py`](../../../../../../tests/simcase/cad_cleanup_steps.py)가 평면으로 된 10 mm 정육면체나 그 면 하나의 파일 열 개를
`tests/simcase/data/cad_step/stage8/`에 씁니다. 두 면은 같은 두 꼭짓점을 쓸 때만 모서리를 나누므로, 제 꼭짓점을 가진 면은 그
모서리를 자유롭게 남깁니다:

- `s8_box_closed.step`: 닫힌 정육면체
- `s8_box_shift_0p01.step`, `s8_box_shift_0p5.step`: 제 꼭짓점의 윗면을 0.01·0.5 mm 띄움
- `s8_box_tilt.step`: 윗면이 z = 10.02 + 0.003 y mm, 틈 0.02–0.05 mm
- `s8_box_open_top.step`: 윗면이 없고, 껍질은 `MANIFOLD_SOLID_BREP` 안에서 여전히 닫혔다고 선언
- `s8_box_surface.step`: 같은 다섯 면을 `SHELL_BASED_SURFACE_MODEL`의 `OPEN_SHELL`로
- `s8_box_shift_0p2.step`, `s8_box_shift_0p3.step`: 윗면을 0.2·0.3 mm 띄움
- `s8_square_open_solid.step`, `s8_square_surface.step`: 10 mm 정사각형 하나를 솔리드로, 표면 모델로 선언

## 허용 오차

평면과 해석적 곡면으로 둘러싸인 몸체의 버전 7 부피·면적은 반올림 안에서 정확합니다(5a단계 근거, `cad_part_cases.json`
`tolerances`). 그래서 정확한 값은 상대 1e-9로 판정합니다. 꿰맨 껍질은 파일의 면을 그대로 두므로, 그 솔리드는 정육면체와 틈을 더한
정육면체 사이에 있다는 것만 압니다. 그런 사례는 범위를 줍니다.

## 기준

- 구성: 사례의 치수에서 나오는 정확한 부피·면적·개수·틈. CD1–CD10의 판은 V₀ = 11642.4972603 mm³입니다.
- 파일: STEP 파일 자체의 꼭짓점에서 다시 구한 자유 모서리·고리·틈.
- 닫힌 꼴: 1차원 전도(CR8, CD9, RE9). 작은 선형 풀이로 다시 계산합니다.

## 계약 빈틈

- **G1.** 4.4절은 '가장 가까운 자유 모서리'의 거리를 어떻게 재는지 말하지 않습니다. 가장 짧은 거리로 재면 띄운 윗면의 옆 모서리가 모퉁이에서 수직인 윗면 모서리(0.01 mm)와 짝만큼 가까워 `repairable_at_mm`이 null일 수 있습니다. 여기서는 '모서리의 한 점에서 다른 모서리까지의 가장 큰 거리'(길이를 따라)로 읽어 등록했습니다.
- **G2.** 빠진 면의 `largest_gap_mm`은 G1에 달려 있어 IO4는 기록만 하고 판정하지 않습니다.
- **G3.** 5.1절의 덧댐은 '이웃이 그 평면이면 평면, 아니면 접하게'입니다. 열린 정육면체의 고리는 평면이지만 이웃은 그에 수직입니다. 12절('빠진 평면 면의 `patch_holes`(정확한 부피)')에 따라 고리의 평면에 평면 덧댐으로 등록했습니다.
- **G4.** 5.2절 응답은 '찾은, 지운, 남긴' 묶음을 적습니다. 주어진 크기 안의 묶음으로 등록했고, 크기보다 큰 묶음도 적는지는 열어 두었습니다.

조정이 2026-12-22에 넷을 모두 정했고, 트랙 A의 계약 글을 기다립니다. G1은 모서리를 따라 잰 가장 큰 거리입니다(구현이 다르면 다시
판단). G2는 그 정의에서 따라 나오는 뜻을 계약에 적습니다. G3은 한 평면 위의 고리를 평면으로 덧댑니다(커널 동작은 트랙 F가 확인). G4는
응답이 준 크기 안의 묶음만 적습니다(지운 것이든 남긴 것이든). 넷 모두 등록한 해석과 같아서 기대값은 바뀌지 않았습니다. CD1의 문구만
크기 밖의 묶음은 응답에 없다고 고쳤습니다.

**`cac40af20`에 맞춘 수정**(트랙 A의 검토, 2026-12-22): 응답 키를 계약의 자리로 옮겼습니다(`bodies[i].repairs[j]`의 `nothing`,
`method`, `repaired.patched`, `tolerance_excused`, `largest_tolerance_mm`; `bodies[i].defeatures[j].groups`의 `kept`와
`params` `{"tangent_deg": 0.5, "axis_point": 0.5}`; repair `open`의 `measured_on`). IO4와 CR5는 이제 구멍 폭 10 mm(G2)를
판정합니다. 등록된 값은 바뀌지 않았습니다.

## 사례

| 사례 | 상태 | 제목 | 기준 | 시스템 | 기대 | 계약 빈틈 |
|---|---|---|---|---|---|---|
| IO1 | 등록 | 닫힌 정육면체는 열린 껍질 다섯 키가 null | 파일 | Linux, macOS, Windows | 닫힌 솔리드 하나, 다섯 키 모두 null | — |
| IO2 | 등록 | 윗면을 0.01 mm 띄우면 자유 모서리 8, 평면 고리 2, 틈 0.01 mm | 파일 | Linux, macOS, Windows | `open_solid`, 자유 모서리 8, 4모서리·40 mm·평면 고리 2, 최대 틈 0.01 mm(1e-6 mm), 추정값 [0.01, 0.010001] mm(올림), 가져오기는 같은 키로 `CAD_IMPORT` `open`, 나열된 추정값으로 `repair`하면 닫힘: 면 6, 1000 ≤ V ≤ 1001 mm³, 600 ≤ A ≤ 600.4 mm² | G1 |
| IO3 | 등록 | 기운 윗면(틈 0.02–0.05 mm)의 최대 틈은 0.05 mm | 파일 | Linux, macOS, Windows | 자유 모서리 8, 40·40.00009 mm 평면 고리, 최대 틈 0.05 mm, 추정값 [0.05, 0.050001] mm(올림), 그 값의 `repair`로 닫힘, 1000 ≤ V ≤ 1005 mm³ | G1 |
| IO4 | 등록 | 윗면이 없으면 자유 모서리 4, 평면 고리 1, 봉합 추정 없음 | 파일 | Linux, macOS, Windows | `open_solid`, 자유 모서리 4가 평면 40 mm 고리 하나, `repairable_at_mm` null, `largest_gap_mm`은 구멍 폭 10 mm(G2, v16 4.4), 가져오기는 `open` | G2 |
| IO5 | 등록 | 표면 모델로 선언된 다섯 면은 `surface_model` | 파일 | Linux, macOS, Windows | `surface_model`, 나머지 네 키 null | — |
| IO6 | 등록 | 윗면을 0.5 mm 띄우면 추정 0.5 mm, 그 값의 `repair`로 닫힘 | 파일 | Linux, macOS, Windows | 자유 모서리 8, 최대 틈 0.5 mm, 추정값 [0.5, 0.500001] mm(올림), 그 값의 `repair`로 닫힘: 1000 ≤ V ≤ 1050 mm³, 600 ≤ A ≤ 620 mm² | G1 |
| CR1 | 등록 | 0.02 mm `repair`가 0.01 mm 틈을 꿰매고 면 출처는 유지 | 파일, 구성 | Linux, macOS, Windows | 닫힘·유효, 면 6이 파일 출처 유지, 1000 ≤ V ≤ 1001 mm³, 600 ≤ A ≤ 600.4 mm², 응답에 `repaired`, 두 재생 동일 | — |
| CR2 | 등록 | 0.005 mm `repair`는 0.01 mm 틈을 못 닫아 `open`으로 거부 | 파일, 구성 | Linux, macOS, Windows | `repair` 명령 위치에 `CAD_REPAIR` `open`, `params` 자유 모서리 8, 틈 0.01 mm, 추정 [0.01, 0.010001] mm, 모델은 편집 가능 | G1 |
| CR3 | 등록 | `gap_mm` 한계: 1 mm는 받고 0과 1 mm 초과는 거부 | 파일, 구성 | Linux, macOS, Windows | `gap_mm` 1은 0.5 mm 파일을 닫음, 0·1.0000001·1.5는 `CAD_RANGE` | — |
| CR4 | 등록 | `patch_holes`가 빠진 평면을 메우고 부피·면적이 정확 | 파일, 구성 | Linux, macOS, Windows | 닫힘·유효, V 1000 mm³·A 600 mm²(1e-9), 상자 정확, `patched` 1, 덧댄 면 출처 `<repair>/patch/0`, 참조 `<body>/<repair>/patch/0`, z = 10 mm 평면, 100 mm² | G3 |
| CR5 | 등록 | `patch_holes` 없이 빠진 면은 `open` | 파일, 구성 | Linux, macOS, Windows | `CAD_REPAIR` `open`, 자유 모서리 4, 최대 틈 10 mm, 추정 null, `measured_on` 있음 | — |
| CR6 | 등록 | 닫힌 정육면체는 할 일 없음: 유지, `nothing` true | 파일, 구성 | Linux, macOS, Windows | 유지, `nothing` true, V 1000 mm³(1e-12), 출처 그대로, 짧은 모서리·조각 0을 줘도 같음 | — |
| CR7 | 등록 | 허용 오차를 넘는 `short_edge_mm`·`sliver_mm`는 `unsupported` | 파일, 구성 | Linux, macOS, Windows | 각각 `CAD_REPAIR` `unsupported`, `params` 키, 값 1, 몸체 허용 오차 | — |
| CR8 | 등록 | 덧댄 면을 통한 열: 정육면체를 지나는 10 W가 정확 | 파일, 구성, 닫힌 꼴 | Linux, macOS, Windows | 덧댄 면 400 K, 밑면 300 K, k 10 W/(m K): 10 W(1e-9), T = 300 + 10 z/mm K | — |
| CR9 | 등록 | 정사각형 하나를 닫는 repair는 부피가 없다: `invalid`, checks에 volume | 파일 | Linux, macOS, Windows | 정사각형은 `open_solid`, 자유 모서리 4, 평면 40 mm 고리 하나, 추정 없음. `patch_holes` `repair`는 `CAD_REPAIR` `invalid`, `checks`에 `"volume"`, `volume_mm3`은 null이거나 1e-9 × (10√2)³ = 2.83e-6 mm³ 이하(`228bedd6a`에 대해 등록) | — |
| CR10 | 등록 | 표면 모델은 repair로 넘어가지 않는다: 가져오기가 `open`으로 거부 | 파일 | Linux, macOS, Windows | 정사각형 하나와 다섯 면 집합을 각각 표면 모델로 가져온 뒤 repair: 가져오기 위치에 `CAD_IMPORT` `open`, repair에 닿지 않음(`228bedd6a`) | — |
| CR11 | 등록 | 0.2·0.3 mm 들린 뚜껑은 연장으로 닫힘: 부피·면적 정확, 면제 없음 | 파일 | Linux, macOS, Windows | 나열된 추정값(들림 1e-6 mm 안)으로 repair: 닫힘·유효, 면 6, V = 1000 + 100 g(1020, 1030 mm³), A = 600 + 40 g(608, 612 mm²) 1e-9, `method` `extend`, `tolerance_excused` false, `largest_tolerance_mm` null 또는 ≤ 1e-3 mm(`c7ed82cef`에 대해 등록) | — |
| CD1 | 등록 | `holes_mm` 5는 지름 2·3(막힌 구멍, 바닥 포함)·4 구멍을 지우고 8은 남김 | 구성 | Linux, macOS, Windows | 지름 2·4·3 mm(막힌 구멍과 바닥) 제거, V = V₀ + 그 부피(1e-9) | G4 |
| CD2 | 등록 | `fillets_mm` 1은 반지름 0.5·1 필렛을 지움 | 구성 | Linux, macOS, Windows | 반지름 1·0.5 mm 필렛 제거, V = V₀ + 5(1 − π/4)(1 + 0.25) mm³ | G4 |
| CD3 | 등록 | `chamfers_mm` 1.5는 1.414 mm 모따기를 지우고 1.4는 아무것도 | 구성 | Linux, macOS, Windows | 1.5: √2 mm 모따기 제거, V₀ + 2.5 mm³; 1.4: `groups` [], V₀ | — |
| CD4 | 등록 | 모두 지우면 60 × 40 × 5 상자: 부피·면적·면 6이 정확 | 구성 | Linux, macOS, Windows | 구멍 4·필렛 3·모따기 1 제거, 면 6, V 12000 mm³, A 5800 mm², 상자 정확 | — |
| CD5 | 등록 | `keep`이 4 mm 구멍을 통째로 남김 | 구성 | Linux, macOS, Windows | 4 mm 구멍 묶음 `kept` true, V = 12000 − 20π mm³ | — |
| CD6 | 등록 | 지름 3 보스는 구멍이 아니다: 2 mm 구멍만 지움 | 구성 | Linux, macOS, Windows | 2 mm 구멍만 제거, 보스 유지, V = 2000 + 4.5π mm³ | — |
| CD7 | 등록 | 어떤 특징보다 작은 크기는 아무것도 찾지 않음 | 구성 | Linux, macOS, Windows | `groups` [], V₀, 거부 아님 | — |
| CD8 | 등록 | 거부: 크기 없음, 0, 대각선 초과 | 구성 | Linux, macOS, Windows | {}는 `CAD_SCHEMA`, 0과 80 mm는 `CAD_RANGE`, 72 mm는 받음(대각선 72.284 mm) | — |
| CD9 | 등록 | 형상 단순화한 판의 정상 열은 상자의 닫힌 꼴, 원래 판은 덜 전도 | 구성, 닫힌 꼴 | Linux, macOS, Windows | 두 고정 면이 해석됨, 단순화 판 3.3333 W(1e-9), 원래 판은 0보다 크고 그보다 작음 | — |
| CD10 | 등록 | 형상 단순화는 결정적 | 구성 | Linux, macOS, Windows | 두 재생에서 같은 묶음·면·순서 | — |
| CD11 | 등록 | 지울 수 있는 구멍 옆에 커널이 닫지 못하는 접시 구멍: failed는 그 묶음만, keep에 넣으면 성공 | 구성 | Linux, macOS, Windows | 20 × 20 × 5 mm 판, 2 mm 구멍과 위 1 mm를 45°로 6 mm까지 접시 낸 4 mm 구멍(원뿔은 평면이 아니라 모따기가 아님). `holes_mm` 5는 `CAD_DEFEATURE` `kernel`, `failed`는 4 mm 구멍 묶음 하나뿐, `complete` true, 몸체 그대로. 그 묶음의 면을 `keep`에 넣으면 2 mm 구멍만 지우고 4 mm는 남김, V = 2000 − 20π − 7π/3 mm³(1e-9)(`c062ae46a`에 대해 등록. 커널이 구멍을 닫을 수 있는지는 커널의 성질이라 결과가 다르면 다시 등록하지 않고 보고함) | — |
| RE1 | 등록 | 여백 5 mm 상자 둘러싸기: 영역 8000 mm³ | 구성 | Linux, macOS, Windows | 영역 8000 mm³, 상자 [−5, 25] × [−5, 15] × [−5, 10], 바깥 참조 6·2700 mm², 전체 면적 3400 mm² | — |
| RE2 | 등록 | 축별 여백, z 아래 0: 둘러싸기 바닥이 판의 바닥 | 구성 | Linux, macOS, Windows | 2910 mm³, 상자 [−1, 22] × [−3, 14] × [0, 10] | — |
| RE3 | 등록 | z축 원통, 반경 여백 2, 축 여백 양쪽 1 | 구성 | Linux, macOS, Windows | R = √125 + 2 mm, 중심 (10, 5), z −1–6, V = 7πR² − 1000 mm³, `side`·`low`·`high` | — |
| RE4 | 등록 | 여백 0 x축 원통은 영역을 네 조각으로 남김: `pieces` 거부 | 구성 | Linux, macOS, Windows | R = √31.25 mm, 길이 20 mm, 자르면 판의 긴 모서리를 따라서만 닿는 네 조각이 남음: `CAD_ENCLOSURE` `pieces`, `count` 4, `bodies`는 판의 것(2026-12-22 수정, 원래 기대는 20πR² − 1000 mm³의 영역, 6.1절이 조각을 거부로 정한 뒤) | — |
| RE5 | 등록 | 상자 중심에서 모서리를 지나는 구, 여백 1 | 구성 | Linux, macOS, Windows | R = √131.25 + 1 mm, 중심 (10, 5, 2.5), V = 4πR³/3 − 1000 mm³, `surface` | — |
| RE6 | 등록 | `subtract` false는 겹침을 두고 메싱이 겹침으로 거부 | 구성 | Linux, macOS, Windows | 9000 mm³, 메싱은 버전 6 겹침으로 거부 | — |
| RE7 | 등록 | `around` all: 판과 떨어진 5 mm 정육면체를 감쌈 | 구성 | Linux, macOS, Windows | 3789 mm³, 상자 [−2, 37] × [−2, 12] × [−2, 7] | — |
| RE8 | 등록 | 거부: 빈 `around`, 음수 여백, 1e6 mm 초과 | 구성 | Linux, macOS, Windows | `CAD_ENCLOSURE` `empty`, −1과 2e6은 `CAD_RANGE`(한도 1e6 mm) | — |
| RE9 | 등록 | 접착된 영역을 지나는 직렬 열: 열흐름과 경계 온도가 정확 | 구성, 닫힌 꼴 | Linux, macOS, Windows | 영역 1000 mm³, 접착 접촉 1, 3.636364 W(1e-9), 경계 390.9091 K(4e-7 K) | — |
| RC1 | 등록 | 속 빈 구의 공동은 안쪽 공: 288π mm³ | 구성 | Linux, macOS, Windows | 288π mm³, from은 그대로 4π(1000 − 216)/3 mm³, 벽 `<cavity>/wall/<n>`, 접착 접촉 1 | — |
| RC2 | 등록 | 빈 곳 둘인 상자: 0과 1은 둘, 셋째는 거부 | 구성 | Linux, macOS, Windows | 빈 곳 0·1은 커널 순서로 64·96 mm³, 벽 각 6, 합 160, 빈 곳 2는 `CAD_CAVITY` `void`(count 2) | — |
| RC3 | 등록 | 빈 곳 없는 몸체는 `none`으로 거부 | 구성 | Linux, macOS, Windows | `CAD_CAVITY` `none` | — |
| RA1 | 등록 | 떨어진 두 인스턴스를 둘러싼 공기 상자: 부피와 접촉 면적이 정확 | 구성 | Linux, macOS, Windows | 영역 바디 `<id>:<body>`, 상자 [−5, 55] × [−5, 15] × [−5, 10], 16000 mm³, 700 mm² 접착 접촉 둘 | — |
| RA1b | 등록 | 면끼리 닿은 두 인스턴스: 영역은 각각 650 mm², 둘은 50 mm²를 나눔 | 구성 | Linux, macOS, Windows | 상자 [−5, 45] × [−5, 15] × [−5, 10], 13000 mm³, 접촉 50·650·650 mm² | — |
| RA2 | 등록 | 돌린 막대: 영역 상자는 놓인 원통의 정확한 상자이지 돌린 상자의 상자가 아님 | 구성 | Linux, macOS, Windows | r 5, L 20 mm 막대를 (1, 1, 1) 둘레로 90° 돌림: 축마다 중심 ± (L/2 \|aᵢ\| + r √(1 − aᵢ²)) + 2 mm(1e-9 mm), 돌린 지역 상자의 상자는 기록만 하며 한쪽마다 0.5 mm 넘게 큼, 부피는 상자 − 500π mm³, 접촉 250π mm² | — |
| RA2b | 등록 | z 둘레로 45° 돌린 판: 놓인 꼭짓점에서 영역 상자 | 구성 | Linux, macOS, Windows | 상자 [−10/√2 − 2, 20/√2 + 2] × [−2, 30/√2 + 2] × [−2, 7], (30/√2 + 4)² × 9 − 1000 mm³, 접촉 700 mm² | — |
