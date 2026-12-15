# CAD 스터디별 메시와 장 전달 수용 기준(사전 등록)

[English](../../../../../packages/simcase/cad_transfer_acceptance.md) | **한국어**

[CAD 문서 버전 15](cad_document_v15.md) · [검증](../../validation/index.md)

## 상태와 범위

이 페이지는 Studio CAD 7d단계 첫 부분(버전 15)의 수용 기준과 사례 모음을 정합니다: 스터디마다 다른 메시와 그 사이의 장 전달(보간, 보존 투영, 원천 메시 밖의 절점). 부분 재계산(7d-2)은 범위 밖입니다.

이 모음은 2026-12-15에 `claude/cad7d-contract` `902e2a9bf`(cad_document_v15.md 9, 10, 13절)에 대해 구현 전에 등록했습니다. 모든 기대 차수와 한도는 계약에서 나오며(9.2–9.4절), 차수 하한은 기대 차수의 4분의 3입니다(13절). 맞춘 수치는 없습니다. 사례마다 세분 방식(S: 원천 고정, 표적 세분; B: 고정 비율로 둘 다 세분), 기준, 실행 시스템을 적습니다. E가 찾은 계약 글의 빈틈은 조정에 보고했고, 계약이 `266e7712d`에서 모두 답해 사례마다 자체 커밋으로 고쳤으므로 '계약 빈틈' 열은 이제 비어 있습니다. E가 잰 요소 한도 초과 수준, TR4의 설정, 기록의 맵과 `heat_mesh`는 `5321b767d`에서 왔고, 사례마다 다시 자체 커밋으로 고쳤습니다.

모음은 [`tests/simcase/cad_transfer_cases.json`](../../../../../../tests/simcase/cad_transfer_cases.json)이며 사례 10개(TR1–TR9, TR3은 TR3a와 TR3b)입니다. [`test_cad_transfer_corpus.py`](../../../../../../tests/simcase/test_cad_transfer_corpus.py)는 구현 없이 사례의 모양, 차수 하한 규칙, 닫힌 꼴을 따로 다시 셉니다. [`test_cad_transfer_runner.py`](../../../../../../tests/simcase/test_cad_transfer_runner.py)는 모든 사례를 Studio의 스터디 실행으로 돌리고 10절이 정한 자리에서 기록을 읽습니다. 구현보다 먼저 썼으므로 구현이 들어올 때까지 실패하며, 아직 어떤 CI 목록에도 없습니다.

## 기준

- 닫힌 꼴: 모음에 적고 모음 시험이 다시 셈.
- scikit-fem 12.0.2(BSD-3-Clause): 원천 메시에서 P1 장을 표적 절점에서 평가; 쓰는 시험 안에서만 늦게 불러옴.
- 정확한 교집합: 표적과 원천 사면체의 교집합에서 적분(BSD-3-Clause scipy, 시험 전용, 늦게 불러옴; 전달의 구적과 독립). 교집합마다 꼭짓점을 열거해 scipy `ConvexHull`로 부피를 구하고, 잘린 쌍 101개마다 하나를 scipy `HalfspaceIntersection`으로 다시 구해 사면체 부피의 1e-9 안에서 맞아야 함.
- Gmsh는 쓰지 않음(GPL, 별도 프로세스).

## 사례

| 사례 | 상태 | 제목 | 방식 | 기준 | 시스템 | 기대 | 계약 빈틈 |
|---|---|---|---|---|---|---|---|
| TR1 | 등록 | 선형 온도가 더 고운 구조 메시로 정확히 옮겨진다 | 단일 | 닫힌 꼴 | Linux, macOS, Windows | 판을 400 K(x = 0)와 300 K(x = 20 mm)로 고정, `heat` 없는 `thermo_structural` 스터디, 열은 `heat_mesh` h 2 mm, 구조는 `mesh` 1.3 mm: 옮긴 절점 온도마다 T = 400 − 5 x/mm K와 400 K의 1e-12 안(P1은 선형 장을 그대로 담음, 9.2절); `interpolation` 전달 하나, `nodes_outside` 0, `max_outside_mm` 0. | — |
| TR2 | 등록 | 2차 온도가 더 고운 메시로 2차로 옮겨진다 | B(고정 비율 0.65로 둘 다 세분) | 닫힌 꼴, scikit-fem 12.0.2 | Linux | 판을 x 방향 슬래브로(L 20 mm, k 10 W/(m K)) 균일 열원 q = 1e7 W/m³, x 두 면을 300 K로 고정, 나머지 단열: T = 300 + q x (L − x)/(2k), 최고 350 K. `heat` 없는 `thermo_structural` 스터디, 열은 `heat_mesh` h 2, 1, 0.5 mm, 구조는 `mesh`로 각 0.65배(더 고운 표적): 옮긴 온도의 닫힌 꼴 대비 절점 최대 오차(원천 풀이 오차 포함)가 줄고, 가장 고운 두 수준 사이 차수 1.5 이상(기대 2, 9.2절); 수준마다 옮긴 값이 원천 장을 표적 절점에서 scikit-fem으로 P1 평가한 값과 원천 장의 최대 절댓값 대비 1e-12 안. 수준마다 원천 절점 값을 닫힌 꼴로 두면: 표적 절점마다 오차가 −(q/2k) Σ λ_i (x_i − x)²와 max |T|의 1e-12 안에서 같고, 가장 큰 오차가 P1 상한 max (q/2k) w²/4 이하(w는 원천 사면체의 x 폭). | — |
| TR3a | 등록 | 균일한 Joule 밀도는 정확히 옮겨지고 합계를 지킨다 | S(원천 고정) | 닫힌 꼴, 원천 메시의 적분 | Linux, macOS, Windows | EJ1의 막대(σ 1e5 S/m, L 20 mm, A 50 mm², 0.1 V: R 4e-3 Ω, I 25 A, P 2.5 W), 전기 h 0.5 mm, 열 0.65 mm: |relative_error_raw|가 1e-12 이하, 표적 사면체마다 원 밀도가 σ (V/L)² = 2.5e6 W/m³의 1e-12 상대 안(J = 0, 9.3절); 재조정한 합계가 원천 합계와 1e-12 안, I²R와 EJ2의 1e-9 안. | — |
| TR3b | 등록 | 동축 원통 껍질의 균일하지 않은 Joule 밀도: 합계는 정확, 국소 차수 1 | S와 B | 닫힌 꼴, 원천 메시의 적분, 정확한 교집합(scipy) | Linux | 반지름 5와 10 mm, 길이 10 mm, σ 1e5 S/m, 0.01 V: q = σ (V/ln 2)²/r², P = 2πσLV²/ln 2 = 0.906472 W; 바깥 면은 300 K로 고정(밀도는 이에 무관). 방식 S: 전기 h 2 mm, 열 2, 1, 0.5 mm; 원 밀도와 원천 밀도의 L1 거리가 줄고 차수 0.75 이상(기대 1), 표적 메시 위에서 사면체 교집합으로 정확히 적분하며 표적 사면체가 원천 메시 밖으로 나온 곳의 원천 밀도는 0으로 셈; 원 합계 오차가 줄어듦. 방식 B: 전기 2, 1, 0.5 mm, 열은 각 0.7배; 원천 합계의 P 대비 오차가 줄고 차수 1.5 이상(기대 2; 방식 S의 원천 합계는 바뀌지 않음); 원 밀도와 q의 L1 거리가 줄고 차수 0.75 이상. 모든 수준: 재조정한 합계가 원천 합계와 1e-12 안; 원천 메시 밖의 표적 절점이 모두 9.4절 한도 안, `max_outside_mm` 기록. | — |
| TR4 | 등록 | 두 메시의 연성 열탄성 판은 1차로 수렴한다 | B(고정 비율 1.3으로 둘 다 세분) | 실행 자체의 수준 | Linux | 20 × 10 × 5 mm 강판(E 2e11 Pa, ν 0.3, α 1.2e-5 1/K, k 50 W/(m K), ρ 7850 kg/m³, c 460 J/(kg K)), 처음 293.15 K, 윗면(z = 5 mm)을 393.15 K로 고정, 나머지 단열, 2 s까지 10걸음; x = 0 면 고정, `reference_kelvin` 293.15, `coupling.thermoelastic`; 끝 변위 x_k는 x = 20 mm 면의 면적 가중 평균 z 변위. 열은 h 2, 1, 0.5, 0.25 mm, 구조는 각 1.3배: 네 수준의 끝 변위와 `stored_j`; 연속 차이의 절댓값 D_k = |x_k − x_(k+1)|이 줄고 차수 log₂(D₂/D₃)가 0.75 이상(기대 1, 투영의 차수, 9.3절), 실행 자체의 수준에서. | — |
| TR5 | 등록 | 두 메시의 CJ1 연성 Joule 막대가 수렴한다 | 단일 | 원천 메시의 적분, 닫힌 꼴 | Linux | 첫 시간 수준(1000 s까지 50걸음)의 CJ1, 전기 h 0.5 mm, 열 0.7 mm: `CAD_COUPLING` 없음; 구간당 반복 수를 기록하고 첫 실행 뒤 E 갈래가 고정(기대 CJ1의 9 근처); 반복마다 재조정한 Joule 합계가 원천 합계와 1e-12 안; 두 메시 실행의 결과를 CJ1 자체 항목으로 판정, 후진 오일러 474.59727008596076 K 대비 1e-6 K 포함(CJ1의 장은 균일해 두 전달이 정확함). | — |
| TR6 | 등록 | 더 고운 메시의 절점이 거친 원통 메시 밖에 있어도 한도 안이면 받아들인다 | 단일 | 닫힌 꼴 | Linux, macOS, Windows | 꽉 찬 원통(반지름 10, 길이 20 mm), `heat` 없는 `thermo_structural` 스터디, 열은 `heat_mesh` h 2 mm·곡선 허용 0.1 mm, 구조는 `mesh` 0.5 mm·0.01 mm: 받아들임; `nodes_outside` 0보다 큼; `max_outside_mm`가 두 PLC의 `deviation_mm`로 셈한 dev_heat + dev_structure + max(1e-6 d, 1e-6 mm) 이하, d = 20√3 mm(접촉 항 3.464e-5 mm). `nodes_outside`는 구성상 0보다 큼: 고운 메시의 경계 절점은 참 원통 위에 있어 거친 메시의 내접 현 밖에 놓임. | — |
| TR7 | 등록 | 결함 주입: 편차 0은 CAD_TRANSFER outside로 거부된다 | 단일 | 닫힌 꼴 | Linux, macOS, Windows | TR6의 실행에서 열 메시가 보고한 원통 면의 `deviation_mm`을 `cad_mesh`의 PLC 응답에서 0으로 바꿈(C 갈래가 거기 두는 안정된 시험 고리, 어떤 경로도 쓰지 않음): `CAD_TRANSFER` `outside`로 거부, `params` {reason, from, to, body, node_mm, distance_mm, limit_mm}, `distance_mm`가 `limit_mm`보다 큼, 한도는 주입한 값으로 셈; 주입이 없으면 받아들임(TR6). 고치지 않은 문서는 이 거부에 닿지 않음. | — |
| TR8 | 등록 | mesh 없는 버전 15 문서는 버전 14의 기록을 비트까지 그대로 낸다 | 단일 | 버전 14 기록 | Linux, macOS, Windows | CJ1, CE7(7b), TE1(6b)을 `mesh` 없는 버전 15 문서로: 기록이 run, measured, `record.document.version` 말고 버전 14와 같고 `mesh_key`도 같음; `meshes`, `transfers` 없음. | — |
| TR9 | 등록 | 음의 되먹임인 두 메시 연성 Joule 막대는 완화 1에서 발산하고 0.5에서 수렴한다 | 단일 | 닫힌 꼴 | Linux | EJ2의 막대(L 20 mm, 0.1 V, 양 끝 300 K 고정, k 10 W/(m K))를 연성 `joule` 스터디로, 전기 h 0.5 mm, 열 0.65 mm, 고정 전압에서 온도에 따라 내려가는 σ {kelvin [300, 302.5, 306, 330], values [1e5, 1e5, 2e4, 2e4]}: 평균 상승 σV²/(12k) = S/m당 8.333e-5 K, 내려가는 구간 기울기 −22 857 S/m/K, f' ≈ −1.9, 고정점 상승 4.51 K. 완화 1에서 `CAD_COUPLING` `iterations`로 거부, `temperature_change_k`가 `tolerance_k`보다 크고 문구가 더 낮은 완화를 권함(버전 14 14절); 0.5에서 수렴, 반복 수는 재서 E 갈래가 고정. 포물선 T를 따라 요소마다 σ를 쓰므로 실제 인자는 스칼라 모형과 달라, 완화마다 결과만 기대함. E의 독립 1D 모형(요소별 σ): 1에서 2주기(평균 상승 7.62 ↔ 2.47 K), 0.5에서 21번 반복에 수렴. | — |
