# CAD 연성 물리 수용 기준(사전 등록)

[English](../../../../../packages/simcase/cad_coupling_acceptance.md) | **한국어**

[CAD 문서 버전 14](cad_document_v14.md) · [CAD 과도 열과 줄 발열 수용 기준](cad_physics_acceptance.md) · [CAD 선형 구조와 열응력 수용 기준](cad_structure_acceptance.md) · [검증](../../validation/index.md)

## 상태와 범위

이 페이지는 Studio CAD 7단계의 둘째 부분(7b)의 수용 기준과 사례 코퍼스를 정한다: 전기 전도율·영률·열팽창의 온도 표, 연성 Joule 풀이(Picard 반복으로
전기와 열), 온도 의존 열탄성과 연성 열탄성(구조의 열탄성 열을 열 방정식에)을 [계약 버전 14](cad_document_v14.md) 초안(`claude/cad7b-contract`
`800e06018`, 질문 Q1–Q12 답함)대로.

코퍼스는 2026-12-14에 7b단계 코드가 나오기 전에 등록했다. 기대값은 뒤에 약하게 하지 않는다.
[`tests/simcase/cad_coupling_cases.json`](../../../../../../tests/simcase/cad_coupling_cases.json)이고 사례 19개다. 사례는 실행기가 Studio
작업과 서버 경로로 돌려 통과할 때까지 **등록**이고, 그 뒤 **연결**이다(연결 5개, 등록 14개).
[`test_cad_coupling_corpus.py`](../../../../../../tests/simcase/test_cad_coupling_corpus.py)가 모든 기대값을
[`cad_coupling_oracle.py`](../../../../../../tests/simcase/cad_coupling_oracle.py)로 버전 14의 어떤 구현과도 독립적으로 다시 계산하고, 오라클을
독립 계산과 맞춰 본다.

## 독립 값

- **R1, R3–R4, R7, R9: P1에서 정확.** 고른 온도나 고른 변형률은 메시에서 정확하므로 실행은 닫힌 형식의 시간 이산화와 같다: σ(T)가 선형인 단열
  막대는 후진 오일러 점화식(닫힌 형식 `θ = (exp(γP₀t/C) − 1)/γ`에 1차로 다가감); 자유·고정 막대는 조각 선형 α(T)의 정확한 적분; 열탄성 연성의
  고른 가열은 `qt/ρc`(자유)와 `qt/ρc_ε`(잡힘).
- **R2는 1차 적분으로.** 양 끝을 잡은 σ(T) 선형 정상 막대는 J와 가운데 온도에 대한 스칼라 방정식 둘이 되고, 여기서 적응 구적과 근 찾기로
  배정밀도 1e-13까지 풀고 유한 차분 풀이와 맞춰 본다.
- **R5와 R8: h 2차.** 선형 온도와 E(T)의 고정 막대는 닫힌 형식 힘 `N = −Aα∫(T − T_ref)dx / ∫dx/E`를 갖는다. 일축 변형 기둥은 연성 열용량
  `C = ρc − 3T₀αβ + T₀β²/(λ + 2μ)`로 6a의 평판 급수를 따른다. 한도는 6a처럼 어떤 실행 전에 정한 오라클 함수다.
- **동일성.** 표가 없으면(또는 정상 열 위에서는) 버전 14는 버전 13 기록을 비트까지 준다.
- **CA1과 C3F의 3D 기준.** 계약 버전 14의 Picard 반복을 scikit-fem 12.0.2(BSD-3-Clause)로 자체 정렬 메시에서 독립적으로
  써서 [기준 기록](../../../../../../tests/simcase/reference_values/skfem/cad_coupling_series_assembly.json)
  ([C3F](../../../../../../tests/simcase/reference_values/skfem/cad_coupling_three_fields.json))으로 저장했다(생성기
  [`studies/cad_coupling_reference_values.py`](../../../../../../studies/cad_coupling_reference_values.py));
  [`test_reference_cad_coupling.py`](../../../../../../tests/simcase/test_reference_cad_coupling.py)가 R1과 맞춰 보고
  실행과 기록의 비교를 맡는다.

**기준.**

1. 표는 점 사이에서 선형이고, 계약이 적분하는 곳(α)에서는 정확히 적분되며, 표 밖 온도는 외삽 없이 거부된다; 표에는 풀린 온도가 필요하다.
2. 연성 Joule 풀이는 R1(후진 오일러 점화식과 정확히 같고 시간 1차)과 R2(h 2차)에 이르고, 반복 이력·수지·새 결과 이름을 갖는다.
3. 온도 의존 열탄성은 P1이 정확한 곳(R3, R4)에서 정확하고 그 밖(R5)에서 2차다.
4. 연성 열탄성은 자유 바디를 연성 없을 때처럼(R7), 잡힌 바디를 ρc_ε로(R9), 일축 변형 기둥을 C로(R8) 데우고, 양수가 아닌 열용량을 거부하며, 정상 열 위에서는 연성 없는 실행이다(R10).
5. 표가 없으면 버전 14는 coupling을 포함해 버전 13 기록을 비트까지 준다(R6).
6. 문법·범위·온도·수렴 거부는 계약의 코드와 params를 갖고; 조립체는 부품 기본값으로 표를 받는다.

## 사례

| ID | 상태 | 제목 | 기대 |
|---|---|---|---|
| CJ1 | 등록 | σ(T) 선형인 단열 막대는 θ = (exp(γP₀t/C) − 1)/γ로 데워진다 | 20 x 10 x 5 mm 평판, 모든 면 단열, x 양 끝에 0.02 V, σ는 두 점 표(250 K: 5e4 S/m, 600 K: 4e5 S/m)이므로 σ = σ₀(1 + γ(T − 300 K)), σ₀ = 1e5 S/m, γ = 0.01 /K; ρc = 1e6 J/(m3 K)라 C = 1 J/K, P₀ = σ₀AΔV²/L = 0.1 W. 300 K에서 1000 s까지 과도 joule 스터디(coupling tolerance_k 1e-9)를 한 메시(h = 2 mm)에서 50, 100, 200, 400 단계로(버전 10의 저장 201번 안에서 1, 1, 1, 2단계마다 저장): 온도는 고르게 남으므로 1000 s의 온도(모든 절점)는 후진 오일러 점화식 C(θ_{n+1} − θ_n)/Δt = P₀(1 + γθ_{n+1})와 1e-6 K 안에서 같다: 474.597270, 473.199903, 472.510883, 472.168749 K; 왼쪽 면 전류는 그 온도의 σ₀(1 + γθ)AΔV/L와 1e-8 상대 안; 기록은 cad-joule-v3, 구간마다 coupling 항목 하나, 마지막 변화는 1e-9 K와 1e-8 상대 안; 열 수지는 전력의 1e-9 안. R1 닫힌 형식 300 + (e − 1)/0.01 = 471.828183 K에 대해 연속 차분의 차수는 0.9 이상(후진 오일러 1차). |
| CJ2 | 연결 | 양 끝을 잡은 σ(T) 선형 정상 막대: R2의 1차 적분, h 2차 | 평판 x 양 끝에 0.1 V, 두 끝 모두 300 K로 잡고 옆면 단열; σ는 두 점 표(280 K: 1.2e5, 350 K: 5e4 S/m), 300 K에서 σ₀ = 1e5 S/m, γ = −0.01 /K; k = 10 W/(m K). coupling tolerance_k 1e-9인 정상 joule 스터디를 h = 2, 1, 0.5 mm에서. R2의 1차 적분 (k/2)θ'² = (J²/(σ₀γ)) ln((1 + γθ_m)/(1 + γθ))와 L/2, ΔV 적분을 배정밀도로 1e-13까지 풀면 J = 460344.282619 A/m2, I = 23.017214131 A, T(L/2) = 311.750309742 K(연성 없으면 300 K 위 12.5 K). 단면 T(x)에 대한 최대 절점 온도 오차는 h와 함께 줄고, 가장 고운 두 메시 사이 차수 1.5 이상, 0.5 mm에서 0.015008 K 이하; 전류 오차도 같이 줄고(차수 1.5 이상) 0.5 mm에서 7.979240e-03 A 이하. 수준마다 cad-joule-v3, 반복 이력은 허용 안에서 끝나고, 전력은 Joule 열과 같고 두 고정 면으로 나가는 열도 같다(1e-9 상대). 연결(2026-12-14, claude/cad7b-integ-rehearsal-9 90a41e399에서): 최대 절점 온도 오차는 h = 2, 1, 0.5 mm에서 0.098, 0.034, 0.0095 K(차수 1.85; 한도 0.0150 K), 전류 오차는 0.0172, 0.0052, 0.00148 A(차수 1.82; 한도 0.00798 A); 수준마다 반복 10번인 cad-joule-v3, 마지막 변화 5.6e-10 K와 6.4e-12, 전력과 나가는 열은 Joule 열과 2.3e-14 W 안. |
| CJ3 | 연결 | 표 없는 coupling은 버전 13 기록을 준다 | 6a EJ2 막대(σ 1e5 S/m, 숫자)를 버전 13 문서로, 그리고 joule 스터디에 coupling {tolerance_k 1e-9, iterations 7}이 있는 버전 14 문서로: 표가 없으면 coupling은 효과가 없으므로(계약 버전 14 5절) 두 기록은 run, measured, document 말고 같다: 이름 cad-joule-v2 그대로, 메시 키·값·맵·장이 비트까지. 연결(2026-12-14, claude/cad7b-integ-rehearsal 9c7b2c438에서): 두 기록은 run, measured, document 말고 같고, 둘 다 cad-joule-v2. |
| CT1 | 등록 | α(T) 표가 있는 자유 막대: 변형률은 표의 적분, 응력 0 | 평판 한 면을 400 K로 잡고 나머지 단열(고른 400 K), 대칭면 셋(side/left, side/bottom, start), α는 세 점 표(250 K: 1.0e-5, 350 K: 1.4e-5, 500 K: 1.6e-5 /K), 기준 300 K의 thermo_structural 스터디, h = 2 mm. 열변형률은 표를 300에서 400 K까지 350 K 점을 지나며 정확히 적분한 값 6.5e-4 + 7.1667e-4 = 0.00136666666667(계약 버전 14 9절, R3)이고 α(400 K) x 100 K가 아니다. 모든 절점 변위는 그 변형률 곱하기 좌표(최대의 1e-9 안); side/right는 x로 0.0273333333 mm, side/top은 y로 0.0136666667 mm(1e-9 상대); thermal_strain_min과 max 모두 그 값; von Mises는 E x 변형률의 1e-9 안에서 0; 기록은 cad-structural-v3. |
| CT2 | 등록 | E(T)·α(T) 표가 있는 고정 막대: 응력은 −E(T) 곱하기 α의 적분 | CT1의 고른 400 K와 α 표, ν = 0, E는 두 점 표(250 K: 2.1e11, 500 K: 1.6e11 Pa이므로 E(400 K) = 1.8e11 Pa), side/left와 side/right에서 축 방향으로, side/bottom과 start에서 잡음: R4, σ_xx = −E(T)∫α = -246000000 Pa, P1에서 정확. 주응력 (0, 0, -2.46e+08)은 |σ|의 1e-9 안, von Mises 2.46e+08 Pa(1e-9 상대), side/left·side/right 반력 x로 ±12300 N(1e-9), 열변형률 극값은 CT1과 같고, cad-structural-v3. |
| CT3 | 등록 | 선형 온도와 E(T)의 고정 막대: ∫dx/E(T(x))로 정해지는 N, h 2차 | 평판 side/left 300 K에서 side/right 500 K까지(정상, 선형 T(x)), ν = 0, α 1.2e-5 /K, E는 두 점 표(250 K: 2.25e11, 550 K: 0.75e11 Pa: 막대를 따라 2e11에서 1e11 Pa), 양 끝을 축 방향으로, side/bottom과 start를 잡고 기준 300 K. R5: N = −Aα∫(T − T_ref)dx / ∫dx/E(T(x)), ∫dx/E = L ln(E2/E1)/(E2 − E1), N = -8656.17025 N(E = 2e11 상수면 −12000 N); 각 섬유의 ∫σ_xx/E dx가 정해져 있고 E가 x에만 달려 있으므로 끝이 만드는 전단과 상관없이 성립한다. h = 2, 1, 0.5 mm에서 side/left x 반력(+|N|)의 오차는 줄고, 가장 고운 두 메시 사이 차수 1.5 이상, 0.5 mm에서 1.95128 N 이하; 모든 수준에서 두 끝 반력 합은 |N|의 1e-9 안에서 0, 기록은 cad-structural-v3. |
| CE7 | 등록 | 열탄성 연성으로 고르게 가열되는 자유 바디는 연성 없을 때처럼 q t/(ρc)로 데워진다 | 합성 재료(k 10 W/(m K), ρc = 1900 x 2000 = 3.8e6 J/(m3 K), E 1e9 Pa, ν 0.25, α 1e-3 /K: β = 2e6 Pa/K, T₀ = 300 K에서 ρc_ε = ρc − 3T₀αβ = 2e6 J/(m3 K)), 대칭면 셋 위 평판, 모든 면 단열, 고른 heat_source_density 3.8e6 W/m3; 300 K에서 10 s까지 10단계 과도 열 스터디와 그 위의 기준 300 K thermo_structural 스터디(coupling {thermoelastic: true, tolerance_k: 1e-9, relaxation: 0.5}), h = 2 mm. R7(계약 버전 14 15절, 800e06018): tr ε = 3αθ이므로 θ = qt/(ρc): 5 s에 305 K, 10 s에 310 K(1e-9 상대, 모든 절점), 연성 없는 실행의 온도와 같다(1e-9); 항이 빠지면 qt/ρc_ε(1.9배 빠름), 부호가 틀리면 qt/(ρc − 6T₀αβ)로 데워진다. 구간마다 thermoelastic_w는 −3T₀αβqV/(ρc) = -1.8 W, 10 s의 저장열 ρc_εVθ = 20 J(1e-9 상대), balance_w는 3.8 W 열원의 1e-9 안에서 0; side/right는 10 s에 αθL = 0.2 mm 움직이고 von Mises 0; 구간마다 coupling 항목 하나인 cad-structural-v3. 완화가 필요하다: 자유 바디에서 엇갈린 반복은 이 재료로 반복마다 변화를 −3T₀αβ/ρc_ε = −0.9배 하므로(일축 인자 δ가 아님) 50번으로 허용에 이르지 못하고, ω = 0.5가 1 − 1.9ω = 0.05로 만든다. CR6은 같은 문서를 기본 ω = 1로 돌린다. 허용 1e-9 K: 기록은 마지막 완화 반복의 구조를 지니므로(계약 버전 14 9절, 2e25b45c1) 기본 1e-6 K에서는 변위가 T*보다 최대 3e-7 늦어 이 사례의 1e-9를 넘는다. |
| CE9 | 등록 | 잡힌 바디의 고른 가열은 일정 변형 열용량으로: qt/(ρc − 3T₀αβ) | CE7의 재료와 가열에 모든 면 fixed: tr ε = 0이라 항은 0이고 열용량은 ρc_ε = 2e6 J/(m3 K)이므로 θ = qt/(ρc − 3T₀αβ) = 1.9 K/s: 10 s에 319 K(1e-9 상대, 모든 절점), 연성 없을 때의 1.9배(R9). 구간마다 thermoelastic_w 0(열원의 1e-9), 저장열 ρc_εVθ = qVt = 38 J, 수직 응력은 모두 −βθ = -3.8e+07 Pa(주응력 1e-9 안), cad-structural-v3. |
| CE8 | 등록 | 한 끝을 T1로 잡은 일축 변형 기둥: C = ρc_ε(1 + δ)인 급수 | CE7 재료의 2 x 2 x 5 mm 기둥(z 방향; k 10 W/(m K), β 2e6 Pa/K, λ + 2μ = 1.2e9 Pa, ρc_ε = 2e6 J/(m3 K), δ = 0.5, C = ρc − 3T₀αβ + T₀β²/(λ + 2μ) = 3e6 J/(m3 K)), 네 옆면과 start는 대칭면, end는 자유; start를 300 K에서 310 K로 잡고 나머지 단열; 1.5 s까지 100단계 과도 열과 그 위의 기준 300 K thermo_structural 스터디(coupling {thermoelastic: true}), h = 1, 0.5, 0.25 mm. R8: 열용량 C의 연성 없는 평판 급수(6a slab_temperature): 1.5 s의 end는 302.276884 K, 0.028955 K 안(6a 한도: 모드마다 후진 오일러 인자와 P1 고윳값 이동, c = 2, 여유 2), end 변위 β/(λ + 2μ)∫θ dz = 0.0420073184 mm, 1.180e-04 mm 안; h에 대한 연속 차분 차수 1.5 이상. 틀린 열용량은 301.503112 K(ρc, 연성 없음)와 303.931962 K(ρc_ε만)로 둘 다 한도에서 멀다. 수준마다 cad-structural-v3, balance_w는 가장 큰 열률의 1e-9 안에서 0. |
| CE10 | 연결 | 정상 열 위의 열탄성 연성은 연성 없는 기록을 준다 | 6b TE1(고른 400 K 평판, 대칭면 셋 위 자유, α는 숫자)을 정상 열 위의 thermo_structural 스터디에 coupling {thermoelastic: true}가 있을 때와 없을 때: 변형률이 시간에 따라 변하지 않아 항은 0(R10)이므로 두 기록은 run, measured, document 말고 같다: 이름 cad-structural-v2 그대로, 비트까지. 연결(2026-12-14, claude/cad7b-integ-rehearsal 9c7b2c438에서): 두 기록은 run, measured, document 말고 같고, 둘 다 cad-structural-v2. |
| VI1 | 등록 | 표가 없으면 버전 14 문서는 버전 13 기록을 비트까지 준다 | 이전 모든 단계의 사례(6a EJ2, EJ3, TH2; 6b EL1, TE2, TE5; 6c SW3의 훑기; 7a AS4, AS7, AS29)에 R6: 문서를 버전 14로 올린(버전만 바뀜) 각 사례의 실행은 같은 문서의 버전 13 기록과 run, measured, record.document.version 말고 같다: 결과 이름, 메시 키, 값, 맵, 장이 비트까지(계약 버전 14 10절과 12절). |
| CA1 | 연결 | σ(T) 부품 기본값을 가진 결합 인스턴스 둘은 R1 막대 하나처럼 데워진다 | x로 이어 놓은 평판 둘(inst2는 (20, 0, 0)), 결합, 둘 다 fixed, 부품 기본 재료는 CJ1의 것(σ 표 250 K: 5e4, 600 K: 4e5 S/m), 모든 면 단열, inst1 side/left에서 inst2 side/right로 0.04 V: C = 2 J/K, P₀ = σ₀AΔV²/L = 0.2 W인 40 mm 막대 하나라 γP₀/C는 CJ1과 같다. 1000 s까지 100단계 과도 joule 스터디(coupling tolerance_k 1e-9), h = 2 mm: 두 몸체 모두 473.199903 K(후진 오일러 점화식, 1e-6 K 안), inst1 side/left와 접촉을 지나는 전류 13.6599951 A(1e-8 상대), 접촉을 건너는 열 없음(시작 전력 4배의 1e-9 안), cad-joule-v3(계약 버전 13 한정 이름, 버전 14 4절: 부품 기본값의 표는 모든 인스턴스에 적용). 연결(2026-12-14, claude/cad7b-integ-rehearsal-9 90a41e399에서): 두 몸체가 점화식 온도와 2.7e-10 K 안, inst1 side/left와 접촉을 지나는 전류가 2.7e-11 상대 안, 접촉의 열 2.2e-14 W, cad-joule-v3. |
| C3F | 등록 | 전기·열·구조를 한 반복으로: σ(T)인 잡힌 막대는 ρc_ε로 데워진다 | CE7 합성 재료에 CJ1의 σ 표, 모든 면 fixed, x 양 끝에 0.02 V, 단열: 1000 s까지 100단계 과도 joule 열 스터디(tolerance_k 1e-9)와 그 위의 thermo_structural 스터디(coupling {thermoelastic: true, tolerance_k 1e-9}), 세 장을 한 반복으로(질문 Q12). tr ε = 0이므로 R1이 열용량 ρc_εV = 2 J/K로 성립: 후진 오일러 점화식은 1000 s에 365.079037 K(1e-6 K 안, 모든 절점), 전류 8.25395183 A(1e-8 상대), 구간마다 thermoelastic_w 0, 수직 응력 모두 −βθ = -1.30158e+08 Pa(1e-6 상대: 온도의 1e-6 K), 이력의 마지막 변화는 허용 안, cad-structural-v3. |
| CR1 | 연결 | 문법을 어기는 표와 coupling은 Studio 판독기와 서버 판독기가 똑같이 거부한다 | CJ1 문서(재료가 첫째, mat0)를 한 번에 한 가지씩 고쳐 Studio validateCadDocument와 서버 replay 경로로 읽으면 같은 코드와 경로를 준다(계약 버전 14 3–5절, 7절; 표 경로는 d986a15a8의 4절, coupling 경로는 4333ccd06의 5절대로, 각 순서의 첫 결함): 점 1개, 65개, values가 kelvin 앞, 값이 온도보다 많음은 정확히 P = /materials/0/electrical_conductivity의 CAD_SCHEMA; 글자로 준 온도는 P/kelvin/0의 CAD_SCHEMA; 0.5 K는 P/kelvin/0의 CAD_RANGE; [400, 300, 6000] K는 순서 결함보다 범위 결함이 먼저라 P/kelvin/2의 CAD_RANGE; 같은 온도 반복과 줄어드는 온도는 P/kelvin/1의 CAD_SCHEMA; 전도율 0은 P/values/1의 CAD_RANGE; 팽창 2e-3은 /materials/0/thermal_expansion/values/1의 CAD_RANGE; thermal_conductivity 표는 /materials/0/thermal_conductivity의 CAD_SCHEMA; electric 스터디의 coupling은 C = /studies/0/coupling의 CAD_SCHEMA; iterations 0과 201은 C/iterations, relaxation 0은 C/relaxation, tolerance_k 2는 C/tolerance_k의 CAD_RANGE; iterations 2.5는 C/iterations의 CAD_SCHEMA; joule 스터디의 thermoelastic은 C의 CAD_SCHEMA; 표를 가진 속성의 훑기는 정확히 /studies/1/parameter의 CAD_SCHEMA. 연결(2026-12-14, claude/cad7b-integ-rehearsal 9c7b2c438에서): 20개 문서 모두 Studio 판독기와 서버 replay 경로에서 똑같이 등록된 코드와 정확한 경로를 준다. *메모:* 계약 버전 14는 표 경로를 4절(d986a15a8)에서, coupling 경로를 5절(4333ccd06)에서 정한다; 모든 문서가 두 판독기가 주는 정확한 경로를 잡는다. |
| CR2 | 등록 | 표 밖 온도는 거부되고, 외삽되지 않는다 | CJ1에서 σ 표가 400 K에서 끝나면(250 K: 5e4, 400 K: 2e5 S/m, 같은 직선): R1은 690 s 무렵 400 K를 넘으므로(θ = (exp(0.001t) − 1)/0.01 = 100 K는 t = 1000 ln 2 = 693 s) 실행은 CAD_MATERIAL_RANGE {reason: range, material, property: electrical_conductivity, body: body3, 400보다 높은 kelvin, range: [250, 400]}으로 거부되고 기록을 남기지 않는다(계약 버전 14 4절과 11절, 질문 Q3: 외삽도 끝값 유지도 없음). 이어 CT1 자유 막대를 reference_kelvin 240 K(α 표 [250, 500] 밖)로: {reason: range, property: thermal_expansion, kelvin: 240, range: [250, 500]}로 거부. |
| CR3 | 등록 | 온도를 풀지 않는 스터디의 표는 메시 전에 거부된다 | σ 표와 E 표를 가진 재료: electric 스터디는 CAD_MATERIAL_RANGE {reason: no_temperature, material, property: electrical_conductivity, study}로, structural 스터디(6b EL1 하중)는 {reason: no_temperature, material, property: young_modulus, study}로, 둘 다 메시 전에 거부(계약 버전 14 4절과 9절, 질문 Q4). |
| CR4 | 등록 | 반복 안에 수렴하지 않는 연성 풀이는 거부된다 | CJ2 막대에 coupling {iterations: 1}: 300 K에서 시작한 첫 반복은 온도를 연성 없는 12.5 K쯤 움직여 허용보다 훨씬 크므로 실행은 CAD_COUPLING {reason: iterations, iterations: 1, temperature_change_k(1 K 넘음), conductivity_change_rel}로 거부되고 기록을 남기지 않는다. CE8 기둥에 coupling {thermoelastic: true, iterations: 1}, h = 1 mm: 첫 구간 첫 반복은 초기 변형률(0)을 쓰므로 변위 변화는 변위 전체다: {reason: iterations, iterations: 1, temperature_change_k, displacement_change_rel, interval: 1}로 거부(계약 버전 14 9절과 11절). |
| CR5 | 등록 | 일정 변형 열용량이 양수가 아닌 재료는 메시 전에 거부된다 | CE9에 밀도 750 kg/m3: ρc = 1.5e6, 3T₀αβ = 1.8e6 J/(m3 K)이므로 ρc_ε = −3e5 J/(m3 K), 연성 열탄성 실행은 메시 전에 CAD_MATERIAL_PROPERTY {reason: capacity, body: body3, material, property: specific_heat, capacity_j_m3_k: −300000}(1e-6 안; 표가 없어 kelvin 없음; 계약 버전 14 9절과 11절)로 거부. |
| CR6 | 등록 | 기본 완화에서 자유 바디의 연성 반복은 수렴하지 않아 거부된다 | CE7 문서에 기본값 coupling {thermoelastic: true}(완화 1, 반복 50, tolerance_k 1e-6): 자유 바디에서 엇갈린 반복은 합성 재료로 반복마다 변화를 −3T₀αβ/ρc_ε = -0.9배 하므로 50번 뒤 첫 구간 첫 변화의 약 0.9^50 = 0.0052(1 K/s에서 약 1 K)가 남아 허용보다 훨씬 크다: 실행은 CAD_COUPLING {reason: iterations, iterations: 50, temperature_change_k(1e-6 넘음), displacement_change_rel, interval: 1}로 거부되고 기록을 남기지 않는다(계약 버전 14 9절과 11절). CE7은 같은 반복을 완화해 수렴시킨다. |
