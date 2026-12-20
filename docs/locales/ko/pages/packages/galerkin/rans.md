# Spalart–Allmaras 모델의 2D RANS

[English](../../../../../packages/galerkin/rans.md) | **한국어**

`galerkin.rans.solve_rans_spalart_allmaras_2d`는 정상 비압축성 레이놀즈 평균 Navier–Stokes(RANS) 방정식을 2D,
깊이 1 m당으로 풉니다. 와점성은 Spalart–Allmaras 1방정식 모델에서 옵니다. galerkin 난류 모델링의 첫 단계입니다.
모델 하나, 평면, 정상, 완전 난류이며 문서 타입은 없습니다.

```python
from galerkin.rans import solve_rans_spalart_allmaras_2d, wall_distance
```

## 방정식

속도 u, 압력 p, Spalart–Allmaras 작업 변수 ν̃, ν = μ/ρ에 대해:

- 운동량: ρ (u·∇)u − ∇·(2 (μ + μ_t) ε(u)) + ∇p = f;
- 연속: ∇·u = 0;
- 모델: u·∇ν̃ = P − D + (1/σ) [∇·((ν + ν̃ f_n) ∇ν̃) + c_b2 |∇ν̃|²] + s.

μ_t는 ν̃ ≥ 0이면 ρ ν̃ f_v1이고, 아니면 0입니다. 모델은 Spalart와 Allmaras의 표준 모델(*La Recherche
Aérospatiale* 1, 1994)에서 trip과 f_t2 항을 뺀 것("noft2")입니다. 여기에 Allmaras, Johnson, Spalart(ICCFD7-1902,
2012)의 음수 ν̃ 갈래와 S̃ 제한을 더했습니다("SA-neg").

- ν̃ ≥ 0:
  - χ = ν̃/ν, f_v1 = χ³/(χ³ + c_v1³), f_v2 = 1 − χ/(1 + χ f_v1), S = |ω|, S̄ = ν̃ f_v2/(κ² d²);
  - S̄ ≥ −c_v2 S이면 S̃ = S + S̄, 아니면 S + S (c_v2² S + c_v3 S̄)/((c_v3 − 2 c_v2) S − S̄);
  - P = c_b1 S̃ ν̃, D = c_w1 f_w (ν̃/d)²;
  - r = min(ν̃/(S̃ κ² d²), 10), g = r + c_w2 (r⁶ − r), f_w = g [(1 + c_w3⁶)/(g⁶ + c_w3⁶)]^(1/6);
  - f_n = 1.
- ν̃ < 0: P = c_b1 (1 − c_t3) S ν̃, D = −c_w1 (ν̃/d)², f_n = (c_n1 + χ³)/(c_n1 − χ³).
- 상수(`galerkin.rans.CONSTANTS`):
  - c_b1 = 0.1355, σ = 2/3, c_b2 = 0.622, κ = 0.41;
  - c_w1 = c_b1/κ² + (1 + c_b2)/σ, c_w2 = 0.3, c_w3 = 2, c_v1 = 7.1;
  - c_v2 = 0.7, c_v3 = 0.9, c_t3 = 1.2, c_n1 = 16.

d는 벽 거리로, 벽 모서리(직선 선분)들의 합집합까지의 정확한 유클리드 거리입니다.
`wall_distance(mesh, wall_tags, points)`가 이를 계산합니다.

## 이산화와 풀이

- **요소:** 직선 변 삼각형 위 Taylor–Hood: P2 속도, P1 압력, P2 ν̃. 요소 적분은 12점 6차 규칙을 씁니다.
- **안정화:** 운동량과 ν̃ 방정식에 SUPG. 강한 잔차가 P2 2계 도함수를 포함하므로 방법은 일관적입니다. h_u를 u 방향
  요소 길이, h_min을 가장 작은 높이라 하면:
  - 운동량: τ_m = [(2|u|/h_u)² + (4 ν_eff/h_min²)²]^(−1/2);
  - ν̃ 방정식: τ_s = [(2|u|/h_u)² + (4 ν_s/h_min²)² + s²]^(−1/2), s = |∂(D − P)/∂ν̃|는 원천의 반응률.
- **비선형 풀이:** 결합계에 대한 Newton 법과 의사 과도 연속법.
  - 요소 Jacobian은 요소 잔차의 정확한 도함수이며, 복소 단계 미분으로 구합니다.
  - 국소 의사 시간 간격이 속도와 ν̃ 방정식의 질량을 더합니다. 간격은 CFL 수를 요소의 비율 합(|u|/h,
    ν_eff/h_min², 속도 기울기, 생성항)으로 나눈 값입니다.
  - CFL 수는 잔차 노름에 대한 switched evolution relaxation을 따릅니다. 노름을 10배 넘게 키우는 단계는 되돌리고 더
    작은 CFL 수로 다시 합니다.
  - `initial_velocity`가 없으면 경계 속도를 쓴 Stokes 유동에서 시작합니다.
- **멈춤:** 유동과 ν̃ 방정식의 정규화 잔차가 1e-8 이하일 때. 아니면 `RansConvergenceError`를 내며, 그 `history`에
  단계마다의 잔차가 있습니다.

## 입력

| 인자 | 뜻 |
|---|---|
| `mesh` | 미터 단위 `galerkin.mesh.Mesh` |
| `mass_density`, `dynamic_viscosity` | 0보다 큰 상수 |
| `wall_tags` | `boundary_edges` 태그: 미끄럼 없음, ν̃ = 0, 벽 거리의 기준 |
| `prescribed_velocity` | `{tag: value}`: 2-벡터, 호출 가능 객체 `(x, y) -> (..., 2)`, 또는 `None` 성분이 자유인 쌍(대칭선) |
| `prescribed_spalart_allmaras_working_variable` | `{tag: 값 또는 호출 가능 객체}`, ≥ 0(예: 유입에서 3ν) |
| `body_force_density`, `spalart_allmaras_source` | 검증용 원천 |
| `wall_distance` | 계산한 거리를 대신하는 호출 가능 객체(검증용) |
| `initial_velocity`, `initial_spalart_allmaras_working_variable` | 시작 상태(상수 또는 호출 가능 객체) |
| `characteristic_velocity` | 표면 마찰 계수의 U_ref |
| `max_steps` | 의사 시간 단계의 최대 수(기본 400) |

다른 경계는 자연 경계입니다: do-nothing 견인력과 ν̃ 플럭스 0.

## 결과

`RansSpalartAllmarasResult`:

- P2 자유도에서: `velocity`, `spalart_allmaras_working_variable`, `eddy_viscosity`(Pa s), `wall_distance`;
- 절점에서 `pressure`;
- 벽 태그마다 모서리 중점(`wall_points`)에서: `wall_shear_stress`(유체가 벽에 주는 전단, 나열된 모서리 방향)와
  `skin_friction_coefficient`;
- `residual_history`와 `iteration_count`.

`evaluate(points)`는 점에서 속도, 압력, ν̃를 보간합니다.

## 검증

기준은 결과보다 먼저 등록했습니다. 안정화는 판정 대상 평판 실행 전에 한 번 바뀌었습니다(수정 1). 등록한 τ는 두
방정식의 점성 한계에 h = sqrt(2 area)를 쓰고 반응항이 없었습니다. 그 τ로는 평판이 어떤 격자에서도 수렴하지 않았습니다.
벽 옆 속도가 −12에서 15 사이로 진동했고 ν̃는 ±5e2 이상으로 커졌습니다. 수정한 τ는
[이산화와 풀이](#이산화와-풀이)에 적은 것입니다. 검증 행은 두 형식으로 모두 실행해 함께 적고, 판정은 수정한 형식을
씁니다.

단위 정사각형 위 제작 해(ν = 0.01, ρ = 1, d = y + 0.1을 `wall_distance`로 줌; 격자 n = 8, 16, 32; L2 차수는 마지막
쌍):

| 검사 | 등록 기준 | 등록 τ(첫 실행) | 수정 τ | 판정 |
|---|---|---|---|---|
| V1a, ν̃ = ν (19 + cos πx sin(πy + 0.3)) > 0, 제한기와 r 상한 비활성 | u, v, ν̃ ≥ 2.7; p ≥ 1.8; 오차 감소 | u 2.59, v 2.59, ν̃ 3.11, p 2.55 | u 2.96, v 3.02, ν̃ 3.37, p 2.65 | 충족(수정 τ); 등록 τ: u, v 미충족 |
| V1b, ν̃ = ν (1.5 − 3 sin πx sin πy), 내부에서 부호가 바뀜 | u, v, ν̃ ≥ 1.8; p ≥ 1.5 | u 2.80, v 2.57, ν̃ 2.90, p 3.99 | u 2.90, v 2.63, ν̃ 3.06, p 4.36 | 충족 |
| V2, L자 벽과 기울어진 벽까지의 벽 거리 | 정확한 거리와 2e-13 안 | —(τ와 무관) | 2e-13 안에서 같음 | 충족 |
| N2, n = 16에서 V1a 두 번 실행 | 비트까지 같음 | — | 비트까지 같음 | 충족 |
| I, 입력 거부(모르는 벽 태그 또는 벽 없음, 경계의 ν̃ < 0, ρ 또는 μ ≤ 0, 문자열 물리량, 음수나 유한하지 않은 거리) | 인자 이름과 함께 거부 | — | 거부 | 충족 |

압력 기울기 없는 평판: x ∈ [−0.33, 2], y ∈ [0, 1], x ≥ 0에서 y = 0 위의 평판, 상류는 대칭, 유입 u = (1, 0)과
ν̃ = 3ν, 위쪽과 유출은 do-nothing. 포개진 격자 M1 < M2 < M3(M3: 128 × 64 셀, 첫 셀 높이 2e-6). ν = 2e-7(미터당
Re = 5e6)에서 완전 난류, ν = 1e-5에서 층류 극한.

| 검사 | 등록 기준 | 측정(수정 τ) | 판정 |
|---|---|---|---|
| V3, M3에서 층류 극한 | ν̃ = 0; x = 0.25, 0.5, 1, 1.5에서 c_f/Blasius가 2 % 안 | ν̃ = 0; 1.0118, 1.0118, 1.0099, 1.0049(등록 τ: 1.0119, 1.0118, 1.0099, 1.0070) | 충족(두 형식) |
| N1, 모든 난류 평판 풀이가 수렴 | M1–M3에서 정규화 잔차 ≤ 1e-8 | M1: 77단계, 9.0e-9. M2: 수렴하지만 벽 옆 역류 해로(벽 옆 u가 −0.04에서 −0.06까지, x = 0.7–0.95 근처에서 c_f < 0). M3: 실행하지 않음 | registered, not met(등록, 미충족) |
| T1, 계산한 Re_θ에서 c_f 대 Coles–Fernholz, M3 | x = 0.5, 0.97, 1.5, 1.9에서 5 % 안 | 유효한 M3 해 없음 | registered, not met(등록, 미충족) |
| T2, 운동량 적분 dθ/dx 대 c_f/2, M3 | x = 0.5, 0.97, 1.5에서 3 % 안 | 유효한 M3 해 없음 | registered, not met(등록, 미충족) |
| T3a, 점성 저층 y⁺ ≤ 2, M3(등록한 T3) | x = 0.97에서 \|u⁺/y⁺ − 1\| ≤ 2 % | 유효한 M3 해 없음 | registered, not met(등록, 미충족) |
| T3b, 로그 층 50 ≤ y⁺ ≤ 300, M3(등록한 T3) | u⁺ 대 (1/0.41) ln y⁺ + 5.0이 4 % 안 | 유효한 M3 해 없음 | registered, not met(등록, 미충족) |
| T4, M1, M2, M3에서 c_f(0.97) | 차이가 줄어듦; \|c_f(M3) − c_f(M2)\| ≤ 2 % | M1 2.677e-3; M2 역류; M3 실행하지 않음 | registered, not met(등록, 미충족) |
| T5, x = 0.97에서 ν_t/ν의 봉우리, M3 | 0.1과 0.9 δ99 사이 | 유효한 M3 해 없음(M1: 0.38 δ99, 보고만) | registered, not met(등록, 미충족) |
| N2, M1에서 난류 실행 두 번 | 비트까지 같음 | 비트까지 같음 | 충족 |

난류 M1 해는 기록만 하고 판정하지 않습니다. x = 0.5, 0.97, 1.5, 1.9에서 c_f는 2.966e-3, 2.677e-3, 2.510e-3,
2.380e-3이고, 계산한 Re_θ에서 Coles–Fernholz는 2.018e-3, 1.944e-3, 2.143e-3, 2.202e-3입니다. M1은 경계층을 해상하기에
너무 성깁니다. M2에서는 안정화된 결합 해에 벽 옆 역류와 x 방향으로 진동하는 압력이 생깁니다. 운동량 방정식의 SUPG를
빼도, SUPG를 모두 빼도 같고, 층류 M2 해는 올바릅니다. 결함은 더 고운 격자에서의 난류 결합에 있으며 해결되지
않았습니다. 다음 작업은 얇은 벽 셀의 흐름 방향 길이와 벽 수직 길이를 나누는 안정화(이방 SUPG)와, T1–T5와 N1의 새
등록입니다.

결함 주입은 모두 빠른 시험이 잡습니다. c_b1 = 0.1과 κ = 0.40(상수 시험과 V1a/V1b); μ_t에서 f_v1 생략, c_b2 항 삭제,
운동량 방정식에서 μ_t 제외(V1a와 V1b); 음수 갈래의 f_n = 1(V1b); 선분 대신 벽 절점까지 잰 벽 거리(V2). 점성 부분이
빠진 SUPG(일관성 없는 안정화)는 V1a가 잡습니다(차수 u 1.50, v 1.60, ν̃ 1.97, p 1.75).

시험: `tests/galerkin/test_rans_spalart_allmaras.py`, `tests/galerkin/test_rans_spalart_allmaras_negative.py`, 그리고
느린 `tests/galerkin/test_rans_flat_plate.py`(V3, 평판 N2, 난류 M1 풀이 기록).

## 한계

- **난류 평판은 가장 성긴 격자보다 고운 격자에서 아직 유효한 해로 수렴하지 않습니다**([검증](#검증) 참고). 난류
  결과는 검증되지 않았습니다. 층류 극한, 제작 해, 방법 개발에만 쓰십시오.
- 첫 단계: 평면, 정상, 비압축성, 완전 난류(trip 없음, 천이 없음), SA-noft2만. 벽 함수, 압축성, 회전·곡률 보정, simcase
  문서 타입이 없습니다.
- Newton 단계마다 결합계를 직접 분해하므로 격자가 커지면 비용이 빨리 늡니다.
