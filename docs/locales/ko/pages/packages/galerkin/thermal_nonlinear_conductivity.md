# 정상 열전도의 온도 의존 열전도도

[English](../../../../../packages/galerkin/thermal_nonlinear_conductivity.md) | **한국어**

`galerkin.thermal.solve_steady_heat`는 온도 의존 열전도도 k(T), −∇·(k(T)∇T) = Q를 [정상 풀이](thermal_flux_robin.md)의
모든 경계 조건과 [표면 복사](thermal_radiation.md)와 [자연 대류](thermal_radiation.md#자연-대류-ht-정상-2d), [면 사이 복사 교환](enclosure_radiation.md)(평면)까지 함께, 평면과 축대칭 좌표에서 받습니다.
`galerkin.thermal3d.solve_steady_heat_3d`는 사면체에서, `galerkin.transient_heat.solve_transient_heat`는 2D 과도 열에서
받고, `galerkin.transient_heat3d.solve_transient_heat_3d`는 3D 과도 열에서 받습니다([정상 3D](#정상-3d),
[과도 2D](#과도-2d), [과도 3D](#과도-3d)).

```python
from galerkin.thermal import ThermalConductivityModel, solve_steady_heat

k = ThermalConductivityModel(lambda t: 10*np.exp(2e-3*(t-300)), (200.0, 800.0),
                             derivative=lambda t: 2e-2*np.exp(2e-3*(t-300)))
result = solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature=fixed)
result.thermal_conductivity       # (M,) W/(m K), 해에서 삼각형마다
result.newton_residuals           # Newton 수렴 기록
```

## 모델과 이산화

`ThermalConductivityModel(evaluate, temperature_range, derivative=None)`: `evaluate`는 K 단위 온도의 읽기 전용 1차원
배열을 받아 같은 모양의 k > 0(W/(m K))를 돌려줍니다. `temperature_range`는 K 단위 닫힌 유효 구간(0 ≤ min < max),
`derivative`(선택)는 dk/dT(W/(m K²))를 돌려줍니다. `thermal_conductivity`는 모델 하나, 또는 값이 모델이나 상수인
영역표입니다. k는 삼각형마다 세 절점 온도 평균에서 한 번 계산하며, 그 전에 세 절점이 범위 안인지 봅니다. 자르기나
외삽은 없습니다. 콜백은 결정적이어야 하고 입력을 바꾸면 안 됩니다.

## 풀이

그 이산화의 정확한 접선으로 Newton 방법을 씁니다: K(k(T))에 삼각형마다 (dk/dT / 3)(E T) ⊗ 1을 더함(E는 k = 1의 강성).
`derivative`가 없으면 접선은 `evaluate`의 중앙 차분(간격 eps^(1/3) max(1 K, |T|), 범위 끝에서는 한쪽)입니다. 완화는
없습니다. 첫 반복값은 시작 온도 T_s에서의 k로 푼 선형 해입니다: 고정 온도들의 평균, 고정 온도가 없으면 성분들의 기준
(첫 대류·복사 변의 주변 온도)의 평균. 복사가 있으면 [복사 풀이](thermal_radiation.md)처럼 주변 온도에서 선형화하고, 자연 대류는 그 풀이가 시작하는 대로 선형화합니다. 모델과 함께인 자연 대류는 같은 Newton 루프에 들어가며, 이 조합을 다루는 등록 관문은 없습니다.
루프, 멈춤 시험(정규화 자유 잔차가 반올림 바닥, 1e-8 아래에서 더 이상 반으로 줄지 않을 때), 50회와 단계 반감 30회는
복사와 공유합니다(`galerkin._heat_newton`). 모델 삼각형의 절점이 범위를 벗어나면(또는 복사 절점이 0 K에 닿으면) 단계를
반으로 줄입니다. 그 뒤 풀이 자신의 정규화 잔차·열 수지 검사(1e-10)가 따릅니다.

## 거부

| 경우 | 오류 |
| --- | --- |
| 절점을 가진 삼각형의 모델 범위 밖 고정 온도; 모델 범위 밖 시작 온도 T_s | 풀이 전 `ValueError` |
| 범위 밖 반복값(첫 반복값, 또는 반감 30회 뒤), 유한·양수가 아닌 모델 값, 모양이 틀린 derivative | `HeatNewtonError`(`reason`, `history`, `last_temperature`; 모델의 거부가 `__cause__`) |
| 50회 안에 수렴하지 않음 | 기록을 가진 `HeatNewtonError` |
| 복사와 함께인 모델의 실패 | `HeatNewtonError`인 `RadiationNewtonError` |
| 자연 대류만 함께인 모델의 실패 | `HeatNewtonError` |
| 모델과 `motion` | `ValueError` |
| 모델과 JAX·PyTorch 값 | `TypeError` |

## 검증

2026-12-07 결과 전에 등록한 관문(`tests/galerkin/test_thermal_nonlinear_conductivity.py`,
`test_crosscheck_skfem_thermal_nonlinear_k.py`). ΔT는 고정 온도 차입니다. N1, N2, N4는 폭 방향 2칸의
`rectangle_mesh`를 씁니다.

| 관문 | 사례 | 기준 | 측정 | |
| --- | --- | --- | --- | --- |
| N1 | 키르히호프 슬래브 1 × 0.1 m, k = 10 (1 + 2e-3 (T − 300 K)), 300 → 600 K, (n, 2), n = 8 … 64 | 가장 고운 ≤ 1e-6 ΔT이고 차수 ≥ 1.8, 또는 모든 n에서 ≤ 1e-9 ΔT | 3.4e-6; 차수 0.95, 0.92, 0.99 | **등록했으나 미달**(registered, not met): 3.4e-6 > 1e-6 ΔT, 차수 0.99 < 1.8 |
| N2 | 같은 슬래브, k = 10 exp(2e-3 (T − 300 K)) | 가장 고운 ≤ 1e-5 ΔT, 차수 ≥ 1.8 | 2.4e-6; 차수 1.52, 1.28, 1.13 | **등록했으나 미달**: 차수 1.13 < 1.8(크기는 통과) |
| N3 | 원환 r 0.5–1 m, n_r 8, 16, 32, 600 / 300 K, 선형 k(U = a ln r + b) | 가장 고운 ≤ 5e-3 ΔT, 평균 차수 ≥ 1.8 | 5.6e-6; 1.99 | 통과 |
| N4 | 축대칭 껍질 r 0.5–1, z 0–0.1 m, (n, 2), 같은 로그 해 | n = 64에서 ≤ 1e-3 ΔT, 차수 ≥ 1.8 | 1.06e-5; 차수 1.51, 1.31, 1.17 | **등록했으나 미달**: 차수 1.17 < 1.8(크기는 통과) |
| N5 | scikit-fem, 같은 이산화, 대류와 원천; 복사 추가 | 온도 폭의 ≤ 1e-9 | 7.8e-15; 1.9e-14 | 통과 |
| N6 | 상수 모델을 상수 k 풀이와 비교 | ≤ 1e-12, 보정 ≤ 2 | 4.3e-15, 보정 1 | 통과 |
| N7 | N1, N2, N5의 보정 수 | ≤ 8 | 4, 5, 4(복사 5) | 통과 |
| N7 | 2차, 정확한 derivative: r_k < 1e-2 뒤 r_(k+1) ≤ 10 r_k² | 그대로 | N5(2.9, 7.6) | 통과 |
| N7 | N1, N2, 복사 있는 N5에 같은 기준 | 그대로 | 상수 최대 3650(N1), 19(복사) | **등록했으나 미달**: 3650 > 10(N1), 19 > 10(복사 있는 N5) |
| N7 | `derivative` 없음(N2 슬래브, n = 32) | 수렴, 보정 ≤ 12, derivative 경로와 ≤ 1e-9 ΔT | 보정 5, 1.1e-15 | 통과 |
| N8 | 상수 k·복사·Joule 2D 시험; 복사 결과 | 그대로, 비트 동일 | 711 통과; 복사 온도 SHA-256 그대로 | 통과 |

시험은 통과한 관문을 그 기준으로 돌립니다. 실패는 여기 기록하고 시험하지 않습니다. 결과 뒤 관찰(사후, post hoc; 관문 아님): 접선은
잔차의 중앙 차분과 1e-11로 맞으므로 N7 실패는 정규화 잔차 단위의 상수이지 틀린 접선이 아닙니다. 슬래브 오차는 위·아래
줄에 있고(± 몇 1e-3 K, 반대칭) 가운데 줄에서는 거의 없습니다: 한 칸의 두 삼각형이 칸의 1/3·2/3 지점에서 k를 잡고,
그 차가 띠를 가로지르는 흐름을 만드는데, x 방향으로만 세분한 메시는 그것을 줄이지 못합니다. 양방향으로 세분하면
(ny = n/5) 슬래브는 차수 1.91, 1.94, 1.99(2.0e-5에서 3.6e-7 ΔT)로 수렴합니다. 대각선을 번갈아 두는 것은 도움이 되지
않습니다(1.5e-4에서 2.8e-5). N1, N2, N4를 제한한 것은 풀이가 아니라 등록한 메시입니다.

## 정상 3D

`solve_steady_heat_3d(mesh, thermal_conductivity=ThermalConductivityModel(...) 또는 영역표, ...)`는 같은 모델을 P1
사면체에서 받습니다: 사면체마다 절점 온도 평균에서 k, 접선 K(k) + (dk/dT / 4)(E T) ⊗ 1, 2D와 같은 시작·루프·멈춤
시험·거부이고, 표면 복사와 자연 대류(`radiation=`, `natural_convection=`)를 같은 Newton 풀이에 넣습니다. 직접 희소
풀이만 씁니다(상수 k 풀이가 반복법으로 가는 자유 미지수 10,000 초과에서도). 모델과 열 접촉·`motion`은 거부합니다.
결과의 `thermal_conductivity`는 해에서 사면체마다의 k, `newton_residuals`는 Newton 기록입니다.

2026-12-07 결과 전에 등록한 관문(`tests/galerkin/test_thermal3d_nonlinear_conductivity.py`,
`test_crosscheck_skfem_thermal3d_nonlinear_k.py`); 모든 메시는 모든 방향으로 함께 세분, ΔT는 고정 온도 폭:

| 관문 | 사례 | 기준 | 측정 | |
| --- | --- | --- | --- | --- |
| M1 | 키르히호프 막대 `box_mesh(1, 0.2, 0.2, 10m, 2m, 2m)`, m = 1, 2, 4, 8, 300 → 600 K, 선형 k | m = 8에서 ≤ 5e-6 ΔT, 마지막 두 차수 ≥ 1.8 | 2.3e-6; 1.93, 1.98 | 통과 |
| M2 | 같은 막대, 지수 k | ≤ 1e-5 ΔT, 마지막 두 차수 ≥ 1.8 | 1.7e-6; 1.97, 1.99 | 통과 |
| M3 | 단위 정육면체, n = 4 … 32, U = 300 x + 200 y + 100 z W/m, 모든 면에 키르히호프 값, 선형 k | n = 32에서 ≤ 1e-4 ΔT, 마지막 두 차수 ≥ 1.8 | 8.8e-9; 1.97, 1.99 | 통과 |
| M4 | scikit-fem, 같은 이산화, 대류와 원천; 복사 추가 | 온도 폭의 ≤ 1e-9 | 2.0e-14; 2.2e-14 | 통과 |
| M5 | 상수 모델을 상수 k와 비교 | ≤ 1e-12, 보정 ≤ 2 | 2.1e-15, 2 | 통과 |
| M6 | 보정 수(M1, M2의 가장 고운 둘, M3 n = 16, M4) | ≤ 8 | 3 – 5 | 통과 |
| M7 | 2차, 정확한 derivative: r_k < 1e-3 뒤 r_(k+1) ≤ 1e4 r_k² (M1, M2, M4) | 그대로 | M2 최대 8865, M4 5.8·6.3, M1 m = 4까지 3490 | 통과 |
| M7 | 같은 기준, M1 m = 8 | 그대로 | 16084 | **등록했으나 미달**(registered, not met): 16084 > 1e4 |
| M8 | `derivative` 없음(M2 막대, m = 4) | 보정 ≤ 12, derivative 경로와 ≤ 1e-9 ΔT | 5, 5.3e-15 | 통과 |
| M9 | 3D 열 시험; 상수 k·복사·자연 대류 결과 | 그대로, 비트 동일 | 338 통과; SHA-256 그대로 | 통과 |

시험은 통과한 관문을 그 기준으로 돌립니다. 실패는 여기 기록하고 시험하지 않습니다. 결과 뒤 진단(사후, post hoc; 관문 아님):
2차 상수는 정규화 잔차 단위에서 h가 반으로 줄 때마다 약 4–5배 커져, 등록한 1e4가 고려한 1/h 배보다 빠릅니다. M3:
등록문은 온도가 300에서 약 790 K라고 적었는데 이는 등록문의 오기이고, 정의(ΔT = 고정 온도 폭)는 그대로입니다. 고정
온도 폭은 56.8 K(300–356.8 K)이며 모델 범위 200–900 K 안입니다. M1·M2 m = 8(23,409 절점)은 약
10 s, M3 n = 32(35,937 절점)는 39 s입니다.

## 과도 2D

`galerkin.transient_heat.solve_transient_heat(mesh, thermal_conductivity=ThermalConductivityModel(...) 또는
영역표, ...)`는 c가 상수(스칼라나 영역표, 지금처럼)인 c ∂T/∂t − ∇·(k(T)∇T) = Q를 풉니다. 일관 질량, 후진 Euler,
삼각형마다 절점 온도 평균의 k, 평면·축대칭, 과도의 모든 경계 조건(시간 콜백 포함)과 표면 복사. 걸음마다 이전 걸음
상태에서 정확한 접선 M/Δt + K(k) + (dk/dT / 3)(E T) ⊗ 1 + H(+ 복사 접선)의 Newton으로 풀고, 복사도 같은 Newton에
들어가며, 정상 풀이와 같은 공용 루프·정지 판정·반감·유한 차분 접선을 씁니다. 걸음의 정규화 잔차와 열 수지 검사(1e-10)가
뒤따릅니다. 이때 결과의 `thermal_conductivity`는 삼각형 k의 (Nt, M) 이력(`heat_flux` 이력이 이것을 씀),
`newton_residuals`는 걸음마다의 Newton 기록입니다. 스칼라 k는 전과
똑같이 계산합니다.

| 경우 | 오류 |
| --- | --- |
| 초기 온도가 모델 범위 밖 | `ValueError`에서 `TransientHeatStepError`(index 0) |
| 걸음 i에서 고정 온도(콜백 값 포함)가 그 절점을 가진 삼각형의 모델 범위 밖 | `ValueError`에서 `TransientHeatStepError`(index i) |
| 걸음의 Newton 실패(반감 30번 뒤에도 범위 밖, 50회 안에 수렴 못 함, 모델 값 거부) | `HeatNewtonError`에서 `TransientHeatStepError`(index i), 복사가 있으면 `RadiationNewtonError` |
| 모델과 `motion` | `ValueError` |
| 모델과 JAX·PyTorch 값 | `TypeError` |

결과 전 2026-12-07에 등록한 관문(`tests/galerkin/test_transient_heat_nonlinear_conductivity.py`,
`test_crosscheck_skfem_transient_heat_nonlinear_k.py`), 모든 메시는 모든 방향을 함께 세분:

| 관문 | 사례 | 기준 | 측정 | |
| --- | --- | --- | --- | --- |
| T1 | k = k0 b (T + 200 K)의 이동 정확해, w = T + 200 K = A + B (D B t − x), A 600 K, B 100 K/m, D 2e-6 m²/s; 1 × 0.1 m, (10, 2)와 (20, 4), Δt 100·25 s, 1000 s까지 | 모든 저장 시각 ≤ 1e-9 ΔT(100 K) | 최대 2.3e-15 | 통과 |
| T2 | 제조해 T = 300 + (50 + 0.05 t) sin πx sin πy, 지수 k, c 1e6, 단위 정사각형 n = 8 … 64, Δt 100 s, 1000 s까지 | n = 64 ≤ 1e-3 ΔT(100 K), 마지막 두 차수 ≥ 1.8 | 1.5e-4; 2.00, 2.00 | 통과 |
| T3 | 제조해 T = 300 + 50 sin πx sin πy (1 + sin(t / 200 s)), (32, 32), Δt = 400/8 … 400/64 s | 자기 수렴 차수 ≥ 0.9 | 1.02, 1.01 | 통과 |
| T4 | 상수 k; 상수 모델 대 상수 k(T5의 사례) | 비트 동일; ≤ 1e-12 | 상수 k와 복사 이력의 SHA-256 불변; 1.9e-16 | 통과 |
| T4 | 같은 상수 모델의 보정 수 | 걸음당 ≤ 2 | 첫 걸음 3(2.5e-1, 1.8e-16, 9.0e-17, 9.0e-17), 이후 2 | **등록했으나 미달**(registered, not met): 첫 걸음 3 > 2 |
| T5 | 같은 이산화의 scikit-fem: 1 × 0.5 m (16, 8), 왼쪽 300 K, 오른쪽 h 20·280 K, Q 5e3, 지수 k, c 1e6, 100 s × 10; 위 변 복사(ε 0.7, 280 K) 추가 | 폭의 ≤ 1e-9 | 4.9e-14; 3.8e-14 | 통과 |
| T6 | T2(n = 32)와 T5의 보정 수; 정확 도함수 2차, T5 무복사: r_k < 1e-3 뒤 r_(k+1) ≤ 1e4 r_k² | ≤ 6; 적힌 대로 | 4; 상수 최대 2.5e-3 | 통과 |
| T7 | `derivative` 없음(T5 무복사) | 보정 ≤ 12, 도함수 경로와 폭의 ≤ 1e-9 | 4; 9.7e-15 | 통과 |
| T8 | 정상 극한: 지수 k 판 1 × 0.1 m (20, 4) 300 / 600 K와 축대칭 껍질 r 0.5–1 m (20, 4) 600 / 300 K, 20 L² c / k0까지 50걸음 | 정상 k(T) 풀이와 상대 ≤ 1e-8 | 6.1e-15; 7.6e-16 | 통과 |
| T9 | 과도 열·복사 시험; 복사 결과 | 그대로, 비트 동일 | 모두 통과; SHA-256 불변 | 통과 |

시험은 통과한 관문을 그 기준으로 실행하며, 실패는 시험이 아니라 여기에 기록합니다. 결과 뒤 관찰(사후, post hoc; 관문 아님): 첫 걸음의
세 번째 보정은 반올림 바닥에서 공용 루프의 정지 규칙 때문입니다(잔차가 1.8e-16에서 9.0e-17로 한 번 더 반으로
줄어 루프가 보정을 하나 더 했습니다).

## 과도 3D

`galerkin.transient_heat3d.solve_transient_heat_3d(mesh, thermal_conductivity=ThermalConductivityModel(...) 또는
영역표, ...)`는 c가 상수인 c ∂T/∂t − ∇·(k(T)∇T) = Q를 P1 사면체에서 풉니다. 일관 열용량, 후진 Euler, 사면체마다
절점 온도 평균의 k, 3D 과도 경계 조건(상수 고정 온도, 유입 열유속, 대류, 그리고 같은 Newton 풀이 안의 상수 주변 온도 표면 복사: [열전도율 모델과 함께 쓰는 과도 3D](thermal_radiation.md#열전도율-모델과-함께-쓰는-과도-3d); 모델이면 열 접촉은 거부). 구간마다 이전
상태에서 정확한 접선 M/Δt + K(k) + (dk/dT / 4)(E T) ⊗ 1 + H의 Newton으로 풀고, 공용 루프·정지 판정·반감·유한 차분
접선을 씁니다. 구간의 자유 잔차 검사(1e-10)가 뒤따릅니다. 메시 전체가 참조 온도 하나(첫 초기값)를 쓰며, 상수 k
풀이가 큰 열전도도 대비에 쓰는 영역별 참조는 모델과 함께 쓰지 않습니다. 결과의 `thermal_conductivity`는 사면체 k의
(S, M) 이력, `newton_residuals`는 구간마다의 Newton 기록입니다(모델이 없으면 둘 다 None). 스칼라나 영역표 k는 전과
똑같이 계산합니다.

| 경우 | 오류 |
| --- | --- |
| 초기 온도, 또는 모델 사면체의 고정 온도가 모델 범위 밖 | 어느 구간보다 먼저 `ValueError` |
| 구간의 Newton 실패 | 구간을 밝힌 `HeatNewtonError` |
| 모델과 열 접촉 | `ValueError` |
| 모델과 `callback(time)`로 준 `radiation` 주변 온도 | `ValueError` |
| 모델과 JAX·PyTorch 값 | `TypeError` |

결과 전 2026-12-07에 등록한 관문(`tests/galerkin/test_transient_heat3d_nonlinear_conductivity.py`,
`test_crosscheck_skfem_transient_heat3d_nonlinear_k.py`), 모든 메시는 모든 방향을 함께 세분. 3D 과도 풀이는 상수 고정
온도만 받으므로 2D의 이동 해(T1)에 대응하는 것이 없어 X1이 대신합니다.

| 관문 | 사례 | 기준 | 측정 | |
| --- | --- | --- | --- | --- |
| X1 | Kirchhoff 정상 극한: 선형 k, 막대 `box_mesh(1, 0.2, 0.2, 10m, 2m, 2m)`, m = 1, 2, 4, 300 / 600 K, 20 L² c / k0까지 50구간 | m = 4 ≤ 2e-5 ΔT(300 K), m 2 → 4 차수 ≥ 1.8(정상 M1 수치의 2배 여유) | 9.0e-6; 1.93 | 통과 |
| X2 | 제조해 T = 300 + (50 + 0.05 t) sin πx sin πy sin πz, 지수 k, c 1e6, 단위 정육면체 n = 4, 8, 16, Δt 100 s, 1000 s까지, 원천은 무게중심에서 t_(i+1) 값 | n = 16 ≤ 1e-2 ΔT(100 K), 8 → 16 차수 ≥ 1.8 | 1.07e-3; 1.86, 1.80 | 통과 |
| X3 | 제조해 T = 300 + 50 sin πx sin πy sin πz (1 + sin(t / 200 s)), n = 8, Δt = 400/8 … 400/64 s, 풀이기의 중점 원천 | 자기 수렴 차수 ≥ 0.9 | 0.28, 0.74 | **등록했으나 미달**(registered, not met): 차수 0.28, 0.74 < 0.9 |
| X4 | 상수 k(단일 영역+대류·유입 열유속, 고대비 영역표, 열 접촉); 상수 모델 대 상수 k | 비트 동일; ≤ 1e-12, 보정 ≤ 3 | SHA-256 불변; 1.9e-16, 3 | 통과 |
| X5 | 같은 이산화의 scikit-fem: `box_mesh(1, 0.5, 0.5, 8, 4, 4)`, x0 300 K, x1 h 20·280 K, Q 5e3, 지수 k, c 1e6, 100 s × 10; y1 유입 1e3 W/m² 추가 | 폭의 ≤ 1e-9 | 7.4e-14; 2.3e-14 | 통과 |
| X6 | 보정 수(X2 n = 16, X5); 2차, X5만: r_k < 1e-3 뒤 r_(k+1) ≤ 1e4 r_k² | ≤ 6; 적힌 대로 | 5; 상수 최대 4.3e-3 | 통과 |
| X7 | `derivative` 없음(X5) | 보정 ≤ 12, 도함수 경로와 폭의 ≤ 1e-9 | 5; 9.2e-15 | 통과 |
| X8 | `solve_steady_heat_3d`와 정상 극한: 지수 k 막대 300 / 600 K; 대류와 원천 | 상대 ≤ 1e-8 | 3.8e-16; 1.0e-15 | 통과 |
| X9 | 3D 과도 시험(열, 분해, 이동, 고대비, 접촉, Joule, 열탄성) | 그대로 | 모두 통과 | 통과 |

시험은 통과한 관문을 그 기준으로 실행하며, 실패는 시험이 아니라 여기에 기록합니다. X4·X6의 보정 수 문턱은 결과 전에
2D 과도 T4와 정상 3D M7 관찰로 정했습니다(정지 규칙이 반올림 바닥에서 보정을 최대 두 번 더 할 수 있음). 결과 뒤 진단(사후, post hoc; 관문
아님): 풀이기는 원천을 구간 중점에서 표본하는데, 이 해에서는 그 오차와 후진 Euler의 오차가 거의 상쇄되어(차이가 원천을
구간 끝에서 줄 때보다 약 50배 작음) 등록한 걸음이 점근 영역 전입니다. 400/256 s까지 이으면 차수가 0.89, 0.95로
오르고, 원천을 구간 끝에서 주면 1.02, 1.01, 1.00, 1.00입니다.

## 한계

- 정상·과도, 2D·3D, c 상수; 삼각형·사면체마다 등방 k(T) 하나, 3D는 직접 풀이만. 시작이 고정(온도·하중 연속법 없음)이라 시작 온도에서 멀리 크게 바뀌는 k는
  반감이 필요하거나 실패할 수 있습니다.
- 한 방향으로만 세분한 메시는 변하는 k에서 1차로 수렴합니다(위).
- 자연 대류와 함께(정상 2D): 돌지만 참조해로 검증하지 않았습니다(runs, not validated against a reference). 이를 다루는
  등록 관문은 없고, 스모크 확인만 했습니다(상수 모델 대 상수 k, 보정 4번에 3.4e-16).
- 과도 2D: 걸음이 잔차에 필요한 것보다 Newton 보정을 하나 더 할 수 있습니다. 결과 뒤 관찰(T4, 사후, post hoc; 관문 아님):
  반올림 바닥에서 잔차가 한 번 더 반으로 줄면(1.8e-16에서 9.0e-17) 공용 정지 규칙(`galerkin._heat_newton`:
  1e-8 아래이고 더는 반으로 줄지 않음)이 보정을 하나 더 합니다. 규칙은 여기서 바꾸지 않습니다.
