# 정상 열전도의 온도 의존 열전도도

[English](../../../../../packages/galerkin/thermal_nonlinear_conductivity.md) | **한국어**

`galerkin.thermal.solve_steady_heat`는 온도 의존 열전도도 k(T), −∇·(k(T)∇T) = Q를 [정상 풀이](thermal_flux_robin.md)의
모든 경계 조건과 [표면 복사](thermal_radiation.md)와 [자연 대류](thermal_radiation.md#자연-대류-ht-정상-2d)까지 함께, 평면과 축대칭 좌표에서 받습니다.
`galerkin.thermal3d.solve_steady_heat_3d`는 사면체에서 받습니다([정상 3D](#정상-3d)). 과도 풀이기는 아직 받지 않습니다.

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

## 한계

- 정상 2D·3D만, 삼각형·사면체마다 등방 k(T) 하나, 3D는 직접 풀이만. 시작이 고정(온도·하중 연속법 없음)이라 시작 온도에서 멀리 크게 바뀌는 k는
  반감이 필요하거나 실패할 수 있습니다.
- 한 방향으로만 세분한 메시는 변하는 k에서 1차로 수렴합니다(위).
- 자연 대류와 함께(정상 2D): 돌지만 참조해로 검증하지 않았습니다(runs, not validated against a reference). 이를 다루는
  등록 관문은 없고, 스모크 확인만 했습니다(상수 모델 대 상수 k, 보정 4번에 3.4e-16).
