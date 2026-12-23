# 2D 반도체 drift–diffusion: 소신호 AC 해석

[English](../../../../../packages/galerkin/semiconductor_small_signal.md) | **한국어**

`solve_drift_diffusion(..., frequency=f)`는 [정상 drift–diffusion 해석기](semiconductor.md)가 수렴한 각 바이어스
점을 선형화해, 접촉의 소신호 어드미턴스 행렬을 깊이 1 m당으로 돌려줍니다.

## 규약

복소값은 galerkin의 다른 곳과 같이 `exp(-i omega t)`를 씁니다.

`Y(omega) = G - i omega C`이므로 정전용량은 `Im Y_kk < 0`일 때 양수입니다.

공학 규약 `exp(+j omega t)`에서는 같은 어드미턴스가 `Y_eng = conj(Y) = G + j omega C`입니다. 회로 시뮬레이터나
DEVSIM과 비교하려면 켤레를 취하십시오. `Y[i, j]`는 접촉 `j`의 소신호 전압 1 V당 접촉 `i`를 통해 소자로 들어가는
전류이며, 다른 접촉은 직류 값에 둡니다.

## 방정식

수렴한 바이어스 점에서 계는 `(J + s M) x = b v`이고 `s = -i omega`입니다.
- `J`는 `(psi, delta_n, delta_p)`(`V_T` 단위)의 정상 Newton Jacobian입니다.
- `M`은 뭉친 상자 전하 `e V_i n_i`와 `e V_i p_i`의 도함수로, `psi` 열을 포함하며 Poisson과 같은 상자 부피를
  씁니다.
- `ref`는 직류 값에 둡니다.
- ohmic 접촉의 소신호 전압 `v`(볼트)는 그 절점에서 `psi = delta_n = delta_p = v / V_T`로, 게이트에서는
  `psi = v / V_T`로 둡니다.

단자 전류는 `I_k = I_cond,k - i omega Q_k`입니다.
- `I_cond,k`는 접촉 절점에서 합한 선형화 운반자 잔차입니다.
- `Q_k`는 전극 전하로, 그 절점의 상자에 Gauss 법칙을 적용한 Poisson 잔차의 합입니다.

계산 방식은 다음과 같습니다.
- 주파수마다 한 번의 분해로 모든 접촉을 풉니다. 행은 복소 행의 크기로 평형화합니다.
- 모든 미지수의 강체 이동은 `J`와 `M`의 정확한 영벡터이므로, `Y`의 각 행의 합은 0입니다. ohmic 접촉의 대각
  성분은 그 행의 다른 성분 합에 마이너스를 붙여 얻습니다. 그러면 접촉 자신의 선형화 흐름이 상쇄되어 잃는 자릿수를
  피할 수 있고, 이는 다수 운반자 흐름보다 훨씬 작은 역방향 전류에서 중요합니다. 게이트의 대각 성분은 직접 읽습니다.
- 준정적 극한 `Y = G - i omega C + O(omega^2)`는 두 번의 실수 풀이 `J x0 = b`, `J x1 = -M x0`으로 얻습니다.

## 입력

| 인자 | 뜻 |
|---|---|
| `frequency` | 소신호 주파수 `f`(Hz), 양수 하나 또는 수열. None(기본값)이면 해석하지 않음 |
| `small_signal_contacts` | 전압이 어드미턴스의 열을 이루는 접촉. None이면 모든 접촉 |
| `find_corner_frequency` | True이면 그 접촉마다 corner frequency도 찾음 |

글자, 살아 있는(JAX, PyTorch) 값, 0 이하이거나 유한하지 않은 주파수, 모르는 접촉과 중복된 접촉은 이름을 붙여
거부합니다. 수렴하지 않는 바이어스 점은 소신호 해석 전에 `DriftDiffusionConvergenceError`를 냅니다.

## 결과

평형을 포함한 각 `DriftDiffusionResult`는 `SmallSignalResult`인 `small_signal`을 가집니다.

| 필드 | 단위 | 뜻 |
|---|---|---|
| `frequency`, `angular_frequency` | Hz, rad/s | 요청한 주파수, `omega = 2 pi f` |
| `contacts`, `driven_contacts` | — | 행과 열의 순서 |
| `admittance_per_depth` | S/m | 복소 `Y[f, i, j]` |
| `admittance_rounding_scale_per_depth` | S/m | 실수부에 `Re Y`의, 허수부에 `Im Y`의 반올림 크기 |
| `small_signal_conductance_per_depth`, `capacitance_per_depth` | S/m, F/m | `Re Y`와 `-Im Y / omega` |
| `quasi_static_conductance_per_depth`, `quasi_static_capacitance_per_depth` | S/m, F/m | `omega -> 0` 극한 |
| `weighted_admittance_per_depth`, `weighted_admittance_rounding_scale_per_depth` | S/m | 각 성분의 가중 잔차 교차 검사 |
| `corner_frequency`, `corner_frequencies`, `corner_count` | Hz, Hz, — | `find_corner_frequency`일 때, 구동 접촉마다 |

반올림 크기는 접촉의 흐름 항과 변위 항 크기의 합에 `64 eps`를 곱하고, 선형 풀이 잔차 가운데 그 접촉의 몫을 더한
값입니다.

corner frequency는 [1 Hz, 1e13 Hz] 구간에서 `-Im Y_kk = Re Y_kk`가 되는 주파수입니다. decade당 20점의 로그 격자에서
찾고, 부호가 바뀔 때마다 이분법으로 상대 1e-9까지 좁힙니다. `corner_frequency`는 가장 낮은 교차점 또는 None이고,
`corner_count`는 찾은 개수입니다. 격자 한 칸(1.122배)보다 가까운 교차점은 놓칠 수 있습니다. 트랜지스터의 `f_T`가
아닙니다.

## 한계

- **강한 반전은 다루지 않습니다.** 거기서 정상 풀이가 수렴하지 않습니다([반도체 쪽](semiconductor.md#한계) 참조).
- **높은 주파수.** 약 1e12 rad/s 위에서 준정적 drift–diffusion은 실리콘이 아니라 모형의 성질입니다.
- **역바이어스의 반올림 크기.** 역방향 전류의 반올림 크기가 전류 자체보다 클 수 있습니다. 크기에 다수 운반자 행의
  선형 풀이 잔차가 들어가기 때문입니다. 아래 긴 다이오드의 -1 V에서 컨덕턴스는 직류 도함수와 1.2e-6까지 맞지만,
  그 크기는 값보다 큽니다.
- **다루지 않음:** 계면 트랩과 산화막 전하, Fermi–Dirac 통계, Schottky 접촉, 터널링, 트랜지스터 `f_T`와 `f_max`,
  잡음, 대신호·고조파 해석.

## 검증

게이트 S1–S15와 고장 주입 SJ1–SJ8은 코드 전에 등록했습니다. 개정 1(코드 전)은 다음을 더했습니다.
- corner frequency와 그 탐색 구간;
- 복소 분해 한 번과 비교하는 비용 게이트;
- -1 V의 S4a를 위한 Richardson 차분;
- 접촉 규약 하나, 입력은 헤르츠;
- S3에서 반올림 크기 아래 성분 건너뛰기;
- 고장 주입 SJ9.

첫 S4a·S8 측정 뒤(*사후*) 두 가지를 정했습니다.
- 준정적 풀이도 AC 풀이와 같은 행 평형화를 씁니다.
- ohmic 대각 성분은 행의 합에서 얻습니다.

물성 숫자는 시험 입력("실리콘 비슷한")입니다.

| Id | 경우 | 게이트 | 측정 |
|---|---|---|---|
| S1 | 균일 n 막대, 0.01과 1 V, `omega / omega_d` = 1e-3, 1, 1e3 | `Y = (sigma - i omega eps) H / L`과 1e-10 안; corner가 `sigma / (2 pi eps)`와 1e-8 안 | 1.7e-14–3.4e-12; corner 1e-8 안, 교차점 하나: 충족 |
| S2 | 행과 열의 합 | max abs Y의 1e-12와 반올림 크기 안 | 충족 |
| S3 | 0 V의 접촉 세 개 다이오드, 1e2–1e14 rad/s의 15개 주파수 | `Y = Y^T`가 1e-10 안; 에르미트 부분 >= -1e-12; `Re Y_kk`는 줄지 않고 `C_kk`는 늘지 않음 | 비대칭 <= 9e-15, 에르미트 부분 >= -8e-14, 단조; 반올림 크기 아래 성분 없음: 충족 |
| S4a | 긴 다이오드, `Re Y(0)`과 직류 전류의 도함수 | 1e-5 안 | 0.2와 0.3 V: 2.5e-6: 충족. **-1 V: 판정 불가**(직류 전류의 반올림 크기가 전류의 3.6e-9로 개정의 2e-9보다 큼); 값은 1.2e-6까지 맞음 |
| S4b | 역바이어스 접합, 1 kHz의 `-Im Y / omega`와 `C(0)` | 1e-6 안 | 약 5e-10: 충족 |
| S4c | MOS 띠, 3.9 / 0의 -1, 0, 0.5 V, `C_gg(0)`과 게이트 전하의 도함수 | 1e-5 안 | 충족 |
| S4d | 역바이어스 접합, 1, 5, 20 V, `C(0)`과 p쪽 전하의 도함수 | 1e-5 안 | 3e-9–4e-8: 충족 |
| S5 | 공핍 정전용량, h = 5, 2.5, 1.25 nm, 역바이어스 0–20 V | 가장 고운 메시에서 1e-3 안, 차수 >= 1.8 | 0, 1, 5, 20 V에서 1.3e-5, 5.7e-6, 1.7e-6, 4.8e-7; 차수 2.00: 충족(`studies/semiconductor_small_signal_s5.py`, 26분) |
| S5r | 줄인 S5(*사후*, 시간 한도 때문에): 역바이어스 0, 1, 5 V, h = 10, 5, 2.5 nm | S5와 같음 | 5.2e-5, 2.3e-5, 7.0e-6; 차수 2.00: 충족(slow 시험, 3분) |
| S6 | SRH 없는 짧은 다이오드, `kW coth kW` | Re 비 5e-3, Im 차 1e-2, `Re Y(0)` 1e-2 안 | 8.7e-4, 1.3e-3, 9.4e-4: 충족 |
| S7 | SRH 없는 층이 있는 긴 다이오드, 층 닫힌 식 | S6과 같음 | 1.4e-3, 1.0e-3, 2e-4: 충족 |
| S8 | MOS 저주파 C–V와 첫 적분, 수준 세 개 | 가장 고운 수준에서 1e-3 안, 감소 | 다섯 경우 충족(1e-6–4.4e-4). **등록했으나 충족하지 못함:** 3.9 / 0의 -1 V 1.0e-3, 11.7 / 0의 -1 V 6.6e-3(강한 축적), 3.9 / -0.9의 0 V 2.3e-3, 모두 h^2로 감소; 11.7 / -0.9의 0 V 9.8e-3, 감소하지 않음 |
| S9a, S9b | MOS 고주파 평탄부 | `C(1e7) / C(1e9)`와 `C(1e8) / C(0)`이 1e-4 안(rad/s) | <= 1.9e-5, <= 1.9e-7: 충족 |
| S9c | 약한 반전, `C(0) - C(1e8)`과 첫 적분 분포 위 구적으로 얻은 전자 수 고정 기준(Brews) | 그 차의 5e-2 안 | C의 8.07e-6 대 8.01e-6: 7.4e-3: 충족 |
| S10 | 저장한 DEVSIM 소신호 기록 | 1e-6 안 | 기준을 돌리지 않음(DEVSIM 환경이 여기 없음). 닫힌 식과 해석기 자신의 직류 도함수가 비교를 맡음 |
| S11 | 가중 잔차 추정값 | 더 큰 반올림 크기 안 | 그 크기의 4.2e-3: 충족 |
| S12 | 정전용량이 있는 모든 경우 | `C > 0` | 충족 |
| S13 | 퇴행 없음 | 정상 게이트가 기록대로 | 충족 |
| S14 | 거부 | 이름 붙은 오류 | 충족 |
| S15 | 비용, 20,301 절점 다이오드 | AC 풀이 한 번 <= 복소 분해 1.5번 | 1.18: 충족 |
| SJ1–SJ9 | 고장 주입 | 각각 게이트에서 실패 | 충족. 다만 SJ1(`psi` 열 없는 저장)은 S2와 S3에서 실패하지만 **S4c에서는 실패하지 않아 등록했으나 충족하지 못함**: 게이트의 준정적 정전용량은 저장 항을 쓰지 않음 |

**원인과 다음 단계.**
- S8: 강한 축적과 반전의 시작에는 계면에 더 고운 셀이 필요합니다(-1 V의 G10과 같음). 강한 반전에 가장 가까운
  경우 말고는 오차가 h^2로 줄어듭니다. 다음 단계는 계면 쪽으로 등급을 준 메시입니다.
- -1 V의 S4a: 판정을 막는 것은 일치가 아니라 직류 전류의 반올림 크기입니다.

시험: `tests/galerkin/test_semiconductor_small_signal.py`(S4d, S5r, S15는 slow).
