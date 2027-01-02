# 구속된 3D 고체의 랜덤 기저 진동

[English](../../../../../packages/galerkin/random_vibration3d.md)

`galerkin.random_vibration3d.solve_random_vibration_3d`는 가진기 위처럼 지지부가 랜덤 가속도로 흔들리는 고체를 다룬다. 단측 기저 가속도 파워 스펙트럼 밀도(PSD)를 주면 다음을 돌려준다.

- 고른 점의 변위·가속도·응력 응답 PSD
- 메시 전체의 대역 RMS
- 모드의 참여 계수와 유효 질량

메시는 `Mesh3D`(선형 사면체, 굽힘에 너무 뻣뻣하다) 또는 모서리가 곧은 `QuadraticMesh3D`(10절점 사면체, 응력은 요소마다의 부피 평균)이다.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.random_vibration3d import solve_random_vibration_3d

g = 9.80665
mesh = box_mesh(.12, .018, .012, 32, 4, 4, diagonals="alternating")
clamp = {(n, a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
response = solve_random_vibration_3d(
    mesh, youngs_modulus=70e9, poisson_ratio=.33, mass_density=2700., prescribed_displacement=clamp,
    excitation_direction=(0., 0., 1.), frequency=[20., 80., 350., 2000.],
    base_acceleration_spectral_density=g**2 * np.array([.01, .04, .04, .007]),
    mode_count=6, modal_damping_ratio=.02, response_nodes=mesh.boundary["x1"],
)
tip = mesh.boundary["x1"]
print(response.rms_displacement[tip, 2].mean(), response.effective_mass / response.total_mass)
```

4절점 사면체는 가늘거나 얇은 고체의 굽힘에서 너무 뻣뻣합니다. 두께에 걸친 요소가 6개보다 적으면 처짐은 작게, 진동수는 높게 나오며, 풀이가
이를 [경고합니다](slender_solid3d.md).

## 모델

길이 단위는 m이다. 영률(Pa), 푸아송 비, 밀도(kg/m³)는 [구조 고유진동](structural_modes3d.md)처럼 스칼라 또는 영역 매핑으로 준다. 지지된 (절점, 성분)은 모두 `excitation_direction` 방향의 강체 기저 병진 하나와 함께 움직인다. 방향 벡터는 정규화된다. 지정 변위는 기저에 대한 상대값이므로 0이어야 한다. 나머지 면은 표면력이 없다.

기저 방향을 모든 절점에 반복한 벡터를 $r$라 하면 자유 성분은 $M\ddot u + C\dot u + Ku = -(Mr)\,a_b(t)$를 만족한다. 여기서 $u$는 기저에 대한 상대 변위이고, $(Mr)$에는 지지 절점과의 일치 질량 결합이 들어 있다.

- 질량 정규화된 최저 `mode_count`개 모드 $\phi_i$를 중첩한다.
- 참여 계수는 $\Gamma_i=\phi_i^T(Mr)$(kg^1/2)이고, 유효 질량은 $\Gamma_i^2$(kg)이다.
- 감쇠는 둘 중 하나로 준다.
  - `modal_damping_ratio` $\zeta$: 한 값 또는 모드마다 한 값이며, 각각 0보다 크다. 비율이므로 2 %는 0.02이고, 1 이상은 경고와 함께 푼다.
  - Rayleigh 계수 `mass_proportional_damping_coefficient` $\alpha$(1/s)와 `stiffness_proportional_damping_coefficient` $\beta$(s): $\zeta_i=\alpha/(2\omega_i)+\beta\omega_i/2$가 된다.
- 감쇠는 기저에 대한 상대 운동에 작용한다.

기저 가속도 1당 모드 $i$의 응답은 $H_i=-\Gamma_i/(\omega_i^2-\omega^2-2i\zeta_i\omega_i\omega)$이다.

- 상대 변위: $\sum\phi_iH_i$
- 절대 가속도: $r-\omega^2\sum\phi_iH_i$
- 탄성 응력: $\sum\sigma(\phi_i)H_i$

입력은 결맞는 단일 원천이므로 각 응답 PSD는 모드 교차항을 모두 포함한 $|H(f)|^2S(f)$이다. SRSS·CQC 근사가 아니다.

## 입력 스펙트럼과 주파수 격자

- `frequency`는 꺾임점 주파수(Hz)를 양수로, 엄격히 증가하게 나열한다.
- `base_acceleration_spectral_density`는 각 꺾임점의 PSD를 (m/s²)²/Hz로 준다. 표준 단위는 m²/s³이고, g²/Hz에는 9.80665²를 곱한다.
- 꺾임점 사이에서는 로그–로그 축의 직선이므로 ±3 dB/옥타브 경사는 꺾임점 두 개로 준다. 대역 밖의 PSD는 0이다.

RMS는 $\sqrt{\int S_y\,df}$를 $f$에 대한 사다리꼴 공식으로 계산한다.

- 기본 격자는 첫 꺾임점에서 마지막 꺾임점까지의 기하 격자이다. 감쇠가 가장 작은 모드의 $2\zeta f$ 폭 안에 `points_per_half_power_bandwidth`개(기본 8개) 점이 들어가며, 꺾임점도 포함한다. 밀도가 한 점에서 다음 점까지 $e^{0.2}$배 넘게 바뀔 꺾임점 사이(좁고 높은 봉우리)에는 점을 더 둔다. 여기서 $\zeta$는 0.1까지만 센다. 감쇠가 큰 응답도 촘촘히 적분하기 위해서이며, 모드 하나의 RMS는 $\zeta=50$까지 닫힌 식과 1e−4 안에서 같다.
- `points_per_half_power_bandwidth=None`이면 꺾임점이 그대로 격자가 된다. 직접 만든 격자는 이 방법으로 각 점의 PSD와 함께 준다.
- 200만 점이 넘게 필요한 격자는 거부한다.

## 결과

| 결과 | 모양 | 의미 |
|---|---|---|
| `frequency` | (F,) | 적분 격자, Hz |
| `base_acceleration_spectral_density` | (F,) | 격자 위의 입력 PSD, (m/s²)²/Hz |
| `natural_frequency`, `modal_damping_ratio` | (M,) | 각 모드의 Hz와 감쇠비 |
| `participation_factor` | (M,) | $\Gamma_i$, kg^1/2. 부호는 임의인 모드 부호를 따른다 |
| `effective_mass` | (M,) | $\Gamma_i^2$, kg |
| `total_mass` | 스칼라 | $r^TMr$, 물체 질량(kg) |
| `all_mode_effective_mass` | 스칼라 | 모든 모드의 합 $(Mr)_f^TM_{ff}^{-1}(Mr)_f$, kg |
| `response_nodes`, `response_elements` | (P,), (E,) | 요청한 번호 |
| `displacement_spectral_density` | (F,P,3) | 상대 변위 PSD, m²/Hz |
| `acceleration_spectral_density` | (F,P,3) | 절대 가속도 PSD, (m/s²)²/Hz |
| `stress_spectral_density` | (F,E,3,3) | 탄성 응력 성분별 PSD, Pa²/Hz |
| `rms_displacement`, `rms_acceleration` | (N,3) | 모든 절점의 대역 RMS, m와 m/s² |
| `rms_stress` | (T,3,3) | 응력 성분별 대역 RMS, Pa |
| `input_rms_acceleration` | 스칼라 | 격자 위 입력의 RMS, m/s² |
| `missing_mode_change` | 스칼라 | 빠진 모드가 바닥을 정적으로 따라간다고 할 때 가장 큰 RMS 변위나 응력이 달라지는 비율의 추정 |

`effective_mass.sum()`을 `all_mode_effective_mass`와 비교하면 남긴 모드가 관성을 얼마나 담는지 알 수 있다. 지지 절점의 질량은 참여하지 않으므로 `all_mode_effective_mass`는 `total_mass`보다 작다. 그 차이는 메시 크기에 비례해 줄어든다.

## 검증

점검은 `tests/galerkin/test_random_vibration3d.py`와 `tests/galerkin/test_crosscheck_skfem_random_vibration3d.py`에 있다. 모두 첫 측정 전에 등록했고, 모든 기준을 충족했다.

| 점검 | 기준해 | 측정 | 기준 |
|---|---|---|---|
| R1 외팔보(사면체 3,072개) 첫 모드, [f₁/100, 100 f₁] 평탄 PSD | Miles: $\sigma_u=\lvert\phi\Gamma\rvert\sqrt{W/(64\pi^3f_1^3\zeta)}$ | 1.25e−4(대역 절단) | ≤ 1e−3 |
| | 대역 위 단일 모드 적분의 적응 구적 | 2.1e−6 | ≤ 1e−5 |
| R1c 자유 성분 하나인 사면체 하나 | 닫힌 꼴 요소 행렬과 구적, 변위·절대 가속도 | 4.7e−6, 4.1e−6 | ≤ 1e−5 |
| R2 자유 성분 둘인 사면체 하나, Rayleigh 감쇠 | 닫힌 꼴 행렬의 2 × 2 복소 직접 풀이 | PSD ≤ 1.1e−14, RMS ≤ 9.4e−16 | ≤ 1e−10 |
| R3 전체 모드 기저(96개) | 체적력 $-\rho d$를 준 `solve_structural_harmonic_3d` | PSD ≤ 5.9e−11, RMS ≤ 3.4e−12 | ≤ 1e−8 |
| R4a x·y·z 방향 유효 질량 전체 합 | 독립 희소 풀이 $(Mr)^TM^{-1}(Mr)$ | ≤ 6.1e−16 | ≤ 1e−10 |
| R4b 사면체 48–24,576개의 전 모드 유효 질량 | 물체 질량 $\rho V$ | 부족분 3.18 %, 1.71 %, 0.88 %, 0.45 %. 차수 0.98 | 감소, 차수 ≥ 0.9 |
| R4c 첫 모드 질량 비율과 끝단 계수 $\bar\phi_{tip}\Gamma$ | Euler–Bernoulli 0.6131과 1.5660 | 사면체 34,992개에서 0.6126과 1.5589 | 3 % 이내 |
| R5 모드 1개, 사면체 384–34,992개의 끝단 변위 RMS | Euler–Bernoulli Miles, 13.85 µm | 8.12, 11.67, 12.80, 13.39 µm. 가장 촘촘한 메시 −3.3 % | 차이 감소, 5 % 이내 |
| R6 반전력 대역폭당 점 1, 2, 4, 8, 16개 | R1 구적 | 3.4e−2, 1.6e−3, 9.5e−6, 2.1e−6, 5.2e−7 | 비증가, 2개에서 ≤ 1e−2, 8개에서 ≤ 1e−5 |
| R7 NAVMAT형 프로파일, 20–2000 Hz | 거듭제곱 구간의 닫힌 꼴 적분, 6.058 g | 1.4e−6 | ≤ 1e−4 |
| R8 두 재료 기울어진 고체, 전체 기저 | scikit-fem 12.0.2(BSD-3-Clause) 조립과 조밀 직접 주파수 풀이 | PSD ≤ 5.2e−12, RMS ≤ 3.4e−13, 첫 다섯 모드 유효 질량 1.5e−11 | ≤ 1e−9 |

R3은 판정 없이 보고도 한다. 사면체 3,072개 외팔보에서 열째 진동수의 절반 아래를 모드 10개로 풀 때 빠지는 양이다.

- 끝단 변위 PSD는 전체 조화 응답과 2.1 % 다르다.
- 10개 모드는 전 모드 유효 질량의 90.4 %를 담는다.

R4c·R5 메시는 합쳐 약 7초 걸려 그 시험은 `slow`로 표시했다. R5의 고체 결과는 보 이론보다 3.3 % 낮다. 그 메시에서 3D 첫 진동수가 아직 보 값보다 높고, 고체는 전단 변형을 포함하기 때문이다.

[예제](../../../../../../examples/galerkin/cantilever_random_vibration_3d.py)는 120 × 18 × 12 mm 알루미늄 보를 6.06 g RMS NAVMAT형 프로파일로 수직 가진한다. 10절점 사면체 384개, 모드 6개, 감쇠 2 %를 쓴다.

- 688 Hz 첫 모드가 질량의 61.0 %를 담는다(1,296개로는 686.8 Hz. 1차 사면체 3,072개로는 752 Hz이고 끝단이 16 % 덜 움직인다).
- 평균 끝단은 기저에 대해 19.4 µm RMS 움직인다.
- 6개 모드는 전 모드 유효 질량의 81 %를 담는다.

## 한계

- 한 방향의 균일 병진 기저 입력 하나만 다룬다. 회전, 상관된 다축 입력, 다점 입력은 모델링하지 않는다.
- 감쇠는 상대 운동에 작용한다. 절대 운동에 대한 질량 비례 감쇠와 비비례 감쇠는 모델링하지 않는다.
- 남긴 모드만 응답하며 잔여 질량 보정이나 정적 보정을 하지 않는다. 그 보정이 바꿀 크기는 `missing_mode_change`가 추정한다(구한 가장 높은 진동수에 있는 모드만큼 정적 응답을 키움). 지지부 근처의 절대 가속도와 응력은 `mode_count`에 따라 천천히 수렴하며, 유효 질량 합은 이것을 보여 주지 않는다.
- **물체의 한 부품에서 놓치는 것.** `missing_mode_change`는 물체 전체에서 가장 큰 변위와 응력을 본다. 가볍거나 가는 부품이 있는 무작위 작은 물체
  1,080개를 그 메시의 모든 모드로, 그리고 더 적은 모드로 풀었다(2026-12-24, 선형 사면체). 이 값이 알리지 않는 풀이(4 % 이하이고 가장 높은
  모드가 대역 위에 있음) 가운데:

  | 모드를 어디까지 | 풀이 | 가속도가 10 % 넘게 틀림 | 부품의 가장 큰 응력이 10 % 넘게 틀림 |
  |---|---|---|---|
  | 대역의 끝 | 970 | 56, 최대 40 %, 대부분 지지부 근처 | 12, 최대 32 % |
  | 끝의 1.5배 | 993 | 1, 11 % | 16, 최대 80 % |
  | 끝의 2배 | 1,005 | 0, 5 %를 넘는 것도 없음 | 13, 최대 38 % |

  물체 전체에서 가장 큰 응력의 오차는 12 % 이하였다. **가속도를 읽으려면 대역 끝의 1.5배까지 모드를 구한다.** 가벼운 부품의 응력은 모드 수
  둘로 그 자리를 견준다. 여기서 센 부품은 응력이 전체 최대의 5 % 이상인 것이다.
- 일치 질량 때문에 지지부에 인접한 절점은 모든 모드를 넣어도 고주파에서 절대 가속도 $-(M_{ff}^{-1}M_{fc}r_c)$가 남는다. P1 이산화의 인공물이며 메시를 세분하면 줄어든다. 같은 이유로 Miles의 가속도 식 $\sqrt{\pi f_nQW/2}$는 유한요소 절점의 점검에 쓰지 않는다.
- 응력 PSD는 성분별로 준다. von Mises RMS는 선형 응답이 아니라서 주지 않는다. 첨두 계수, 영점 교차율, 피로는 제공하지 않는다.
- 응력이 없는 형상에 대한 선형 소변형 탄성 모델이다. RMS를 표준편차로 해석할 때만 가우스 통계를 가정한다.

[고유진동수와 모드 형상](structural_modes3d.md) · [조화 응답](structural_harmonic3d.md) · [simcase 문서로 풀기](../simcase/mechanics_random_vibration3d.md)
