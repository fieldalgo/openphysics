# 구속된 3D 고체의 응답 스펙트럼 해석

[English](../../../../../packages/galerkin/response_spectrum3d.md)

`galerkin.response_spectrum3d.solve_response_spectrum_3d`는 설계 응답 스펙트럼으로 주어진 지진이나 충격이
지지부를 흔들 때 고체의 최대 응답을 어림한다. 고체의 낮은 모드는 저마다 자기 고유 진동수에서의 스펙트럼
값으로 응답한다. 변위·응력·지점 반력·밑면 전단의 모드 최댓값을 SRSS나 CQC로 조합한다. 모드마다 유효
질량과, 모드들이 잡은 전체 질량의 몫도 알려 준다. 누락 질량 보정을 고르면 모드가 놓친 질량을 더한다.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.response_spectrum3d import DesignSpectrum, solve_response_spectrum_3d

mesh = box_mesh(1.0, 0.05, 0.1, 40, 4, 8)                       # a steel cantilever, m
fixed = {(int(node), axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
spectrum = DesignSpectrum(modal_damping_ratio=0.05,             # the damping of the spectrum
                          period=[0.0005, 0.03, 0.1, 0.5, 4.0],  # s
                          spectral_acceleration=[3.0, 3.0, 7.5, 7.5, 0.9])   # m/s^2
result = solve_response_spectrum_3d(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7800.0, prescribed_displacement=fixed,
    excitation_direction=[0.0, 1.0, 0.0], spectrum=spectrum, mode_count=8, combination="cqc",
    zero_period_acceleration=3.0, rigid_response="lindley_yow")
print(result.cumulative_effective_mass_ratio[-1])               # mass captured by the 8 modes
print(np.abs(result.displacement).max(), result.base_shear)     # m, N
```

입력은 모두 SI 숫자다. 위의 스펙트럼 값은 보기일 뿐이다.

4절점 사면체는 가늘거나 얇은 고체의 굽힘에서 너무 뻣뻣합니다. 두께에 걸친 요소가 6개보다 적으면 처짐은 작게, 진동수는 높게 나오며, 풀이가
이를 [경고합니다](slender_solid3d.md).

## 설계 스펙트럼

`DesignSpectrum(*, modal_damping_ratio, frequency=None, period=None, spectral_acceleration=None,
spectral_displacement=None)`은 스펙트럼 하나를 담는다.

- 가로축은 `frequency`(Hz)나 `period`(s) 가운데 하나만 준다. 엄격히 커지는 양수 꺾임점이 둘 이상
  있어야 한다.
- 세로축은 같은 길이로 하나만 준다. 의사 가속도 Sa(m/s²)나 스펙트럼 변위 Sd(m)이며 양수다. 둘은
  Sa = ω² Sd로 이어진다.
- 꺾임점 사이는 log-log 축에서 직선이고, 꺾임점에서는 정확하다. 꺾임점 밖의 진동수는 거절하므로,
  스펙트럼이 쓰는 모드를 모두 덮어야 한다.
- `modal_damping_ratio`(0 < ζ < 1)는 스펙트럼을 만든 감쇠비다. 모든 모드를 그 감쇠로 본다. 다른 감쇠로
  스펙트럼을 보정하지 않는다.

`spectrum.spectral_acceleration_at(frequency=...)`는 주어진 진동수에서 Sa를 돌려준다.

## 방법

[랜덤 진동](random_vibration3d.md)에서처럼 지정한(0) 변위 성분은 모두 바닥과 함께
`excitation_direction`을 따라 강체 병진한다. 사면체 모형(선형, 또는 `QuadraticMesh3D`의 10절점)의 가장 낮은 `mode_count`개 모드 φᵢ는 일관
질량에 대해 질량 정규화된다. 모드마다 다음을 쓴다.

- 참여 계수 Γᵢ = φᵢᵀ (M r), 유효 질량 Γᵢ²;
- 모드 좌표 최댓값 qᵢ = Γᵢ Sa(fᵢ) / ωᵢ² = Γᵢ Sd(fᵢ), 부호는 Γᵢ를 따른다;
- 변위 φᵢ qᵢ, 바닥에 대한 상대 변위;
- 요소 응력 σ(φᵢ) qᵢ;
- 지점 반력, 지지부가 물체에 가하는 힘: 지지된 성분의 (K φᵢ qᵢ);
- 밑면 전단 Γᵢ Sa(fᵢ) Σ M φᵢ, 축마다. 가진 방향 성분은 유효 질량 곱하기 Sa다.

**조합.** `"srss"`는 √(Σ Rᵢ²), `"cqc"`는 √(Σᵢ Σⱼ ρᵢⱼ Rᵢ Rⱼ)다. 상관 계수는 E.L. Wilson,
A. Der Kiureghian, E.P. Bayo, *A Replacement for the SRSS Method in Seismic Analysis*, Earthquake
Engineering and Structural Dynamics 9 (1981) 187–192의 식 (13)이다. r = ωⱼ/ωᵢ일 때:

ρᵢⱼ = 8 √(ζᵢζⱼ) (ζᵢ + r ζⱼ) r^{3/2} / ((1 − r²)² + 4 ζᵢζⱼ r (1 + r²) + 4 (ζᵢ² + ζⱼ²) r²)

CQC에서는 모드 최댓값의 부호가 중요하다. 변위, 응력(텐서 성분 하나하나), 반력, 밑면 전단을 성분마다
조합한다. 조합된 성분으로 만든 von Mises 응력은 최댓값이 아니므로 주지 않는다.

`cqc_correlation(frequency=..., modal_damping_ratio=...)`와
`combine_modal_responses(values, frequency=..., modal_damping_ratio=..., combination=...)`는 어디서 온
모드 결과에든 같은 규칙을 쓴다. 이 둘은 모드마다 다른 감쇠비도 받는다.

**잡은 질량.** 결과에는 다음이 있다.

- `effective_mass`와 `effective_mass_ratio`(전체 질량 rᵀ M r에 대한 비);
- `cumulative_effective_mass_ratio`;
- `all_mode_effective_mass`: 모든 모드가 함께 잡을 질량;
- `missing_mass`: 그 가운데 포함한 모드들이 놓친 부분.

전체 질량에는 바닥과 함께 움직이는 지지부의 질량도 들어간다. 그 질량은 `all_mode_effective_mass`에
들어가지 않는다.

**누락 질량.** `zero_period_acceleration` a₀를 주면 남은 질량의 정적 응답
u_r = (K⁻¹ M r − Σ φᵢ Γᵢ / ωᵢ²) a₀를 구한다. 그 응력, 반력, 밑면 전단(K u_r의 합력)을 알려 주고, 강체
응답으로 보아 모드 조합에 하나하나 SRSS로 더한다.

**강체 응답.** 스펙트럼의 정점보다 높은 모드는 일부가 바닥과 함께 움직인다. 모든 모드의 그 부분과 누락 질량은 같은 때에 오는데,
SRSS와 CQC는 서로 무관하다고 본다. `rigid_response="lindley_yow"`는 그 부분을 따로 더한다. NRC Regulatory Guide 1.92 개정 3판
(2012)의 C.1.3.2와 C.1.5이고, 바탕은 G.S. Lindley와 J.R. Yow(1980)다.

- 모드 최댓값에서 바닥과 함께 움직이는 몫은 αᵢ = a₀ / Sa(fᵢ)이고 1을 넘지 않는다. 스펙트럼의 가장 낮은 정점보다 아래에서는
  0이다. 정점은 a₀보다 높고, 그 뒤 더 올라가기 전에 Sa가 10 % 내려가는 첫 극대다(그보다
  얕은 골은 거칢으로 본다). 그 Sa의 95 %에 처음 이르는 꺾임점에서 시작한다;
- 강체 부분 αᵢRᵢ와 누락 질량 응답을 부호대로 더한다;
- 주기 부분 √(1 − αᵢ²) Rᵢ는 `combination`으로 조합한다;
- 두 합을 SRSS로 합친다.

0보다 큰 `zero_period_acceleration`이 있어야 하고, 없으면 거부한다. a₀를 스펙트럼에서 어림하지 않는다. 기본값 None은 위와 같이
조합한다. `rigid_response_coefficient(frequency=..., spectrum=..., zero_period_acceleration=...)`가 α를 주고,
`combine_modal_responses`는 어디서 온 모드 결과에든 α와 `missing_mass_response`를 받는다.

**이 선택들의 점검.** `combination_checks(result, spectrum=spectrum)`는 방향마다 가장 큰 변위와 밑면 전단, 그리고 가장
큰 응력이 달라지는 비율을 준다. 결과는 바꾸지 않는다.

- `missing_mass_change`: 빠진 질량을 a₀ 대신, 구한 가장 높은 모드보다 위에서 가장 높은 Sa로 볼 때. 상한이다. 양의 a₀가
  없으면 None. `frequency=next_natural_frequency(mesh, …)`를 주면(고유값 풀이 한 번 더) 다음 모드부터 위로 가장 높은 Sa로 본다.
  그 값이 a₀의 5 % 안이면 빠진 모드가 바닥과 함께 움직이므로 0이다.
- `close_modes_change`: 같은 모드를 SRSS 대신 CQC로 조합할 때. CQC 결과이면 None.
- `rigid_range_change`: `rigid_response="lindley_yow"`로 바꿀 때. 이미 그 결과이면 None. 양의 a₀가 없으면, 스펙트럼의 끝이 평평할
  때만, 그 진동수부터 위로 Sa가 마지막 꺾임점의 5 % 안에 머무는 모드를 부호대로 더한다. 그런 모드가 둘보다 적으면 None.
  `rigid_modes`는 그 진동수부터 위로 Sa가 a₀(또는 그 꺾임점)의 5 % 안에 머무는 모드의 수다.

가장 큰 방향의 20 %에 못 미치는 방향은 견주지 않는다.

## 결과

`ResponseSpectrum3DResult`의 필드:

- `combination`, `modal_damping_ratio`;
- `natural_frequency`(Hz), `participation_factor`, `effective_mass`, `effective_mass_ratio`,
  `cumulative_effective_mass_ratio`, `total_mass`, `all_mode_effective_mass`, `missing_mass`;
- `spectral_acceleration`(모드마다 Sa)과 `modal_coordinate`;
- 모드 최댓값 `modal_displacement` (n, N, 3), `modal_stress` (n, T, 3, 3), `modal_reaction_force`
  (n, N, 3), `modal_base_shear` (n, 3);
- `zero_period_acceleration`과 `residual_*` 필드(보정이 없으면 None);
- `rigid_response`와 `rigid_response_coefficient` (n,), 모드마다의 α(고르지 않으면 None);
- 조합한 `displacement`, `stress`, `reaction_force`, `base_shear`.

## 검증

`tests/galerkin/test_response_spectrum3d.py`가 아래 기준을 확인한다. 기준은 모듈보다 먼저 정했다. 외팔보
문턱은 기존 모드 코드를 시험 운행한 뒤에 정했다. 측정 환경은 Linux, Python 3.12.3, NumPy 2.5.4,
SciPy 1.18.1, OpenBLAS 한 스레드, Haswell·SkylakeX 커널이다. 두 커널의 판정은 같다.

**상관 계수.** 1981년 논문의 다섯 진동수(13.869–54.418 rad/s), ζ = 0.05에서 `cqc_correlation`은 그
Table I의 25개 값과 4.4e-4 안에서 맞는다(문턱 5e-4, 소수 셋째 자리 반올림). 감쇠가 같을 때 식 (13)은
시험에 따로 적은 식 (14)와 4.4e-16 안에서 같다. 진동수가 열 배 떨어진 두 모드의 ρ는 ζ = 1e-6에서
2.8e-13이다. 조합은 손으로 적은 이중합과 1e-14 안에서 같다.

**단자유도 진동자.** 최댓값은 정확히 스펙트럼 값 Sd(f)다(상대 1e-14). Sa·Sd 입력, 진동수·주기 꺾임점,
꺾임점 위와 사이 모두에서 그렇다. 모드 하나로 푼 3D 해석에서도 q₁ = Γ₁ Sd(f₁)이고, 조합한 변위는
|φ₁ q₁|이다.

**2층 전단 건물.** 층 변위와 층 전단이 닫힌 꼴 손계산과 SRSS·CQC 모두에서 1e-12 안에서 맞는다. 경우는
질량·강성이 같은 건물(ζ = 0.05)과, 5 % 동조 질량을 얹어 두 모드가 가까운 건물(ζ = 0.02)이다.

**외팔보.** 1 × 0.05 × 0.1 m, E = 200 GPa, ν = 0인 보를 한쪽 끝에서 고정하고 얇은 쪽으로 가진한다.
Euler–Bernoulli 모드와 비교한다. 그 유효 질량 비율은 0.6131, 0.1883, 0.0647이고 끝 계수 Γφ(L)은
1.5660, −0.8679, 0.5089다.

| 메시 | 유효 질량 비율 오차, 모드 1/2/3 | 끝 계수 오차 | 모드 1 반력 합력 대 밑면 전단 |
|---|---|---|---|
| 10×1×2 | −6.37 / −3.35 / −0.88 % | −6.97 / 7.28 / −8.70 % | 7.2e-4 |
| 20×2×4 | −0.51 / 0.75 / 2.60 % | −0.73 / 1.06 / −1.51 % | 9.3e-5 |
| 40×4×8 | −0.024 / 0.62 / 1.36 % | −0.15 / 0.57 / −1.33 % | 1.2e-5 |
| 80×8×16 | −0.011 / 0.48 / 0.94 % | −0.11 / 0.57 / −1.45 % | 1.6e-6 |

- 40×4×8에서 문턱은 유효 질량 비율 0.5 / 1.5 / 2.5 %, 끝 계수 0.5 / 1.5 / 3 %이며 모두 충족한다.
- 모드 1 오차와 반력 차이는 세분할 때마다 준다.
- 모드 2, 3은 보 값에서 0.5 %, 1 % 가까이에 머문다. L/h = 20인 보에서 전단과 회전 관성이 낼 만한
  크기다.
- Sd가 평평할 때, 처음 10개 모드(그 가운데 y 방향 4개)의 SRSS 끝 변위는 보 끝 계수의 SRSS와 0.39 %
  안에서 맞는다(문턱 1 %).

**누락 질량.**

- 작은 메시의 모든 모드를 넣으면 모드들이 `all_mode_effective_mass`를 8.9e-16 안에서 잡고, 나머지는
  정적 응답의 7e-14다.
- 모드 10개와 평평한 Sa = a₀ = zero_period_acceleration에서, 부호 있는 모드 변위와 나머지의 합은
  체적력 ρ a₀를 준 `solve_elasticity_3d`와 1.8e-11 안에서 같다. 반력은 1.6e-11 안에서 같다. 이때 누락
  질량은 전체의 7.9 %다.
- 등록했으나 미충족: 나머지가 포함한 모드와 K-직교하는지, |φᵢᵀ K u_r| ≤ 1e-10 ‖K φᵢ‖ ‖u_r‖. 측정값은
  4.5e-10(Haswell), 2.6e-10(SkylakeX)이다. u_r은 K⁻¹ M r a₀ 가운데 모드가 지우지 못한 2.4e-4 몫이라서,
  고유 벡터 오차(고유쌍 잔차 최대 1.2e-10)가 이 상쇄로 커진다. 상쇄 전 크기 ‖K φᵢ‖ ‖K⁻¹ M r a₀‖에 대면
  직교성은 최대 1.1e-13이고, 사후에 더한 시험이 이를 1e-12로 묶는다.

**강체 응답** (`tests/galerkin/test_rigid_response.py`; 문턱은 코드보다 먼저 정했다).

- 빠진 것이 없는 모드 하나는 그 모드 그대로다(1e-12).
- 모두 강체인 모드는 ρ a₀를 받는 `solve_elasticity_3d`의 정적 답과 같다(1e-9). 모드 1, 4, 12개에서 그렇다.
- 모든 모드가 정점보다 위이면 강체 부분과 누락 질량의 합은 스펙트럼과 상관없이 그 정적 답이다(1e-9).
- NUREG/CR-6645(1999)의 배관 기준 문제 BM3을 시험용으로 따로 쓴 골조 모델의 모드로 푼다. 진동수 14개가 0.55 % 안, 공개된 지지 반력
  30개가 4.7 % 안, 중앙값 0.6 %다(문턱 5 %와 1 %, 식을 시험해 본 뒤 정함). 강체 부분이 없으면 차이의 중앙값이 25 %다.

시간 이력과 견준 측정(2026-12-24): 사면체 막대와 판, 스펙트럼마다 지반 운동 12개, 가장 큰 밑면 전단과 응력의 평균. 스펙트럼은 그
운동들의 평균 스펙트럼이다. `W-MODES-INCOMPLETE`가 알리는 실행은 뺐다.

| 스펙트럼 | 가장 낮은 모드 | 실행 | 10 % 넘게 작음, 기본값 | `lindley_yow` | 10 % 넘게 큼 |
|---|---|---|---|---|---|
| 평평한 설계 모양 둘(NRC RG 1.60, 2–10 Hz가 평평한 것) | 정점 진동수의 0.35배부터 | 478 | 332 | 4 | 0 |
| | 그보다 낮음 | 86 | 70 | 12 | 0 |
| 정점이 1.7, 4.7, 10 Hz인 지반 셋 | 0.35배부터 | 112 | 31 | 7 | 0 |
| | 그보다 낮음 | 320 | 174 | 87 | 0 |

막대와 판의 이 표본들에서는 이 선택으로 밑면 전단이나 가장 큰 응력이 시간 이력에서 3 %p보다 더 멀어진 적이 없다. 다른 물체(ㄴ자 판, 판, 문틀)로 한
독립 검토의 1,875개에서는 180개가 5 %p 넘게 멀어졌고 거의 모두 큰 쪽이다. 넓은 대역에서 3개, 좁은 대역에서 38개, 정점이 둘인 스펙트럼에서 139개다. 반력이나 단면력처럼 모드의 부호가 섞이는 응답은 더 나빠질 수
있다. 독립 검토에서 720개 가운데 11개가 3–11 %p 나빠졌고, 10개는 정점보다 낮은 모드가 있는 경우였다. 정점보다 훨씬 낮은 모드가 여럿인 경우는 다루지 못한다.
그때는 이 선택이 없을 때와 마찬가지로 27 %까지 작다.

**정점이 둘인 스펙트럼.** 두 정점 사이에서는 큰 쪽으로 어긋난다. 좁은 대역의 운동 둘을 더한 스펙트럼(앞 정점이 뒤 정점의 0.3–0.94배, 물체 60개)에서 밑면
전단과 응력 523개 가운데 2개가 10 % 넘게 작고 70개가 10 % 넘게, 많게는 39 % 컸다. α를 가장 큰 정점부터만 쓰면 86개가 많게는 24 % 작고, 10 % 넘게 큰 것은
없었다. Regulatory Guide는 가장 낮은 진동수의 정점부터 쓰고, 여기도 그렇게 한다.
독립 검토에서 정점이 둘인 608개 가운데 10 % 넘게 작은 것은 56개, 큰 것은 150개였다. CQC만 쓰면 304개와 76개다.

**응력.** 모드 응력은 그 모드 변위를 모든 절점에 지정해 `solve_elasticity_3d`가 돌려주는 응력과 같다.

**오류 주입.** 아래 일부러 넣은 실수 12가지가 저마다 시험을 2~8개 실패시킨다.

- r^{3/2} 거듭제곱 바꿈;
- 교차항에 절댓값;
- Sa를 Sd로 씀;
- Γ 대신 Γ²;
- Sa = ω² Sd에서 2π 빠뜨림;
- 주기를 진동수로 읽음;
- log-log 대신 선형 보간;
- 나머지에서 모드 몫을 빼지 않음;
- 유효 질량 비율을 전체 모드 질량에 댐;
- 반력 부호 뒤집기;
- 식 (13)에서 감쇠 항 하나 빠뜨림;
- (ζᵢ + r ζⱼ) 인자 빠뜨림.

## 한계

- 한 번에 가진 방향 하나. 방향 조합(SRSS, 100-30-30)은 따로 한다.
- 모든 모드에 감쇠비 하나, 스펙트럼의 감쇠비만 쓴다. 스펙트럼의 감쇠 보정이 없다.
- SRSS와 CQC, 그리고 거기에 더하는 Lindley–Yow 강체 응답뿐이다. Gupta 계수, 절댓값 합, 묶음, 이중합 규칙이 없다.
- 강체 응답은 가장 낮은 진동수의 정점에서 시작한다. 그보다 낮은 모드에는 강체 몫이 없다. 그 정점 진동수의 3분의 1쯤보다
  낮은 모드가 여럿이면 조합한 최댓값이 여전히 작을 수 있다(검증 절의 측정). 두 조합 모두, 강체 응답을 쓰든 안 쓰든 그렇고, 이것을
  믿을 만하게 알리는 경고는 없다. 이 범위의 두 표본에서 사례의 29 %와 38 %가, 필요한 모드를 모두 넣고도 10 % 넘게(25 %까지) 작았다.
  CQC의 상관이 까닭은 아니다. 시간 이력에서 잰 상관을 대신 넣으면 조금 더 나빠진다. 느린 모드와 빠른 모드를 합친 응답은 최댓값을
  제곱평균으로 나눈 비가 모드들의 비보다 크고(이 사례들에서 8–13 %), SRSS와 CQC는 두 비가 같다고 본다. 지반 운동에 따라
  달라진다. 20초 더 긴 운동에서는 17 %와 19 %, 0.5 Hz 아래를 줄인 운동에서는 16 %, 더 남긴 운동에서는 38 %와 45 %다. 만든 지반
  운동(거른 잡음, 강하게 흔들리는 구간 약 8초, 감쇠 5 %)으로 쟀고 실제 지진 기록으로는 재지 않았다(2026-12-24). 이런 부품이 중요하면 시간
  이력과 견준다.
- 미충족: 경고 `W-RIGID-MODES`의 기준, 곧 10 % 넘게 작은 실행 가운데 말없이 지나가는 것이 5 % 이하라는 기준을 이 범위에서는 채우지
  못한다. 기준은 다른 표본에 대해 정했고 거기서는 지킨다. 이 범위에서는 강체 응답 없이 498개 가운데 51개(10 %)다. 경고를 더하지는
  않았다. 찾은 가장 나은 지표가 사례의 71–91 %에 떴고, 이 차이를 없애는 설정도 없다.
- 건축 기준 스펙트럼 모양이 없으니 꺾임점을 준다.
- 선형 사면체는 굽힘에 너무 뻣뻣하다. 모서리가 곧은 `QuadraticMesh3D`를 쓰면 되고, 이때 응력은 요소마다의 부피 평균이다. 지지부 근처 응력은 느리게 수렴한다.
- 조합한 von Mises·주응력이 없다.
- Studio에서는 쓸 수 없다. simcase 문서에서는
  [`mechanics.response_spectrum3d`](../simcase/mechanics_response_spectrum3d.md)이다.
- 시간 이력 해석이 없다.
- Linux에서만 확인했다.
