# 하중 이력으로 피로 수명 구하기

[English](../../../../../packages/galerkin/fatigue.md)

`galerkin.fatigue`는 응력이나 소성 변형률의 이력에서 피로 손상을 구한다. rainflow 방법으로 주기를
세고, 주기마다 S–N 또는 변형률–수명 법칙으로 수명을 구한 뒤, Miner 법칙으로 손상을 더한다. 후처리일
뿐 아무것도 풀지 않는다. 이미 가진 이력, 예를 들어 [3D 열응력 이력](thermoelasticity3d.md)의 요소 응력을
읽는다.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
from galerkin.fatigue import basquin_damage, equivalent_stress

mesh = box_mesh(2.0, 1.0, 1.0, 4, 2, 2)
fixed = {}
for tag, axis in (("x0", 0), ("x1", 0), ("y0", 1), ("z0", 2)):   # a bar held between two walls
    fixed.update({(int(node), axis): 0.0 for node in mesh.boundary[tag]})
time = np.arange(33.0)                                            # two thermal cycles, 16 samples each
temperature = 300.0 + 80.0 * np.sin(2 * np.pi * time / 16)
history = solve_thermoelasticity_history_3d(
    mesh, time=time, temperature=np.repeat(temperature[:, None], mesh.num_nodes, axis=1),
    stress_free_temperature=300.0, linear_expansion_coefficient=12e-6, youngs_modulus=200e9,
    poisson_ratio=0.3, prescribed_displacement=fixed)

stress = np.stack([step.stress for step in history.steps])       # (S, elements, 3, 3), Pa
signed = equivalent_stress(stress=stress, measure="signed_von_mises")   # (S, elements), Pa
damage = basquin_damage(stress=signed, fatigue_strength_coefficient=900e6, fatigue_strength_exponent=-0.09,
                        mean_stress_correction="goodman", ultimate_tensile_strength=600e6, periodic=True)
print(damage.miner_sum.max(), damage.repeats_to_failure.min())   # worst element: D per period, periods to failure
```

입력은 모두 SI 숫자다. 위의 피로 상수는 보기일 뿐이니 실제 재료의 측정값을 쓴다.

## 함수

| 함수 | 입력 | 결과 |
|---|---|---|
| `rainflow_count(values, *, periodic=False)` | 단위가 무엇이든 1차원 계열 | `RainflowCycles` |
| `basquin_damage(*, stress, fatigue_strength_coefficient, fatigue_strength_exponent, mean_stress_correction=None, ultimate_tensile_strength=None, periodic=False)` | 응력 이력 (S,) 또는 (S, P), Pa | `FatigueDamage` |
| `coffin_manson_damage(*, plastic_strain, fatigue_ductility_coefficient, fatigue_ductility_exponent, periodic=False)` | 소성 변형률 이력 (S,) 또는 (S, P) | `FatigueDamage` |
| `equivalent_stress(*, stress, measure)` | 응력 텐서 (..., 3, 3), Pa | 부호 있는 스칼라 (...), Pa |
| `reference_stress(*, stress, measure)` | 응력 이력 (S, ..., 3, 3), Pa | 부호 있는 스칼라 (S, ...), Pa |

`RainflowCycles`에는 센 범위마다 한 항목이 센 순서대로 들어 있다.

- `range`(|a − b|)와 `mean`((a + b)/2): 계열의 단위;
- `count`: 온 주기는 1.0, 반 주기는 0.5;
- `start_index`, `end_index`: 범위를 이루는 두 반전점 a, b의 주어진 계열 안 색인;
- `periodic`.

`FatigueDamage`에는 다음이 들어 있다.

- `miner_sum`(D);
- `repeats_to_failure`(1/D, D = 0이면 inf);
- `cycles`;
- `cycle_damage`(센 주기 하나하나의 손상).

(S,) 이력이면 float, float, `RainflowCycles` 하나, 배열 하나다. (S, P) 이력이면 열마다 따로인 이력으로
보고, 필드는 (P,) 배열과 P개 항목의 튜플이다.

## 주기 세기

`rainflow_count`는 ASTM E1049-85 *Standard Practices for Cycle Counting in Fatigue Analysis*의 3점
rainflow 방법(5.4.4절)을 쓴다. 4점 방법은 없다.

1. 계열을 반전점만 남게 줄인다. 같은 값이 이어지면 첫 점만 남긴다. 한 방향으로 움직이는 구간 안의 점은
   버린다.
2. X를 가장 새 범위, Y를 그 앞 범위라 하자. |X| ≥ |Y|이면 다음과 같이 센다.
   - Y가 시작점을 품으면 Y를 반 주기로 세고, 첫 점을 버리고, 시작점을 Y의 둘째 점으로 옮긴다.
   - 그렇지 않으면 Y를 온 주기로 세고 두 점을 모두 버린다.
3. 끝에서 남은 범위는 모두 반 주기다.

`periodic=True`이면 계열을 되풀이되는 이력의 한 주기로 본다. 크기가 가장 큰 값에서 시작하도록 돌리고,
그 값을 끝에 한 번 더 붙인다. 그 뒤 같은 비교로 모든 범위를 온 주기로 센다. 반전점이 R개인 한 주기는
R/2 주기다. 하루 열 주기처럼 되풀이되는 하중 덩어리에 쓴다. 이때 `miner_sum`은 한 주기의 손상이다.

`periodic=False`이면 이력을 한 번만 센다. 반전점 R개는 (R − 1)/2 주기다. 이력의 양 끝이 반 주기를
보태므로, 이렇게 센 덩어리의 손상은 되풀이되는 덩어리의 한 주기 손상과 꼭 같지는 않다.

히스테리시스 문턱(hysteresis gate)은 없고 범위를 구간으로 묶지도 않는다. 작은 범위가 잡음에서 온다면
계열을 미리 걸러서 넣는다.

## 손상

범위 r, 평균 S_m인 주기의 진폭은 S_a = r/2다. n번(1 또는 1/2) 센 주기는 Miner 합 D에 n / N_f를
더한다.

- **Basquin(S–N):** S_a = σ_f′ (2 N_f)^b. `fatigue_strength_coefficient` σ_f′ > 0,
  `fatigue_strength_exponent` b < 0. 그러면 N_f = ½ (S_a / σ_f′)^(1/b).
- **Coffin–Manson(저주기, 솔더 접합):** Δε_p / 2 = ε_f′ (2 N_f)^c.
  `fatigue_ductility_coefficient` ε_f′ > 0, `fatigue_ductility_exponent` c < 0. 소성 변형률 이력의
  rainflow 범위가 Δε_p다. 변형률–수명 법칙의 이 소성 항만 쓴다.

`mean_stress_correction`은 Basquin 법칙의 S_a를 완전 양진 진폭 S_ar로 바꾼다.

| 보정 | S_ar | 적용 범위 |
|---|---|---|
| `None` | S_a | 언제나 |
| `"goodman"` | S_a / (1 − S_m/S_u) | S_m ≥ 0. S_m < 0이면 S_a(압축 평균에 혜택 없음). S_m ≥ S_u이면 손상 무한대. |
| `"gerber"` | S_a / (1 − (S_m/S_u)²) | Goodman과 같음 |
| `"swt"`(Smith–Watson–Topper) | √(S_max S_a), S_max = S_m + S_a | S_max > 0. S_max ≤ 0인 주기는 손상이 없음. |

Goodman과 Gerber에는 `ultimate_tensile_strength` S_u > 0이 필요하다. `None`이나 `"swt"`와 함께 주면
거절한다.

## 등가 응력

rainflow 세기에는 시각마다 부호 있는 수 하나가 필요하다. `equivalent_stress`는 응력 텐서(대칭 부분)마다
값 하나로 줄인다.

- `"signed_von_mises"`: 대각합의 부호를 붙인 von Mises 응력. 대각합이 0이면 양수로 본다. 인장과 압축이
  갈리므로 평균 응력 보정이 부호를 본다.
- `"maximum_principal"`: 대수적으로 가장 큰 주응력.

두 값 모두 변화를 다 따라가지는 못한다. `"maximum_principal"`은 압축을 0으로 보고, `"signed_von_mises"`는 순수 전단의 두
방향을 모두 양수로 본다. 흔들리는 응력의 옆 방향에 멈춰 있는 응력은 두 값 모두에서 범위의 일부를 가린다.
`reference_stress(stress=..., measure=...)`는 이력 전체 (S, …, 3, 3)를 받아, 점마다 가장 멀리 떨어진 두 상태를 찾는다. 그
변화 D를 따라, D의 가장 큰 주값의 면에 놓인 수직 응력이나 편차 응력에서 D 방향의 몫을 von Mises 응력으로 준다. 한 방향으로
흔들리는 응력이면 어떤 정지 응력이 더해져도 범위가 참값과 같다. 무작위 이력 4,000개에서, 참 범위가 등가 응력의 범위보다
5 % 넘게 큰 것을 놓친 경우는 없었다. 서로 어긋나게 변하는 응력에서는 찾은 두 상태가 가장 먼 쌍보다 가까울 수 있다. 두
손상을 견준다.

이것은 스칼라로 줄이는 것이지 다축 피로 기준이 아니다. 이력 동안 주축이 돌면 두 방법 모두 임계면
방법이 찾을 손상을 놓칠 수 있다.

## 검증

`tests/galerkin/test_fatigue.py`가 아래 기준을 확인한다. 기준은 코드보다 먼저 정했다. 측정 환경은
Linux, Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1, OpenBLAS 한 스레드, Haswell·SkylakeX 커널이다. 두
커널의 판정은 같다.

**공개된 예.** ASTM E1049-85(2017 재승인)는 이력 −2, 1, −3, 5, −1, 3, −4, 4, −2(하중 단위)를 다음과
같이 센다. 범위 3은 0.5 주기, 4는 1.5, 6은 0.5, 8은 1.0, 9는 0.5. 이 숫자는 표준 자체가 아니라 공개 강의
자료에 실린 표준 Fig. 6의 재현본에서 읽었다. `rainflow_count`는 이 셈을 그대로 낸다. 범위마다 반 주기인지
온 주기인지, 어느 두 반전점이 이루는지도 표준의 풀이 단계와 같다. 평균은 정확히 (a + b)/2다.

**주기 세기.** 이 예와, 씨앗을 고정한 2~300점 무작위 이력 200개로 확인한다.

- 반 주기 합은 (R − 1)/2, `periodic=True`이면 온 주기 R/2다.
- `periodic=True`에서는 모든 무작위 이력이, 시험 안에 따로 적은 무차별 rainflow 정의와 정확히 같다. 그
  정의는 Rychlik(1987)의 것으로 알려진 toplevel-up-crossing 형태다. 국소 최댓값마다, 계열이 그 값을 넘기
  전까지 양쪽에서 닿는 가장 낮은 값 가운데 큰 쪽을 그 주기의 최솟값으로 삼는다.

**불변성.** 한 방향 구간 안에 점을 넣거나 점을 되풀이해도 범위·평균·횟수가 바뀌지 않는다. 되풀이되는
이력은 어디서 시작해도 같은 주기를 낸다. 2나 −0.5를 곱하면 범위와 평균이 상대 1e-14 안에서 옮겨지고
횟수는 그대로다.

등록했으나 미충족: 이동을 더한 사상 a·x + c의 상대 1e-14 기준. 사상된 입력의 반올림 때문에, a = 3.7,
c = −40에서 거의 상쇄되는 범위의 상대 오차가 9.9e-13까지 간다. 센 반전점 쌍과 횟수는 그대로다. 모든
범위와 평균은 2.1e-16 × (|a| max|x| + |c|) 안에 있다. 사후에 더한 시험이 이를 1e-15로 묶는다.

**닫힌 꼴과의 손상 비교**(상대 문턱 1e-12):

| 경우 | 닫힌 꼴 | 가장 큰 오차 |
|---|---|---|
| 일정 진폭, 1·7·50 주기, 되풀이 | n / N_f(S_a) | 2.2e-16 |
| 같은 이력을 0에서 시작해 0에서 끝나게 한 번 셈 | (n − ½)/N_f(S_a) + 1/N_f(S_a/2) | 2.2e-16 |
| 두 덩어리: S_a1에서 n₁ 주기, S_a2에서 n₂ 주기, (10, 1000)까지 | n₁/N_f(S_a1) + n₂/N_f(S_a2) | 7.1e-16 |
| 평균 −0.3, 0, 0.2, 0.5 S_u, 보정마다 | n / N_f(S_ar) | 1.6e-16 |
| Coffin–Manson, 되풀이 | n · 2 (ε_a/ε_f′)^(−1/c) | 0 |

Goodman과 Gerber는 S_m ≥ S_u에서 손상이 무한대다. SWT는 S_max ≤ 0에서 손상이 0이다. (S, P) 이력은 따로
P번 부른 결과와 비트까지 같다.

**풀이 결과에 적용.** 위 예처럼 강체 벽 사이에 x 방향으로만 잡힌 막대는 응력이 정확히
σ_xx = −E α (T − T₀) 하나뿐이다. 요소 96개, 열 주기 둘에서:

- 두 등가 응력이 닫힌 꼴과 E α ΔT의 1.8e-15 안에서 맞는다(문턱 1e-9);
- 모든 요소의 Miner 합이 (2 − ½)/N_f(E α ΔT) + 1/N_f(E α ΔT/2)와 상대 1.5e-14 안에서 맞는다(문턱
  1e-9).

**오류 주입.** 아래 일부러 넣은 실수 11가지가 저마다 시험을 2~32개 실패시킨다.

- 반 주기 규칙 제거;
- X ≥ Y 대신 X > Y;
- 마지막 남은 범위 버림;
- 평균을 범위의 절반으로 계산;
- 제곱이 붙은 Goodman;
- 2 N_f 대신 N_f;
- 한 방향 구간의 점을 남김;
- 되풀이 회전을 첫 점에서 시작;
- 대각합 부호 뒤집기;
- 평균을 뺀 SWT;
- 진폭 대신 범위로 계산한 Coffin–Manson.

## 한계

- 피로 한도나 S–N 꺾임점이 없어서 모든 주기가 손상을 낸다. 표면·크기·신뢰도 계수도 없다.
- 히스테리시스 문턱, 범위 구간 묶음, rainflow 행렬, 4점 방법이 없다.
- 다축·임계면 기준이 없다. [랜덤 진동](random_vibration3d.md) PSD에서 구하는 스펙트럼 피로도 없다.
- 변형률–수명은 소성 Coffin–Manson 항뿐이다. 탄성 항, 노치(Neuber) 보정, 온도·주파수 의존,
  Engelmaier/Darveaux 솔더 모형이 없다.
- 여기에는 균열 진전이 없다. [crack_growth](crack_growth.md)를 쓴다.
- 피로 상수는 입력이다. physmat에는 피로 재료 데이터가 없다.
- 세기는 이력마다 Python 반복문이다. 점이 많은 (S, P) 이력은 S × P에 비례해 시간이 든다.
- Studio에서는 쓸 수 없다. simcase 문서에서 `basquin_damage`는
  [`results.fatigue`](../simcase/fatigue_life.md)이고, `coffin_manson_damage`는 Python에서만 쓴다.
- Linux에서만 확인했다.
