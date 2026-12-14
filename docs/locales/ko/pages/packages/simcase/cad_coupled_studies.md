# 온도에 따르는 재료와 연성 스터디

[English](../../../../../packages/simcase/cad_coupled_studies.md) | **한국어**

[문서 홈](../../index.md) · [모델 만들기](../../modeling/index.md) ·
[Studio CAD 작업 공간](workspace.md) · [CAD 문서 버전 14](cad_document_v14.md)

버전 14의 CAD 문서는 재료의 전기 전도도, 영률, 열팽창을 온도에 대한 표로 줄 수 있고, 그것을 통해 풀이를
연성합니다. Joule 스터디에서는 전기와 열 풀이를, 열-구조 스터디에서는 열과 구조 풀이를 잇습니다. 이 쪽은 표가
뜻하는 것, 연성 풀이가 반복하는 방식과 완화가 필요한 때, 연성 실행이 기록하는 것을 설명합니다. 규범 문서는
[CAD 문서 버전 14 계약](cad_document_v14.md)이고, Studio 화면은 [작업 공간 안내](workspace.md)에 있습니다.

## 재료 표

`electrical_conductivity`, `young_modulus`, `thermal_expansion`은 수나, `kelvin`이 먼저이고 `values`가 뒤인
2–64점의 표를 받습니다.

```json
{"id": "mat0", "name": "Heater alloy", "thermal_conductivity": 15.0,
 "density": 8000.0, "specific_heat": 450.0,
 "electrical_conductivity": {"kelvin": [250.0, 600.0], "values": [50000.0, 400000.0]}}
```

온도는 켈빈이며 1–5000 K 안에서 엄격히 증가하고, 값은 속성의 단위와 범위(S/m, Pa, 1/K)를 따릅니다. 열전도도,
밀도, 푸아송 비 같은 다른 속성은 수로 남습니다. 표는 점 사이에서 선형이고 사면체마다 평균 절점 온도에서
계산합니다. 외삽은 하지 않습니다. 첫 점보다 낮거나 마지막 점보다 높은 온도는 `CAD_MATERIAL_RANGE`로 거부하며,
재료, 속성, 바디, 온도, 표의 범위를 알려 줍니다. 어떤 점 너머로 값을 유지하려면 같은 값의 마지막 점을 더합니다.

위 표에 같은 규칙을 NumPy로 쓰면 다음과 같습니다.

```python
import numpy as np

kelvin = np.array([250.0, 600.0])
sigma = np.array([5.0e4, 4.0e5])          # S/m


def conductivity(temperature):
    t = np.asarray(temperature, dtype=float)
    outside = t[(t < kelvin[0]) | (t > kelvin[-1])]
    if outside.size:
        raise ValueError(f'{outside[0]:g} K is outside the table, {kelvin[0]:g} to {kelvin[-1]:g} K')
    return np.interp(t, kelvin, sigma)


nodes = np.array([290.0, 300.0, 305.0, 305.0])   # one tetrahedron's nodal temperatures
mean = nodes.mean()
print(f'mean {mean:g} K -> sigma {conductivity(mean):.6g} S/m')
print(conductivity([250.0, 425.0, 600.0]))
try:
    conductivity(610.0)
except ValueError as error:
    print('refused:', error)
```

```text
mean 300 K -> sigma 100000 S/m
[ 50000. 225000. 400000.]
refused: 610 K is outside the table, 250 to 600 K
```

표는 풀이가 온도를 줄 때만 씁니다. Joule 스터디의 전도도, 열-구조 스터디의 영률과 열팽창이 그렇습니다. 전도
바디에 전도도 표가 있는 전기 스터디나, 바디에 영률 표가 있는 구조 스터디는 메시 전에 `CAD_MATERIAL_RANGE`와
reason `no_temperature`로 거부합니다. 표를 가진 속성의 훑기는 그 매개변수에서 거부합니다.

**열팽창.** 열변형률은 기준 온도부터의 계수의 적분이지, 그 온도의 계수에 온도 상승을 곱한 것이 아닙니다. 선형
표의 한 구간에서 적분은 중점의 계수에 상승을 곱한 것입니다.

```python
import numpy as np

alpha_kelvin = np.array([250.0, 500.0])
alpha_values = np.array([2.2e-6, 3.4e-6])    # 1/K


def thermal_strain(t_ref, t):
    # the integral of the piecewise-linear table from t_ref to t (exact: trapezoids on the knots)
    knots = np.union1d(alpha_kelvin, [t_ref, t])
    knots = knots[(knots >= min(t_ref, t)) & (knots <= max(t_ref, t))]
    a = np.interp(knots, alpha_kelvin, alpha_values)
    area = np.sum(0.5 * (a[1:] + a[:-1]) * np.diff(knots))
    return area if t >= t_ref else -area


strain = thermal_strain(293.15, 400.0)
mean_alpha = np.interp(0.5 * (293.15 + 400.0), alpha_kelvin, alpha_values)
print(f'strain {strain:.6e}, product with alpha(T) {np.interp(400.0, alpha_kelvin, alpha_values) * (400.0 - 293.15):.6e}')
print(f'equal to the mean coefficient times the rise: {np.isclose(strain, mean_alpha * (400.0 - 293.15), rtol=1e-14)}')
```

```text
strain 2.846014e-04, product with alpha(T) 3.120020e-04
equal to the mean coefficient times the rise: True
```

스터디의 기준 온도는 열팽창 표 안에 있어야 합니다.

## 스터디 연성하기

`joule`이나 `thermo_structural` 스터디는 `coupling`을 받습니다. 모든 필드는 선택이며, 빠진 필드는 기본값을
씁니다.

| 필드 | 기본값 | 범위 | 뜻 |
|---|---|---|---|
| `tolerance_k` | 1e-6 K | 1e-12–1 K | 수렴할 때 반복 사이 온도 변화의 최댓값 |
| `iterations` | 50 | 1–200의 정수 | 반복의 최대 수(과도 실행에서는 시간 단계마다) |
| `relaxation` | 1 | 0 초과, 1 이하 | 새 온도에서 받는 몫, `T_k + ω (T* − T_k)` |
| `thermoelastic` | false | true나 false | 열-구조만: 구조의 변형률이 과도 열 풀이를 데우거나 식힘 |

```json
{"id": "study9", "name": "Heater at 5 V", "kind": "joule",
 "coupling": {"tolerance_k": 1e-8, "iterations": 20, "relaxation": 0.5}}
```

**Joule과 열.** Joule 스터디의 전도 바디에 전도도 표가 있으면 실행은 반복합니다. 지금 온도에서 σ를 계산하고,
전위를 풀고, 그 Joule 전력으로 열을 풀며, 온도 변화가 `tolerance_k` 이하이고 σ의 상대 변화가 10⁻⁸ 이하가 될
때까지 되풀이합니다. 실행은 마지막 반복의 온도를 그것을 낳은 σ와 전위와 함께 남기므로, 전력은 바디들의 Joule
열의 합과 같고 열 균형이 성립합니다. 표가 없으면 연성은 효과가 없고 스터디는 버전 13처럼 풉니다.

**열과 구조.** 영률이나 열팽창에 표가 있는 열-구조 스터디는 그 표를 열 풀이의 온도에서 계산합니다. 과도 열
스터디 위에서 `thermoelastic`이면, 부피 변화율이 열 방정식에도 열원 `−T₀ β tr(ε̇)`로 들어가며(`β = E α / (1 − 2ν)`,
`T₀`는 기준 온도), 각 시간 단계는 열과 구조 사이에서 반복합니다. 그 방정식의 열용량은 일정 변형률의 것
`ρc_ε = ρc − 3 T₀ α β`이고(`ρc`는 밀도와 비열의 곱), `ρc_ε`가 양수가 아닌 바디는 거부합니다. 정상 열 스터디
위에서는 이 항이 0이어서 연성이 아무것도 바꾸지 않습니다.

`iterations` 안에 수렴하지 않는 실행은 `CAD_COUPLING`으로 거부하며, 반복 수, 마지막 변화량, 과도 실행이면 시간
단계를 알려 줍니다. 기록은 저장하지 않습니다.

## 완화가 필요한 때

열-구조 반복은 매번 온도 오차에 바디를 잡은 방식에 따르는 인자를 곱합니다. 바디가 옆으로 늘어날 수 없을 때(일축
변형)는 연성 수 `δ = T₀ β² / (ρc_ε (λ + 2μ))`이고, 자유롭게 팽창할 때는 `−3 T₀ α β / ρc_ε`입니다. 금속에서는 둘 다
몇 백분의 일이어서 반복이 몇 번 안에 수렴합니다. 계약의 사례 R8의 합성 재료(E = 1 GPa, ν = 0.25,
α = 10⁻³ 1/K, T₀ = 300 K, ρc = 3.8 MJ/(m³·K))는 강하게 연성되도록 고른 것입니다.

```python
import math


def factors(E, nu, alpha, T0, rho_c):
    lam_2mu = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))   # lambda + 2 mu
    beta = E * alpha / (1 - 2 * nu)
    rho_c_eps = rho_c - 3 * T0 * alpha * beta           # capacity at constant strain
    uniaxial = T0 * beta**2 / (rho_c_eps * lam_2mu)     # the coupling number delta
    free = -3 * T0 * alpha * beta / rho_c_eps
    return rho_c_eps, uniaxial, free


# case R8's synthetic material, and aluminium near room temperature
for name, args in [('R8', (1e9, 0.25, 1e-3, 300.0, 3.8e6)),
                   ('aluminium', (70e9, 0.33, 23e-6, 293.15, 2700 * 896))]:
    rho_c_eps, uniaxial, free = factors(*args)
    print(f'{name}: rho c_eps {rho_c_eps:.4g} J/(m3 K), uniaxial {uniaxial:.3g}, free {free:.3g}')

# the error factor of one relaxed iterate, T_k + omega (T* - T_k), for the two restraints of R8
for omega in (1.0, 1 / 1.9, 2 / 2.4):
    rates = {name: abs(1 - omega + omega * f) for name, f in (('free', -0.9), ('uniaxial', 0.5))}
    steps = {name: math.ceil(math.log(1e-6 / 10.0) / math.log(r)) for name, r in rates.items()}
    print(f'relaxation {omega:.3f}: factor free {rates["free"]:.2f}, uniaxial {rates["uniaxial"]:.2f}; '
          f'iterations from 10 K to 1e-6 K: free {steps["free"]}, uniaxial {steps["uniaxial"]}')
```

```text
R8: rho c_eps 2e+06 J/(m3 K), uniaxial 0.5, free -0.9
aluminium: rho c_eps 2.323e+06 J/(m3 K), uniaxial 0.0273, free -0.0412
relaxation 1.000: factor free 0.90, uniaxial 0.50; iterations from 10 K to 1e-6 K: free 153, uniaxial 24
relaxation 0.526: factor free 0.00, uniaxial 0.74; iterations from 10 K to 1e-6 K: free 1, uniaxial 53
relaxation 0.833: factor free 0.58, uniaxial 0.58; iterations from 10 K to 1e-6 K: free 30, uniaxial 30
```

반복 수는 10 K 오차에서 시작한 인자 하나의 것입니다. 실제 모델은 두 구속 사이에 있고, 첫 오차는 시간 단계에
달립니다. 완화하지 않으면 R8 재료의 자유 바디는 기본 50번 안에 수렴하지 않습니다. `1 / (1 + 3 T₀ α β / ρc_ε)`
가까운 완화(여기서는 0.526)는 자유롭게 팽창하는 바디에 맞지만 구속된 바디를 느리게 하며, 둘이 함께 있으면 그
사이의 값이 둘을 고르게 합니다. 완화는 구조를 푸는 온도에 적용하므로 열탄성 열도 누그러뜨립니다. ω = 1이면
기록은 수렴한 온도와 그 구조를 그대로 담습니다.

## 연성 실행이 기록하는 것

표나 연성이 없는 문서의 실행은 버전 13의 기록을 그대로 씁니다. 연성 실행은 새 기록 종류를 씁니다.

| 스터디 | 기록 |
|---|---|
| 전도도 표가 있는 Joule | `cad-joule-v3` |
| 표가 있거나, 연성 Joule 열 스터디 위에 있거나, 과도 열 스터디 위에서 `thermoelastic`인 열-구조 | `cad-structural-v3` |

둘 다 값에서 열 부분 뒤에 `coupling`을 더합니다. 반복 수와, 반복마다의(정상) 또는 시간 단계마다 마지막 반복의(과도)
온도 변화가 들어 있고, 전도도에 표가 있으면 σ의 변화를, 열탄성 열이 연성되면 변위의 상대 변화를 함께 담습니다.
전도도에 표가 있는 과도 실행에서는 σ가, 그래서 Joule 열이 시간 단계마다 바뀝니다. 전도 바디마다 시간 단계별
Joule 열을 남기고, 각 단계의 열 균형은 그 단계의 값을 씁니다. `cad-structural-v3`은 사면체에 걸친 열변형률의 가장 작은 값과 가장 큰 값을 더합니다. 열탄성 열이 있으면 바디마다
시간 단계별 열탄성 열이 열 균형에 들어가고, 온도, 변위, 응력 장을 열 스터디의 모든 저장 시각에 남깁니다. 요약은
`coupling/iterations`와 열변형률 극값을 더합니다. 연성 기록은 다른 연성 기록과만 비교하며, 표가 있는 기록과 없는
기록은 서로 다른 종류입니다.
