# 다공성 전극(P2D) 모형의 리튬 이온 전지

[English](../../../../../packages/galerkin/lithium_ion.md) | **한국어**

`galerkin.lithium_ion`은 리튬 이온 전지의 등온 다공성 전극 모형(의사 2차원, 또는 Doyle–Fuller–Newman 모형)을 풉니다.
x 방향의 전지 한 겹(음극, 분리막, 양극)을 다루고, 각 전극의 거시 절점마다 구형 입자 하나를 두며, 정전류로
방전합니다. 입력은 SI이고, 결과는 전극 넓이당 값입니다.

```python
from galerkin import lithium_ion as li
```

충전, CC-CV, 정전위와 주행 사이클 운전, 온도, 부반응(SEI, 석출), 노화, 이중층, 집전체와 접촉 저항, 입자 크기 분포,
복합 전극, D_s(θ), t₊(c), 비대칭 전달 계수, OCP 이력과 2D·3D 전지는 이 모듈 밖입니다. simcase 문서 종류는 아직
없습니다.

## 정식화

**영역.** x는 음극 집전체(x = 0)에서 음극 (0, L_n), 분리막, 양극을 지나 양극 집전체(x = L)까지입니다. 영역마다
기공률 ε(전해질의 부피 분율)와 Bruggeman 지수 b가 있어, 전해질의 유효 전도도와 확산 계수는 ε^b κ(c)와
ε^b D_e(c)입니다. 전극마다 활물질 부피 분율 ε_s(ε + ε_s ≤ 1), 입자 반지름 R, 비계면적 a = 3 ε_s / R이 있습니다.
`electrical_conductivity` σ는 고체의 유효 전도도이며 그대로 씁니다(Bruggeman 인자 없음).

**방정식.** i_s와 i_e는 고체와 전해질의 전류 밀도, j는 계면 전류 밀도(산화가 양수: 고체에서 전해질로), c는
전해질 농도, c_s(x, r, t)는 입자 농도입니다.

    고체 전하            ∂i_s/∂x = −a j,   i_s = −σ ∂φ_s/∂x                                     (전극)
    전해질 전하          ∂i_e/∂x = a j  (분리막에서 0)
                         i_e = −ε^b κ(c) ∂φ_e/∂x + (2RT/F) ε^b κ(c) (1 − t₊) χ(c) ∂ ln c/∂x
    전해질 물질          ε ∂c/∂t = ∂/∂x (ε^b D_e(c) ∂c/∂x) + (1 − t₊) a j / F
    입자                 ∂c_s/∂t = (1/r²) ∂/∂r (r² D_s ∂c_s/∂r),   r = 0에서 ∂c_s/∂r = 0,   r = R에서 −D_s ∂c_s/∂r = j/F
    반응                 j = 2 j₀ sinh(F η / (2RT)),   j₀ = k c^½ c_ss^½ (c_max − c_ss)^½,
                         η = φ_s − φ_e − U(c_ss / c_max)

c_ss는 입자 표면 농도, χ = 1 + d ln f₊₋ / d ln c는 열역학 인자, t₊는 양이온 수송수(상수), U(θ)는 표면 화학량론
θ의 함수인 전극의 개방 회로 전위입니다. 속도 상수 k의 단위는 (A/m²)(m³/mol)^(3/2)이며, m^2.5 mol^-0.5 s^-1로 준
값은 F만큼 작습니다(입력 검사 참고). F = 96485.33212 C/mol, R = 8.314462618 J/(mol K)는 2019 SI에서 정확한 값입니다.

**경계와 시작.** x = 0에서 φ_s = 0(기준), x = L에서 −σ ∂φ_s/∂x = I(I > 0이 방전), 두 집전체에서 전해질 전류와
유속은 0이고, 분리막 면에서 고체는 절연이므로 그곳에서 i_e = I입니다. 전지 전압은 V = φ_s(L) − φ_s(0)입니다.
시작은 균일합니다: c = c_e,0, 모든 입자에서 c_s = θ₀ c_max. 상태 0의 전위는 이 농도와 인가 전류로 풀므로 상태 0은
V(0⁺)를 담습니다(미분-대수 계의 일관된 시작).

**이산화.**
- x: 영역마다 균일한 P1 요소, 분리막의 두 면에 절점. 전해질의 유속 항은 요소마다 3점 Gauss로 적분하고 κ, D_e, χ는
  P1 농도로 그 점에서 계산하며, 저장 항은 일치 질량 행렬입니다.
- 반응은 절점에 몰아 둡니다: a j는 절점 i의 고체, 전해질 전하, 전해질 물질 행에 그 전극 요소만의 사다리꼴 가중치로
  들어갑니다(분리막 면 절점은 전극 쪽만). 입자마다 절점 하나와 유속 j_i 하나가 있으므로 전하와 리튬 수지는 정확히
  맞습니다(V8, V9).
- r: 모든 입자에서 (0, R)의 균일 P1 요소, 가중치 r²와 일치 질량. 입자의 리튬은 표면 유속만큼 정확히 바뀝니다.
- 시간: 주어진 시각에서 후진 Euler. 전위는 대수 변수입니다.
- 상태마다 정확한 Jacobian과 희소 LU로 일체형 Newton 하나: 반감 선탐색(최대 30번), 표면 화학량론이 (0, 1) 밖이거나
  c ≤ 0이거나 법칙이 범위를 벗어난 시도는 조립 없이 거부, 행 블록마다 항 크기의 1e-10에서 수용하고 10배씩 줄어드는
  동안 1e-13까지 계속, 최대 50번 반복. 블록마다 척도는 미지수의 절대 수준에서 본 항의 반올림 바닥(`_rounding_floor`)
  이상이고, 두 전류 행 블록의 바닥 초과는 보고합니다. 양극 고체는 φ_s − (U_p(θ_p,0) − U_n(θ_n,0))로, 농도는
  시작값으로부터의 편차로 풀어, 짧은 단계의 변화가 4 V나 3e4 mol/m³의 반올림에 묻히지 않게 합니다.
- 미지수: N_x 절점과 N_e 전극 절점에 대해 2 N_x + N_e + Σ N_e,k (n_r,k + 1).

**단계 추정.** 판정 단계(첫 단계, 마지막 판정 단계보다 두 배 넘게 긴 이후 단계, 실행을 끝내는 단계)는 같은 시작에서
반 단계 둘로도 풉니다. 추정 2 |V_full − V_half|는 그 단계 전압 오차의 1차 Richardson 추정이며, 1 mV
(`STEP_ESTIMATE_LIMIT`)를 넘으면 한 번 경고합니다(`VoltageStepWarning`, 첫 그런 단계와 개수를 밝힘). 추정은
국소적입니다: 판정하지 않은 이후 단계로 넘어간 오차는 추정하지 않습니다. 실행은 자기 단계(전체 단계)를 유지합니다.
1 mV 한계를 판정한 방법은 [단계 추정(S1–S11)](#단계-추정s1s11)에 있습니다.

**차단 전압.** `lower_voltage_cut_off`가 있으면 전압이 그 아래로 처음 떨어진 단계를 그 시작에서 다시 풀되, 구간 안에
머무는 할선법(Illinois; 최대 20번, |V − V_min| ≤ 1e-9 V)으로 단계 길이를 찾습니다: `termination = "voltage cut-off"`.
V(0⁺)가 이미 차단 전압보다 낮으면 t = 0에서 멈춥니다(`"voltage cut-off at start"`). 판정 단계의 반 단계 상태가 차단
전압보다 낮은데 끝은 높으면(단계 안에서 V가 다시 올라감), 단계의 시작에서 멈추고(`"voltage cut-off within step"`)
그 구간을 밝힙니다. 그 밖에는 `termination = "final time"`입니다. 차단 전압이 주어졌는데 단계가 수렴하지 않으면 그 단계가
차단 전압을 지나쳤을 가능성이 큽니다(긴 단계는 끝 전압을 보기 전에 입자 표면을 화학량론 0이나 1 너머로 보낼 수 있음).
이때 `LithiumIonConvergenceError`는 전압이 그 단계 안에서 차단 전압을 넘었을 가능성이 크다고 말하고, 마지막으로 수렴한
시각과 그 전압을 밝히며, 그 시각부터 더 짧은 단계를 요청합니다. 실행이 그 단계를 스스로 다시 시도하지는 않습니다.

## API

| 이름 | 설명 |
|---|---|
| `solve_constant_current_discharge(cell, *, current_density, time, elements, radial_elements=None, lower_voltage_cut_off=None)` | 실행; `elements` = x 방향 균일 요소 수 (음극, 분리막, 양극); `radial_elements`는 int 또는 (음극, 양극), 기본값 `DEFAULT_RADIAL_ELEMENTS` |
| `Cell(negative_electrode, separator, positive_electrode, electrolyte, temperature)` | 전지 한 겹(키워드 전용); 모든 값을 검사하고 전극이나 영역을 밝힘 |
| `Electrode(thickness, particle_radius, porosity, active_material_volume_fraction, bruggeman_exponent, electrical_conductivity, maximum_concentration, diffusion_coefficient, intercalation_rate_constant, initial_electrode_stoichiometry, open_circuit_potential)` | 전극 하나(키워드 전용); `open_circuit_potential`은 벡터 호출 가능 객체 U(θ) 또는 (U, dU/dθ) |
| `Separator(thickness, porosity, bruggeman_exponent)` | 분리막(키워드 전용) |
| `Electrolyte(initial_concentration, transference_number, diffusion_coefficient, electrical_conductivity, thermodynamic_factor)` | 전해질(키워드 전용); 마지막 셋은 양의 상수 또는 `ConcentrationLaw` |
| `ConcentrationLaw(evaluate, concentration_range, derivative=None)` | 범위(mol/m³)와 선택적 도함수가 있는 c의 물성(도함수가 없으면 중심 차분) |
| `LithiumIonDischargeResult` | 아래 필드와 `summary()` |
| `LithiumIonConvergenceError` | 수렴하지 않은 상태; `reason`은 `"surface-saturation"`, `"electrolyte-depletion"`, `"law"`, `"newton"` 중 하나이고 `time`, `history`를 담음 |
| `LithiumIonInputWarning`, `VoltageStepWarning` | 입력 검사와 단계 추정 |

`LithiumIonDischargeResult` 필드(인덱스 0은 일관된 시작):
- `time`, `cell_voltage`, `discharged_capacity`(I t, C/m²), `termination`, `termination_detail`.
- `node_coordinates`; 상태마다 (K, N), 필드가 없는 곳은 NaN: `concentration`, `electric_potential`,
  `electrode_potential`, `particle_surface_concentration`, `interfacial_current_density`, `exchange_current_density`,
  `overpotential`, `open_circuit_potential`; 전극마다 `particle_concentration` (K, 절점, n_r + 1).
- `lithium_amount_per_area`(음극, 양극, 전해질, 전체), `relative_charge_balance`, `relative_species_balance`(V8, V9).
- `iteration_count`, `relative_residual`, `rounding_floor_excess`.
- `judged_step_index`, `voltage_step_error_estimate`, `maximum_voltage_step_error_estimate`.
- `c_rate`, `usable_capacity`, `limiting_electrode`: 사용 가능 용량은 θ₀에서 시작해 음극의 평균 화학량론이 0에,
  또는 양극의 평균 화학량론이 1에 이르는 전하이고, C-rate = 3600 I / 그 값입니다.
- `elements`, `radial_elements`, `unknown_count`, `warnings`.

`summary()`는 종료, V(0⁺), C-rate와 사용 가능 용량, t = 0에서 전극마다의 j₀와 과전압, 가장 큰 단계 추정을
출력합니다. 배열은 읽기 전용이고, `.units`는 필드마다 단위를 주며, 물리량에 `str`을 주면 `TypeError`입니다.

**입력 검사**(`LithiumIonInputWarning`; 크기를 바꾼 전지도 쓸 수 있도록 거부하지 않고 경고):
- 입자 반지름이 [1e-8, 1e-3] m 밖, 두께가 [1e-7, 1e-2] m 밖, 고체 확산 계수가 [1e-20, 1e-8] m²/s 밖, c_max가
  [1e3, 1e5] mol/m³ 밖, c_e,0이 [10, 1e4] mol/m³ 밖(µm, cm², mol/L를 SI로 읽은 경우);
- I > 0에서 시작의 j₀/|j̄|가 [1e-3, 1e3] 밖, j̄ = I/(a L)은 균일 반응 전류 밀도(속도 상수가 F만큼 틀리면 검증
  집합에서 7.3e4와 9.5e4, 또는 7.9e-6과 1.0e-5);
- C-rate가 20 초과(mA/cm²를 A/m²로 읽거나 A 단위 전지 전류를 A/m²로 준 경우) 또는 1e-3 미만;
- 마지막 요청 시각이 사용 가능 용량 / I를 넘으면, 그 시각과 그때 비거나 차는 전극.

**거부.** 정의역 밖의 값(전극이나 영역과 인수를 밝힘), 0보다 작은 전류, 배열이나 호출 가능 객체("constant-current
discharge only (I ≥ 0) in this version"), 유한하고 양이 아닌 법칙이나 OCP, 모양이 틀린 도함수, 시작을 담지 않는 범위는
`ValueError`입니다. 입자 표면이 화학량론 0이나 1에 이르러(`"surface-saturation"`, 전극, x, t를 밝히고 더 낮은 전류나
차단 전압을 권함), 전해질이 0에 이르러(`"electrolyte-depletion"`), 또는 나중에 법칙이 범위를 벗어나(`"law"`, 그 이름)
어떤 상태도 수렴하지 않으면 `LithiumIonConvergenceError`입니다. 아무것도 잘라 내지 않습니다.

**반지름 방향 메시.** `DEFAULT_RADIAL_ELEMENTS` = 10은 V11의 반지름 방향 연구에서 기준 방전의 60, 600, 1800 s 전압
오차가 1e-4 V 이하인 가장 작은 n_r입니다. [반지름 방향 메시](#반지름-방향-메시)를 보십시오.

```python
import numpy as np
from galerkin import lithium_ion as li

c_ref = 1000.0                                  # the reference concentration of the made-up laws, mol/m^3
law = lambda f, df: li.ConcentrationLaw(f, (0.0, 1e5), df)
electrolyte = li.Electrolyte(
    initial_concentration=1200.0, transference_number=0.3,
    diffusion_coefficient=law(lambda c: 2.5e-10 * np.exp(-0.6 * (c / c_ref - 1)),
                              lambda c: -0.6 / c_ref * 2.5e-10 * np.exp(-0.6 * (c / c_ref - 1))),
    electrical_conductivity=law(lambda c: 1.2 * c / c_ref * np.exp(1 - c / c_ref),
                                lambda c: 1.2 / c_ref * np.exp(1 - c / c_ref) * (1 - c / c_ref)),
    thermodynamic_factor=law(lambda c: 1 + 0.6 * c / c_ref, lambda c: np.full_like(c, 0.6 / c_ref)))
negative = li.Electrode(
    thickness=80e-6, particle_radius=6e-6, porosity=0.33, active_material_volume_fraction=0.57,
    bruggeman_exponent=1.7, electrical_conductivity=150.0, maximum_concentration=30000.0,
    diffusion_coefficient=2e-14, intercalation_rate_constant=2e-6, initial_electrode_stoichiometry=0.8,
    open_circuit_potential=lambda x: 0.2 - 0.1 * x + 0.05 * np.log((1 - x) / x))
positive = li.Electrode(
    thickness=70e-6, particle_radius=4e-6, porosity=0.35, active_material_volume_fraction=0.55,
    bruggeman_exponent=1.6, electrical_conductivity=4.0, maximum_concentration=50000.0,
    diffusion_coefficient=1e-14, intercalation_rate_constant=1e-6, initial_electrode_stoichiometry=0.4,
    open_circuit_potential=lambda x: 4.0 - 0.6 * x + 0.05 * np.log((1 - x) / x))
cell = li.Cell(negative_electrode=negative, separator=li.Separator(thickness=20e-6, porosity=0.45,
               bruggeman_exponent=1.6), positive_electrode=positive, electrolyte=electrolyte, temperature=298.15)
head = 1e-3 * 1.2 ** np.arange(50)             # graded times: a small first step, growing steps
times = np.concatenate([[0.0], head[head < 5.0], np.arange(5.0, 4001.0, 5.0)])
result = li.solve_constant_current_discharge(cell, current_density=25.0, time=times, elements=(16, 4, 14),
                                             lower_voltage_cut_off=3.0)
print(result.summary())
```

이 예는 이 시험을 위해 지어낸 검증의 매개변수 집합([검증](#검증) 참고)을 수준 2에서 풉니다.

## 검증

검사, 레퍼런스, 임계값은 코드보다 먼저 등록했고, 코드보다 먼저 그것을 바꾼 내용(전압 단계 추정, 시작의 차단 전압, 속도
상수·농도·C-rate·시간 검사, 기본 반지름 방향 메시의 규칙)도 코드보다 먼저 등록했습니다. 결과를 본 뒤 정한 것은 사후(post hoc)로
표시합니다. 결과는 2026-12-24에 이 페이지를 추가하는 코드에서 Linux x86-64, Python 3.12, 단일 스레드로 측정했습니다.

**매개변수 집합은 이 시험을 위해 지어낸 것입니다.** 발표된 전지에서 가져온 값은 없습니다. 값마다 PyBaMM의 `Chen2020`과
`Marquis2019` 매개변수 파일의 같은 양과 비교했고 모두 다릅니다(공통인 것은 표준 25 °C인 T = 298.15 K뿐). 물리적 이유가 있는
값: 기공이 조금 더 많은 음극(ε = 0.33)과 10 %의 바인더·첨가제(ε_s = 0.57); 흑연 층의 보통 크기(150 S/m)와 탄소를 통해
전도하는 산화물의 보통 크기(4 S/m)의 고체 전도도; Bruggeman의 구형 1.5보다 큰 Bruggeman 지수(판상 흑연 1.7, 분리막과
산화물 1.6); 1.2 mol/L 전해질. 나머지는 두 전극이 다르고 바뀌거나 빠진 항이 드러나도록 고른 반올림 값입니다: 두께 80,
20, 70 µm, 반지름 6과 4 µm, ε = 0.45(분리막)와 0.35(양극), ε_s = 0.55, c_max = 3e4와 5e4 mol/m³, D_s = 2e-14와
1e-14 m²/s, k = 2e-6과 1e-6, θ₀ = 0.8과 0.4, 예의 OCP 형태와 전해질 법칙, t₊ = 0.3. "1C"는 I = 25 A/m²의 이름입니다
(사용 가능 용량 1.0559e5 C/m²로는 0.85 C). 수준 m은 n = (8m, 2m, 7m) 요소이며 전지 전체에 간격 10 µm / m 하나를 씁니다.
λ 배율 변형은 κ, D_e, 두 σ에 λ를 곱하고, "상수 D"는 D_e = 2.5e-10 m²/s, "균일 ε"는 모든 영역에서 ε = 0.4, b = 1.6입니다.

**레퍼런스**(`tests/galerkin/lithium_ion_cases.py`에 위 방정식에서 독립적으로 유도해 코딩):
- D1, 일정 표면 유속의 구: 고유함수 급수(tan λ = λ의 근, 4000항);
- D2, 단일 입자 모형: 균일 반응, c_e = c_e,0, 전극마다 D1 입자 하나, V = U_p − U_n − 두 asinh 과전압(I를 고정한
  λ → ∞ 극한);
- D3, Newman–Tobias: 선형 반응과 균일 농도, 전극마다 R_k = L/(κ + σ) [1 + (2 + (κ/σ + σ/κ) cosh ν)/(ν sinh ν)]에
  L_s/κ_eff,s를 더함(R_cell = 2.720948e-3 Ω m²); D3b, 같은 두 전위 문제를 Butler–Volmer로 `scipy.integrate.solve_bvp`로
  풂(1C에서 V(0⁺) = 3.664698300819 V);
- D4, 균일 반응의 정상 전해질(구간별 2차, 분리막에서 1차), λ (c − c_e,0)의 λ → ∞ 극한;
- D5, 전류 0에서 코사인 모드 하나가 μ = π² ε^(b−1) D/L²로 감쇠, 그리고 균일 h에서 P1, 일치 질량, 후진 Euler의 이산
  정확 형태; D5b, 전류 0의 확산 전위 φ_e − φ_e(0) = (2RT/F)(1 − t₊) ∫ χ/c dc;
- D6, 방전 뒤 휴지: 모든 입자가 그 전극의 평균 화학량론에 이름.

따르는 문헌 모형은 Doyle, Fuller, Newman의 다공성 전극 모형과, 그 서술과 점근 극한을 다룬 Marquis, Sulzer, Timms,
Please, Chapman(2019, J. Electrochem. Soc. 166(15), arXiv판, CC BY 4.0)입니다. 그들의 단일 입자 극한과 전해질 보정이
D2와 D4에 해당합니다.

| 검사 | 경우 | 등록 임계값 | 측정 |
|---|---|---|---|
| V1a | 잔차의 중심 차분과 Jacobian 비교, 임의 방향 20개, 기준 방전의 t = 0, 10 s, 1800 s 상태(수준 1, n_r 5)와 λ = 1e3 | 행 블록마다 상대 1e-6 이하 | 충족 |
| V1b | 그 상태를 주는 풀이에서 1e-12 바닥 위의 마지막 Newton 잔차 셋의 차수 | 1.8 이상 | t = 0: 1.96(λ = 1), 2.01(λ = 1e3), 충족; 10 s: 1.54, 1.15와 1800 s: 1.42, 1.38: **등록 기준 미충족**(단계의 첫 잔차가 주로 선형 입자 행에 있어 잔차 셋으로 본 차수가 낮게 나옴) |
| V2a | 입자 하나(R 6 µm, D 2e-14 m²/s, q = 1.0796e-5 mol/(m² s)), 600과 1800 s의 표면값을 D1과 비교, n_r 10, 20, 40 | 차수 1.8 이상; n_r 40에서 q R/D의 3e-5 이하 | 2.7e-4, 6.9e-5, 1.8e-5(600 s)와 2.8e-4, 6.9e-5, 1.7e-5(1800 s): 차수 1.97, 1.93과 2.00, 2.00: 충족 |
| V2b | 같은 입자, n_r 160, dt 20 … 1.25 s, 60 s에서 | 차수 0.9 이상 | 0.995: 충족 |
| V2c | 매 단계 부피 평균을 c₀ − 3 q t/R과 비교 | 상대 1e-12 이하 | 충족(일치 질량의 항등식) |
| V3a | 600과 1800 s에서 D2와의 차이, λ = 10, 100, 1000(수준 2, n_r 20, 5 s 단계) | log10 기울기가 [0.9, 1.1] | 1.087, 1.070: 충족(기본 λ = 10, 100: 1.013, 1.012) |
| V3b | λ = 1e4, 수준 2, n_r 40, 1 s 단계까지 점증, 단계 반분 결합 2V(dt/2) − V(dt) | 60, 600, 1800, 3000 s에서 \|V − D2\| ≤ 1e-5 V | 9.2e-7, 7.9e-7, 7.2e-7, 2.5e-7 V: 충족 |
| V3c | x = 0과 L의 c_s(r)를 균일 유속의 D1과 비교, 1800 s, λ = 1e4 | q R/D의 1e-4 이하 | **등록 기준 미충족**: 5.6e-4, 입자 중심에서 가장 큼; 그곳의 반지름 방향 P1 오차(입자만: n_r 40에서 5.5e-4, n_r 80에서 1.6e-4; 표면에서 1.7e-5) |
| V4 | 상수 D에서 λ (c − c_e,0)를 D4와 비교, 600과 1800 s, 수준 4, n_r 20, 5 s 단계 | λ = 1000에서 D4 범위의 5e-4 이하; 오차(10)/오차(100) ≥ 5 | 1.0e-5, 5.0e-6; 비 10.5, 6.3: 충족. 기본 크기(수준 2, n_r 10, 10 s): 비 12.1과 1.9: 1800 s의 비는 **등록 기준 미충족**(λ = 100이 수준 2의 이산화 오차 2.2e-5에 있음) |
| V5a | 코사인 완화, 균일 ε, 상수 D, I = 0, k = 1e-15, A = 50 mol/m³, 이산 정확 D5와 모든 절점·단계에서 비교 | A의 1e-9 이하 | 수준 1, 2, 4, 8(dt 1, 0.5, 0.25, 0.125 s): 1.06e-11, 1.04e-11, 1.04e-11, 1.04e-11: 충족 |
| V5b | x: dt 0.5 s에서 수준 2 → 4 → 8을 시간 이산·공간 정확 진폭과 비교; t: 수준 8, dt 1 … 0.125 s를 60 s의 D5와 비교 | x 차수 1.8 이상; t 차수 0.9 이상 | x 2.00, t 1.01: 충족 |
| V6 | 계산한 c로 확산 전위를 D5b와 비교, 수준 1 … 8, dt 0.125 s, 그리고 χ ≡ 1 실행 | 수준 4에서 D5b 범위의 2e-3 이하; 차수(4 → 8) 1.8 이상 | 수준 1–8에서 1.0e-9, 2.5e-10, 5.6e-11, 8.8e-12(χ ≡ 1: 2e-3 안); 차수 2.65: 충족 |
| V7a | (OCV − V(0⁺))/I를 D3의 R_cell과 비교, I = 1e-3, 1e-2 A/m², 수준 1 … 16 | 수준 4에서 상대 5e-4 이하; 차수 1.8 이상 | 수준 4에서 3.2e-5; 차수 2.00(8 → 16): 충족 |
| V7b | 1C의 V(0⁺)를 D3b와 비교 | 수준 16에서 1e-6 V 이하; 차수 1.8 이상 | 수준 4, 8, 16에서 2.27e-6, 5.68e-7, 1.42e-7 V; 차수 2.00: 충족 |
| V7c | 분리막을 두 배로: R의 변화를 L_s/κ_eff,s와 비교 | 상대 5e-4 이하 | 3.9e-10: 충족 |
| V8 | 전하: Σ_n w a j = I, Σ_p w a j = −I, 집전체 전류 = I, 모든 실행의 모든 상태 | 상대 1e-9 이하(I = 0이면 절대) | 충족, 단 전류 0 완화 실행(V5)의 시작은 절대값이며 고체 행의 반올림 바닥에 있음: 최대 1.34e-9 A/m², **등록 기준 미충족**; **스킴의 항등식이며 검증으로 세지 않음** |
| V9 | 리튬: 전극 고체마다 ∓I dt/F, 전해질과 전체는 0만큼 변화, 매 단계 | I dt/F의 1e-9 이하 | 충족(위치 찾은 차단 단계 최대 2.7e-11); 스킴의 항등식이며 검증으로 세지 않음 |
| V10a | θ₀에서 휴지, 수준 1과 4, 1e4 s까지 10 단계 | V = OCV, 모든 필드가 1e-12까지 불변 | 정확(0): 충족 |
| V10b | 1800 s 동안 1C, 그 뒤 2e4 s까지 휴지(1 s … 2000 s 단계), 수준 4, n_r 20 | \|V − D6\| ≤ 1e-6 V; 마지막 10 단계에서 단조 | 7.9e-10 V(수준 2, n_r 10: 7.9e-10): 충족 |
| V11 x | n_r 40에서 수준 1 … 16, 1 s 단계까지 점증, 3.0 V 차단까지 | 모든 양에서 차수 1.8 이상; 수준 16의 Richardson 오차 1e-6 V 이하 | 차수 2.00(60, 600, 1800 s의 V, 1800 s의 c_e와 c_ss, t_end); 4.3e-7, 3.8e-7, 3.3e-7 V: 충족 |
| V11 r | 수준 4에서 n_r 5 … 80 | 600, 1800 s에서 차수 1.8 이상; n_r 80의 오차 2e-6 V 이하 | 2.00, 2.00(60 s: 2.00); 8.4e-7, 3.9e-7, 4.1e-7 V: 충족 |
| V11 t | 일관된 시작에서 dt 20 … 1.25 s, 수준 4, n_r 20 | 60, 600, 1800 s의 V와 t_end에서 차수 0.9 이상; 1.25 s의 추정이 60 s에서 5e-5 V 이하, 600과 1800 s에서 1e-5 V 이하 | 차수 0.99, 1.03, 1.00, 1.00; 600과 1800 s에서 8.3e-7, 1.5e-7 V: 충족; 60 s에서 1.26e-4 V: **등록 기준 미충족**(처음 몇 초의 후진 Euler 오차, 단계 추정 참고) |
| V11 기본 | 600 s까지 쌍: 수준 1, 2, 4(n_r 10); n_r 5, 10, 20(수준 2); dt 20, 10, 5 s | x, r 1.6 이상; t 0.8 이상 | 충족(등록된 첫 이동으로 느린 집합으로 옮김) |
| V12 | PyBaMM, 아래 | | |
| V13 | 위의 거부와 경고; 기준 방전에서 경고 없음 | 목록대로 | 충족 |
| V14 | 비용 | 기본 추가분 60 s 이하, 각 30 s 이하, 더 긴 시험은 slow | 기본 시험 67개에 47 s(가장 긴 것 9.0 s; `OPENBLAS_CORETYPE=Haswell`에서 32 s); 느린 시험 38개에 50분, 최대 메모리 0.6 GB |

### PyBaMM 레퍼런스(V12)

PyBaMM 26.12.1.0(BSD-3-Clause; CasADi, LGPL-3.0-or-later를 설치하므로 의존성이 되지 않음)을 별도 환경에서 실행하고, 그
수치를 옆의 생성기가 쓴 `tests/galerkin/reference_values/pybamm/lithium_ion_p2d.json`에 저장했습니다. 시험은 기록만
읽습니다. 기록은 이 모듈이 생긴 뒤 위의 매개변수 집합으로 생성했으며, 그때 모듈은 이 집합의 경우를 계산하지 않았습니다.
DFN 모형은 PyBaMM `Chen2020` 사전의 모든 모형 값을 위의 집합으로 덮어쓰고, 수준 m = 8, 16, 32의 균일 셀 유한
체적(λ = 10은 4, 8, 16), 입자 점 14개, IDAKLU rtol = atol = 1e-8로 풀었습니다. PyBaMM의 메시에 대한 전압 차수는
0.75–0.79(λ = 10에서 0.41)로 [0.8, 1.2] 밖이므로, 등록된 규칙대로 가장 고운 메시의 값을 그대로 쓰고, 그 불확도는 1차
Richardson 값까지의 거리입니다. 불확도가 임계값의 1/5을 넘는 양은 "레퍼런스 미수렴"입니다.

우리 쪽: 수준 8, n_r 40, 2 s까지 점증한 뒤 2 s 단계, 모든 단계를 반으로 나눈 실행과 결합 2X(dt/2) − X(dt). 분포는
1800 s(2C는 900 s)에서 두 집전체를 뺀 수준 1 절점에서, c_s(r)는 x = 0, L_n, L_n + L_s, L과 r/R = 0, 1/4, 1/2, 3/4, 1에서
비교했습니다. 임계값: [10 s, t(3.05 V)]의 V ≤ 5e-5 V, t_end ≤ 상대 1e-4, c_e ≤ 1, c_ss ≤ 2, c_s(r) ≤ 2 mol/m³,
φ_e − φ_e(0) ≤ 5e-5 V.

| 경우 | V (V) | t_end | c_e | φ_e − φ_e(0) (V) | c_ss 음극, 양극 | c_s(r) |
|---|---|---|---|---|---|---|
| 0.5C | 1.31e-5 | 9.9e-7 | 0.096 | 8.0e-6 | 0.064, 0.055 | 1.01 |
| 1C | 2.56e-5 | 9.1e-7 | 0.191 | 1.60e-5(레퍼런스 미수렴: 1.5e-5) | 0.122, 0.111 | **2.01: 등록 기준 미충족**; 사후: 입자 중심에서 우리 반지름 방향 오차(n_r 80: 0.59) |
| 2C | **5.05e-5: 등록 기준 미충족**; 사후: 처음 몇 초의 우리 시간 단계(1 s 단계: 2.46e-5) | 4.6e-7 | 0.378(레퍼런스 미수렴: 0.38) | 3.18e-5(레퍼런스 미수렴: 3.1e-5) | 0.223, 0.225 | **4.09: 등록 기준 미충족**; 사후: 입자 중심에서 우리 반지름 방향 오차(n_r 80: 1.22) |
| 1C, λ = 10 | 1.62e-5 | 3.5e-6 | — | — | — | — |

1C에서 3.0 V 종료 시각은 PyBaMM의 3413.835 s(m = 32)와 9.1e-7 안입니다. 사후 연구에서 한 번에 하나씩 세분했습니다(우리
x 메시를 수준 16으로, 반지름 방향 메시를 n_r 80으로, 단계를 1 s로, PyBaMM의 입자 점을 30으로, 허용치를 1e-9로). c_s(r)
차이는 입자 중심(r = 0)에 있고 우리 반지름 방향 메시로만 줄어듭니다(n_r 80: 2C에서 1.22, 1C에서 0.59 mol/m³). 즉 중심에서의
우리 반지름 방향 P1 오차입니다(V3c). 2C 전압 차이는 처음 몇 초에 있고(15 s에서 가장 큼) 주로 우리 시간 단계로 줄며(1 s
단계: 2.5e-5 V) n_r 80으로 조금 줄어듭니다(3.5e-5 V). PyBaMM의 입자 점과 허용치는 이를 움직이지 않습니다. 다른 모형 항을
가리키는 것은 없습니다. **같은 입력으로 이 전압 곡선을 PyBaMM의 DFN과 비교하는 사용자는 이 메시로 0.5C, 1C, 2C에서 곡선
전체에 걸쳐 1.3e-5, 2.6e-5, 5.1e-5 V까지의 일치(가장 큰 차이는 처음 몇 초)를, 입자 중심 농도는 반지름 방향 해상도까지만의
일치(n_r 40에서 2–4 mol/m³)를 예상해야 합니다.**

**무엇을 고를지(사후, 위 연구에서).** 입자 표면뿐 아니라 입자 안의 농도가 필요하면 기본값보다 많은 반지름 방향 요소를
주십시오. n_r 80에서 PyBaMM과의 입자 중심 차이는 1C에서 0.59 mol/m³, 2C에서 1.22 mol/m³로 줄었습니다(n_r 40: 2.01과
4.09). 표면 농도는 n_r 40에서 이미 0.06–0.23 mol/m³까지 일치합니다. 2C에서는 연구에서처럼 1 ms에서 1 s까지 점증한 단계와
그 뒤 끝까지 1 s 단계를 쓰십시오. V12의 단계 반분과 함께 가장 큰 전압 차이(처음 몇 초)가 2.46e-5 V로 줄었습니다(2 s
단계: 5.05e-5 V). 기본 n_r 10은 입자 중심이 아니라 전압을 위해 고른 값입니다(V11 r).

**기본 크기**(수준 4, n_r 20, 5 s까지 점증, 반분 없음; 등록 V ≤ 5e-4 V, t_end ≤ 1e-3): t_end 1.3e-5: 충족; V:
**등록 기준 미충족**, 25 s에서 7.0e-4 V, 전해질이 분극하는 동안 5 s 단계의 후진 Euler 오차(10 s에서 5.2e-4 V, 300 s에서
3.8e-5 V, 600 s 뒤 1.2e-5 V 이하).

### 단계 추정(S1–S11)

1 mV 임계값은 참 전압 오차의 한계와 같으며, 아무것도 맞추지 않았습니다. 참 오차는 같은 메시(수준 2, n_r 10)의 같은
경우를 모든 단계를 m = 8, 16, 32개의 하위 단계(첫 단계는 4m개의 점증 단계)로 나누어 R = 2V₃₂ − V₁₆과 비교하며, 그
불확도 |R(8, 16) − R(16, 32)|는 0.2 mV 이하여야 합니다. P1: 참 오차가 1 mV를 넘는 모든 경우는 경고. P2: 0.5 mV 아래
경우가 셋 이상일 때 그중 경고는 하나 이하. P4: 기준 방전, V12 기본 실행, 위의 예에서 경고 없음.

| 경우 | 시각 | 참 오차(mV) | 가장 큰 추정(mV) | 경고 |
|---|---|---|---|---|
| S1 | 1C, [0, 60] s | 5.17 | 4.69 | 예 |
| S2 | 1C, [0, 300] s | 3.41 | 4.05 | 예 |
| S3 | 1C, [0, 600] s | 2.07 | 2.88 | 예 |
| S4 | 1C, 1800 s까지 60 s 단계 | 5.17 | 4.69 | 예 |
| S5 | 1C, 차단까지 20 s 단계 | 3.10 | 2.81 | 예 |
| S6 | 2C, 차단까지 10 s 단계 | 3.66 | 3.36 | 예 |
| S7 | 1C, 1 ms에서 1 s 단계까지 점증, 600 s까지 | 0.21 | 0.12 | 아니요 |
| S8 | 0.5C, 5 s 단계까지 점증, 1800 s까지 | 0.35 | 0.21 | 아니요 |
| S9 | 2C, 2 s 단계까지 점증, 900 s까지 | 0.67 | 0.42 | 아니요 |
| S10 | 휴지, 1e4 s까지 10 단계 | 0 | 0 | 아니요 |
| S11 | 1C, 1800 s까지 5 s 단계 | 1.10 | 0.98 | **아니요: 등록 기준 미충족** |

모든 레퍼런스가 수렴했습니다(불확도 0.0002–0.025 mV). P1: S11은 **등록 기준 미충족**으로, 첫 단계의 오차(1.10 mV)는
한계 위이고 그 추정(0.98 mV)은 임계값 바로 아래입니다; S1–S6은 충족. P2 충족(S7, S8, S10이 0.5 mV 아래, 잘못된 경고
없음; S9는 0.5와 1 mV 사이라 세지 않음), P4 충족(예: 0.41 mV, 경고 없음). 판정한 첫 단계에서 추정은 참 오차의
0.9–1.4배입니다. 이후 판정 단계에서 추정은 국소적이며 앞 단계에서 넘어온 오차보다 훨씬 작습니다. 경고 문구가 이를 밝힙니다.

### 반지름 방향 메시

등록된 규칙: V11 반지름 방향 연구에서 R = V₈₀ + (V₈₀ − V₄₀)/3에 대한 전압 오차가 60, 600, 1800 s에서 1e-4 V 이하인
가장 작은 n_r. 측정한 가장 큰 오차: n_r 5: 2.2e-4, 10: 5.4e-5, 20: 1.3e-5, 40: 3.3e-6, 80: 8.4e-7 V. 따라서
`DEFAULT_RADIAL_ELEMENTS` = 10입니다. 표면 농도는 2차로 수렴하며, 입자 중심 값이 가장 부정확합니다(V3c).

### 결함 주입

모두 시험에서 모듈의 비공개 함수 하나를 바꾸어 넣었습니다.

| 주입 | 등록된 검사 | 잡은 검사 |
|---|---|---|
| (a1) Bruggeman ε^(b−0.5) | V5a, V4, V7a, V12 | V5a, V7a, V12(1.0e-2 V); V4는 실행하지 않음 |
| (a2) ε^b를 σ에도 | V7a, V12 | V7a, V12(6.6e-4 V) |
| (b1) 물질 원천에서 (1 − t₊) → 1 | V4, V12 | V4, V12(7.4e-3 V) |
| (b2) 확산 전위에서 (1 − t₊) → 1 | V6, V12 | V6, V12(7.0e-3 V) |
| (c) η = φ_s − φ_e + U; U_n과 U_p 교환 | V10a, V7, V3 | 부호: V10a, V7, V3; 교환: V10a(V7과 V3은 실행하지 않음) |
| (d1) µm 반지름을 m로 읽음 | V13 경고, V3 | 둘 다(실행이 멈춤) |
| (d2) 반지름 방향 메시에서만 R × 1e6 | V2a, V3c, V12 | V2a, V12(0.60 V); V3c는 실행하지 않음 |
| (e) a = ε_s | V7, V3, V12 | V7, V3, V12(실행이 멈춤) |
| (f) 확산 전위에서 χ → 1 | V6, V12 | V6, V12(6.8e-3 V) |
| (g) r² 가중치 제거 | V2a, V2c, V3 | V2a, V2c, V3(0.055 V) |
| (h) 요소 중점의 j로 입자 유속 | V9 | V9 |
| (i) Jacobian에서 dκ/dc, dχ/dc 제거 | V1a, V1b | V1a; V1b는 실행하지 않음 |
| (j) ∂ ln c/∂x 대신 ∂c/∂x | V6 | V6 |
| (k) 저장 항에서 ε 제거 | V5a, V12 | V5a, V12(5.9e-3 V) |
| (l) 일관된 시작 생략 | V7 | V7 |
| (m) 차단 단계를 다시 풀지 않음, 끝에서 1 s 어긋난 2 s 격자 | V12 t_end | 잡음: 1e-4에 대해 2.9e-4 |

## 한계

- **모형.** 전지 한 겹의 등온 P2D, 전극마다 입자 크기 하나, 상수 D_s와 t₊, 고정된 교환 전류 형태의 대칭 Butler–Volmer,
  주어진 고체 유효 전도도, 이중층·부반응·OCP 이력 없음.
- **운전.** 정전류 I ≥ 0과 휴지; 충전과 전류 이력은 거부합니다.
- 이 시험을 위해 지어낸 집합의 0.5C–2C와 그 λ 배율·전류 0 변형에서만 **검증**했습니다; 발표된 전지 없음.
- **후진 Euler**는 1차입니다: 전류를 켠 뒤 첫 단계들이 오차의 대부분을 지니므로(60 s 첫 단계 뒤 5.2 mV) 점증 시각을
  주십시오. 단계 추정은 판정 단계에서만 1 mV 위를 경고합니다. 방전 끝 근처에서는 OCP 기울기가 커져 그곳 단계도 줄여야
  합니다.
- **입자 중심**은 반지름 방향에서 가장 부정확한 값입니다(n_r 40에서 q R/D의 5.6e-4).
- **실행 초기에는 기본 반지름 방향 메시가 밀리볼트만큼 틀릴 수 있으며, 아무것도 경고하지 않습니다.** 입자의 확산층
  √(D_s t)가 반지름 방향 요소 약 두 개(2R/n_r)보다 얇은 동안 n_r = 10은 그것을 잘 풀지 못합니다. 다른 전지에서 같은
  단계로 n_r 10을 n_r 80과 비교해 잰 값: 1C에서 0.8 s에 1.29 mV, 12.6 s에 0.37 mV, 50 s에 0.11 mV; 음극 D_s = 5e-15 m²/s인
  2C에서 1.6 s에 2.7 mV, 25 s에 1.4 mV, 101 s에 0.5 mV; 양극 D_s = 5e-16 m²/s인 0.2C에서 16 s에 3.3 mV, 63 s에 2.35 mV,
  252 s에 0.85 mV. 이 시험의 매개변수 집합에서는 기본값이 60, 600, 1800 s에서 1e-4 V 안입니다(V11 r: 5.4e-5 V). 그것이
  기본값을 고른 규칙입니다. 처음 몇 초, 작은 D_s, 큰 입자가 중요하면 반지름 방향 요소를 더 주십시오(V12 아래의 권고 참고).
- **같은 입력의 PyBaMM DFN과 비교하면** 0.5C–2C에서 전압은 약 1e-5–5e-5 V까지 일치하고(가장 큰 차이는 처음 몇 초),
  입자 중심 농도는 반지름 방향 해상도까지만 일치합니다(V12 참고).
- 다 비거나 다 찬 입자와 고갈된 전해질은 이유를 밝히며 실행을 멈추고, 잘라 내지 않습니다.
- SI만 받습니다. 그럴듯하지 않은 크기는 거부하지 않고 경고합니다.
