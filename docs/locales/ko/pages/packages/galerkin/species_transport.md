# 반응이 있는 희석 화학종의 2D 수송

[English](../../../../../packages/galerkin/species_transport.md) | **한국어**

`galerkin.species_transport`는 2D 삼각형 메시에서 질량작용 반응이 있는 N개 희석 화학종의 수송을 풉니다. 확산(스칼라,
텐서 또는 영역별), 주어진 속도에 의한 이류, Arrhenius 속도 상수를 쓰는 균일 반응과 표면 반응, 물질 전달, 정상 상태와
과도 계산을 다룹니다. 입력은 SI이고, 평면 결과는 깊이 1 m당 값입니다.

```python
from galerkin import species_transport as st
```

## 정식화

각 화학종 `c_i`(mol/m³)는 이류형으로 다음을 따릅니다.

```
∂c_i/∂t + u·∇c_i − ∇·(D_i ∇c_i) = R_i(c, T) + s_i,      R_i = Σ_j ν_ij r_j,
r_j = k_f,j Π_i c_i^a_ij − k_r,j Π_i c_i^b_ij.
```

- **요소:** 모든 미지수는 P1입니다. 부피 항은 변 중점 규칙을 씁니다(2차식까지 정확하므로 질량 행렬은 일관 질량
  행렬입니다). 변에서는 3점 Gauss를 씁니다.
- **차수:** `a_ij`와 `b_ij`의 기본값은 반응물과 생성물의 |ν|입니다. 명시한 차수는 촉매와 생성물을 포함해 계의 어떤
  화학종이든 가리킬 수 있습니다. 정수 차수는 보통의 거듭제곱을 쓰고, 정수가 아닌 차수는 1 이상이어야 하며
  0을 지나며 C¹인 `c|c|^(a−1)`을 씁니다. 1보다 작은 차수는 거부됩니다.
- **속도 상수:** 수, 또는 `ArrheniusRateConstant`: `k = A T^β exp(−E_a/(R T))`, R = `electrochemistry.MOLAR_GAS_CONSTANT`.
  상수의 SI 단위는 부피 반응에서 `(mol/m³)^(1−n)/s`, 표면 반응에서 `(mol/m³)^(1−n) m/s`이며, n은 그 방향 차수의
  합입니다.
- **원소(선택):** 화학종에 원소 조성을 줄 수 있습니다. 그러면 부피든 표면이든 모든 반응이 모든 원소를 보존해야 하며, 그렇지 않은
  반응은 이름으로 거부됩니다. 수지는 원소별로도 주어집니다.
- **경계 조건**, 경계 태그별:
  - `prescribed_concentration`;
  - `inward_species_flux` N (mol/(m² s));
  - `mass_transfer`, `MassTransfer(k_m, c_b)`: 안쪽 플럭스 `k_m (c_b − c)`;
  - `surface_reactions`, 면적당 속도를 갖는 질량작용 레코드;
  - 조건 없음: 확산 플럭스 0(유출 또는 대칭).

  `inward_species_flux`와 `mass_transfer`는 **확산** 플럭스 `n·D∇c`(n은 바깥 법선)이며, 물체 안쪽이 양입니다. 방정식이 이류형이므로,
  전체 플럭스가 `u c_in`인 Danckwerts 입구에는 `k_m = u`, `c_b = c_in`인 `mass_transfer`를 줍니다. 확산 플럭스
  `u (c_in − c)`와 이류 `u c`를 더하면 `u c_in`이 됩니다.
- **속도**(`advection_velocity`): 상수 벡터, 콜백 `(x, y)` 또는 `(x, y, t)`, 절점 `(N, 2)` 배열, 또는 같은 메시의
  `StokesResult`나 `NavierStokesResult`. 흐름 결과의 P2 속도는 적분점에서 P2 기저로 계산합니다.
- **온도:** 스칼라 또는 절점 필드(K)이며, Arrhenius 상수에만 쓰입니다.
- **반응열(단방향):** `reaction_enthalpy` ΔH_j(J/mol)를 주면, 결과는 열 해석기에 넘길 수 있는
  `reaction_heat_source_density = −Σ_j ΔH_j r_j`(W/m³)를 절점에서 담습니다. 온도는 되먹임되지 않습니다. 부피 반응만
  해당합니다. `reaction_enthalpy`를 준 표면 반응은 거부합니다. 그 열은 경계 열유속이 되는데, 해석기가 이를 보고하지 않기
  때문입니다.

### 안정화

`stabilization="supg"`는 유선 상류 Petrov–Galerkin 시험 함수 `τ_K u·∇w`를 더하며, 시간 미분, 이류, 반응, 생성 항에
적용합니다(P1 요소의 확산 항은 0입니다). 요소와 화학종마다:

```
τ_K = (τ_adv^(−2) + σ_K²)^(−1/2),   τ_adv = h_K/(2|u_K|) (coth Pe_K − 1/Pe_K),   Pe_K = |u_K| h_K/(2 D_u),
```

여기서 `u_K`는 무게중심 속도, `h_K = 2|u_K| / Σ_a |u_K·∇λ_a|`는 유선 길이, `D_u = u_Kᵀ D u_K/|u_K|²`, `σ_K = |∂R_i/∂c_i|`는
무게중심 값입니다. τ는 Newton 반복 하나 안에서 고정되므로, 야코비안은 그 τ에 대해 정확합니다. 과도 계산에서는 τ를
한 스텝 동안 그 스텝 시작 상태에서 구한 값으로 고정합니다. 이 선택은 등록 이후에 정했으므로 사후(post hoc)로 보고합니다.
SUPG 시험 함수의 가중 속도 u_K도 함께 고정하여 두 단계와 질량 행렬에 쓰며, 둘 다 스텝 가운데 시각의 속도를 씁니다. 2026-12-23 전에는
각 단계의 시각을 따랐으므로, 시간에 따라 변하는 속도에서 SUPG를 쓴 TR-BDF2가 1차였고 스텝 수지가 약 1e-5~7e-4까지만
닫혔습니다(독립 검토). 가중을 고정하면 수지는 반올림 오차 수준으로 닫힙니다. 스텝 시작 값으로 고정하면 천천히 변하는
속도에서만 2차였습니다. u = (0.6 + 0.5 sin 6t, 0.2 cos 5t)에서 SUPG를 쓰면 차수가 1.33~1.48이었고(두 번째 검토. 여기의
16 × 16 단위 정사각형에서는 0.73~1.6), SUPG 없이는 2.00이었습니다. 스텝 가운데 값으로 하면 같은 사례가 D = 1e-4~1e-2에서
1.97~2.04를 주고(12 × 12 정사각형의 시험에서 1.90과 2.06), 수지는 여전히 약 1e-14까지 닫힙니다. 스텝 가운데 선택은 검토 뒤에
정했습니다(사후).
아무것도 잘라내지 않습니다. 각 결과는 화학종별 최솟값과 0 아래 절점 수를 보고합니다.

### 풀이

- **Newton:** 모든 항의 해석적 야코비안을 쓰는 완전 Newton, 자유 미지수에 대한 `splu`, Armijo 선 탐색입니다. 화학종마다
  자기 잔차 척도 `max(|J| |c| + |G(0)|)`(그 행들에서)를 두며, 반복마다 고정합니다. 모든 화학종의 척도화 잔차가
  1e-10 이하이면 멈추고, 50회 뒤에는 이력과 함께 `SpeciesTransportConvergenceError`를 냅니다. 화학종마다 자기 척도로
  나누므로, 농도 단위를 바꿔도 같은 반복이 나옵니다(배율 1e6에서 3e-16으로 시험). 정상 해석은 각 화학종을 지정값의
  평균, 없으면 bulk 값, 없으면 일정한 플럭스가 닿는 화학종은 확산 수준 q l / D(l은 넓이의 제곱근)에서 시작합니다. 원천이나
  체적 반응으로만 공급되는 화학종은 완전 혼합 수준, 곧 다른 화학종을 시작값에 둔 R_i + s_i = 0의 양의 근에서 시작합니다
  (콜백 원천은 t = 0의 평균으로). 그 밖에는 0에서 시작합니다. 0에서는 2차 소비의 야코비안이 특이합니다. 원천이 있는
  2A → 0과 A → B, 2B → 0은 "the line search found no decrease"로 거부되었고(독립 검토, 2026-12-23), 이제 셀 32개에서
  SciPy `solve_bvp`와 2e-4 안에서 맞습니다.
- **0 아래의 근:** 비선형 정상 문제에는 근이 여럿 있을 수 있습니다. 찾은 근에서 어떤 화학종의 최솟값이 그 화학종의 가장
  큰 |c|의 −`NEGATIVE_CONCENTRATION_TOLERANCE`(1e-3)보다 낮으면, 균일한 상태에서 Newton을 다시 시작합니다. 그 상태는
  체적 반응이 시작값에서 닫힌 완전 혼합 회분 반응기로 도달하는 조성입니다(SciPy의 BDF로 1e6 s까지, 평균 온도에서).
  가장 음인 화학종이 자기 크기에 비해 더 작은 쪽의 근을 돌려줍니다. A + B → 2B(k = 50, D = 1, 유입 A = 1, B = 0.01,
  1 m 막대)에서 처음 근의 B는 −0.014에서 0.014 사이였고, 재시작은 0.01에서 1.007까지의 B를 주며 셀 32개에서 SciPy
  `solve_bvp`와 7e-4 안에서 맞습니다(독립 검토, 2026-12-23). 재시작은 경험적 방법이며 근이 유일함을 증명하지 않습니다.
- **TR-BDF2**(γ = 2 − √2): t + γh까지 사다리꼴 단계, 이어서 t + h까지 BDF2. L-안정이고 2차입니다.
  - `time_stepping="fixed"`는 `time`을 그대로 밟습니다.
  - `"adaptive"`(기본값)는 세 단계 시각에서 우변의 2차 보간으로 스텝 오차를 추정하고 `(M + βJ)⁻¹`로 거른 뒤,
    `concentration_tolerance`(기본 1e-12 mol/m³)와 `relative_tolerance`(기본 1e-6) × 최대 |c|로 가중한 RMS 노름으로
    잽니다. 노름이 1 이하이면 스텝을 받아들이고, 다음 스텝은 `h · min(5, max(0.2, 0.9 err^(−1/3)))`이며, Newton이
    실패하면 반으로 줄이고, 모든 출력 시각을 정확히 지납니다. 어떤 스텝도 `time_step_limit`(s)보다 길지 않으며, 기본값은
    스텝이 놓인 출력 구간의 `MAX_STEP_SHARE`(1/8, 호출할 때 읽음)입니다. 이 한도 전에는 제어기가 초기 상태의 작은
    오차에서 출력 [0, 10]에 걸쳐 스텝을 5.1 s까지 키웠고, 5 ≤ t ≤ 6 s의 균일 원천 1이 아무것도 더하지 않았습니다
    (독립 검토, 2026-12-23). 이제는 1.0000024를 더합니다.
  - `"fixed"`에서는 `time_step_limit`이 각 구간을 `time_step_limit` 이하의 같은 스텝으로 나눕니다.
  - `breakpoint_times`(s): 어떤 스텝도 이 시각을 넘지 않습니다. 계산 안의 각 시각에서 스텝이 정확히 끝나고, 그곳에서
    시작하거나 끝나는 스텝은 스텝의 1e-9만큼 안쪽에서 자료를 계산합니다(그곳에서 바뀌는 하중의 한쪽 극한). 위 펄스에
    [5, 6]을 주면 적응이든 고정이든 1e-12까지 1을 더합니다.
  - **여전히 놓칠 수 있는 것:** 중단점이 아닌 곳에서 스텝 안에서 바뀌는 하중은 스텝의 세 단계 시각에서만 보이므로, 그
    스텝보다 짧은 펄스는 놓치거나 통째로 셀 수 있습니다(`time_step_limit=2`에서 위 펄스는 0을 더합니다). 바뀌는 시각을
    `breakpoint_times`로 주십시오.
- **수지**(`balance`), 화학종별, 깊이 1 m당 mol/s(정상) 또는 깊이 1 m당 mol(스텝별, 그리고 계산 전체 합):
  - 태그별 `diffusive_inflow`: 지정 절점에서는 잔차에서, 다른 곳에서는 조건에서 읽습니다;
  - 태그별 `advective_inflow` `−∫ c u·n ds`와 `divergence_term` `∫ c ∇·u_h dA`;
  - `production`, `source`, `accumulation`;
  - `closure`: 보고한 항의 합, 즉 확산 유입 − 조립된 이류 `∫ (u·∇c) w dA` + 생성 + 원천 − 축적. 풀이와 표를 함께
    잽니다;
  - `integration_by_parts_defect`: 경계 형식에서 조립된 이류를 뺀 값. 정확히 솔레노이드가 아닌 속도와 적분 때문에
    0이 아니며, 한계가 없습니다.

  원소 조성이 있으면 같은 표가 원소별로도 주어집니다(`balance["element X"]`).

## API

```
solve_species_transport(mesh, *, species, reactions=(), advection_velocity=None, temperature=None,
    prescribed_concentration=None, inward_species_flux=None, mass_transfer=None, surface_reactions=None,
    species_source_density=None, initial_concentration=None, time=None, time_stepping="adaptive",
    relative_tolerance=None, concentration_tolerance=None, stabilization="none", time_step_limit=None,
    breakpoint_times=None)
```

- 레코드: `DilutedSpecies(name, diffusion_coefficient, elements=None)`, `MassActionReaction(stoichiometry,
  forward_rate_constant, reverse_rate_constant=None, forward_orders=None, reverse_orders=None,
  reaction_enthalpy=None)`, `ArrheniusRateConstant(pre_exponential_factor, activation_energy,
  temperature_exponent=0)`, `MassTransfer(mass_transfer_coefficient, bulk_concentration)`. 모든 레코드는 만들 때 문자열을
  거부하고, 다른 잘못된 값은 해석기가 이름으로 거부합니다.
- 경계 입력은 `{tag: {species: value}}`, `surface_reactions`는 `{tag: [MassActionReaction]}`,
  `species_source_density`는 `{species: value 또는 callback(points, time)}`입니다.
- `time=None`이면 `SpeciesTransportResult`: `concentration`, `reaction_rate`(반응 × 절점),
  `reaction_heat_source_density`, `balance`, `minimum_concentration`, `negative_node_count`,
  `maximum_cell_peclet_number`, `iteration_count`, `relative_residual`.
- `time` 수열을 주면 `TransientSpeciesTransportResult`: `time`, `states`(출력 시각마다 정상형 결과 하나), `step_sizes`,
  `accepted_steps`, `rejected_steps`, 계산 전체의 `balance`.
- `InflowWithoutInletValueWarning`(`UserWarning`)은 유입 값이 없는 유입 경계를 알립니다. 한계 절을 보십시오.
- **아무것도 정하지 않는 정상 수준은 거부합니다.** 정상 해석 전에 `undetermined_levels`가 빠져나갈 곳이 없는 화학종과,
  어떤 경계도 붙잡지 않는 보존 조합을 찾습니다. 지정 농도, k_m > 0인 물질 전달, 그것을 소비하는 반응이 모두 없으면
  빠져나갈 곳이 없는 화학종입니다(A만 지정한 A → B의 B). 그 화학종에 대해 차수 0인 소비는 빠져나갈 곳이 아닙니다. 수준과
상관없이 고정된 속도로 진행하므로, 원천이나 플럭스와 균형을 이루면 모든 수준이 근입니다(유입 플럭스 1과 k = 1인 0차
A → ∅에서 해석은 시작값을 돌려주었고, 격자 셋에서 최솟값이 0.84에서 0.88이었습니다. 독립 검토, 2026-12-23). 보존 조합은 모든 반응이 바꾸지 않고, 그 화학종 중 어느 것도
  경계가 붙잡지 않는 조합입니다(닫힌 A ⇌ B의 A + B). 이류 유출은 수준을 붙잡지 않습니다. 조건이 없는 곳의 확산 플럭스가
  0이면, 들어오는 유체가 모르는 수준을 함께 가져오므로 어떤 속도에서도 상수가 동차 문제를 풉니다(독립 재검토). 어느 쪽이든 화학종 이름을 대는 `ValueError`입니다. 해석 뒤에는
  수지 closure가 가장 큰 수지 항의 `STEADY_CLOSURE_LIMIT`(1e-2. 수렴한 closure는 잔차 행의 합이며, 절점 405개 띠에서 1.2e-6)를 넘는 화학종을 거부합니다
  (`SpeciesTransportConvergenceError`). 비교 기준은 모든 화학종 중 가장 큰 생성·원천·확산 유입이되(수준이 표류하면 함께 커지는 이류 항은
  빼고), 자료의 D c보다 작지 않습니다. 이
  검사 전에는 이런 해석이 약 1e14 mol/m^3에서 수렴했다고 보고했습니다(독립 검토, 2026-12-23). 과도 해석은 영향을 받지
  않습니다. 초기 상태가 수준을 정하기 때문입니다.
- **변을 공유하는 태그.** 같은 격자 변에 놓인 두 태그(변과 그 위에 놓인 선택)가 한 화학종에 둘 다 조건을 주거나, 둘 다 표면
  반응을 가질 수 없습니다(`ValueError`). 이류 유입과 유입 경고는 경계 변마다 한 번만 셉니다. 조건이 있는 태그가 먼저 변을
  차지하고, 그다음 나머지가 변이 적은 것부터 차지합니다. 자기 변이 남지 않은 태그는 `advective_inflow`에 나오지 않습니다.
- **농도를 붙잡은 경계에는 다른 조건을 줄 수 없습니다.** 지정 농도는 그 절점을 붙잡으므로, 그 변에 놓인 같은 화학종의
  `inward_species_flux`나 `mass_transfer`, 또는 그 화학종을 바꾸는 표면 반응은 무시됩니다. 같은 태그를 포함해 어느 것이든
  두 태그, 화학종, 두 조건을 대는 `ValueError`입니다(전에는 지정한 변에 준 플럭스 5가 장을 비트 하나 바꾸지 않았습니다.
  독립 검토, 2026-12-23). 그곳의 표면 반응이 다른 화학종만 바꾸면 받아들입니다.
- `species_transport_residual(mesh, *, concentration, ...)`은 주어진 상태의 정상 잔차, 야코비안, 자유 미지수를 돌려줍니다.
  점검과 해의 다듬기에 씁니다.

## 검증

사례, 기준해, 한계는 코드보다 먼저 등록했고, 판정 전에 두 번 수정했습니다. 명시 차수와 수지 항 분리(수정 1), 그리고
양방향으로 세분하는 띠 메시(수정 2)입니다. 닫힌 형태는 [`refsol.reacting_species`](../galerkin-refsol/reacting_species.md)에
있으며, 각각 그곳에서 독립적인 SciPy 해와 비교했습니다. 시험은 `tests/galerkin/test_species_transport_*.py`와
`tests/galerkin/test_crosscheck_skfem_species_transport.py`이며, V4는 slow로 표시되어 있습니다. V6, V7의 시간 계열, V8은 한 코어에서
몇 분에서 몇 시간이 걸리므로, 필수 CI 밖에서 `studies/species_transport_long_cases.py`로 사람이 돌려 판정하며, 아래 행은 거기서 잰
값입니다. 시험에는 각각 짧은 경우를 하나씩 회귀 점검으로 남기고 slow로 표시합니다. V6은 600 × 12 셀(1.55%, 등록 기준 3%), V8은
nx = 64에서 4분의 1 바퀴(L2 0.0355 ≤ 0.05, 최솟값 ≥ 정점의 −1%), V7 시간 차수는 nx = 16에서 T/256 대비(2.03과 2.08, 등록 범위
안)입니다. 이 한계는 회귀용이며 판정 기준이 아닙니다. 판정은 연구 실행이 정합니다.

아래 결과는 2026-12-22에 이 페이지를 추가하는 코드로, Linux x86-64, CPython 3.13, `OPENBLAS_CORETYPE=Haswell`에서
측정했습니다. 같은 시험이 `SkylakeX`에서도 통과합니다. 차수는 마지막 두 쌍의 수준에서 오차 비의 log2이며, 수준마다
h가 반으로 줄어듭니다.

| Id | 사례 | 기준 | 측정 |
|---|---|---|---|
| V1 | Danckwerts 반응기, 1차, Da = 1, Pe = 1과 10; 띠 메시 (32, 2)에서 (256, 16)까지 | L2 차수 [1.85, 2.15], H1 차수 [0.9, 1.1]; 가장 고운 L2 ≤ 1e-3; 출구 비 ≤ 1e-3 | L2 차수 1.99, 2.00(Pe 1)과 1.98, 1.99(Pe 10); H1 ≈ 1.00; 가장 고운 L2 5.2e-7과 1.6e-6: 충족 |
| V2 | Thiele 유효 인자, 평판과 원판, φ = 0.5, 2, 5 | 평판 ≤ 1e-4, 차수 [1.8, 2.2]; 원판 ≤ 2e-3, 차수 [1.7, 2.3] | 평판 가장 고운 값 2.9e-7, 2.9e-6, 1.6e-5, 차수 2.00; 원판 5.7e-6, 6.2e-5, 2.5e-4, 차수 ≈ 2.0: 충족 |
| V3 | 평판 안의 직렬 A → B → C와 가역 A ⇌ B | L2 차수 [1.85, 2.15]; 가장 고운 L2 ≤ 1e-3 | 차수 2.00; 가장 고운 B 3.8e-6: 충족 |
| V4 | Fisher–KPP 전선, D = 1e-4 m²/s, k = 1 1/s | 20–40 s 최소제곱 속도가 세 항 기준해의 값과 2√(Dk)의 1.5% 이내; 최솟값 ≥ −1e-6 | 0.0194704 대 0.0196569 m/s, 0.93%; 최솟값 0: 충족 |
| V5 | Robertson 반응, 완전 혼합, Radau와 비교 | A, C ≤ 1e-4, B ≤ 1e-3; 퍼짐 ≤ 1e-12; ≤ 2000 스텝; 원소 수지 ≤ 1e-12 | 6.9e-5, 6.9e-5, 2.0e-5; 9.3e-15; 653 수락, 2 기각; 1.1e-13: 충족 |
| V6 | Taylor–Aris 분산, Pe = 20, 1600 × 16 셀 | D_eff 3% 이내 | studies에서 잰 값: 2.879e-6 대 2.905e-6 m²/s, 0.89%: 충족 |
| V7 | 제조해, 세 화학종, 이방성·영역별 D, 솔레노이드가 아닌 속도, Arrhenius 속도의 A + B ⇌ C, 모든 경계 유형 | L2 차수 [1.85, 2.15], H1 [0.9, 1.1], SUPG 있음과 없음; 시간 차수 [1.85, 2.15] | A, B, C 모두 2.000과 1.000, 둘 다: 충족; 시간, studies에서 잰 값: 오차 0.393, 0.0967, 0.0240, 0.00595(Δt = T/8~T/64, T/1024 대비), 차수 2.012와 2.011: 충족(88분) |
| V8 | 회전 Gauss, 한 바퀴, SUPG | nx = 128에서 L2 ≤ 0.10; 64, 128, 256에서 차수 ≥ 1.4; 최솟값 ≥ 정점의 −1% | studies에서 잰 값: L2 0.0883, 0.0152, 0.00268, 차수 2.50; 최솟값 −0.32%(nx = 64): 충족(85분). SUPG 없음(보고만): nx = 128에서 L2 3.6e-3, 최솟값 −2.8e-7, 셀 Péclet 최대 244 |
| V8b | 유출 경계층, 셀 Péclet 10, 정사각 셀 50 × 1 띠 | SUPG: 절점 값이 [0, 1]에서 1e-3 이내, 절점 오차 ≤ 1e-2; Galerkin: 0 아래 절점이 예상 관찰 | SUPG: 최솟값 −0.1375, 최대 절점 오차 0.1925: **등록, 미충족**; Galerkin 최솟값 −1.392: 예상대로 관찰 |
| V9 | scikit-fem, 같은 이산화, A + B ⇌ C, 물질 전달과 표면 반응, SUPG 있음과 없음 | max \|Δc\|/max\|c\| ≤ 1e-9 | 9.6e-16과 3.6e-12: 충족 |
| V10 | 수지 | closure ≤ 가장 큰 항의 1e-10; 원소 ≤ 1e-12; 열 적분 ≤ 1e-12 | 최대 5.3e-13; 1.1e-13; 같음: 충족 |
| V11 | 중심 차분과 비교한 야코비안; Newton 반복 수 | ≤ 1e-6; ≤ 8회 | 1.9e-8과 1.7e-8; V1–V3, V7, V10에서 ≤ 8: 충족 |
| V12 | 이름으로 거부 | 모두 거부 | 충족 |

V8b 원인: SUPG의 절점 정확성은 1D 성질입니다. 삼각형으로 나눈 띠에서는 경계층의 이산 해가 띠를 가로질러 균일하지
않습니다. x = 0.98에서 아래 절점은 −0.1375, 위 절점은 +0.1925이며, 정확해는 2e-9입니다. 가로로 요소 넷이면 절점은
−0.1707과 +0.1664입니다. 계산의 τ는 등록한 식과 같은 9.0e-3이며, 같은 τ로 1D 선형 요소 선을 풀면 절점 값이 1.8e-16까지 정확합니다
(`species_transport_long_cases.py v8b-1d`). 따라서 매개변수는 절점 정확한 값이고, 한계를 넘는 것은 2D 효과입니다. 오차는 유출 경계 바로
앞 절점 열의 유출 경계층에 있으며, 띠의 두 가장자리에서 부호가 반대입니다. 다음 조치: 횡방향이나 요소 대각선을 고려하는 τ를
2단계 사례로 등록하며, 이 한계는 바꾸지 않습니다.

수정 2는 등록했던 V1 점검, 즉 프로파일이 띠를 가로질러 1e-12까지 균일하다는 점검을 철회했습니다. 삼각형으로 나눈 띠에서
그 퍼짐은 결함이 아니라 이산화 효과입니다. 측정한 퍼짐(가장 고운 수준에서 max c 대비)은 정보로 보고합니다. 3.5e-6(Pe 1)과
1.8e-5(Pe 10)이며, h가 반으로 줄 때마다 약 3배 줄어듭니다. 원래의 ny = 2 메시로 한 계산도 정보로 남깁니다. L2 차수는
1.95, 1.83, 1.56(Pe 1)과 1.89, 1.67, 1.34(Pe 10)였고, 요소 종횡비를 고정하면 1.99에서 2.00입니다.

주입은 각각 한 번 실행했고, 모두 지정한 점검을 실패시켰습니다. I1(반응 부호, V2 평판 η 오차 1.27), I2(빠뜨린 야코비안
교차 항, V11 1.0), I3(SUPG에서 τ = 0: V8b 최솟값이 −0.1375에서 Galerkin 값 −1.392로 떨어짐; V8b는 주입 없이도
한계를 넘음), I4(Arrhenius 지수 부호, V7 차수), I5(오차 추정 × 0.01, V5 오차 1.4e-3), I6(물질 전달 부호, V1 차수), I7(수지에서
뺀 표면 반응, V10 closure 2.1e-2), I8(1만큼 틀린 화학량론 계수, 원소 점검이 거부), I9(기본 차수의 Robertson, V5 100% 차이).
I7의 첫 실행은 통과했습니다. 당시 `closure`는 잔차 행의 합이어서 표에서 빠진 항을 보지 못했습니다. 판정 실행 전에 등록대로
보고한 항의 합으로 바꿨으며, 이 변경은 사후이므로 여기 보고합니다.

## 한계

- **희석 화학종만:** 이동(migration)은 없고(`electrochemistry`를 쓰십시오), Maxwell–Stefan과 다공성 지연도 없습니다.
- **이류형:** 유입 경계에는 농도나 Danckwerts 물질 전달 조건을 주십시오. 유입 경계의 자연 조건(확산 플럭스 0)이나
  플럭스 조건은 이 형식에서 강제적(coercive)이지 않아 Newton이 멈출 수 있습니다. `solve_species_transport`는 풀기 전에
  `InflowWithoutInletValueWarning`으로 경고하며, 속도가 들어오는(u·n < 0) 태그 경계와 그곳에 지정 농도도 물질 전달도 없는
  화학종을 이름으로 댑니다.
- **SUPG:** 유출 경계층의 절점 정확성은 1D에서만 성립합니다. SUPG를 켜도 유출 경계층에는 음의 농도가 남을 수 있습니다.
  V8b에서 최솟값은 최댓값의 −14%입니다. 경계층을 격자로 풀거나 `minimum_concentration`과 `negative_node_count`를
  확인하십시오. SUPG 없이 셀 Péclet이 1을 넘으면 해가 진동하며, 이때 해석은 가장 큰 셀 Péclet 수를 대며
  `CellPecletWarning`으로 경고합니다.
- **소비를 잘라내지 않습니다:** 0차 소비(반응물의 정방향 차수 0)는 농도와 상관없이 전체 속도로 진행하므로, 농도가 0보다
  훨씬 아래로 내려갈 수 있습니다(검토 사례에서 c = −49 mol/m^3). 0에서 멈추게 하는 것은 없습니다. 바닥날 수 있는 반응물에는
  차수 1 이상을 주고 `minimum_concentration`을 확인하십시오.
- **0 아래의 속도:** 거듭제곱 `c^a`는 홀함수로 이어 `c |c|^(a-1)`로 계산하므로(홀수 정수 차수는 이미 `c^a`), 음의 농도를
  더 소비하지 않습니다. `c^2`로는 닫힌 상자에서 c = −0.1로 시작한 2A → 0이 t = 1에 −0.083이 아니라 −0.125로
  떨어졌습니다(독립 검토, 2026-12-23). 결과의 농도가 가장 큰 |c|의 −`NEGATIVE_CONCENTRATION_TOLERANCE`(1e-3)보다 아래로
  내려가면, 화학종과 최솟값(과도 해석은 모든 출력 상태에 걸친 값)을 대며 `NegativeConcentrationWarning`으로 경고합니다.
  잘라내는 것은 없습니다.
- **값의 부호는 검사하지 않습니다:** 음의 지정·bulk·초기 농도를 받아들입니다(제작해와 편차 변수를 위해).
- **차수:** `forward_orders`(와 `reverse_orders`)는 그 방향의 기본 차수를 모두 대신합니다. 매핑이 이름을 대지 않은 화학종은
  반응물이라도 차수 0입니다.
- **초기 상태:** 과도 해석에서 `initial_concentration`이 빠뜨린 화학종은 0에서 시작하며, 해석은 그 이름을 대며
  `MissingInitialConcentrationWarning`으로 경고합니다.
- **반응은 모든 영역에서 일어납니다.** 영역별 반응이나 속도는 없습니다.
- **열:** 단방향뿐입니다. 1단계에는 양방향 열 결합이나 열폭주가 없습니다.
- **P1, 평면 2D만;** 축대칭 형식은 없습니다.
