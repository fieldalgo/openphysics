# 3D 양해법 동역학 (`mechanics.explicit_dynamics3d`)

[English](../../../../../packages/simcase/mechanics_explicit3d.md) | **한국어**

[문서 홈](../../index.md)

이 형식은 초탄성 `3d` 구성 요소의 운동을 [`galerkin.explicit_dynamics3d`](../galerkin/explicit_dynamics3d.md)의
양해법 중앙 차분으로 시간에 따라 적분합니다. 충돌, 응력파, 낙하, 빠른 과도 현상이 대상입니다. 강체 평면과 구가
Coulomb 마찰을 가지고 물체에 닿을 수 있고, 움직일 수도 있습니다. 이 kind는 엔진의 공개 함수와 클래스만 부릅니다.

```python
from simcase import Document, run
from simcase.mechanics_explicit3d import explicit_dynamics3d_cost

impact = Document.load("examples/simcase/explicit_bar_impact.json")
print(explicit_dynamics3d_cost(impact)["words"])   # 풀기 전의 안정 시간 간격, 걸음 수, 작업량
result = run(impact)
result.solved.linear_momentum[-1]                  # kg m/s: 반발
result.summary()["energy"]                         # 가장 큰 에너지 수지 오차와 그 비
result.save("out/impact")                          # summary.json, fields.npz, history.csv, model.json, log.txt
```

제공되는 예제:
- [`explicit_bar_impact.json`](../../../../../../examples/simcase/explicit_bar_impact.json): 1 m/s로 강체벽에 던진
  1000 × 50 × 50 mm 자유 강철 막대, 25 mm 메시. 에너지 수지 오차가 충돌 에너지의 2.0e-2라서
  `W-EXPLICIT-ENERGY-BALANCE`가 붙습니다. [한계](#한계)를 보세요.
- [`explicit_sphere_indentation.json`](../../../../../../examples/simcase/explicit_sphere_indentation.json): 바닥이
  고정된 고무 블록에 강체 구를 2.5 mm 누름. μ = 0.3, 감쇠 있음.

## 기하와 재료

기하는 `3d` 구성 요소 하나인 version 1 블록입니다. 다른 3D 역학 kind의 경로로 메시를 만듭니다. `layers` 특징
하나면 extrude 경로, 그 밖에는 meshloom 경로입니다. 그 경로의 경계 이름, 태그, 선택을 씁니다. 요소는 선형
사면체이고 `element_order`는 거부합니다.

재료마다 `youngs_modulus`, `poisson_ratio`, `mass_density`를 줍니다.
- 0.45를 넘는 푸아송 비는 메시 전에 `materials.<m>.poisson_ratio`에서 거부합니다. ν가 0.5에 가까워지면 선형
  사면체가 부피로 잠기기 때문입니다. −1 이하도 거부합니다.
- E와 ρ는 양수입니다.

## 물리 키

- `model`: [`mechanics.hyperelasticity3d`](mechanics_hyperelasticity3d.md)와 같습니다. 없으면 Neo-Hookean입니다.
- **운동:**
  - `supports: {boundary: "fixed" | "roller"}`: 실행 내내 0으로 붙잡습니다;
  - `prescribed_displacement`와 `prescribed_velocity`: `{boundary: {"x"?, "y"?, "z"?: 값 또는 구동}}`. 성분 하나는
    둘 중 하나만 받습니다. 두 이름이 만나는 곳에서는 값이 같아야 합니다.
- **구동:** 상수, `{"waveform": "sine", "amplitude", "frequency", "phase"}`,
  `{"waveform": "table", "time", "values"}`(점 사이는 선형, 양 끝 밖은 그대로 유지)입니다.
  [`em.transient_eddy2d`](em_transient_eddy2d.md)와 같습니다.
- **초기 상태:** `initial_displacement`와 `initial_velocity`, `{region: vector}`.
  - 문서에 없는 영역은 0에서 시작합니다.
  - 두 영역이 함께 쓰는 절점은 값이 하나이므로, 맞닿은 영역은 같은 값으로 시작해야 합니다.
- **하중:** `traction: {boundary: load}`와 `body_force_density: load`. 하중은 벡터이거나
  `{"value": vector, "factor": drive}`이고, 구동은 무차원입니다. 하중은 기준 형상 위의 고정 하중입니다.
- `mass_proportional_damping_coefficient`(1/s).
- **`contact: {name: {...}}`:**
  - `boundary`;
  - `rigid_plane: {point, normal}`(법선은 물체 쪽을 향함)과 `rigid_sphere: {center, radius}`(물체가 그 밖에 머묾) 중
    하나;
  - `friction_coefficient`(기본값 0);
  - `displacement`: 면을 움직임. 벡터나 하중 형식의 객체.

  여러 항목이 같은 경계를 가리킬 수 있습니다.
- `contact_penalty_factor` κ(기본값 1). [κ 고르고 확인하기](../galerkin/explicit_dynamics3d.md#정식화)를 보세요.
- `time_step`(고정 간격; 없으면 자동)과 `safety_factor`(기본값 0.9).
- `maximum_element_steps`(기본값 1e10).
- `accept`.

스터디는 `{"type": "transient", "time": ...}`, 곧 출력 시각입니다. 중력은 `body_force_density`, 곧 단위 부피당
ρ g로 줍니다. `gravitational_acceleration`, `gauge_pressure`(추종 하중), 점 하중은 이름으로 거부합니다.

## 실행 전의 비용

양해법 실행은 안정 시간 간격이 허락하는 만큼 걸음을 밟습니다. 고운 메시와 긴 종료 시각은 곱해지므로, 이 kind는
메시 뒤, 풀기 전에 비용을 추정합니다.
- **안정 시간 간격.** dt_est는 기준 상태에서 엔진 페이지의 요소 한계입니다.
  - ω_e² = (4/ρ_e) λ_max((I⊗G_e^½) C_e (I⊗G_e^½)). C_e는 F = I에서 재료의 접선입니다;
  - 여기에 접촉 항 κ ω_0² p_max를 더합니다. p_max는 한 절점에 걸린 접촉면의 최대 개수입니다;
  - 그러면 dt_est = 2/√(max_e ω_e² + κ ω_0² p_max)입니다.

  모든 관문 문서에서 이 값은 엔진의 첫 추정과 1.3e-15 이내로 같습니다.
- **걸음.** 자동 간격은 0.9 dt_est 이하이면서 중앙값 출력 간격을 나누어떨어지게 하는 가장 큰 간격입니다. 걸음
  수는 출력 간격을 그 간격으로 나눈 값이고, 작업량은 걸음 수 곱하기 사면체 수입니다.

`study.time`의 `I-EXPLICIT-COST`가 주는 것:
- 이 숫자들;
- 요소-걸음당 1.4e-6 s로 계산한 대략의 시간. 엔진 페이지의 기계에서 스레드 하나, Neo-Hookean으로 잰 값입니다
  (자기 기계의 속도로 환산하세요; Mooney–Rivlin과 Ogden은 더 오래 걸립니다).

`explicit_dynamics3d_cost(document)`는 풀지 않고 같은 값을 줍니다.

| 넘는 값 | 결과 |
|---|---|
| 1e9 요소-걸음(대략 23분) | `W-EXPLICIT-COST` |
| `maximum_element_steps`(기본값 1e10, 대략 4시간) | 풀기 전에 `E-EXPLICIT-COST`; 메시지에 그 키와 실행을 허락할 값이 나옴 |
| 고정 `time_step`이 추정을 넘음 | `physics.<e>.time_step`에서 `E-DOMAIN` |
| 저장할 출력 값 50,000,000개(출력 수 × 절점 수 × 12) | `E-MESH-COUNT` |

추정은 기준 상태에서 합니다. `initial_displacement`가 있으면 메시지가 그렇다고 적고, 엔진은 시작 상태에서 다시
추정합니다.

## 실행 뒤

- **`W-EXPLICIT-ENERGY-BALANCE`**(`physics.<e>`): 가장 큰 |`energy_balance_error`|가 에너지 척도의 1e-3을 넘음. 척도는 출력에
  걸친 K + W + E_c + |W_ext| + |W_s|의 최댓값입니다. 엔진 페이지가 매끄러운 사례에 쓰는 수준에 접촉 항을 더한
  것입니다.
  접촉 실행에서 이 경고가 나오면 `safety_factor`를 0.5로 낮추세요. 에너지는 면 절점이 접촉에 드나드는 곳에서
  생기고, 간격에 따라 가파르게 커집니다. 25 mm 메시의 막대 예제는 κ = 1에서 충돌 에너지의 6.4e-2에서 8.9e-4로
  줄어듭니다.
- **`W-PENETRATION`**(`physics.<e>.contact`): 가장 큰 침투가 접촉면의 가장 짧은 변의 5 %를 넘음. 벌칙 접촉력은
  침투를 접촉을 일으키는 운동으로 나눈 만큼 낮게 나옵니다. `contact_penalty_factor`를 두 배로 하고 비교하세요.

둘 다 `accept`로 인정할 수 있습니다.

멈춘 실행은 `physics.<e>`에서 `E-SOLVE-STOPPED`를 내고, 결과는 돌려주지 않습니다. 뒤집힌 요소, 나중 추정을
넘는 고정 간격, 구의 중심에 닿은 절점에서 멈춥니다. 메시지에는 도달한 시각, 마지막 출력, 요소가 나옵니다. 그 밖의
엔진 거부는 엔진의 말을 그대로 둔 `E-VALUE`가 됩니다.

## 결과

`ExplicitDynamics3DRunResult`는 `solved`에 엔진의 결과를, 메시와 kind의 `cost`를 담습니다.
- **`fields.npz`:** `displacement`, `velocity`, `reaction_force`, 접촉이 있으면 `contact_force`. 각각
  (S, N, 3)이고 `time`, `interpolated`, 메시가 함께 있습니다.
- **`history.csv`:** 출력마다 한 행에 다음을 적습니다.
  - 에너지 장부의 모든 항(K, W, W_ext, D, E_c, D_f, W_s)과 `energy_balance_error`;
  - 전체 접촉력, `minimum_gap`, 선운동량;
  - 안정 간격과 사용한 간격, `interpolated`.
- **요약:**
  - 비용과 `step_count`, `rollback_count`, 엔진의 첫 추정;
  - 에너지 확인;
  - 마지막 에너지와 운동량;
  - 가장 큰 변위와 속도;
  - 접촉이 있으면 전체 접촉력의 최댓값, 가장 작은 틈, 침투 비.

**접촉력은 충격량으로 읽으세요.** 비정렬 면에서는 접촉 절점이 벌칙 진동수로 붙었다 떨어졌다 합니다. 그래서
출력에서 뽑은 접촉력, 그 평균, 그 중앙값은 접촉력이 아닙니다. 막대 예제에서 뽑은 최댓값은 ρcVA의 2.3배입니다.
물체 운동량의 변화, 곧 충격량을 쓰세요.

## 검증

`tests/simcase/test_mechanics_explicit3d.py`에 구현 전에 등록한 검사(2026-12-22, 수정 하나)가 있습니다. Linux
x86-64, Python 3.12, BLAS 스레드 하나, 2026-12-22에 쟀습니다. 모든 검사가 `OPENBLAS_CORETYPE` SkylakeX와
Haswell에서 통과합니다. 숫자는 SkylakeX의 것이고, 다른 곳에는 빗금 뒤에 Haswell의 것을 적었습니다. 충돌의 접촉
떨림이 반올림을 따르기 때문입니다.

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| G1 | 테스트가 문서의 메시에서 직접 부른 `solve_explicit_dynamics_3d`와 비교: (a) 사인 표면력의 자유 막대; (b) 사인 표면력과 표로 크기를 바꾸는 무게가 있는, 지지된 감쇠 Mooney–Rivlin 블록; (c) 떨어진 두 Ogden 블록. 하나는 움직이는 μ = 0.3 평면과 한 면의 구로 던지고, 하나는 속도 표로 밂; (d) 고르지 않은 출력의 고정 간격 | 모든 결과 배열의 SHA-256과 걸음 수가 같음 | 넷 모두 같음 |
| G2 | mm/m, mm/s / m/s, ms/s, kPa/Pa, GPa/Pa, g/cm³ / kg/m³, kHz/Hz | 결과와 요약이 바이트까지 같음 | 일곱 모두 같음 |
| G3 | kind의 안정 간격과 엔진의 첫 추정; 걸음 수 | ≤ 1e-10; 균일 소변형 실행에서 예측과 같음; 구간/간격 아래로 내려가지 않음 | ≤ 1.3e-15; 같음(G1(a), G4: 1800 대 1800); 모든 실행에서 만족 |
| G3 | 비용 진단, 한계와 그 키, 추정의 1.0001배와 0.9999배 고정 간격 | 적은 대로 엔진 호출 전에 거부하거나 실행 | 적은 대로 |
| G4 | 1 m/s로 강체벽에 던진 1000 × 50 × 50 mm 자유 강철 막대, 12.5 mm 메시(사면체 13,704개) | 접촉 시간 2 L/c의 1.5 % 이내; 반발 1 % 이내; 접촉 충격량이 ρcVA의 1 % 이내 | +0.00 % / +0.50 %(출력 간격 0.5 %); 0.9952 / 0.9993; **등록했으나 미충족**: −1.68 % / −1.96 %(아래) |
| G5 | 경고 | 비가 1e-3을 넘을 때만 `W-EXPLICIT-ENERGY-BALANCE`; κ = 0.05의 무른 블록에 `W-PENETRATION`, G4에는 없음 | G1(a) 1.1e-9 / 9.2e-10(없음), G4 0.110 / 0.144(나옴), 변형 1.4e-8의 파동 0.94(나옴); 침투 0.19(나옴), 변의 4.0e-4 / 6.6e-4(없음) |
| G6 | 엔진 호출 없이 코드와 경로로 하는 모든 거부; 엔진 `ValueError`; 요소를 뒤집는 충돌 | 모두 | 24개 모두와 두 경우 |

**G4의 충격량, 등록했으나 미충족.** 수정 1은 접촉 전 마지막 출력과 접촉 뒤 첫 출력 사이의 운동량 변화를 접촉
충격량으로 삼고, 그 두 출력 사이의 시간으로 나눴습니다. 그 시간은 접촉보다 출력 간격 두 개만큼 길 수 있고, 여기서는
2 L/c의 1 %입니다. 그래서 접촉 시간과 반발은 기준 안인데, 이 값은 1 % 기준에 −1.68 %(Haswell에서 −1.96 %)입니다.
이 값은 힘이 아니라 운동량 장부를 확인합니다. 사후로, 같은 충격량을 잰 접촉 시간으로 나누면 −0.69 %, Haswell에서
−0.99 %이고, 테스트는 이 값을 1 %에 대해 단언합니다. Haswell 값은 그 기준의 경계에 있습니다.

**비정렬 면의 에너지 수지.** 이 문서 메시에서 κ = 1일 때 충돌의 에너지 수지 오차는 에너지 척도의 0.11(Haswell에서 0.14)입니다.
엔진의 정렬 K1 막대에서는 1.8e-3–4.7e-3입니다. 접촉 중에 커지고, 떨어진 뒤에는 그대로이며, κ에 따라 꾸준히
줄지 않습니다. 엔진 페이지는 이를 면 절점이 붙었다 떨어지는 일로 봅니다(K1-e). 운동은 맞습니다. 접촉 시간과
반발이 기준 안입니다. 경고는 오차가 얼마나 큰지 알려 줄 뿐, kind의 결함이 아닙니다.

**G5, 엔진이 없앨 수 없는 두 원인.**
- 변형이 약 1e-6보다 작으면, 엔진 페이지가 적은 대로 변형 에너지의 반올림이 수지를 지배합니다. 자유 막대에 200 Pa
  표면력을 주면 0.94입니다.
- 사후로, 간격이 따라가지 못하는 표면력(ω dt_est = 1.2)은 0.13입니다. 출력에 걸친 그 일과 에너지는 엔진이 무엇을
  하든 서로 어긋납니다.

**사후 변경.**
- 요소를 뒤집는 충돌은 30 m/s, 곧 약 0.95 c_d에서 합니다. 등록한 엔진 페이지 C8의 0.3 c_d는 벌칙 접촉을 거친 이
  블록의 요소를 뒤집지 않습니다.
- 예측한 간격이 엔진의 첫 간격인지 보는 검사를 더했습니다. 등록한 검사는 K12(아래)를 잡지 못합니다. 중앙값 간격에
  맞추지 않은 간격도 걸음 수가 같기 때문입니다.

주입한 결함은 각각 등록한 검사로 실행했습니다.
- **잡힘:**
  - K1, 평면의 점을 길이 단위에서 바꾸지 않음: G2(mm/m);
  - K2, 표의 ms 시각을 s로 읽음: G2(ms/s);
  - K3, 초기 속도를 영역 순서로 적용: G1(c). 그 영역은 문서 순서가 아닙니다;
  - K4, 추정에서 접촉 항을 뺌: G3;
  - K5, 4/ρ를 1/ρ로 씀: G3;
  - K6, 속도 지정의 x와 y를 바꿈: G1(c);
  - K7, 에너지 수준 ×1e3: G5;
  - K8, 침투를 max(`minimum_gap`)로 잼: G5;
  - K9, ν > 0.45 거부를 없앰: G6(엔진이 거부하지만 메시 뒤);
  - K10, 접촉의 마찰을 버림: G1(c);
  - K11, 한 경계의 두 접촉을 하나로 합침: G1(c)과 G3;
  - K13, 감쇠를 넘기지 않음: G1(b).
- **못 잡음, 등록했으나 미충족:** K12, 중앙값 간격을 나누지 않고 0.9 dt_est를 간격으로 씀. 걸음 수가 같아서 G3가
  보지 못합니다. 사후 간격 검사가 잡습니다.

## 한계

- **엔진의 한계:** 선형 사면체, 고정 하중, 질량 비례 감쇠만, 정해진 강체 평면과 구와의 접촉만(물체끼리의 접촉
  없음). [엔진 페이지](../galerkin/explicit_dynamics3d.md#한계)를 보세요.
- **추정은 기준 상태에서 합니다.** 초기 변위가 있거나 물체가 변형하면 엔진의 추정이 움직입니다. 그러면 걸음 수가
  예측보다 많아집니다(간격은 늘지 않습니다).
- **접촉 항목별 접촉력**은 주지 않습니다. 엔진은 모든 쌍에 걸친 절점 합을 돌려줍니다.
- **Studio:** headless만. Studio는 코드가 붙은 headless 거부로 이 형식을 거부합니다.
- 이 문서들에 대한 **스터디 루프 없음**.
