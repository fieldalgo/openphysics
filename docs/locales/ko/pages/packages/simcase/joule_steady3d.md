# 3D 구성 요소의 정상 Joule 가열(`joule.steady3d`)

[English](../../../../../packages/simcase/joule_steady3d.md) | **한국어**

[문서 홈](../../index.md)

처음이라면 [따라 하는 안내](joule3d_tutorial.md)부터 보세요.

`joule.steady3d`는 형식 0.3 문서에서 버전 1 형상 블록의 `3d` 구성 요소 하나에 대해 정상 직류 전도
−∇·(σ∇V) = 0을 푼 뒤 정상 열전도 −∇·(k∇T) = J·E를 풉니다. 결합은 한 방향입니다. 사면체마다의 Joule 전력 밀도
J·E가 열 풀이를 가열합니다. σ가 상수이면 결합은 한 방향이고, `linear_resistivity` 모델 σ(T)이면 두 풀이를
반복합니다([온도 의존 전도도](#온도-의존-전도도)). 형상, 메시 경로와 경계 이름은
[`thermal.steady3d`](thermal_steady3d.md)의 것이고, 전기 키는
[`joule.steady2d`](electric_joule.md#재료-영역-정상-joule-가열)의 것입니다. 풀이는 같은 메시에서
[`galerkin.solve_steady_electric_3d`](../galerkin/electric_steady3d.md)와 `galerkin.solve_steady_heat_3d`입니다.
Studio의 3D 보기는 형상을 그리고 메시하지만 실행하지는 않습니다. 열 풀이 없이 전도만 푸는 유형은
[`electric.steady3d`](electric_steady3d.md)입니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

```json
{
  "openphysics": "0.3",
  "name": "Copper via through a slab (3D Joule)",
  "materials": {
    "slab": {"electrical_conductivity": "1 S/m", "thermal_conductivity": "1 W/(m K)"},
    "copper": {"electrical_conductivity": "100 S/m", "thermal_conductivity": "100 W/(m K)"}
  },
  "geometry": {"version": 1, "components": {"c": {
    "dimension": "3d", "length_unit": "m",
    "domain": {"xmin": -1, "xmax": 1, "ymin": -1, "ymax": 1, "zmin": 0, "zmax": 1},
    "background": {"material": "slab"},
    "features": [{"name": "via", "type": "cylinder", "cx": 0, "cy": 0, "r": 0.3,
                  "zmin": 0, "zmax": 1, "material": "copper"}]}}},
  "physics": {"joule": {
    "type": "joule.steady3d",
    "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
    "prescribed_temperature": {"z0": "300 K"},
    "convection": {"z1": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}}}},
  "mesh": {"element_size": "0.1 m"}
}
```

```python
from simcase import Document, run
result = run(Document.load("via3d.json"))
result.electric_potential, result.temperature     # 노드마다, V와 K
result.inward_current                             # {"z0": A, "z1": A}, 모델 안쪽이 양
result.balance()["resistance"]                    # 고정 전위 이름이 둘일 때, ohm
result.save("out/")                               # summary.json, fields.npz, model.json, log.txt
```

`simcase.build_joule3d_mesh(document)`는 이 종류가 푸는 메시(`build_thermal3d_mesh`의 메시와 비트 단위로 같음)를
만들고, `simcase.solve_joule3d(doc, mesh)`는 그 메시나 그 메시를 `mesh3d_from_arrays`로 다시 읽은 것에서 풀어
`simcase.run`이 돌려주는 결과를 메시 시간 없이 비트 단위로 같게 돌려줍니다
([이미 있는 메시에서](thermal_steady3d.md#이미-있는-메시에서)).

## 키

| 키 | 뜻 |
|---|---|
| `physics.<name>.prescribed_electric_potential` | `{경계 이름: 전위}`, V. 필수: 하나 이상. |
| `physics.<name>.prescribed_temperature` | `{경계 이름: 온도}`, K |
| `physics.<name>.inward_heat_flux` | `{경계 이름: 열유속}`, W/m², 모델 안쪽이 양 |
| `physics.<name>.convection` | `{경계 이름: {"heat_transfer_coefficient", "ambient_temperature"}}` |
| `materials.<m>.electrical_conductivity` | 재료가 `m`인 모든 영역의 상수 값 하나, S/m, 0보다 큼; 또는 `linear_resistivity` 모델([아래](#온도-의존-전도도)); 또는 physmat σ(T) 표 `"physmat:copper_vs_temperature"`([`joule.temperature2d`](electric_joule.md)처럼 읽음, 1/σ 선형, 외삽 없음) |
| `physics.<name>.initial_temperature` | K, Picard 반복의 시작; 전도도 모델이 있을 때 필수이고 그때만 받음 |
| `physics.<name>.iteration` | `temperature_tolerance`(필수), `relative_tolerance`(1e-10), `iteration_limit`(100), `relaxation_factor`(0.5, (0, 1], Picard만), `method`(기본 `"picard"`, 또는 `"newton"`); 전도도 모델이 있을 때 필수이고 그때만 받음 |
| `physics.<name>.preconditioner` | `"diagonal"` 또는 `"amg"`: 큰 모델을 모양과 상관없이 반복으로 풉니다. [아래](#큰-모델을-반복으로-풀기) |
| `materials.<m>.thermal_conductivity` | 재료가 `m`인 모든 영역의 값, W/(m K) |
| `physics.<name>.accept` | `{코드: 까닭}`: 실행의 `W-SOURCE-RESOLUTION`, `W-CONDUCTIVITY-RESOLUTION`, `W-CONTACT-WITHOUT-AREA`, `W-CURRENT-RESOLUTION`, `W-THERMAL-RUNAWAY` 경고를 확인한 것으로 보아 `run --strict`가 통과함 |
| `mesh.element_size` | 필수, `thermal.steady3d`와 같음 |

경계 이름은 그 경로에서 `thermal.steady3d`가 `prescribed_temperature`에 받는 것입니다. extrude 경로에서는 태그,
meshloom 경로에서는 태그, 이름 붙은 경계 선택, provenance 이름 또는 피처 id, builder 경로에서는 태그, 외부 부분
또는 피처 id입니다. 고정 전위가 없는 외부 면은 전기적으로 절연이고, 열 조건이 없는 외부 면은 단열입니다. 이름을
받지 않은 기본 태그는 `I-DEFAULT-BOUNDARY`로 전기 풀이에 한 번, 열 풀이에 한 번 알립니다. 열 풀이에는 고정
온도나 양의 대류 계수가 있어야 합니다. 메시 진단은 meshloom과 extrude 경로의 `I-THIN-LAYER`를 포함해
[`thermal.steady3d`](thermal_steady3d.md#키)와 같습니다.

말로, 코드와 경로를 붙여 거부합니다.

| 경우 | 코드, 경로 | 문구 |
|---|---|---|
| 내부 면의 고정 전위 | `E-CONTRACT`, `physics.<n>.prescribed_electric_potential.<name>` | `Fixed potential needs an outer face; via.z1 is inside.` |
| 면이 노드를 공유하는 고정 전위 이름 둘(실행할 때 메시에서 검사) | `E-CONTRACT`, 두 번째 이름 | `physics.<n>.prescribed_electric_potential.left: z0 and left share nodes; choose faces that do not touch.` |
| `electrical_conductivity`가 없는 재료 | `E-PROPERTY-MISSING`, `materials.<m>.electrical_conductivity` | `Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes a small positive value).` |
| 고정 전위가 없는 연결된 사면체 묶음(실행할 때) | `E-CONTRACT`, `physics.<n>.prescribed_electric_potential` | `physics.<n>.prescribed_electric_potential: the connected group of regions via has no fixed potential.` |
| 고정 온도도, 계수가 양수인 대류도 없는 따로 떨어진 몸체(메시에서, 어느 풀이보다 먼저) | `E-CONTRACT`, `physics.<n>.prescribed_temperature` | `physics.<n>.prescribed_temperature: b is a separate body with no fixed temperature and no convection, so its temperature is not set; give one of its faces a prescribed_temperature or a convection, or join it by a face to a body that has one.`(열응력 종류와 같은 문구, 여러 몸체는 한 메시지에) |
| `heat_source_density` | `E-CONTRACT`, `physics.<n>.heat_source_density` | Joule 문서는 전류로만 가열됨 |
| 고정 온도가 가진 면(전부든 일부든)의 열유속이나 대류 이름(같은 이름이든 다른 이름이든. 실행 때 메시에서, 한 면의 두 이름보다 먼저 검사) | `E-CONTRACT`, `physics.<n>.<inward_heat_flux 또는 convection>.<name>` | `<path>: domain.z1 names faces that z1 holds at a fixed temperature; a heat flux cannot act on a fully prescribed-temperature face` |

고정 온도가 가진 면의 거부는 그 면 하나를 가진 고정 온도 이름 가운데 문서 순서로 첫 번째를 댑니다.
면 공유 거부는 그보다 먼저 읽힌 이름 가운데 첫 번째를 댑니다. 열유속 이름을 문서 순서로 읽은 다음 대류 이름을 읽으므로, 대류를 먼저 적은 문서도 열유속 이름을 받습니다.

또 거부합니다: 한 면에 `inward_heat_flux`나 `convection` 이름 둘(`E-CONTRACT`, [과도 3D 열](thermal_transient3d.md#키)과 같은 검사, 같은 말), physics 항목의
`electrical_conductivity`나 `thermal_conductivity`, `inward_current_density`와 `inward_current`(아직 받지 않음),
`outward_heat_flux`, `2d` 구성 요소, `{"type": "single"}`이 아닌 study, `results.plots`.

문서의 값을 쓸 수 없는 풀이는 `physics.<n>`에서 거부합니다. galerkin의 문장이 다음을 말하면 그 갈래의 말로
`E-DOMAIN`입니다.
- 값이 유한한 양수여야 함(`the joule.steady3d solve needs a finite positive value here
  (electrical_conductivity['…'] must be a finite positive number); check the material values.`);
- 값이 부동소수점 범위를 넘음(`the joule.steady3d solve goes beyond the floating-point range with these values
  (electric solution or Joule power exceeds floating-point range); check the material and boundary values for
  very large or very small numbers.`);
- 수지를 맞추지 못함(`the joule.steady3d solve does not balance within its tolerance with these values
  (electric solve failed discrete power balance); check the material and boundary values for numbers far apart
  in size.`).

그 밖의 풀이 거부는 `E-CONTRACT`(`physics.<n>: the joule.steady3d solve cannot use these inputs
(<galerkin's sentence>).`)입니다. 이웃한 고정 면 때문에 모든 면의 세 노드가 고정된 열유속·대류
이름(한 칸 길이 막대의 옆면)도 이렇게 거부합니다(`E-CONTRACT`). 그런 면이 일부뿐인 이름(두 고정 면이 만나는
모서리 삼각형)은 풀며, 그 면들은 반력에 들어갑니다.

고정 전위가 모두 같으면 답이 뻔한 올바른 문제입니다: 전류도 Joule 열도 없이 풀고,
`physics.<n>.prescribed_electric_potential`에서 `I-NO-CURRENT`를 알립니다(`Every fixed potential is 1 V: no current flows
and nothing is heated.`). 두 Joule 3D 종류가 똑같이 받으므로 0을 지나는 전압 훑기도 실행됩니다.

## 온도 의존 전도도

재료는 `electrical_conductivity`를 [`joule.temperature2d`](electric_joule.md)의 `linear_resistivity` 모델로 줄 수
있습니다: σ(T) = σ0 / (1 + α (T − T0)), 같은 키와 검사(`reference_resistivity`는 이름으로 거부,
`valid.temperature` 전체에서 양수). 그러면 문서에 `initial_temperature`와 `iteration`(위 키)이 필요하고, 실행은
[`galerkin.solve_steady_temperature_joule_heat_3d`](../galerkin/steady_joule_heat3d.md)로 풉니다: 완화 Picard 반복,
사면체마다 절점 온도 평균에서 σ, 모든 절점에서 |H(T_i) − T_i| ≤ `temperature_tolerance` +
`relative_tolerance` max(|T_i|, |H(T_i)|)이고 가장 큰 σ 상대 변화가 `relative_tolerance` 이하이면 멈춤
(`joule.temperature2d`의 멈춤 시험). 결과는 σ(T_i)에서의 전기 풀이와 열 H(T_i)입니다.
`iteration.method: "newton"`은 같은 방정식을 [Newton 방법](../galerkin/steady_joule_heat3d.md#newton-방법)으로
풉니다(`joule.temperature2d`처럼). 멈춤 시험이 같으므로 한계와 정확도도 같고, 보통 몇 개 상태 만에 끝납니다.
`relaxation_factor`는 받지 않습니다(적으면 이름으로 거부하고, 기본값도 보고하지 않음). Newton summary는
`iterations` 앞에 `"iteration_method": "newton"`을 더하고, 기록은 받아들인 상태마다 하나입니다. Picard summary는
그대로입니다. 전도도가 모두 상수인 문서는 전과 같이 실행되고 결과는 바이트 하나
바뀌지 않습니다(main과 문서 넷에서 측정).

거부(2026-12-07), 전도도 모델이 있을 때:

| 경우 | 코드, 경로 |
|---|---|
| `iteration` 없음 / `initial_temperature` 없음 | `E-KEY-MISSING`, `physics.<n>.iteration` / `physics.<n>.initial_temperature` |
| 상수 전도도뿐인데 `iteration`이나 `initial_temperature` | 그 키에서 `E-CONTRACT` |
| 초기·고정·주변 온도가 모델의 `valid.temperature` 밖 | 그 값에서 `E-OUTSIDE-VALID` |
| 반복 중 시험 온도가 모델 범위 밖 | `E-OUTSIDE-VALID`, `materials.<m>.electrical_conductivity.valid.temperature` (`In Picard iteration 1 the temperature of material cu reached 350 K, outside the conductivity model's valid range [250, 320] K; …`) |
| `iteration.relaxation_factor`가 1보다 큼 | 그 키에서 `E-DOMAIN` |
| `"picard"`나 `"newton"`이 아닌 `iteration.method` | 그 키에서 거부 |
| `method: "newton"`과 함께 적은 `iteration.relaxation_factor` | 그 키에서 `E-CONTRACT` |
| `iteration_limit` 안에 수렴하지 않음 | `joule.temperature2d`처럼 galerkin의 `JouleConvergenceError`(기록 포함) |

고정·주변 온도는 닿는 영역만이 아니라 모든 모델의 범위와 비교합니다(`joule.temperature2d`의 직사각형 하나처럼).

**검증**(2026-12-07 사전 등록, `tests/simcase/test_joule_steady3d_temperature.py`). 재료 하나, 두 전극을 T0 = 기준
온도로 고정하고 나머지 면을 모두 절연하면 Kohlrausch 관계 (k/σ0)(θ + αθ²/2) = φ (V − φ)/2, θ = T − T0가 어떤
모양에서든 모든 점에서 성립합니다. 막대 1 × 1 × 10 mm, k = 400 W/(m K), σ0 = 5.8e7 S/m, α = 0.004 1/K, θ_max = 50 K가
되는 V:

| 관문 | 기준 | 측정 | |
|---|---|---|---|
| G-K1 extrude 경로, h = 1.25, 0.625, 0.3125 mm | 가장 고운 h에서 max \|θ_h − θ_K(φ_h)\| ≤ 1e-3 θ_max, 차수 ≥ 1.8 | 4.1e-5; 차수 1.98, 2.01 | 통과 |
| G-K2 extrude 경로, 전류를 A/L ∫σ(T(φ))dφ와 비교 | ≤ 1e-3, 차수 ≥ 1.8 | 1.2e-4; 차수 2.00, 2.00 | 통과 |
| G-K1 meshloom 경로(상자) | G-K1과 같음 | 8.6e-4; 차수 1.49, 1.91 | **등록 미달(registered, not met): 1.49 < 1.8**(첫 차수; 단언하지 않음) |
| G-K2 meshloom 경로 | G-K2와 같음 | 9.0e-5; 차수 1.32, 1.81 | **등록 미달(registered, not met): 1.32 < 1.8**(첫 차수; 단언하지 않음) |
| G-K3 void 구멍이 있는 4 × 4 × 2 mm 블록, h = 0.5, 0.25 mm | 감소; 0.25 mm에서 ≤ 5e-3 θ_max | 1.6e-2, 6.92e-3 | **등록 미달(registered, not met): 6.92e-3 > 5e-3**(단언하지 않음) |
| G-2D `joule.temperature2d`(10 × 1 mm, 64 × 8)와 비교 | 전류와 θ_max ≤ 2e-3 | 9.4e-5, 3.4e-5 | 통과 |
| G-α0 α = 0을 상수 σ와 비교 | V와 T ≤ 1e-12; 반복 ≤ 2 | 정확히 같음; Picard 반복 2, 처음에는 32(완화 0.5) | 통과, 반복 수는 2026-12-24부터 |
| G-reg 상수 σ 그대로 | 바이트 동일 | 문서 넷 동일; 기존 Joule 시험 통과 | 통과 |

시험은 통과한 관문을 그 기준으로 돌립니다. 실패는 여기 기록하고 시험하지 않습니다. G-α0의 반복 수는 Picard
기준입니다. Picard 반복(`relaxation_factor` 0.5)으로 등록하고 측정했습니다. 처음에는 반복마다 시작의 50 K 결함이 반으로만 줄었습니다.
2026-12-24부터 T와 H(T)에서 전도율이 같으면 완화하지 않으므로, `relaxation_factor`와 관계없이 2회입니다. 전도율이
바뀌는 문서의 결과와 반복은 전과 비트까지 같습니다. 결과 뒤 관찰(관문 아님):
G-K3는 h = 0.125 mm에서 2.9e-3. meshloom 경로의 첫 쌍(1 mm 단면에 h = 1.25 mm)은 점근 전으로 보입니다(추측).

**Newton**(위 Picard 결과를 본 뒤 2026-12-07 사전 등록;
`tests/simcase/test_joule_steady3d_newton.py`와
[엔진 시험](../galerkin/steady_joule_heat3d.md#검증)). Newton은 같은 이산 방정식을 풀므로 정확도는 일치 관문을
통해 Picard 결과를 물려받습니다. 위 판정도 그대로이며, Picard에서 미달인 관문은 Newton에서도 미달입니다.

| 관문 | 기준 | 측정 | |
|---|---|---|---|
| N-P Newton 대 Picard(둘 다 1e-9 K, 1e-12): G-K1 extrude 0.3125 mm, meshloom 0.3125 mm, G-K3 0.25 mm | ≤ 1e-7 K | 3.6e-12, 3.9e-12, 3.4e-12 K(Picard 관측 축약률 0.498, 0.497, 0.496); 36회 대비 4개 상태 | 통과 |
| N-Q 정확한 dσ/dT, G-K1 extrude 가장 고운 것과 G-K3 0.25 mm | 2.2e-13 위 마지막 세 상태의 차수 ≥ 1.8; 마지막 비 ≤ 1e-2 | 결함 0.18, 1.3e-3, 1.3e-7, 1.1e-15와 0.18, 1.3e-3, 1.3e-7, 1.3e-15; 차수 1.84, 1.85 | 통과 |
| N-α0 α = 0 대 상수 σ | ≤ 1e-12; ≤ 2개 상태 | 같음; 2개 상태 | 통과 |

보고 전용(관문 아님): 위 Picard 검증의 해석 관문을 Newton으로 재면 그 수치가 그대로 나옵니다(G-K1 extrude 6.6e-4, 1.7e-4,
4.1e-5; meshloom 9.1e-3, 3.2e-3, 8.6e-4, 차수 1.49, 1.91; G-K2 meshloom 차수 1.32, 1.81; G-K3 1.6e-2, 6.9e-3).
막대 전압 2배·3배의 강한 되먹임(h 0.625 mm, 유효 범위 2000 K까지 넓힘): Newton 5개 상태, Picard 31·32회, 최고
온도 같음(465.3 K, 606.8 K).

## 큰 모델을 반복으로 풀기

자유 전위가 10,000개를 넘는 전기 문제는 galerkin의 [검사를 거친 반복](../galerkin/electric_steady3d.md#반복으로-풀기)으로 풉니다. 반복이
받아들여지지 않거나 그 결과가 전력 균형에서 거부되면 분해합니다. `preconditioner`가 없으면 분해가 더 오래 걸릴 때만 그렇게 하며, 어느 쪽인지는 galerkin이
[메시에서 셉니다](../galerkin/electric_steady3d.md#반복으로-풀기). 얇은 판과 선은 감기거나 접혀도, 그리고 단자가 많은 문제는, 반복보다 빠른 분해로 풉니다. 이때 메모리는 분해의 것입니다. `"diagonal"`이나 `"amg"`를 주면 모양을 보지 않습니다. 열 풀이도
[`thermal.steady3d`](thermal_steady3d.md#큰-모델과-amg-전처리)처럼 이 키를 씁니다. `"amg"`에는 선택
설치인 PyAMG(`galerkin[amg]`)가 있어야 하고, 없으면 메시를 만들기 전에 거부합니다.

두 금속으로 된 10 mm 정육면체를 4코어 Linux x86-64 기계의 스레드 하나로 잰 값입니다. 절점 73,955개는 문서를 파일 저장까지 돌린 시간이고(세 번씩),
더 큰 것은 전기 풀이만의 시간입니다(한 번씩).

| 절점 | 분해 | `"diagonal"` | `"amg"` |
|---|---|---|---|
| 73,955 | 21-23초, 1.1 GiB | 9-11초, 0.35 GiB | 9초, 0.4 GiB |
| 215,475, 전기 풀이 | 119초 | 11초 | 8초 |
| 565,794(두께 0.02 mm의 막), 전기 풀이 | 돌리지 않음 | 163초 | 49초 |

키를 준 문서의 요약은 `solver`에 고른 `requested`와, `electric`과 `heat` 풀이마다 반복에 쓴 `preconditioner`(반복 없이 분해했으면 null),
`iterations`, `factorized`를 적습니다. 전도도 모델이 있으면 마지막 회차의 값입니다. `method: "newton"`은 단계마다 분해하므로 이 키를 받지
않습니다. 그 전기 풀이도 분해합니다. `joule.transient3d`도 받지 않으며, 그 전기 풀이는 구간과 회차마다 키가 없는 문서의 규칙을 따릅니다. 키가 없는
문서에는 `solver`가 없습니다. 전기 문제를 반복으로 풀었으면 `log.txt`에 "electric solve: 1155 iteration(s), preconditioner diagonal"과 같은 줄이 있습니다.

2026-12-31까지 키가 없는 문서는 어느 크기에서나 분해했습니다. 이제 큰 문서의 답은 반올림만큼 다릅니다. 견주어 본 문서 16개의 모든 장에서
가장 큰 값의 2e-12 이하이고, Picard 회차 수는 같습니다.

## 결과

`summary.json`의 `result_format`은 `joule.steady3d-result-v2`(공유 모서리를 나누기 전은 v1, [3D 정상 열](thermal_steady3d.md#고정-온도-이름별-열률)), `field_layout`은 `joule3d-p1-node-tet-regions-v1`이고,
형식 0.3 결과가 공유하는 봉투, `mesh_route`, 영역(재료, 사면체, 부피, `electrical_conductivity`,
`thermal_conductivity`), 재료, 주어진 경계 값, 그리고 값 객체로 된 `balance`를 담습니다. 전도도 모델이 있으면
영역의 `electrical_conductivity`는 레코드(SI)이고, summary에 Picard 반복이나 받아들인 Newton 상태마다 기록 하나인 `iterations`
(`iteration_count`, `temperature_change`, `relative_electrical_conductivity_change`, `minimum_temperature`,
`maximum_temperature`, `joule_power`, `inward_electric_power`)가, `fields.npz`에 σ를 계산한 T_i인
`evaluation_temperature` (N,) K가 더해집니다.

| 키 | 단위 | 뜻 |
|---|---|---|
| `inward_current` | A | 고정 전위 이름마다, 모델 안쪽이 양 |
| `current_imbalance` | A | `inward_current`의 합 |
| `potential_difference`, `resistance` | V, Ω | 고정 전위 이름이 정확히 둘일 때만: 문서 순서로 ΔV = V(첫째) − V(둘째), R = ΔV / `inward_current`(첫째). 두 전위가 같거나(전류가 흐르지 않음) 그 전류가 0이면(열린 회로: 두 이름이 서로 닿지 않는 물체에 있음) R은 없습니다 |
| `inward_electric_power` | W | Σ V_k I_k, 단자가 공급하는 전력 |
| `joule_power` | W | 사면체에 걸친 ∫ J·E dV |
| `electric_power_imbalance` | W | `inward_electric_power` − `joule_power` |
| `generated_heat_rate` | W | 열 풀이가 받은 노드 Joule 하중 |
| `outward_reaction_heat_rate`, `outward_convective_heat_rate`, `applied_heat_rate` | W | 고정 온도로 나감, 대류로 나감, `inward_heat_flux`로 들어옴 |
| `outward_heat_rate`, `heat_rate_imbalance`, `relative_conservation_residual` | W, W, 1 | 반력 + 대류 − 인가; 그것에서 `generated_heat_rate`를 뺀 값; galerkin의 정규화한 수지(큰 메시에서는 1e-10을 넘을 수 있음: [반올림 바닥](../galerkin/thermal3d.md)) |
| `reaction_heat_rate_by_boundary` | W | `prescribed_temperature` 이름마다, [`thermal.steady3d`](thermal_steady3d.md#고정-온도-이름별-열률)와 같음(같은 규칙, 그곳에서 잼) |
| `minimum_temperature`, `maximum_temperature`, `minimum_electric_potential`, `maximum_electric_potential` | K, V | 노드에 걸친 극값 |

`fields.npz`에는 다음이 있습니다.

| 배열 | 모양 | 단위 | 위치 |
|---|---|---|---|
| `node_coordinates` | (N, 3) | m | 노드 |
| `tetrahedra`, `tetrahedron_regions` | (T, 4), (T,) | — | 사면체 |
| `electric_potential` | (N,) | V | 노드 |
| `electric_field`, `current_density` | (T, 3) | V/m, A/m² | 사면체 중심 |
| `electrical_conductivity`, `joule_power_density` | (T,) | S/m, W/m³ | 사면체 중심 |
| `electric_prescribed_node_ids`, `prescribed_electric_potential` | (P,) | —, V | 고정 전위 노드 |
| `temperature` | (N,) | K | 노드 |
| `heat_flux` | (T, 3) | W/m² | 사면체 중심 |
| `generated_heat_rate`, `reaction_heat_rate`, `residual_heat_rate`, `outward_convective_heat_rate` | (N,) | W | 노드 |
| `thermal_prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | 고정 온도 노드 |

`simcase export`는 아직 이 배치를 받지 않습니다(지원하지 않는 배치로 거부). `fields.npz`를 읽으십시오.

## 검증

미리 정한 검사 JH1~JH6(`tests/simcase/test_joule_steady3d.py`), Linux x86-64, 고정한 환경(2026-11-29)에서 잰 값입니다. 측정 열은 관찰값이고 각 검사의 게이트는 기준
열입니다.

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| JH1 비트 동일성 | 위 문서(Joule 문서로 만든 카드 2, builder 경로, 사면체 23,427개)를 `simcase.run`으로, `solve_steady_electric_3d` + `solve_steady_heat_3d` 직접 호출과 비교; `mesh3d_from_arrays`로 다시 읽은 메시에서 `solve_joule3d`도 | V, J·E, T, 단자 전류, 반력 열률의 SHA-256이 같음 | 둘 다 같음 |
| JH2 직렬 세 층 | σ = 1, 0.01, 0.5 S/m, 두께 1, 0.5, 1 mm, `z0`–`z1`에 1 V, extrude 경로, h = 0.8과 0.4 mm | 조각별 선형 전위와 노드 최대 \|V_h − V\| ≤ 1e-10 V; I와 ΔV / Σ d_i/(σ_i A) ≤ 상대 1e-9 | 두 크기 모두 통과 |
| JH3a 하나의 공유 조립 | 카드 2, σ_via = 100, σ_slab = 1 S/m, 1 V를 같은 메시에서 k = σ, ΔT = 1 K인 `thermal.steady3d`와 비교 | 상대 ≤ 1e-10 | V와 T − 300 K: 2.8e-14(1 V에 대해); I와 열률: 0(31.7514735245815 A와 W) |
| JH3b 병렬 공식 | 같은 전류를 ΔV/L (σ_via πr² + σ_slab (A − πr²)) = 31.99 A와 비교 | h = 0.1 m에서 e_I ≤ 1e-2 | 7.5e-3(31.75 A; 다면체 비아; 1 %로 지킴) |
| JH4 전력이 들어가는 막대 | z 방향 0.05 × 0.05 × 0.2 m, 2 V, σ = 10 S/m, k = 2 W/(m K), `z0`는 300 K, `z1`은 h = 20 W/(m² K)로 300 K에 대류([기준해](../galerkin/electrothermomechanical_3d.md#독립-기준해)); h = 0.02, 0.01, 0.005 m | I = 0.25 A와 P = 0.5 W ≤ 상대 1e-9; 가장 큰 상승에 대한 노드 최대 온도 오차가 가장 고운 크기에서 ≤ 2 %, 감소 | I와 P는 세 크기 모두 통과; 2.0e-3, 5.9e-4, 1.8e-4(1 %로 지킴) |
| JH5 전력 수지 | 막대 셋과 카드 2 | Σ V_k I_k, ∫ J·E dV, 발생 열, 나가는 열이 상대 ≤ 1e-9로 일치 | 가장 큰 차이 1.8e-13(가장 고운 막대), 검사하는 한계 안에서 관찰한 값 |
| JH6 거부 | 위의 네 거부와 자체 열원이 있는 Joule 문서 | 문구, 코드, 경로 | 5/5 |

도체 옆의 절연체. 단자마다 그 단자를 기준으로 한 풀이에서 전류를 얻으므로(galerkin, 2026-11-29), 좋은 도체의
전위가 그 자신의 전압 강하를 분해하지 못하는 곳에서도 전류가 정확합니다. 기준 단자는 번호가 가장 작은 고정 전위 노드를
가진 단자이며 사용자가 고르지 않습니다(시험이 노드 번호를 바꾸어 기준 단자가 따라가는지 검사합니다).

시험으로 검사하는 범위, 1e14까지(미리 정함): 아래의 모든 형상에서 전도도 비 1e7, 1e10, 1e14일 때, 막대는 1e5와
1e6에서도, 단자마다 전류가 직렬 공식과 1e-12 안에서 맞고 전기 전력 수지가 1e-10 안에 있습니다. 1e14는 검사한 범위의
끝이지 물리적 한계가 아닙니다.

그 너머의 측정, 관찰한 값(Linux x86-64, 프로세서 설정 둘, 2026-12-24): 세 층(h = 0.8, 0.5, 0.4 mm)과 산화물이 양 끝 가운데 하나에 있는 두 층
막대(10 S/m와 산화물, 각 0.1 m)를 비 1e14부터 1e29까지 열 배씩 모두 풀었습니다. 모두 실행되고, 단자마다 전류가 직렬 공식과 1e-12 안에서
맞습니다. 산화물이 기준 단자에서 먼 막대는 1e100에서도 실행되고, 나머지는 1e60에서, 일부는 1e30에서 거부했습니다. 2026-12-25부터는 0.8 mm 세 층과 다른 막대도 1e60에서 실행됩니다. 2026-12-24까지는 전력 수지가
1e19~1e21부터 거부했습니다. 이제 전력 수지가 거부하는 해를 [전위차로 보정](../galerkin/electric_steady3d.md#단자가-닿지-않는-도체)합니다.

단자가 닿지 않는 도체는 어떤 비에서도 풉니다(1e300까지 검사). 실패한 수지는 `physics.<n>`에서 위의 갈래 문구로 거부합니다(`E-DOMAIN`,
`… does not balance within its tolerance with these values (electric solve failed discrete power balance); …`). 시험은 다음을 검사합니다: 세
층이 가운데 1e-2~1e-10 S/m와 1e-22 S/m에서 전류가 직렬 공식과 1e-12 안에서 맞게 실행됨; 모두 1e-12 S/m인 층(300 K 근처에서 Joule 열 약
4e-14 W)이 실행되고 전력 수지가 JH5 기준 안에 있음(측정 3.3e-15); `joule.transient3d`로 막대가 비 1e21에서 실행됨; 단자가 닿지 않는
1e20 S/m 상자가 두 종류에서 모두 실행되고 전류가 1e12 S/m 상자와 같음(2026-12-25까지는 거부).

## 한계

- 풀이 거부는 galerkin의 문장을 galerkin이 준 그대로 인용합니다. 그 문장은 문서의 경로와 재료 대신 솔버의 인자와
  영역을 댈 수 있습니다(예: 구성 요소 배경의 재료에 대해 `electrical_conductivity['background']`).
- 자유 온도 미지수가 10,000개를 넘는 열 단계는 [3D 정상 열](thermal_steady3d.md#한계)의 반복법으로 풀고,
  그것이 받아들여지지 않으면 직접 풀이로 풉니다. 전기 단계도 같지만 [분해가 더 빠른 몸체](#큰-모델을-반복으로-풀기)는 분해합니다.
- σ(T)는 `linear_resistivity` 모델이나 physmat 표(`"physmat:<record>"`)만, Picard나 Newton으로 받습니다. 열전도도는 상수입니다. meshloom 경로와
  구멍 둘레에서 측정 차수가 등록한 1.8보다 낮습니다(위 검증).
- 단자 전류나 전류 밀도 입력이 없습니다. 고정 전위가 없는 외부 면은 모두 절연입니다. 고정 전위에는 다른 것과
  닿지 않는 면 묶음이 있어야 합니다.
- **거친 메시**는 `W-SOURCE-RESOLUTION`과 `W-CONDUCTIVITY-RESOLUTION`으로 알립니다
  ([언제, 얼마나 잘](electric_joule.md#전류의-열에-견주어-너무-거친-메시)). [전류가 요소에 비해 급하게 꺾이면](electric_steady3d.md#전류에-비해-거친-메시)
  `W-CURRENT-RESOLUTION`으로 알립니다.
- **변이나 점으로만 닿은 도체**는 메시에 따라 달라지는 전류를 흘려 보냅니다. `W-CONTACT-WITHOUT-AREA`가
  [알립니다](electric_steady3d.md#변이나-점으로만-닿은-도체). [열](thermal_steady3d.md#모서리나-꼭짓점으로만-닿은-물체)이 그렇게 지나도 알립니다.
- **정상 상태가 없는 경우**: 열폭주를 넘은 전압에도 거친 메시는 답을 줄 수 있으며, `W-THERMAL-RUNAWAY`가
  [이를 알립니다](electric_joule.md#정상-상태가-없는-경우-열폭주).
- **도체 옆의 절연체**: 전도도 비 1e14까지는 직렬 전류로 실행되는지 검사합니다(위 측정. 세 층과 막대는 형상과 메시에
  따라 1e18~1e23까지 더 실행됨). 그 위에서는 galerkin의 전기 전력 수지를 통과하지 못할 수 있으며 거부합니다(`E-DOMAIN`,
  위 문구). 절연 영역의 전도도는 이웃과 1e14 안으로 두십시오(직렬인 void 영역은 전도 경로를 남기지 않음).
- meshloom과 builder 경로는 `thermal.steady3d`처럼 실험 단계입니다. Studio의 3D 보기는 형상을 그리고
  메시하지만 이 종류를 실행하지는 않고, `simcase export`는 이 배치를 거부합니다.

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.
