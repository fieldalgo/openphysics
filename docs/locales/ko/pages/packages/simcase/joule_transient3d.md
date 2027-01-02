# 3D 구성 요소의 과도 Joule 가열(`joule.transient3d`)

[English](../../../../../packages/simcase/joule_transient3d.md) | **한국어**

[문서 홈](../../index.md)

처음이라면 [따라 하는 안내](joule3d_tutorial.md)부터 보세요.

`joule.transient3d`는 형식 0.3 문서에서 버전 1 형상 블록의 `3d` 구성 요소 하나에 대해, 직류 전도
−∇·(σ(T)∇V) = 0으로 가열되는 과도 열전도 C ∂T/∂t − ∇·(k∇T) = J·E를 풉니다. 전기 전도도는 온도에 따라 바뀔 수
있고([`joule.temperature2d`](electric_joule.md#재료-영역-온도-의존-joule-가열)의 `linear_resistivity` 모델, 또는 거기처럼 읽는 `"physmat:copper_vs_temperature"` 같은 physmat 표), 구간마다
음함수로 풉니다. galerkin의 [`solve_transient_joule_heat_3d`](../galerkin/transient_joule_heat3d.md)가 구간 끝 온도와
σ가 안정될 때까지 전기 풀이 하나와 열 단계 하나를 Picard 반복으로 되풀이합니다. 형상, 메시 경로, 경계 이름과 전기
키는 [`joule.steady3d`](joule_steady3d.md)의 것이고, study와 열 이력은 `thermal.transient3d`의 것입니다. Studio는
아직 이 종류를 열지 않습니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

```json
{
  "openphysics": "0.3",
  "name": "Insulated temperature-dependent bar",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "m",
    "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 0.05, "zmin": 0, "zmax": 0.2},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "rod", "thickness": 0.2, "material": "rod"}]}]}}},
  "materials": {"rod": {
    "electrical_conductivity": {"model": "linear_resistivity", "reference_conductivity": "10 S/m",
                                "reference_temperature": "300 K",
                                "resistivity_temperature_coefficient": "0.25 1/K",
                                "valid": {"temperature": ["298 K", "320 K"]}},
    "thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1000 J/(m^3 K)"}},
  "physics": {"joule": {
    "type": "joule.transient3d",
    "prescribed_electric_potential": {"z0": "2 V", "z1": "0 V"},
    "initial_temperature": "300 K",
    "electric_potential_window": ["0 s", "1 s"],
    "iteration": {"temperature_tolerance": "1e-10 K"}}},
  "mesh": {"element_size": "0.025 m"},
  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.25, 0.5, 0.75, 1, 1.5, 2]}}
}
```

```python
from simcase import Document, run
result = run(Document.load("heater3d.json"))
result.time, result.temperature          # (S,) s와 (S, N) K
result.inward_current()["z0"]            # (S-1,) A, 구간마다 값 하나, 모델 안쪽이 양
result.totals()["relative_energy_residual"]
result.save("out/")
```

`simcase.solve_joule3d(doc, mesh)`는 정상 종류처럼 `build_joule3d_mesh`의 메시에서 `joule.transient3d` 문서를 풉니다.

## 키

[`joule.steady3d`](joule_steady3d.md#키)의 모든 키, 그리고:

| 키 | 뜻 |
|---|---|
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`: 증가하는 시간 둘 이상 |
| `physics.<name>.initial_temperature` | 첫 study 시간의 균일한 온도 하나, K; 필수 |
| `physics.<name>.electric_potential_window` | `["t_on", "t_off"]`, 둘 다 study 시간. 중점이 창 안에 있는 구간은 `prescribed_electric_potential`을 받고, 그 밖의 구간은 모든 고정 전위 면을 0 V로 둡니다(전류도 Joule 열도 없음). 없으면 모든 구간에서 켜짐. |
| `physics.<name>.iteration` | 필수: `temperature_tolerance`(K, 필수), `relaxation_factor`(1, 완화 없음; 0.01부터 1까지), `relative_tolerance`(1e-10), `iteration_limit`(100; 1부터 1000까지의 정수), `joule.temperature2d`와 같음; Picard만. 범위를 벗어난 값은 검증에서 거부합니다(`E-DOMAIN`): `relaxation_factor is 1.5; joule.transient3d takes a value from 0.01 to 1.` 0 이하나 2 이상인 값에는 모든 `relaxation_factor`가 함께 따르는 더 넓은 규칙이 먼저 답합니다: `relaxation_factor must be > 0 and < 2.` |
| `physics.<name>.accept` | `{"W-TIME-STEP": "이유"}`: [긴 단계](#한계)의 경고를 확인한 것으로 보아 `run --strict`가 통과함. `W-CONTACT-WITHOUT-AREA`도 같음 |
| `materials.<m>.electrical_conductivity` | 상수, 또는 `{"model": "linear_resistivity", "reference_conductivity", "reference_temperature", "resistivity_temperature_coefficient", "valid": {"temperature": [lo, hi]}}`: σ(T) = σ_ref / (1 + α (T − T_ref)) |
| `materials.<m>.volumetric_heat_capacity` | 모든 영역에, J/(m³ K); 필수 |

완전히 단열된 물체도 받습니다(고정 온도나 대류가 필요 없음). `joule.steady3d`의 거부에 더해 이름을 밝혀 거부합니다:
study 시간이 아닌 창 끝, `initial_temperature`와 다른 고정 온도(균일하게 시작함), 모델의 `valid.temperature` 밖의
`initial_temperature`, `volumetric_heat_capacity`가 없는 재료, `iteration.method`, `transient`가 아닌 study, 그리고
겹치는 면에 서로 다른 고정 전위 이름과 열유속·대류 이름(두 필드를 한 메시에서 풀며, 면마다 이름이 하나임). 모델의
검사는 `joule.temperature2d`와 같습니다(범위 밖 기준 온도는 `E-OUTSIDE-VALID`).

검증에서 다음도 거부합니다: `valid.temperature`가 온도 둘이 아닌 모델(`E-VALUE-FORM`). 실행에서 이름을 밝혀
거부합니다: 실행 중 `valid.temperature`를 벗어나는 모델 온도(`materials.<m>.electrical_conductivity.valid.temperature`에서
`E-OUTSIDE-VALID`, 구간과 이른 온도를 밝힘), 그리고 같은 면을 가리키는 이름 둘(`E-CONTRACT`: `pad.z0 and z0 name the
same faces; …: give the fixed potential and the heat condition under one name.`)이나 겹치는 면을 가리키는 이름 둘.

풀기 전에 다음도 거부합니다: study 시간 200개 초과(`study.time`에서 `E-CONTRACT`), 그리고 이력이 구간 × 노드로
2e6개를 넘는 실행(메시 뒤 `study.time`에서 `E-MESH-ESTIMATE`). 이 한계는 이력을 약 0.8e9 B 근처로 두어
`thermal.transient3d`가 허용하는 1.1e9 B 안에 있게 합니다. 노드 11,849개 막대에서 `run`, `summary`, `save`에 걸쳐 새
프로세스로 측정했습니다(Linux x86-64, 2026-11-29, 열 풀이기가 시간 간격을 묶기 전): 기준 308~346 MiB 위로 (구간, 노드)마다 약 410 B이며, 모든 구간의
길이가 같으면 값 1.99e6개에서 최대 1076~1091 MiB입니다. 열 풀이기는 끝자리만 다른 구간 길이를 한 묶음으로 보아
묶음마다 한 번 분해합니다(`thermal.transient3d`와 같음): 온도 의존 전도도로 고르게 나눈 구간 135개(값 1.6e6개)는 최대
964 MiB였습니다(2026-12-04).
온도 의존 전도도가 `iteration.iteration_limit` 안에 수렴하지 않으면
`physics.<name>.iteration.relaxation_factor`에서 거부합니다(`E-LOOP-DIVERGED`): `The temperature-dependent
conductivity did not converge on interval 0 (midpoint 0.125 s) within iteration_limit 100 (…); lower
iteration.relaxation_factor (now 1), for example to 0.5, or shorten the time step.` 가장 작은 완화 계수 0.01에서는
시간 간격을 줄이라는 조언만 합니다. 결과는 돌려주기 전에 검사하며 `study.time`에서 거부합니다: 유한하지 않은
온도(`E-DOMAIN`)나 0 K 이하의 온도(`E-TEMPERATURE-NONPOSITIVE`)는 첫 study 시간과 위치를 밝혀: `The solved
temperature is at or below 0 K at t = … s (… K at (…) m); a temperature at or below 0 K is not physical. Use shorter
intervals between study times, or check the heat flowing out of the body.`; 1e-6을 넘는
`relative_conservation_residual`(`E-CONTRACT`)은 첫 해당 구간을 밝혀: `The heat balance of interval 0 (0 to 1e+13 s)
is off by … of the run's largest heat rate, more than 1e-06: the interval is too long for the solve to keep its
digits. Use shorter intervals.` 자릿수를 모두 잃은 풀이는 이 가운데 하나나, 전도도 모델이면 `E-OUTSIDE-VALID`로
끝나며, 어느 것인지는 CPU의 연산 커널에 따라 다릅니다. 전도도가 상수이면 구간마다 한 번만 풉니다. 실행은 수렴하지 않는 첫 구간에서
끝나므로, 문서가 요구할 수 있는 가장 많은 일은 구간 199개 × 1000회이며 한 회마다 전기 풀이와 열 풀이를 한 번씩 합니다. 4코어 Intel Xeon 2.1 GHz에서
스레드 하나로 측정했습니다(Linux x86-64, 2026-12-01, 열 풀이기가 시간 간격을 묶기 전): 위의 노드 11,849개 막대에서 1000회를 모두 쓴 구간 하나는
936 s(한 회에 0.94 s이므로 구간 199개의 최악은 약 52 h)가 걸렸고 최대 0.32 GiB였습니다; h = 2.5 mm(노드 88,209개)에서
온도에 따른 전도도의 구간 하나는 한 회에 약 89 s, 최대 4.7 GiB였고 전도도가 상수이면 2.8 GiB였습니다. 시간에는 상한이
없습니다: `iteration.iteration_limit`, 연구 시간의 수, `mesh.element_count_limit`이 이를 묶으며, 더 작은 한계나 더 성긴
메시로 줄일 수 있습니다.

## 결과

`summary.json`의 `result_format`은 `joule.transient3d-result-v1`, `field_layout`은
`joule3d-p1-node-tet-regions-history-v1`입니다. 열 이력은 `thermal.transient3d`의 키와 모양을 써서, 읽는 쪽 하나가
두 종류를 모두 다룹니다.

- study 시간마다(S개): `time`, `minimum_temperature`, `maximum_temperature`, `stored_heat`, 그리고
  `minimum_temperature_location` / `maximum_temperature_location`(`{"node", "position", "regions"}`의 목록);
- 구간마다(S − 1개, W, 구간 끝): `generated_heat_rate`, `heat_storage_rate`, `outward_heat_rate`,
  `outward_heat_rate_by_boundary`(`prescribed_temperature`, `inward_heat_flux`, `convection` 이름마다),
  `outward_reaction_heat_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate`,
  `heat_rate_imbalance`, `relative_conservation_residual`([`thermal.transient3d`](thermal_transient3d.md#결과)와
  같은 정의: |imbalance_k|를 실행의 가장 큰 총 열률 D로 나눈 값이며, D는 다섯 항 크기를 절점마다 더한 합의 구간별
  최댓값으로 `largest_gross_heat_rate`(W)로 보고함). 시험한 문서는 창 뒤에 물체가 단열된 구간을 포함해 3.8e-15 이하로 읽히고(CPU 설정 다섯 가지, 2026-11-29),
  받아들인 실행은 모든 구간에서 1e-6 이하로 읽힙니다(넘으면 아래처럼 거부). 물체가 열을 저장하는 시간보다 훨씬 긴
  구간은 자릿수를 잃고, 이 키가 그것을 보여 줍니다. 관찰한 값, 0.2 m 막대의 단열된 구간 하나(Linux x86-64, 2026-12-01):
  OpenBLAS의 SkylakeX 커널로 1e6 s에서 5.9e-10, 1e9 s에서 4.7e-7, 1e11 s에서 1.1e-4, 1e13 s에서 0.02;
  Haswell 커널로 2.5e-10, 4.6e-7, 1.5e-5, 0.015. 긴 구간이 잃는 자릿수는 커널에 따라 다릅니다. 자기 흐름이 작은
  구간은 실행의 가장 큰 흐름에 견주어 재므로, 그 구간의 큰 상대 오차가 작게 읽힐 수 있습니다;
- `insulated`, `prescribed_nodes`, `reaction_sign`, `outward_sign`, `balance_equation`, `stored_heat_definition`,
  `save_fields`.

전기 값은 `balance`에 구간마다 하나씩 있습니다: `electric_on`(1 또는 0), 고정 전위 이름마다 `inward_current`(A,
모델 안쪽이 양), `inward_electric_power`와 `joule_power`(W), `iteration_count`, 그리고 이름이 정확히 둘일 때
`interval_index`(켜진 구간)와 그 구간의 `potential_difference`(V), `resistance`(Ω)(두 전위가 같으면 `resistance` 없음). `totals`에는
`stored_heat_change`, `joule_energy`, `outward_heat`(J, 구간에 걸친 합. `stored_heat_change`는 절대 저장 열의 차가
아니라 dt × `heat_storage_rate`의 합이며, 그 차의 반올림 오차는 작은 Joule 에너지보다 클 수 있음), `energy_imbalance`,
`relative_energy_residual`, 그리고 전체 이력의 온도 극값이 있습니다.

`fields.npz`:

| 배열 | 모양 | 단위 | 위치, 시간 축 |
|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | m, —, — | 메시 |
| `time` | (S,) | s | study 시간 |
| `temperature` | (S, N) | K | 노드, `time` |
| `stored_heat` | (S,) | J | 영역 전체, `time` |
| `generated_heat_rate`, `reaction_heat_rate`, `heat_storage_rate`, `residual_heat_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate` | (S−1, N) | W | 노드, `time[1:]` |
| `electric_potential` | (S−1, N) | V | 노드, `time[1:]` |
| `current_density` | (S−1, T, 3) | A/m² | 사면체 중심, `time[1:]` |
| `electrical_conductivity`, `joule_power_density` | (S−1, T) | S/m, W/m³ | 사면체 중심, `time[1:]` |
| `iteration_count`, `electric_on` | (S−1,) | — | 구간 |
| `electric_prescribed_node_ids`, `prescribed_electric_potential` | (P,) | —, V | 고정 전위 노드(켜진 값) |
| `prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | 고정 온도 노드 |

`simcase export`는 아직 이 배치를 받지 않습니다. `fields.npz`를 읽으십시오.

## 검증

미리 정한 검사 JH7, Linux(2026-11-29)에서 첫 측정:

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| JH7 단열 σ(T) 막대 | 창이 없는 위 문서: 0.05 × 0.05 × 0.2 m, 2 V, σ = 10 S/m / (1 + 0.25 (T − 300 K)), k = 2 W/(m K), C = 1000 J/(m³ K), h = 0.025 m, 2 s 동안 구간 8, 16, 32개를 θ + βθ²/2 = P₀t/(C·Vol)와 비교([기준해](../galerkin/temperature_dependent_heater_3d.md#독립-단열-기준해)) | 구간 32개에서 노드 최대 오차 < 0.02 K; 오차 비마다 > 1.8 | 2.96e-2, 1.51e-2, 7.59e-3 K; 비 1.97, 1.98 |

함께 검사(미리 정한 기준 없음): 막대가 데워지면서 전류가 줄어듦; JH7 실행마다 에너지 잔차 ≤ 1e-9(측정 ≤ 9.6e-16);
창 `["0 s", "1 s"]`에서 구간 여덟 개 가운데 마지막 넷은 전류도 Joule 전력도 없고 단열 막대의 저장 열이 그대로임;
`z0`를 300 K로 고정하고 `z1`에서 대류하는 막대가 에너지 수지를 맞추고 경계별 나가는 비율의 합이 전체와 같음.

측정만: 두 층 막대(10 S/m와 산화물 층, 각 0.1 m, h = 0.025 m, 구간 네 개)는 산화물이 기준 단자 옆에 있으면 전도도
비 1e17까지(1e19는 2026-12-24까지 거부되었고, 이제 1e21도 실행됨), 기준 단자에서 멀면 1e23까지 실행되고 전류가 직렬 공식과 1e-14로 맞습니다. 정상 측정과 검사
범위(1e14까지)는 [`joule.steady3d`](joule_steady3d.md#검증)의 표에 있습니다. 실행될 때 에너지 잔차는 측정한 모든 산화물
전도도(1e-2~1e-20 S/m)에서 ≤ 1.3e-15입니다(Joule 에너지 2e-3~2e-21 J, 저장 열 150 J). galerkin의 수지 검사가 실패하면
[`joule.steady3d`](joule_steady3d.md#검증)처럼 그 갈래의 문구로 거부합니다(`physics.<n>`에서 `E-DOMAIN`). 풀이의 다른
오류도 모두 코드와 경로로 거부합니다: 풀이 안에서 0 K 이하로 떨어지는 온도는 `study.time`에서
(`E-TEMPERATURE-NONPOSITIVE`, `The solved temperature is at or below 0 K by t = 2 s; …`, 풀이가 진행하던 구간의 끝), 그 밖의
오류는 3D 열 종류처럼 `physics.<n>`에서(그 갈래의 문구로 `E-DOMAIN`, 또는 `E-CONTRACT`, `physics.<n>: the
joule.transient3d solve cannot use these inputs (…).`).

### 독립 참조: 같은 메시 위 scikit-fem

`tests/simcase/test_crosscheck_skfem_joule3d_transient.py`는 `simcase.run`으로 실행한 이 종류를 같은
메시 위 scikit-fem과 비교합니다. 검사는 측정 전에 정했습니다. scikit-fem이 전기 연산자와 열
연산자(일관 열용량, 강성, 대류 면 항)를 조립합니다. 시험이 후방 오일러, 구간 중점 기준 창, 그리고
|ΔT| ≤ 1e-12 K, 상대 σ 변화 ≤ 1e-13까지 도는 감쇠 없는 자체 Picard를 실행합니다. 엔진은 문서의
허용 오차(1e-10 K, 1e-10)로 실행합니다. 계수는 문서에서 가져오고 면은 좌표로 찾습니다. 코드 대
코드 검사이며 수렴 근거가 아닙니다.

| 경우 | 비교량(아래 반력 하한 이외에는 상대 허용 오차 1e-9) | 결과 |
|---|---|---|
| XJT1: 0.1 m 카드 2, 상수 σ 100 / 1 S/m, z0 300 K, z1 대류, 창 [0, 0.5] s와 꺼진 구간 둘 | T 이력, 구간별 V와 줄 발열 밀도, 단자 전류, 저장 열, 발생·대류·반력 열전달률 | 통과(반력은 허용치의 0.0074) |
| XJT2: 이 페이지 맨 위의 단열 σ(T) 막대 | 같은 양 | 통과(2.0e-11 이하) |

처음 등록한 XJT1 반력 열전달률 차이(발생 열의 2.7e-10)는 300 K에서 열용량 항 M/dt · T의
차이입니다. 고정 노드에서 이 항의 합은 3.7e8 W이고 줄 발열은 31.75 W로, 카드를 2.2e-5 K만
올립니다. 이 항의 반올림 오차만으로도 발생 열의 약 2.5e-9까지 생길 수 있으므로, 그 비에 둔 1e-9
기준은 이 양 자체의 하한보다 낮았습니다. 그 결과 뒤의 결정으로, 고정 온도 면이 있는 경우의 반력
기준은 구간마다 |ΔR| ≤ max(1e-9 · 최대 발생 열, 10 ε S)입니다. S는 참조 행렬로 계산한, 고정
노드 행에서 잔차 항들의 절댓값 합입니다. XJT1은 이 허용치의 7.4e-3을 씁니다. 옛 비는 계속
보고합니다. 다른 XJT1 값은 1.5e-13 이하입니다. 보고만 하는
값: 가장 큰 상승에 대한 이력 차이(XJT1 2.75e-7, 작은 상승 위의 같은 반올림 오차; XJT2 4.85e-12),
각 도구가 저장한 σ를 자기 끝 온도의 모형과 비교한 값(엔진 2.2e-11, 상대 허용 오차 안;
scikit-fem 8.5e-14), Picard 반복 수(기본 완화 계수 1의 엔진 1에서 9, scikit-fem 2에서 11). 대류가
있는 두 층 σ(T) 경우는 이 종류의 시험에 정의가 있을 때만 하기로 등록했고, 정의가 없어 실행하지
않았습니다.

## 한계

- 균일한 초기 온도 하나, 그리고 모든 고정 온도는 그와 같음.
- 고정 온도도 대류도 없는 따로 떨어진 몸체는 풉니다(`joule.steady3d`는 거절합니다). 그 줄 열은 그 몸체에 남습니다.
  같은 시험 파일이 T0 + σ E² t / C와 상승의 1e-10까지 비교합니다.
- **너무 긴 단계.** 실행이 이웃한 단계에서 시간 오차를 어림해, 온도 폭의 2.5 %를 넘으면 `W-TIME-STEP`으로 경고합니다
  ([방법](thermal_transient2d.md#긴-단계의-시간-오차), [무엇으로 판정했나](thermoelectric3d.md#긴-단계)). 어림은 `electric_potential_window`의
  양 끝에서 새로 시작합니다.
- 전압은 구간마다 일정합니다(중점에서 취함). 전환 시각을 `study.time`에 넣으십시오. 창은 모든 고정 전위를 함께
  켜고 끕니다.
- σ(T)는 `linear_resistivity` 모델만이고, 결합은 Picard입니다(Newton 없음).
- **변이나 점으로만 닿은 도체**가 흘려 보내는 전류는 메시에 따라 다르며, `W-CONTACT-WITHOUT-AREA`가 실행 전체에 한 번
  [알립니다](electric_steady3d.md#변이나-점으로만-닿은-도체). [열](thermal_steady3d.md#모서리나-꼭짓점으로만-닿은-물체)이 그렇게 지나도 알립니다.
- **도체 옆의 절연체:** `joule.steady3d`의 한계가 적용됩니다: 비 1e14까지는 직렬 전류로 실행되는지 검사하며, 두 층
  막대는 그 너머로도 실행됩니다(산화물이 기준 단자 옆이면 1e17까지, 멀면 1e23까지). 실행될 때 에너지 잔차는 반올림
  수준입니다(1e-2~1e-20 S/m에서 ≤ 1.3e-15). 기준 단자는 번호가 가장 작은 고정 전위 노드를 가진 단자이며 사용자가
  고르지 않습니다.
- [`joule.steady3d`](joule_steady3d.md#한계)의 한계가 적용됩니다. Studio는 이 종류를 열지 않고, `simcase export`는
  이 배치를 거부합니다.
