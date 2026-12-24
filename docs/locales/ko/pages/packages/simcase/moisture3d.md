# 3D 구성 요소의 수분과 팽윤 응력(`moisture.transient3d`, `mechanics.hygrothermal3d`)

[English](../../../../../packages/simcase/moisture3d.md) | **한국어**

[문서 홈](../../index.md)

처음이라면 [따라 하는 안내](moisture3d_tutorial.md)부터 보세요.

버전 1 형상 블록의 `3d` 구성 요소 하나를 푸는 두 형식입니다.

- `moisture.transient3d`는 고체가 수분을 흡수하는 과정(Fick 법칙)을 재료 속 상대 습도로 풉니다.
- `mechanics.hygrothermal3d`는 같은 확산을 푼 뒤 연구 시각마다 팽윤 응력을 풉니다. 균일한 온도 변화를 함께 줄 수
  있습니다.

풀이와 식은 [`galerkin.moisture3d`](../galerkin/moisture3d.md)의 것입니다. 금속과 다이는 수분을 흡수하지 않으므로 재료에
`"impermeable": true`를 적습니다. 결합은 한 방향이며 응력은 수분을 옮기지 않습니다.

```json
{
  "openphysics": "0.3",
  "name": "Moulding compound on copper, 85 % relative humidity",
  "geometry": {"version": 1, "components": {"package": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 5, "ymin": 0, "ymax": 5, "zmin": 0, "zmax": 1.5},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
      {"name": "frame", "thickness": 0.5, "material": "copper"},
      {"name": "mould", "thickness": 1, "material": "compound"}]}]}}},
  "materials": {
    "copper": {"impermeable": true, "youngs_modulus": "120 GPa", "poisson_ratio": 0.34},
    "compound": {"diffusion_coefficient": "1e-12 m^2/s", "saturated_moisture_concentration": "4 kg/m^3",
                 "hygroscopic_expansion_coefficient": "2e-4 m^3/kg", "youngs_modulus": "24 GPa", "poisson_ratio": 0.3}},
  "physics": {"moisture": {"type": "mechanics.hygrothermal3d", "initial_relative_humidity": "0 %",
    "prescribed_relative_humidity": {"z1": "85 %"}, "supports": {"z0": "fixed"}}},
  "study": {"type": "transient", "time": {"unit": "h", "values": [0, 24, 96, 168], "maximum_step": "1 h"}},
  "mesh": {"element_size": "0.125 mm"}
}
```

```python
from simcase import Document, run
result = run(Document.load("package.json"))
result.time, result.relative_humidity          # (S,) s, (S, N)
result.moisture_mass                           # (S,) kg
result.displacement, result.stress             # (S, N, 3) m, (S, T, 3, 3) Pa; mechanics.hygrothermal3d only
result.save("out/")                            # summary.json, fields.npz, model.json, log.txt
```

## 키

형상, [메시 경로](thermal_steady3d.md#메시-경로), 경계 이름은 `thermal.steady3d`와 같습니다.

| 키 | 뜻 |
|---|---|
| `materials.<m>.diffusion_coefficient` | D > 0, 예: `"1e-12 m^2/s"`. 또는 재료 축 1, 2, 3을 따른 값 셋, 예: `["8e-12 m^2/s", "8e-12 m^2/s", "1e-12 m^2/s"]` |
| `materials.<m>.saturated_moisture_concentration` | C_sat > 0, 재료가 상대 습도 100 %에서 갖는 농도, 예: `"4 kg/m^3"` |
| `materials.<m>.hygroscopic_expansion_coefficient` | 농도당 팽윤 변형률, 예: `"2e-4 m^3/kg"`. `mechanics.hygrothermal3d` |
| `materials.<m>.impermeable` | 위 세 값 대신 `true`. D나 C_sat에 0은 받지 않습니다 |
| `materials.<m>.youngs_modulus`, `poisson_ratio` 또는 `orthotropic` | `mechanics.hygrothermal3d`. [직교이방성 재료](mechanics_thermoelastic3d.md#직교이방성-재료)와 `material_axes` |
| `physics.<name>.material_axes` | 선택: `{영역: {"axis_1": [x, y, z], "axis_2": [x, y, z]}}`. 확산 계수 셋과 `orthotropic` 기록이 같은 축을 씁니다. 없으면 전체 좌표의 x, y, z(`I-DEFAULT-AXES`) |
| `materials.<m>.linear_expansion_coefficient` | `temperature`를 주면 모든 재료에 필요 |
| `physics.<name>.initial_relative_humidity` | 필수, 균일: `"0 %"`, `"40 %"` 또는 0에서 1 사이의 수 |
| `physics.<name>.prescribed_relative_humidity` | 필수: `{boundary: 습도}`, 첫 연구 시각부터 유지 |
| `physics.<name>.supports` | `mechanics.hygrothermal3d`에 필수: `mechanics.thermoelastic3d`의 [지지](mechanics_thermoelastic3d.md#지지)와 강체 운동 규칙 |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "이유"}`, `mechanics.hygrothermal3d`: [굽힘에 요소가 모자랄 때의 경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고)(`W-P1-LOCKING`과 `W-P2-THIN-PLATE`)를 인정함 |
| `physics.<name>.temperature`, `stress_free_temperature` | 선택, 둘 다 주거나 둘 다 생략: 노출 동안의 균일한 온도 |
| `physics.<name>.stress_free_relative_humidity` | 선택: 팽윤 변형률이 없는 습도. 기본은 마른 상태 |
| `physics.<name>.element_order` | 응력의 `1`(기본) 또는 `2`(10절점 사면체). 확산은 1차 |
| `study.time` | `{"unit", "values", "maximum_step"}`: 저장 시각 2–200개와 가장 긴 시간 간격 |
| `mesh.element_size` | 필수 |

- **시간 간격.** `values`는 저장할 시각입니다. 풀이는 그 사이 구간마다 `maximum_step`(자기 단위를 가진 값) 이하의 같은
  간격으로 나눕니다. 없으면 저장 시각이 그대로 시간 간격이 되며, 경고 `W-STEP-UNBOUNDED`가 가장 짧은 확산
  시간(두께²/D, 두께는 영역을 감싸는 상자의 가장 짧은 변)을 알리고 그 1/200을 권합니다. 확산 시간보다 훨씬 이른 시각에는
  더 짧은 간격이 필요합니다. `maximum_step`이 있으면 풀이 뒤에 확인합니다. 어느 저장 시각까지 흡수한 양의 15 % 이상을
  마지막 간격 하나가 가져왔으면 `W-STEP-UNBOUNDED`가 뜹니다.
- **갑작스런 노출 뒤의 메시.** 노출된 절점은 습도를 단번에 받으므로, 표면의 요소는 물체가 아직 흡수하지 않은 수분을 머금습니다.
  수분이 요소 하나쯤보다 깊이 들어갈 때까지 흡수량과 팽윤, 그 힘과 곡률이 크게 나옵니다. 두께 방향 요소가 4개인 봉지재
  1 mm(D = 1e-12 m²/s)는 첫 한 시간에 실제의 2.1배를 흡수하고, 6시간에는 26 %, 24시간에는 7 % 많습니다. 이때
  `W-EXPOSURE-MESH`가 뜹니다. 해당하는 저장 시각과 어림한 초과를 말하고, 그 첫 시각에 필요한 요소 크기 0.6 √(D t)를
  줍니다. D는 관계된 영역 가운데 가장 작은 값입니다. 세 값인 계수에서는 노출된 면에 수직인 값을 씁니다. 아주 이른 시각에는 그 크기로 풀 수 없을 때가 있으며, 그때는 그 시각의 값을 쓰지
  마십시오. `accept`로 받아들일 수 있습니다.
- **경계.** 습도가 없는 바깥 면은 밀폐입니다(`I-DEFAULT-BOUNDARY`). 이름은 그 면 가운데 투과 영역의 면에만 작용하며, 모든
  면이 불투과이면 거부합니다. 절점을 공유하는 두 이름은 같은 값이어야 합니다.
- **풀이 전에 이름을 들어 거부**하는 것: 수분 물성과 함께 준 `impermeable`, 물성이 빠진 투과 재료, 0–1 밖의 습도, 두 온도
  가운데 하나만 준 경우, 하중과 열 키. 다른 물리 형식은 재료의 수분 키를 거부합니다.

## 결과

형식은 `moisture.transient3d-result-v1`과 `mechanics.hygrothermal3d-result-v1`입니다. `fields.npz`에는 `time`,
`relative_humidity`(S, N), `moisture_mass`(S,), `inward_moisture_mass_rate`(S − 1, N. 저장 구간의 평균)가 있습니다.
`mechanics.hygrothermal3d`는 시각을 첫 축으로 `displacement`, `strain`, `stress`, `von_mises_stress`, `reaction_force`를
더합니다. `element_order` 2에서 고체의 절점 배열은 메시 꼭짓점부터 시작해 모든 10절점 자유도를, 수분 배열은 꼭짓점만
담습니다.

- **농도**는 재료 사이에서 뛰므로 장은 연속인 습도 w를 담습니다. 영역의 C = w C_sat입니다. 요약은
  `maximum_moisture_concentration_by_region`과 `mean_moisture_concentration_by_region`을 줍니다.
- **질량 수지.** 지정 습도가 초기 습도와 다르면 노출은 갑작스럽습니다. 메시는 요소가 작아질수록 사라지는 양
  `exposure_mass`를 곧바로 저장합니다. `moisture_mass_imbalance`는
  `moisture_mass[k] − moisture_mass[0] = exposure_mass + Σ Δt Σ inward_moisture_mass_rate`에서 남는 값입니다.
- `relative_humidity`는 불투과 영역에만 속한 절점에서 0입니다. `minimum_relative_humidity`와
  `maximum_relative_humidity`는 나머지 절점의 값입니다.
- `simcase.solve_moisture3d(document, mesh)`는 `build_thermal3d_mesh`의 메시나 다시 읽은 메시에서 같은 비트로 풉니다.

## 검증

[공개된 문제를 문서로 풀기](verification_documents.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

`tests/simcase/test_moisture3d_documents.py`와 `test_crosscheck_skfem_moisture3d_documents.py`입니다. 기준과 메시는 구현
전에 정했습니다(2026-12-23). 식의 수렴은 [galerkin 문서](../galerkin/moisture3d.md#검증)에 있습니다.

| 경우 | 기준 | 측정 |
|---|---|---|
| 패키지(직교이방성 기판, 봉지재, 구리 다이, 85 °C)와 같은 메시·다시 읽은 메시에서 직접 부른 galerkin, 1차와 10절점 | 비트 동일 | 동일 |
| 양면을 노출한 두 층(1 mm: D 1e-12, C_sat 4. 0.5 mm: 3e-12, 10), 두께 방향 요소 48개, 간격 125 s, 2e4·5e4·2e5 s에서 엄밀 급수와 비교 | w의 L2 오차 ≤ 1 % | 0.23 %, 0.10 %, 0.02 % |
| 같은 문서를 ms, cm²/s, %로 적은 것 | 비트 동일 | 동일 |
| 불투과 기둥이 있는 질량 수지, 기둥의 습도와 팽윤 | ≤ 1e-10, 0 | 1.2e-16, 0 |
| 구리 0.5 mm 위의 포화 봉지재 1 mm, 변 30 mm, 10절점: 곡률 0.79646 1/m | ≤ 1 % | 0.002 % |
| 같은 메시와 간격의 scikit-fem 약형식(수렴의 근거는 아님) | ≤ 1e-9 | 7.2e-16(w), 2.1e-14 |
| 값 셋인 D: 돌린 영역, 전체 좌표축의 영역, 스칼라 영역을 섞은 두 형식과 직접 부른 galerkin(`test_moisture3d_anisotropic_documents.py`) | 비트 동일 | 동일 |
| `maximum_step` 무시, `impermeable` 무시 | 검출 | 급수와 15 % 차이, 기둥의 습도 0.23 |

휘는 판은 가운데 아래에 무른 받침을 둔 1/4 모형이며, 받침의 영향은 오차에 들어 있습니다.

### 풀리지 않은 노출의 경고

풀이 뒤 저장 시각 t마다 세 수를 냅니다. 저장 속도 × l²/D를 사면체(l은 습도 기울기 방향의 길이)에 걸쳐 더해 흡수한 양으로 나눈
값(한도 0.2), 메시가 단번에 머금은 양을 2 √(D t/π) C_sat |Δw| × 노출 면적으로 나눈 값(0.6), 마지막 시간 간격의
몫(0.15)입니다. 한도는 320개 풀이에서 골랐습니다. 그 뒤 기준을 정하고 다른 무작위 문서 460개를 시각 셋씩
판정했습니다(2026-12-24). 판, 두 층, 직육면체, 요소 1–40개, `maximum_step`이 있는 것과 없는 것이며 급수, 고운 1차원 풀이,
판 이론과 견줬습니다. 시험: `tests/simcase/test_moisture3d_resolution.py`.

| 기준 | 측정 |
|---|---|
| 흡수한 양이나 옆면의 힘이 5 % 넘게 틀린데 경고 없음: 2 % 이하, 20 % 넘는 것은 없음 | 878개 중 8개(0.9 %), 가장 큰 것 13.8 %. 8개 중 7개는 두 층의 254개에서 |
| 오차 2 % 아래에서 경고 10 % 이하 | **등록, 미충족**: 250개 중 51개(20.4 %). 1 % 아래는 171개 중 25개 |
| 말한 초과가 실제의 0.5–2배인 것 85 % 이상 | 759개 중 95.1 %. 독립 검토에서 여러 면이 노출된 블록의 초과를 훨씬 작게 말하는 것이 나옴(실제 21 %에 1 %). 모서리를 두 번 센 탓이며, 고친 뒤 새 문서 320개에서 647개 중 96.0 %, 블록만 97.9 % |
| 권한 요소 크기와 간격 100개로 5 % 이하 | 처음에는 **등록, 미충족**: 55개 중 4개(두 층)가 13–47 % 틀림. 크기를 관계된 영역 가운데 확산이 가장 느린 것으로 정한 뒤, 새 문서 60개 중 메시를 만든 50개가 모두 3.5 % 이내 |
| 판의 곡률이 5 % 넘게 틀린데 경고 없음: 5 % 이하 | 97개 중 1개, 14 % 틀림 |
| 배열과 요약이 그대로 | 문서 62개에서 비트 동일 |
| 이 문서의 예시에서 새 경고 없음 | **등록, 미충족**: 0.25 mm 요소로는 24시간의 흡수량이 7 % 많았음. 이제 0.125 mm |
| 늘어난 풀이 시간 5 % 이하 | 1.0–2.5 %(절점 2.7만·6.1만 개, 저장 시각 3–199개). 풀린 시각을 건너뛰기 전에는 저장 시각 60개에서 18 % |

필요 없던 경고 51개 중 35개는 메시와 간격이 모두 거칠고 두 오차가 서로 지운 것입니다. 간격을 300개로 하면 35개 중 34개가 2 % 넘게
틀렸습니다. 판정하지 않은 것: 안에 불투과 부분이 있는 물체, 일부만 노출된 면, 가장 큰 응력.

## 한계

- **두께를 충분히 나누십시오.** 한 면을 노출한 판의 곡률을 1 % 안에서 얻으려면 1차 요소 약 32층이
  필요했습니다([측정](../galerkin/moisture3d.md#한계)). `I-THIN-LAYER`는 두 층 미만일 때만 알립니다.
- 간격이 약 h²/(6 D)(h는 요소 크기)보다 짧으면 갑작스런 노출 옆의 습도가 0–1을 몇 백분의 일 벗어날 수 있고, 푼 그대로
  보고합니다.
- 노출된 면 옆의 **가장 큰 응력**은 사면체마다 값 하나라 60개 풀이에서 최대 24 % 낮게 나왔습니다. 노출 경고는 이것을
  판정하지 않습니다.
- 두 재료 계면의 가장자리에서 응력은 특이합니다. 최댓값은 메시를 세분할수록 커지며 재료의 성질이 아닙니다.
- 상수 물성, 균일한 온도 하나, 습도 이력·표면 전달 계수·증기압·박리·하중 없음.
  `hygroscopic_expansion_coefficient`는 재료마다 수 하나입니다.
- **크기.** 시간 간격은 100,000개까지, 습도 값(시간 간격 × 절점)은 2e7개까지, 응력의 저장 값은 5e7개까지이며
  `E-MESH-COUNT`로 거부합니다. 저장 시각마다 탄성계를 새로 분해하거나 반복 풀이합니다.
- [Studio](studio_3d.md#수분-팽윤-직교이방성-재료)에서 이 형식을 만들고, 고치고, 풀고, 봅니다.
