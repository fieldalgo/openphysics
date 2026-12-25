# 3D 구성 요소의 유도 가열(`em.induction_heating3d`)

[English](../../../../../packages/simcase/em_induction_heating3d.md) | **한국어**

[문서 홈](../../index.md)

`em.induction_heating3d`는 다발(stranded) 솔레노이드 코일이 `3d` 구성 요소 하나에 유도하는 와전류로 그 구성 요소를
가열합니다. 메시 하나에서 두 문제를 한 방향으로 풉니다.

1. 주파수 하나에서 [`galerkin.eddy_current3d.solve_eddy_current_3d`](../galerkin/eddy_current_3d.md)의 시간 조화
   와전류(최저차 Nédélec 사면체);
2. 사면체마다의 시간 평균 유도 손실을 열원으로 하는 정상 열,
   [`galerkin.induction_heating3d.solve_steady_induction_heat_3d`](../galerkin/induction_heating_3d.md).

형상, 메시 경로와 경계 이름은 [`thermal.steady3d`](thermal_steady3d.md)의 것입니다. Studio의
[3D 모델](studio_3d.md#전자기와-음향-종류)도 이 종류를 만들어 실행합니다.

```json
{
  "openphysics": "0.3",
  "name": "Copper rod heated inside a long solenoid",
  "geometry": {"version": 1, "components": {"coax": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": -4, "xmax": 4, "ymin": -4, "ymax": 4, "zmin": 0, "zmax": 0.5},
    "background": {"material": null},
    "features": [
      {"id": "shell", "name": "shell", "type": "cylinder", "cx": 0, "cy": 0, "r": 3, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "winding", "name": "winding", "type": "cylinder", "cx": 0, "cy": 0, "r": 2, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "gap", "name": "gap", "type": "cylinder", "cx": 0, "cy": 0, "r": 1.5, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "rod", "name": "rod", "type": "cylinder", "cx": 0, "cy": 0, "r": 1, "zmin": 0, "zmax": 0.5,
       "material": "copper", "element_size": "0.25 mm"}]}}},
  "materials": {"copper": {"electrical_conductivity": "5.8e7 S/m", "thermal_conductivity": "50 W/(m K)"},
                "air": {"thermal_conductivity": "0.5 W/(m K)"}},
  "physics": {"heat": {"type": "em.induction_heating3d", "frequency": "17469.2 Hz",
    "coils": {"solenoid": {"type": "solenoid", "center": ["0 mm", "0 mm"], "inner_radius": "1.5 mm",
                           "outer_radius": "2 mm", "zmin": "0 mm", "zmax": "0.5 mm", "turns": 1, "current": "10 A"}},
    "prescribed_temperature": {"shell.side": "300 K"}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

`examples/simcase/induction_rod_in_solenoid.json`입니다: 긴 솔레노이드의 권선 안에 놓인 반지름 1 mm 구리 막대(0.5 mm
높이에 1회, 10 A: 미터당 2000회, H0 = 2 × 10⁴ A/m). 이 주파수에서 표피 깊이는 반지름의 절반인 0.5 mm입니다.

```python
from simcase import Document, run
result = run(Document.load("induction_rod_in_solenoid.json"))
result.temperature           # (N,) K
result.loss_density          # (T,) W/m^3, 도체 밖은 0
result.induced_power         # W
result.magnetic_flux_density()   # (T, 3) 코일 전류에서의 복소 T, exp(-i omega t)
result.coil_resistance_inductance()   # 코일 쌍마다 (R, L)
```

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.electrical_conductivity` | S/m, ≥ 0; 없으면 0 S/m(부도체). 상수만. |
| `materials.<m>.relative_permeability` | 실수, > 0; 없으면 1 |
| `materials.<m>.thermal_conductivity` | W/(m K), 메시가 쓰는 모든 재료에 필수; 상수만 |
| `physics.<name>.frequency` | Hz, > 0, 필수 |
| `physics.<name>.accept` | `{"W-SKIN-DEPTH": "이유"}`: [표피 깊이에 비해 큰 셀](../galerkin/wave_cells.md#표피-깊이)의 경고를 인정함. [손실을 크게 만드는 셀](../galerkin/wave_cells.md#thin-sheets)의 `W-CONDUCTOR-LOSS-MESH`도 같음. 표피 깊이 규칙이 경고하는 도체에서는 그 경고를 받아들였더라도 손실을 따로 판정하지 않습니다 |
| `physics.<name>.coils` | 필수, 코일 1–8개 `{name: coil}`([코일](#코일)) |
| `physics.<name>.flux_walls` | 선택: n × A = 0인 경계 이름 목록; 다른 모든 바깥 면은 자연 조건(n × H = 0) |
| `physics.<name>.prescribed_temperature`, `inward_heat_flux`, `convection` | [`thermal.steady3d`](thermal_steady3d.md)와 같음; 지정 온도나 양의 대류가 적어도 하나 |
| `mesh.element_size` | 필수; 형상 요소의 `element_size`가 그 영역을 세분합니다(도체의 크기는 표피 깊이를 풀어야 함) |

이름으로 거부: `heat_source_density`(열원은 유도 손실), `element_order`(선형 사면체만), `initial_temperature`와
`iteration`(상수 전도도의 한 방향), 물리 항목에 둔 전도도·투자율·열전도도, `outward_heat_flux`(`E-KEY-UNKNOWN`).
메시 전에 값으로 거부: `frequency` ≤ 0; 코일이 없거나 8개 초과; 음수 전도도; 0 이하이거나 복소수인 투자율; 온도 의존
전도도; 전도도가 0보다 큰 재료가 없음(`materials`에서 `E-CONTRACT`); 지정 온도도 양의 대류도 없음
(`E-KEY-MISSING`); 아래 코일 값.

`simcase.solve_induction_heating3d(document, mesh)`는 `build_thermal3d_mesh`의 메시(또는 `mesh3d_from_arrays`로 읽어
들인 그 메시)에서 풀고, `run`의 결과를 메시 시간 없이 비트까지 같게 줍니다.

## 코일

```json
"coils": {"<name>": {"type": "solenoid", "center": [x, y], "inner_radius": b, "outer_radius": c,
                     "zmin": z0, "zmax": z1, "turns": N, "current": I}}
```

솔레노이드는 (x, y)를 지나는 z축 평행 축 둘레의 고리 b ≤ r ≤ c에 z0부터 z1까지 고르게 감은 `turns`회 권선입니다.
`current`는 실수 전류 진폭(A, 최댓값)이고 모든 코일은 같은 위상입니다. 암페어당 전류 밀도는 다음 장의
`galerkin.magnetostatics3d.curl_current_density`입니다.

```text
T = z_hat (N / (z1 - z0)) tau(r) chi(z),   r < b에서 tau = 1, b <= r <= c에서 (c - r)/(c - b), r > c에서 0,
                                            z0 <= z <= z1에서 chi = 1, 그 밖은 0
```

그 회전은 고리 안에서 N I / (z1 − z0) / (c − b) A/m²의 방위각 전류입니다. T를 메시 변에 보간하므로 전류 밀도는
메시에서 발산이 0입니다. 코일마다 와전류 풀이의 포트 하나(DC 저항 0인 다발 코일)이고, 손실은 주어진 전류의 장의
손실입니다. 권선 자신의 저항 손실은 열원이 아닙니다.

권선은 부도체 안에 있어야 하고 그 끝은 메시 면 위에 있어야 합니다. 메시 뒤, 풀이 전에 거부(코일이나 그 키에서
`E-CONTRACT`):

- `inner_radius` ≥ `outer_radius` 또는 0 미만, `zmax` ≤ `zmin`, `turns` < 1, `current` ≤ 0, 길이 두 개가 아닌
  `center`(메시 전, `E-DOMAIN` 또는 `E-CONTRACT`);
- 코일 바깥 반지름 안에서 `zmin`이나 `zmax`를 가로지르는 메시 변: 거기서 보간한 전류가 틀립니다. 코일 영역에 형상에서
  자기 z 범위를 주거나(형상 요소 경계로), 코일이 전체 높이를 덮게 하십시오;
- 전도 사면체에서 전류 밀도가 (가장 큰 값의 10⁻⁹까지) 0이 아닌 권선, 그 영역 이름을 적음;
- 메시에서 전류가 흐르지 않는 권선.

메시가 풀지 못하는 권선은 메시 뒤에 경고합니다(코일에서 `W-COIL-RESOLUTION`). 메시 위 코일의 자기 모멘트
½ ∫ (x − x_c) × J dV를 정확한 모멘트 πN(c³ − b³)/(3(c − b))와 비교해, 비가 1에서 2 % 넘게 벗어나면 그 비, 권선의
너비, 권선을 나르는 셀의 평균 크기를 적습니다. 실행은 계속되며, 힘·장·임피던스는 그 모멘트를 따라 바뀝니다. 5 mm
메시에서 6–14 mm 권선은 0.994, 2–3 mm는 0.588, 0.5–1 mm는 3.32입니다. 이 코일을 받는 모든 종류(`em.magnetostatics3d`,
`em.eddy_current3d`, `em.transient_eddy3d`, `em.moving_conductor3d`)가 같은 방식으로 검사합니다.

## 결과

`em.induction_heating3d-result-v1`, 배치 `induction3d-p1-node-tet-regions-v1`, `summary.json`, `fields.npz`,
`model.json`, `log.txt`로 저장합니다(`joule.steady3d`가 결과를 저장하는 방식).

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | m | 메시 |
| `electrical_conductivity` | (T,) | S/m | 사면체마다 |
| `heat_source_density` | (T,) | W/m³ | 시간 평균 유도 손실(열원), galerkin의 `induction_loss_density_3d` |
| `magnetic_flux_density` | (T, 3) 복소 | T | 코일 전류에서의 페이저, exp(−iωt) |
| `temperature` | (N,) | K | |
| `heat_flux` | (T, 3) | W/m² | |
| `generated_heat_rate`, `reaction_heat_rate`, `outward_convective_heat_rate` | (N,) | W | 절점 |
| `thermal_prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | |

요약에는 주파수, 영역마다 유도 전력, 코일마다 감은 수, 전류, 풀이의 임피던스 Z = R + jωL에서 저항 R = Re Z와 인덕턴스
L(행렬도), 그리고 `balance`: `induced_power`, `generated_heat_rate`, `outward_heat_rate`(각각 엔진의 검사대로 유도
전력과 10⁻¹⁰ 안에서 같음), 고정 온도 이름마다 열 흐름률, 온도 범위가 더해집니다.

예제: 사면체 2,080개, 0.5 s(스레드 하나); 유도 전력 16.25 mW(이 거친 메시에서 닫힌 꼴보다 1.6 % 큼), 최고 311.30 K.

## 검증

기준은 구현 전에 등록했습니다(2026-12-20). 시험: `tests/simcase/test_em_induction_heating3d.py`(27개, 스레드 하나로
약 12 s); 닫힌 꼴은 `tests/simcase/induction3d_reference.py`.

**경우 X, 긴 솔레노이드 안의 막대.** 권선이 전체 높이를 덮는 예제 형상: 장은 z 방향이고 모든 높이에서 같으며, z 면과
권선 바깥의 자연 조건은 정확하고, 문제는 무한 문제와 같습니다. 닫힌 꼴은 SciPy Bessel 함수와 구적으로만 쓰고
galerkin은 쓰지 않습니다: H_z(r) = H0 J0(kr)/J0(ka), J_φ = −dH_z/dr, p = |J_φ|²/(2σ), k = (1 − j)/δ; 반지름 s 안의
손실은 Lommel 적분(구적과 10⁻¹⁰ 안에서 확인); 막대 안 k = 50 W/(m K), 바깥 0.5, r = 3 mm에서 300 K인 반지름 방향
정상 온도. 주파수 둘, δ/a = 1과 0.5; 메시 셋, `element_size` 0.5, 0.354, 0.25 mm, 막대는 δ/2, δ/2.83, δ/4.

| | 검사 | 기준(가장 고운 메시) | δ/a = 1: L0, L1, L2(차수) | δ/a = 0.5: L0, L1, L2(차수) |
|---|---|---|---|---|
| X1 | 유도 전력을 닫힌 꼴 손실과 비교 | ≤ 1e-2, 감소, 최소제곱 차수 ≥ 1 | 2.66e-2, 1.11e-2, 6.09e-3(2.13) | 1.57e-2, 1.01e-2, 5.42e-3(1.54) |
| X2 | 높이 가운데에서 축에 가장 가까운 절점의 온도 상승 | ≤ 1e-2, 감소 | 3.12e-2, 1.41e-2, 7.87e-3 | 7.34e-3, 5.53e-3, 1.95e-3 |
| X2 | 가장 큰 절점 온도 오차 / 중심 상승 | ≤ 2e-2, 감소 | 3.18e-2, 1.44e-2, 8.09e-3 | 1.90e-2, 1.28e-2, 7.26e-3 |
| X3 | 요소 손실 밀도를 무게중심 반지름의 p와 비교, 막대 위 상대 L2 | ≤ 1e-1, 감소 | 3.41e-2, 1.87e-2, 1.05e-2 | 4.55e-2, 3.18e-2, 1.81e-2 |
| X4 | 발생·바깥 열 흐름률을 유도 전력과 비교 | ≤ 1e-10 | ≤ 6e-14 | ≤ 1e-15 |

메시는 사면체 935–12,232개이고, 가장 고운 것은 3.2 s 걸렸습니다.

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| I1 | 예제를, 시험이 자기 권선 장·전도도·투자율·300 K 절점으로 부른 `solve_eddy_current_3d`와 `solve_steady_induction_heat_3d`와 비교; 읽어 들인 메시에서 `solve_induction_heating3d`로도 | 온도, 손실 밀도, 자속 밀도, 임피던스, 유도 전력의 SHA-256 같음 | 같음 |
| I2 | 같은 문서를 m로 | ≤ 1e-10 | 0(동일) |
| I3 | z = 0.25 mm에서 자른 형상: 두 반쪽 위 코일 둘(각 1회, 5 A)을 전체 높이 코일 하나(1회, 10 A)와 비교 | ≤ 1e-9(손실 밀도, 온도, 자속 밀도) | 1.7e-14 |
| — | 이름·값 거부(따로 적지 않으면 메시 전), 각각 오류 진단 하나 | 코드와 경로 | 충족 |
| — | `simcase explain`이 주파수, 코일 값마다, 열 키를 SI 값으로 나열; `simcase fix`가 `"10A"`를 `"10 A"`로 쓰고 고친 문서 실행은 비트 동일 | | 충족 |

같은 시험이 Haswell·SkylakeX OpenBLAS 커널(스레드 하나)에서도 통과하고, X 오차는 세 자리까지 같습니다.

## 한계

- 상수 전도도의 한 방향: 엔진의 σ(T) 반복은 문서에서 쓸 수 없습니다. 녹지도 않습니다. 최고 온도를 녹는점과 견주십시오. 로그와
  `summary.json`도 이를 알립니다.
- z축 평행 축 둘레의 다발 솔레노이드만, 모두 같은 위상; 단자 사이로 구동하는 고체 도체, 가한 벽 장, 복소수나 위상이
  다른 전류는 없습니다.
- 권선 저항 손실과 히스테리시스 손실은 열원이 아닙니다. 정상 열만.
- 요소 손실 밀도는 최저차 Nédélec 사면체에서 1차로 수렴합니다([엔진 문서](../galerkin/induction_heating_3d.md#검증)
  참고); 전체 손실과 온도는 더 빨리 수렴합니다. 곡면은 표본화되므로 잰 차수에는 원통의 다면 오차가 들어 있습니다.
- **이 층에는 독립 도구의 저장값이 없습니다.** 엔진 문서가 엔진에 대한 scikit-fem 저장값을 기록하고, 이 문서는
  문서 층을 닫힌 꼴과 엔진 직접 호출로 검사합니다.
