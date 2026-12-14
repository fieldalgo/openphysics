# 축대칭 전자기 문서(`em.eddy_current_axisymmetric`, `em.tm0_axisymmetric`)

[English original](../../../../../packages/simcase/em_axisymmetric.md)

두 문서 종류가 (r, z) 자오면에서 회전체를 풉니다.

- `em.eddy_current_axisymmetric`는 도체 위 **다발 코일의 임피던스 행렬**을 한 주파수 또는 여러
  주파수에서 `galerkin.eddy_current_axisymmetric.coil_impedance_matrix`로 구합니다
  ([축대칭 와전류](../galerkin/eddy_current_axisymmetric.md)).
- `em.tm0_axisymmetric`는 **동축·방사형 포트의 산란 파라미터**를, 필요하면 열린(복사) 구와 함께
  `galerkin.axisymmetric_tm0.solve_axisymmetric_tm0`로 구합니다([축대칭 TM0](../galerkin/axisymmetric_tm0.md)).

두 종류 모두 `mesh.element_size`로 메싱하는 버전 1 `axisymmetric` 형상 구성 요소 하나를 둔 형식 0.3
문서를 읽습니다. 구성 요소의 (x, y)는 (r, z)이고, 메시는 [축대칭 열 문서](thermal_regions2d.md#축대칭-문서)와
같이 [2단계 엔진](geometry_engine.md)과 meshine이 만듭니다. 복소값은 exp(−iωt) 규약을 따릅니다. 솔버가
exp(−iωt)로 받고 돌려주므로 simcase는 규약을 바꾸지 않습니다.

## 코일 임피던스(`em.eddy_current_axisymmetric`)

```json
{"openphysics": "0.3", "name": "Coil around a copper rod",
 "geometry": {"version": 1, "components": {"rod_and_coil": {
   "dimension": "axisymmetric", "length_unit": "mm",
   "domain": {"xmin": 0, "xmax": 3, "ymin": 0, "ymax": 0.5},
   "background": {"material": "air"},
   "features": [{"name": "rod", "type": "rect", "x": 0, "y": 0, "w": 1, "h": 0.5, "material": "copper"},
                {"name": "winding", "type": "rect", "x": 2, "y": 0, "w": 0.2, "h": 0.5, "material": "wire"}]}}},
 "materials": {"air": {}, "copper": {"electrical_conductivity": "58 MS/m"}, "wire": {}},
 "physics": {"coil": {"type": "em.eddy_current_axisymmetric",
                      "frequency": {"unit": "kHz", "values": [0, 1, 10, 100]},
                      "coils": {"winding": {"region": "winding", "turn_count": 1}}}},
 "mesh": {"element_size": "0.1 mm", "minimum_angle": "28 deg",
          "controls": [{"select": "rod", "element_size": "0.025 mm"}]}}
```

함께 배포하는 예제 `coil_cylinder_impedance`입니다(`python -m simcase example coil_cylinder_impedance`).

| 키 | 뜻 |
|---|---|
| `frequency` | 주파수 하나(`"1 kHz"`) 또는 태그 배열(`{"unit": "kHz", "values": [...]}`), 각각 0 이상. 모두 한 메시에서 풉니다. |
| `coils.<name>.region` | 권선 단면인 재료 영역(형상 요소 이름 또는 `background`). 두 코일이 한 영역을 나눠 쓸 수 없습니다. |
| `coils.<name>.turn_count` | 감은 수 N > 0, 정수. 전류 N I는 영역에 고르게 퍼집니다. |
| `flux_walls` | A_φ = 0으로 묶는 경계 이름(자속 벽: 자속이 지나지 않음). 선택. |
| `materials.<m>.electrical_conductivity` | σ(S/m), 기본값 `0 S/m`. 코일 재료는 σ = 0이어야 합니다. 다발 권선에는 와전류가 흐르지 않습니다. |
| `materials.<m>.relative_permeability` | 실수 μr > 0, 기본값 1. `{re, im}`는 거부합니다(솔버는 μ에서 선형이고 손실이 없습니다). |

대칭축 r = 0은 스스로 A_φ = 0을 지키며 경계 이름이 아닙니다. 자속 벽이 아닌 바깥 경계는 모두 자연
조건(접선 H = 0)입니다. 메시의 연결된 부분은 모두 축이나 자속 벽에 닿아야 합니다(자속 벽이 없는
고리는 솔버가 거부합니다).

**결과.** `run`은 `EddyAxisymmetricRunResult`를 돌려줍니다. `coils`(문서 순서), `frequency`(F,) Hz,
`impedance`(F, n, n) **Z = R − iωL**(Ω), `resistance`(F, n, n) R(Ω, 와전류 손실), `inductance`(F, n, n)
L(H)이고, 항목 (i, j)는 코일 j에 1 A를 흘릴 때 코일 i의 전압입니다. galerkin의 `CoilImpedanceMatrix`
(`result.matrix`)를 그대로 담습니다. 0 Hz에서 R = 0이고 L은 정자기 인덕턴스입니다. 권선 도선 자체의
저항은 모델에 없습니다.

**파일**(`simcase run`, `result.save`): `summary.json`(결과 형식 `simcase-em-eddy-axisymmetric-result/1`),
`log.txt`, `model.json`, `fields.npz`(메시, 주파수, 세 행렬. 각각 요약의 `field_units`와 `field_shapes`가 설명하고, 코일 이름은 요약의 `coils`. 장은 없음)와 배치 `em-eddy-axisymmetric-z-v1`의
`impedance.json`(주파수마다 Z[i][j]를 `{re, im}`로, R과 L)과 `impedance.csv`(주파수와 코일 쌍마다 한 행:
`frequency_hz, coil_out, coil_in, impedance_re_ohm, impedance_im_ohm, resistance_ohm, inductance_h`).
숫자는 `repr`로 적어 다시 읽으면 같은 부동소수점 값이 됩니다(`read_impedance_json`).
`results.save_fields`는 거부합니다. 이 종류에는 저장할 장이 없습니다.

## TM0 포트(`em.tm0_axisymmetric`)

```json
{"openphysics": "0.3", "name": "Coaxial line with a dielectric section",
 "geometry": {"version": 1, "components": {"coax": {
   "dimension": "axisymmetric", "length_unit": "mm",
   "domain": {"xmin": 0.2, "xmax": 0.5, "ymin": 0, "ymax": 10},
   "background": {"material": "air"},
   "features": [{"name": "section", "type": "rect", "x": 0.2, "y": 3.5, "w": 0.3, "h": 3,
                 "material": "dielectric"}]}}},
 "materials": {"air": {}, "dielectric": {"relative_permittivity": 4}},
 "physics": {"line": {"type": "em.tm0_axisymmetric", "frequency": {"unit": "GHz", "values": [10, 20, 30]},
                      "ports": ["bottom", "top"]}},
 "mesh": {"element_size": "0.05 mm", "minimum_angle": "28 deg"},
 "results": {"save_fields": false}}
```

함께 배포하는 예제 `tm0_coax_slab`입니다. 영역이 r = 0.2 mm에서 시작하므로 `left` 변은 내부 도체,
`right`는 외부 도체이고, 이름을 주지 않았으므로 둘 다 도체 벽입니다.

| 키 | 뜻 |
|---|---|
| `frequency` | 주파수 하나 또는 태그 배열, 각각 0보다 큼. |
| `ports` | S 행렬 순서의 경계 이름, 하나 이상. 반지름 a > 0과 b 사이의 곧은 선분 z = 일정 위 포트는 동축 포트(TEM 모드), 두 판 사이의 선분 r = R 위 포트는 방사형 포트(방사형 TEM 모드)입니다. 포트 옆 매질은 균일해야 하고, 방사형 포트의 매질은 손실이 없어야 합니다. |
| `open_boundary` | 축에 중심을 둔 구의 호(축에서 축까지) 또는 축에서 중심을 지나는 평면까지의 반구의 경계 이름. 그 바깥은 균일하고 끝없는 공간입니다. 선택. |
| `magnetic_walls` | n × H = 0인 경계 이름(자기 벽 또는 대칭면). 선택. |
| `reference_impedance.<port>` | 동축 포트의 실수 기준 임피던스(`"50 Ohm"`). 나머지 포트는 Z0를 씁니다. 선택. |
| `materials.<m>.relative_permittivity`, `relative_permeability` | 숫자 또는 `{re, im}`, Re > 0, Im ≥ 0(exp(−iωt)에서 손실). 기본값 1. |
| `materials.<m>.electrical_conductivity` | σ ≥ 0(S/m), 기본값 `0 S/m`. 유전율에 iσ/ω를 더합니다. |

**도체.** 완전 도체는 메시의 구멍입니다. 빈 형상 요소(`"material": null`)와 빈 배경
(`"background": {"material": null}`). 포트, 열린 경계, 자기 벽, 축이 아닌 바깥 경계는 모두 도체 벽(접선
E = 0)입니다. 열린 문제는 빈 배경 안에 축에 중심을 둔 유전체 원 형상 요소를 두고, 그 호를
`boundary_tags`(`{"tag": "arc", "select": {"boundary": "<원 형상 요소>.boundary"}}`)로 이름 붙입니다. 이때 원의
절점은 정확한 원 위에 놓입니다.

**결과.** `run`은 `TM0AxisymmetricRunResult`(galerkin의 `AxisymmetricTM0Result`를 `result.solved`로)를
돌려줍니다. `ports`(문서 순서), `frequency`(F,) Hz, `scattering_parameter`(F, P, P), S[f, i, j] = b_i / a_j(포트
j에 단위 입사파, 나머지 포트 정합. 동축 포트는 Z0 또는 기준 임피던스의 전압파, 방사형 포트는 단위 전력
Hankel 파), `input_impedance`(F, P) Ω(방사형 포트에서 NaN, JSON에서 `null`), `characteristic_impedance`(F, P)
Ω, `propagation_constant`(F, P) 1/m, `incident_power`·`radiated_power`(열린 경계를 지나는)·`joule_power`(F, P)
W, 장을 저장하면(기본값) 구동 포트마다 삼각형 중심의 `magnetic_field`(F, P, M) H_φ(A/m)와
`electric_field`(F, P, M, 2) (E_r, E_z)(V/m).

**파일:** `summary.json`(결과 형식 `simcase-em-tm0-axisymmetric-result/1`), `log.txt`, `model.json`,
`fields.npz`(메시, 주파수, 위의 모든 양. 요약의 `field_units`와 `field_shapes`가 설명하고, 포트 이름은 요약의 `ports`. 저장할 때 장 배열은 배치 `em-tm0-axisymmetric-centroid-v1`)와
배치 `em-tm0-axisymmetric-s-v1`의 `scattering.json`과 `scattering.csv`(`frequency_hz, port_out, port_in,
magnitude, phase_degrees, re, im`. `read_scattering_json`은 JSON을 같은 부동소수점 값으로 다시 읽습니다).

## 경계 이름

경계 이름은 축이 아닌 영역 변(`right`, `bottom`, `top`, `xmin > 0`이면 `left`), 선언한 바깥 태그
(`boundary_tags` 태그, 빈 영역 둘레의 `outer`), 또는 바깥 경계 선택입니다. 메시는 그 이름으로 변에
태그를 달고, 솔버는 그 태그를 받으므로 솔버 자신의 메시지도 문서의 경계 이름을 씁니다.

## 거부

메싱 전, 이름과 경로로: 형식 0.2 문서(`E-FORMAT`), 버전 1 `axisymmetric` 구성 요소 하나가 아닌 형상,
`subdivision_count`, 빠진 `element_size`, `{"type": "single"}`이 아닌 연구(주파수는 물리 값),
`results.plots`, `"physmat:vacuum"`도 로컬 기록도 아닌 재료(`E-MATERIAL-UNKNOWN`), 구성 요소에 없는 경계
이름(`E-SELECTION-UNKNOWN`), 경계로 준 축(`axis`)이나 계면 선택, 두 번 적거나 두 조건에 적은 이름.
와전류: 코일 없음, 재료 영역이 아니거나 두 코일이 나눠 쓰는 코일 영역, 1보다 작은 `turn_count`, 도전성
코일 재료, 복소 투자율, 빈 배경, `results.save_fields`. TM0: 포트 없음, 0 Hz 주파수, 이득 재료(Im < 0)나
실수부 ≤ 0, 포트가 아닌 이름의 `reference_impedance`.

메싱 후: 메시 요소가 없는 영역이나 경계 이름(뒤 형상 요소에 덮였거나 빈 영역에만 닿는 변)은 이름으로
거부합니다(`E-SELECTION-UNKNOWN`). 솔버 자신의 검사(축에도 자속 벽에도 닿지 않는 부분, 곧은 선분
z = 일정 또는 r = R이 아닌 포트, 포트의 불균일 매질, 포트의 첫 고차 모드 이상인 주파수, 축에 중심을 둔
한 구 위에 있지 않은 열린 경계, 조건수가 나쁜 풀이)는 물리 항목에서 솔버의 말 그대로 `E-CONTRACT`로
돌아옵니다. `build_mesh`와 `solve_point`는 두 종류를 거부합니다(`use run(document)`). Studio는 이 문서를
열지 않습니다.

## 검증

판정 기준은 문서 경로가 결과를 내기 전에 등록했습니다. 엔진 수준 검증은
[와전류](../galerkin/eddy_current_axisymmetric.md)와 [TM0](../galerkin/axisymmetric_tm0.md) 페이지에 있습니다.
시험: `tests/simcase/test_em_eddy_axisymmetric_document.py`, `tests/simcase/test_em_tm0_axisymmetric_document.py`
(refsol과 수렴 판정은 `slow`).

| 검사 | 기준 |
|---|---|
| D1 동일성 | 문서 결과가 문서 자신의 메시에서 같은 SI 입력으로 부른 솔버 결과와 비트 단위로 같음(Z, R, L. S, 임피던스, k, 전력, 장) |
| D2 불변 | 기존 문서와 예제의 결과가 같음. 슬롯 표에는 새 종류의 줄만 더해짐 |
| E1 X-E1 | 긴 솔레노이드 속 구리 막대, refsol `coil_on_cylinder_impedance`, δ/a ∈ {1, 0.3}, 세 수준: 가장 고운 R과 L 5e-3 이내, 오차 엄격히 감소, 관측 차수 ≥ 1.5 |
| E2 0 Hz | R = 0, L이 같은 메시의 `galerkin.magnetostatics.inductance_matrix` × N²와 1e-10 이내(μr = 100) |
| E3 항등식 | 판 위 두 코일, 0·3·30 kHz: Z와 L 대칭 1e-12 이내, R과 L 양의 준정부호 |
| T1 동축 선로 | refsol `coax_cascade`, 공기·손실·μr = 2 선로, 세 수준: Z0와 k 1e-12 이내, 가장 고운 S21과 S11 2e-3 이내, 차수 ≥ 1.5 |
| T2 슬래브 | 세 구간의 refsol `coax_cascade`: 가장 고운 S11과 S21 2e-3 이내, 차수 ≥ 1.5 |
| T4 방사형 선로 | refsol `radial_line`, 정합과 단락: 가장 고운 Z_in 2e-3 이내, 차수 ≥ 1.5. 가장자리 포트의 Z0 1e-12 이내 |
| T6 열린 플랜지 | 반구로 열린 동축: 모든 수준과 주파수에서 전력 균형 1 − abs(S11)² − P_rad/P_inc가 1e-10 이내, 세 수준에서 S11 변화가 엄격히 감소 |

측정값: 아래 절을 봅니다.

### 측정

아직 기록하지 않았습니다.

## 한계

- 축대칭 구성 요소 하나. φ에 따라 변하는 장, 비선형 매질, 시간 영역은 범위 밖(솔버의 범위).
- 와전류: 전류가 고른 다발 코일만(전압으로 구동하는 고체 도체 없음). 권선 저항 없음. 실수 μr. 장 출력
  없음: 이 종류는 임피던스 행렬을 돌려줍니다.
- TM0: 동축·방사형 포트만. 포트는 TEM 모드만 보므로 감쇠 모드가 작은 곳에 둡니다. 장은 삼각형 중심에
  저장하며 VTU 내보내기는 아직 없습니다.
- 재료는 로컬 기록 또는 `"physmat:vacuum"`. 다른 라이브러리 재료는 거부합니다.
