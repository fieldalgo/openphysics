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

**표피 깊이와 메시.** 전도 영역의 표면에서 표피 깊이마다 요소가 하나보다 적으면(가장 높은 주파수에서) `W-SKIN-DEPTH`로 경고합니다. 이때 저항이 너무 작게
나옵니다. 규칙과 규칙이 보지 못하는 것은 [`em.eddy_current2d`](em_eddy_current2d.md)와 같습니다. `mesh.element_size`에서 `accept`하며, `--strict`는
3으로 끝납니다.

**파일**(`simcase run`, `result.save`): `summary.json`(결과 형식 `simcase-em-eddy-axisymmetric-result/1`),
`log.txt`, `model.json`, `fields.npz`(메시, 주파수, 세 행렬. 각각 요약의 `field_units`와 `field_shapes`가 설명하고, 코일 이름은 요약의 `coils`. 장은 없음)와 배치 `em-eddy-axisymmetric-z-v1`의
`impedance.json`(주파수마다 Z[i][j]를 `{re, im}`로, R과 L)과 `impedance.csv`(주파수와 코일 쌍마다 한 행:
`frequency_hz, coil_out, coil_in, impedance_re_ohm, impedance_im_ohm, resistance_ohm, inductance_h`).
숫자는 `repr`로 적어 다시 읽으면 같은 부동소수점 값이 됩니다(`read_impedance_json`).
`results.save_fields`는 거부합니다. 이 종류에는 저장할 장이 없습니다.

"=", "@", 탭, 캐리지 리턴으로 시작하는 이름은 거부합니다(`E-NAME-FORMULA`). 스프레드시트가 그런 칸을 수식으로 읽기 때문입니다. CSV에는 모든 이름을 적힌 그대로 씁니다. 이름은 "+"나 "-"로 시작할 수 있으며(`+x`, `-x face`), 스프레드시트가 이것도 수식으로 읽을 수 있습니다: 이름 열은 텍스트로 가져오세요.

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
| `accept` | `{코드: 까닭}`: 아래의 `W-PORT-NEAR`나 `W-WAVELENGTH-MESH`를 확인해 `run --strict`가 지나가게 합니다. 선택. |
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

**포트가 불연속에서 충분히 먼가?** 포트는 TEM 모드만 알고 나머지 모드에는 자기벽입니다. 계단이나 유전체에서 나온 고차 모드가 포트에
닿으면 되돌아가, 풀이가 틀린 S로 수렴합니다. 0.2 mm 심선에서 바깥 반지름이 0.5에서 1.0 mm로 바뀌는 계단의 0.1 mm 옆에 포트를 두면 차단의
0.94배인 180 GHz에서 어떤 메시로도 0.84 틀립니다. 실행은 포트마다 고차 모드 다섯을 재어, 솔버의 `higher_mode_error`를 더한 값이 어느
주파수에서든 0.03을 넘으면 `W-PORT-NEAR`로 경고하고(`physics.<name>.ports` 경로, `--strict`는 3으로 끝남) 포트마다 더할 선로의 길이를 말합니다.

| 난수 동축 계단 150개를 모드 정합과 견주어 판정(포트까지 틈의 0.05–3배, 차단의 0.05–0.95배) | 문턱 | 측정 |
|---|---|---|
| S가 0.05 넘게 틀렸는데 경고 없음 | 없음 | 33개 중 0(가장 큰 오차 0.56) |
| 0.01 이하로 맞는데 경고 | 5 % 이하 | 71개 중 1 |
| 경고한 61개를 말한 길이로 다시 풂 | 경고 없고 오차 0.05 이하 | **미충족**: 4개는 여전히 경고, 1개는 0.065 틀림 |

아직 틀린 하나는 메시 때문이며, 포트를 틈의 4배 더 떼어도 0.074 틀립니다. 말한 길이는 포트를 옮겨도 불연속이 같은 모드를 낸다고 봅니다. 다시
푸십시오. 남는 경고가 더 필요한 길이를 말합니다.

**메시가 충분히 고운가?** S는 장의 이차 범함수이므로, 그 오차는 장의 오차를 같은 범함수에 넣은 값입니다. 실행은 장의 오차를 삼각형마다의 장과
절점 평균의 차로 어림해, 어느 주파수에서든 다음이면 `W-WAVELENGTH-MESH`(`mesh.element_size` 경로)로 경고하고, 몫이 가장 큰 영역과 시도할 크기를 말합니다.

```text
q, d에 대한 최댓값 omega / 4 |(mu e_H,q e_H,d + eps e_E,q . e_E,d) dV의 적분| > 0.035
```

단위 입사는 1 W입니다. 0.035는 다른 문서 200개에서 골랐으며, 거기서 실제 오차는 이 어림의 0.73배(중앙값), 열에 아홉은 0.29–1.29배였습니다.

| 포트가 먼 새 동축 계단과 유전체 구간 200개를 닫힌 해와 견주어 판정 | 문턱 | 측정 |
|---|---|---|
| S가 0.05 넘게 틀렸는데 경고 없음 | 없음 | 23개 중 0(가장 큰 오차 0.17) |
| 0.01 이하로 맞는데 경고 | 5 % 이하 | 105개 중 0 |
| 경고한 42개를 말한 크기로 다시 풂 | 경고 없고 오차 0.05 이하 | 모두, 가장 큰 것은 0.038 |

이보다 앞선 문서 200개에서는 0.05를 넘는 23개 중 1개(0.052)가 말이 없었고, 다시 푼 53개 중 3개가 여전히 경고했습니다(**등록했으나 미충족**).
그때는 오차가 h²로 준다고 보고 크기를 말했습니다. 계단의 직각 모서리에서는 h^(4/3)로 줄며, 이제 크기도 그에 따릅니다.

권하는 크기는 지금 크기의 1/4보다 작지 않습니다. 메시가 너무 거칠면 어림이 1을 넘어 크기를 거의 말해 주지 못합니다(0.02 mm면 될 곳에 44 nm를 권한
일이 있습니다). 그런 실행에는 첫 걸음을 권하고, 모자라면 다음 실행이 다시 경고합니다. `mesh.controls`의 항목이 그 영역을 `element_size`보다
거칠게 두고 있으면, 권하는 크기는 그 항목의 것입니다.

| 새 문서 120개(계단, 구간, `mesh.controls`로 한 영역의 크기를 정한 구간)를 많아야 세 번 따라감 | 문턱 | 측정 |
|---|---|---|
| 경고했다가 경고 없이 끝났는데 0.05 넘게 틀림 | 없음 | 59개 중 0(38개는 한 번, 17개는 두 번, 4개는 세 번) |
| 세 번이나 삼각형 25,000개 안에 끝나지 않음 | 10 % 이하 | 63개 중 4개, 마지막 풀이의 오차는 모두 0.02 이하 |
| 한 번에 느는 삼각형 수의 배율 | 25 이하 | 많아야 20 |

앞선 문서 120개에서는 영역의 길이를 변의 단순 평균으로 재었고 **등록했으나 미충족**이었습니다. 0.05를 넘는 47개 중 1개(0.053)가 말이 없었고, 경고한
58개 중 2개가 0.053에서 경고 없이 끝났습니다. 경고하는 규칙 자체는 그 뒤로 바뀌지 않았습니다.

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

2026-12-14에 측정(Linux x86_64, Python 3.12, 고정 환경). 적은 예외 말고는 아래 기준을 모두 충족했습니다. 오차는 상대값(E1, T4)
또는 S의 절댓값(T1, T2)이고, 성긴 수준부터 고운 수준 순서입니다. 차수는 마지막 쌍의 값입니다.

| 검사 | 측정 |
|---|---|
| D1 동일성 | 비교한 모든 배열이 비트 단위로 같음(와전류 문서 둘, TM0 문서 셋: 슬래브가 있는 손실 동축, 방사형 선로, 열린 플랜지) |
| D2 불변 | `slot_table.json`은 이전 줄을 순서대로 모두 지키고, 머리글의 kinds 표에 두 종류가 더해짐(등록 문구 "줄 추가만"은 머리글 줄에서 충족하지 못함). 이전 예제 35개를 기준과 이 변경에서 `python -m simcase run`으로 돌림: 출력 파일 목록이 같음(새 예제 둘이 제 파일을 더함). 벽시계 시간과 출력 경로를 빼면 모든 파일이 같음. 바이트 단위로는 기준을 두 번 돌려도 달라지는 파일과, 벽시계 시간만 다르고 기준 두 번에서는 우연히 같게 찍힌 `log.txt` 두 개(`hadley_rib`, `vector_slab`)를 빼고 모두 같음(이 두 파일에서 등록 문구는 충족하지 못함) |
| E1 δ/a = 1 | R 9.0e-4, 2.1e-4, 5.1e-5(차수 2.02). L −2.1e-3, −5.1e-4, −1.2e-4(2.03). 삼각형 520~8,418개 |
| E1 δ/a = 0.3 | R 1.3e-3, 3.4e-4, 8.4e-5(1.99). L −2.6e-3, −6.3e-4, −1.5e-4(2.03). 삼각형 1,450~22,892개 |
| E2 | R = 0 정확히. L이 N² × 정자기 인덕턴스와 같음(차이 0.0) |
| E3 | Z 비대칭 ≤ 1.5e-16 max abs(Z), L 비대칭 ≤ 1.7e-16. R의 최소 고윳값 ≥ 0, L은 4.0e-6 H 이상 |
| T1 공기, 30 GHz | S21 1.3e-3, 3.1e-4, 8.5e-5(1.88). 가장 고운 S11 5.6e-7. Z0와 k는 2.2e-16 이내로 정확 |
| T1 εr 4 + 0.08i, 15 GHz | S21 1.3e-3, 2.9e-4, 8.0e-5(1.88). S11 3.5e-6 |
| T1 μr 2 | S21 1.3e-3, 3.1e-4, 8.5e-5(1.88). S11 5.6e-7 |
| T2 슬래브 | S11 8.7e-4, 2.0e-4, 5.6e-5. S21 1.6e-3, 4.2e-4, 1.1e-4(1.98) |
| T4 단락 | 2.3e-4, 7.5e-5, 1.8e-5(2.04) |
| T4 정합 | 8.3e-5, 2.3e-5, 5.7e-6(1.99). 가장자리 Z0 3.4e-16 이내 |
| T6 열린 플랜지 | 전력 균형 5.7e-15, 2.0e-14, 4.5e-13. 수준 사이 S11의 가장 큰 변화 0.093, 0.040(감소) |

T1, T2, T4, T6 값은 `slow` 시험과 같은 계산을 하는 스크립트에서 나왔습니다. 그 시험은 pytest로 처음부터 끝까지
돌리지 않았습니다(pytest에서 미검증). D1, E1, E2, E3과 거부 시험은 pytest로 돌렸습니다.

엔진 자체의 참조 도구 기록: 와전류 형식의 scikit-fem P1 비교
(`tests/galerkin/test_crosscheck_skfem_eddy_current_axisymmetric.py`, X-E5, 1.4e-12). TM0 솔버의 독립 도구 기록은
아직 들어오지 않았고, 그 페이지는 별도 비교를 위한 값을 적어 둡니다.

**풀이 시간.** 이런 비정렬 메시에서 TM0 풀이는 솔버의 게이지 축소 계의 희소 LU가 대부분을 차지하며, 삼각형 수 n에
대해 대략 n^2.1로 늘어납니다. T1 선로는 한가한 Linux 컴퓨터 한 대에서 0.05 mm(삼각형 4,658개)에 0.9초,
0.025 mm(19,014개)에 16초가 걸립니다. 문서 자체의 메싱은 1초 미만입니다. `element_size`는 이를 염두에 두고 고릅니다.

## 한계

- **철심이 있는 코일에는 고운 메시가 필요합니다.** 투자율이 큰 재료 옆에서 메시가 자속을 약 2 % 넘게 잃으면 `em.eddy_current_axisymmetric`이 `W-AXISYMMETRIC-FLUX`를 냅니다.
  이때 L과 R은 대략 경고가 말하는 몫만큼 작습니다([까닭과 크기](../galerkin/magnetostatics.md#투자율이-큰-재료-옆의-자속)). 요소보다 얇은 침투 깊이는 보지 못합니다.

- 축대칭 구성 요소 하나. φ에 따라 변하는 장, 비선형 매질, 시간 영역은 범위 밖(솔버의 범위).
- 와전류: 전류가 고른 다발 코일만(전압으로 구동하는 고체 도체 없음). 권선 저항 없음. 실수 μr. 장 출력
  없음: 이 종류는 임피던스 행렬을 돌려줍니다.
- TM0: 동축·방사형 포트만. 포트는 TEM 모드만 보므로 감쇠 모드가 작은 곳에 둡니다. 장은 삼각형 중심에
  저장하며 VTU 내보내기는 아직 없습니다.
- 재료는 로컬 기록 또는 `"physmat:vacuum"`. 다른 라이브러리 재료는 거부합니다.

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.
