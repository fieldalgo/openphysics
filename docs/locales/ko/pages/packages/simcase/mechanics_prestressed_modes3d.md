# 정적 하중을 받는 3D 구성 요소의 고유진동수 (`mechanics.prestressed_modes3d`)

[English](../../../../../packages/simcase/mechanics_prestressed_modes3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.prestressed_modes3d`는 정적 하중의 응력이 걸린 `3d` 구성 요소 하나의 가장 낮은 고유진동수와 모드 형상을
구합니다. 당겨진 볼트, 틀에 눌린 판, 단단한 벽 사이에서 데워진 봉이 그 예입니다. 인장은 굽힘 진동수를 올리고 압축은
내리며, 좌굴 하중에서 가장 낮은 진동수가 0이 됩니다.
[`galerkin.prestressed_modes3d.solve_prestressed_modes_3d`](../galerkin/prestressed_modes3d.md)에 방법과 한계가 있습니다.
기하, 메시 경로, 경계 이름, 하중, 열응력은 [`mechanics.buckling3d`](mechanics_buckling3d.md)와 같습니다. [Studio](studio_3d.md#하중을-받는-고유진동수)의
3D 화면이 이 유형을 실행합니다.
같은 물체가 조화 하중에 답하는 응답은
[`mechanics.prestressed_harmonic3d`](mechanics_prestressed_harmonic3d.md)가 구합니다.

예제 [`prestressed_modes_tension_bar.json`](../../../../../../examples/simcase/prestressed_modes_tension_bar.json)은
10 × 10 × 200 mm 강철 봉을 100 MPa로 당긴 뒤 양 끝을 고정한 것입니다.

```json
{
  "openphysics": "0.3",
  "name": "Steel bar, pulled and then held at both ends",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 200},
    "background": {"material": null},
    "features": [{"name": "bar", "type": "layers", "z0": 0,
                  "layers": [{"name": "bar", "thickness": 200, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
  "physics": {"bar": {
    "type": "mechanics.prestressed_modes3d",
    "supports": {"z0": "fixed", "z1": "fixed"},
    "prestress_supports": {"z0": "fixed"},
    "traction": {"z1": ["0 Pa", "0 Pa", "100 MPa"]},
    "mode_count": 4,
    "element_order": 2}},
  "mesh": {"element_size": "5 mm"}
}
```

```sh
python -m simcase run examples/simcase/prestressed_modes_tension_bar.json -o bar
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/prestressed_modes_tension_bar.json"))
result.frequency                        # (4,) Hz: 1322.5, 1322.5, 3520.3, 3520.3
result.mass_normalized_displacement     # (4, N, 3), 1/kg^(1/2)
```

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | [`mechanics.modes3d`](mechanics_modes3d.md)와 같음 |
| `physics.<name>.supports` | `{경계: "fixed" \| "roller"}`, 진동하는 물체를 잡는 것 |
| `physics.<name>.prescribed_displacement` | 진동하는 물체를 [성분별로](mechanics_modes3d.md#성분별로-붙잡기) 잡는 것. 예: `{"x0": {"y": "0 mm"}}`. 값은 0만. `supports`와 이 키 가운데 하나는 있어야 함 |
| `physics.<name>.prestress_supports`, `.prestress_displacement` | 정적 풀이에서 물체를 잡는 것. 앞은 면 전체, 뒤는 성분별. 둘 다 없으면 진동의 지지와 같음. 하나라도 주면 둘이 함께 진동의 지지를 **대신하며** 더해지지 않음 |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | 정적 하중, `mechanics.buckling3d`와 같음 |
| `physics.<name>.stress_free_temperature`와 열 키 `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | [열응력](mechanics_buckling3d.md): 정상 열을 먼저 풂. 함께 주어야 함 |
| `materials.<m>.thermal_conductivity`, `.linear_expansion_coefficient` | 열응력이 있으면 모든 영역에 필수 |
| `physics.<name>.mode_count` | 필수: 가장 낮은 모드 몇 개, 1–100 |
| `physics.<name>.element_order` | 필수: `1`(4절점 사면체)이나 `2`(10절점 사면체) |
| `physics.<name>.accept` | `{"W-PRESTRESS-UNSTABLE": "이유"}`나 `W-PRESTRESS-SUPPORT-RELEASED`: 아래 경고를 인정함. [굽힘에 요소가 모자랄 때의 경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고) `W-P1-LOCKING`과 `W-P2-THIN-PLATE`도 같음 |
| `mesh.element_size` | 필수 |

기계 하중이든 열이든 하중이 하나는 있어야 합니다. 없으면 `mechanics.modes3d`를 쓰십시오.

**`element_order`에는 기본값이 없습니다.** 1차 사면체는 굽힘에서 굳어 진동수가 너무 높게 나옵니다. 가늘거나 얇은
부품에는 `2`를 쓰십시오.

**지지가 두 벌입니다.** 끝을 당기는 동안에는 그 끝을 축 방향으로 잡을 수 없지만, 진동할 때는 잡혀 있을 수 있습니다.
그래서 하중은 정적 풀이의 지지로 검사합니다. `supports`만 잡는 면의 하중은 받고, 정적 지지가 잡는 성분의 하중은
거부합니다. 두 벌 모두 저마다 강체 운동을 막아야 합니다.

두 벌이 다를 때의 경고가 둘 있습니다. `--strict`에서는 인정하지 않은 경고의 종료 코드가 3입니다.

- **`W-PRESTRESS-UNSTABLE`: 하중이 정적 지지에서 이미 물체를 좌굴시킵니다.** 그때 선형 정적 응력은 물체가 유지할 수 있는
  상태가 아니며, 진동수는 실제 상태의 값이 아닙니다. 예제의 봉을 600 MPa로 누르면 1023 Hz가 나오지만, 정적 풀이가 잡은
  외팔보로서는 103 MPa에서 좌굴합니다. 요약의 `unstable_static_modes`가 불안정한 모드 수입니다. 정적 지지를 `supports`로 쓴
  `mechanics.buckling3d` 문서가 이것이 시작되는 하중을 줍니다.
- **`W-PRESTRESS-SUPPORT-RELEASED`: 정적 풀이가 진동에는 없는 것을 잡습니다.** 면과 성분을 말합니다. 성분은 `x`, `y`,
  `z`이고, 한쪽이 낱말뿐이면 `normal`(법선)이나 `tangential`(접선)입니다. 정적 해에는 그 자리에 반력이
  있고, 놓은 뒤에도 그 반력이 일정한 하중으로 남을 때만 답이 맞습니다. 두 벽 사이에서 데운 뒤 한쪽 벽에서 풀어 준 봉은,
  무언가 벽의 힘으로 계속 밀지 않는 한 응력을 잃습니다. 비교는 면의 이름으로 합니다. 그래서 다른 면이 모서리에서 계속
  잡고 있는 성분도 놓았다고 말합니다. 같은 면이 한쪽에서는 롤러이고 다른 쪽에서는 성분별이면, 경고는 `validate`가 아니라
  메시를 만든 뒤에 나옵니다.

### 양 끝이 핀인 막대

`{"x0": {"y": "0 mm", "z": "0 mm"}}`은 끝을 축에 수직인 방향으로만 잡아서, 그 끝이 기울 수 있게 합니다. 양 끝을 모두 이렇게
잡으면 막대가 축 방향으로 미끄러지므로, 문서는 그 운동의 이름과 함께 거부됩니다. 끝 면에서 x를 잡으면 그 끝이 기울지
못합니다. 그래서 **길이의 절반**을 풀고 가운데 면에서 x를 잡습니다.

```json
"prescribed_displacement": {"x0": {"y": "0 mm", "z": "0 mm"}, "x1": {"x": "0 mm"}}
```

**이 모델에는 가운데에 대해 대칭인 모드만 있습니다.** 막대 전체의 둘째, 넷째, … 굽힘 진동수는 결과에 없고, 진동수 목록만 보아서는
빠진 것을 알 수 없습니다. 정적 하중도 가운데에 대해 대칭이어야 합니다. 다른 하중은 절반 모델로 풀 수 없습니다.

**하중이 무엇을 바꿨는지.** 결과에는 하중이 걸린 진동수만 있습니다. 무하중 값은 같은 문서에서 하중을
`"body_force_density": ["0 N/m^3", "0 N/m^3", "0 N/m^3"]` 하나로 바꿔 구하십시오(예제에서는 1284.5 Hz).
`element_order: 1`에서는 `mechanics.modes3d`도 같은 값을 냅니다. `mechanics.modes3d`는 1차 사면체만 쓰므로
`element_order: 2`의 결과와는 비교하지 마십시오.

좌굴 하중 이상의 하중은 푼 뒤에 거부합니다(`physics.<name>`의 `E-DOMAIN`). 거기서는 감쇠 없는 진동수가 없습니다. 같은
하중과 지지의 `mechanics.buckling3d`가 좌굴 하중을 줍니다. 엔진이 좌굴 하중과 수치적으로 특이한 강성을 가르지 못하면
메시지에 둘을 함께 적습니다.

`excitation_direction`, `rotation`, `gravitational_acceleration`, `prescribed_displacement`, `force`,
`absolute_pressure`, `plane`은 이름을 들어 거부합니다.

## 결과

결과 형식은 `mechanics.prestressed_modes3d-result-v1`, 배치는 `prestressed-modes3d-p1-node-regions-v1`입니다
(`element_order: 2`에서는 `…-p2-node-regions-v1`). `fields.npz`에는 메시, `frequency`(모드,),
`mass_normalized_displacement`(모드, 절점, 3), `relative_residual`(모드,), 진동에서 잡힌 성분(`prescribed_node_ids`,
`prescribed_components`)과 정적 풀이에서 잡힌 성분(`prestress_prescribed_…`), 열응력이 있으면 `temperature`가 있습니다.
`element_order: 2`에서 절점 배열은 10절점 메시 위의 값입니다.

`summary.json`에는 3D 역학 유형의 공통 항목, 필드 표, 경로, 영역, 재료, 메시와 함께 두 벌의 지지, 준 대로의 하중(SI),
`element_order`, `modes`(번호, 진동수, 잔차), `maximum_relative_residual`, `close_pairs`(1e-4 안에서 이웃한 모드. 이들의
형상은 그 공간의 아무 기저), `unstable_static_modes`, 위 안내인 `unloaded_frequencies`가 있습니다.

응력을 주는 정적 해도 저장합니다. `static_displacement`(절점, 3)와 `static_stress`(사면체, 3, 3)이며, `element_order: 2`에서
응력은 요소의 부피 평균입니다. 요약의 `static_state`가 변위와 von Mises 응력의 최댓값과 그 자리를 줍니다. 같은 하중과 정적
지지를 준 [`mechanics.elasticity3d`](mechanics_elasticity3d.md)나 [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md)
문서의 값과 같습니다(그 유형이 받는 문서에서 1e-12 안). 모드 형상에는 크기가 없으므로 응력도 없습니다.

같은 메시에서 문서의 실행과 엔진의 직접 호출은 똑같은 배열을 냅니다. `simcase.solve_prestressed_modes3d(doc, mesh)`는 이미
있는 메시나 되읽은 메시에서 풀고, `simcase.check_prestressed_modes3d`는 `run`이 풀기 전에 거부하는 것을 거부합니다. 다른
형식으로 내보내기는 이 배치를 거부합니다. `fields.npz`를 읽으십시오.

## 검증

[공개된 문제를 문서로 풀기](verification_documents.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

구현 전(2026-12-23)에 정했고 `tests/simcase/test_mechanics_prestressed_modes3d.py`와
`tests/simcase/test_crosscheck_skfem_prestressed_modes3d_documents.py`에 있습니다. Linux, Python 3.12, OpenBLAS 스레드
하나로 쟀습니다. 모두 충족합니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| PM1 | 예제, 그리고 재료 둘에 열·견인력·압력·체적력·다른 정적 지지를 함께 준 문서, 두 요소 차수. 시험이 적은 SI 입력으로 부른 엔진과 비교. 되읽은 메시와 저장된 파일도 | 모든 배열이 같음 | 같음 |
| PM2 | L/b = 20, ν = 0인 봉에 좌굴 하중의 2, −0.5, −0.9배 축력을 준 뒤 양 끝을 고정, b/2 크기 10절점 사면체. 네 ω²를 축력을 받는 양 끝 고정 Timoshenko 보와 비교, 무하중 ω² 대비 | ≤ 1 % | ≤ 0.19 % |
| PM3 | 같은 경우를 b, b/2, b/4로 | 감소, 가장 고운 값 ≤ 1 % | 최대 1.43 %, 0.19 %, 0.07 % |
| PM4 | 롤러로 축 방향을 잡고 40 K 데운 봉과 같은 축응력의 견인력, ω² | ≤ 1e-6 | 6.3e-13 |
| PM5 | `mechanics.buckling3d` 문서가 낸 하중의 바로 아래와 위(×(1 ∓ 1e-6)), 두 요소 차수: 가장 낮은 ω²와 무하중 값의 비 | ≤ 2e-6, 위에서는 거부 | 1.09e-6, 거부 |
| PM6 | 크기 0인 체적력, `element_order: 1`, `mechanics.modes3d`와 비교 | ≤ 1e-9 | 2.2e-13 |
| PM7 | 모든 하중을 준 PM1의 문서를 저장된 메시에서 scikit-fem 12.0.2(자체 열, 정적 응력, K, K_σ, M)와 비교, 여섯 모드 | 진동수 ≤ 1e-8, 형상 ≤ 1e-8 | 1.6e-11, 1.8e-15 |
| PM8 | 예제를 mm·GPa와 m·MPa로 적음 | ≤ 1e-9 | 같음 |
| PM9 | 기존 3D 탄성·모드·좌굴·조화 문서의 바꾸기 전과 후. 손으로 한 번 비교했고 되풀이하는 시험은 없음 | 모든 배열이 같음 | 같음 |
| P6 | 양 끝이 핀인 정사각 축(20 × 20 × 400 mm, ν = 0)의 절반에 50 MPa 인장: 인장이 첫 진동수의 제곱에 더한 양을 P k²/(ρA)와 비교 | ≤ 2 % | 8e-8 |

P6은 같은 날 나중에 등록한 성분별 지지의 기준입니다. 나머지는
`tests/simcase/test_mechanics_prestress_component_supports3d.py`에 있습니다. PM5와 PM6은 정확도가 아니라 일관성 검사입니다. 일부러 넣은 고장 열여섯 가지를 시험했습니다. 정적 지지 무시, 두 벌의
지지 맞바꿈, 하중 빠뜨림과 뒤집음, 요약의 틀린 표시가 그 예입니다. 열다섯에서 시험 파일이 실패했고, `close_pairs`를
비운 것은 놓쳐서 확인을 나중에 더했습니다.

두 경고는 독립 검토 뒤에 더했고 문턱은 쓰기 전에 정했습니다. `mechanics.buckling3d`가 정적 지지에 대해 낸 하중의 0.99배에서는
말이 없고 1.01배에서는 알립니다(두 요소 차수). 불안정한 모드 수는 밀집 고유값 풀이의 개수와 같습니다([엔진 문서](../galerkin/prestressed_modes3d.md#검증)).

## 한계

- 정적 풀이의 지지를 놓으면 그 반력이 일정한 하중으로 남는다고 봅니다(`W-PRESTRESS-SUPPORT-RELEASED`). 놓을 때 응력이
  다시 나뉘는 것은 풀지 않습니다.
- 변형 전 형상 둘레의 감쇠 없는 작은 진동이며 응력은 선형 정적 해입니다. 큰 정적 변위, 접촉, 회전은 다루지 않습니다.
  압력은 방향을 지키며 변형을 따라가지 않습니다.
- 지지는 면의 모든 절점을 잡습니다. [양 끝이 핀인 막대](#양-끝이-핀인-막대)는 대칭 모드만 풀 수 있습니다.
- 크기 한도는 변위 미지수 100,000개, `element_order: 2`에서는 76,000개입니다.
- 등방 상수 재료이며 모든 경계면은 붙어 있습니다. Linux에서 검증했습니다.
