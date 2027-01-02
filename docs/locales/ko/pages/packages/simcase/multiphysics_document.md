# 다중물리 문서: 한 형상 위의 여러 물리와 결합

[English](../../../../../packages/simcase/multiphysics_document.md) | **한국어**

[문서 홈](../../index.md) · [simcase 개요](overview.md) ·
[문서 형식 0.3](document_format.md) · [물리 공급자](providers.md)

*다중물리 문서*는 한 형상 위의 여러 물리 항목, 그 사이의 결합, 받아들인 반복 설정을 담습니다.
문서 하나로 모두 실행합니다. `simcase validate`는 무엇이든 실행하기 전에 항목과 결합을 모두
검사하고, `simcase run`은 결합이 정하는 순서로 물리를 풀고 물리마다 결과 폴더를 하나씩 씁니다.
구현은 [`simcase.multiphysics`](../../../../../../packages/simcase/src/simcase/multiphysics.py)에 있습니다.

이 릴리스의 첫 결합은 정상 상태 온도를 광 모드로 넘깁니다.
`thermal.steady2d` → n(T) → `em.modes2d`.

```json
{
  "openphysics": "0.3/multiphysics.1",
  "name": "Heated slab waveguide",
  "geometry": {"version": 1, "components": {"xs": {"dimension": "2d", "length_unit": "um", "depth": null,
    "domain": {"xmin": -0.5, "xmax": 0.5, "ymin": -1.2, "ymax": 1.2},
    "background": {"material": "clad"},
    "features": [{"name": "core", "type": "rect", "x": -0.5, "y": 0.0, "w": 1.0, "h": 0.22, "material": "core"}]}}},
  "materials": {
    "core": {"refractive_index": 3.48, "thermal_conductivity": "148 W/(m K)",
             "thermo_optic_coefficient": "1.8e-4 1/K", "reference_temperature": "300 K"},
    "clad": {"refractive_index": 1.444, "thermal_conductivity": "1.38 W/(m K)",
             "thermo_optic_coefficient": "1.0e-5 1/K", "reference_temperature": "300 K"}},
  "physics": {
    "heat1": {"type": "thermal.steady2d", "prescribed_temperature": {"bottom": "300 K", "top": "330 K"}},
    "modes1": {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1.55 um", "mode_count": 1,
               "boundary": {"left": "pmc", "right": "pmc", "top": "pec", "bottom": "pec"}}},
  "couplings": {
    "heat_to_optics": {"from": "heat1.temperature", "to": "modes1.temperature", "transfer": "same_mesh"}},
  "mesh": {"element_size": "0.02 um"}
}
```

함께 배포하는 예제는 [`multiphysics_heated_slab.json`](../../../../../../examples/simcase/multiphysics_heated_slab.json)입니다.

```sh
python -m simcase validate examples/simcase/multiphysics_heated_slab.json
python -m simcase run examples/simcase/multiphysics_heated_slab.json -o heated_slab_results
```

## envelope

`couplings`가 있거나 물리 항목이 둘 이상의 종류에 속하는 문서는 다중물리 envelope
`"openphysics": "0.3/multiphysics.1"`을 밝힙니다. 이 envelope는 형식 0.3 위에 놓입니다. 모든 값은
[형식 0.3 규칙](document_format.md)을 따릅니다(차원이 있는 값마다 단위, 등록부 키 이름, `units`
블록 없음). 이 envelope를 모르는 읽기는 형식 검사에서 문서를 거부하므로(`openphysics`에서
`E-FORMAT`) 결합이 소리 없이 버려지지 않습니다.

- `couplings`가 있거나 두 종류의 항목이 있는 `"0.3"` 문서는 `openphysics`에서 `E-FORMAT`이며 써야
  할 envelope를 밝힙니다.
- 한 종류의 항목만 있고 결합이 없는 envelope 문서도 `E-FORMAT`입니다. 이런 문서는 단일 물리 형식
  `"0.3"`으로 씁니다. 문서마다 쓰는 방법은 하나입니다.
- 단일 물리 문서는 바뀌지 않습니다. 계속 `"0.3"`이고 읽기, 슬롯 표, 검증, 결과가 모두 같습니다.

envelope는 바탕 형식과 자기 버전을 밝힙니다. 다중물리 envelope를 나중에 바꾸면 `"0.3/multiphysics.2"`,
바탕 형식이 바뀐 뒤의 envelope는 `"0.4/multiphysics.1"`이 됩니다.

최상위 키: `openphysics name display_units geometry materials physics mesh study results
couplings`. 형상은 버전 1 블록입니다([형상 문서](geometry_document.md)). 물리들은 그 영역과 메시
하나를 함께 씁니다. `results`는 `save_fields`(기본값 true)와 `plots`(기본값 false)를 받고,
`study.type`은 `"single"`(기본값), `"sweep"`, [`"transient"`](#켜고-끄는-전류) 가운데 하나입니다.

## 물리 항목마다 그 종류가 검증합니다

`physics.<이름>` 항목은 그 유형을 맡은 종류가 단일 물리 문서를 읽을 때와 똑같이 읽습니다. 읽기는
항목마다 *뷰*를 만듭니다. 뷰는 공유하는 `geometry`, `mesh`, `results`와 그 항목 하나, 단일 `study`([sweep](#sweep-값-하나-여러-지점)은
지점마다 따로 한 문서이고, [과도 연구](#켜고-끄는-전류)의 열은 그 시각들을 가짐), 그 종류가 읽는 것만 남긴 재료 기록으로 이루어진 `"0.3"` 문서입니다.
다른 물리가 읽는 물성은 뷰에서 뺍니다(그 물리가 검사합니다). 어떤 물리도 읽지 않는 물성은
남겨서 값을 검사하고 쓰이지 않는다고 알립니다(`I-UNUSED-PROPERTY`). 진단은 문서 경로를 그대로
쓰고, 두 뷰가 공유 블록에 대해 같은 진단을 내면 한 번만 알립니다.

재료의 물성 하나만 남긴 뷰는 두 물리가 하나씩 읽는 물성의 짝을 보지 못합니다. 그래서 문서의 재료를 쓴 그대로 한 번 더
검사해, 보통의 균일한 재료가 함께 갖지 않는 물성을 찾습니다(`W-MATERIAL-PAIR`). 코드, 경로, 말은 둘을 다 읽는 단일 물리
문서와 같습니다. 금속의 전기전도도와 플라스틱의 열전도도로 된 사슬은 그 `joule.steady2d` 문서처럼 경고합니다.
[시험](../../../../../../tests/simcase/test_multiphysics_material_pair.py).

뷰 하나로는 그 온도가 다른 항목의 온도와 어울리지 않는 것도 보지 못합니다. 그래서 문서 전체의 온도를 한 번 더 견줍니다
(`W-CELSIUS-AS-KELVIN`, [단일 물리 문서의 규칙](document_format.md#교차-검사와-extent-줄)). 300 K인 벽 옆의 무응력 온도
`27 K`는 그 경로에서 한 번 알립니다. 293 K에서 조립해 77 K로 식히는 부품은 값이 옳아도 알립니다. 값 옆에 `accept`를 적어
옳다고 밝히세요. 적지 않으면 `--strict`는 실행을 멈춥니다.

고체가 4000 K를 넘은 열 항목에는 단독 열 문서처럼 `I-VERY-HOT`을 남기고, 전류로 데우는 항목의 키
(`physics.dc.prescribed_electric_potential`)를 함께 적습니다. 열 항목에서 한 번만 나오고 구조 항목에서 되풀이하지 않으며, 반복,
과도 연구, sweep에서도 같습니다. `thermal.conjugate2d`와 `thermal.conjugate3d`는 단독일 때처럼 여기서도 알리지 않으니, 식히는
부품의 온도는 직접 확인하세요. [시험](../../../../../../tests/simcase/test_multiphysics_missing_warnings.py).

물리 이름은 식별자(문자, 숫자, `_`)입니다. 결합을 지원하는 유형은 2D 영역에서
`electric.steady2d`, `thermal.steady2d`, `thermal.conjugate2d`, `mechanics.thermoelastic2d`, `em.modes2d`, 그리고 `3d` 성분
하나에서 `electric.steady3d`, `thermal.steady3d`, `thermal.transient3d`, `thermal.conjugate3d`, `mechanics.thermoelastic3d`입니다
([3D 성분의 같은 사슬](#3d-성분의-같은-사슬),
[유체가 식히는 부품](#유체가-식히는-부품),
[전류로 뜨거워지는 부품](#전류로-뜨거워지고-유체가-식히는-부품),
[켜고 끄는 전류](#켜고-끄는-전류)). 다른 유형은 `physics.<이름>.type`에서 `E-CONTRACT`를
냅니다. 한 문서는 2D 영역의 물리끼리, 또는 3D 성분 하나의 물리끼리 결합하며 둘을 섞지 않습니다
(`physics`에서 `E-CONTRACT`). 전용 `joule.steady2d`, `joule.temperature2d`, `joule.steady3d`는 단일 물리
문서를 사용합니다.

## 결합

```json
"couplings": {"heat_to_optics": {"from": "heat1.temperature", "to": "modes1.temperature", "transfer": "same_mesh"}}
```

- `from`은 `<물리 이름>.<출력 포트>`, `to`는 `<물리 이름>.<입력 포트>`이며 포트는 종류의
  [manifest](providers.md#내장-종류와-포트)에 있는 것입니다. 결합 하나는 물리량 하나를 한 방향으로
  나릅니다. 양방향 교환은 결합 둘입니다.
- 두 포트의 `quantity`와 `unit` 문자열이 같아야 합니다. 결합은 단위를 바꾸지 않습니다(다르면
  `E-COUPLING-PAIR`).
- 절점 출력은 절점 입력이나 요소 입력으로, 요소 출력은 요소 입력으로 갑니다. 절점 필드가 요소
  입력으로 가면 받는 종류가 삼각형마다 세 절점 값의 평균(P1 평균)을 씁니다.
- `transfer`는 `"same_mesh"`입니다. 한 메시 위의 항등 전달(`galerkin.coupling.transfer`)이며, 절점과
  요소(삼각형, 또는 3D 성분의 4절점 사면체)의 `MeshSignature`가 정확히 같고 요소마다 영역도 같아야
  합니다. 유체의 흐름이 준 온도라면 양쪽이 저마다 메시의 고체 부분을 떼고, 그런 항목으로 가는 전류의 열이라면 도체를 뗍니다. 서로 다른 메시 사이의 투영은 나중에 따로 승인할 전달입니다.
- `combine: "single"` 입력은 결합을 많아야 하나 받고, `"sum"`은 들어오는 결합의 필드를 모두 더합니다.
- 물리는 자기 자신과 결합하지 않습니다.

### 실행 전 검증

`simcase validate`는 실행 전에 다음을 모두 알리고, 결합이나 물리의 이름과 바꿀 것을 밝힙니다.

| 문제 | 코드와 경로 |
|---|---|
| 문서에 없는 물리 이름이나 포트 이름 | `couplings.<이름>.from` / `.to`에서 `E-CONTRACT`, 있는 물리나 포트를 나열 |
| `from`에 입력, `to`에 출력 | `couplings.<이름>.from` / `.to`에서 `E-CONTRACT` |
| 종류가 저장하지만 이 릴리스에서 결합하지 않는 출력(`thermal.steady2d`는 `heat_flux`가 아니라 `temperature`를 결합) | `couplings.<이름>.from`에서 `E-CONTRACT` |
| 물리량, 단위, 위치가 맞지 않음 | `couplings.<이름>`에서 `E-COUPLING-PAIR` |
| `single` 입력으로 들어오는 두 번째 결합 | `couplings.<이름>.to`에서 `E-CONTRACT`, 이미 있는 결합을 밝힘 |
| 자기 결합 | `couplings.<이름>`에서 `E-CONTRACT` |
| `same_mesh`가 아닌 전달 | `couplings.<이름>.transfer`에서 `E-CONTRACT` |
| 두 물리가 서로 다른 메시를 만들 `same_mesh` 결합 | `couplings.<이름>.transfer`에서 `E-CONTRACT`, 한 물리가 읽지 않는 `mesh` 키를 밝힘 |
| 모든 영역을 푸는 종류에 넣은 `thermal.conjugate2d`나 `thermal.conjugate3d` 항목의 온도 | `couplings.<이름>`에서 `E-CONTRACT` |
| 같은 항목의 온도 없이 이은 `thermal.conjugate3d` 항목의 `interface_force` | `couplings.<이름>`에서 `E-CONTRACT` |
| `thermal.conjugate3d` 항목에 열을 주면서 다른 항목에도 주거나 온도를 되받는 `electric.steady3d` 항목 | `couplings.<이름>`에서 `E-CONTRACT` |
| 받아들인 반복이 없는 순환 | `study.loops`에서 `E-COUPLING-CYCLE`, 제안하는 반복 항목과 함께 |
| `temperature` 입력이 결합됐는데 열광학 모델이 없는 광학 재료 | `materials.<이름>`(라이브러리 재료는 `physics.<이름>`)에서 `E-PROPERTY-MISSING` |

두 메시는 만들어진 뒤 한 번 더 비교합니다. `simcase run`은 메시가 다른 결합을
거부하고(`couplings.<이름>: same_mesh needs one mesh, …`) 보간하지 않습니다. 지금
`thermal.steady2d`와 `em.modes2d`는 같은 형상과 `mesh` 블록에서 똑같은 메시를 만듭니다. 단
`mesh.grading`(`em.modes2d`의 방사형 등급)은 열 종류가 읽지 않습니다. 그래서 둘 사이의 `same_mesh`
결합은 `mesh.grading`을 거부하고, 둘 다 읽는 `mesh.controls`로 메시를 조절합니다.

## 직류 전기전도 → 줄 발열 → 열팽창

[줄 발열 스트립 예제](../../../../../../examples/simcase/multiphysics_joule_thermoelastic_strip.json)는
이름이 있는 재료 영역으로 구성된 하나의 평면 2D 성분과 온도 독립 전도도를 사용합니다.
두 연결은 다음 순서로 실행됩니다.

| 출발 | 도착 | 장 |
|---|---|---|
| `dc.joule_power_density` (`electric.steady2d`) | `heat.heat_source_density` (`thermal.steady2d`) | 각 삼각형에서 일정한 줄 발열 밀도, W/m³ |
| `heat.temperature` (`thermal.steady2d`) | `structure.temperature` (`mechanics.thermoelastic2d`) | 절대온도, 노드당 한 값, K |

두 입력에는 각각 `same_mesh` 연결 하나를 사용합니다. 열 솔버가 전달받은 요소 값을
체적 열원으로 직접 적분합니다. 열 경계 조건은 열 항목에 작성하고 줄 발열을 연결했으면
그 항목의 `heat_source_density`는 생략합니다. 구조 항목은 노드 온도와 자체
`stress_free_temperature`, 구조 구속, 재료 열팽창 계수를 사용합니다. 정적 해석에서
전달받은 온도를 고정하고 변위·응력과 함께 저장합니다. 이 연결을 쓸 때 열 경계 조건과
열원은 열 항목에 둡니다. 독립 열탄성 문서는 자체 열 해석 단계를 계속 풉니다.

```sh
simcase validate examples/simcase/multiphysics_joule_thermoelastic_strip.json
simcase run examples/simcase/multiphysics_joule_thermoelastic_strip.json -o joule-strip
```

스트립 길이 L, 전압차 V, 전기전도도 σ, 열전도도 k에 대해 발열 밀도는 q = σ(V/L)²,
온도 상승은 ΔT(x) = q x(L − x)/(2k)입니다. 횡방향으로 구속된 평면 변형률 해는
u_y = σ_xx = σ_xy = 0, du_x/dx = α(1 + ν)ΔT/(1 − ν),
σ_yy = σ_zz = −EαΔT/(1 − ν)입니다.
요소 크기 0.1, 0.05, 0.025 mm에서 최대 노드 온도 오차는 0.00503, 0.00146,
0.000316 K, 최대 변위 오차는 1.54e-10, 4.17e-11, 1.01e-11 m였습니다.
요소 중심의 평면 내 최대 응력 오차는 23.1, 11.4, 6.31 kPa였습니다. 전기 발열,
조립된 열원, 외부로 빠져나간 열은 각각 20 W/m(예제 깊이에서 4 mW)였습니다.
두 재료를 사용한 별도 사례에서는 요소별 발열, 노드 열하중, 온도, 변위, 응력을
기존 전용 줄 발열 및 처방 온도 열탄성 솔버와 비교합니다.
[검증 시험](../../../../../../tests/simcase/test_multiphysics_joule_thermoelastic.py).
0.1 mm 메시에서 scikit-fem 12.0.2로 독립 조립한 결과와의 최대 차이는 온도 5.7e-14 K,
변위 7.3e-23 m, 평면 내 응력 4.8e-9 Pa였습니다.

점으로만 닿은 도체는 전기 항목에서 `W-CONTACT-WITHOUT-AREA`로 경고합니다. [전기 단독 문서](electric_joule.md#점으로만-닿은-도체)와
같습니다. 전류가 요소에 비해 급하게 꺾이는 것도 2D와 3D 모두 전기 항목에서 `W-CURRENT-RESOLUTION`으로
경고합니다([언제](electric_steady3d.md#전류에-비해-거친-메시)).

3D에서는 물체가 모서리나 꼭짓점으로만 열을 넘길 때 열 항목도 `W-CONTACT-WITHOUT-AREA`로 경고합니다
([언제](thermal_steady3d.md#모서리나-꼭짓점으로만-닿은-물체)).

메시가 전류의 열에 비해 너무 굵으면 열 항목에서 경고합니다.
[`joule.steady2d`](thermal_regions2d.md#얇은-층에서-생기는-열)가 자기 열에 대해 경고하는 것과 같습니다:
`physics.<heat>.heat_source_density`의 `W-SOURCE-RESOLUTION`(`the coupled heat source in region …
bends the temperature by …`)이며, 숫자와 권하는 요소 크기는 같은 문제의 `joule.steady2d` 문서와
같습니다. `physics.<heat>.accept`로 인정합니다. 두께에 요소가 하나인 1 mm 스트립은 가운데가
11 % 더 뜨겁게 나오고 경고합니다. 예제의 0.1 mm에서는 경고하지 않습니다. 반복 고리에서는 마지막
풀이에 대한 경고입니다. 이 검사는 대류와 열유속을 압니다. `radiation`, `natural_convection`,
`enclosure_radiation`이 있는 변의 모서리는 정해진 온도의 변처럼 빼고, 전도도가 온도에 따라
달라지거나 축대칭 풀이면 검사하지 않습니다.
[시험](../../../../../../tests/simcase/test_multiphysics_chain2d_source_resolution.py).

## 3D 성분의 같은 사슬

[두 벽 사이에 잡힌 막대](../../../../../../examples/simcase/multiphysics_joule_thermoelastic_bar3d.json)는
위 사슬을 `3d` 성분 하나에서, 4절점 사면체로 푼 것입니다.

| 출발 | 도착 | 장 |
|---|---|---|
| `dc.joule_power_density` ([`electric.steady3d`](electric_steady3d.md)) | `heat.heat_source_density` ([`thermal.steady3d`](thermal_steady3d.md)) | 각 사면체에서 일정한 줄 발열 밀도, W/m³ |
| `heat.temperature` (`thermal.steady3d`) | `structure.temperature` ([`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md)) | 절대온도, 노드당 한 값, K |

구성원마다 자기 종류가 풉니다. 공유하는 형상과 `mesh` 블록으로 그 종류가 만드는 메시에서, 단일 물리
문서일 때와 같은 검사·알림·한도로 풉니다. 장을 넘기기 전에 세 메시를 정확히 견줍니다(절점, 사면체,
사면체마다의 영역). 보간은 하지 않습니다.

- 열 항목은 사면체마다의 와트를, 적어 준 `heat_source_density`가 가던 자리에 받습니다. 경계 조건은
  `thermal.steady3d` 문서처럼 적고, 자기 `heat_source_density`는 적지 않습니다(`E-CONTRACT`).
- 구조 항목은 노드 온도를 받고 열을 풀지 않습니다. 열 풀이의 키(`prescribed_temperature`,
  `inward_heat_flux`, `convection`, `heat_source_density`)는 거부합니다(`give heat inputs on the coupled
  thermal.steady3d entry`). 결과는
  `mechanics.thermoelastic3d-coupled-result-v1`, 배치는 `thermoelastic3d-coupled-p1-node-tet-regions-v1`
  입니다. 그 종류 자체의 결과에서 열 풀이가 만드는 배열을 뺀 것이고, 온도는 받은 값입니다. 들어오는
  결합이 없으면 그 항목은 자기 열을 풀고 그 종류의 평소 결과를 냅니다. 재료의 `orthotropic` 기록은 구조
  항목만 읽습니다. `element_order` 2는 구조를 [10절점 사면체로](#10절점-사면체로-푸는-구조) 풉니다. 단독 문서에 그것을 권하는
  `W-P1-LOCKING`은 여기서는 더 작은 요소만 말합니다.
- 열에서 되돌아오는 연결이 없으면 전류의 열은 한 방향이고 전도도는 상수입니다. 온도를 되돌려 연결하면 전기 전도도가 온도를
  따를 수 있습니다([아래](#온도를-따르는-전도도)). `thermal_conductivity`의 모델이나 온도 표는 2D 영역에서처럼 거부하고,
  참조로 이름만 적은 표(`"thermal_conductivity": "physmat:…"`)도 거부합니다.
- 전류의 열에 견주어 메시가 너무 거칠면 열 항목에서 알립니다. [`joule.steady3d`](joule_steady3d.md#한계)가
  자기 열에 대해 알리는 것과 같습니다: `physics.<heat>.heat_source_density`에서 `W-SOURCE-RESOLUTION`
  (`the coupled heat source in region … bends the temperature by …`). `physics.<heat>.accept`로 확인합니다.
  이 검사는 `joule.steady3d`에 있는 것, 곧 대류와 열유속만 압니다. `radiation`, `natural_convection`,
  `enclosure_radiation`이 걸린 면의 모서리는 검사에서 빼고, `thermal_conductivity`가 방향마다 값을 가지면
  검사하지 않습니다.
- 그 검사가 아무 말도 하지 않으면 `thermal.steady3d` 문서처럼 열 항목을 2차 요소로 한 번 더 풉니다. 물체나 어느 영역의 가장 높거나 낮은 온도가
  3.5 % 넘게 틀리면 `physics.<heat>`에서 `W-HEAT-RESOLUTION`으로 알립니다. 잘 안 통하는 판 위의 작은 칩이 그렇습니다.
  같은 열을 적어 준 문서와 같은 숫자를 냅니다. [한도](thermal_steady3d.md#메시-검사)도 같습니다. 복사, 자연 대류, 방향마다 다른
  전도도가 있으면 검사하지 않고(`I-HEAT-RESOLUTION-SKIPPED`), 사면체 90,000개를 넘어도 검사하지 않습니다(`W-CHECK-FAILED`). 열 항목의
  `check_resolution: false`로 끕니다. 반복은 마지막 풀이에서 한 번 검사합니다. [과도 연구](#켜고-끄는-전류)의 열과 유체가 식히는
  부품의 열은 단독일 때처럼 검사하지 않습니다.

```sh
simcase validate examples/simcase/multiphysics_joule_thermoelastic_bar3d.json
simcase run examples/simcase/multiphysics_joule_thermoelastic_bar3d.json -o joule-bar
```

예제는 20 × 10 × 5 mm 막대의 길이 방향으로 0.1 V를 걸고 양끝을 300 K로 두며, 양끝과 두 옆면에 롤러를 둔
것입니다(σ = 1e5 S/m, k = 10 W/(m K), E = 200 GPa, ν = 0, α = 1.2e-5 1/K). 전류는 25 A, Joule 전력은
2.5 W입니다. 온도 상승은 σV²x(L − x)/(2kL²), 가운데에서 12.5 K이고, 각 벽은 EαA·σV²/(12k) = 1000 N으로
되밉니다. 예제의 요소 크기 1.25 mm에서는 997.7 N이 나옵니다.

검사 MC1~MC7은 사슬을 쓰기 전에 고정했습니다
([`tests/simcase/test_multiphysics_chain3d.py`](../../../../../../tests/simcase/test_multiphysics_chain3d.py);
Linux x86-64에서 2026-12-30에 잼; 측정 열은 관찰값이고 게이트는 기준 열). 막대는 예제의 것을 z 방향으로
둔 것이고, h = 2.5, 1.25, 0.625 mm, extrude 경로(사면체 768, 6,144, 49,152개)와 meshloom 경로(637, 3,690,
23,832개)입니다.

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| MC1 묶음 Joule 유형 | 전기·열 구성원 대 형상·재료·조건·메시 블록이 같은 `joule.steady3d` 문서. 두 경로, 세 크기, 그리고 두 재료 두 층의 막대(사면체 6,528개) | 전위, Joule 전력 밀도, 온도의 SHA-256이 같음. 노드·사면체 수와 단자 전류가 같음 | 여섯 모두 같고, 두 재료에서도 같음 |
| MC2 묶음 열응력 유형 | 열·구조 구성원 대 같은 와트를 균일한 `heat_source_density` 하나로 준 `mechanics.thermoelastic3d` 문서. 두 경로, 세 크기, 두 재료, 그리고 2.5 mm 두 경로의 `orthotropic` 기록 | 온도 ≤ 1e-12 K. 변위 ≤ 가장 큰 값의 1e-12. 응력 ≤ 가장 큰 값의 1e-9(두 재료는 영역마다 열원 하나로: 1e-10 K, 1e-10, 1e-9) | 1.1e-13 K, 5.4e-15, 1.6e-14(두 재료: 5.7e-14 K, 2.0e-15, 6.7e-15. orthotropic: 5.7e-14 K, 3.3e-15, 5.0e-15). 비트 단위는 아님: 묶음 유형은 풀이에 수 하나를, 사슬은 사면체마다 값을 넘김 |
| MC3 균일 막대에서 정확 | 두 경로, 세 크기 | 전위가 직선의 1e-12 V₀ 안. Joule 전력 밀도 1e-10 안. 25 A가 1e-9, 2.5 W가 1e-11 안. 생성 열과 나가는 열이 전력의 1e-10 안 | 여섯 모두 통과 |
| MC3 두 벽 사이의 반력 | EαAσV²/(12k) = 1000 N. 두 경로 | 오차가 줄어듦. 마지막 두 크기의 차수 ≥ 1.5 | extrude 15.6, 3.91, 0.977 N(차수 2.00). meshloom 10.5, 3.53, 1.04 N(차수 1.77) |
| MC3 한쪽 끝 대류, 롤러 여섯 | z = 0은 300 K, z = L은 hL/k = 1로 300 K에 대류, ν = 0.3, 모든 면에 롤러(일축 변형: 어디서나 σ_zz = −Eα·평균(θ)/(1 − 2ν) = −125 MPa). extrude 경로 | 오차가 줄어듦. 마지막 두 크기의 차수: 온도 ≥ 1.5, 변위 ≥ 1.5, 응력 ≥ 0.9. 0.625 mm에서 σ_zz의 부피 평균이 1e-3 안 | 온도 6.1e-3, 1.3e-3, 3.8e-4(가장 큰 상승 대비; 차수 1.76). 변위 1.4e-2, 1.2e-3, 2.5e-4(2.32). 응력 0.109, 0.056, 0.028(0.99). 평균 σ_zz 6.2e-3, 1.6e-3, 3.9e-4 |
| MC4 공유 층 | 세 구성원 문서 | `galerkin.coupling.transfer` 호출 둘: 사면체마다 W/m³, 그다음 노드마다 K. 기록마다 `mesh_signature` `match`와 `max_abs_difference` 0. `conservation_residual`은 와트에서 0, 온도에서 null | 적은 대로 |
| MC5 거부 | 문서 23개, 그리고 다른 메시를 만들거나 영역 이름을 달리 붙이는 구성원 | 코드, 경로, 문구. 메시를 만들기 전 | 23/23, 그리고 둘 다 |
| MC6 경고 | 두 경로의 거친 막대, ν = 0과 0.49: 사슬 대 두 묶음 유형 | 사슬의 문서가 두 유형의 경고 코드(`W-SOURCE-RESOLUTION`, `W-P1-LOCKING`)를 모두 가짐. 0.625 mm에서는 두 유형에 없는 경고가 없음. 검토 뒤 추가: 복사하는 면으로 나가는 열이나 방향마다 다른 전도도에는 `W-SOURCE-RESOLUTION`이 없고, `W-P1-LOCKING`은 결합된 항목이 거부하는 키를 권하지 않음 | 넷 모두 같은 코드. 0.625 mm에서는 없음. 추가한 세 검사 통과 |
| MC7 한도, 파일, 훅 | 사슬과 구성원 자체 문서의 `mesh.element_count_limit`. 저장한 결과. 같은 문서를 두 번 실행. 구조 항목에 0 K 아래 온도를 줌. 들어오는 결합이 없는 구조 항목 | 같은 코드, 경로, 문구. 폴더, 식별자, 배열. 두 실행의 알림이 같고 뷰는 그대로. 그 항목에서 `E-DOMAIN`. 그 종류 자체의 결과와 비트 단위로 같음 | 적은 대로 |

양끝이 고정 온도이면 extrude 경로에서 이 막대의 노드 온도가 포물선의 P1 보간이라서, 온도의 차수는 한쪽 끝을
대류로 두고 잽니다.

## 온도를 따르는 전도도

3D 사슬은 전류와 열 사이를 양쪽으로도 돌 수 있습니다. 두 번째 연결이 온도를 전기전도로 되돌리고, 그 온도가 전기
전도도를 정합니다.

| 출발 | 도착 | 장 |
|---|---|---|
| `heat.temperature` (`thermal.steady3d`) | `dc.temperature` (`electric.steady3d`) | 절대온도, 노드당 한 값, K. 사면체의 σ는 네 노드의 평균 온도에서 계산 |

그러면 `dc`와 `heat`가 순환을 이루므로 [받아들인 반복](#풀이-순서와-반복)이 있어야 합니다. 구조는 순환에 들지 않습니다.
반복이 끝난 온도로 한 번만 풉니다. 위 막대의 문서에서 다음이 바뀝니다.

```json
"materials": {"alloy": {"electrical_conductivity": {
    "model": "linear_resistivity", "reference_conductivity": "1e5 S/m", "reference_temperature": "300 K",
    "resistivity_temperature_coefficient": "0.004 1/K", "valid": {"temperature": ["200 K", "600 K"]}}, "…": "…"}},
"physics": {"dc": {"type": "electric.steady3d", "initial_temperature": "300 K",
                   "prescribed_electric_potential": {"left": "0.2 V", "right": "0 V"}}, "…": "…"},
"couplings": {"feedback": {"from": "heat.temperature", "to": "dc.temperature", "transfer": "same_mesh"}, "…": "…"},
"study": {"type": "single", "loops": [
  {"physics": ["dc", "heat"], "method": "fixed_point",
   "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": "1e-6 K"},
   "max_iterations": 30, "relaxation": 0.5}]}
```

- **전도도**는 `linear_resistivity` 모델 σ(T) = σ₀ / (1 + α (T − T₀))이거나 이름으로 적은 physmat 표
  (`"physmat:copper_vs_temperature"`)입니다. 둘 다 [`joule.steady3d`](joule_steady3d.md#온도-의존-전도도)가 읽는 그대로
  읽습니다. 문서의 다른 재료는 상수를 써도 됩니다. 표는 점 사이에서 1/σ를 선형으로 읽습니다. CAD 연구의 표는 σ를
  선형으로 읽습니다. 두 점 사이에서 둘은 다릅니다. `physmat:copper_vs_temperature`에서는 가장 클 때 1.6 %이고, 400 K와
  500 K 점 사이의 450 K에서입니다. 여기서는 어느 규칙도 바꾸지 않았습니다.
- 전기 항목의 **`initial_temperature`**는 그 항목이 반복 안에 있으면 반드시 적고, 이 연결이 없으면 거부합니다. 첫 전기 풀이가 이 온도에서
  전도도를 계산합니다. 한 전압에 정상 상태가 여럿이면 반복이 어느 쪽으로 갈지를 이 값이 정합니다. 보통 식은 물체의
  온도를 씁니다. 열 항목이 전기 항목에서 아무것도 되받지 않으면 반복이 없습니다. 이때는 열을 먼저 풀므로 시작값이 필요 없고,
  적혀 있으면 검사한 뒤 쓰이지 않는다고 알립니다(`I-UNUSED-PROPERTY`). 이 연결을 검토하기 전에는 거기서도 필수였습니다. 아래
  검사를 등록한 뒤에 바꾼 것입니다.
- **전기 결과**에는 `evaluation_temperature`(K, 노드마다)가 더해집니다. 전도도를 계산한 온도이고, 열 결과의 온도와 많아야
  반복의 tolerance만큼 다릅니다.
- **경고**는 항목마다 자기 종류의 것과, 같은 문제의 `joule.steady3d` 문서가 전류와 열을 함께 보고 내는 것입니다. 모두 마지막
  풀이의 것입니다: `W-SOURCE-RESOLUTION`,
  `W-CONDUCTIVITY-RESOLUTION`, `W-THERMAL-RUNAWAY`(`physics.<dc>.prescribed_electric_potential`). 열 항목은 `W-HEAT-RESOLUTION`을 한 번
  더합니다. 열폭주는 반복이 수렴했을 때 한 번 검사합니다. `radiation`, `natural_convection`, `enclosure_radiation`이 있거나 열전도도가 방향마다 다르면
  검사하지 않습니다.

### 정상 상태가 없을 때(열폭주)

온도가 오르면 전도도도 오르는 재료(α < 0)에서는 열이 전류를 키우므로, 어떤 전압부터는 정상 상태가 없습니다. 그런 실행은
결과도 파일도 없이 다음 둘 가운데 한 이름으로 끝납니다.

- `materials.<m>.electrical_conductivity.valid.temperature`의 `E-OUTSIDE-VALID`(physmat 표는 그 전도도 자리의
  `E-DOMAIN`): 반복 도중 온도가 모델이 맞는 범위를 벗어났습니다.
- `study.loops`의 `E-LOOP-DIVERGED`: `max_iterations`에 닿았습니다. 온도 변화가 아직 줄고 있었는지(`max_iterations`를
  늘리라고 어림값과 함께 말함), 커지고 있었는지(너무 뜨겁게 시작했거나 정상 상태가 없는 전압일 수 있다고 말함)를 알려 줍니다.

**앞의 것은 열폭주의 증거가 아닙니다.** 답이 범위 안에 있어도 반복 한 번이 지나쳐 범위를 벗어날 수 있습니다. 아래 막대에 α > 0,
1 V, 900 K까지 맞는 모델이면 답은 880 K인데, relaxation 0.5에서는 한 반복이 925 K에 닿아 거부되고 0.3에서는 수렴합니다.
α < 0이고 한계 전압의 0.9배일 때 450 K에서 relaxation 1로 시작하면 거부되고, relaxation 0.5로 하거나 300 K에서 시작하면
수렴합니다. 그러니 먼저 `relaxation`을 낮추거나 식은 물체의 온도에서 시작하십시오. 온도가 오를 때 내려가기만 하는 전도도는
전압이 정해져 있으면 폭주하지 않으며, 그때는 글도 폭주를 말하지 않습니다.

그 전압 가까이에서는 반복이 많이 필요하고, 굵은 메시는 끝나는 전압을 옮깁니다. 아래 막대에 정상 상태가 끝나는 전압의
0.99배를 걸면 2.5 mm 메시는 답을 찾지 못하고, 1.25 mm 메시는 227.5 K, 0.625 mm 메시는 216.8 K 오른 답을 냅니다. 닫힌
해는 214.7 K입니다. 거기서는 경고가 없다고 안심할 수 없습니다. 그 전압의 0.98배에서 1.25 mm 메시는 온도 상승이 2.2 %, 전류가
3.2 % 크게 나오는데 아무 말도 하지 않습니다. `W-SOURCE-RESOLUTION`이 말하는 값도 거기서는 작습니다. 0.99배에서 1.8 %라고 하지만
실제로는 상승이 5.9 %, 전류가 15 % 큽니다.

**tolerance는 오차가 아닙니다.** 두 풀이를 한 번 돌면 온도 변화의 G′배가 되돌아오고, 정상 상태가 끝나는 곳에서 G′는 1입니다. 변화
r에서 멈춘 반복은 정상 상태에서 약 r·G′/(1 − G′)만큼 떨어져 있습니다. 막대의 한계 전압의 0.9배에서는 0.8 r, 0.98배에서는 3.9
r입니다. tolerance가 느슨하면 그 메시에 정상 상태가 없는 곳에서 멈출 수도 있습니다. 0.992배, 1.25 mm에서 1 K면 524.8 K에서
끝나고, 0.3 K면 답을 찾지 못합니다. 실행은 마지막 두 변화에서 G′를 읽어, 남은 거리가 tolerance의 세 배와 온도 상승의 천분의 일을
모두 넘으면 그 값을 말합니다(`physics.<dc>.prescribed_electric_potential`의 `W-THERMAL-RUNAWAY`). 처음 잰 변화에서 바로 멈춘
반복에는 이 어림이 없고, 온도가 오를 때 내려가기만 하는 전도도에는 필요가 없습니다(남은 거리가 r보다 작습니다). 원하는 정확도보다 훨씬 작은 tolerance를, 이를테면 제안하는 1e-6 K를 쓰십시오.

### 거부

모두 메시를 만들기 전에 거부합니다.

| 문제 | 코드와 경로 |
|---|---|
| 연결 없이 전도도 모델이나 표 | 전과 같이 `materials.<m>.electrical_conductivity`에서 `E-CONTRACT` |
| 연결 없이 `initial_temperature` / 반복인데 그 값이 없음 | `physics.<dc>.initial_temperature`에서 `E-CONTRACT` / `E-KEY-MISSING` |
| 연결은 있는데 모든 전도도가 상수 | `couplings.<이름>.to`에서 `E-CONTRACT` |
| 연결은 있는데 받아들인 반복이 없음 | `study.loops`에서 `E-COUPLING-CYCLE`, 더할 항목과 함께 |
| `dc.joule_power_density`로 판정하는 반복 | `study.loops[i].tolerance.port`에서 `E-CONTRACT`: 완화하지 않는 장이라 잔차가 없음 |
| (이 전류의 열이 그 항목으로 가지 않을 때, [갈 때는 받음](#전도도가-온도를-따르는-식힌-도체)) `thermal.conjugate3d` 항목의 온도(고체만의 온도) | `couplings.<이름>`에서 `E-CONTRACT` |
| 시작, 고정, 주변 온도가 모델의 범위 밖 | 그 값에서 `E-OUTSIDE-VALID`(physmat 표는 `E-DOMAIN`) |

이 연결은 3D 성분에만 있습니다. `electric.steady2d`에는 온도 입력이 없습니다. Studio의 다중물리 쪽이 이런 문서를
실행합니다([반복이 있는 3D 사슬](workspace.md#반복이-있는-3d-사슬)).

### 검사

코드를 쓰기 전에 고정했습니다
([`tests/simcase/test_multiphysics_chain3d_feedback.py`](../../../../../../tests/simcase/test_multiphysics_chain3d_feedback.py);
Linux x86-64에서 2027-01-01에 잼). 막대는 z 방향으로 20 × 10 × 5 mm이고 양끝이 300 K, 옆면은 단열입니다.
σ₀ = 1e5 S/m, k = 10 W/(m K), 0.2 V, α = ±0.004 1/K, h = 2.5, 1.25, 0.625 mm입니다. θ = T − 300 K이고 전류 밀도 j가 막대를
따라 일정하면 k θ″ = −j²(1 + αθ)/σ₀입니다. 그래서 모든 점에서 (k/σ₀)(θ + αθ²/2) = φ(V − φ)/2입니다. α > 0이면
p = atan((V/2)√(ασ₀/k))로 j = (2p/L)√(kσ₀/α), θ의 평균은 (tan p/p − 1)/α입니다. α < 0이면 atanh와 tanh가 대신하고, 정상
상태는 V\*² = 4k/(σ₀|α|), 곧 0.3162 V에서 끝납니다.

| 검사 | 기준 | 측정 |
|---|---|---|
| TF1 모든 노드의 온도, extrude 경로, 가장 큰 상승 대비 | 0.625 mm에서 ≤ 1e-3. 마지막 차수 ≥ 1.8 | α > 0: 6.5e-4, 1.6e-4, 3.9e-5(차수 2.01). α < 0: 2.0e-3, 5.1e-4, 1.3e-4(2.00) |
| TF2 전류, extrude 경로 | ≤ 1e-3. 마지막 차수 ≥ 1.8 | 1.8e-3, 4.6e-4, 1.1e-4(2.00). 2.3e-3, 5.7e-4, 1.4e-4(2.00) |
| TF3 두 벽이 구조를 미는 힘, extrude 경로 | ≤ 5e-3. 마지막 차수 ≥ 1.5 | 1.6e-2, 4.0e-3, 1.0e-3(2.00). 1.4e-2, 3.5e-3, 8.8e-4(2.00) |
| TF4 같은 셋을 meshloom 경로에서 | 오차가 줄어듦. 마지막 차수 ≥ 1.5. ≤ 5e-3 | 0.625 mm에서 가장 큰 오차 1.3e-3. 차수 1.62, 1.76, 1.77과 1.87, 1.79, 1.78 |
| TF5 네 옆면을 대류로 식히는 물체(h = 20 W/(m² K), k = 400 W/(m K), α < 0): θ(1 − \|α\|θ) = c, 한계 전압의 0.9배와 0.99배 | ≤ 2e-3, ≤ 1e-2 | 1.5e-4, 2.8e-4 |
| TF6 `joule.steady3d` 문서와 비교, 두 경로, 재료 하나와 둘 | 온도 1e-7 K. 전위 1e-9 V₀. 열 1e-8 | 8.4e-10 K. 8.3e-12. 7.1e-11 |
| TF7 같은 메시에서 CAD 연구의 `solve_joule3d_coupled`와 비교, 모델을 0.05 K마다 적은 표로 | 1e-5 K. 전류 1e-7 | 5.9e-7 K. 1.2e-8 |
| TF8 전기 전력, Joule 전력, 받은 열, 나간 열. relaxation 1과 0.5 | 1e-10 | 5.1e-15 |
| TF9 relaxation 0.3, 0.5, 1 | 서로 1e-7 K 안 | 4.6e-11 K |
| TF10 α = 0 대 한 방향 사슬 | 1e-12 | 정확히 같음 |
| TF11 연결이 없는 문서. 구조 풀이 | 비트 단위로 같음. 한 번 | 함께 제공하는 예제 11개의 저장 배열과 요약이 같음(Haswell 커널로도). 한 번 |
| TF12 공유 층 | `relaxed_sweeps` 호출 하나, 모든 연결은 `transfer`로 | 적은 대로 |
| TF13 두 재료를 이은 막대(하나는 상수) 대 1차원 적분: 온도 | ≤ 1e-3. 마지막 차수 ≥ 1.8 | 1.4e-3, 2.7e-4, 8.1e-5. 차수 2.33, 1.73: **등록 미달(registered, not met): 1.73 < 1.8** (단언하지 않음. 오차는 기준 안) |
| TF13 같은 막대의 전류 | ≤ 1e-3. 마지막 차수 ≥ 1.8 | 1.1e-3, 2.7e-4, 6.8e-5(2.00) |
| TF14 제안하는 반복(1e-6 K, 30회, 0.5)을 0.9 V\*와 0.99 V\*에서 | 조언이 맞고, 횟수를 늘리면 끝남 | 1.25 mm에서 56회와 589회. 30회에서는 "still falling"과 어림값(70, 그리고 모자란 305)을 말하고, 늘리면 끝남. 처음에는 relaxation 0.5에서만 맞았음: 0.01이면 멀쩡한 전압을 끝에 가깝다고 말했음. 검토 뒤로는 그 판단에서 relaxation을 뺌: 0.3 V\*, 0.01에서 어림은 1,941회(α = 0)와 1,986회(α < 0), 실제로는 1,617회와 1,657회 |
| 정상 상태 없음: 막대와 식히는 물체, 한계의 1.05배 | 모든 메시에서 결과 없이 이름 있는 오류 | 여섯 모두 `E-OUTSIDE-VALID` |
| 기록(게이트 아님): 막대, 1.01 V\* | | 세 메시 모두 답이 없음 |

TF13은 결과를 본 뒤 0.3125 mm에서 한 번 더 쟀습니다(관찰값): 2.0e-5, 0.625 mm에서의 차수 2.04. 가장 큰 오차는 두 재료가
만나는 면에 있습니다.

한계: 정상 상태만, 한 메시에서만 풉니다. 반복은 온도만으로 판정하므로 σ는 |dσ/dT| × 위의 오차까지 맞고, tolerance까지가 아닙니다. 구성원마다 자기
메시를 만듭니다.

## 유체가 식히는 부품

`thermal.conjugate3d` → `mechanics.thermoelastic3d`는 흐르는 유체가 식히는 고체의 온도([공액 열전달](conjugate_heat.md))를
그 열응력에 넘깁니다. `3d` 성분 하나에서, 한 방향입니다.

```json
"couplings": {"expansion": {"from": "cooling.temperature", "to": "structure.temperature", "transfer": "same_mesh"}}
```

[냉각판](../../../../../../examples/simcase/multiphysics_cold_plate3d.json)은 10 × 4 × 1 mm 알루미늄 판입니다. 바닥으로
1000 W/m²가 들어오고 위로 공기가 0.2 m/s로 흐르며, 길이 방향으로 잡혀 있습니다.

```sh
simcase validate examples/simcase/multiphysics_cold_plate3d.json
simcase run examples/simcase/multiphysics_cold_plate3d.json -o cold-plate
```

약 20초 걸립니다. 판은 공기의 300 K보다 평균 38.2 K 높고, 양 끝은 248.6 N으로 밉니다. 손으로 계산하면
Eα·(평균 상승)·A = 69 GPa × 23.6e-6 1/K × 38.16 K × 4 mm² = 248.6 N입니다. 이 관계는 모든 메시에서 성립하며, 평균 상승
자체는 0.4 mm에서 37.5 K입니다.

- **구조는 고체 영역만입니다.** 재료가 `dynamic_viscosity`를 주면 유체입니다. 열 항목의 규칙 그대로입니다. 양쪽이 저마다
  자기 메시에서 고체 부분을 떼고(`galerkin.conjugate_heat3d.region_submesh_3d`), `same_mesh`가 두 부분의 절점, 사면체, 영역을
  정확히 견줍니다. 보간은 없습니다. 결합의 기록은 `regions`에 고체의 이름을 적습니다.
- **재료.** 고체는 모든 열응력 문서처럼 E, ν, α를 줍니다. 유체에는 필요 없습니다. 유체의 E와 ν는 쓰지 않는다고 알리고
  (`I-UNUSED-PROPERTY`), 유체의 `linear_expansion_coefficient`는 공액 열전달 문서처럼 거부합니다. 부력이 없기 때문입니다.
- **지지**는 단일 물리 종류의 이름으로 바깥 면에 둡니다. 한 이름이 유체와 고체의 면을 함께 담으면 고체의 면만 잡습니다.
  유체의 면만 있는 이름은 거부하고(`E-SELECTION-UNKNOWN`), 고체와 유체 사이의 면과 예약된 이름 `interface`도
  거부합니다(`E-CONTRACT`). 서로 닿지 않는 고체는 저마다 지지가 있어야 합니다.
  유체가 둘러싼 고체는 바깥 면이 없어 어떤 지지로도 잡을 수 없으므로 메시 전에 거부합니다.
  도형 빌더가 메시하는 성분(예: 관)에서는 이 둘을 열 풀이 뒤에 메시에서 알아냅니다. 둘러싸인 고체의 둘레 상자가 다른 고체의 것과 만나거나,
  곡면이 있는 성분에 다른 고체가 함께 있을 때도 그렇습니다.
- **온도만 이으면 압력은 넘어가지 않습니다.** [힘의 결합](#유체가-부품을-미는-힘)이 없으면 유체에 닿은 면에는 힘이 없으며, 문서가 그렇게 알립니다
  (`physics.<구조>.supports.interface`의 `I-DEFAULT-BOUNDARY`). 무시해도 되는지 보려면 열 항목 요약의 압력(`mean_pressure`,
  `pressure_drop`)에, 흐름 풀이가 모르는 실제 계통의 압력(주위보다 높은 만큼)을 더해서 보십시오. 그 압력을 열응력과
  견주기만 해서는 안 됩니다. **압력에 휘는 얇은 판의 응력은 압력의 (폭 / 두께)²배 정도입니다.** 폭이 두께의 100배인
  판이면 10,000배입니다. 그것이 작지 않으면 힘도 잇거나, 압력 하중을 [`mechanics.elasticity3d`](mechanics_elasticity3d.md)로 푸십시오.
- **온도는 꼭짓점의 값입니다.** 열 항목의 기본 `element_order` 2에서 모서리 중점의 값은 4절점 사면체인
  구조가 쓰지 않습니다. [10절점 사면체인 구조](#10절점-사면체로-푸는-구조)는 씁니다. 문턱 없이 적은 값으로, 아래 두 사례의 거친 메시에서 고체 사면체의 P2 온도 평균과 네 꼭짓점 평균의
  차는 가장 커서 0.92 K, 부피 평균으로 0.30 K입니다(덕트의 블록, 0.6 mm 블록에 0.8 mm 요소, 블록 안의 온도 차 6.7 K).
  판(0.5 mm 요소, 온도 차 7.3 K)에서는 0.22 K와 0.10 K입니다. 요소가 작으면 줄어듭니다.
- 열 항목은 단독 문서처럼 풀며 그 경고도 그대로 나옵니다. `W-TEMPERATURE-OUTSIDE-DATA`나 `W-ENERGY-BALANCE`가 의심하는
  온도에서 나온 응력은 똑같이 의심해야 합니다.
- 이 온도를 받는 것은 `mechanics.thermoelastic3d`뿐입니다. 열 항목 자신은 [전류의 열](#전류로-뜨거워지고-유체가-식히는-부품)을 받고, 도체의 온도를
  [그 전류](#전도도가-온도를-따르는-식힌-도체)에 되돌려 줍니다. 열이 다른 곳으로 가는 `electric.steady3d`는 모든 영역에서 풀리므로 그 연결은 거부합니다(`couplings.<이름>`에서 `E-CONTRACT`). 2D에서는
  [`thermal.conjugate2d`가 온도를](#2d의-식힌-부품) `mechanics.thermoelastic2d`에 줍니다. Studio의
  다중물리 쪽은 이 문서를 거부합니다. `simcase run`이나 Python으로 실행하십시오.

코드보다 먼저 정한 검사 H1~H11입니다
([`tests/simcase/test_multiphysics_cooled_solid3d.py`](../../../../../../tests/simcase/test_multiphysics_cooled_solid3d.py);
Linux x86-64, 2027-01-01에 측정). E = 110 GPa, ν = 0.34, α = 17e-6 1/K, θ = T − 300 K입니다. 따로 적지 않으면 물 1 mm
아래의 4 × 4 × 1 mm 판, 0.5 mm입니다.

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| H1 판의 단독 문서 | 멈춘 물, 판 아래 400 K, 물 위 300 K. 짝은 판만 있는 `mechanics.thermoelastic3d` 문서이고, 윗면은 직렬 열저항 둘의 경계 온도 | 온도 1e-8 K, 최댓값에 대해 변위 1e-8, 응력 1e-7 | 5.7e-14 K; 6.2e-16; 2.1e-15 |
| H2 고른 온도 | 350 K의 흐르는 물. 롤러 셋: u = αθx, 응력 없음. 롤러 다섯: σ_xx = σ_yy = −Eαθ/(1 − ν), σ_zz = 0. 물에서 떨어진 둘째 고체, 롤러 여섯: 모든 축 −Eαθ/(1 − 2ν). 두 경로(둘째 고체: meshloom) | 온도 1e-8 K, 변위는 최댓값의 1e-8, 응력은 Eαθ의 1e-7 | 0 K; 1.4e-14; 3.4e-14(둘째 고체 통과) |
| H3 선형 온도, 온도와 반력 | H1의 온도에 롤러 다섯, σ_xx = σ_yy = −Eαθ(z)/(1 − ν); 두 경로, 1, 0.5, 0.25 mm | 절점 1e-8 K; 0.25 mm에서 옆면 반력 1e-3 | 1.0e-12 K; 4.5e-15 |
| H3 변위 | 같은 판을 u_z = α(1 + ν)/(1 − ν)·∫θ dz와 견줌; 1, 0.5, 0.25 mm의 가장 큰 절점 오차 | 마지막 쌍의 차수 ≥ 1.5 | extrude 5.8e-3, 2.0e-3, 5.5e-4 (1.83); meshloom 5.0e-3, 1.2e-3, 3.8e-4 (1.63) |
| H3 응력, meshloom | 온도가 선형인 판(아래 400 K, 위 397.1 K)에 롤러 다섯, σ_xx = σ_yy = −Eαθ(z)/(1 − ν)와 견줌; 1, 0.5, 0.25 mm에서 부피의 제곱평균제곱근 | 마지막 쌍의 차수 ≥ 0.9 | 1.01e-2, 6.5e-3, 2.8e-3 (1.21) |
| H3 응력, extrude | 온도가 선형인 판(아래 400 K, 위 397.1 K)에 롤러 다섯, σ_xx = σ_yy = −Eαθ(z)/(1 − ν)와 견줌; 1, 0.5, 0.25 mm에서 부피의 제곱평균제곱근 | 마지막 쌍의 차수 ≥ 0.9 | 1.10e-2, 6.5e-3, 3.5e-3 (**0.88: 등록했으나 미충족**) |
| H4 여러 고체 | 물 아래 두 재료의 두 층(두 경로); 사이에 물이 있는 두 판 | H2와 같음 | 통과 |
| H5 Python 경로 | 실제 흐름과 1e8 W/m³: 판(extrude)과 덕트 바닥의 블록(meshloom), P1과 P2, 유체 모서리 71개와 126개를 나눔; 시험이 직접 부른 `region_submesh_3d`와 `solve_thermoelasticity_3d` | 고체 메시, 온도, 변위, 응력의 SHA-256이 같음 | 넷 모두 같음 |
| H5 열 항목 | 같은 실행(P2)과 그 항목의 단독 문서 | 온도, 속도, 압력의 SHA-256이 같음; 이름, 시간, 알림을 뺀 요약이 같음 | 같음 |
| H6 평균 변형률 | 롤러 셋의 가열된 판: 온도가 무엇이든 ε_xx, ε_yy, ε_zz의 부피 평균은 α·(평균 θ), σ_xx, σ_yy, σ_zz의 부피 평균은 0 | 1e-7 | 6.0e-15; 5.0e-15 |
| H7 실제 흐름에서의 메시 | 폭 1 mm의 가열된 판, 롤러 다섯, 0.5, 0.25, 0.125 mm: 출구 쪽 반력(독립 값 없음) | 이어진 차가 2배 이상 줄어듦 | 157.27, 139.25, 131.79 N (비 2.42) |
| H8 열 수지 | H5의 네 실행: 열원, 바깥 면, 물로 간 열 | 1e-9 | ≤ 9.9e-14 |
| H9 거부와 알림 | 메시 전에 거부하는 문서 21개, 2D 종류 둘, 모든 영역을 푸는 종류, 붙잡히지 않은 고체, 알림, 경고마다 한 번 | 코드, 경로, 말 | 전부 |
| H11 일부러 망가뜨림 | 다른 절점 순서의 온도, 떼지 않은 유체, 마지막 자리 하나만큼 옮긴 절점, 이름을 바꾼 영역, 지지에 들어간 유체 사면체의 면 | 잡힘 | 5/5 |

**H3의 응력 차수가 모자란 원인:** 결합이 아니라 메시입니다. 물이 없는 판의 단독 문서도 오차가 같고, 나중에 돌린 다음 쌍(0.125 mm)의
차수는 0.95입니다. 이 선형 사면체에서는 차수가 1로 천천히 올라갑니다. H1과 H3의 온도는 판을 지나며 2.9 K 떨어지므로,
큰 상승 위의 작은 기울기를 시험합니다.

H7의 반력은 0.125 mm에서도 0.25 mm와 5.7 % 다릅니다. 이런 결과는 둘째 메시로 판단하십시오.

### 유체가 부품을 미는 힘

둘째 결합이 유체의 힘, 곧 압력과 마찰을 같은 구조에 넘깁니다:

```json
"couplings": {"expansion": {"from": "cooling.temperature", "to": "structure.temperature", "transfer": "same_mesh"},
              "push": {"from": "cooling.interface_force", "to": "structure.interface_force", "transfer": "same_mesh"}}
```

```json
"structure": {"type": "mechanics.thermoelastic3d", "system_gauge_pressure": "2 bar"}
```

[물길의 덮개](../../../../../../examples/simcase/multiphysics_coolant_pressure3d.json)는 폭 8 mm, 두께 1 mm이고 양옆이 고정되어
있으며, 그 아래 물이 2 bar입니다:

```sh
simcase run examples/simcase/multiphysics_coolant_pressure3d.json -o coolant-pressure
```

약 20초 걸립니다. 물은 1.6 N으로 밀고(2 bar × 8 mm²) 가운데를 0.33 µm 들어 올립니다. 전단을 더한 보 이론은 0.40 µm입니다.
덮개 두께에 선형 사면체 넷이면 19 % 뻣뻣하며, `W-P1-LOCKING`이 이를 알립니다.

- **`system_gauge_pressure`**는 유동의 압력이 0인 곳(표면력을 따로 주지 않으면 출구)에서 실제 계통의 압력이 주위보다 얼마나
  높은지입니다. 유동 풀이는 압력을 이런 상수까지만 알며, 그 상수가 더 큰 하중일 때가 많습니다. 키가 없으면 0 Pa로 풀고
  문서가 그렇게 알립니다(`physics.<구조>.system_gauge_pressure`의 `I-DEFAULT-BOUNDARY`). 음수는 빨아들이는 압력입니다. 절대
  압력 단위(`bara`, `psia`)는 거부하고(`E-ABSOLUTE-AS-LOAD`), 1기압 근처의 값은 되묻습니다(`W-GAUGE-ATMOSPHERIC`). 바깥
  면에는 압력이 없습니다.
- **넘기는 것**은 고체와 유체 사이 면의 꼭짓점마다의 힘(N)입니다. [`galerkin.fsi3d_transient`](../galerkin/fsi3d_transient.md)처럼
  풀린 유동의 운동량 방정식에서 읽고, 구조의 선형 형상 함수로 이미 적분한 값입니다. 그 합은 유동의 힘 그대로이며 두 메시
  사이에서 잃는 것이 없습니다.
- **온도가 함께 와야 합니다.** 힘은 같은 항목의 온도와 함께일 때만 받습니다. 힘만 오거나 다른 항목의 온도와 함께 오면
  거부합니다(`couplings.<이름>`에서 `E-CONTRACT`). 힘 없이 준 `system_gauge_pressure`도 거부합니다.
- **한 방향, 작은 변형입니다.** 유동은 변형하지 않은 통로의 것입니다. 부품이 경계면의 1 %가 넘는 곳에서 통로 폭을 3 % 넘게
  바꾸면 `W-CHANNEL-DEFORMED`가 그 자리를 알립니다. 평행판에서 압력 강하는 폭의 −3제곱에 비례하므로 3 %는 약 10 %입니다.
  폭은 경계면 면마다 법선을 따라 재고, 유체의 바깥 벽은 움직이지 않는다고 봅니다. 벽이 맞물릴 만큼이면 통로가
  닫힌다고 말합니다. 경고는 아무것도 고치지 않으며 늦게 나올 수 있습니다. 벽 두께에 선형 요소가 둘이면 휨과 그로 인한 폭의 변화가
  44 % 작게 나옵니다(P4).
- **휘는 벽에는 셀이 필요합니다.** 구조는 따로 고르지 않으면 4절점 사면체이며 휨에 너무 뻣뻣합니다. 검사 P4에서 두께에 셀이 2, 4, 8개인 띠는 보
  이론의 56, 82, 93 %만 처집니다. `W-P1-LOCKING`이 오차를 어림합니다. 얇은 벽에는 구조에
  [`element_order` 2](#10절점-사면체로-푸는-구조)를 주십시오.
- 구조의 요약에 `fluid_load`가 있습니다: 힘(모든 고체의 합이라 마주 보는 벽끼리는 지워짐), 유동의 압력, 마찰,
  `system_gauge_pressure`가 차지하는 몫, 통로 폭의 가장 큰 변화입니다.
- **얇은 벽은 좌굴할 수 있습니다.** 움직이지 않는 지지 사이에서 더워질 때입니다. `W-THERMAL-BUCKLING`이 유체의 힘을 그대로 둔 채
  좌굴하는 온도 변화를 알립니다([얇은 부품의 좌굴](mechanics_thermoelastic3d.md#얇은-부품의-좌굴)).

코드보다 먼저 정한 검사 P1~P12입니다
([`tests/simcase/test_multiphysics_fluid_force3d.py`](../../../../../../tests/simcase/test_multiphysics_fluid_force3d.py),
[`tests/galerkin/test_fluid_load3d.py`](../../../../../../tests/galerkin/test_fluid_load3d.py); Linux x86-64, 2027-01-01에 측정):

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| P1 일정 압력 | 판 위의 멈춘 물 2 bar, 한 온도. 짝은 판만 있고 같은 `gauge_pressure`를 준 `mechanics.elasticity3d` 문서 | 변위와 응력이 최댓값의 1e-9 | 3.9e-16; 2.0e-15 |
| P2 물의 무게 | 중력 아래 멈춘 물의 바닥과 옆벽; 엔진에서 면 하중으로 준 p = ρg(h − z) | 힘과 변위 1e-9 | 2.1e-15; 통과 |
| P3 평면 Poiseuille 유동 | 평행판 사이의 발달한 유동, Stokes와 Navier–Stokes: 각 판의 압력과 마찰을 닫힌 식과 견줌 | 1e-9 | 2.2e-16 |
| P4 얇은 띠, 극한값 | 양 끝 고정, 길이 / 두께 10, 2 bar, 0.2, 0.1, 0.05 mm: 가운데 처짐의 외삽값을 전단을 더한 보 이론과 견줌 | 3 % | +1.4 % |
| P4 얇은 띠, 차수 | 양 끝 고정, 길이 / 두께 10, 2 bar, 0.2, 0.1, 0.05 mm(보 이론의 0.562, 0.817, 0.928) | 마지막 쌍의 차수 ≥ 1.5 | **1.20: 등록했으나 미충족** |
| P5a 운동량, 방정식으로 | 덕트 바닥의 블록, 레이놀즈 수 25: 모든 벽의 힘을 준 하중에서 실려 나간 운동량을 뺀 값과 견줌, 다른 구적으로 | 1e-9 | 7.9e-16 |
| P5b 운동량, 응력으로 | 같은 유동, 1 mm에 셀 2, 3, 4개: 블록의 힘을 나머지 모든 면에서 적분한 응력과 견줌 | 줄어듦; 가장 고운 메시에서 2 % | 1.30, 0.96, 0.52 % |
| P6 반력 | P1의 지지와, 사이에 물이 흐르는 두 판의 지지를 하중과 견줌 | 1e-8 | 4.4e-15; 3.8e-15 |
| P7 부호 | 사이에 물이 있는 두 판, +50 bar와 −50 bar | 벌어짐; 좁아짐 | +0.73 %; −0.73 % |
| P8 결합이 없는 문서 | 배포 예제 여섯을 바꾸기 전과 뒤에 실행: 파일 45개 | 시간과 버전을 빼고 바이트까지 같음 | 같음 |
| P9 열과 힘을 함께 | 50 bar 아래 가열된 판을 따로 푼 둘의 합과 견줌 | 1e-9 | 3.1e-15 |
| P10 거부와 알림 | 거부하는 결합과 압력 일곱, 단일 물리 문서, 압력을 안 줬다는 알림 | 코드, 경로, 말 | 전부 |
| P11 경고 | 2.9 %와 3.1 % 바뀌는 통로 | 없음; 있음 | 등록대로 |
| P12 일부러 망가뜨림 | 부호를 뒤집음, 마찰을 뺌, 입구의 몫을 남김, 중점의 힘을 버림, 압력을 두 번 줌 | 잡힘 | 5/5 |

**P4의 차수가 모자란 원인:** 힘이 아니라 메시입니다. 물 없이 압력을 자기 하중으로 준 같은 띠를 같은 메시에서 풀면 처짐이 위의 네
자리까지 같고, 다음 쌍(0.025 mm, 나중에 돌림: 보 이론의 0.964)의 차수는 1.61입니다. 선형 사면체는 휨에서 제 차수에 늦게
이릅니다. 27절점 육면체는 0.977을 줍니다. 그러므로 보 이론은 이 고체의 실제 처짐보다 2.3 % 크고, 문턱을 통과한 이 메시들의 외삽값은
실제보다 3.7 % 큽니다.

### 10절점 사면체로 푸는 구조

사슬의 구조는 항목이 따로 말하지 않으면 4절점 사면체입니다:

```json
"structure": {"type": "mechanics.thermoelastic3d", "element_order": 2}
```

그러면 같은 메시의 모든 모서리에 절점이 하나씩 생기고, 변위는 사면체 안에서 2차식입니다. 휘는 벽에 필요한 것이 이것입니다.
두께에 이런 요소 하나가 선형 요소 여덟보다 낫습니다. 이 항목으로 들어오는 이 쪽의 모든 결합, 곧 `thermal.steady3d`와
`thermal.conjugate3d`의 온도, 유체의 힘에 쓸 수 있습니다. 위의 물길 덮개는 `element_order` 2에서 0.33 µm가 아니라 보 이론과 같은
0.40 µm 들리며, 걸리는 시간은 같은 20초입니다.

- **온도.** `thermal.conjugate3d` 항목의 온도는 기본이 2차식이며 모서리 중점의 값과 함께 옵니다. `thermal.steady3d` 항목이나
  `element_order` 1의 온도는 꼭짓점 사이가 선형입니다. 어느 쪽인지 요약이 말합니다(`temperature_between_vertices`). 선형 온도는
  응력의 차수는 지키지만 정확도는 지키지 못합니다. 검사 T4에서 같은 크기의 오차가 일곱 배입니다.
- **유체의 힘**은 면의 꼭짓점과 중점에, 유동의 2차 속도가 주는 그대로 걸립니다.
- **비용.** 10절점 메시의 미지수는 꼭짓점의 여섯에서 여덟 배입니다. 한도는 이 종류의 단독 문서와 같은 변위 미지수 820,000개입니다
  ([크기](mechanics_thermoelastic3d.md#한계)). 더 큰 메시는 만들어지는 즉시, [열과 유동을 풀기 전에](#풀이-순서와-반복) 거부합니다(`E-MESH-COUNT`).
  T5의 띠를 통째로 돌린 시간과 최대 메모리입니다(스레드 하나):

| 메시 | 구조 | 미지수 | 전체 | 그중 구조 | 최대 메모리 | 처짐, 27절점 육면체 대비 |
|---|---|---|---|---|---|---|
| 0.2 mm | 선형 | 1,062 | 0.8초 | 0.1초 | 348 MiB | 57.5 % |
| 0.2 mm | 10절점 | 5,985 | 1.0초 | 0.2초 | 348 MiB | 99.0 % |
| 0.1 mm | 선형 | 5,460 | 2.7초 | 0.3초 | 551 MiB | 83.6 % |
| 0.1 mm | 10절점 | 35,451 | 4.4초 | 2.0초 | 554 MiB | 99.8 % |
| 0.05 mm | 선형 | 35,235 | 28초 | 2.4초 | 1,832 MiB | 94.9 % |

- 결과의 배치는 `thermoelastic3d-coupled-p2-node-tet-regions-v1`입니다. 절점 배열은 메시의 절점부터 모든 10절점 자유도를 담고
  `tetrahedra`는 열 칸입니다. 요약에 `element_order`와 `mesh.quadratic_nodes`가 더해집니다.
- 모서리는 곧고, 육면체는 거부하며(`mesh.element_type`에서 `E-CONTRACT`), Studio의 다중물리 쪽은 이 문서를 거부합니다. `simcase run`이나
  Python으로 실행하십시오. 선형 구조의 `W-P1-LOCKING`은 아직 이 선택을 알려 주지 않습니다.

코드보다 먼저 정한 검사 T1~T13입니다
([`tests/simcase/test_multiphysics_structure_p2.py`](../../../../../../tests/simcase/test_multiphysics_structure_p2.py), T8은
[`tests/galerkin/test_fluid_load3d.py`](../../../../../../tests/galerkin/test_fluid_load3d.py); Linux x86-64, 2027-01-02에 측정):

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| T1 기본 | 이런 구조나 그 열 항목이 있는 배포 예제 여덟을 바꾸기 전과 뒤에: 파일 66개; `element_order` 1과 없음 | 시간과 버전을 빼고 바이트까지 같음 | 같음 |
| T2 Python 경로 | 3 bar의 흐르는 물 아래 열원이 있는 판과, 시험이 `QuadraticMesh3D`에서 부른 `solve_thermoelasticity_3d` | 변위, 변형률, 응력, 반력이 비트까지 같음 | 같음 |
| T3 선형 온도 | 롤러 다섯의 H1 판, 2차 변위가 담는 답; 두 경로 | 변위 1e-8, 응력 1e-7 | 통과 |
| T4 포물선 온도 | 롤러 다섯, 균일 열원의 판, 1, 0.5, 0.25 mm: 응력의 제곱평균제곱근 오차 | 마지막 쌍의 차수 ≥ 1.8 | 3.4e-2, 8.0e-3, 1.9e-3 (2.06) |
| T4 꼭짓점 온도만 | 엔진에서 같은 판, 두께에 요소 1, 2, 4개 | 중점까지 준 오차의 2배 이하, 아니면 중점을 넘김 | 6.2, 4.9, 4.4배: 넘김 |
| T5 P4의 띠 | 길이 / 두께 10, 2 bar, 0.2, 0.1 mm, 27절점 육면체와 견줌 | 2 %; 0.5 % | 1.0 %; 0.2 % |
| T6 더 얇은 띠 | 길이 / 두께 40, 두께에 요소 하나, 전단을 더한 보 이론과 견줌 | 2 % | 1.2 %(선형은 65 % 작음) |
| T7 일정 압력 | 멈춘 물 2 bar와, 엔진에 표면력으로 준 같은 압력 | 1e-9 | 통과 |
| T8 변하는 힘 | 물의 무게와 평면 Poiseuille 유동: 꼭짓점과 중점마다의 힘과 같은 표면력의 하중 | 1e-9 | 통과 |
| T9 힘과 반력 | T2의 실행: 두 차수에서 힘의 합과 모멘트, 반력 | 1e-8 | 통과 |
| T10 크기 | 한도를 넘는 메시; 전류로 뜨거워지는 미지수 646,425개 정육면체의 최대 메모리 | 구조를 풀기 전에 거부; 이 종류의 단독 문서가 쓰는 값(미지수 515,775개에 2,037 MiB, 821,868개에 3,194 MiB) 안 | 통과; 2,211 MiB(구조에 스레드 하나로 527초) |
| T11 거부와 말 | 육면체, 다른 차수, 요약, 로그, 배치 | 코드, 경로, 말 | 전부 |
| T12 일부러 망가뜨림 | 꼭짓점 힘을 10절점 면에 얹음, 압력을 선형 면처럼 나눔, 중점 힘을 버림, 지지를 꼭짓점에만 둠, 온도를 모두 평균으로 둠, 중점 없는 온도 | 잡힘 | 6/6 |

## 2D의 식힌 부품

`thermal.conjugate2d` → `mechanics.thermoelastic2d`는 평면 `2d` 성분 하나에서 같은 일을 합니다. 흐르는 유체가 식히는 고체의 온도를 그 열응력에
넘깁니다. [3D의 결합](#유체가-식히는-부품)이 하는 일이고, 결합도 똑같이 적습니다.

[채널 속의 칩](../../../../../../examples/simcase/multiphysics_cooled_chip2d.json)은 1e7 W/m³으로 뜨거워지는 3 × 1 mm 실리콘 칩입니다. 3 mm 채널의 바닥에
있고 물이 5 mm/s로 흐르며, 밑면이 단단한 바닥에 붙어 있습니다.

```sh
simcase run examples/simcase/multiphysics_cooled_chip2d.json -o cooled-chip
```

약 2초 걸립니다. 칩은 물의 300 K보다 평균 4.59 K 높고, 면에 수직인 평균 응력은 −2.14 MPa입니다. 바닥에서 미끄러질 수 있다면
−Eαθ = −160 GPa × 2.6e-6 1/K × 4.59 K = −1.91 MPa입니다. 붙은 밑면의 양 끝은 응력에 한계가 없는 모서리입니다. 가장 큰 응력이 0.25, 0.125, 0.0625 mm에서
3.4, 5.3, 7.8 MPa로 커지므로, 응력은 거기서 떨어진 곳에서 읽으십시오.

- **구조는 고체 영역만입니다.** 3D와 같이 정확히 떼며(`galerkin.conjugate_heat.region_submesh`), 재료, 알림, P2 열 항목의 꼭짓점 온도도
  거기와 같습니다.
- **`plane`**은 구조 항목 자신의 키이고 여기서도 기본값이 없습니다. 두께 방향으로 자유롭게 늘어나는 얇은 판이면 `"stress"`, 그 방향으로 잡힌 긴
  부품이면 `"strain"`입니다. 같은 온도의 응력이 최대 1/(1 − ν)배까지 달라집니다. 열과 유동은 끝이 없는 단면의 것이고, 깊이 1 m당입니다.
- **지지와 하중**(`prescribed_displacement`, `traction`, `gauge_pressure`)은 바깥 변, 태그, 선택에 둡니다. 한 이름이 유체와 고체의 변을 함께 담으면
  고체의 변만 잡습니다. 유체의 변만 있는 이름은 거부하고(`E-SELECTION-UNKNOWN`), 고체와 유체 사이의 변과 예약된 이름 `interface`도
  거부합니다(`E-CONTRACT`). 유체가 둘러싼 고체는 메시 전에 거부합니다. 서로 닿지 않는 고체는 저마다 지지가 있어야 합니다.
- **2D에서는 유체의 압력과 마찰이 넘어가지 않습니다.** `interface_force`가 없으며, 문서가 그렇게 알립니다(`physics.<구조>.traction.interface`의
  `I-DEFAULT-BOUNDARY`). 그것이 중요하면 [3D의 결합](#유체가-부품을-미는-힘)을 쓰십시오.
- **[sweep](#sweep-값-하나-여러-지점)**에서는 유동이 읽는 것이 바뀐 지점에서만 유동을 다시 풉니다.
- `thermal.transient_conjugate2d`는 결합하지 않고, Studio의 다중물리 쪽은 이 문서를 거부합니다.

코드보다 먼저 정한 검사 T1~T13입니다([`tests/simcase/test_multiphysics_cooled_solid2d.py`](../../../../../../tests/simcase/test_multiphysics_cooled_solid2d.py);
Linux x86-64, 2027-01-02에 측정). E = 110 GPa, ν = 0.34, α = 17e-6 1/K, θ = T − 300 K입니다. 따로 적지 않으면 물 1 mm 아래의 4 × 1 mm 판, 0.5 mm이고,
`plane`의 두 값을 평면응력부터 적었습니다.

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| T1 판의 단독 문서 | 멈춘 물, 판 아래 400 K, 물 위 300 K. 짝은 판만 있는 `mechanics.thermoelastic2d` 문서이고, 윗변은 직렬 열저항 둘의 경계 온도 | 온도 1e-8 K, 최댓값에 대해 변위 1e-8, 응력 1e-7 | 5.7e-14 K; 2e-15; 2e-15 |
| T2 고른 온도 | 350 K의 흐르는 물. 자유: u = αθx(평면응력), (1 + ν)αθx(평면변형)이고 면 안의 응력은 없음, 평면변형에서 σ_zz = −Eαθ. x로 잡음: σ_xx = −Eαθ; −Eαθ/(1 − ν)이고 σ_zz도 같음. 물에서 떨어진 둘째 고체를 x와 y로 잡음: −Eαθ/(1 − ν); −Eαθ/(1 − 2ν) | 온도 1e-8 K, 변위는 최댓값의 1e-8, 응력은 Eαθ의 1e-7 | 0 K; 8e-15; 8e-15 |
| T3 선형 온도, 온도와 반력 | T1의 온도, x로 잡음: σ_xx = −Eαθ(y), 평면변형에서는 (1 − ν)로 나눔; 1, 0.5, 0.25 mm | 절점 1e-8 K; 0.25 mm에서 옆 반력 1e-3 | 1.2e-13 K; 1.1e-15 |
| T3 변위 | 같은 것을 v = (1 + ν)α·∫θ dy와 견줌, 평면변형에서는 (1 − ν)로 나눔; 가장 큰 절점 오차 | 마지막 쌍의 차수 ≥ 1.5 | 8.0e-4, 2.3e-4, 7.1e-5 (1.72); 9.0e-4, 2.6e-4, 7.6e-5 (1.77) |
| T3 응력 | 같은 것, 넓이의 제곱평균제곱근 | 마지막 쌍의 차수 ≥ 0.9 | 3.33e-3, 1.70e-3, 9.2e-4 (**0.88: 등록했으나 미충족**); 4.54e-3, 2.15e-3, 1.16e-3 (**0.89**) |
| T4 휘는 띠, 차수 | 고른 열원이 있는 자유로운 10 × 1 mm 띠, 아래는 단열, 위는 멈춘 물: 온도는 두께 방향의 포물선이고, 끝에서 먼 곳의 σ_xx = Eα(평균 θ + 휨 부분 − θ), 평면변형에서는 (1 − ν)로 나눔; 0.25, 0.125, 0.0625 mm에서 가운데 2 mm, 최댓값에 대한 제곱평균제곱근 | 마지막 쌍의 차수 ≥ 0.9 | 0.92; 0.93 |
| T4 휘는 띠, 오차 | 같은 것, 0.0625 mm | 2 % | **9.0 %; 8.6 %: 등록했으나 미충족** |
| T5 여러 고체 | 물 아래 두 재료의 두 층, x로 잡음; 사이에 물이 있는 두 판 | T2와 같음 | 4e-15; 4e-15(두 판: 평면응력) |
| T6 Python 경로 | 실제 흐름과 1e8 W/m³: 판과 덕트 바닥의 블록(유체 모서리 하나를 나눔), 평면응력의 P1과 평면변형의 P2; 시험이 직접 부른 `region_submesh`와 `solve_thermoelasticity` | 고체 메시, 온도, 변위, 응력의 SHA-256이 같음 | 넷 모두 같음 |
| T7 열 항목 | 같은 실행과 그 항목의 단독 문서 | 온도, 속도, 압력의 SHA-256이 같음; 이름, 시간, 알림을 뺀 요약이 같음 | 같음 |
| T8 평균 변형률 | 자유로운 가열된 판: ε_xx와 ε_yy의 넓이 평균은 α·(평균 θ), 평면변형에서는 그 (1 + ν)배, σ_xx와 σ_yy의 평균은 0 | 1e-7 | 9.3e-15; 1.3e-14 |
| T9 3D의 같은 부품 | 바닥을 채운 가열된 블록 위로 움직이는 뚜껑이 끄는 물(이 흐름은 양쪽에서 정확함)을, 깊이 0.25 mm인 같은 형상의 3D 사슬과 견줌: 평면변형은 양면 롤러, 평면응력은 한 면이 자유로움; 0.25와 0.125 mm | 평균 상승과 옆 반력이 0.125 mm에서 평면변형 1 %, 평면응력 2 % 안이고 0.25 mm보다 가까움 | **둘 다 4.2 %: 등록했으나 미충족**; 0.25 mm(5.1 %)보다 가까움 |
| T9, 입구 모서리에 열이 없음(post hoc) | 같은 것에서 판의 첫 1 mm를 폼으로: 전도도가 1/100이고 열원이 없음 | T9와 같음 | 둘 다 0.04 %(0.25 mm에서 0.12 %) |
| T10 실제 흐름에서의 메시 | x로 잡은 가열된 판, 0.25, 0.125, 0.0625 mm, 평면응력: 출구 쪽 반력 | 이어진 차가 2배 이상 줄어듦 | −93.98, −88.59, −85.74 kN/m (**1.88: 등록했으나 미충족**) |
| T10, 입구 모서리에 열이 없음(post hoc) | 같은 것에 T9의 폼 | T10과 같음 | −69.38, −69.25, −69.22 kN/m (3.8) |
| T11 열 수지 | T6의 실행: 열원, 바깥 변, 물로 간 열 | 1e-9 | ≤ 6.3e-14 |
| T12 sweep | 열원, 응력 없는 온도, 변위를 저마다 세 값으로: 유동을 한 번만 풀고, 모든 지점이 단독 문서와 바이트까지 같음; 입구 속도: 지점마다 풂 | 적은 대로 | 적은 대로 |
| T13 거부, 알림, 망가뜨림 | 메시 전에 거부하는 문서 18개, 과도 종류, 모든 영역을 푸는 종류, 붙잡히지 않은 고체, 둘러싸인 고체, 알림, 경고마다 한 번; H11의 다섯 결함 | 코드, 경로, 말; 잡힘 | 전부; 5/5 |

- **T1:** 메시 생성기는 판만 있을 때와 물 옆에 있을 때 판에 다른 메시를 줍니다. 검사를 적을 때 보지 못한 것입니다. 여기서는 판의 단독 문서를
  이 판의 메시에서 풉니다.
- **T3이 모자란 원인:** 메시입니다. 차수는 다음 쌍들에서 올라가 평면응력에서 0.96과 0.99, 평면변형에서 0.90과 0.99입니다.
- **T4가 모자란 원인:** 등록한 2 %가 선형 삼각형에는 너무 빡빡했습니다. 삼각형 하나의 응력은 값 하나인데, 여기의 응력은 모두 삼각형 16개를 지나며
  2.5 K 바뀌는 온도에서 나옵니다. 두께를 여덟로 나눈 평균(post hoc)은 0.0625 mm에서 0.9 % 어긋납니다.
- **T9와 T10이 모자란 원인:** 이 사례들에서는 가열된 판이 300 K의 물이 들어오는 모서리까지 닿습니다. **가열되는 부분을 입구 뒤에서 시작하게 하십시오.** 그런 모서리에서는
  물이 300 K로 잡히고 판은 잡히지 않아, 온도가 r^λ로 바뀝니다. λ = (2/π)·atan √(k_유체/k_고체)이고, 이 금속 위의 물이면 0.11입니다. 그러면 요소를 반으로 줄일 때마다 평균 상승의
  오차가 0.86배로만 줄어듭니다. 폼에서는 λ가 2/3이라 메시가 자리를 잡습니다.
- **그런 문서가 얼마나 어긋나는가:** 메시 둘의 차이보다 훨씬 큽니다. T9에서 판의 평균 상승은 0.25에서 0.031 mm까지 62.7, 60.4, 58.5, 56.8 K로 3~4 %씩 바뀌지만, 극한은 약 46.6 K입니다(이 값들의
  그 배수로 한 외삽, 그리고 검토가 모서리로 칸을 모아 다른 방법으로 풀어 잰 값). 0.25 mm에서 35 %, 0.031 mm에서도 22 % 높고, 응력도 그만큼 어긋납니다. T9의 4.2 %는 2D 메시와 3D 메시의 차이이지 참값과의
  차이가 아닙니다. T10에서는 열 항목이 그런 입구를 경고하며(`W-INLET-TEMPERATURE`), 둘째 메시가 비슷하다는 것은 그 경고를 받아들일 까닭이 못 됩니다.
  **물이 `traction`으로 들어오는 T9에서는 0.25 mm에서 아무 말이 없고**, `W-INLET-CONDUCTION`이 0.125 mm부터 나옵니다.
- **어느 값을 원해야 하는가:** 46.6 K는 적힌 문제의 극한이지 실제 부품의 상승이 아닙니다. 실제로는 물이 300 K로 고정된 채 가열된 판과 만나지 않습니다. T9의 부품을 3D로, 판 앞에
  빈 통로 3 mm를 두고 풀면 0.25와 0.125 mm에서 63.5와 63.6 K이고, 값이 자리를 잡습니다. 적힌 대로의 문서는 메시를 줄일수록 그 값에서 멀어집니다.

이 결합이 없는 문서는 바이트까지 그대로입니다. 공액 열전달, 유동, 화학종 수송, 2D와 3D 사슬, 열 → 광 모드의 예제 11개, 앞뒤의 파일 44개입니다.

## 전류로 뜨거워지고 유체가 식히는 부품

`electric.steady3d` → `thermal.conjugate3d`는 전류의 열을 그 도체를 식히는 공액 열 항목에 넘깁니다.
[위의 연결](#유체가-식히는-부품)은 그 온도를 다시 열응력에 넘깁니다. `3d` 성분 하나에서, 한 방향입니다.

```json
"couplings": {
  "heating": {"from": "current.joule_power_density", "to": "cooling.heat_source_density", "transfer": "same_mesh"},
  "expansion": {"from": "cooling.temperature", "to": "structure.temperature", "transfer": "same_mesh"}}
```

[버스바](../../../../../../examples/simcase/multiphysics_cooled_busbar3d.json)는 10 × 4 × 1 mm 구리 막대입니다. 길이 방향으로
1.5 mV가 걸리고 위로 공기가 0.5 m/s로 흐르며, 길이 방향으로 잡혀 있습니다.

```sh
simcase validate examples/simcase/multiphysics_cooled_busbar3d.json
simcase run examples/simcase/multiphysics_cooled_busbar3d.json -o cooled-busbar
```

약 20초 걸립니다. 손으로 계산하면 저항 L/(σA) = 10 mm / (5.8e7 S/m × 4 mm²) = 43.1 µΩ에서 34.8 A와 52.2 mW이고, 실행도 같습니다.
공기는 P/(ρcQ) = 11.0 K 데워져 나가므로 평균은 약 5.5 K 오르고, 벽은 그보다 P/(hA) = 32 K 높습니다. h는 긴 덕트의
Nu k/D ≈ 4.1 × 0.026 / 2.67 mm = 40 W/(m² K)입니다. 합하면 약 38 K입니다. 실행의 평균 상승은 35.8 K(0.4 mm에서
35.1 K)이며, 흐름이 아직 발달하는 중이라 조금 낮습니다. 양 끝은 EαA × 35.8 K = 284.9 N으로 밉니다.

- **전류는 도체에서만 풉니다.** 재료가 `electrical_conductivity`를 주는 영역이 도체입니다. 양쪽이 저마다 자기 메시에서 도체를
  떼고, `same_mesh`가 두 부분을 정확히 견주며, 열 항목은 도체 사면체마다의 와트를 받고 다른 곳은 0입니다. 보간은 없습니다.
  결합의 기록은 `regions`에 도체의 이름을 적습니다.
- **유체에는 전류가 흐르지 않습니다.** 유체에는 `electrical_conductivity`를 적지 마십시오. 적으면 무시하지 않고 거부합니다.
- **`electrical_conductivity`가 없는 고체는 여기서 절연체입니다.** 열 패드가 그 예입니다. 그런 고체가 있으면 문서마다
  알립니다(`materials.<m>.electrical_conductivity`의 `I-NO-CURRENT`). 다른 모든 문서에서 `electric.steady3d`는 그런 재료를
  전처럼 거부합니다. 키를 아예 적지 마십시오. 전도도 0 S/m는 거부합니다.
- **단자**는 바깥 면에 둡니다. 한 이름이 도체와 다른 영역의 면을 함께 담으면 도체의 면만 잡습니다. 도체의 면이 없는 이름은
  거부하고(`E-SELECTION-UNKNOWN`), 성분 안쪽의 면과 이름 `interface`도 거부합니다(`E-CONTRACT`). `layers`만 있는 성분에서
  `left` 같은 옆면은 모든 도체의 한 단자입니다.
- **떨어진 도체마다 전위가 있어야 합니다.** 패드 뒤의 금속판처럼 열만 받는 도체에는 0 V를 주거나 `electrical_conductivity`가
  없는 재료를 쓰십시오. 답은 같습니다. 다른 영역이 둘러싼 도체는 바깥 면이 없어 거부합니다.
- **도체끼리는 면으로 닿거나 떨어져 있어야 합니다.** 변이나 점으로만 닿은 둘, 또는 돌아와 자기 자신과 그렇게 닿은 하나는 거부합니다
  (`physics.<이름>.prescribed_electric_potential`에서 `E-CONTRACT`). 그런 접촉은 넓이가 없어, 지나는 전류가 메시에 따라 달라지고 수렴하는 답이 없습니다. 대부분
  메시 전에 알아내고, 곡면처럼 메시에서만 보이는 것은 전류를 풀기 전에 알아냅니다. 겹치거나 면으로 닿게 그리거나, 틈을 두십시오.
  `electric.steady3d` 단독 문서는
  거부하지 않고 [경고합니다](electric_steady3d.md#변이나-점으로만-닿은-도체).
- **열원은 하나입니다.** 이어 온 열이 문서에 적는 `heat_source_density`를 대신하며, 둘이 함께면 `thermal.steady3d`처럼
  거부합니다(`E-CONTRACT`). `inward_heat_flux`와 `convection`은 함께 쓸 수 있습니다.
- **전도도는 상수이거나, 반복으로 풉니다.** 이 사슬에서 전도도는 예상 온도의 값이며, 전도도 모델은 거부합니다. 구리의 저항은
  1 K에 약 0.4 % 커집니다. 그것이 중요하면 온도를 전류로 되돌리십시오([아래](#전도도가-온도를-따르는-식힌-도체)).
- **경고가 보는 것.** `element_order` 1에서 이어 온 열에 견주어 너무 긴 요소가 고체에 있으면 `W-SOURCE-RESOLUTION`이
  알립니다. [3D 성분의 같은 사슬](#3d-성분의-같은-사슬)과 같습니다. 10절점 온도는 스스로 휩니다. **전류 자체를 판단하는 경고는
  없습니다.** 전류는 4절점 사면체에서 풀며, 모서리를 돌아가는 곳에서 일률이 크게 나옵니다. 폭 2 mm인 J5의 목에서 0.8, 0.4,
  0.2 mm 요소일 때 약 3.2 %, 1.4 %, 0.6 % 큽니다(세 값에서 어림). **`W-ENERGY-BALANCE`가 없다고 온도가
  맞는 것도 아닙니다.** 흐르는 물 아래에서 그 목의 평균 상승은 0.2 mm에서 이 경고 없이 약 5 % 높습니다. 그런 부품은 메시 두 개로 푸십시오.
- [sweep](#sweep-값-하나-여러-지점)은 전압이나 입구 속도의 성분을 훑을 수 있습니다. 유동은 모든 전압에 한 번만 풉니다. Studio의 작업 화면은
  이 문서를 열고 검사하지만 실행하지 않고, [sweep 페이지](studio_sweep.md)가 여러 값으로 풉니다.

코드보다 먼저 정한 검사 J1~J11입니다
([`tests/simcase/test_multiphysics_current_cooled3d.py`](../../../../../../tests/simcase/test_multiphysics_current_cooled3d.py);
Linux x86-64, 2027-01-01에 측정). 따로 적지 않으면 물 1 mm 아래의 4 × 4 × 1 mm 판, σ = 5e6 S/m, 5 mV, 1 mm입니다.

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| J1 멈춘 물 아래의 고른 전류 | T = 300 K + q″H/k_f + q‴(t² − z²)/(2k), q‴ = σ(V/L)²; 사이에 0.5 mm 절연 패드를 끼운 것도; 두 경로, P2 온도 | 절점 1e-8 K; 일률 1e-10 | 2.6e-12 K; 2.2e-16 |
| J2 손으로 적은 열 | 흐르는 물: 같은 q‴를 `heat_source_density`로; 두 경로 | 속도와 압력의 SHA-256이 같음; 온도는 가장 큰 상승의 1e-9 | 같음; 1.3e-14 |
| J3 두 도체, σ와 4σ | 직렬; 사이에 패드를 두고 떨어진 병렬 | 전류와 저마다의 일률 I²R: 1e-9 | 1.3e-15 |
| J4 전류의 수지 | 여기의 모든 실행: V·I, 넘긴 열, 생긴 열; 고체마다의 수지와 이산 열 방정식의 수지; 결합의 `conservation_residual` | 1e-9; 1e-12 | 2.0e-15; 5.1e-12; 0 |
| J4 공기가 가져가는 열 | 0.5 mm의 버스바, 0.2, 0.5, 1 m/s: 생긴 열 − 알짜 엔탈피 유출 − 바깥 면으로 나간 열 | 열의 1e-3 | 1.9e-3, 4.2e-3, 6.9e-3 (**등록했으나 미충족**) |
| J4 출구, 0.2와 0.5 m/s | 0.5 mm의 버스바: 섞은 온도의 상승을 P/(ρcQ)로 나눔, Q는 입구 속도 × 단면 | 5 % | −3.0 %, +2.2 % |
| J4 출구, 1 m/s | 0.5 mm의 버스바: 섞은 온도의 상승을 P/(ρcQ)로 나눔, Q는 입구 속도 × 단면 | 5 % | +5.4 % (**등록했으나 미충족**) |
| J5 목, 일률(slow) | 폭이 절반인 목으로 이은 두 블록, 6 × 4 × 1 mm, 10 mm/s의 물; 0.8, 0.4, 0.2 mm(독립 값 없음) | 이어진 차가 2배 이상 줄어듦 | 57.39, 56.38, 55.94 mW (비 2.28) |
| J5 목, 평균 상승(slow) | 폭이 절반인 목으로 이은 두 블록, 6 × 4 × 1 mm, 10 mm/s의 물; 0.8, 0.4, 0.2 mm(독립 값 없음) | 이어진 차가 2배 이상 줄어듦 | 1.495, 1.457, 1.366 K (비 0.41: **등록했으나 미충족**) |
| J5 목, 벽을 미는 힘(slow) | 폭이 절반인 목으로 이은 두 블록, 6 × 4 × 1 mm, 10 mm/s의 물; 0.8, 0.4, 0.2 mm(독립 값 없음) | 이어진 차가 2배 이상 줄어듦 | 7.453, 7.080, 6.560 N (비 0.72: **등록했으나 미충족**) |
| J6 Python 경로 | 흐르는 물: 판(extrude)과 덕트 바닥의 블록(meshloom), P1과 P2; 시험이 차례로 부른 `solve_steady_electric_3d`, `solve_conjugate_heat_3d`, `solve_thermoelasticity_3d` | 전위, 일률 밀도, 온도, 변위, 응력의 SHA-256이 같음 | 넷 모두 같음 |
| J7 sweep | 1 mm의 버스바: 전압 셋, 입구 속도 셋; 손으로 적은 문서 | 모든 배열이 바이트까지, 시간을 뺀 모든 summary가 같음; 상승은 V²에 비례, 1e-9 | 같음; 1.0e-15 |
| J8 거부와 알림 | 메시 전의 문서 11개, 전위 없는 도체와 그 두 해결, 알림, 변으로만 닿은 도체(검토 뒤에 더함), `thermal.steady3d` 옆의 절연체 | 코드, 경로, 말 | 전부 |
| J9 evidence와 Studio | 저장한 결과의 `simcase evidence`; 실행을 거부하는 쪽의 말 | 이 검사들과 모자란 것을 모두 보임; 이유는 전과 같음 | 적은 대로 |
| J10 이 연결이 없는 문서 | 공액 열, 전기전도, 줄 발열, 3D 사슬의 예제 여덟, 앞 버전과 | 모든 배열과 시간을 뺀 summary의 SHA-256이 같음 | 같음 |
| J11 일부러 망가뜨림 | 다른 순서의 열, 물에 놓은 열, 빠뜨린 도체, 마지막 자리 하나만큼 옮긴 절점, 물의 면까지 잡는 단자 | 잡힘 | 5/5 |

**J4가 모자란 원인:** 결합이 아니라 유동의 메시입니다. 모자란 열은 열 항목 `energy_balance`의 `velocity_divergence`와 같습니다.
선형 압력은 부피 흐름을 이웃한 요소들의 평균으로만 지키고, 그 요소들의 온도가 다르면 오차가 지워지지 않습니다. 고른 온도는
상관이 없습니다. 입구를 300 K 대신 30 K로 풀어도 수지가 같습니다. `W-ENERGY-BALANCE`는 1 %부터 나오므로 세 속도
모두 나오지 않습니다. 고체 자체의 수지, 곧 공기로 들어가는 열은 정확합니다.

**J5가 모자란 원인:** 전류가 아니라 흐르는 물로 가는 열입니다. 같은 목의 열을 전류 없이 열원으로 적어도 모자라고
(비 0.18과 0.56), 멈춘 물에서는 사슬 전체가 기준을 충족합니다(일률 2.28, 평균 상승 2.18, 힘 2.02; 나중에 더함). 이 일의 검토가
같은 목을 따로 짠 유한체적 프로그램으로 1/12~1/20 mm 엇격자에서 풀었습니다. 평균 상승은 1.302, 1.301, 1.298 K, 일률은 55.42,
55.47, 55.50 mW입니다. 그러므로 여기의 평균 상승은 0.2 mm에서 약 5 %, 0.15 mm(1.345 K)에서 3.5 % 높습니다. 차가 줄기 시작하는
것은 메시가 벽 옆의 얇은 온도층을 잡기 시작하는 0.2 mm 아래부터입니다. **`W-ENERGY-BALANCE`는 이 오차를 알리지 않습니다.**
0.8과 0.4 mm에서는 나오고 0.2 mm에서는 나오지 않습니다. 벽 옆의 메시를 줄이고, 이런 결과는 둘째 메시로 판단하십시오.

## 전도도가 온도를 따르는 식힌 도체

유체가 식힌 뒤 도체에 남은 온도를, 그 도체를 데우는 전류로 되돌릴 수 있습니다. 그 온도가 전기 전도도를 정합니다.

```json
"materials": {"copper": {"electrical_conductivity": "physmat:copper_vs_temperature", "…": "…"}, "…": "…"},
"physics": {"current": {"type": "electric.steady3d", "initial_temperature": "300 K",
                        "prescribed_electric_potential": {"left": "2.5 mV", "right": "0 V"}}, "…": "…"},
"couplings": {
  "heating": {"from": "current.joule_power_density", "to": "cooling.heat_source_density", "transfer": "same_mesh"},
  "resistance": {"from": "cooling.temperature", "to": "current.temperature", "transfer": "same_mesh"}, "…": "…"},
"study": {"type": "single", "loops": [
  {"physics": ["current", "cooling"], "method": "fixed_point",
   "tolerance": {"port": "cooling.temperature", "norm": "max_abs", "value": "1e-3 K"},
   "max_iterations": 30, "relaxation": 1}]}
```

[이 연결을 더한 같은 버스바](../../../../../../examples/simcase/multiphysics_cooled_busbar_feedback3d.json)는 약 40초 걸립니다.

```sh
simcase run examples/simcase/multiphysics_cooled_busbar_feedback3d.json -o cooled-busbar-feedback
```

2.5 mV에서 구리는 공기의 300 K보다 76.5 K 높게 끝나고, 44.6 A와 111 mW가 흐릅니다. 전도도를 300 K의 값으로 붙들면 99.4 K, 58.0 A,
145 mW입니다. 손으로 계산하면, 376.5 K에서 표의 값은 4.46e7 S/m로 300 K 값의 0.769배이고, 상승은 일률에 비례하므로
0.769 × 99.4 K = 76.5 K입니다.

모델과 표, `initial_temperature`, `evaluation_temperature`, 반복과 tolerance는
[온도를 따르는 전도도](#온도를-따르는-전도도)에 적은 그대로입니다. 다른 점은 다음과 같습니다.

- **유동은 한 번만 풉니다.** 유체의 물성이 온도를 따르지 않으므로 전류와 열만 다시 풉니다. 열 행렬도 바뀌지 않으므로 한 번만
  분해합니다. 반복이 도는 동안 그 분해를 2 GiB까지 쥐고, 끝나면 놓습니다. 답은 바이트까지 같습니다. 요소가 0.35 mm인 버스바(열 미지수
  52,613개)에서 전체가 186초이고, 둘째 바퀴부터는 바퀴마다 분해할 때의 7.6초 대신 3.8초가 걸립니다.
- **도체의 온도만 돌아갑니다.** 모든 고체의 온도에서 정확히 떼어 내며, 옆의 패드는 주지 않습니다. 결합의 기록은 `regions`에 도체의
  이름을 적습니다. 사면체의 전도도는 꼭짓점 넷의 평균 온도에서 계산하며, 10절점 온도에서도 같습니다.
- **열이 같은 항목으로 가야 합니다.** 자기 열이 이 `thermal.conjugate3d`로 가지 않는 `electric.steady3d`와, 다른 항목에서 온 온도는
  거부합니다(`couplings.<이름>`에서 `E-CONTRACT`).
- **고정 온도**는 도체의 면을 담은 것만 실행 전에 전도도의 범위와 견줍니다. 유체의 입구와 `convection`의 주위 온도는 범위 밖이어도
  됩니다. 도체가 범위를 벗어나면 실행이 끝납니다(`E-OUTSIDE-VALID`, 표는 `E-DOMAIN`).
- **전압을 준 금속은 폭주하지 않습니다.** 데워지면 전도도가 내려가 열도 줄므로 정상 상태가 언제나 있습니다. `electric.steady3d`는 전위만
  받습니다. 금속이 폭주할 수 있는 경우인 주어진 전류는 이 사슬에 적을 수 없습니다.
- **온도와 함께 오르는 전도도는 폭주할 수 있습니다**([정상 상태가 없을 때](#정상-상태가-없을-때열폭주)). 마지막 전압을 넘으면 결과 없이
  끝납니다. 그 가까이에서는, 두 풀이 한 바퀴가 온도 변화의 0.9 이상을 되돌려 주는 답을 `W-THERMAL-RUNAWAY`가 알립니다. 반복의 마지막 두
  변화에서 읽으며, 아래 막대에서는 메시 자신의 끝 앞 0.2 %의 전압이고, 그보다 멀면 아무 말도 없습니다. 2차 요소로 다시 푸는 `thermal.steady3d`의 검사보다 약합니다. 여기서는
  성긴 메시가 부품에 없는 상태를 말없이 줄 수 있습니다. 메시 두 개를 견주십시오.
- [sweep](#sweep-값-하나-여러-지점)은 전압을 훑을 수 있습니다. 유동은 모든 전압에 한 번만 풉니다.

코드보다 먼저 정한 검사 K1~K14입니다
([`tests/simcase/test_multiphysics_cooled_conductor_feedback.py`](../../../../../../tests/simcase/test_multiphysics_cooled_conductor_feedback.py);
Linux x86-64, 2027-01-01에 측정). σ(T) = σ₀/(1 + αθ), θ = T − 300 K입니다.

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| K1 온도를 따르지 않을 때 | 흐르는 물 아래의 판, α = 0인 반복과 한 방향 사슬 | 온도, 전위, 전류 밀도, 일률 밀도, 변위, 응력이 저마다 가장 큰 값의 1e-12 | 통과 |
| K2 막대, 오차 | 300 K 벽 사이의 2 × 2 × 20 mm, 옆의 멈춘 기체는 열을 받지 않음, σ₀ = 1e5 S/m, k = 10 W/(m K), 0.2 V, α = ±0.004 1/K: [위 막대](#검사)의 닫힌 식; 2, 1, 0.5 mm의 최고 상승과 전류 | 0.5 mm에서 5e-3 | 1.0e-5와 3.6e-5; 3.4e-5와 4.7e-5 |
| K2 막대, 전류 | 같은 막대: 1에서 0.5 mm로 갈 때 전류의 오차가 주는 정도 | 차수 ≥ 1.5 | 1.63; 1.69 |
| K2 막대, 최고 상승 | 같은 막대: 1에서 0.5 mm로 갈 때 최고 상승의 오차가 주는 정도 | 차수 ≥ 1.5 | 1.01; 1.27 (**등록했으나 미충족**) |
| K3 두께로 변하는 σ | 멈춘 물 아래의 1 mm 판, k = 1 W/(m K), α = 0.004, 그리고 패드를 낀 것, α = −0.002: 쏘기법으로 푼 1D 풀이; 1, 0.5, 0.25 mm의 최고 상승과 전류 | 0.25 mm에서 1e-3; 차수 ≥ 1.5 | 6.5e-4, 5.5e-4 (2.02, 2.01); 9.4e-4, 9.0e-4 (1.99, 1.99) |
| K4 전류의 수지 | 여기의 모든 실행: V·I, 넘긴 열, 생긴 열; 고체마다의 수지 | 1e-9 | 통과 |
| K4 공기가 가져가는 열 | 1.5 mV, 0.5 mm의 버스바, 0.2, 0.5, 1 m/s: 생긴 열 − 알짜 엔탈피 유출 − 바깥 면으로 나간 열 | 열의 1e-3 | 1.9e-3, 4.2e-3, 6.9e-3 (**등록했으나 미충족**) |
| K5 흐르는 물, 일률 | 4 × 4 × 1 mm 판, 12 mV, 10 mm/s의 물: 이 검사만을 위해 유동, 열, 전류를 따로 짠 유한체적 프로그램(1/12 mm); 전도도가 상수일 때에 대한 일률의 비, 0.25 mm | 1e-2 | 0.9237, 유한체적은 0.9298 (6.6e-3) |
| K5 흐르는 물, 평균 상승 | 같은 판, 0.5, 0.35, 0.25 mm; 유한체적은 18.87 K | 0.25 mm에서 5e-2 | 22.89, 21.36, 20.67 K, 9.6e-2 (**등록했으나 미충족**) |
| K6 정상 상태의 끝 | α = −0.004인 막대, 정상 상태는 V\* = √(4k/(σ₀\|α\|)) = 0.316 V에서 끝남 | 0.97 V\*에서 답이 있고 1.03 V\*에서 없음; 메시 자신의 끝이 2 % 안 | 2, 1, 0.5 mm에서 통과; 끝은 V\*의 0.3~0.6 % 아래 |
| K6 메시마다의 끝 | 같은 막대, 2, 1, 0.5 mm | 끝이 앞의 것보다 V\*에 가까움 | V\*의 0.9953~0.9963, 0.9944~0.9963, 0.9953~0.9972: 보이지 못함 (**등록했으나 미충족**) |
| K6 경고 | 같은 막대, 0.9 V\*와 메시 자신의 끝의 0.998, 2와 1 mm | 없음; `W-THERMAL-RUNAWAY` | 없음; 없음 (**등록했으나 미충족**): 0.994 V\*, 곧 메시 자신의 끝보다 0.2 % 아래에서야 나옴 |
| K6 금속 | α = +0.004, 전압 다섯 배 | 닫힌 식과 2 % 안, 경고 없음 | 1.4e-4, 없음 |
| K7 반복의 설정 | relaxation 0.3, 0.5, 1, tolerance 1e-4~1e-8 K, 시작 300과 340 K; 항목의 순서를 바꿈 | tolerance의 2배 안; 비트까지 같음 | tolerance의 0.16배; 같음 |
| K8 유동 | 한 실행에서 푼 횟수; 속도와 압력을 한 방향 사슬과 | 한 번; SHA-256이 같음 | 한 번; 같음 |
| K9 이 연결이 없는 문서 | 예제 여덟과 `thermal.steady3d`의 반복, 앞 버전과 | 모든 배열과 시간을 뺀 summary의 SHA-256이 같음 | 같음 |
| K10 Python 경로 | 판(extrude)과 덕트의 블록(meshloom)의 마지막 한 바퀴, P1과 P2, 응력까지; 시험이 차례로 부른 galerkin 솔버 | SHA-256이 같음 | 넷 모두 같음 |
| K11 거부와 알림 | 메시 전의 문서 여덟, 일찍 끊은 반복, 모델의 범위 밖에 있는 입구, 경고마다 한 번 | 코드, 경로, 말 | 전부 |
| K12 sweep과 표 | 두 전압과 손으로 적은 문서; physmat 표의 구리와 V²A/(Lρ) | 시간 말고 바이트까지; 1e-2 | 같음; 통과 |
| K13 일부러 망가뜨림 | 모든 고체의 온도, 마지막 자리 하나만큼 옮긴 절점, 다른 절점의 온도, 시작값에 머문 σ, 앞 바퀴의 열 | 잡힘 | 5/5 |
| K14 목, 일률(slow) | J5의 목, 5 mV, α = 0.004, 0.8, 0.4, 0.2 mm(독립 값 없음) | 이어진 차가 2배 이상 줄어듦 | 57.04, 56.05, 55.63 mW (비 2.37) |
| K14 목, 평균 상승(slow) | J5의 목, 5 mV, α = 0.004, 0.8, 0.4, 0.2 mm(독립 값 없음) | 이어진 차가 2배 이상 줄어듦 | 1.631, 1.594, 1.510 K (비 0.43: **등록했으나 미충족**) |

**K4, K5, K14가 모자란 원인:** 반복이 아니라 유동의 메시입니다. 전도도가 상수인 한 방향 사슬도 같은 기준에 같은 만큼 모자랍니다.

- 공기가 가져가는 열, 0.2, 0.5, 1 m/s: 반복이 있을 때 1.9e-3, 4.2e-3, 6.9e-3, 없을 때 1.9e-3, 4.2e-3, 6.9e-3(J4).
- 물 아래 판의 평균 상승, 0.25 mm: 반복이 있을 때 9.6 % 높고(20.67 K, 유한체적은 18.87 K), 없을 때 10.3 % 높습니다(22.38 K, 같은
  유한체적은 20.29 K).
- 목의 평균 상승의 차가 주는 비: 반복이 있을 때 0.43, 없을 때 0.41(J5).

벽 옆의 얇은
온도층을 이 메시가 잡지 못합니다. 온도가 높게 나오면 전도도가 낮게 나오므로, 식힘의 오차가 일률에도 들어갑니다. 여기서는 0.7 %입니다.
**온도와 함께 오르는 전도도에서는 오차가 커집니다.** α = −0.004, 30 mV, 0.4 mm의 목은 2.99 W를 쓰고 평균 77.6 K 오르는데, 검토에서 따로 짠
유한체적 프로그램은 64.0 K이므로 21 % 높습니다. 전도도가 상수일 때의 오차는 10 %입니다.
벽 옆의 메시를 줄이고 메시 두 개를 견주십시오.

**K2가 모자란 원인:** 성긴 메시가 크기에 비해 잘 맞습니다. 최고 상승의 오차는 2 mm에서 이미 상승의 1e-4이고, 부호를 바꾸며 고른 차수 없이
1e-5로 줄어듭니다. 크기의 문턱은 500배 여유로 충족합니다.

**K6이 모자란 원인:** V\*에서 이 전도도는 막대 가운데에서 끝없이 커지고, 요소는 그런 봉우리를 먼저 놓칩니다. 세 끝은 서로 0.3 % 안에
있어, 끝을 찾은 간격(0.2 %)으로는 순서를 가릴 수 없습니다.

**경고가 모자란 원인:** 되돌아온 몫 0.9라는 한계는 닫힌 식에서 정했고, 거기서는 끝의 0.5 % 아래입니다. 메시에서는 끝이 더 일찍 오고, 이 몫은
더 늦게, 더 빨리 오릅니다. 그 끝의 0.998에서는 아직 0.9 아래입니다. 한계는 나중에 바꾸지 않았습니다. 이 경고가 없다고 끝에서 멀다고
여기지 마십시오. 그곳에서는 메시의 오차가 말없이 커집니다. 검토에서 1 mm 요소로 푼 멈춘 물 아래의 판은, 마지막 전압의 0.995, 0.998, 0.9995배에서
최고 상승이 1.1, 1.6, 2.6 % 낮았고 경고가 없었습니다.

한계: 정상 상태만, 한 메시에서만 풉니다. 반복은 온도로 판정합니다. Studio는 이 문서를 열고 검사하지만 실행하지 않습니다.

## 켜고 끄는 전류

과도 연구는 3D 사슬을 시간에 따라 풉니다. 켜고 끄는 전류, 그 전류가 만드는 온도, 고른 시각의 열응력입니다. 이때 열 항목은
`thermal.steady3d`가 아니라 `thermal.transient3d`입니다.

```json
"physics": {
  "current": {"type": "electric.steady3d", "prescribed_electric_potential": {"left": "60 mV", "right": "0 V"},
              "electric_potential_window": ["0 s", "2 s"]},
  "heat": {"type": "thermal.transient3d", "initial_temperature": "300 K",
           "prescribed_temperature": {"left": "300 K", "right": "300 K"}},
  "structure": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                "supports": {"left": "roller", "right": "roller", "bottom": "roller", "z0": "roller"}}},
"couplings": {
  "heating": {"from": "current.joule_power_density", "to": "heat.heat_source_density", "transfer": "same_mesh"},
  "resistance": {"from": "heat.temperature", "to": "current.temperature", "transfer": "same_mesh"},
  "expansion": {"from": "heat.temperature", "to": "structure.temperature", "transfer": "same_mesh"}},
"study": {"type": "transient",
          "time": {"unit": "s", "values": [0, 0.5, 1, 1.5, 2, 2.5, 3]},
          "structure_time": {"unit": "s", "values": [1, 2, 3]},
          "loops": [{"physics": ["current", "heat"], "method": "fixed_point",
                     "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": "1e-4 K"},
                     "max_iterations": 20, "relaxation": 1}]}
```

[두 벽 사이의 구리 띠](../../../../../../examples/simcase/multiphysics_current_pulse3d.json)에 60 mV를 2초 동안 겁니다.

```sh
simcase run examples/simcase/multiphysics_current_pulse3d.json -o current-pulse
```

약 3초 걸립니다. 전압이 꺼질 때 띠의 가운데는 328.3 K입니다. 구리가 데워지면서 전류는 1156 A에서 1076 A로 줄고, 띠는 벽을 781 N으로 밉니다.
손으로 계산하면, 띠는 평균 19.7 K 더 뜨겁고, E α 19.7 K에 단면 20 mm²를 곱하면 781 N입니다.

무엇을 언제 푸는가:

- **전류는** `study.time`의 **구간마다 정상**이며 전압은 켜지거나 꺼져 있습니다. `electric_potential_window` `[켬, 끔]`의 뜻은
  [`joule.transient3d`](joule_transient3d.md)와 같습니다. 가운데 시각이 창 안에 있는 구간이 켜지며, 두 끝은 연구 시각입니다. 없으면 전압은 늘 켜져 있습니다.
  과도 연구에서만 읽습니다.
- **열은 [`thermal.transient3d`](thermal_transient3d.md)의 것**입니다. 연구 시각에서 다음 시각으로 후진 오일러로 가며, 너무 길거나 짧은 걸음의
  경고도 그대로입니다.
- **구조는 준정적**입니다. `study.structure_time`의 시각마다 그 온도에서 탄성 풀이를 한 번 합니다. 키가 없으면 모든 연구 시각입니다.
  관성은 넣지 않습니다. 그 시각은 연구 시각이어야 합니다.
- **온도를 따르는 전도도**([모델이나 표](#온도를-따르는-전도도))에는 되돌아오는 연결과 `study.loops`의 항목이 필요합니다. 그러면 구간마다,
  구간 끝의 온도가 tolerance보다 적게 바뀔 때까지 되풀이합니다. 전도도는 구간 끝의 온도에서 계산합니다. 수렴하지 않는 구간은 실행을 끝내고(`E-LOOP-DIVERGED`) 그
  구간을 알립니다. 온도가 범위를 벗어난 구간도 그렇습니다. 시작은 열 항목의 `initial_temperature`이며, 전기 항목에 적은 것은 읽지 않습니다.

### 가장 큰 응력과 그것을 놓치는 시각

구조의 summary에는 시각마다 가장 큰 변위와 von Mises 응력, 받침마다의 힘이 있고, `peak_von_mises_stress`에는 그 가운데 가장 큰 응력과 그 시각과
자리가 있습니다. 장은 `structure_time`의 시각에만 남깁니다. 가장 큰 응력이 다른 시각에 올 수 있으면 실행이 그것을 찾고, 찾았거나 없다고 할 수 없으면 알립니다.

- **구조를 풀지 않은 연구 시각.** 열응력은 온도에 선형입니다. 그래서 그런 시각의 응력은, 이웃한 푼 시각을 이은 직선의 값에, 온도가 그
  직선에서 벗어난 만큼의 응력을 더한 것보다 클 수 없습니다. 뒤의 것은 부품마다 가장 크게 벗어난 온도의 E α / (1 − 2ν)배로 어림하며, 날카로운 모서리나 뜨거운 부품 옆의 단단한 부품에서는 이보다 클 수 있습니다. 이 한계가 찾은 가장 큰 응력보다 크면 한계가 가장 큰 시각에서 구조를 풉니다. 많아야 세
  시각이고, 가장 큰 것의 이웃한 두 시각에서도 풉니다. 얻은 값은 `peak_search.checked`에 있습니다. 그러고도 한계가 찾은 가장 큰 응력보다 1 % 넘게 큰 시각은
  `peak_search.not_excluded`에 있고, `finished`는 false입니다.
- **연구 시각 사이.** 사면체마다 가장 큰 응력의 시각과 이웃한 두 연구 시각의 값으로 포물선을 그려 어림합니다(`peak_search.between_study_times`).
  전압을 켜고 끄는 시각에서는 응력이 꺾이므로 어림하지 않습니다.

어느 쪽이든 결과의 가장 큰 응력보다 1 % 넘게 크면 `W-PEAK-BETWEEN-TIMES`가 더할 시각을 알립니다. 찾기가 끝나지 않았을 때도 나오며, 그때의 글은 더 큰 응력을 놓쳤을 *수 있다*는
것입니다. 실제로는 없을 때가 많고, `structure_time`을 뺀 실행만이 가려 줍니다. 포물선은 연구 시각에 담긴 것만 봅니다.
긴 걸음의 오차는 `W-TIME-STEP`이 알리고, 한계의 어림을 넘는 봉우리는 알리지 못합니다. 확실히 하려면 `structure_time`을 빼십시오.

얇은 부품이 어느 연구 시각에 좌굴하면, 그 시각을 남겼든 아니든 `W-THERMAL-BUCKLING`이 시각과 함께 알립니다
([얇은 부품의 좌굴](mechanics_thermoelastic3d.md#얇은-부품의-좌굴)).

검토에서 첫 판이 말없이 놓치는 경우가 나온 뒤에, 얼마나 자주 그런지 쟀습니다. 재료가 무작위인 세 부품의 모델 48개, 시각 21~61개, `structure_time` 1~5개를 무작위로 200번씩 골랐습니다
([모델](../../../../../../tests/simcase/transient_chain3d_cases.py)). 이 9,600번 가운데 1 % 넘게 말없이 놓친 것은 첫 판이 85번, 지금은 0번입니다. 더 큰 응력을 놓쳤을 수 있다고 한
것은 600번이고, 그 가운데 547번에는 더 큰 것이 없었습니다. 응력은 한계의 어림의 1.3배까지 갔습니다.

### 과도 연구의 결과

실행의 `summary.json`에 `time`과 `structure_time`을 담은 `study`가 더해집니다. 반복의 기록에는 `iterations_per_interval`이 있고, 그 가운데 가장 큰 것이
`iterations`, 구간마다의 마지막 변화가 `residuals`입니다. 결합의 기록은 모든 전달(`transfers`) 가운데 가장 큰 `max_abs_difference`와
`conservation_residual`입니다. 폴더는 다음과 같습니다.

- 전기 항목, `electric.steady3d-history-v1`: 구간마다의 전위, 전류 밀도, 전도도, 열, 그리고 전류와 일률, `electric_on`, 연구 전체의 에너지.
- 열 항목: `thermal.transient3d`의 결과 그대로.
- 구조, `mechanics.thermoelastic3d-history-v1`: 시각마다의 온도, 변위, 변형률, 응력, 반력.

크기는 단일 문서와 같은 한계로, 무엇이든 풀기 전에 막습니다. 전류는 2e6(구간 × 절점), 구조는 저장하는 값 5e7개입니다. `structure_time`의 시각을
줄이면 고운 메시도 둘째 한계 아래에 듭니다. Python에서 `result.results["structure"]`에는 시간이 맨 앞인 `time`, `displacement`, `stress`,
`von_mises_stress`가 있습니다.

### 과도 연구에서 거부하는 것

| 문제 | 코드와 경로 |
|---|---|
| single이나 sweep 연구의 `time`이나 `structure_time`, 과도 연구의 `parameter`나 `values` | `study.<키>`에서 `E-CONTRACT` |
| `time`이 없는 과도 연구 | `study.time`에서 `E-KEY-MISSING` |
| 과도 연구가 아닌 문서의 `thermal.transient3d`, 또는 과도 연구에서 그 옆의 다른 유형(`thermal.steady3d`, 유체) | `physics.<이름>.type`에서 `E-CONTRACT` |
| `thermal.transient3d`가 없는 과도 연구 | `study.type`에서 `E-CONTRACT` |
| 연구 시각이 아닌 `structure_time`의 시각이나 창의 끝 | 그 키에서 `E-CONTRACT` |
| `element_order` 2인 구조 | `physics.<이름>.element_order`에서 `E-CONTRACT` |
| 반복 안의 열 항목의 복사 | `physics.<이름>.radiation`에서 `E-CONTRACT` |
| 결합된 열원 옆에 적은 `heat_source_density` | `physics.<이름>.heat_source_density`에서 `E-CONTRACT` |
| 한계를 넘는 이력 | `study.time`에서 `E-MESH-ESTIMATE`, `mesh.element_size`에서 `E-MESH-COUNT` |

### 과도 연구의 검사

T1~T14는 코드보다 먼저 정했습니다
([`tests/simcase/test_multiphysics_transient_chain3d.py`](../../../../../../tests/simcase/test_multiphysics_transient_chain3d.py); Linux x86-64,
2027-01-02에 측정). 막대는 길이 20 mm, σ₀ = 1e5 S/m, k = 10 W/(m K), 0.2 V, C = 3e6 J/(m³ K)이고, τ는 그 열이 빠져나가는 시간입니다.

| 검사 | 사례 | 문턱 | 측정 |
|---|---|---|---|
| T1 전류와 열, 상수 σ | 같은 문제의 `joule.transient3d` 문서: 온도, 전위, 일률 | 1e-10 | 0; 0; 0 |
| T1 전류와 열, σ(T) | 같은 문제의 `joule.transient3d` 문서: 온도; 일률 | 1e-6 K; 1e-7 | 2.4e-11 K; 2.6e-12 |
| T2 열과 응력 | 같은 열을 창이 있는 `heat_source_density`로 적은 `mechanics.transient_thermoelastic3d` 문서: 변위, 응력, 힘 | 1e-9 | 2.8e-15; 6.6e-15; 5.8e-15 |
| T3 z0만 고정한 판, 0.3 τ에 끔 | 급수 해, 0.25 mm, 걸음 τ/160: 온도; 변위; 응력; 힘 | 2e-2; 2e-2; 5e-2; 2e-2 | 3.1e-3; 5.7e-3; 1.6e-2; 2.8e-3 |
| T4 열이 갇힌 막대, 차수 | θ + αθ²/2 = σ₀E²t/C와 응력 −Eβθ/(1 − 2ν), 49, 99, 199걸음 | 차수 ≥ 0.9 | 0.995; 0.997 |
| T4 열이 갇힌 막대, 오차 | 같은 것, 199걸음 | 1e-3 | 9.7e-4 |
| T5 벽 사이의 막대, σ(T), 켰다 끔 | 이 검사만을 위해 짠 1D 프로그램: 최고 상승; 전류; 벽을 미는 힘, 0.625 mm와 192걸음 | 1e-2 | 2.8e-3; 2.6e-4; 3.6e-3 |
| T5 메시와 걸음을 함께 줄일 때 | 같은 것, 2.5, 1.25, 0.625 mm와 48, 96, 192걸음 | 오차마다 줆 | 5.5e-3, 4.6e-3, 2.8e-3; 1.6e-3, 6.1e-4, 2.6e-4; 2.2e-2, 8.5e-3, 3.6e-3 |
| T6 에너지 | ∫V·I dt, 줄 열, 쌓이고 나간 열 | 1e-9 | 2.6e-15; 1.8e-15 |
| T7 긴 시간 뒤 | 반복이 있는 정상 사슬, α = ±0.004 1/K: 온도, 전류, 응력 | 1e-6 | 3.2e-12 |
| T8 차례로 부른 솔버 | 구간마다의 전류와 시각마다의 응력, 시험이 직접 부른 galerkin | SHA-256이 같음 | 같음 |
| T9 놓친 가장 큰 응력 | 연구 시각 25개, 구조는 끄는 시각을 뺀 4개: 경고, 그리고 모두 푼 실행과의 값 | 경고; 1e-9 | 경고, 61.4 % 큼; 0 |
| T9 거짓 경고 없음 | 모든 시각의 구조; 끄는 시각을 넣은 3개 | 없음 | 없음; 없음 |
| T10 연구 시각 사이의 봉우리 | 끈 뒤에 열이 닿는 판: 10, 20, 40걸음의 어림과 160걸음 | 2e-2, 아니면 경고 | `W-TIME-STEP`과 함께 −3.1e-2; −1.5e-2; −6.7e-3 |
| T11 과도 연구가 없는 문서 | 예제 열과 `thermal.steady3d`의 반복, 앞 버전과 | 모든 배열과 시간을 뺀 summary의 SHA-256이 같음 | 같음 |
| T12 거부와 알림 | 위의 표, 일찍 끊은 반복, 범위 밖의 온도, 저마다 한 번 | 코드, 경로, 말 | 전부 |
| T13 일부러 망가뜨림 | 한 구간 늦게 꺼진 전압, 응력에 준 앞 시각의 온도, 시작값에 머문 σ, 첫 바퀴의 전류를 남긴 것, 마지막 자리 하나만큼 옮긴 온도, 더 큰 응력을 찾지 않은 것 | 잡힘 | 6/6 |
| T14 비용, 상수 σ | 사면체 56,832개, 시각 41개: `joule.transient3d`와 `mechanics.transient_thermoelastic3d` 실행의 합에 대한 시간과 최대 메모리의 비 | 1.2; 1.5 | 0.73 (58.5 s, 80.3 s); 0.47 (701 MiB, 1486 MiB) |
| T14 비용, σ(T) | 사면체 56,832개, 시각 41개: `joule.transient3d`와 `mechanics.transient_thermoelastic3d` 실행의 합에 대한 시간과 최대 메모리의 비 | 1.2; 1.5 | 1.06 (141.2 s, 132.8 s); 0.56 (841 MiB, 1496 MiB) |
| T14 비용, 상수 σ | 사면체 122,880개, 시각 20개: `joule.transient3d`와 `mechanics.transient_thermoelastic3d` 실행의 합에 대한 시간과 최대 메모리의 비 | 1.2; 1.5 | 0.96 (102.5 s, 106.6 s); 0.54 (939 MiB, 1743 MiB) |
| T14 비용, σ(T) | 사면체 122,880개, 시각 20개: `joule.transient3d`와 `mechanics.transient_thermoelastic3d` 실행의 합에 대한 시간과 최대 메모리의 비 | 1.2; 1.5 | 1.02 (181.8 s, 178.5 s); 0.65 (1138 MiB, 1759 MiB) |

T14는 사면체 약 100,000개와 시각 41개로 등록했습니다. 저장하는 응력의 한계가 시각 41개에서 약 57,000개, 122,880개에서 시각 20개까지 받으므로 둘을 모두 쟀습니다(코어 넷).
`mechanics.transient_thermoelastic3d`에는 두 비교 모두 상수 전도도의 열을 넣었습니다.

이 연구의 한계: 전압 하나에 창 하나, 적은 그대로의 걸음(걸음을 스스로 줄이지 않음), 온도에서 응력으로 한 방향, 4절점 사면체의 메시 하나. Studio는 이 문서를 열고
검사하지만 실행하지 않습니다. 유체와 관성은 없습니다.

## 열 → n(T) → 광 모드

`em.modes2d` 입력 `temperature`(K, 요소, `single`)는 `thermal.steady2d` 항목의 절점 온도(출력
`temperature`, K, 절점)를 받습니다. 모드 종류는 삼각형마다 세 절점 온도의 P1 평균 T를 구하고

n = n₀(λ) + (dn/dT) (T − T_ref)

를 씁니다. n₀(λ)는 재료의 굴절률(상수, n + i k, Sellmeier 모델)입니다. 실수부만 바뀌고 소광 계수
k는 그대로입니다. 굴절률 변화가 정확히 0인 삼각형은 재료의 유전율을 비트 단위로 그대로 씁니다.

결합된 항목의 광학 재료에는 모두 열광학 모델이 있어야 합니다.

- 로컬 기록은 `thermo_optic_coefficient`(dn/dT, 예: `"1.8e-4 1/K"`)와
  `reference_temperature`(T_ref, 예: `"300 K"`)를 함께 씁니다. 하나만 쓰면 `E-KEY-MISSING`입니다.
- `physmat:Si`와 `physmat:SiO2`에는 모델이 있습니다. dn/dT는 physmat의 `thermo_optic_dn_dT`(1.8e-4,
  1.0e-5 1/K)이고 T_ref는 300 K입니다. 다른 라이브러리 재료에는 없습니다.

두 키는 다중물리 문서에서만 재료 키입니다. 단일 물리 문서에서는 계속 알 수 없는 키
(`E-KEY-UNKNOWN`)입니다. 결합된 온도 입력이 없으면 검사하고 쓰이지 않는다고 알립니다.

이 결합의 한계:

- 열 → 모드 문서는 `physmat:Si`와 `physmat:SiO2`를 쓸 수 있습니다. 정상 열전도는 그 300 K 핸드북
  상숫값 `thermal_conductivity`(148, 1.38 W/(m K); [열 영역](thermal_regions2d.md))를, 모드 종류는 그
  열광학 모델을 읽습니다. 전도도는 온도를 따라 바뀌지 않으므로 온도 상승이 크면 로컬 기록을 쓰십시오.
- physmat의 Sellmeier 자료는 293.15 K(SiO2)와 299.15 K(Si) 기준입니다. 열광학 변화는 300 K에서 재고,
  n₀는 실행 파장의 Sellmeier 값입니다.
- 열광학 모델은 T에 선형입니다. 열팽창이나 응력 광학 효과는 없습니다.

## 풀이 순서와 반복

풀이 순서는 저장하지 않고 유도합니다. 실행기는 결합 그래프로 물리의 순서를 정합니다. 강하게 연결된
묶음을 찾고 위상 순서로 늘어놓습니다. 준비된 묶음 가운데 첫 물리가 `physics` 블록에서 앞선 묶음이
먼저이고, 묶음 안의 물리도 그 순서를 지킵니다. 물리가 둘 이상인 묶음이 순환입니다.

**메시만 보면 아는 것은 아무것도 풀기 전에 거부합니다.** 항목마다 메시를 먼저 만들어 풀이가 거부할 것이 있는지 보고, 차례가 오면
그 메시에서 풉니다.

- 변위 미지수가 한도를 넘거나 지지가 움직임을 다 막지 못하는 구조(3D와 2D)
- 온도를 정해 주는 것이 없는 `thermal.steady3d`의 몸과, 전위가 없는 도체
- 전류가 데우는 `thermal.conjugate3d`의 유동이나 온도가 한도를 넘을 때
- [과도 스터디](#켜고-끄는-전류)의 이력이 한도를 넘을 때

sweep은 지점마다 따로 봅니다. sweep은 메시를 바꾸지 않으므로 한 지점이 메시 때문에 거부되면 모두 거부됩니다. 메시를
만들기 앞서 누구의 메시인지 명령줄과 `physics_preparing` [사건](#python)으로 알리며, Studio의 3D 사슬 쪽에서는 [메시를 만드는 동안에도](workspace.md#3d-사슬-전기전도--열--열응력)
멈출 수 있습니다. `simcase validate`는 메시를
만들지 않아 이런 것을 알리지 못합니다. 풀어야만 아는 것, 예를 들어 분해 한도를 넘는 계를 반복법이 풀지 못하는 것은 지금처럼 그 차례에 나옵니다.

순환은 받아들인 반복이 있어야만 실행합니다. 그 묶음과 정확히 같은 `study.loops` 항목입니다.

```json
"study": {"type": "single", "loops": [
  {"physics": ["a", "b"], "method": "fixed_point",
   "tolerance": {"port": "a.y", "norm": "max_abs", "value": "1e-6 K"},
   "max_iterations": 30, "relaxation": 0.5}]}
```

반복이 없는 순환은 `study.loops`에서 `E-COUPLING-CYCLE`입니다. 메시지는 묶음과 그 결합을 밝히고 위
항목을 제안으로 줍니다(기본값: `fixed_point`, 순환 안에서 첫 물리의 첫 출력에 `max_abs`와 그 포트
단위의 `1e-6`, 30회, relaxation 0.5). 반복 항목은 다음을 검사합니다. 물리가 정확히 순환 하나이고,
순환마다 항목 하나, `method`는 `"fixed_point"`, tolerance 포트는 그 반복의 출력이며 값은 그 포트
단위의 양수, `norm`은 `"max_abs"`, `max_iterations`는 2 이상의 정수, `relaxation`은 (0, 1]입니다.
tolerance 포트는 반복 안 결합의 출발점이고, 그 값은 변화량입니다. 온도 tolerance는 온도 차이입니다
(`"1e-6 K"`나 mK. `degC`는 모호하므로 거부합니다).

받아들인 반복은 순환 안 결합의 필드에 대한 완화 고정점 반복 x ← (1 − w) x + w G(x)로 실행합니다.
반복마다 구성 물리를 그 순서대로 풀고, 반복 안 결합의 필드는 w로 완화해 다음 풀이에 넣습니다(첫
반복은 보낸 그대로). 반복의 잔차는 tolerance 포트가 보내는 필드의 고정점 잔차 |G(x) − x|입니다. 그
포트가 지금 보내는 값과 이번 반복에 넣은 완화 필드의 가장 큰 차이(`max_abs`, 그 포트 단위)입니다. 완화가
작아도 줄지 않으므로 작은 w로 반복이 일찍 끝나지 않습니다. 첫 잔차는 두 번째 반복에서 잽니다. 잔차가
tolerance 이하이면 수렴이고, 결과에 잔차를 모두 적습니다. `max_iterations`에
닿은 반복은 `study.loops`에서 잔차 이력과 함께 `E-LOOP-DIVERGED`로 실패합니다. 마지막 반복값을
결과로 돌려주지 않으며 아무것도 쓰지 않습니다.

내장 유형 가운데 순환을 이루는 쌍은 둘입니다. `electric.steady3d`가 `thermal.steady3d`와
([온도를 따르는 전도도](#온도를-따르는-전도도)), 또는 `thermal.conjugate3d`와
([식힌 도체](#전도도가-온도를-따르는-식힌-도체)) 이룹니다. 두 반복에서는 전류의 열을 완화하지 않습니다. 열 풀이는 언제나 방금 푼 전기 풀이의
열을 받고, CAD 연구의 반복처럼 온도만 완화합니다. 둘 다 완화하면 w가 1보다 작을 때 두 가지가 잘못됩니다. 저장된 열이 마지막
전류의 열이 아니라 지난 전류들의 열을 섞은 값이라서 전기 전력과 열이 맞지 않습니다. 그리고 두 번째 반복의 잔차가 실제의 약 w배로
작게 나옵니다. 열이 w만큼만 움직였기 때문입니다. 종류는 이런 입력을 자기 훅(`as_sent`)에 적습니다. 다른 종류는 적지 않으며, 다른
반복은 모두 전처럼 모든 장을 완화합니다. 완화하지 않는 장에는 잔차가 없으므로 tolerance를 걸 수 없고, 제안하는 항목은
`heat.temperature`에 겁니다. 이 반복에는 시작값, 곧 전기 항목의 `initial_temperature`도 있습니다. 그래서 `physics` 블록의 순서와
상관없이 반복마다 전기 항목을 먼저 풀고, 첫 잔차를 첫 반복에서 잽니다.

## sweep: 값 하나, 여러 지점

sweep은 양 하나의 값마다 문서 전체를 한 번씩 실행합니다. 예를 들면 사슬의 전압을 바꾸며 전압마다
온도와 응력을 함께 받습니다. Studio에서는 [별도 페이지](studio_sweep.md)에서 똑같이 합니다.

```json
"study": {"type": "sweep", "parameter": "physics.dc.prescribed_electric_potential.right",
          "values": {"unit": "V", "values": [0.05, 0.1, 0.2]}}
```

- **바꾸는 값.** `parameter`는 물리 항목의 양 하나를 [`sweep_point`](sweep_point.md)의 경로 규칙으로
  가리킵니다. 항목의 유형은 가리지 않습니다. 재료는 문서에 적은 성질 하나를 바꿉니다. 선택지(enum), 형상, 메시의 값은 거부합니다(`study.parameter`에서
  `E-CONTRACT`). `values`는 모든 값에 단위 하나를 적은 배열이고(목록 안의 `"200 mV"`는 거부), 단위가 없는 양이면 그냥 목록입니다. 1개에서 1,000개까지, 같은 값
  없이, 순서는 자유입니다. `accept`와 함께 적은 값은 키 바로 아래에 있으면 `<경로>.value`로 바꿉니다. 한 변의 전위처럼 이름 아래에
  있으면 값만 적고 `accept`는 물리 항목에 적습니다.
- **벡터의 한 성분**도 값입니다. `["0.2 m/s", "0 m/s", "0 m/s"]` 같은 목록에서는 0부터 세는 번호로, 읽기의 글이 쓰는 표기 그대로
  가리킵니다. `{"x": "0 mm"}` 같은 객체에서는 이름으로 가리킵니다. `physics.structure.traction.right[0]`,
  `physics.structure.prescribed_displacement.left.x`. 다른 성분은 적힌 그대로입니다. 벡터 전체는 거부하고, 그 글이 성분의 경로를
  알려 줍니다.
- **재료**는 상수 하나를 바꿉니다(`materials.copper.thermal_conductivity`). 그 재료가 있는 모든 곳과 그 성질을 읽는 모든 물리에
  적용되고, 그 물리들과 거기서 이어지는 것을 모두 다시 풉니다. 부품 위의 유동은 유체의 점성과 밀도를 바꾸면 다시 풀고, 부품의
  열전도율을 바꾸면 다시 풀지 않습니다. 표, 모델, 라이브러리의 값, 온도를 모드로 옮기는 값(`thermo_optic_coefficient`, `reference_temperature`),
  문서의 어느 물리도 읽지 않는 성질은 거부합니다.
- **대류와 복사**는 한 면의 값을 바꿉니다. `physics.heat.convection.top.heat_transfer_coefficient`, `physics.heat.radiation.top.emissivity`,
  그리고 둘의 `ambient_temperature`입니다. 이름에 점이 있는 면은 따옴표로 적어도 됩니다.
- **한 지점은 문서 하나입니다.** 이 문서에서 바꿀 값만 그 값으로 적고 study를 `single`로 한 것입니다. 지점의 결과 파일에서
  배열은 그 문서의 것과 비트까지 같고 summary는 시간 말고 같습니다. 다른 지점이나 순서에 따라 달라지지 않습니다. `log.txt`만 다를 수
  있습니다. 어느 물리를 다시 썼는지 적기 때문입니다. `study.loops`는 모든
  지점에 적용됩니다.
- **읽기.** `simcase validate`는 모든 지점의 문서를 읽습니다(하나에 약 0.015초). 물리가 거부하는 값은
  `study.values[k]`의 오류이고, 아무것도 풀지 않습니다.
- **풀다가 실패한 지점**(거부, 수렴하지 않은 반복, 풀이기의 오류)은 `code`, `path`, `message`와 함께 `refused`로 적고 다음
  지점을 풉니다. 이때 `simcase run`은 결과를 쓰고, 거부된 지점을 하나씩 알리며, 종료 코드 2로 끝납니다. 중단, 메모리 부족,
  가득 찬 디스크, 프로그램의 결함은 그 오류로 sweep을 끝냅니다(일꾼 프로세스를 쓰면 메모리 부족은 그 지점만 거부합니다). 끝난 지점은 디스크에 남고 나머지는 `cancelled`입니다.
- **필요 없이 두 번 풀지 않습니다.** 바꾼 값이 결합을 따라 닿지 않는 물리는 첫 지점에서 풀고 다시 씁니다. 지점마다
  `reused`에 그 이름이 있습니다. 사슬의 첫 물리를 바꾸면(전압처럼) 모두 달라집니다. 다시 푸는 물리
  안에서도 메시와, [유체가 식히는 부품](#유체가-식히는-부품)의 유동은 그것을 만드는 모든 것이 바로 앞 지점과 바이트까지 같으면 다시 씁니다.
  메시는 그 물리의 항목, 형상, 재료, 메시의 글 전체를 보고, 유동은 메시, 모델, 점성, 밀도, 경계 속도, traction, 체적력, 풀이기 설정을
  봅니다. 그래서 전압이나 입구 온도를 바꾸면 유동을 한 번만 풀고, 입구 속도를 바꾸면 지점마다 풉니다. 그 부품의 열 행렬을 분해한 것도, 열전도율, 열용량, 속도,
  열전달 계수가 들어 있는 행렬이 바이트까지 같으면 다시 씁니다. 전압이나 입구 온도는 우변만 바꿉니다. 분해는 하나만, 2 GiB까지만 쥐고, 유동을 다시 풀기 전에
  놓습니다. 모선의 요소가 0.3 mm이면(열 미지수 81,963개) 둘째 지점이 저장까지 28초 대신 17–18초 걸렸습니다. 바꾸는 값의 이름만 보고 정하지
  않으며, 견줄 수 없는 것은 다시 풉니다. 다시 쓴 유동의 경고도 지점마다 알립니다. 그 지점의 `timing`에서 유동의 시간은 0에 가깝습니다.
- **여러 지점을 동시에.** `simcase run model.json --workers 2`는 BLAS 스레드를 하나씩 쓰는 프로세스 둘로 지점을 풉니다. 이것을 적지
  않으면 하나씩 풉니다. 하나씩 풀면 메모리가 덜 들고, 프로세스마다 유동을 따로 풀어야 하므로 유동을 다시 쓰는 sweep에서는 그만큼 빠를 수도
  있습니다. 첫 지점은 혼자 풉니다. 그때의 최대 메모리로 남은 메모리에 프로세스가 몇 개 들어가는지 정하고, 줄이면 `log.txt`에
  적습니다(메모리를 읽을 수 없으면 적은 수 그대로입니다). 프로세스가 답 없이 끝나거나 지점을 풀 메모리가 없으면(`MemoryError`) 그 지점을 한 번 더 풉니다. 또 그러면 메모리가
  모자랐을 수 있으니 프로세스 수를 줄이라는 말과 함께 `refused`로 적습니다.
  지점의 배열과 파일 안의 순서는 프로세스 수에 따라 달라지지 않습니다. `reused`와 `log.txt`는 달라질 수 있습니다. 한 프로세스가
  어느 물리를 먼저 풀었는지는 맡은 지점에 달렸기 때문입니다. 다른 파일에는 영향이 없습니다.
  macOS에서는 배열의 마지막 비트가 다를 수 있습니다. 루프가 있는 sweep을 프로세스 둘로 푼 것과 하나씩 푼 것의 온도에서 보았습니다.
- **끊긴 sweep.** `simcase run model.json -o volts --resume`은 중단되거나 죽거나 오류로 끝난 실행의 폴더 `volts`에서 이어 갑니다. 있는
  지점은 그대로 두고 나머지와, 메모리가 모자라 거부된 지점을 풉니다. 처음 실행과 상관없이 `--workers`도 쓸 수 있습니다. 그 폴더는 시간, `reused`,
  끊긴 뒤 첫 지점의 기록(나머지가 다시 쓸 것을 이 지점이 풉니다) 말고는 한 번에 푼 폴더와 같습니다. 남은 지점이 있는 동안 폴더에는 푸는 simcase의
  버전을 적은 `unfinished.json`이 있습니다. 다음은 까닭을 말하고 거부하며 폴더를 바꾸지 않습니다. 폴더의 `model.json`과 바이트까지 같지 않은 문서,
  다른 버전의 simcase, 그 파일이 없는 폴더(Python이나 Studio가 쓴 것, 이전 버전이 쓴 것), 아직 다른 프로세스가 풀고 있는 폴더입니다. 남은 지점이
  없으면 그렇다고 말합니다. 없는 폴더를 주면 새로 풉니다.
- **스레드.** 명령줄과 모든 일꾼 프로세스는 BLAS 스레드를 하나 씁니다. `workers` 없는 Python은 환경이 정한 스레드를 쓰고, 그러면 광
  모드 같은 일부 결과는 스레드 하나일 때와 마지막 자리가 다를 수 있습니다. 비트까지 같아야 하면 Python을 시작하기 전에
  `OPENBLAS_NUM_THREADS=1`을 정하십시오.
- **메모리와 디스크.** `simcase run`은 지점이 끝날 때마다 저장하고 필드를 들고 있지 않으므로 메모리는 지점 수에 따라
  늘지 않습니다. 디스크는 늡니다. 지점마다 `fields.npz`가 있기 때문입니다. `results.save_fields`가 false이면 필드를 쓰지 않고,
  숫자는 그대로 `sweep.csv`에 있습니다.
- **지점 사이에 모드를 짝짓지 않습니다**(`I-MODES-NOT-MATCHED`). 지점마다 자기 순서로 모드를 나열하므로 목록의 같은
  자리가 다른 지점에서는 다른 모드일 수 있습니다. 군굴절률이 없고 `study.tracking`은 거부합니다. 단일 물리
  [`em.modes2d`](document_format.md) sweep은 모드를 짝짓습니다.

예를 들면 [식힌 판](#유체가-식히는-부품) 위를 지나는 공기의 속도입니다.

```json
"study": {"type": "sweep",
          "parameter": "physics.cooling.flow.prescribed_velocity[\"stack.air.domain.x0\"][0]",
          "values": {"unit": "m/s", "values": [0.1, 0.2, 0.4]}}
```

입구의 이름에 점이 있고 한 겹 더 깊은 키(`flow`) 아래에 있으므로 따옴표로 적습니다. 1 mm 요소에서 판의 평균 상승은 54.6, 40.6, 32.1 K이고,
판이 벽을 미는 힘은 356, 265, 209 N입니다. 이 힘은 평균 상승에 EαA를 곱한 것입니다. 이런 sweep에서는 두 가지를 보십시오.

- **메시.** 공기가 빠르면 경계층이 얇아지는데, 모든 지점이 같은 메시를 씁니다. 0.5 mm 요소에서 힘은 0.2 m/s에서 248.6 N, 0.4 m/s에서
  193.3 N입니다. 이 고운 메시에 견주면 1 mm 메시는 앞의 속도에서 6.4 %, 뒤의 속도에서 8.3 % 큽니다. 가장 빠른 지점을 더 고운
  메시로 다시 풀어 보십시오.
- **받아들인 경고.** 문서의 `accept`는 모든 지점에 적용됩니다. 이유에 다른 속도에서 잰 숫자가 있어도 적힌 그대로입니다. 지점마다의
  `summary.json`과 `simcase evidence`에는 그 지점의 숫자가 든 경고가 있고, 그 숫자는 이유의 숫자와 크게 다를 수 있습니다. `W-INLET-TEMPERATURE`의 이유는
  3.4 %라고 하지만, 1 mm에서 그 몫은 0.2 m/s에서 8.4 %, 0.4 m/s에서 13 %, 1 m/s에서 26 %, 5 m/s에서 92 %이고 그래도 받아들인
  것으로 남습니다. 가장 빠른 지점과 가장 느린 지점의 경고를 읽어 보십시오. 코드가 다른 경고는 받아들인 것이 아닙니다. 이 판은
  0.1 m/s에서 `W-INLET-CONDUCTION`, 5 m/s에서 `W-ENERGY-BALANCE`를 더합니다. 50 m/s에서는 이 메시에서 유동의 답이 없어 그 지점을 거부합니다.

```
<out>/
  summary.json    result "multiphysics-run-v1", format, name, diagnostics, defaults_applied,
                  solve_order, complete, study, timing
  sweep.csv       지점마다 한 행: value, status, code, 그다음 각 물리 summary의 모든 숫자
  model.json      읽은 그대로의 문서
  log.txt
  point_0000/     첫 지점: 다음 절의 단일 실행 폴더
  point_0001/     ...; 거부되거나 취소된 지점은 폴더가 없음
```

sweep의 `summary.json`에는 `physics`, `couplings`, `loops`가 **없습니다**. 각 지점의 `summary.json`에 있습니다.
`study`에는 `parameter`, SI 값 `values`, 값 순서대로의 `points`가 있습니다.

- `authored`, `value`(SI), `unit`, `status`(`done`, `refused`, `cancelled`).
- `done`이면 `folder`, `reused`, `summary`. `summary`는 `["heat/maximum_temperature", 302.5, "K"]` 같은 `[이름, 값, 단위]`의
  목록입니다. 각 물리의 summary에서 입력, 시간, 숫자가 16개를 넘는 목록을 뺀 숫자입니다.
- `refused`이면 `code`(코드가 없는 오류는 null), `path`, `message`.

`cancelled`인 지점이 있으면 `complete`가 false입니다. `summary.json`과 `sweep.csv`는 지점이 끝날 때마다 통째로 바꾸고,
`point_<k>` 폴더는 언제나 온전한 결과입니다. 지점에서 나온
진단은 `point k (값): …`으로 sweep의 `diagnostics`에 코드와 경로마다 한 번만 더하고, 전부는 그 지점의 `summary.json`에
있습니다. 경고를 Python 경고로는 내지 않습니다. 출력 폴더는 아직 없어야 하고, `--resume`과 [`resume=True`](#python)만 있는 폴더에서 이어 갑니다. 그래서 전에 쓴 sweep의 지점이 이번
것으로 읽히지 않습니다. 끝까지 저장하지 못한 지점은 `point_<k>.partial`로 남습니다. 일꾼 프로세스를 쓰면 지우지만, sweep을 부른 프로세스가 강제로 죽으면 남습니다.

sweep을 쓰기 전에 정한 검사 S1에서 S11입니다
([`tests/simcase/test_multiphysics_sweep.py`](../../../../../../tests/simcase/test_multiphysics_sweep.py);
Linux x86-64에서 2027-01-01에 잼). 막대와 띠는 예제의 것이고 전압은 0.05, 0.1, 0.2 V입니다. 온도 상승은
θ = σV²x(L − x)/(2kL²)이고 가장 큰 값은 σV²/(8k)입니다.

| 검사 | 기준 | 기준값 | 측정 |
|---|---|---|---|
| S1 모든 지점: 2D 사슬, 두 메시 경로의 3D 사슬, 열 → 모드 | 그 값을 손으로 적은 단일 문서 | 모든 배열이 바이트까지, 시간을 뺀 모든 summary와 `model.json`이 같음 | 같음 |
| S2 1.25 mm에서 막대의 온도 | θ(x); 상승을 V²으로 나눈 값이 지점마다 같음 | 가장 큰 상승의 1e-2; 1e-9 | 3.4e-3; 9e-15 |
| S3 벽의 힘 | EαAσV²/(12k) = 250, 1000, 4000 N | 1.25 mm에서 1e-2; 2.5, 1.25, 0.625 mm에서 오차 감소, 끝 쌍 차수 ≥ 1.5; 힘 / V² 1e-8 | 249.4, 997.7, 3990.9 N; 차수 2.04; 2e-16 |
| S4 0.1, 0.05, 0.025 mm의 띠 | θ(x); σ_zz의 평균 = −EασV²/(12k(1 − ν)) | 오차 감소, 끝 쌍 차수 ≥ 1.5; 0.025 mm에서 5e-3과 1e-2; 상승 / V² 1e-9 | 1.3e-4(차수 2.19)와 2.2e-4(차수 2.00); 2e-13 |
| S5 고르게 310 K인 슬랩, 1.50, 1.55, 1.60 µm | PEC 벽 사이의 분산 관계 | 0.04 µm에서 3e-3, 0.02 µm에서 1e-3; 0.01 µm까지 차수 1.8에서 2.2 | 1.3e-3, 3.5e-4, 8.7e-5; 차수 1.90과 2.01 |
| S6 값의 순서를 뒤집음 | 같은 지점들 | 바이트까지 | 같음 |
| S7 값이 닿지 않는 물리 | 호출 수를 셈; S1 | 한 번만 풂; 바이트까지 | 한 번; 같음 |
| S8 가운데 지점이 발산하는 반복(시험용 종류) | 고정점의 닫힌 식 | 허용오차에서 나온 한계 안; `E-LOOP-DIVERGED`, 다음 지점은 풀림 | 적은 대로 |
| S9 거부된 지점, 중단, 결함, 저장 실패, 이미 있는 폴더 | 위의 규칙 | 상태, 말, 종료 코드, 파일 | 적은 대로 |
| S10 `simcase run`, `run(doc).save(out)`, `outdir` | 서로 | 같은 파일과 배열 | 같음 |
| S11 `outdir`로 지점 2개와 12개 | 살아 있는 결과의 수 | 많아야 하나, 끝나면 없음 | 적은 대로 |

성분 sweep을 쓰기 전에 정한 검사입니다
([`tests/simcase/test_sweep_components.py`](../../../../../../tests/simcase/test_sweep_components.py); 판은 1 mm).

| 검사 | 기준 | 기준값 | 측정 |
|---|---|---|---|
| C1 0.1, 0.2, 0.4 m/s의 판; traction이나 고정한 변의 값이 셋인 띠 | 손으로 적은 문서 | 모든 배열이 바이트까지, 시간을 뺀 모든 summary가 같음 | 같음 |
| C3 판의 열 | 알짜 엔탈피 유출 = 들어온 열; 이것을 ρcQ로 나누면 0.2와 0.4 m/s에서 qA/(ρcUHW) | 1e-3; 5 % | 3.5e-4; 2.6 %와 0.7 % |
| C4 벽을 미는 힘 | EαA × 판의 상승의 부피 평균; 속도가 커지면 둘 다 내려감 | 1e-8 | 0.2 m/s에서 2e-15; 내려감 |
| C5 1과 2 MPa를 받는 띠의 자유단 | u가 tL(1 + ν)(1 − 2ν)/(E(1 − ν))만큼 늘어남 | 1e-8 | 통과 |
| C11 다른 속도 사이의 50 m/s | 거부하고, 나머지는 C1처럼 같음 | 적은 대로 | 적은 대로 |

다시 쓰기와 일꾼 프로세스를 쓰기 전에 정한 검사입니다
([`tests/simcase/test_multiphysics_sweep_reuse.py`](../../../../../../tests/simcase/test_multiphysics_sweep_reuse.py)는 더 작게 검사합니다.
코어 4개인 Linux x86-64에서 2027-01-01에 잼). 버스바는 [전류로 뜨거워지는 것](#전류로-뜨거워지고-유체가-식히는-부품)입니다.

| 검사 | 기준 | 기준값 | 측정 |
|---|---|---|---|
| P1 0.8 mm 버스바, 띠, 열 → 모드의 지점 셋; 일꾼 없이, 1, 2, 3개로; 값의 순서를 뒤집어서 | 손으로 적은 문서 | 모든 배열이 바이트까지, 시간을 뺀 모든 summary와 `model.json`이 같음 | 같음 |
| P2 같은 것을 Python에서 스레드를 환경에 맡기고 | 같은 방식으로 혼자 푼 문서 | 버스바와 띠는 같음; 모드는 잼 | 같음. 모드도 0.04 µm에서는 같음; 0.02 µm에서는 스레드 하나일 때와 여럿일 때 모드의 마지막 자리가 다름 |
| P3 하나씩 바꿈: 입구 속도, 출구 traction, 체적력, 점성, 밀도, 유동 모델, 메시 크기, 형상; 전압, 입구 온도, 공기의 열전도율, 응력 없는 온도, 반복의 설정 | 유동 풀이를 셈; 혼자 푼 문서 | 앞의 여덟은 다시 풀고 뒤의 다섯은 풀지 않음; 바이트까지 | 적은 대로; 같음 |
| P3 유동 풀이기의 설정(적은 것과 기본값) | 유동 풀이를 셈 | 다시 풂 | 적은 대로 |
| P4 뒤 지점들을 푼 다음의 보관한 유동; 그 경고 | 첫 지점 때의 바이트; 모든 지점 | 같음; 지점마다 알림 | 적은 대로 |
| P5 거부된 지점, 한 번과 두 번 죽은 일꾼, 예외를 낸 콜백, 죽은 sweep 프로세스 | 위의 규칙; 나머지 지점은 P1 | 적은 대로이고 남은 프로세스가 없음 | 적은 대로 |
| P6 0.5 mm 버스바, 전압 10개, `simcase run` | 이전 버전 | 3배 이상 빠름 | 67.4초와 67.8초, 이전은 256.7초와 246.8초: 적어도 3.6배 |
| P7 그 실행의 최대 메모리 | 이전 버전 | 많아야 10 % 더 | 879 MB와 866 MB, 이전은 891 MB와 897 MB |
| P8 이 쪽의 예제 다섯, 각각 한 번 실행 | 이전 버전 | 모든 배열이 바이트까지, 시간을 뺀 모든 summary가 같음 | 같음 |

P6의 sweep은 일꾼이 둘이면 54.0초에 모든 프로세스를 더해 1,609 MB까지, 셋이면 49.6초에 2,121 MB까지 썼습니다(프로세스 하나는 67.6초, 845 MB).
일꾼마다 유동을 한 번씩 풀기 때문에 이 경우에는 일꾼을 늘려도 크게 빨라지지 않습니다.

재료 값과 대류, 복사의 값을 훑는 기능을 쓰기 전에 정한 검사입니다
([`tests/simcase/test_sweep_more_values.py`](../../../../../../tests/simcase/test_sweep_more_values.py); Linux x86-64에서 2027-01-02에 잼). 막대와 띠는 위의 것이고,
"손으로"는 그 값을 손으로 적은 단일 문서입니다.

| 검사 | 기준 | 기준값 | 측정 |
|---|---|---|---|
| M1 띠: k, σ, E, α, ν; 막대: k; 모드가 있는 슬랩: 코어의 k; 1 mm 버스바: 구리의 k, 공기의 점성; 띠와 막대의 한 면의 열전달 계수, 방사율, 두 주위 온도 | 손으로 적은 문서 | 모든 배열이 바이트까지, 시간을 뺀 모든 summary와 `model.json`이 같음 | 같음 |
| M2 1.25 mm 막대, k, σ, E, α마다 두 값 | 상승 × k, 상승 / σ, 벽의 힘 / E와 / α가 두 값에서 같음; 가장 큰 상승은 σV²/(8k) | 1e-8; 1e-2 | 5e-15; 2.3e-3 |
| M3 오른쪽 끝이 h로 T∞에, 또는 ε으로 T_a에 닿은 막대, 둘 다 훑음 | θ(L) = (qL²/2 + hL(T∞ − 300 K))/(k + hL), q = σ(V/L)²; kθ/L = qL/2 − εσ_SB(T⁴ − T_a⁴)의 근 | 상승의 1e-2 | 많아야 1.6e-4 |
| M4 다시 푸는 물리: k → 열과 응력; σ → 모두; E, α, ν → 응력만; h, T∞, ε, T_a → 열과 응력 | 풀이 수를 셈 | 정확히 이것만 | 적은 대로 |
| M5 버스바 위의 유동: 구리의 k, σ, E와 공기의 k; 공기의 점성과 밀도 | 유동 풀이를 셈; 손으로 적은 문서 | 앞의 넷은 다시 풀지 않고 뒤의 둘은 다시 풂; 바이트까지 | 적은 대로; 같음 |
| M6 프로그램이 닿지 않는다고 잘못 볼 물리 | 지점마다 그 물리의 view 글을 견줌 | 다시 풀고 지점은 손으로 적은 것과 같음 | 적은 대로 |
| M7 표, 모델, 라이브러리 참조, 목록, 기록 전체, 문서의 어느 물리도 읽지 않는 성질, `convection` 아래의 다른 키 | `study.parameter`의 `E-CONTRACT`와 까닭을 알리는 말 | 적은 대로 | 적은 대로 |
| M8 일꾼 둘로 푼 재료 값 sweep | 일꾼 없이 푼 것 | 바이트까지 | 같음 |
| M9 전에 받던 sweep | S1에서 S11, C1에서 C11, P1에서 P8 | 그 시험들, 고치지 않고 | 통과; 재료 값을 거부한다던 한 줄은 고침 |

`simcase run --resume`을 쓰기 전에 정한 검사입니다
([`tests/simcase/test_run_resume.py`](../../../../../../tests/simcase/test_run_resume.py); Linux x86-64에서 2027-01-02에 잼). "한 번에"는 같은 문서를 새 폴더에 `simcase run`한 것입니다.

| 검사 | 기준 | 기준값 | 측정 |
|---|---|---|---|
| R1 중간에 죽거나 중단된 실행을 `--resume`으로 이음, 일꾼 없이와 둘로 | 한 번에 푼 폴더 | 모든 배열이 바이트까지, 다른 파일은 시간, `reused`, 끊긴 뒤 첫 지점의 기록 말고 모두 같음 | 같음 |
| R2 끝나 있던 지점 | 그 전의 파일 | 하나도 다시 쓰지 않음 | 적은 대로 |
| R3 다른 문서의 폴더, 다른 버전의 simcase로 푼 폴더, 버전을 적지 않은 폴더, 다른 프로세스가 풀고 있는 폴더, sweep이 아닌 폴더; sweep이 없는 문서 | 까닭을 말하고 거부, 종료 코드 1(문서는 2) | 바뀐 파일이 없음 | 적은 대로 |
| R4 남은 지점이 없는 폴더 | 그렇다고 말함; 한 번에 푼 것의 종료 코드 | 바뀐 파일이 없음 | 적은 대로 |
| R5 없는 폴더 | `--resume` 없는 실행 | 같음 | 같음 |
| R6 `--resume` 없는 `simcase run` | 이전 버전 | 남은 지점 없이 스스로 끝나면 같은 파일, 같은 거부 | 같음; 지점을 남기고 끝난 폴더에는 `unfinished.json`도 있음 |
| R7 메모리가 모자라 거부된 지점 | 한 번에 푼 폴더 | 다시 풂; R1처럼 | 적은 대로 |

## 결과: `multiphysics-run-v1`

sweep의 폴더에는 지점마다 이런 폴더가 하나씩 있습니다([위](#sweep-값-하나-여러-지점)).

```
<out>/
  summary.json    result "multiphysics-run-v1", format, name, diagnostics, defaults_applied,
                  solve_order, physics, couplings, loops, timing
  model.json      읽은 그대로의 문서
  log.txt
  heat1/          열 결과, 그 자체 식별자와 함께(summary.json, fields.npz, log.txt;
                  results.plots가 true이고 그 종류가 그림을 그리면 results.png)
  modes1/         모드 결과, 그 자체 식별자와 함께
```

- `solve_order`는 실제로 쓴 순서이며 묶음의 목록입니다(`[["heat1"], ["modes1"]]`).
- `physics.<이름>`은 유형, 그 물리 자체 결과의 식별자, 폴더를 줍니다. 폴더마다 그 종류의 평소 결과
  파일이 있고 결합된 입력으로 계산한 것입니다. 단일 물리 결과는 식별자를 그대로 씁니다. 물리마다의
  `model.json`은 없습니다. 물리를 풀 때 쓴 뷰는 사용자가 쓴 문서가 아니고, 결합 입력 없이는 그 결과를
  내지 않기 때문입니다.
- `couplings.<이름>`은 `from`, `to`, `quantity`, `unit`, `transfer`, 필드 `location`,
  `mesh_signature`(`"match"`), `max_abs_difference`(전달이 만든 가장 큰 변화, `same_mesh`에서는
  `{"value": 0.0, "unit": "K"}`, 0이 아니면 실행 실패)를 적습니다. `conservation_residual`은 일률
  물리량(W, W/m, W/m², W/m³; 요소 필드는 값 × 넓이, 절점 필드는 집중 P1 적분. 3D 성분에서는 사면체마다
  값 × 부피, 절점 필드는 사면체 부피의 4분의 1씩을 그 절점들에)에서 |Σ 보냄 − Σ 받음| / |Σ 보냄|이고,
  온도를 비롯한 다른 물리량에서는 null입니다.
- `loops`는 실행한 반복마다 `physics`, `method`, `tolerance`, `relaxation`, `iterations`,
  `converged`, `residuals`(첫 반복 다음부터 반복마다 `{"value", "unit"}` 하나)를 적습니다. 순환이
  없는 문서에서는 비어 있습니다.
- 모드 폴더의 `fields.npz`에는 결합 입력이 더해집니다. `temperature`(K, 삼각형마다 값 하나, 쓴 P1
  평균)와 `refractive_index`(연구 지점마다 행 하나, 삼각형마다 값 하나, 손실이 있으면 exp(−iωt)의
  n + i k)입니다.

## Python

```python
from simcase import Document, multiphysics, run

doc = Document.load("examples/simcase/multiphysics_heated_slab.json")
doc.views["modes1"]                       # 항목 하나의 단일 물리 뷰
result = run(doc, verbose=False)          # multiphysics.MultiphysicsRunResult
result.solve_order                        # [['heat1'], ['modes1']]
result.results["modes1"].effective_index  # 결합된 온도로 계산한 모드 결과
result.couplings["heat_to_optics"]        # 결합 기록
result.save("heated_slab_results")
```

sweep에 `run(doc)`을 부르면 `multiphysics_sweep.MultiphysicsSweepResult`가 나옵니다. `points`는 위의 항목들이고
`results[k]`는 지점 `k`의 결과이며, `save`할 때까지 모두 메모리에 있습니다. `multiphysics.run(doc, outdir="volts")`은
`simcase run`처럼 지점이 끝날 때마다 저장하고 들고 있지 않습니다. 파일은 같습니다. `outdir` 없이 부르면
메시나 유동을 다시 쓴 지점들이 같은 객체를 함께 가지므로 그 배열을 고치지 마십시오. `outdir`과 함께 `workers=2`를 주면 프로세스
둘로 지점을 풉니다. 프로세스마다 스크립트를 불러오므로 스크립트의 일은 `if __name__ == "__main__":` 아래에 두십시오.
`resume=True`는 중간에 끝난 sweep의 폴더에서 이어 갑니다. `multiphysics.run(doc, outdir="volts", resume=True)`는 그 안의 `done`과 `refused` 지점을
그대로 두고 나머지를 풉니다. 메모리가 모자라 거절된 지점은 다시 풉니다. 그러면 폴더는 시간과 `reused` 목록 말고는 한 번에 푼 sweep의 것과 같고, 지점의 기록은 일꾼을 쓸 때처럼 다를 수
있습니다. 폴더의 `model.json`과 다른 문서는 거절하고 아무것도 바꾸지 않습니다. 폴더가 같은 판의 simcase가 쓴 것인지는 부르는 쪽이 알아야 합니다.
판이 다르면 지점끼리 다를 수 있습니다.
`multiphysics_sweep.swept_quantity(tree, parameter)`는 sweep이 바꿀 수 있는 `parameter`이면 적힌 값과 그 양의 이름을, 아니면 None을
돌려줍니다.

`multiphysics.run(doc, on_event=callback)`은 진행 표시를 위해 단계마다 JSON 데이터 dict 하나로
`callback`을 순서대로 부릅니다. 풀기 전에 항목의 메시를 만들 때마다 `physics_preparing`, 물리마다 `physics_started`와 `physics_finished`(`seconds` 포함),
받아들인 반복에서는 `loop_started`, 잰 잔차마다 `loop_iteration`(`iteration`, `residual`, `unit`),
`loop_finished`(`iterations`)입니다. sweep은 이 사건들에 `point`를 더하고, 지점마다 앞뒤에
`point_started`(`point`, `points`, `authored`)와 `point_finished`(`status`, `seconds`, 그리고 이때 이미 `summary.json`에 적힌 그 지점의 항목
`entry`도 포함)를 보냅니다. `workers`를 쓰면 지점 안의 사건은 오지 않습니다. 대신 `points_running`이 약 1초마다 풀고 있는 `points`를 알리고,
`workers_reduced`(`asked`, `workers`, `peak_bytes`, `available_bytes`)가 메모리 때문에 줄인 수를 알립니다. 콜백에서 난 예외는 sweep과 그
프로세스를 끝냅니다. 끝난 지점은 `outdir`에 남고 나머지는 `cancelled`입니다.

`multiphysics.run(doc, on_result=keep)`은 물리 하나가 풀리자마자, 그 물리의 `physics_finished` 사건보다 먼저
`keep(name, result)`를 부릅니다. `result`는 돌려받는 결과의 `results[name]`이 가리키는 바로 그 객체입니다.
받아들인 반복의 물리들은 반복이 수렴했을 때 한 번씩, `loop_finished`보다 먼저 넘어옵니다. 그래서 콜백에서
실행을 끝내는 쪽은 그 전에 풀린 것을 가지고 있게 됩니다. Studio가 3D 사슬을 멈출 때 이렇게 합니다. 두 콜백
가운데 어느 쪽에서든 예외가 나면 실행은 그 예외로 끝납니다. `on_result`를 주지 않으면 실행과 사건과 결과는
전과 같습니다.

## 결합 훅은 내부용입니다

종류는 결합 훅(`PhysicsKind.coupling`, `multiphysics.CouplingHook`)으로 다중물리 문서에 참여합니다.
이 릴리스에서 훅은 simcase 내부용이며 [공급자 프로토콜](providers.md)의 일부가 아닙니다. 그래서 다른
공급자의 종류는 아직 결합에 참여할 수 없습니다. 그 manifest에는 입력 포트를 이미 밝힐 수 있습니다.

## 검증

[답이 공개된 연결 문제 다섯 개](coupled_problems.md)는 돌리고 고쳐 쓸 수 있는 문서입니다.

구현 전에 미리 등록했습니다. 예제의 형상에서 검사합니다(n₀ 3.48, dn/dT 1.8e-4 1/K인 0.22 µm 코어가
n₀ 1.444, dn/dT 1.0e-5 1/K인 클래딩으로 된 2.4 µm 창의 폭 1.0 µm 전체를 가로지름, T_ref 300 K,
λ 1.55 µm, 스칼라 정식화, 왼쪽·오른쪽 PMC, 위·아래 PEC). 옆면이 PMC이면 모드가 x에 의존하지 않으므로
2D 문제는 PEC 벽 사이의 1D TE 슬랩입니다. 시험은
[`tests/simcase/test_multiphysics_heat_optics.py`](../../../../../../tests/simcase/test_multiphysics_heat_optics.py)와
[`tests/simcase/test_multiphysics_document.py`](../../../../../../tests/simcase/test_multiphysics_document.py)입니다.

| 검사 | 독립 기준 | 기준값 |
|---|---|---|
| V1 균일 ΔT = 10 K(위·아래 310 K, 옆면 단열) | PEC로 둘러싼 슬랩의 정확한 분산 관계 kd = atan(γ coth(γ t_s)/κ) + atan(γ coth(γ t_c)/κ): n_eff 2.851738985 → 2.853529512, 변화 1.79053e-3 | h = 0.04 µm: n_eff 3e-3, 변화 5e-3 상대; h = 0.02 µm: 1e-3과 2e-3 |
| V1 일관성(스칼라와 벡터) | 독립 아님: 올린 굴절률을 직접 쓴 실행 | \|Δn_eff\| ≤ 1e-12 |
| V2a 300 K / 400 K, 옆면 단열 | 직렬 층 열전도의 닫힌 해(y에 대해 조각별 선형) | 모든 절점에서 1e-8 K 이내(h = 0.02 µm) |
| V2b 결합 n_eff, h = 0.04, 0.02, 0.01 µm | 정확한 n(y)를 쓴 TE 방정식의 1D P1 FEM, 요소 48 000개: 2.86159710 | 관측 차수 [1.8, 2.2]; 가장 고운 메시의 오차가 Richardson 추정의 0.5–2배; 외삽값 상대 1e-5 이내; 가장 고운 메시 2.5e-4 이내 |
| V3a V2a의 열에서 dn/dT = 0(스칼라와 벡터) | 결합하지 않은 단일 물리 문서 | 비트 단위로 같음: n_eff, 필드, 메시 배열, 후처리, summary 값 |
| V3b 모든 면 300 K, 열원 없음 | 결합하지 않은 단일 물리 문서 | V3a처럼 비트 단위로 같음 |
| V4 단일 물리는 그대로 | 배포한 모든 예제의 변경 전후 | validate 출력, fields.npz 배열, 시간을 뺀 summary와 metadata, model.json, results.png가 같음 |

## 이 릴리스에 없는 것

- [sweep](#sweep-값-하나-여러-지점)에서: 형상과 메시의 값, 재료의 표와 모델, 벡터 전체나 그 방향, 여러 값을 한꺼번에 바꾸기, 여러 지점이 함께
  쓰는 메시, 지점 사이의 모드 짝짓기.
- `same_mesh`가 아닌 전달.
- 3D 성분에서는 위의 사슬(한 방향, 또는 전기 전도도가 온도를 따르는 것)과 식힌 부품(전류로 뜨거워지는 것 포함) 말고는 모두. 결합된 온도를 받는 구조 항목의 10절점 사면체, 육면체, 온도를 따르는 열전도도, 과도 유형([과도 연구](#켜고-끄는-전류)의 `thermal.transient3d`는 됨),
  구성원으로서의 묶음 `joule.steady3d`, 서로 다른 메시의 구성원은 거부합니다. 구성원마다 자기 메시를
  만들므로 구성원 셋의 사슬은 형상을 세 번 메시합니다. Studio의 다중물리 쪽은 3D 사슬을 한 방향이든 반복이 있든 실행하고, 세
  유형을 편집하며, 결과를 보여 줍니다([작업 공간의 3D 사슬](workspace.md#3d-사슬-전기전도--열--열응력)).
  그 쪽이 실행하는 크기를 넘는 사슬은 `simcase run`으로 실행합니다.
- [과도 연구](#켜고-끄는-전류)에서: 유체, 관성, 여러 번 켜고 끄기나 표를 따르는 전압, 실행이 고르는 걸음, 값의 sweep.
- 결합에 참여하는 다른 공급자의 종류(훅은 내부용입니다).
- 시간에 따른 2D 공액 열: `thermal.transient_conjugate2d` 항목은 다중물리 문서에 들어가지 않습니다. 2D에서는 부품에 걸리는 유체의 힘과 부품 안
  전류의 열도 없습니다.
  3D에서는 고체에 걸리는 유체의 압력, 그리고 온도를 따르는 유체의 물성.
