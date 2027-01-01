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
`study.type`은 `"single"`(기본값)이나 `"sweep"`입니다.

## 물리 항목마다 그 종류가 검증합니다

`physics.<이름>` 항목은 그 유형을 맡은 종류가 단일 물리 문서를 읽을 때와 똑같이 읽습니다. 읽기는
항목마다 *뷰*를 만듭니다. 뷰는 공유하는 `geometry`, `mesh`, `results`와 그 항목 하나, `study`(sweep은
그 값을 바꾸는 물리의 뷰에만), 그 종류가 읽는 것만 남긴 재료 기록으로 이루어진 `"0.3"` 문서입니다.
다른 물리가 읽는 물성은 뷰에서 뺍니다(그 물리가 검사합니다). 어떤 물리도 읽지 않는 물성은
남겨서 값을 검사하고 쓰이지 않는다고 알립니다(`I-UNUSED-PROPERTY`). 진단은 문서 경로를 그대로
쓰고, 두 뷰가 공유 블록에 대해 같은 진단을 내면 한 번만 알립니다.

물리 이름은 식별자(문자, 숫자, `_`)입니다. 결합을 지원하는 유형은 2D 영역에서
`electric.steady2d`, `thermal.steady2d`, `mechanics.thermoelastic2d`, `em.modes2d`, 그리고 `3d` 성분
하나에서 `electric.steady3d`, `thermal.steady3d`, `mechanics.thermoelastic3d`입니다
([3D 성분의 같은 사슬](#3d-성분의-같은-사슬)). 다른 유형은 `physics.<이름>.type`에서 `E-CONTRACT`를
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
  합니다. 서로 다른 메시 사이의 투영은 나중에 따로 승인할 전달입니다.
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
  항목만 읽습니다. `W-P1-LOCKING`은 더 작은 요소만 권합니다. 단독 문서에 먼저 권하는 `element_order` 2는
  결합된 온도와 함께 쓰면 거부하기 때문입니다.
- 열에서 되돌아오는 연결이 없으면 전류의 열은 한 방향이고 전도도는 상수입니다. 온도를 되돌려 연결하면 전기 전도도가 온도를
  따를 수 있습니다([아래](#온도를-따르는-전도도)). `thermal_conductivity`의 모델이나 온도 표는 2D 영역에서처럼 거부하고,
  참조로 이름만 적은 표(`"thermal_conductivity": "physmat:…"`)도 거부합니다.
- 전류의 열에 견주어 메시가 너무 거칠면 열 항목에서 알립니다. [`joule.steady3d`](joule_steady3d.md#한계)가
  자기 열에 대해 알리는 것과 같습니다: `physics.<heat>.heat_source_density`에서 `W-SOURCE-RESOLUTION`
  (`the coupled heat source in region … bends the temperature by …`). `physics.<heat>.accept`로 확인합니다.
  이 검사는 `joule.steady3d`에 있는 것, 곧 대류와 열유속만 압니다. `radiation`, `natural_convection`,
  `enclosure_radiation`이 걸린 면의 모서리는 검사에서 빼고, `thermal_conductivity`가 방향마다 값을 가지면
  검사하지 않습니다.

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
  `W-CONDUCTIVITY-RESOLUTION`, `W-THERMAL-RUNAWAY`(`physics.<dc>.prescribed_electric_potential`). 마지막 것은 반복이
  수렴했을 때 한 번 검사합니다. `radiation`, `natural_convection`, `enclosure_radiation`이 있거나 열전도도가 방향마다 다르면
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
반복에는 이 어림이 없습니다. 원하는 정확도보다 훨씬 작은 tolerance를, 이를테면 제안하는 1e-6 K를 쓰십시오.

### 거부

모두 메시를 만들기 전에 거부합니다.

| 문제 | 코드와 경로 |
|---|---|
| 연결 없이 전도도 모델이나 표 | 전과 같이 `materials.<m>.electrical_conductivity`에서 `E-CONTRACT` |
| 연결 없이 `initial_temperature` / 반복인데 그 값이 없음 | `physics.<dc>.initial_temperature`에서 `E-CONTRACT` / `E-KEY-MISSING` |
| 연결은 있는데 모든 전도도가 상수 | `couplings.<이름>.to`에서 `E-CONTRACT` |
| 연결은 있는데 받아들인 반복이 없음 | `study.loops`에서 `E-COUPLING-CYCLE`, 더할 항목과 함께 |
| `dc.joule_power_density`로 판정하는 반복 | `study.loops[i].tolerance.port`에서 `E-CONTRACT`: 완화하지 않는 장이라 잔차가 없음 |
| 시작, 고정, 주변 온도가 모델의 범위 밖 | 그 값에서 `E-OUTSIDE-VALID`(physmat 표는 `E-DOMAIN`) |

이 연결은 3D 성분에만 있습니다. `electric.steady2d`에는 온도 입력이 없습니다. Studio의 다중물리 쪽은 이런 문서를 열고
검사하지만 실행하지는 않으며 그 이유를 말합니다. 실행은 `simcase run`으로 합니다.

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

내장 유형 가운데 순환을 이루는 쌍은 하나, `electric.steady3d`와 `thermal.steady3d`입니다
([온도를 따르는 전도도](#온도를-따르는-전도도)). 이 반복에서는 전류의 열을 완화하지 않습니다. 열 풀이는 언제나 방금 푼 전기 풀이의
열을 받고, CAD 연구의 반복처럼 온도만 완화합니다. 둘 다 완화하면 w가 1보다 작을 때 두 가지가 잘못됩니다. 저장된 열이 마지막
전류의 열이 아니라 지난 전류들의 열을 섞은 값이라서 전기 전력과 열이 맞지 않습니다. 그리고 두 번째 반복의 잔차가 실제의 약 w배로
작게 나옵니다. 열이 w만큼만 움직였기 때문입니다. 종류는 이런 입력을 자기 훅(`as_sent`)에 적습니다. 다른 종류는 적지 않으며, 다른
반복은 모두 전처럼 모든 장을 완화합니다. 완화하지 않는 장에는 잔차가 없으므로 tolerance를 걸 수 없고, 제안하는 항목은
`heat.temperature`에 겁니다. 이 반복에는 시작값, 곧 전기 항목의 `initial_temperature`도 있습니다. 그래서 `physics` 블록의 순서와
상관없이 반복마다 전기 항목을 먼저 풀고, 첫 잔차를 첫 반복에서 잽니다.

## 결과: `multiphysics-run-v1`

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

`multiphysics.run(doc, on_event=callback)`은 진행 표시를 위해 단계마다 JSON 데이터 dict 하나로
`callback`을 순서대로 부릅니다. 물리마다 `physics_started`와 `physics_finished`(`seconds` 포함),
받아들인 반복에서는 `loop_started`, 잰 잔차마다 `loop_iteration`(`iteration`, `residual`, `unit`),
`loop_finished`(`iterations`)입니다.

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

- 다중물리 sweep의 실행. `study.type: "sweep"`과 그 매개변수 경로(물리 항목 하나의 값,
  `physics.<이름>.…`)는 검증하고, `simcase run`은 sweep을 `study.type`에서 `E-CONTRACT`("a multiphysics
  sweep is validated but not run in this release")로 거부합니다. 두 사슬의 구성원처럼 그 종류가 단일 study만 받는
  물리의 값을 훑는 sweep은 검증에서 그 종류가 거부합니다(`study.type`에서 `E-CONTRACT`).
- `same_mesh`가 아닌 전달.
- 3D 성분에서는 위의 사슬(한 방향, 또는 전기 전도도가 온도를 따르는 것) 말고는 모두. 결합된 온도를 받는 구조 항목의 10절점 사면체, 육면체, 온도를 따르는 열전도도, 과도 유형,
  구성원으로서의 묶음 `joule.steady3d`, 서로 다른 메시의 구성원은 거부합니다. 구성원마다 자기 메시를
  만들므로 구성원 셋의 사슬은 형상을 세 번 메시합니다. Studio의 다중물리 쪽은 한 방향 3D 사슬을 실행하고, 세
  유형을 편집하며, 결과를 보여 줍니다([작업 공간의 3D 사슬](workspace.md#3d-사슬-전기전도--열--열응력)).
  그 쪽이 실행하는 크기를 넘는 사슬은 `simcase run`으로 실행합니다.
- 결합에 참여하는 다른 공급자의 종류(훅은 내부용입니다).
- 공액 열 → 열응력: `thermal.conjugate2d`/`3d` 항목은 온도장을 응력 항목에 넘기지 않습니다. 오늘 이어지는 것은 경계면
  열전달 계수(`mechanics.thermoelastic3d`의 `convection`으로 씀)와 [공액 열전달](conjugate_heat.md#열응력으로-이어-가기)의
  Python 경로입니다.
