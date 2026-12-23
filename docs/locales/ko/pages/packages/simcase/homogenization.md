# 주기 단위 셀의 유효 물성(균질화 문서)

[English](../../../../../packages/simcase/homogenization.md) | **한국어**

[문서 홈](../../index.md)

네 문서 유형이 주기 미세구조의 유효 강성이나 유효 열전도도를 단위 셀 하나에서 구합니다. 섬유, 비아, 층, 충전 복합재가 대상입니다. P1 삼각형이나 사면체에서 [`galerkin.homogenization`](../galerkin/homogenization.md)을 부릅니다. Python과 명령줄에서 실행하며, 2D 유형은 Studio의 [2D 물리 화면](workspace.md#2d-물리-위상-최적화와-주기-셀)에서도 엽니다. 3D 유형은 [3D 화면](studio_3d.md#주기-셀)에서 엽니다.

| 유형 | 구성 요소 | 결과 |
|---|---|---|
| `mechanics.homogenization2d` | `2d` | [xx, yy, xy]의 평면 강성(3 × 3), Pa |
| `thermal.homogenization2d` | `2d` | 면내 열전도도(2 × 2), W/(m K) |
| `mechanics.homogenization3d` | `3d` | [xx, yy, zz, yz, xz, xy]의 강성(6 × 6), Pa |
| `thermal.homogenization3d` | `3d` | 열전도도(3 × 3), W/(m K) |

전단 변형률은 공학 변형률(γ = 2ε)입니다.

```sh
python -m simcase example homogenization_fiber_composite -o fiber.json
python -m simcase run fiber.json -o fiber
```

```python
from simcase import Document, run

result = run(Document.load("fiber.json"))
result.tensor                 # (3, 3) Pa
result.solution.stress        # (3, T, 3) Pa, 단위 변형률마다 한 행
```

다른 예제는 [`homogenization_via_sheet.json`](../../../../../../examples/simcase/homogenization_via_sheet.json)(`thermal.homogenization2d`)과 [`homogenization_layer_stack.json`](../../../../../../examples/simcase/homogenization_layer_stack.json)(`mechanics.homogenization3d`)입니다.

## 키

문서에는 구성 요소가 하나인 버전 1 형상 블록이 있습니다. `materials.<m>`은 `youngs_modulus`와 `poisson_ratio`, 또는 등방 상수 `thermal_conductivity` 하나를 줍니다. `mechanics.homogenization3d` 문서의 재료는 `linear_expansion_coefficient`와 `thermal_conductivity`도 줄 수 있습니다. 셀의 모든 재료가 준 물성은 유효값이 결과에 나오고, 일부만 준 물성은 `I-UNUSED-PROPERTY`로 알립니다. `mesh.element_size`는 필수입니다. `physics.<n>`:

| 키 | 뜻 |
|---|---|
| `cell` | 필수. `"whole"`: 구성 요소의 영역이 셀입니다. `"mirrored_quarter"`(2D)나 `"mirrored_octant"`(3D): 영역을 위쪽 변들에 대해 거울 복사한 것이 셀입니다 |
| `plane` | `mechanics.homogenization2d`에서만 필수: `"strain"` 또는 `"stress"` |

하중, 지지, 온도는 받지 않습니다. 풀이가 단위 거시 변형률이나 온도 기울기를 스스로 겁니다. 그런 키는 이름을 들어 거부합니다.

## 어떤 셀을 그릴까

풀이는 경계 절점마다 맞은편 절점과 묶으므로, 마주 보는 변의 절점이 짝이 맞아야 합니다.

- **2D 전체 셀은 짝이 맞습니다.** 예외는 아래의 하나입니다. 마주 보는 변의 절점이 같게 나오면 그 메시를 씁니다. 다르면 [변의 짝을 맞춰](../meshine/overview.md#짝을-맞춘-변) 다시 메시합니다. 이때 로그에 알리고, 요약의 `cell_sides.mesh`가 `as_meshed` 대신 `paired`가 됩니다. 같은 그림도 요소 크기에 따라 어느 쪽이든 될 수 있습니다.
- **예외: 아주 조금 어긋나게 그린 두 부분.** 개재물의 두 부분이 마주 보는 변에 닿는 자리가 셀 크기의 약 3e-9에서 2e-6만큼 어긋나면, 메시를 만들지 못해 거부할 때가 많습니다. 두 부분에 마지막 자리까지 같은 좌표를 주십시오.
- **변에 걸친 개재물은 나머지 부분을 맞은편 변에도 그려야 합니다.** 셀은 그린 대로 반복됩니다. 왼쪽 변에만 그린 원은, 이어 붙인 자리에 재료 경계가 있는 셀로 풀립니다. 셀을 가로질러 그린 층도 똑같이 만나고 그것은 옳은 그림이므로 거부하지 않습니다. `cell_sides.material_change_share`는 x와 y에 수직인 변에서 서로 만나는 두 재료가 다른 길이의 비율입니다. 이어지는 그림은 0, 그 축을 따라 쌓은 층은 1입니다. 로그는 셀을 다시 메시했을 때만 0보다 큰 비율을 알립니다. 그 밖에는 요약에서 확인하십시오.
- **3D 층 적층**(`layers` 특징 하나)은 시도한 메시에서 모두 맞았습니다.
- **개재물이 있는 3D 전체 셀**(원기둥, 구, 상자)은 시도한 메시에서 한 번도 맞지 않았습니다.
- **거울 복사한 셀은 항상 맞습니다.** 미세구조가 셀의 가운데 선이나 면에 대해 대칭이어야 합니다. 아래쪽 1/4이나 1/8을 그리거나, 대칭인 전체 셀을 영역으로 그대로 둡니다. 뒤의 방법에서는 거울 복사한 것이 같은 격자의 셀 2 × 2개나 2 × 2 × 2개이므로 유효 텐서는 같고 크기가 네 배나 여덟 배입니다. 3D의 1/8로는 잘라야 하는 원기둥과 구도 이 방법으로 풉니다.

거부(`physics.<n>.cell`의 `E-CONTRACT`)는 짝이 없는 절점 수를 알려 줍니다. 2D에서는 변의 짝을 맞춘 메시도 만들 수 없는 셀만 거부합니다. 3D에서는 마주 보는 면의 경계 삼각형도 비교합니다. 엔진만 쓰면 절점만 확인합니다.

셀은 채워져 있어야 합니다. 빈 영역이나 특징이 다 채우지 않는 영역은 거부합니다. 빈 곳에는 강성이나 열전도도가 작은 재료를 주십시오. 전체 셀의 미지수는 2D에서 500,000개, 3D에서 110,000개까지입니다(`E-MESH-COUNT`).

## 결과

`fields.npz`에는 전체 셀의 메시와 다음이 들어 있습니다.

- `elasticity_tensor`, `displacement`(단위 변형률마다 평균 0인 주기 요동 하나), 요소별 `stress`, 또는
- `thermal_conductivity`, `temperature`(단위 기울기마다 요동 하나), 요소별 `heat_flux`.

재료가 열 물성을 준 3D 강성 결과에는 `linear_expansion_coefficient`(여섯 성분, 1/K, 공학 전단), `free_expansion_displacement`와 `free_expansion_stress`(평균 응력 없이 1 K 데운 셀), `thermal_conductivity`(3 × 3)도 들어갑니다. 나머지 결과는 바뀌지 않습니다.

`summary.json`에는 행별 텐서, `component_order`, 셀 크기, 영역별 재료와 분율, `relative_asymmetry`(max |C − Cᵀ| / max |C|)가 더 있습니다. 정확한 텐서는 대칭이므로 이 값은 반올림의 크기를 보여 줍니다. 아래 검사에서는 1e-12보다 작고, 재료 차이가 아주 크면 커집니다(1e10:1에서 1.2e-5를 봄).

**공학 상수.** 실행은 영률이 아니라 텐서를 줍니다. 3D 셀의 영률은 그 역행렬인 유연도에 있습니다. 층 적층을 `-o stack`으로 실행했을 때:

```python
import json
import numpy as np

s = json.load(open("stack/summary.json"))
C = np.array([row["values"] for row in s["elasticity_tensor"]])
S = np.linalg.inv(C)
print("E_x, E_y, E_z", 1 / np.diag(S)[:3] / 1e9, "GPa")
print("nu_xy, nu_xz", -S[1, 0] / S[0, 0], -S[2, 0] / S[0, 0])
print("G_yz, G_xz, G_xy", 1 / np.diag(S)[3:] / 1e9, "GPa")
```

33.0, 33.0, 8.67 GPa, 푸아송 비 0.344와 0.386, 1.91, 1.91, 12.3 GPa가 나옵니다. E_z와 ν_xz까지 모두 층판의 정확해와 같습니다. 축 방향으로 직교 이방성이 아닌 셀은 상수가 이보다 많습니다. 2D 셀에서 3 × 3 텐서의 역행렬은 평면 응력이면 판의 E_x, E_y, G_xy를 주고, 평면 변형률이면 재료의 영률이 아니라 구속된 값을 줍니다.

## 결과를 재료로 쓰기

3D 셀의 결과는 다른 문서에서 그 미세구조를 대신할 수 있습니다. `simcase material`은 결과를 `materials` 항목으로 출력하거나, 그 항목을 더한 문서 사본을 씁니다.

아래를 `board.json`으로 저장합니다. 위층도 우선은 심재(`core`)와 같은 재료인 기판입니다.

```json
{
  "openphysics": "0.3",
  "name": "Board of build-up on a core, pulled",
  "geometry": {"version": 1, "components": {"board": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 2},
    "background": {"material": null},
    "features": [
      {"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "core", "thickness": 1, "material": "core"},
        {"name": "build_up", "thickness": 1, "material": "core"}]}]}}},
  "materials": {
    "core": {"youngs_modulus": "24 GPa", "poisson_ratio": 0.2}},
  "physics": {"load": {"type": "mechanics.elasticity3d",
    "supports": {"left": "fixed"},
    "traction": {"right": ["1 MPa", "0 MPa", "0 MPa"]}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

```sh
python -m simcase run examples/simcase/homogenization_layer_stack.json -o stack
python -m simcase material stack
python -m simcase material stack --into board.json --name build_up -o board_with_stack.json
```

마지막 명령이 재료를 더하지만, 아직 그 재료를 쓰는 영역은 없습니다. `board_with_stack.json`에서 층 `build_up`의 `material`을 `core`에서 `build_up`으로 바꾸고 풉니다.

```sh
python -m simcase run board_with_stack.json -o board
```

최대 변위는 0.572 µm입니다. 사본이 그대로는 거부되는 문서여도 `simcase material`은 사본을 쓰고 이유를 알려 줍니다.

Python에서는 `simcase.homogenized_material("stack")`이나 실행 결과를 넣은 호출이 `material`(항목), `physics_type`, `deviation`을 가진 객체를 줍니다. 항목에는 숫자가 그대로 들어가고 `source`가 어떤 셀인지 적습니다. 문서가 결과 폴더를 가리키지는 않습니다. 이미 있는 파일은 덮어쓰지 않습니다. `simcase.material_of_files(summary, fields)`는 폴더 대신 두 파일, 곧 `summary.json`의 바이트와 연 `fields.npz`를 읽습니다. `simcase.add_material(document, name, material)`은 `(사본, omitted)`를 줍니다. 작성한 문서(dict)에 항목을 더한 것과, 열전도도 값 셋을 뺐을 때의 이유이며 빼지 않았으면 `None`입니다.

- **강성**은 셀의 x, y, z를 축으로 하는 [`orthotropic`](mechanics_thermoelastic3d.md#직교이방성-재료) 기록이 되며 `mechanics.elasticity3d`에서 씁니다. 부품의 축이 다르면 `material_axes`를 주십시오.
- **열응력.** 셀의 재료가 `linear_expansion_coefficient`와 `thermal_conductivity`를 주었으면 항목에도 들어가고, 그대로 `mechanics.thermoelastic3d`에서 쓸 수 있습니다. 기록에는 전단 열팽창이 없습니다. 그래서 붙잡은 물체의 열응력을 1 % 넘게 잃는 셀은 거부합니다.
- **열전도도**는 모든 방향에서 1 % 안으로 맞으면 대각합의 3분의 1인 숫자 하나가 됩니다. 그렇지 않으면 층 적층처럼 셀의 x, y, z를 따른 [값 셋](thermal_steady3d.md#재료-축을-따른-열전도율)이 됩니다. `material_axes`가 기록과 함께 돌립니다. 이 축들 사이의 결합도 1 %를 넘는 셀은 열전도도를 주지 않습니다. 열전도도 결과는 거부하고, 강성 결과에서는 열전도도만 빼고 이유를 `source`와 오류 출력에 적습니다.
- **값을 하나만 읽는 문서.** 값 셋은 `thermal.steady3d`, `thermal.transient3d`, `mechanics.thermoelastic3d`가 읽습니다. 다른 종류의 문서에 넣으면(`--into`나 Studio) 재료에서 `thermal_conductivity`를 빼고 같은 자리에 이유를 적습니다. 문서에 필요하면 직접 주십시오. 열전도도 결과는 넣을 것이 남지 않으므로 거부합니다. 강성 결과는 `mechanics.elasticity3d`, `mechanics.thermoelastic3d`, `mechanics.hygrothermal3d` 문서에만 넣습니다. 그 기록이 3D 고체의 것이기 때문입니다. 다른 종류는 아무것도 쓰기 전에 거부합니다. 층마다 탄성 계수 둘을 받는 판과 셸도 거부합니다. 열 문서에 쓰려면 셀을 `thermal.homogenization3d`로 푸십시오.
- **Studio에서는** 3D 실행을 [재료로 두고](studio_3d.md#주기-셀) 다음에 여는 문서에 넣습니다.
- **얼마나 맞는지**는 `source`에 적힙니다. 셀의 텐서 대신 기록을 썼을 때 어떤 변형률에서든 생길 수 있는 변형 에너지의 가장 큰 상대 오차입니다(열전도도에서는 ∇T·K∇T의 오차). 1 %를 넘으면 거부합니다. 거부 문장은 가장 큰 결합 성분을 말하고, 축을 돌리면 직교이방인 셀에는 그 축을 `material_axes`가 받는 자릿수로 적습니다. 방향을 탐색해도 찾지 못하면 그렇다고 하고 찾은 가장 작은 어긋남을 적습니다. 그런 축이 없다는 증명은 아닙니다.

부품이 셀보다 훨씬 크고 셀 하나를 지나는 동안 장이 거의 변하지 않을 때만 뜻이 있습니다. 이것은 검사하지 않습니다. 기록은 평균 응력과 변형률을 주며, 섬유나 비아의 국소 응력은 주지 않습니다.

## 검증

구현 전(2026-12-23)에 등록했습니다. 시험은 `tests/simcase/test_homogenization_documents.py`와 `tests/simcase/test_crosscheck_skfem_homogenization_documents.py`입니다. Linux, Python 3.12에서 쟀습니다.

| 검사 | 경우 | 문턱 | 측정값 |
|---|---|---|---|
| C1 | 모든 예제: `simcase.run`, 명령줄의 `fields.npz`, 시험이 저장된 메시에서 직접 부른 엔진 | 모든 배열의 SHA-256 동일 | 동일 |
| C2 | 모든 예제를 한 프로세스에서 두 번, 새 프로세스에서 한 번 | 비트 동일 | 동일 |
| C3 | 풀이 전 거부의 코드와 경로 | 모두 | 모두 |
| H1 | x와 y 방향 세 층: 열전도도, 평면 변형률, 평면 응력을 층판 정확해와 비교 | ≤ 1e-10 | 6.4e-15 |
| H2 | 분율 0.3 원, k 10:1, `mirrored_quarter`, h = 셀의 0.04, 0.02, 0.01, Rayleigh 해와 비교 | 가장 고운 값 ≤ 1e-3, 감소, 기울기 1.6–2.4 | 3.7e-4, 1.1e-4, 2.8e-5; 기울기 1.85 |
| H3 | 같은 원을 가운데 둔 셀과 반 주기 옮긴 셀, 둘 다 `whole` | 차이 ≤ Rayleigh에 대한 두 오차의 합 + 1e-12 | 2.3e-5, 합 7.0e-4(h = 0.04) |
| H4 | 같은 전단 계수(Hill의 정확해), h = 0.01 | 전단 부분 ≤ 1e-10, 체적 부분 ≤ 1e-3 | 6.4e-14; 4.7e-6(변형률), 3.1e-6(응력) |
| H5 | z 방향 3D 층, 전체와 거울 복사, 층판 정확해와 비교 | ≤ 1e-10 | 5.5e-15 |
| H6 | H1–H5: 대칭; 평균 응력이나 열유속과 에너지 텐서; Voigt–Reuss 또는 Wiener 한계 | ≤ 1e-12; ≤ 1e-10; 안쪽 | 성립 |
| H7 | 2D 예제 둘을 저장된 메시에서 scikit-fem 12.0.2와 비교(자체 조립, 따로 쓴 묶음, 평균 응력에서 구한 텐서) | ≤ 1e-9 | 4.5e-14(강성), 2.3e-13(열전도도) |

H3은 요소 크기 없이 등록했습니다. 처음 시도한 0.02에서는 옮긴 셀의 변이 짝이 맞지 않아 거부됐고, 0.04는 그 뒤에 골랐습니다. 3D 구 셀(전체는 거부, 거울 복사는 풀이)은 나중에 더한 것으로 등록한 검사가 아닙니다. H7에는 3D 경우가 없습니다.

### 짝을 맞춘 변

구현 전인 2026-12-23에 고정한 기준 PM1–PM10이며, 시험은 `tests/simcase/test_periodic_cells.py`와 `tests/meshine/test_periodic.py`에 있습니다. PM2, PM3, PM4, PM8, PM9는 메시에 관한 것으로 [meshine](../meshine/overview.md#짝을-맞춘-변)에 있습니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| PM5 | 비대칭 셀(원 둘, 삼각형 하나)과 옮겨 그린 셋, 모두 짝을 맞춘 메시; 열전도도와 평면 변형률 강성, h = 0.04, 0.02, 0.01 | 차이가 매번 줄어듦; 0.01에서 1e-3 이하 | 6개 중 6개에서 줄어듦; 최대 2.2e-5 |
| PM5 | 같은 여섯을 실행끼리 비교. 옮기지 않은 셀은 저절로 짝이 맞아 자기 메시를 씀 | 같음 | **6개 중 하나가 미충족**: 8.3e-5, 8.9e-5, 2.0e-5; 0.01에서 최대 2.0e-5 |
| PM6 | 치우친 원, k 10:1, Rayleigh 해와 비교, 같은 크기 | 0.01에서 1e-3 이하, 감소, 기울기 1.6–2.4 | 4.0e-4, 1.0e-4, 2.7e-5; 기울기 1.93 |
| PM7 | 전에도 풀리던 셀 46개(64개 중)와 2D 예제: 배열, 시간과 `cell_sides`를 뺀 요약, 로그 | 비트 동일 | 같음; 나머지 18개도 이제 풀림 |

줄지 않은 비교에서도 두 셀 각각의 오차는 줄어듭니다(h = 0.005와 비교해 2.2e-3, 7e-4, 2e-4). 차이는 8–27배 큰 오차끼리 상쇄되고 남은 값입니다.

### 재료로 쓸 때

HM1–HM11 기준은 구현 전인 2026-12-23에 정했습니다. 시험은 `tests/simcase/test_effective_material.py`입니다. 모두 충족했습니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| HM1 | 두 층 (70 GPa, 0.2), (3.5 GPa, 0.4)을 x, y, z로 쌓은 셀의 아홉 상수와 시험에 따로 쓴 두께 평균 식 | ≤ 1e-9 | 2.4e-14 |
| HM2 | 한 재료로 채운 셀: 그 E, ν, E/2(1 + ν) | ≤ 1e-10 | 8.9e-16 |
| HM3 | 문서가 읽은 기록이, 기록이 담을 수 있는 강성 부분을 되돌려 줌. 단단한 개재물과 거의 빈 개재물이 든 셀, 플라이 | 최대 성분의 1e-12 이하 | 3.0e-16(두 셀) |
| HM4 | 결합 열둘 각각에서 벗어난 정도와 무작위 변형률 10,000개의 에너지 | 넘지 않음; 1e-10 안에서 도달 | 성립 |
| HM5 | 결합마다 벗어난 정도 0.99 %와 1.01 % | 받음; 거부 | 성립 |
| HM6 | 무른 전단 둘의 결합, 최대 성분의 5e-6 | 거부 | 거부, 50 % |
| HM7 | 층마다 그린 적층과 기록을 쓴 블록 하나를 옆을 잡고 층에 수직으로 누름. 닫힌 식과, 서로 | ≤ 1e-9 | 3.1e-14, 2.1e-14 |
| HM8 | 개재물이 든 8분의 1을 주기 묶기 없이 galerkin 탄성 풀이로 당긴 반력 | 최대 성분의 1e-8 이하 | 9.0e-15 |
| HM9 | `material_axes`로 돌린 기록과, 돌린 텐서를 직접 준 galerkin | 비트 동일 | 같음 |
| HM10 | 폴더와 실행 결과, 명령줄과 Python, `--into`와 손으로 넣은 것 | 같음 | 같음 |
| HM11 | 플라이를 무작위로 100번 돌린 것; 축이 없는 강성; 30° 돌린 정방정 | 돌아간 축을 말함(1e-6 rad), 그 밖에는 말하지 않음 | 1.7e-15 rad; 못 찾음; 찾음(아래) |

결과가 나온 뒤 독립 검토에 따라 거부 문장을 고쳤습니다(2026-12-23, 사후). 축을 6자리로 적어 `material_axes`가 거부했습니다. 또 축을 텐서의 두 축약에서만 얻었는데, 주값 둘이 가까우면 작은 결합에도 그 축이 돌아갑니다. 그래서 어떤 축에서는 한도 안인 셀에 돌려도 소용없다고 했습니다. 이제는 탐색으로 축을 찾아 모든 자릿수를 적습니다. 아는 축에서 0~0.9 % 어긋나게 만들어 무작위로 돌린 셀 1,200개(플라이, 거의 정방정, 입방정, 거의 입방정)에서 놓친 것은 없습니다. 전에 «판정 못 함»이던 HM11의 정방정 셀에는 이제 축을 줍니다.

### 열응력 재료로 쓸 때

HT1–HT10 기준은 구현 전인 2026-12-23에 정했습니다. 시험은 `tests/simcase/test_effective_thermoelastic.py`입니다. 모두 충족했습니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| HT1 | 열 물성이 없는 예제 셋과 거울 복사한 구 셀, 바꾸기 전과 뒤 | 배열·요약·로그 같음 | 같음 |
| HT2 | 새 배열과 엔진의 공개 함수; 강성과, 열 물성 없이 돌린 것 | 비트 동일 | 같음 |
| HT3 | x, y, z로 쌓은 두 층 셀의 열팽창 셋과 닫힌 식 | ≤ 1e-9 | 9.0e-15 |
| HT4 | 전단 때문에 0.99 %, 1.01 %를 잃는 열팽창, 전단 성분마다 | 받음; 거부 | 성립 |
| HT5 | 등방에서 0.99 %, 1.01 % 벗어난 열전도도 | 받음; 그것만 뺌 | 성립했음; HK1–HK10부터 뒤의 것은 값 셋 |
| HT6 | 여섯 층을 그린 적층과 기록을 쓴 블록 하나(명령줄로), 롤러 사이에서 100 K 데움: 윗면 변위와 옆면 힘을 닫힌 식과 | ≤ 1e-9 | 9.4e-15 |
| HT7 | 정육면체가 든 셀을 여섯 면에서 잡고 100 K 데움: 그린 8분의 1과 기록의 반력, 손으로 더한 것 없음 | ≤ 1e-8 | 1.1e-15 |
| HT8 | 자유로운 2 × 2 × 1 mm 적층판, 주기 2, 4, 8: 면내 평균 열팽창과 기록의 값 | 줄어듦; 8이 4의 0.7배 이하 | 41 %, 8.2 %, 2.1 % |
| HT9 | 한 재료에 없는 물성; 온도 표; 0 이하인 열전도도 | 알림; 거부; 거부, 자리와 함께 | 성립 |
| HT10 | 일부러 넣은 오류 일곱(축 바뀜, 전단 무시, 가장 큰 열전도도, 없는 열팽창을 0으로 읽음 등) | 모두 잡힘 | 잡힘 |

HT8은 기록이 빠뜨리는 것을 보여 줍니다. 자유로운 가장자리 근처에서는 층들이 변형률을 함께하지 않습니다. 두께에 주기가 둘뿐이면 부품은 그 재료와 41 % 다르게 늘어납니다.

### 열전도도 값 셋

HK1–HK10 기준은 구현 전인 2026-12-23에 정했습니다. 시험은 `tests/simcase/test_effective_conductivity.py`이고, Studio는 `test_studio_homogenized_material.py`입니다. 층은 HT3과 같습니다(1.5와 0.3 W/(m K)).

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| HK1 | 등방에서 1 % 안인 결과 일곱, 출력한 것과 두 문서에 넣은 것, 바꾸기 전과 뒤: 표준 출력, 오류 출력, 쓴 파일 | 바이트 동일 | 같음 |
| HK2 | 열전도도가 없는 강성 결과 둘 | 바이트 동일 | 같음 |
| HK3 | x, y, z로 쌓은 두 층 셀과 병렬 식, 직렬 식 | ≤ 1e-9 | 성립 |
| HK4 | 결합마다 값 셋에서 0.99 %, 1.01 % | 받음; 결합을 말하며 빼거나 거부 | 성립 |
| HK5 | x로 쌓은 층과 z로 쌓은 층, x 방향과 z 방향 흐름: 층마다 그린 적층, 명령줄로 재료를 넣은 블록, 닫힌 식 | ≤ 1e-9 | 2.4e-15 |
| HK6 | 아랫면 온도를 고정하고 윗면에 4 kW/m²를 준 롤러 사이의 블록, 손으로 더한 것 없음: 윗면이 올라간 양과 닫힌 식 | ≤ 1e-9 | 6.7e-16 |
| HK6b | 주기 2, 4, 8을 그린 것이 올라간 양과 블록 | 줄어듦; 8이 4의 0.7배 이하 | 0.14 %, 0.068 %, 0.034 % |
| HK7 | `material_axes`로 30° 돌린 값과, 돌린 텐서를 직접 준 galerkin | 비트 동일 | 같음 |
| HK8 | 시험할 문서가 있는 다른 3D 종류 42개 각각에 적층 재료를 넣음: 열전도도가 없고, 이유와 값이 나오고, 문서의 원래 재료는 그대로 | 모두 | 모두 |
| HK8 | 쓴 문서가 유효하거나, 열전도도가 없다는 말로 거부됨 | 모두 | **42개 중 40개에서 미충족**: 대신 `orthotropic` 기록을 거부함 |
| HK9 | 명령줄과 Studio(두 파일, 실행); MCP 도구는 명령줄을 돌림 | 글자까지 같음 | 같음 |
| HK10 | 일부러 넣은 오류 다섯(값의 순서 바뀜, 결합 무시, 등방 셀에 값 셋, 종류를 보지 않음, 이유를 숨김) | 모두 잡힘 | 잡힘 |

이 40개 종류는 직교이방성 기록을 아예 읽지 않으며, 값 셋이 생기기 전에도 같은 까닭으로 이 항목을 거부했습니다. 그 뒤로(사후) 강성 결과는 3D 고체의 기록을 읽는 세 종류가 아니면 문서를 쓰기 전에 거부합니다. 나머지 둘 가운데 셸도 거부합니다. 그 문서는 어느 층도 그 재료를 쓰지 않을 때만 유효했습니다.

## 한계

- 상자 셀, P1 요소, 등방 상수 재료만 됩니다. 빈 곳과 압전 연성은 없고, 열팽창은 3D 셀에서만 냅니다.
- 3D 메시 생성기는 마주 보는 면의 짝을 맞추지 않습니다. 비대칭 전체 셀은 층 적층만 됐습니다.
- 3D 직접 풀이는 빠르게 커집니다. 탄성 미지수 107,811개가 스레드 하나로 약 21분, 6 GB였습니다([엔진 문서](../galerkin/homogenization.md)).
- macOS와 Windows에서는 돌리지 않았습니다.
