# 주기 단위 셀의 유효 물성(균질화 문서)

[English](../../../../../packages/simcase/homogenization.md) | **한국어**

[문서 홈](../../index.md)

네 문서 유형이 주기 미세구조의 유효 강성이나 유효 열전도도를 단위 셀 하나에서 구합니다. 섬유, 비아, 층, 충전 복합재가 대상입니다. P1 삼각형이나 사면체에서 [`galerkin.homogenization`](../galerkin/homogenization.md)을 부릅니다. Python과 명령줄에서 실행하며, 2D 유형은 Studio의 [2D 물리 화면](workspace.md#2d-물리-위상-최적화와-주기-셀)에서도 엽니다.

| 유형 | 구성 요소 | 결과 |
|---|---|---|
| `mechanics.homogenization2d` | `2d` | [xx, yy, xy]의 평면 강성(3 × 3), Pa |
| `thermal.homogenization2d` | `2d` | 면내 열전도도(2 × 2), W/(m K) |
| `mechanics.homogenization3d` | `3d` | [xx, yy, zz, yz, xz, xy]의 강성(6 × 6), Pa |
| `thermal.homogenization3d` | `3d` | 열전도도(3 × 3), W/(m K) |

전단 변형률은 공학 변형률(γ = 2ε)입니다.

```sh
python -m simcase example homogenization_fiber_composite > fiber.json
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

문서에는 구성 요소가 하나인 버전 1 형상 블록이 있습니다. `materials.<m>`은 `youngs_modulus`와 `poisson_ratio`, 또는 등방 상수 `thermal_conductivity` 하나를 줍니다. `mesh.element_size`는 필수입니다. `physics.<n>`:

| 키 | 뜻 |
|---|---|
| `cell` | 필수. `"whole"`: 구성 요소의 영역이 셀입니다. `"mirrored_quarter"`(2D)나 `"mirrored_octant"`(3D): 영역을 위쪽 변들에 대해 거울 복사한 것이 셀입니다 |
| `plane` | `mechanics.homogenization2d`에서만 필수: `"strain"` 또는 `"stress"` |

하중, 지지, 온도는 받지 않습니다. 풀이가 단위 거시 변형률이나 온도 기울기를 스스로 겁니다. 그런 키는 이름을 들어 거부합니다.

## 어떤 셀을 그릴까

풀이는 경계 절점마다 맞은편 절점과 묶으므로, 마주 보는 변의 절점이 짝이 맞아야 합니다. 메시 생성기는 이것을 강제하지 않습니다.

- **2D 전체 셀은 짝이 맞을 때가 많고, 맞지 않으면 거부합니다.** 형상 여덟(균일, 원 하나를 가운데·치우치게·변 가까이, 원 둘, 네 모서리나 두 변에 걸린 원, 층)을 셀의 0.2에서 0.01까지 요소 크기 열다섯으로 메시했을 때 120번 가운데 88번 맞았습니다. 대개 `mesh.element_size`를 바꾸면 됩니다.
- **3D 층 적층**(`layers` 특징 하나)은 시도한 메시에서 모두 맞았습니다.
- **개재물이 있는 3D 전체 셀**(원기둥, 구, 상자)은 시도한 메시에서 한 번도 맞지 않았습니다.
- **거울 복사한 셀은 항상 맞습니다.** 미세구조가 셀의 가운데 선이나 면에 대해 대칭이어야 합니다. 아래쪽 1/4이나 1/8을 그리거나, 대칭인 전체 셀을 영역으로 그대로 둡니다. 뒤의 방법에서는 거울 복사한 것이 같은 격자의 셀 2 × 2개나 2 × 2 × 2개이므로 유효 텐서는 같고 크기가 네 배나 여덟 배입니다. 3D의 1/8로는 잘라야 하는 원기둥과 구도 이 방법으로 풉니다.

거부(`physics.<n>.cell`의 `E-CONTRACT`)는 짝이 없는 절점 수를 알려 줍니다. 3D에서는 마주 보는 면의 경계 삼각형도 비교합니다. 엔진만 쓰면 절점만 확인합니다.

셀은 채워져 있어야 합니다. 빈 영역이나 특징이 다 채우지 않는 영역은 거부합니다. 빈 곳에는 강성이나 열전도도가 작은 재료를 주십시오. 전체 셀의 미지수는 2D에서 500,000개, 3D에서 110,000개까지입니다(`E-MESH-COUNT`).

## 결과

`fields.npz`에는 전체 셀의 메시와 다음이 들어 있습니다.

- `elasticity_tensor`, `displacement`(단위 변형률마다 평균 0인 주기 요동 하나), 요소별 `stress`, 또는
- `thermal_conductivity`, `temperature`(단위 기울기마다 요동 하나), 요소별 `heat_flux`.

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

33.0, 33.0, 8.67 GPa, 푸아송 비 0.344와 0.386, 1.91, 1.91, 12.3 GPa가 나옵니다. 면내 영률, ν_xy, 세 전단 탄성률은 층판의 정확해와 같습니다. 축 방향으로 직교 이방성이 아닌 셀은 상수가 이보다 많습니다. 2D 셀에서 3 × 3 텐서의 역행렬은 평면 응력이면 판의 E_x, E_y, G_xy를 주고, 평면 변형률이면 재료의 영률이 아니라 구속된 값을 줍니다.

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

## 한계

- 상자 셀, P1 요소, 등방 상수 재료만 됩니다. 빈 곳, 열팽창, 압전 연성은 없습니다.
- 메시 생성기에 주기 옵션이 없습니다. 비대칭 셀은 요소 크기를 여러 번 바꿔야 할 수 있고, 3D에서는 층 적층만 됐습니다.
- 3D 직접 풀이는 빠르게 커집니다. 탄성 미지수 107,811개가 스레드 하나로 약 21분, 6 GB였습니다([엔진 문서](../galerkin/homogenization.md)).
- macOS와 Windows에서는 돌리지 않았습니다.
