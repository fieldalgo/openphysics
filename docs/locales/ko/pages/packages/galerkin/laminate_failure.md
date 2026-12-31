# 복합재 적층판의 파손

[English](../../../../../packages/galerkin/laminate_failure.md) | **한국어**

`galerkin.laminate_failure`는 적층판의 단면 합력을 받아 세 가지에 답합니다. 각 층이 받는 응력, 각 층이 파손까지 남은 여유,
하중이 커질 때 층이 파손되는 순서입니다. 단면 합력은 [적층 판](laminated_plate.md), [적층 쉘](shell.md#적층-쉘)의 결과나
직접 준 값을 씁니다. 층 강도는 언제나 사용자가 넣습니다. OpenPhysics는 강도 값을 제공하지 않습니다.

```python
import numpy as np
from galerkin.laminate_failure import PlyStrength, laminate_ply_stresses, ply_failure, progressive_failure
from galerkin.laminated_plate import OrthotropicPly

ply = dict(thickness=0.125e-3, youngs_modulus=(181e9, 10.3e9), poisson_ratio=0.28,
           shear_modulus=(7.17e9, 7.17e9, 3e9), linear_expansion_coefficient=(2e-8, 2.25e-5))
layers = [OrthotropicPly(**ply, rotation=np.deg2rad(a)) for a in (0, 90, 90, 0)]
strength = PlyStrength(longitudinal_tensile_strength=1500e6, longitudinal_compressive_strength=1500e6,
                       transverse_tensile_strength=40e6, transverse_compressive_strength=246e6,
                       in_plane_shear_strength=68e6)
load = dict(membrane_force_per_width=[5e4, 0.0, 0.0], temperature_change=-100.0)

stresses = laminate_ply_stresses(layers, **load)            # stresses.stress: (층, 높이 3, 성분 3) Pa
failure = ply_failure(stresses, strength, criterion="tsai_wu")
failure.mechanical_reserve_factor.min()                     # 합력에 이 값을 곱하면 기준에 이름
path = progressive_failure(layers, strength, criterion="maximum_stress", matrix_stiffness_retention=0.3,
                           fiber_stiffness_retention=1e-6, **load)
path.first_ply_load_factor, path.ultimate_load_factor
```

솔버 결과에는 `laminate_ply_stresses` 대신 `recover_ply_stresses(result, layers)`를 씁니다. 삼각형마다 무게중심에서 단면 하나를
봅니다. 쉘에는 `material_axis`도 필요합니다.

## 층 응력

단위 폭당 합력 N과 모멘트 M이 단면의 A, B, D를 거쳐 중립면 변형률 ε⁰과 곡률 κ를 정합니다([단면](laminated_plate.md#단면)). 높이
z의 응력은 Q̄ (ε⁰ − z κ − α ΔT(z))이고, 층 축으로 돌려 `[s11, s22, s12]`로 줍니다(1이 섬유 방향). 층마다 아래, 가운데, 위에서
줍니다. N과 M이 만든 `mechanical_stress`와 N = M = 0에서 온도가 만든 `thermal_stress`를 따로 두며, `stress`는 둘의 합입니다.

`temperature_change`는 응력이 없는 온도(보통 경화 온도)부터 잽니다. 따라서 식은 뒤에는 **음수**입니다.
이때 모든 층에 `linear_expansion_coefficient`가 있어야 하며, 팽창하지 않는 층에는 0을 주십시오.

`recover_ply_stresses`에는 층, 온도, 쉘의 축을 다시 줍니다. 함수는 이 값을 확인합니다. 결과의 변형률과 곡률에서 합력이 1e-8
이내로 다시 나오지 않으면 거절합니다. 솔버에 callable로 준 온도는 무게중심에서의 값으로 줍니다.

## 파손 기준

강도는 양수입니다. X는 섬유 방향, Y는 섬유에 수직인 방향, S는 면내 전단이고, X와 Y는 인장(t)과 압축(c)이 따로 있습니다.

| `criterion` | 한계에 이르는 조건 | 더 필요한 강도 입력 |
|---|---|---|
| `"maximum_stress"` | s11/X, s22/Y, \|s12\|/S 가운데 하나가 1 | — |
| `"tsai_hill"` | (s11/X)² − s11 s22/X² + (s22/Y)² + (s12/S)² = 1, X와 Y는 s11과 s22의 부호로 고름 | — |
| `"tsai_wu"` | F₁ s11 + F₂ s22 + F₁₁ s11² + F₂₂ s22² + s12²/S² + 2 F₁₂ s11 s22 = 1, F₁₂ = `tsai_wu_interaction` √(F₁₁ F₂₂) | `tsai_wu_interaction`(기본값 −0.5) |
| `"hashin"` | 섬유 인장 (s11/Xt)² + (s12/S)², 섬유 압축 (s11/Xc)², 기지 인장 (s22/Yt)² + (s12/S)², 기지 압축 (s22/2S_T)² + [(Yc/2S_T)² − 1] s22/Yc + (s12/S)² | `transverse_shear_strength` S_T |
| `"puck"` | 평면 응력에서 Puck의 섬유 사이 파손(모드 A, B, C)과 섬유 방향 최대 응력 | `shear_inclination_tension`, `shear_inclination_compression` |

필요한 입력이 없으면 거절하며, 아무 값도 가정하지 않습니다. 층 탄성계수의 1e-4보다 작은 강도에는 경고를 냅니다. Pa이 아니라 MPa로 넣었을
가능성이 크기 때문입니다. 탄성계수보다 큰 강도에도 경고를 냅니다.

- `failure_index`는 준 하중에서 기준식의 값입니다. 여유가 **아닙니다**. 최대 응력과 Puck에서는 하중에, Tsai–Hill에서는 하중의 제곱에
  비례하고, Tsai–Wu와 Hashin 기지 압축에서는 섞여 있습니다. Hashin 기지 압축 값은 조금 음수일 수도 있습니다.
- `mechanical_reserve_factor`가 여유입니다. **열응력을 고정한 채** 합력과 모멘트에 이 값을 곱하면 기준에 이릅니다. 어떤 배수로도 이르지
  않으면 `inf`, 열응력만으로 이미 파손이면 0입니다. 결과의 `scaled_load`에도 적혀 있습니다.
- `mode`는 무엇이 파손되는지 알려 줍니다. Tsai–Hill과 Tsai–Wu는 스스로 모드를 정하지 않으므로, |s11|/X, |s22|/Y, |s12|/S 가운데 가장 큰
  것으로 붙인 이름표입니다. Hashin의 섬유 인장 식이 주로 전단 항 때문에 한계에 이르면, 아래의 강성 저감과 같이 기지 모드로 적습니다.
- `fracture_angle`은 Puck 모드 C의 파손면 각이고, `notes`는 기준이 다루지 않는 것을 적습니다.

세 가지는 조심해야 합니다.

- **Puck에서 섬유 응력에 따른 약화를 뺐습니다.** 섬유 방향 응력이 크면 섬유 사이 기지가 약해집니다. 이것을 넣지 않았으므로 |s11|이 X에
  가까운 곳에서 섬유 사이 파손의 여유는 **안전하지 않은 쪽**입니다.
- **구속된 열팽창.** 지지가 데워지거나 식은 판을 붙잡으면 합력 N과 모멘트 M에 온도의 반력이 들어 있습니다. `recover_ply_stresses`는 합친 값만
  보므로 여유 계수가 그 반력에도 곱해집니다. 이것은 **안전하지 않을 수** 있습니다. 0.1 MPa와 +60 K를 받는 검증의 고정 [0/90]s 판(32 × 32)에서 이 값은
  5.12이지만, 압력은 4.69배까지만 커질 수 있습니다. 올바른 계수는 다음 절에 있습니다.
- **Hashin의 섬유 인장**은 s11이 인장이 되는 순간 전단 항을 모두 가집니다. 그래서 횡방향 압축이 있어도 |s12|가 S에서 막히고, 지수가 s11 = 0에서
  뜁니다. 여유 계수는 그 자리에서 멈춥니다.

### 열팽창이 구속될 때의 여유 계수

하중과 온도를 따로 풀고, 온도가 만든 응력을 고정합니다.

```python
from galerkin.laminate_failure import PlyStresses, recover_ply_stresses

by_loads = recover_ply_stresses(solve_laminated_plate(mesh, layers=layers, gauge_pressure=1e5, **supports), layers)
by_heat = recover_ply_stresses(solve_laminated_plate(mesh, layers=layers, temperature_change=60.0, **supports), layers,
                               temperature_change=60.0)
stresses = PlyStresses(by_loads.stress + by_heat.stress, by_loads.stress, by_heat.stress, by_loads.position, layers)
ply_failure(stresses, strength, criterion="maximum_stress").mechanical_reserve_factor
```

`solve_progressive_shell`의 첫 단계도 같은 계수를 줍니다. 지지가 팽창을 구속하지 않으면 한 번만 풀어도 됩니다.

## 층 강성 저감

`progressive_failure`는 온도를 고정하고 합력과 모멘트를 같은 비율로 키웁니다.

1. 기준에 이르는 층이 있는 가장 낮은 하중을 찾습니다. 하중이 1e-9 이내로 같은 층은 함께 파손되므로 대칭 적층은 대칭으로 남습니다.
2. 그 층의 강성을 낮춥니다. 기지가 파손되면 E₂, ν₁₂, 전단 탄성계수에 `matrix_stiffness_retention`을 곱합니다. 섬유가 파손되면 모든
   탄성계수에 `fiber_stiffness_retention`을 곱하고 그 층을 끝냅니다. `discount="ply"`이면 어떤 파손이든 층을 끝냅니다.
3. 열응력까지 다시 풉니다. 더 낮은 하중에서 파손됐을 층은 지금 하중에서, 따로 한 단계로 파손됩니다.

기지가 파손된 층도 섬유는 계속 확인합니다. Tsai–Hill과 Tsai–Wu는 식 하나로 섬유와 기지를 가릴 수 없으므로 이때 |s11| = X만
봅니다. Hashin 기준에서는 섬유 인장 식에 전단 응력도 들어 있으므로, 어느 쪽이 파손되는지를 두
규칙으로 정합니다. 전단 항이 섬유 항보다 크면 섬유가 아니라 기지가 파손됩니다. 기지가 파손된 뒤에는 섬유가 |s11| = X에서
끊어집니다. 이 규칙이 없으면 순수 전단을 받는 층이 0이어야 할 s11의 반올림 오차에 따라 섬유를 잃기도 하고 잃지 않기도 합니다.

모든 재료에 맞는 값이 없으므로 두 비율은 꼭 주어야 하고, 빠뜨리면 흔한 선택과 출처를
알려 주며 거절합니다. `steps`에 단계마다 하중 배수와 파손된 것이 있고, `end`가 경로가 끝난 까닭을 말합니다.

- `"all_plies"`: 모든 층이 끝났습니다.
- `"collapse"`: 파손되지 않은 강성만으로는 하중을 받칠 수 없습니다. 준 비율과 상관없이 파손된 부분의 강성을 1e-6배로 두고 단면을 만들었을
  때, 이 하중에 대해 처음보다 1000배 넘게 무릅니다.
- `"no_failure"`: 더 파손될 것이 없습니다.

하중 배수를 읽는 법:

- `"collapse"`, `"no_failure"`, `"step_limit"`로 끝났을 때 `ultimate_load_factor`는 멈춘 경로의 마지막 하중 배수입니다. 파손되지 않은 층이 남아
  있으므로 마지막 층 파손 하중이 **아닙니다**. `"all_plies"`일 때만 마지막 층 파손 하중입니다.
- 붕괴 판정에는 사용자가 준 비율을 쓰지 않습니다. 1e-6과 1000은 고정값이라서, `matrix_stiffness_retention`이 단면을 아직 단단하게 두어도 경로가
  멈출 수 있습니다.
- `first_ply_load_factor` = 0은 경화 뒤 냉각 같은 온도 변화만으로, 하중을 주기 전에 어떤 층이 파손된다는 뜻입니다. 적층판의 강도가 0이라는
  뜻은 아닙니다. 나머지 층이 얼마나 받는지는 뒤의 단계에 나옵니다.

## 쉘 전체

`solve_progressive_shell`은 같은 규칙을 적층 쉘이나 평판의 모든 삼각형과 층에 적용하고, 단계마다 쉘을 다시 풉니다. 그래서 하중이 파손된
곳에서 성한 곳으로 옮겨 갑니다.

```python
from galerkin.laminate_failure import solve_progressive_shell
from galerkin.mesh import rectangle_mesh
from galerkin.shell import planar_shell_mesh

sheet = planar_shell_mesh(rectangle_mesh(0.1, 0.1, 6, 6))
sides = ("left", "right", "bottom", "top")
result = solve_progressive_shell(sheet, layers=layers, strengths=strength, criterion="maximum_stress",
                                 material_axis=(1.0, 0.0, 0.0), gauge_pressure=1e3,
                                 held={side: "clamped" for side in sides}, matrix_stiffness_retention=0.3,
                                 fiber_stiffness_retention=1e-3, load_factor_window=0.02)
result.first_ply_load_factor, result.ultimate_load_factor, result.end
result.matrix_failed, result.fiber_failed        # (삼각형, 층)
```

- 압력, 표면력, 집중하중, 지정한 변위에는 하중 배수를 곱하고 온도에는 곱하지 않습니다. 하중과, 그 경계에서 0이 아닌 지정 변위 가운데
  하나만 줍니다.
- `load_factor_window`는 지금 하중보다 그 비율만큼 위에 있는 층까지 같은 단계에서 파손시킵니다. 풀이 횟수가 줄고, 파손은 많아야 그만큼
  일찍 일어납니다. 0이면 하중이 같은 층만 함께 파손됩니다.
- 파손되지 않은 강성만으로 처음보다 1000배 넘게 무르면 `"collapse"`로 끝납니다. `"step_limit"`은 `step_limit`에 먼저 걸려 최종 하중에 이르지
  **못했다**는 뜻입니다.

**최종 하중은 메시에 따라 달라집니다.** 층 강성 저감에는 길이 척도가 없어서, 파손이 좁은 띠에 몰리는 곳에서 하중이 일정한 값에 이른다는
보장이 없습니다. 검증의 고정 판에서는 메시를 나눌 때마다 34 %, 21 %, 9 % 떨어지며, 성긴 메시는 두 배로 크게 봅니다. 값이 더 바뀌지 않을
때까지 메시를 나누고, 그렇게 되지 않으면 같은 메시에서 설계를 견주는 데만 쓰십시오.

### 손상된 층의 전단 강성

`shear_correction_factor`가 없으면 깨지지 않은 적층의 전단 강성은 [겹의 평형](laminated_plate.md#겹의-평형에서-얻는-전단-강성)에서 나오고, 평형은 전단 변형률이 층마다 얼마인지도 줍니다. 층이 파손되면
`solve_progressive_shell`과 [`solve_crack_band_shell`](laminate_crack_band.md)은 그 분포를 그대로 두고 층의 G만 줄입니다. 곧 한 층은 자기가 지니던 전단 에너지의 몫만큼만 판의 강성을 줄입니다. 샌드위치의
겉판은 갈라져도 거의 영향이 없고, 심이 파손되면 거의 전부를 잃습니다. 두께 방향으로 한 재료이면 층의 G t를 더한 값의 5/6 그대로입니다. 수 k를 주면 전처럼 그 합에 곱합니다.

**손상된 층의 평형을 쓰지 않는 까닭:** 평형은 전단력 전부를 층마다 차례로 지나게 합니다. 그래서 한 층이 강성을 잃으면, 이웃 층이 균열 옆으로 전단을 아직 전하는데도 판의 전단 강성이 모두 없어집니다. 그 규칙으로는
하중의 2 % 안에서 일어나는 파손을 한꺼번에 묶었을 때 4 × 4칸의 겹 감소 경로 하나에서 최종 하중이 14.9 % 떨어졌고, 시험의 한계는 2 %입니다(6 × 6칸에서는 0.7 % 올랐습니다). 위 규칙으로는 많아야 0.02 % 달라집니다.

**한계:** 갈라진 층이 실제로 전단을 얼마나 전하는지는 이 모델이 알지 못하며, 이 규칙은 양쪽으로 틀릴 수 있습니다. 시험과 견주지 않았습니다.

- **너무 단단하게(위험한 쪽):** 무르게 된 층에는 전단 변형률이 몰리는데 이 규칙은 분포를 그대로 두므로, 심하게 깨진 층의 몫을 안쪽이든 바깥쪽이든 너무 적게 뺍니다. 안쪽 두 층의 전단 강성이 모두 없어진 [0/90/90/0] 탄소 적층에서 두 방향으로 처음의 21 %와 3 %를 남기지만, 남은 층의 평형은
  0을 줍니다.
  거꾸로 바깥 두 층이 없어지면 79 %와 97 %를 남기는데, 안쪽 두 층만으로 된 판은 44 %와 74 %입니다.
- **너무 무르게:** 균열이 몇 개뿐인 층은 줄인 G가 말하는 것보다 전단을 더 전합니다.

## 층 강성 저감이 예측하지 못하는 것

- **구속된 얇은 층.** 다른 층 사이의 90° 층은 혼자 있을 때보다 늦게 갈라집니다. 아래 [0/90]s 유리섬유 적층에서 시험은 159 MPa, 계산은
  79 MPa입니다.
- **서서히 무르는 과정.** 균열은 하중 구간에 걸쳐 늘어나지만 여기서는 층이 한 번에 떨어집니다.
  [파괴 에너지를 쓰는 손상](laminate_crack_band.md)에서는 층이 서서히 무릅니다.
- **층간 박리, 자유단, 갈라짐.** 이 모듈에는 층간 응력이 없습니다.
- **비선형 전단.** ±45와 ±55 적층을 좌우하므로, 그런 적층의 최종 하중과 변형률은 믿지 마십시오.
- **최종 하중 뒤의 경로**와 동적 효과.
- **메시와 무관한 구조물의 최종 하중.** 위에 적은 대로입니다. 단면 하나를 보는 `progressive_failure`에는 메시가 없지만, 하중을 나눠 받을
  이웃도 없습니다.
  [파괴 에너지를 쓰는 손상](laminate_crack_band.md)은 메시에 훨씬 덜 의존합니다.

## 검증

기준은 결과를 보기 전에 정했습니다. "registered, not met"은 측정해 적었으나 시험으로 강제하지 않는 기준입니다. 시험은
`tests/galerkin/test_laminate_failure*.py`입니다. 흑연/에폭시는 E1 = 181, E2 = 10.3, G12 = 7.17 GPa, ν12 = 0.28, X = 1500, Yt = 40, Yc = 246,
S = 68 MPa입니다.

| 사례 | 기준 | 결과 |
|---|---|---|
| [0/30/−45] 흑연/에폭시의 층 응력, 5 mm 층, Nx = Ny = 1000 N/m | A. K. Kaw, *Mechanics of Composite Materials*(2006) 예제의 인쇄값 27개(B. Marvalová 강의록, TU Liberec, 4장) | 모두 넷째 자리 한 단위 이내 |
| 결합·합력·모멘트·온도가 있는 1~12층 무작위 적층 200개 | 40자리로 따로 한 계산 | 가장 큰 층 응력의 1e-10 이내, 응력을 적분하면 N과 M이 1e-11 이내로 돌아옴 |
| [0/90/0] 층의 Tsai–Wu 하중 | Kaw의 값 1.339e7, 7.277e6 N/m | 넷째 자리 한 단위 이내 |
| 최대 응력, Tsai–Hill, Tsai–Wu로 구한 적층 다섯의 첫 층 파손 하중 | J. R. Martinez, P. L. Bishay, *Composites Part C* 4 (2021) 100102, 표 5 | 하중 15개가 넷째 자리 0.51단위 이내, 인쇄된 층은 늘 가장 먼저 파손되는 층에 듦 |
| [0/90/0]의 마지막 층 파손 하중, 완전 저감 | 15 MN/m, A. Choudhury 외, *IJAME* 24(3) (2019) 509 | 15.0000 MN/m |
| [0/90]s의 두 단계 경로 | 분수로 한 손 계산 | 1e-10 이내 |
| 여유 계수 × 하중, 하중 1e-6~1e6배, 모든 기준 | 일정 | 1e-12 이내 |
| 적층과 하중을 함께 24개 각도로 회전, 일반 하중과 순수 전단 | 변하지 않음 | 응력과 여유 계수 1e-11 이내, 경로 같음. 순수 전단의 Hashin은 위의 두 규칙을 넣은 뒤에 성립하며, 그 전에는 최종 하중이 8 % 달라졌음 |
| 순수 전단을 받는 판을 0°, 30°, 45° 돌린 `solve_progressive_shell` | 변하지 않음 | Hashin, Puck, 최대 응력에서 1e-9 이내 |
| 고정된 열응력이 있을 때의 여유 계수, 무작위 상태 20 000개 | 그곳에서 지수가 1이고 그 아래에서는 1에 이르지 않음 | 네 기준에서 1e-10 이내, **registered, not met(Hashin): 14 173개 가운데 7개**, 지수가 s11 = 0에서 뛰며 1을 지나가 1과 같아지는 곳이 없기 때문 |
| Puck의 모드, 무작위 상태 5000개 | 파손면 각도를 훑는 탐색 | 1e-8 이내, 각도 1e-3° 이내 |
| s22 < 0과 전단에서 E-glass/LY556의 Hashin 1973 포락선 | C. G. Dávila, P. P. Camanho, NASA/TM-2003-212663, 그림 11의 벡터 도형에서 읽음 | 0.50 MPa 이내(한계 1.0) |
| 같은 그림의 Hashin 1980 포락선 | 위와 같음 | **registered, not met: 2.86 MPa(한계 1.0)**, 그림은 기지 모드만 그렸지만 기준 전체는 s11 = 0에서 전단 응력을 S로 막기 때문. 사후: 기지 모드만 보면 0.58 MPa 이내 |
| World-Wide Failure Exercise의 E-glass/LY556 시험 일곱 점, s22 < 0과 전단(코드가 아니라 기준을 시험함) | 위와 같음, Puck 기울기 0.30과 0.25 | 하중의 평균 오차: Puck 8.7 %, Hashin 1980 14.2 %, Hashin 1973과 Tsai–Hill 18.2 %. Puck의 가장 큰 오차는 24 %로 안전한 쪽 |
| [0/90]s E-glass/MY750 인장의 첫 파손 | 80 MPa, J. Deng 외, *Compos. Struct.* 241 (2020) 112125, 표 5, 제자리(in-situ) 강도 없음 | 79.1 MPa |
| 일그러진 메시의 일정한 변형률·곡률, 판·쉘·기울인 쉘 | 단면 계산 | 1e-9 이내 |
| 압력을 받는 단순지지 직교 적층 판의 무게중심 층 응력, n = 16~32 | 정확한 Navier 장, `refsol.laminated_plate` | **registered, not met: 차수 1.10, n = 32에서 2.2 %(한계 1.7, 1 %)**, 판 요소의 모멘트 자체가 1차로 수렴하며 복원이 더하는 오차는 1e-16 |
| 같은 판의 첫 층 파손 하중 | 위와 같음 | n = 32에서 0.21 % 이내(한계 1 %) |
| 변형률을 키우는 [0/30/−45] 균일 패치의 `solve_progressive_shell`, 일그러진 메시, 평평한 것과 기울인 것, 냉각 있음과 없음 | 단계마다 N과 M을 다시 계산한 단면 경로 | 모든 하중 배수 1e-9 이내, 모든 삼각형에서 같은 파손 |
| 압력을 받는 고정 [0/90]s 판(폭 1 m, 두께 20 mm), n = 6, 끝까지 | 단계마다 평형, 지나친 파손이 없고 두 번 파손되는 층이 없음 | 반력과 하중이 1e-9로 평형, 충족 |
| 냉각이 있는 그 판의 첫 단계 | `solve_laminated_shell`, `recover_ply_stresses`, `ply_failure` | 1e-11 이내 |
| `load_factor_window` 0.02와 0, n = 4 | 최종 하중 차이 2 % 이내 | 충족 |
| 같은 판, n = 4, 8, 16, 32(보고만 하고 한계 없음) | — | 첫 층 파손 압력 0.580, 0.431, 0.376, 0.347 MPa, 최종 2.355, 1.562, 1.240, 1.125 MPa, 마지막 세분에서도 9 % 떨어짐: 수렴은 확인되지 않음 |

World-Wide Failure Exercise의 물성과 시험값은 위의 두 문헌에서 옮겼고, 원 논문은 보지 못했습니다. 곡률 부호를 뒤집거나 열변형률을 빼는 것
같은 일부러 넣은 오류 18가지는 각각 맡은 시험이 모두 잡았습니다.

## 한계

- 응력은 삼각형 무게중심의 값입니다. 가장자리나 모서리의 가장 큰 값을 보려면 그곳의 메시가 촘촘해야 합니다.
- `solve_progressive_shell`은 단계마다 두 번 분해합니다. n = 32 판은 스레드 하나로 350초 걸렸습니다.
- 두께 방향의 횡전단 응력은 복원하지 않습니다.
- 층의 한 점이 파손되면 그 층 전체가 파손된 것으로 봅니다. 굽힘에서는 안전한 쪽입니다.
- 한 방향 섬유 층을 다룹니다. 등방 층도 받으며, 강도는 준 값을 씁니다.
- NumPy 숫자만 받습니다.
