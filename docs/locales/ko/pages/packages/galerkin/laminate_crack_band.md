# 파괴 에너지를 쓰는 적층판 손상

[English](../../../../../packages/galerkin/laminate_crack_band.md) | **한국어**

`galerkin.laminate_crack_band`는 적층 쉘이나 평판이 손상을 입어 최종 하중에 이르고 그 뒤로 약해지는 과정을 따라갑니다.
층이 무르는 변형률을 삼각형 크기에 맞춰 정하므로, 메시가 충분히 곱기만 하면 균열이 어느 메시에서나 넓이당 같은 에너지를
씁니다. [층 강성 저감](laminate_failure.md#쉘-전체)에서는 이 에너지가 요소 크기와 함께 줄고, 최종 하중도 함께 떨어집니다.

층마다 강도 다섯과 파괴 에너지 다섯을 직접 줍니다. OpenPhysics는 어느 쪽 값도 제공하지 않습니다.

```python
import numpy as np
from galerkin.laminate_crack_band import PlyFractureEnergy, solve_crack_band_shell
from galerkin.laminate_failure import PlyStrength
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import rectangle_mesh
from galerkin.shell import planar_shell_mesh

ply = dict(thickness=0.131e-3, youngs_modulus=(171.42e9, 9.08e9), poisson_ratio=0.32,
           shear_modulus=(5.29e9, 5.29e9, 3e9))
layers = [OrthotropicPly(**ply, rotation=np.deg2rad(a)) for a in (0, 90, 90, 0)]
strength = PlyStrength(longitudinal_tensile_strength=2326e6, longitudinal_compressive_strength=1200e6,
                       transverse_tensile_strength=62.3e6, transverse_compressive_strength=199.8e6,
                       in_plane_shear_strength=92.3e6)
energy = PlyFractureEnergy(fiber_tension_fracture_energy=81.5e3, fiber_compression_fracture_energy=106.3e3,
                           matrix_tension_fracture_energy=277.4, matrix_compression_fracture_energy=1309.0,
                           shear_fracture_energy=787.9)                       # J/m^2

plate = planar_shell_mesh(rectangle_mesh(4e-3, 4e-3, 8, 8))
result = solve_crack_band_shell(plate, layers=layers, strengths=strength, fracture_energies=energy, tooth_count=10,
                                material_axis=(1.0, 0.0, 0.0), gauge_pressure=1e6, load_factor_window=0.02,
                                held={side: "clamped" for side in ("left", "right", "bottom", "top")}, step_limit=50)
result.load_factor, result.dissipated_energy                  # 단계마다 한 값
result.event_facet, result.event_ply, result.event_mode       # 무엇이, event_step의 어느 단계에서 파손됐는지
result.matrix_damage, result.size_ratio
```

## 방법

- **기준.** `"hashin_rotem"`(기본값)은 섬유 |s11|/X = 1, 기지 (s22/Y)² + (s12/S)² = 1입니다. `"maximum_stress"`도 고를 수 있습니다.
  파괴 에너지를 쓰려면 응력 하나가 이끄는 모드가 필요합니다. Hashin의 섬유 인장에는 전단 응력도 들어 있고 Tsai–Wu에는 모드가
  없으므로 이런 기준은 거절합니다.
- **응력은 중심의 값이 아니라 삼각형 안의 제곱 평균으로 봅니다.** 지그재그로 난 균열 옆의 삼각형은 중심에는 변형이 없고 꼭짓점에만
  변형이 있을 수 있기 때문입니다. 응력이 균일하면 차이가 없고, 그 밖에서는 첫 손상이 `solve_progressive_shell`보다 조금 일찍
  나타납니다.
- **연화.** 파손된 층의 응력은 부피당 에너지 G/l을 둘러싸는 직선을 따라 떨어집니다. l은 균열을 가로지르는 방향의 삼각형 크기로,
  섬유 균열이면 섬유 방향, 기지 균열이면 섬유에 수직인 방향으로 잽니다. 섬유 손상은 E₁과 ν₁₂를, 기지 손상은 E₂, G₁₂, G₁₃, G₂₃을
  낮춥니다.
- **톱니.** 직선 대신 강성과 강도가 갑자기 떨어지는 단계 `tooth_count`개를 쓰며, 이 단계들이 소산하는 에너지의 합이 정확히 G/l입니다.
  단계 사이에서 쉘은 선형이므로 경로의 모든 점을 바로 풀고, 반복해서 수렴시킬 것이 없습니다. 첫 단계는 층의 강도에서 일어납니다.
  인장과 전단이 함께 작용하면 첫 단계에서 두 응력이 차지하는 에너지의 비율로 G를 섞고, 그 값을 끝까지 씁니다.
- **경로.** 단계마다 다음 톱니가 끊어지는 하중 배수를 찾습니다. 앞 단계보다 낮을 수도 있으며, 그때 경로는 약해지는 쉘을 따라
  내려갑니다. 온도는 고정합니다. 하중 배수가 0인 단계는 온도만으로 톱니가 끊어졌다는 뜻입니다.
- **손상된 삼각형**에서는 요소의 인공적인 면내 회전 강성도 없앱니다. 남겨 두면 균열을 가로질러 하중을 나르기 때문입니다.

### 삼각형은 얼마나 작아야 하나

삼각형에 저장된 에너지가 균열이 소산할 수 있는 양보다 많으면 안 됩니다. 모드마다 **l < 2 E G / X²**이어야 합니다. 더 크면 층, 모드,
크기, 한계를 밝히고 거절합니다. IM7/8552에서 한계는 다음과 같습니다.

| 섬유 인장 | 섬유 압축 | 기지 인장 | 기지 압축 | 전단 |
|---|---|---|---|---|
| 5.2 mm | 25 mm | 1.3 mm(얇은 내부 층의 높은 강도로는 0.20 mm) | 0.60 mm | 0.98 mm |

그래서 이 방법은 시편, 구멍, 몇 cm 크기의 세부에 맞고 패널 전체에는 맞지 않습니다. `oversized_facets="lower_strength"`는 큰 삼각형의
강도를 맞는 값까지 낮추고 경고합니다. 그러면 그곳에서는 손상이 너무 일찍 시작됩니다. `size_ratio`는 층과 모드마다 가장 큰 크기를
한계로 나눈 값입니다.

### 결과 읽기

- `ultimate_load_factor`는 가장 큰 하중을 받은 때의 하중 배수입니다. 경로가 그 하중을 지나가지 않았으면 `None`입니다.
- `load_carried`는 하중 배수입니다. 변위를 지정했으면, 그 변위에 필요한 힘을 손상 없는 쉘이 하중 배수 1에서 받는 힘으로 나눈
  값입니다.
- 톱니 수의 10배만큼의 단계 동안 하중이 최대값의 `end_load_ratio`(기본값 0.5)보다 낮게 머물면 `"load_drop"`으로 끝납니다. 다른 끝은
  `"collapse"`, `"no_failure"`, `"step_limit"`입니다.
- `dissipated_energy`는 균열이 쓴 에너지이고, `released_energy`는 단계마다 쉘이 내놓은 에너지입니다. 약해진 삼각형이 늘어나는 동안 이웃이
  풀리므로 뒤의 값이 더 크고, 톱니가 많을수록 차이가 줄어듭니다. 차이가 크면 톱니를 늘리십시오.
- 경로는 톱니마다 오르내리고, 가장 큰 하중은 그런 봉우리 하나에 있습니다. 아래 사례에서 톱니를 5개에서 40개로 늘릴 때 2.6 %
  움직였습니다. 톱니를 두 배로 늘려 확인하십시오.

