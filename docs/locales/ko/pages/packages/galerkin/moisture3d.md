# 3D 수분 확산과 흡습 팽윤

[English](../../../../../packages/galerkin/moisture3d.md) | **한국어**

[galerkin 개요](overview.md)

`galerkin.moisture3d`는 고체가 흡수하는 수분(Fick 법칙)과 팽윤 응력을 구하며, 온도 변화도 함께 넣을 수 있습니다.
함수는 `solve_transient_moisture_3d`, `solve_steady_moisture_3d`, `solve_hygrothermal_elasticity_3d`입니다.

```python
import numpy as np
from galerkin import box_mesh
from galerkin.mesh3d import Mesh3D
from galerkin.moisture3d import solve_hygrothermal_elasticity_3d, solve_transient_moisture_3d

box = box_mesh(5e-3, 5e-3, 1.5e-3, 5, 5, 6)                       # 1 mm of compound on 0.5 mm of copper
upper = box.nodes[box.tets].mean(axis=1)[:, 2] > 0.5e-3
mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, regions=upper.astype(int),
              region_names=["copper", "compound"])
exposed = {int(i): 0.85 for i in np.unique(mesh.tagged_faces["z1"])}           # 85 % relative humidity on top
moisture = solve_transient_moisture_3d(
    mesh, diffusion_coefficient=1e-12, saturated_moisture_concentration=4.0, impermeable_regions=("copper",),
    time=np.linspace(0, 6.0e5, 61), initial_relative_humidity=0.0, prescribed_relative_humidity=exposed)
held = {(int(i), k): 0.0 for i in np.unique(mesh.tagged_faces["z0"]) for k in range(3)}
stress = solve_hygrothermal_elasticity_3d(
    mesh, relative_humidity=moisture.relative_humidity[-1], saturated_moisture_concentration=4.0,
    hygroscopic_expansion_coefficient=2e-4, impermeable_regions=("copper",),
    youngs_modulus={"copper": 120e9, "compound": 24e9}, poisson_ratio={"copper": 0.34, "compound": 0.3},
    prescribed_displacement=held)
```

예제는 구리 0.5 mm 위의 봉지재 1 mm를 윗면에서 상대 습도 85 %에 노출합니다.

## 모델

농도 C(kg/m³)는 두 재료가 만나는 곳에서 뜁니다. 미지수는 w = C / C_sat이고, C_sat
(`saturated_moisture_concentration`)은 재료가 상대 습도 100 %에서 갖는 농도입니다. Henry 법칙에 따라 w는 상대
습도이고 연속입니다. 재료마다 계수가 상수이면 다음 식이 됩니다.

C_sat ∂w/∂t = ∇·(D C_sat ∇w)

열전도율이 D C_sat이고 열용량이 C_sat인 열전도와 같으므로 [정상](thermal3d.md)·[과도](transient_heat3d.md) 열
풀이로 풉니다(선형 사면체, 후진 Euler, 일관 저장 행렬). 자유 변형률은 β C_sat (w − w_ref) + α (T − T_ref)입니다.
β(`hygroscopic_expansion_coefficient`, m³/kg)는 스칼라이고, `elasticity_tensor`와 함께면
[이방성 고체](anisotropic_elasticity3d.md#규약) 규약의 여섯 성분도 됩니다. 연성은 한 방향이며 응력은 수분을 옮기지
않습니다.

- **재료.** D와 C_sat은 양의 스칼라 또는 투과 영역 이름별 사상입니다. 투과 영역은 `impermeable_regions`에 없는 메시의
  모든 이름이며, 사면체가 없는 영역의 이름도 들어갑니다. D는 전체 좌표축의 대칭 양의 정부호 (3, 3) 텐서(m²/s)일 수도
  있고 스칼라와 섞어 쓸 수 있습니다. 적층판이나 섬유가 든 재료는 면 방향으로 수분을 더 잘 보냅니다. 재료 축을 따른
  값에서 `galerkin.anisotropic_material.principal_tensor(principal_values=(D1, D2, D3), orientation=R)`로 만들며,
  R의 열이 재료 축입니다.
- **`impermeable_regions`** 는 수분을 흡수하지 않는 영역(금속, 다이)의 이름입니다. 이 요소는 확산에서 빠지고, 투과
  재료와 공유하는 절점이 습해도 역학에서 팽윤하지 않습니다. D나 C_sat에 0은 받지 않습니다.
- **경계.** `prescribed_relative_humidity`는 외부 절점에 [0, 1]의 값을 주며 첫 시각부터 유지됩니다. 나머지 면은
  밀폐입니다. 건조는 마지막 상태에서 다시 풀면 됩니다.
- **절점이 나뉜 접합면.** 접합면의 절점에 번호가 두 벌이면 확산은 양쪽을 밀폐된 면으로 봅니다. 역학에서는
  `bonded_interfaces`나 탄성 계면이 같은 두 물체를 잇지만 수분은 건너가지 않으며, 과도 풀이는 이를 알리지 않습니다.
  수분도 이어지게 하려면 절점을 공유하는 메시를 쓰십시오.
- **결과.** `relative_humidity`는 (S, N)이고 불투과 영역에만 속한 절점에서 0입니다.
  `moisture_concentration(sample_index)`는 사면체마다 꼭짓점의 (T, 4) kg/m³이므로 재료 사이의 도약을 보존합니다.
  `moisture_mass`는 kg, `inward_moisture_mass_rate`는 절점별 kg/s입니다.
- **갑작스런 노출.** 지정값이 초기값과 다른 절점은 곧바로 지정값이 됩니다. 표본 0은 준 초기 상태 그대로이고, 이때
  메시에 저장되는 양은 `exposure_mass`로 따로 보고합니다(메시를 줄이면 0으로 갑니다). 그래서 모든 표본에서 다음이
  성립합니다.

  `moisture_mass[k] - moisture_mass[0] = exposure_mass + Σ Δt Σ inward_moisture_mass_rate`
- **역학.** `solve_hygrothermal_elasticity_3d`는 Mesh3D나 QuadraticMesh3D(습도는 원래 꼭짓점 또는 모든 절점)와
  [`solve_thermoelasticity_3d`](thermoelasticity3d.md)의 모든 역학 인자를 받습니다. 단면 합력에 팽윤이 들어갑니다. 열
  인자 셋은 모두 주거나 모두 뺍니다.

## 한계

- **[0, 1]을 벗어난 값.** 시간 간격이 약 h²/(6 D)(h는 요소 크기)보다 짧으면 갑자기 노출한 면 옆 절점이 [0, 1]을
  벗어날 수 있습니다. 아래 시험에서 가장 큰 이탈은 0.060입니다. 값은 그대로 내보내고, 역학 풀이는 유한한 습도를 모두
  받습니다.
- **두께 방향을 충분히 나누십시오.** 한 면을 노출한 판의 곡률이 1 % 안으로 들려면 두께 방향 32층쯤이 필요했습니다. 1 mm
  판을 폭 2.5 mm의 납작한 사면체로 나누면 오차가 8층에서 2.9 %, 16층에서 1.2 %, 32층에서 0.5 %입니다(표의 M8).
- **옆면 근처에서는 폭도 나누십시오.** 납작한 사면체는 밀폐된 옆면의 절점에서 가장 부정확하고, 층수만 늘려서는 잘
  나아지지 않습니다. 위 판의 2e5 s에서 w의 최대 오차는 16층일 때 옆면 0.023, 안쪽 0.002이고, 32층이어도 옆면은
  0.011입니다. 폭과 높이가 같은 요소로 나눈 블록(16층)에서는 옆면도 0.003입니다. 가장자리 값이 중요하면 면내 방향도
  촘촘히 나누십시오.
- C_sat과 D는 재료마다 상수입니다. 온도나 농도에 따른 변화와 비Fick 흡습이 없고, 확산 중 온도는 균일하고 일정합니다.
- 다루지 않는 것: 표면 물질 전달 계수, 지정 습도의 이력, 증기압과 박리(팝콘 균열), 수분에 따른 물성 변화, 평면·쉘
  모델, 미분.
- JSON 문서: [`moisture.transient3d`와 `mechanics.hygrothermal3d`](../simcase/moisture3d.md).

## 검증

기준은 구현 전에 정했습니다. 기준값은 [`refsol.moisture`](../galerkin-refsol/moisture.md)와
`refsol.laminated_plate`입니다. 층 a는 D 1e-12 m²/s, C_sat 4 kg/m³, 1 mm이고 층 b는 3e-12, 10, 0.5 mm입니다. 오차는
상대값입니다. 시험은 `tests/galerkin/test_moisture3d.py`, `test_moisture3d_anisotropic.py`(F4–F6),
`test_crosscheck_skfem_moisture3d.py`입니다.

| | 경우 | 기준 | 측정 |
|---|---|---|---|
| M0 | [A0](anisotropic_elasticity3d.md#검증)의 탄성·열탄성 배열 150개와 정상·과도 열 풀이 | 이전과 바이트까지 동일 | 바이트까지 동일 |
| M1 | 양면을 노출한 한 층, 1e5 s, 요소 8, 16, 32개, Δt ∝ h². 요소 128개에서 간격 10, 20, 40개 | L2 차수 ≥ 1.8, 시간 차수 ≥ 0.9, 최종 ≤ 0.5 % | 1.97; 0.99; 0.059 % |
| M2 | 양면을 노출한 두 층, 2e4, 5e4, 2e5 s, 고유함수 급수 | 차수 ≥ 1.8, 최종 ≤ 0.5 % | 1.85, 1.95, 1.97; 0.078 %, 0.026 %, 0.008 % |
| M3 | 두 층의 정상 흐름: w, 유량, 경계의 C 비 | ≤ 1e-11, 비는 1e-12 | 충족 |
| M4 | 불투과 블록, 고르지 않은 초기 상태, 갑작스런 노출의 질량 수지. 밀폐한 물체 | ≤ 1e-10 | 충족 |
| M5 | 불투과 블록이 있는 물체와 투과 부분만의 물체 | ≤ 1e-12. 블록의 농도, 팽윤, 구속 응력은 정확히 0 | 충족 |
| M6 | 균일 팽윤과 가열을 함께, 자유와 구속, 등방과 삼사정, P1과 P2 | 자유 응력 ≤ 1e-10, 구속 ≤ 1e-11, 단면 ≤ 1e-9 | 충족 |
| M7 | 불투과 층(120 GPa, 0.34) 위의 팽윤 층(24 GPa, 0.3, β C_sat 8e-4): 곡률 0.79646 1/m | ≤ 1 % | 0.009 % |
| M8 | 한 면을 노출한 층: 1e5, 2e5, 4e5 s의 곡률, 8, 16, 32층 | ≤ 1 % | 충족, **단 메시는 사후 선택**: 640간격에서 최대 오차 2.85 %, 1.20 %, 0.51 %. 첫 시도: −1.26 %(6층, 160간격), −1.33 %(8층, 400간격), 상쇄로 나온 0.98 %(16층, 160간격)는 쓰지 않음 |
| M9 | 두 재료의 확산과 팽윤, scikit-fem 12.0.2 약형식 | ≤ 1e-10 | 1.0e-15(w), 2.3e-14 |
| M10 | 결함 다섯: C를 연속으로 둠, β에 w를 바로 곱함, 기준 습도 무시, 텐서 전단, 불투과 요소의 팽윤 | 모두 잡힘 | 모두 잡힘 |
| M11 | 거부: [0, 1] 밖의 습도 입력, 0 이하의 계수, 불투과면의 습도, 투과 요소 없음, 영역 이름, 지정 습도가 없는 정상 상태 물체(불투과층 뒤의 섬 포함, 영역 이름을 알림), 일부만 준 열 인자, 문자열, JAX·PyTorch 값 | 예외와 메시지 | 충족 |

M9는 양쪽의 메시와 시간 간격이 같아 이산 방정식을 비교할 뿐 이산화 오차를 볼 수 없습니다. 수렴의 근거는 M1과
M2입니다. M8의 등록은 메시를 정하지 않았고, 표의 사다리는 첫 시도가 한계를 넘은 뒤에 골랐습니다. 16층·160간격에서는 시간 오차가
공간 오차를 상쇄합니다. 사다리는 그런 상쇄가 없도록 시간 간격을 충분히 줄였습니다. 한계는 바꾸지 않았습니다.
| F4 | 변 1 mm 정육면체, x, y, z 방향 D (4, 2, 1)e-12 m²/s, 여섯 면 노출: 급수 셋의 곱, 1e4와 5e4 s, 1/8 모형 16³칸, 간격 250 s | L2 ≤ 1 % | 0.17 %, 0.035 % |
| F5 | 같은 메시와 텐서를 함께 30°와 40° 돌린 것 | F4와 ≤ 1e-11 | 6.8e-15 |
| F6 | 돌린 텐서를 가진 두 재료, 같은 메시와 간격의 scikit-fem 약형식(수렴의 근거는 아님) | ≤ 1e-9 | 충족 |
