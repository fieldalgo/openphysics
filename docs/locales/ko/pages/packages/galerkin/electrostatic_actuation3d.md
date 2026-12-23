# 3D 정전 구동과 풀인

[English](../../../../../packages/galerkin/electrostatic_actuation3d.md) | **한국어**

[문서 홈](../../index.md)

`galerkin.electrostatic_actuation3d`는 단단한 탄성 구조와 그 둘레의 전기장을 3D로 함께 풉니다. 전압에서의 처짐, 전압–변위 곡선, 풀인 전압, 전압이
걸린 고유진동수를 냅니다. 폭이 간극의 약 5배보다 좁은 보처럼 옆면의 전기장이 중요할 때 씁니다. [2D 엔진](electrostatic_actuation.md)은 그 전기장을 넣지
않습니다. 고체에는 박막의 잔류응력 같은 균일한 초기응력을 줄 수 있습니다.

**표면 잔물결은 판정하지 않습니다.** 풀인보다 잔물결이 먼저 생길 수 있을 만큼 무른 고체는 거부합니다. [한계](#한계)를 보세요.

**대칭면에서 자른 모형은 구조가 기우는 것을 보지 못합니다.** 이때 `stable`은 그 대칭 안에서 안정하다는 뜻이며, 결과의 `symmetry_note`가 그렇게 적습니다. 기울거나 비틀리거나
옆으로 휠 수 있는 구조라면 전체 모형으로 그 전압을 확인하세요. 아래의 보는 그런 일이 먼저 일어나지 않아, 온 보의 한계가 1/4 모형과 같습니다.

```python
import numpy as np
from galerkin import Mesh3D, QuadraticMesh3D
from galerkin.electrostatic_actuation3d import electrostatic_actuation_path_3d, solve_electrostatic_actuation_3d
from galerkin.mesh3d import box_mesh

# a quarter of a clamped silicon beam, 100 x 10 x 2 um, 2 um above the ground, in a block of air
grid = box_mesh(50e-6, 15e-6, 8e-6, 8, 3, 4)                  # half the length, half the width of the air, height
_, y, z = grid.nodes[grid.tets].mean(axis=1).T
beam = (y < 5e-6) & (z > 2e-6) & (z < 4e-6)
mesh = QuadraticMesh3D(Mesh3D(grid.nodes, grid.tets, regions=np.where(beam, 0, 1), region_names=("solid", "gap"),
                              tagged_faces=grid.tagged_faces))

model = dict(youngs_modulus=169e9, poisson_ratio=0.22, ground="z0", sliding_boundary=("x1", "y0"),     # planes of symmetry
             prescribed_displacement={"x0": (0, 0, 0), "x1": (0, None, None), "y0": (None, 0, None)},
             initial_stress=np.diag([20e6, 0, 0]))             # 20 MPa of tension along the beam
curve = electrostatic_actuation_path_3d(mesh, **model)
curve.stability_limit_electric_potential                      # the usable limit, V: 388.0 on this coarse mesh (about 6 s)
curve.pull_in_electric_potential                              # the voltage maximum, V: the same state here
state = solve_electrostatic_actuation_3d(mesh, electric_potential=[100.0, 200.0], **model)
state.travel, state.electric_force                            # over the gap; N on this quarter
```

## 방법

- **고체:** 직선 변 10절점 사면체의 St. Venant–Kirchhoff. 주어진 모양에 `initial_stress`를 더합니다.
- **전기장:** 변형된 간극의 P2 퍼텐셜을 주어진 메시로 되돌려 풉니다. 간극의 메시는 라플라스 확장으로 표면을 따라갑니다.
- **연성:** 둘이 이산 퍼텐셜 하나에서 나옵니다. 힘은 간극 안쪽의 움직임까지 넣은 정확한 도함수입니다.
- **풀이:** 고체, 퍼텐셜, 간극의 움직임을 따로 분해합니다. 3D에서는 한꺼번에 분해하는 비용이 너무 빨리 커지기 때문입니다. 연성된 뉴턴
  식은 정확한 접선으로 GMRES가 풉니다. 허용에 이르지 못한 풀이는 상태를 내지 않습니다. 걸음을 반으로 줄이고, 그래도 안 되면
  오류로 끝납니다.
- **곡선:** V = 0에서 시작하는 호장법. 풀인은 V의 첫 최댓값입니다.
- **안정성:** 전기장과 간극을 소거한 강성의 가장 낮은 고유값을 전압이 없는 고체에 대한 비로 봅니다(`lowest_stiffness_ratio`). 전압이
  없으면 1이고, 안정성을 잃는 곳에서는 0입니다. Lanczos 반복으로 구하고, 찾은 것이 모두 음수이면 더 찾습니다.
- **옆에 다른 갈래가 있을 때:** 기우는 구조는 곡선 옆에 둘째 갈래가 있습니다. 한계의 자리를 찾지 못한 걸음은 되돌려 반으로 줄입니다.
  처음부터 아주 조금 기운 고체에서는 찾는 동안 기운 갈래로 넘어갈 수 있습니다. 그때 한계는 찾은 마지막 안정 상태입니다. 살펴본 경우에 0.3~0.9 % 낮았고(안전한 쪽)
  `arc_step`에 따라 달라집니다. 그곳의 `lowest_stiffness_ratio`는 0이 아니며, 1e-3보다 크면 `limit_note`와 RuntimeWarning이 알립니다.

## 고유진동수

`solve_electrostatic_actuation_modes_3d`는 전압마다 안정한 정적 상태 주위의 작은 비감쇠 진동수를 냅니다. 진동하는 동안 전원이 전압을
붙잡습니다. 위의 보에서:

```python
from galerkin.electrostatic_actuation3d import solve_electrostatic_actuation_modes_3d

modes = solve_electrostatic_actuation_modes_3d(mesh, mass_density=2330.0, electric_potential=[200.0, 350.0], mode_count=2, **model)
modes.unbiased_frequency                                      # Hz: 1.852e6 and 9.795e6, without a voltage (about 3 s)
modes.frequency                                               # (voltage, mode): 1.769e6 and 9.784e6 at 200 V, 1.447e6 and 9.792e6 at 350 V
```

- 전기장은 고체를 무르게 하고, 인장과 큰 처짐의 늘어남은 뻣뻣하게 합니다. 안정성을 잃는 곳에서 최저 진동수의 제곱이 0이 됩니다.
  다가가기만 한 한계(`limit_note`)는 예외입니다.
  그 사이에서 꾸준히 내려가지는 않습니다. T9의 보는 0 V에서 7.04 MHz, 100 V에서 6.89, 200 V에서 7.58, 210.8 V에서 0입니다.
- `K_c φ = (2πf)² M φ`: `K_c`는 전기장과 간극의 움직임을 축약한 정적 문제의 정확한 접선, `M`은 주어진 모양의 일관 질량입니다. `K_c`의 역은
  켤레기울기법으로 구합니다. 내놓는 가장 높은 고유값 아래의 개수를 다른 반복으로 세어, 빠진 모드가 있으면 알아냅니다.
- `mass_normalized_displacement`는 일반화 질량이 1인 모드입니다. **대칭면에서 자른 모형에는 그 대칭을 가진 모드만 있습니다.** 위의 1/4 모형에는
  옆으로 휘는 모드, 비틀림, 반대칭 굽힘이 없습니다. 그것도 찾으려면 보 전체를 모형으로 만드세요.
- `electrical_condition="fixed_charge"`(열린 회로)는 거부합니다. 진동수가 다르며 계산하지 않습니다.

## 입력

- **`mesh`**: 고체와 간극 두 영역이 절점을 나눠 가진 `QuadraticMesh3D`. 경계는 `tagged_faces`로 가리킵니다.
- **`ground`**: 접지 전극의 태그. 간극에 닿은 고체 표면은 모두 전압에 있습니다.
- **`prescribed_displacement`**: `{태그: (0 또는 None, 0 또는 None, 0 또는 None)}`. 0은 그 성분을 고정합니다.
- **`sliding_boundary`**: 한 축에 수직이고 간극의 메시가 따라 미끄러지는 벽, 곧 대칭면의 태그. 나머지 벽은 제자리에 있습니다. 이때 전하와
  힘은 모델에 있는 부분의 값이고, 안정성은 그 대칭을 가진 움직임에 대해서만 봅니다(`symmetry_note`). 고체의 한 면을 일부 방향으로만
  잡아도 대칭면일 수 있으므로 같은 알림이 붙습니다.
- **`initial_stress`**(Pa, 인장이 양수): 대칭 3 × 3 행렬. 자유면에서 평형이 아니면 전압을 걸기 전에 고체가 변형됩니다. 그 변형을 풀어서
  0 V의 첫 상태를 포함한 모든 `displacement`와 `travel`에 넣습니다. 고체를 좌굴시키는 응력은 거부합니다.
- **`maximum_travel`**, **`electric_potential`**, **`arc_step`**: 2D와 같습니다. 곡선은 기본으로 이동 0.6에서 끝납니다. 늘어나는 보는 그 뒤에서 풀인될 수
  있고(T9의 보는 0.64), 그러면 `pull_in_index`가 `None`입니다. `maximum_travel`을 키우세요.

`PullInError`는 한계 이상인 전압, `SoftSolidError`는 너무 무른 고체, `ActuationConvergenceError`는 곡선을 이어 갈 수 없을 때 냅니다. 고유값의 반복이 수렴하지 않은
때도 마지막에 듭니다. 셋 다 그때까지 찾은 곡선을 `path`에 담습니다. 전압이 없는 상태도 찾지 못했을 때만 `None`입니다.

## 검증

기준은 코드보다 먼저 등록했습니다. Linux, Python 3.12, 스레드 하나.

| 확인 | 기준 | 결과 | 판정 |
|---|---|---|---|
| T1, 균일한 전기장의 기둥, 간극 방향 응력이 없을 때와 있을 때, 메시 둘 | 곡선과 최댓값 1e-9 | 1e-9 안 | 충족 |
| T2, 잔차와 접선을 퍼텐셜의 도함수와 비교 | 1e-7, 1e-6; 대칭 1e-12 | 등록대로 | 충족 |
| T3, 평면 변형률로 붙잡은 조각과 2D 엔진 | 차이가 줄고 가장 세밀할 때 ≤ 0.5 % | 3.4, 0.69, 0.14 %; 2D 쪽 자체 오차 약 0.07 % | 충족 |
| T4, 작은 전압의 힘과 `solve_electrostatic_force_3d` | 차이가 줄고 가장 세밀할 때 ≤ 2 % | 8.1, 2.4, 0.85 % | 충족 |
| T5, 강성이 특이해지는 압축, 같은 메시의 `buckling3d` | 1e-6 | 1e-6 안 | 충족 |
| T8, 최댓값의 절반에서의 이동, 번갈아 푸는 scikit-fem | ≤ 0.5 % | 0.11 %; 더 세밀한 메시에서 0.03 % | 충족 |
| T6, 전압이 없을 때의 진동수, 응력 셋, 같은 메시의 `prestressed_modes3d` | 1e-8 | 2e-12 | 충족 |
| T7, 전압이 없는 T9의 보와 보 방정식, +100, 0, −100 MPa | ≤ 1, 1, 2 % | +0.33, +0.50, +0.97 % | 충족 |
| T9, 논문의 좁은 보, 응력 셋: 전압이 없을 때의 진동수 | ≤ 3 % | +100, 0, −100 MPa에서 +1.3, +0.6, −0.3 % | 충족 |
| T9, 같은 보: 풀인의 전압과 처짐 | ≤ 5 % | +100, 0, −100 MPa에서 전압 +2.0, +1.3, +1.0 %; 처짐 0.0, +0.3, +2.2 % | 충족 |
| T10, 최댓값에서의 가장 낮은 고유값; 음의 고유값 수를 밀집 풀이와 비교, 두 번째 불안정 뒤까지 | ≤ 1e-3; 같음 | 등록대로 | 충족 |
| T10, 최댓값에서 최저 진동수의 제곱, 전압이 없을 때에 대한 비 | ≤ 1e-3 | 1.4e-6 | 충족 |
| T11, 길이 1e-9~1 m; 반쪽과 전체(진동수도) | 1e-9; 1e-6 | 등록대로 | 충족 |
| T12, 거부와 멈춘 반복 | 정해진 오류, 상태 없음 | 등록대로 | 충족 |
| T13, 일부러 넣은 오류 | 모두 잡힘 | 열 개 모두; 진동수는 아홉 개 모두, 하나는 시험을 더한 뒤 | 충족 |
| T14, T9의 보 한 번 | ≤ 15분 | T9의 메시(절점 4,845개) 33초, 요소를 반으로 줄인 메시(35,409개, 6 GB) 8.1분 | 충족 |
| T14, 진동수까지 넣은 새 빠른 시험 전부 | ≤ 30 s | 51~68초 | 등록, 미충족 |
| T15, 자유로운 블록의 평형이 아닌 응력 | 늘어남이 결과에 있음 | 1e-12까지 같음 | 충족 |
| T17, 잔물결을 판정하는 2D 엔진의 층과 보, 영률의 0.98e-3까지 | 모두 풀인이 한계 | 넷 모두 | 충족 |
| T18, 평면 변형률로 붙잡은 조각과 2D 엔진: 최저 진동수의 전압이 없을 때에 대한 비, 최댓값의 0.5와 0.9배 | 차이가 줄고 가장 세밀할 때 ≤ 0.5 % | 0.36, 0.08, 0.02 %; 3.9, 0.91, 0.21 % | 충족 |
| T19, 작은 메시와 밀집 풀이: 최댓값의 99.9 %에서 모드 여섯, 두 번씩 나오는 진동수 | 1e-8, 빠짐 없음 | 등록대로 | 충족 |
| T20, 균일한 전기장의 기둥, 1900 V: 진동수의 제곱 | 1e-7 | 2.3e-8 | 충족 |

- **T14의 시험:** 등록한 30초는 진동수까지 넣기에 모자랐습니다. 곡선의 시험만으로 판정할 때 28초였습니다. 기우는 판의 시험과 자리를 찾지 못한 점의 시험은 독립 검토
  뒤에 더했습니다. 맞추려고 시험을 빼거나 slow로 옮기지 않았습니다.
- **T14의 보는 코드를 빠르게 한 뒤의 값입니다.** 처음에는 세밀한 메시가 17.8분 걸려 기준을 넘었습니다. 소거 순서를 바꿔(중첩 분할) 줄였고, 전압은 1e-11까지 같습니다.
- **진동수의 비용**, T9의 보: 0, 100, 200 V에서 모드 셋에 31초. 더 세밀한 메시의 0 V에서 모드 하나에 88초와 4 GB.
- **T18~T20**은 곡선을 끝낸 뒤, 진동수의 코드를 쓰기 전에 등록했습니다. T20은 막대의 P2 이산화가 아니라 정확한 방정식(`k cot(k H)` = 전기장의 스프링 / 탄성
  계수)과 견주므로 더 엄격합니다.
- **T8은 결과를 본 뒤 고쳤습니다.** 처음의 scikit-fem 풀이는 표면에 닿은 요소만으로 힘을 셌습니다. 첫 메시에서 0.4 %로 맞은 것은 우연이었고, 더
  세밀한 메시에서는 0.9 %와 1.0 % 어긋났습니다. 날카로운 모서리에서 그 힘은 요소 크기의 세제곱근쯤으로 아주 느리게 수렴하며, 시험한 메시에서 1~4 % 작았습니다. 지금은 간극
  전체의 힘을 씁니다. 기준은 등록한 그대로입니다.
- **T9**의 상대는 측정이 아니라 계산입니다: R. C. Batra, M. Porfiri, D. Spinello, J. Sound Vib. 309 (2008) 600–612, 표 4~6. 그 오차는 논문에 없습니다.
  고정 보 25 × 0.25 × 0.5 µm, 간극 1 µm. 요소를 반으로 줄이면 전압이 0.10 %(응력이 없을 때 211.01 V),
  진동수가 −0.62 %(6.997 MHz) 바뀝니다.

## 한계

- **잔물결은 판정하지 않으며**, 모든 결과가 그렇게 적습니다(`ripples_note`). 한계를 찾기 전에 전기 압력 ε V²/(2 g²)이 영률의 1e-3을 넘으면
  `SoftSolidError`를 냅니다. g는 그 상태에서 가능한 가장 좁은 간극입니다. 그 아래에서는 고체 두께보다 훨씬 짧은 파가 전기장 때문에 잃는
  강성이 0.4 %를 넘지 않습니다. 둘이 같아지는 곳은 영률의 1/(4 (1 − ν²)), 곧 0.25 이상입니다. 매끄러운 표면과 작은 변형률에서 맞는 말입니다.
  **날카로운 모서리에서는 전기장이 특이해서 잔물결이 없다고 할 근거가 없습니다.**
- **대칭면은 다른 움직임을 숨깁니다.** 접지에서 1 µm 위에, 2 × 2 × 6 µm 기둥에 매단 12 × 12 × 2 µm 실리콘 판은 1299 V에서 기웁니다. 그 1/4 모형은 약 3200 V의
  곡선 끝까지 안정합니다.
- 메시가 나타내지 못하는 움직임은 찾지 못합니다. 두 메시를 비교하세요.
- 고체는 한 재료의 도체여야 합니다. 풀인 뒤의 접촉, 동역학, 두께에 따라 변하는 응력(외팔보를 휘게 함), 곡선 요소, 층이 있거나 변형하는
  유전체는 없습니다.
- 진동수는 감쇠가 없고 전압을 고정한, 모형에 넣은 부분의 것입니다. 공기의 움직임은 넣지 않습니다.
- 이동이 크면 날카로운 모서리 근처에서 간극의 메시가 접힐 수 있습니다. 그러면 `ActuationConvergenceError`와 그때까지 찾은 것으로 끝납니다.
- 확인하지 않은 것: macOS, Windows, 설치된 휠.
