# 열점성 음향, 평면과 축대칭

[English](../../../../../packages/galerkin/thermoviscous_acoustics.md)

`galerkin.thermoviscous_acoustics`는 벽의 마찰과 열전도가 중요한 기체 속 시간 조화 소리를 계산합니다. 좁은 통로, 마이크, 타공판, 청각 기기가
그 예입니다. 모델은 두 가지입니다.

- `solve_thermoviscous_acoustics`는 선형화한 Navier–Stokes 식, 연속 식, 에너지 식을 풉니다. 통로 폭에 상관없이 맞지만, 메시가 경계층을
  분해해야 합니다.
- `solve_boundary_layer_acoustics`는 경계층을 벽 조건으로 바꾼 Helmholtz 식을 풉니다. 경계층 메시가 필요 없습니다. 경계층에 비해 벽 사이가
  멀고 벽이 완만하게 굽은 곳에서 맞습니다.

관과 슬릿으로 이루어진 3D 구조에는 기체를 등가 유체로 바꾸는
[`NarrowDuct`](acoustics3d.md#좁은-관과-틈-점성열-손실)가 있습니다.

## 예제

폭 1 mm, 길이 20 mm인 슬릿을 2 kHz, 1 Pa로 구동합니다. 테스트가 이 코드를 실행합니다.

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics, solve_thermoviscous_acoustics

air = dict(frequency=2000.0, mass_density=1.2043, speed_of_sound=343.2, dynamic_viscosity=1.814e-5,
           thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
ends = dict(prescribed_acoustic_pressure={"left": 1.0}, specific_acoustic_impedance={"right": 1.2043 * 343.2})

mesh = rectangle_mesh(20e-3, 1e-3, 60, 24)                                     # finer at the walls and at the ends:
mesh.nodes[:] = np.array([10e-3, 0.5e-3]) * (1 - np.cos(np.pi * mesh.nodes / [20e-3, 1e-3]))
full = solve_thermoviscous_acoustics(mesh, **air, **ends)                      # "top" and "bottom" are no-slip walls
wall_loss = full.viscous_dissipation_per_depth + full.thermal_dissipation_per_depth
loss = (wall_loss + full.impedance_absorbed_power_per_depth) / full.acoustic_input_power_per_depth       # 1

coarse = solve_boundary_layer_acoustics(rectangle_mesh(20e-3, 1e-3, 20, 2), **air, **ends)
ratio = (coarse.viscous_dissipation_per_depth + coarse.thermal_dissipation_per_depth) / wall_loss
print(f"wall losses {wall_loss:.3e} W/m, the wall condition gives {ratio:.4f} of them")
```

## 식

복소 진폭은 exp(−iωt)를 따릅니다. u, p, T는 밀도 ρ, 온도 T0로 정지한 기체에서 벗어난 작은 변화입니다.

- −iωρ u = ∇·σ, σ = −p I + μ(∇u + ∇uᵀ) + (μ_B − 2μ/3)(∇·u) I;
- ∇·u = iω(κ_T p − α T), κ_T = γ/(ρc²), γ = 1 + α²c²T0/c_p;
- −iωρc_p T + iωαT0 p = ∇·(k∇T).

경계층 두께는 δ_v = √(2μ/(ρω)), δ_t = √(2k/(ρc_pω))입니다. 1 kHz 공기에서 69 µm와 82 µm이고 1/√f로 줄어듭니다. 삼각형마다 속도와 온도는
2차, 압력은 1차입니다(Taylor–Hood). 복소 대칭 연립식은 희소 LU로 풉니다.

두 번째 모델의 벽 조건은 다음과 같습니다. n은 기체 바깥을 향하고 Δ_t는 벽을 따라 잰 라플라시안입니다.

∂p/∂n = −(1 + i)/2 · [δ_v Δ_t p − (γ − 1) δ_t k² p].

Berggren, Bernland, Noreland, *J. Comput. Phys.* **371**, 633 (2018)의 식 (26b)입니다. 그 논문은 exp(+iωt)를 쓰므로 켤레를 취했습니다.

## 입력

| 입력 | 조건 |
|---|---|
| (없음) | 강체 벽: 전체 모델은 u = 0, T = 0, 두 번째 모델은 벽 조건 |
| `prescribed_velocity` {태그: (u_x, u_y)}, 전체 모델 | 복소수 또는 (x, y) 콜백, T = 0 |
| `outward_normal_velocity` {태그: v_n}, 두 번째 모델 | 양수는 기체에서 나가는 방향 |
| `prescribed_acoustic_pressure` {태그: p} | 전체 모델: 법선 응력 −p n, 전단과 열유속 없음 |
| `specific_acoustic_impedance` {태그: Z} | 전체 모델: 법선 응력 −Z (u·n) n, 전단과 열유속 없음, Re Z ≥ 0 |
| `slip_walls` (태그들) | 전단과 열유속이 없는 강체: 대칭선과 무손실 벽, 좌표축에 평행해야 함 |
| `adiabatic_walls` (태그들) | 열유속이 없는 강체 점착 벽. 두 번째 모델은 벽 조건의 점성 부분만 남김 |
| `porous_regions` {영역: 재료}, 두 번째 모델 | 메시 영역의 흡음재. 그 옆의 벽은 단순한 강체 벽([다공성 흡음재](porous_acoustics.md)) |
| `interior_impedances` {메시 안쪽 변의 태그: 타공판 또는 Z}, 두 번째 모델 | 압력이 p1 − p2 = Z v_n만큼 뛰는 얇은 층([타공판](perforated_plates.md)) |
| `bonded_walls`, `sliding_walls`(태그), `surface_mass_density` {메시 안 변의 태그: kg/m²}, 두 번째 모델 | `porous_regions`의 `MovingFrame`이 벽에 붙는 방식과 거기 접착된 공기가 통하지 않는 시트([움직이는 골격](moving_frame.md)) |
| `frame_contact` {`interior_impedances`의 태그: `"bonded"`, `"gap"`, `"carried"`}, 두 번째 모델 | 판이나 천이 움직이는 골격과 맞닿는 방식([종류](moving_frame.md#면에-놓은-천이나-판)) |

- 한 태그에는 조건 하나만 주며, 조건이 있는 두 태그가 같은 변을 가질 수 없습니다. 구동이 점착 벽과 공유하는 모서리에서는 벽을 따르는
  성분이 남고 벽을 향하는 성분은 막히므로, 피스톤은 부피 속도를 온전히 전달합니다. 구동은 미끄럼 벽보다 우선합니다. 전달된 흐름은 `acoustic_volume_velocity`에 있습니다.
- 전체 모델의 임피던스 끝은 고른 속도를 요구하지만, 끝이 점착 벽과 만나는 모서리에서 기체는 멈춰 있습니다. 풀이가 그 모서리 요소의 흐름을 메우므로, 끝에서
  이어진 조각마다 고른 압력 p가 어떤 메시에서나 평균 속도 p/Z를 만듭니다.
- 서로 닿은 압력 경계는 공유하는 절점의 흐름을 나누어 가지며, 각 흐름의 합은 전체 흐름과 같습니다.
- 구동과 장은 실효값이 아니라 복소 최댓값(진폭)이고, 파워는 시간 평균입니다.
- `coordinate_system="axisymmetric"`은 메시를 (r, z)로 읽습니다. 축 r = 0에는 조건이 필요 없습니다. 파워는 깊이 1 m당
  값(`viscous_dissipation_per_depth`, W/m)이 아니라 한 바퀴 전체의 합(`viscous_dissipation`, W)입니다.
- `bulk_viscosity` μ_B를 생략하면 0입니다. `isobaric_expansion_coefficient` α를 생략하면 이상 기체의 1/T0를 씁니다. 이 값이 어떤 기체에도 없는
  γ > 1.70을 주면 거절합니다. 액체에는 그 액체의 값을 줘야 합니다. 물이라면 1.007 대신 2.79가 됩니다.
- 전체 모델은 세 꼭짓점이 모두 점착 또는 구동 변에 있는 삼각형을 거절합니다. 그곳의 압력이 불안정하기 때문입니다. 이웃한 두 변이 벽이면
  `rectangle_mesh`의 모서리에 그런 삼각형이 생기므로 대각선을 뒤집으세요.

## 결과

`particle_velocity`와 `temperature_change`는 절점 값 다음에 `edges` 중점 값이 이어집니다. `acoustic_pressure`는 절점 값이고, 두 번째 모델에서는 중점
값도 있습니다. 파워는 시간 평균입니다.

입력 = 점성 손실 + 열 손실 + 임피던스 흡수.

`acoustic_volume_velocity`(2D에서는 `_per_depth`)는 구동·임피던스 태그마다 기체 밖으로 나가는 복소 흐름 ∫ v_n dS입니다.

이 파워 등식은 성긴 메시를 포함해 어떤 메시에서도 반올림 오차까지 성립합니다. 계산 장부를 확인할 뿐 정확도를 보이는 것은 **아닙니다**.

## 메시

- 벽에서 요소 높이는 **경계층의 절반** 이하로 하고, 경계층 다섯 개 거리까지 이웃 요소의 비를 1.5 이하로 키우세요.
  첫 요소만 고와서는 부족합니다. 경계층 절반 다음에 9.5배 요소가 오면 감쇠가 3분의 1쯤 커집니다. 벽에서 경계층 두 개 거리 안에 닿는 요소의 높이가 경계층의
  2.5배를 넘으면 풀이기가 경고합니다.
- 벽을 따라서는 소리가 크기를 정합니다. 파장당 요소가 10개 이상이어야 하고, **좁은 통로**에서는 요소가 약 0.3/|K|보다 짧아야 합니다. K는 그 통로의
  파수입니다. 경계층보다 얇은 통로에서 |K|는 자유 공간의 ω/c보다 훨씬 큽니다. 1 kHz의 4 µm 슬릿에서 18이 아니라 918 1/m입니다. 이때 |K|h가 0.3, 0.9, 1.8이면 닫힌
  20 mm 통로의 끝 압력이 0.7, 8, 53 % 틀렸습니다. 풀이기는 벽 사이 거리로 |K|를 추정하고 0.3을 넘으면 경고합니다.
- 벽이 구동 끝이나 열린 끝, 모서리와 만나는 곳에서는 경계층이 갑자기 시작하므로 길이가 경계층 두께 이하인 요소가 필요합니다.
  예제에서 끝 요소의 길이가 0.5 mm(경계층 열 개)이면 벽 손실이 2.2 % 커지고, 경계층 한 개 길이이면 0.4 % 커집니다.
- `boundary_layer_resolution`은 벽 태그마다 가장 높은 벽 요소를 더 얇은 경계층 두께로 나눈 값입니다. 1보다 크면
  경고(`ThermoviscousResolutionWarning`)가 나옵니다. `boundary_layer_end_resolution`은 벽이 구동 끝이나 열린 끝과 만나는 곳에서
  벽을 따라 잰 요소 길이를 같은 두께로 나눈 값이고 한계도 같습니다. 두 벽 사이의 모서리는 확인하지 않습니다. 파장당 요소가 10개(두 번째 모델은 5개)보다 적어도 경고합니다.

| 벽 요소 / 경계층 | 2 | 1 | 1/2 | 1/4 |
|---|---|---|---|---|
| 감쇠의 오차, 반폭 10 δ_v 슬릿 | 4.1e-2 | 2.9e-3 | 4.3e-4 | 2.1e-4 |

## 벽 조건의 범위

이 조건은 벽의 곡률을 무시합니다. 메시와 무관하게 관에서 조건 자체가 갖는 감쇠 오차는 다음과 같습니다.

| 반지름 / δ_v | 5 | 10 | 30 |
|---|---|---|---|
| 감쇠의 오차 | 11 % | 5.6 % | 1.8 % |

슬릿에서는 반폭 5 δ_v부터 1e-4보다 작습니다. 두 벽 사이의 거리나 벽의 곡률 반지름이 경계층 열 개보다 작으면 경고합니다. 모서리의 손실은 다루지 않으며
이를 알리는 경고도 없습니다. 아래 공명기는 목에 날카로운 모서리가 있지만 두 모델의 Q는 1.8 % 안에서 맞습니다.

## 검증

기준은 풀이기를 쓰기 전에 정했습니다. K는 관의 복소 파수이고 a는 반폭 또는 반지름입니다. Im K는 감쇠입니다. 넓은 관에서는 |K|에 가려지므로 따로
판정했습니다. 정확한 관 모드는 관의 Kirchhoff 해와 슬릿의 Rayleigh 해이며, 풀이기와 별도로 유도했습니다.

| 시험 | 문턱값 | 측정값 |
|---|---|---|
| G1 슬릿, a/δ_v = 0.05, 0.5, 1, 3, 10, 30, 1 kHz: 정확한 모드와 비교한 K, Im K | 1e-3, 5e-3 | 1.5e-4, 5.5e-4 |
| G2 관, 같은 조건 | 1e-3, 5e-3 | 1.7e-4, 3.8e-4 |
| G1, G2 Zwikker–Kosten과 비교한 특성 임피던스, a/δ_v = 3 제외 | 2e-3 | 1.7e-3 |
| G1, G2 a/δ_v = 3의 특성 임피던스 | 2e-3 | **등록, 미충족**: 4.4e-3(슬릿), 5.4e-3(관) |
| G3 a/δ_v = 3, 세 번째 세분에서 K 오차의 차수와 그 오차 | ≥ 1.8; 1e-5 | 3.4와 3.2; 2.2e-7과 2.7e-7 |
| G4 1 MHz, a/δ_v = 3, μ_B = 0과 0.6 μ: 정확한 모드와 비교한 Im K | 5e-4 | 2.4e-4 |
| G4 같은 조건, 슬릿: K | 5e-5 | 3.8e-5 |
| G4 같은 조건, 관: K | 5e-5 | **등록, 미충족**: 5.4e-5(μ_B = 0), 5.3e-5(0.6 μ) |
| G5 벽 요소가 경계층의 1배, 1/2배일 때 감쇠 | 1e-2, 1e-3 | 2.9e-3, 4.3e-4 |
| G6 파워 등식, 두 모델 | 1e-10 | 5.4e-13 |
| G7 정확한 모드와 비교한 관 구간의 점성 손실과 열 손실 각각 | 2e-3 | 4.3e-4 |
| G8 점성과 열전도율 × 1e-4, 미끄럼 벽, `acoustics3d`와 비교 | 1e-3 | 4.9e-4 |
| G9 맥동 구와 병진 구, a = 3 δ_v: u와 T의 차수, 가장 고운 메시의 오차 | ≥ 1.8; 1e-2 | 3.9; 3.3e-5 |
| G10 관에서 벽 조건 자체의 2D 해와 비교: K, Im K | 1e-6, 1e-5 | 4.4e-9, 1.8e-7 |
| G11 Zwikker–Kosten과 비교한 벽 조건, 슬릿, 10과 30: Im K | 1e-4 | 2.4e-5 |
| G11 같은 비교, 관, 10과 30: Im K | 6e-2, 2e-2 | 5.6e-2, 1.8e-2 |
| G12 Helmholtz 공명기, 전체 모델과 비교한 벽 조건: 공명, Q | 1 %, 10 % | 0.05 %, 1.8 % |
| D6 단열 슬릿, a/δ_v = 1, 3, 10, k/√(1 − f_v)와 비교한 K, Im K. 열 손실 / 점성 손실 | 1e-3, 5e-3; 1e-3 | 1.4e-4, 6.5e-4; 9.1e-6 |
| D13 끝 요소가 경계층 한 개 길이일 때와 열 개 길이일 때의 벽 손실 오차, 경고 | ≤ 5e-3, 없음; ≥ 1e-2, 경고 | 4.2e-3, 없음; 2.2e-2, 경고 |
| G13 미끄럼 벽만 둔 벽 조건 풀이기를 `acoustics3d`와 비교 | 1e-4 | 5.3e-6 |

**넘지 못한 두 항목.** 둘 다 등록한 성긴 메시, 곧 관을 가로지르는 요소 네 개에서 나옵니다. 결과를 본 뒤 가로 방향만 세분하니 임피던스 오차는 1.6e-3(슬릿)과
1.7e-3(관), 1 MHz 관의 K 오차는 3.5e-6이었습니다. 나중에 한 계산이므로 판정은 바꾸지 않습니다. 다음 단계: 가로 방향 요소 여덟 개로 두 항목을 다시
등록합니다.

**게이트가 가려내는 것.** 등록한 오류 열한 가지를 시험했습니다. 열 가지는 풀이기에 넣었습니다. 켤레로 바꾼 시간 규약, 단열 벽, Pr = 1, −2μ/3 항이나 μ_B 누락, 두 후프 항 각각의
누락, αp 항 누락, 벽 조건에서 δ_v와 δ_t 바꾸기와 부호 뒤집기입니다. 열한 번째는 반폭 자리에 전체 폭을 쓴 것입니다. 모두 해당 게이트에서 걸립니다. 예상 하나는 틀렸습니다. αp 항이 없으면 T가 모든 곳에서
0이라 파워 등식 G6은 여전히 성립합니다. 이 오류는 G1이 잡습니다.

`tests/galerkin/test_thermoviscous_acoustics.py`가 1분 안팎에 게이트를 실행합니다. G3의 세 번째 세분, 가장 고운 구 메시, G12의 주파수 열다섯 개 전부는
`studies/thermoviscous_acoustics_judgement.py`에 있습니다.

## 한계

- 기체는 정지해 있고 소리는 선형입니다. 평균 유동이나 큰 소리에서 날카로운 모서리에 생기는 제트는 없습니다.
- 벽은 강체이며 등온, 단열, 무손실 가운데 하나입니다. 미끄럼과 온도 도약은 없습니다. 1 MHz, 6.6 µm 통로(G4)의 실제 공기에는 약 1 %의 미끄럼 효과가 있으므로 그
  게이트는 실제 공기가 아니라 코드를 확인합니다.
- 메시는 한 가지 기체로 채워집니다. 3D, 탄성 벽, 임피던스 끝이 없는 열린 공간은 다루지 않습니다. 다공성 영역은 경계층 모델에만 있습니다. JSON 문서는
  [`acoustics.thermoviscous2d`](../simcase/acoustics_thermoviscous2d.md)로 실행합니다.
- 비교할 수 있는 출판된 수치 표는 구하지 못했습니다. 기준은 닫힌 꼴의 해와 `acoustics3d`입니다.
- macOS와 Windows에서는 확인하지 않았습니다.
