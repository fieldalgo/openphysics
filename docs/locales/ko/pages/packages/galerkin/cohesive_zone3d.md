# 3D 탄성체의 응집 영역 박리

[English](../../../../../packages/galerkin/cohesive_zone3d.md) | **한국어**

`galerkin.cohesive_zone3d.solve_cohesive_zone_3d`는 10절점 사면체로 된 두 물체가 맞닿은 계면을 따라
준정적으로 떨어지는 과정을 소변형에서 따라갑니다. 박리 앞면은 계면 안에서 어떤 모양이든 될 수 있습니다.
계면 법칙, 하중 제어, 수치 방법은 [2D 모듈](cohesive_zone2d.md)과 같고, 이 쪽에는 다른 점을 적습니다.

```python
from galerkin.cohesive_zone3d import CohesiveLaw3D, solve_cohesive_zone_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

mesh = QuadraticMesh3D.from_mesh(two_body_mesh)      # a Mesh3D with tags "lower" and "upper" on the interface
law = CohesiveLaw3D(cohesive_stiffness=1e16, cohesive_normal_strength=30e6,
                    cohesive_shear_strength=42.4e6, mode_i_fracture_energy=300.0,
                    mode_ii_fracture_energy=600.0, mixed_mode_exponent=2.0)
opening = {("upper_end", 2): 1.0, ("lower_end", 2): -1.0}
result = solve_cohesive_zone_3d(mesh, youngs_modulus=70e9, poisson_ratio=0.3,
                                cohesive_interface=("lower", "upper"), cohesive_law=law,
                                prescribed_displacement={("clamped", c): 0.0 for c in range(3)},
                                load_pattern=opening, control_pattern=opening,
                                control_displacement=steps, initial_damage=precrack)
result.force                # (S,) N, the load factor P
result.delaminated_area     # (S,) m^2, interface area with damage 1
result.dissipated_energy    # (S,) J
```

## 입력

- `mesh`: `QuadraticMesh3D`, 곧 변이 곧은 10절점 사면체입니다. 1차 사면체는 거부합니다. 박리를 일으키는 굽힘에서
  너무 뻣뻣하기 때문입니다.
- `cohesive_interface`: `(lower, upper)`. 삼각형이 하나씩 겹치고 양쪽의 절점 번호가 따로인 바깥 면 꼬리표 둘입니다.
  법선은 아래 물체에서 위 물체로 향합니다.
- `cohesive_law`: `CohesiveLaw3D`. 필드는 2D 법칙과 같습니다.
- `prescribed_displacement`: 동차 지지, {(절점 또는 면 꼬리표, 성분): 0.0}, 성분은 0, 1, 2.
- `load_pattern` f와 `control_pattern` c: {(절점 또는 면 꼬리표, 성분): 가중치}, 무차원. 꼬리표의 가중치는 균일한
  견인처럼 나뉘며 절점 가중치의 합은 준 값과 같습니다. 가한 힘은 P f이고 P의 단위는 N입니다.
- `control_displacement`: 하중 단계마다 c · u의 값(m). 올리고, 내리고, 다시 올릴 수 있습니다.
- `initial_damage`: None, 또는 `mesh.tagged_faces[lower]`의 행마다 [0, 1]의 값 하나. 1이면 예비 균열입니다.
- Newton 방법의 `relative_tolerance`(기본 1e-8)와 `iteration_limit`(기본 30).

## 계면 요소

6절점 삼각형 한 쌍이 요소 하나입니다. 분리는 단위 접선 둘과 법선을 따른 `[미끄럼 1, 미끄럼 2, 열림]`이고, 그 축은
`interface_axes`에 있습니다. 법칙은 2D 법칙의 미끄럼 자리에 미끄럼 벡터의 길이를 쓰므로 접선을 어떻게 고르든 같습니다.
모드 II와 III의 강도와 인성은 같습니다.

견인은 세 변의 중점에서 작용하며 각각 넓이의 3분의 1을 맡습니다. 6절점 삼각형의 꼭짓점 형상 함수는 적분하면 0이므로 이것이
이 요소의 절점(Newton–Cotes) 적분이고, 2D의 끝점 적분에 해당합니다. 계면의 꼭짓점 절점은 스스로 계면 견인을 받지 않고
물체가 붙잡습니다.

## 풀이

- 하중 단계마다 c · u를 정해 두고 일관 접선의 Newton 방법으로 평형을 풉니다(물체와 계면 강성의 희소 LU). 안 되면 반씩 나눈
  하위 단계, 손상을 고정한 풀이, 소산 제어의 순서로 갑니다.
- 소산 제어 하위 단계는 손상이 요구한 에너지의 10분의 1 이상을 소산하고 단계의 목표를 지나치지 않을 때만 받아들입니다. 그래서
  원점 근처로 제하하거나 더 손상된 상태에서 되돌아올 수 없습니다. 그런 하위 단계가 없으면 단계를 알려 주는
  `CohesiveConvergenceError`로 끝납니다.
- 잔차는 더해진 힘 크기의 반올림 단위 네 배에서도 받아들입니다. 완전히 분리된 뒤 남은 힘은 상대 허용치를 쓰기에 너무 작을 수 있습니다.
- 하위 단계의 소산 에너지는 점의 손상이 마지막으로 자란 때와 하위 단계 끝의 모드 혼합비에서 (K λ²/2) dd를 적분한 값의 평균입니다.
- 외부 일에서 변형 에너지와 소산 에너지를 뺀 값을 마지막 소산 에너지의 10 % 넘게 움직이는 하중 단계는 `RuntimeWarning`이 알려
  줍니다. 단계가 일의 적분에 너무 크거나 풀이가 하중 경로를 벗어난 것입니다.

## 결과

`CohesiveZone3DResult`, S단계와 계면 요소 E개. 요소 e는 `mesh.tagged_faces[lower]`의 e행이고, 점은 그 행의 변 01, 12, 20의
중점입니다.

| 필드 | 모양 | 단위 | 뜻 |
|---|---|---|---|
| `control_displacement` | (S,) | m | c · u |
| `force` | (S,) | N | 하중 계수 P |
| `load_point_displacement` | (S,) | m | f · u, P와 일로 짝을 이루는 변위 |
| `damage`, `mean_damage` | (S, E, 3), (S, E) | 1 | 점의 손상과 요소 평균 |
| `delaminated_area`, `process_zone_area` | (S,) | m² | 손상 1인 넓이(초기 손상 포함)와 0 < 손상 < 1인 넓이 |
| `dissipated_energy`, `external_work`, `strain_energy` | (S,) | J | 하중 경로 시작부터의 에너지. 변형 에너지는 물체와 탄성 계면의 합 |
| `iteration_count`, `substep_count`, `dissipation_control_substep_count` | (S,) | 1 | 단계의 Newton 반복과 하위 단계 |
| `displacement` | (N, 3) | m | 마지막 단계 |
| `interface_separation`, `interface_traction` | (E, 3, 3) | m, Pa | 마지막 단계, 점의 [미끄럼 1, 미끄럼 2, 열림] |
| `interface_axes` | (E, 3, 3) | 1 | 행: 단위 접선 둘과 단위 법선 |

## 검증

구현 전에 참조와 허용치를 등록했습니다. E = 70 GPa, ν = 0.3, K = 1e16 Pa/m, N = 30 MPa, S = N√2, G_Ic = 300 N/m,
G_IIc = 600 N/m, η = 2. Linux, BLAS 한 스레드에서 `tests/galerkin/test_cohesive_zone3d.py`로 쟀습니다.

| 기준 | 등록 | 결과 |
|---|---|---|
| M1 곡선 아래 넓이 = G_Ic + (G_IIc − G_Ic)B^η, 정점 = Kδ₀, 혼합비 다섯 | 1e-9, 1e-12 | 충족 |
| M2 접선 대 중앙 차분, 무작위 상태 2000개에서 꺾인 점을 뺀 것 | ≤ 1e-6 K | 충족 |
| M3 접선 축을 돌린 것, 미끄럼 한 성분을 `CohesiveLaw2D`와 비교 | 1e-12 | 충족 |
| M4 손상은 줄지 않고 제하는 할선 | 1e-12 | 충족 |
| M5 혼합 모드 DCB를 계면 법선 둘레로, 그리고 축을 순환시켜 돌림: 힘, 소산 에너지 | 1e-7 | 6.1e-13, 1.6e-12 |
| P1 기울어진 계면의 균일 견인: 모든 점에서 분리 = 견인/K | 1e-8 | 충족 |
| P2 요소 쌍을 열림, 접선 세 방향의 미끄럼, B = 0.5로 분리: 소산 에너지 = G_c(B) × 넓이 | 1e-6 | 4.6e-13 |
| P3 같은 것을 최종 분리 너머까지 한 단계로 | 1e-6 | 4.6e-13 |
| I 14 mm DCB: 0까지 제하하고 다시 하중하는 동안 손상 불변 | 1e-12 | 2.2e-16 |
| 같은 것: 제하 직선이 원점을 지남 | 1e-6 | 2.4e-12 |
| 같은 것: 변위 0에 남는 힘, 최대 하중 대비(2D 값 1.05e-4를 알고 정함) | 5e-4 | 8.6e-5 |
| 같은 것: 순환 뒤의 힘과 0에서 한 단계로 간 힘 | 1e-6 | 1.7e-12 |
| U 시편 1e-9, 1e-6, 1, 1e3 m와 힘 1e-9, 1e3배에서 같은 경로: 힘, 손상, 소산 에너지 | 1e-6 | 8.0e-12 |

등록한 P2와 P3의 물체는 첫 실행 뒤 바꿔야 했습니다(사후, 허용치는 그대로). 자유로운 덩어리는 분리되면서 돌았고, 완전히 분리된
덩어리는 떠다녔습니다. 이제 덩어리는 분리 방향으로만 움직이고 1 Pa의 층에 매달립니다.

아직 재지 않은 것: 등록한 이중 외팔보(DCB)와 단부 노치 굽힘(ENF) 연구, 곧 휘는 앞면의 3D 선형 탄성 파괴역학, 보 이론, 2D 엔진과의
비교, 메시 수렴, 한쪽 하중의 일 수지, 풀이 시간. 그때까지 박리 앞면의 정확도와 거기 필요한 요소 수는 확립되지 않았습니다.

## 한계

- 변이 곧은 10절점 사면체, 등방 선형 탄성 영역, 작은 변위와 회전.
- 호출 하나에 꼬리표 한 쌍, 삼각형끼리 맞아야 합니다.
- 응집 영역을 요소 여러 개로 푸세요. 두께 H인 팔에서 그 길이는 약 (E G_Ic/N²)^{1/4} H^{3/4}입니다.
- `external_work`는 하위 단계의 사다리꼴 합입니다. 힘이 바뀌는 곳에서는 단계를 작게 하고, 다시 하중할 때는 이전 최대에 단계를 두세요.
- Newton 반복마다 직접 풀이가 모델 전체를 분해하므로 모델이 커지면 시간과 메모리가 빠르게 늡니다.
- 닫힌 면의 마찰, 속도 효과, 피로, 열·습기 하중, 0이 아닌 지정 변위는 없습니다.
- NumPy 값만(JAX·PyTorch 미분 없음).
