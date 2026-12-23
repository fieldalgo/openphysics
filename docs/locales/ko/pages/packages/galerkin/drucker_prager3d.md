# 3D Drucker–Prager 소성

[English](../../../../../packages/galerkin/drucker_prager3d.md)

`galerkin.drucker_prager3d.solve_drucker_prager_3d`는 구속 압력이 클수록 강해지는 흙, 암석, 콘크리트를 소변형에서 하중
계수 경로를 따라 풉니다. 팽창각을 마찰각과 다르게 줄 수 있습니다. 응력은 인장이 양수입니다.

```python
import numpy as np
from galerkin.drucker_prager3d import solve_drucker_prager_3d
from galerkin.mesh3d import box_mesh

mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
fixed = {(int(n), c): 0.0 for c, face in enumerate(("x0", "y0", "z0")) for n in mesh.boundary[face]}
fixed |= {(int(n), 2): -0.005 for n in mesh.boundary["z1"]}
result = solve_drucker_prager_3d(
    mesh, youngs_modulus=1e9, poisson_ratio=0.3, friction_angle=np.deg2rad(25), dilation_angle=np.deg2rad(10),
    cohesion=1e6, prescribed_displacement=fixed, load_factors=[0.25, 0.5, 0.75, 1.0])
result.stress                        # (T, 3, 3) Pa: z 방향 -3.139 MPa, Mohr-Coulomb 강도
```

## 모델

평균 응력을 `p`, 편차 응력의 둘째 불변량을 `J2`라 하면 다음과 같습니다.

    sqrt(J2) + eta p = xi (c + H kappa),    d eps_p = d lambda (s/(2 sqrt(J2)) + etabar/3 I),    d kappa = xi d lambda

- `friction_angle`과 `dilation_angle`은 라디안이고 `0 <= dilation_angle <= friction_angle`입니다. `cohesion`과 함께
  Mohr–Coulomb 상수입니다. `cohesion_hardening_modulus`는 H(≥ 0)입니다. 각각 스칼라나 영역별 사전입니다.
- `cone`은 원뿔을 Mohr–Coulomb 면에 어디서 맞출지 정합니다. `"compression"`(삼축 압축, 기본값), `"tension"`(삼축 신장),
  `"plane_strain"`(평면 변형률) 가운데 고릅니다.
- 갱신은 닫힌 꼴의 후방 오일러입니다. 원뿔로 돌아가고, 그 복귀가 꼭짓점을 지나치면 꼭짓점으로 돌아갑니다. 접선은 일관
  접선이며, 두 각이 다르면 대칭이 아닙니다.
- `result.cohesion`은 현재의 `c + H kappa`입니다. `result.apex_points`는 요소마다 마지막 복귀가 꼭짓점이었던 적분점의
  수입니다. `plastic_strain`에는 소성 부피 변형률도 들어 있습니다.
- 메시, 지지, 하중, `load_factors`, `load_cases`, `curved_faces`, 뉴턴 반복, 나머지 결과, `PlasticityConvergenceError`는
  [`solve_j2_plasticity_3d`](plasticity3d.md)와 같습니다.

## 일정한 하중과 변하는 하중 함께 주기

구속 압력을 먼저 주고 축 하중을 올립니다(`supports`는 위 `fixed`에서 0인 지지만 담은 것입니다).

```python
result = solve_drucker_prager_3d(
    mesh, youngs_modulus=1e9, poisson_ratio=0.3, friction_angle=np.deg2rad(25), dilation_angle=np.deg2rad(10),
    cohesion=1e6, prescribed_displacement=supports,
    load_cases={"confinement": {"traction": {"x1": (-3e6, 0, 0), "y1": (0, -3e6, 0), "z1": (0, 0, -3e6)}},
                "axial": {"traction": {"z1": (0, 0, -7e6)}}},
    load_factors={"confinement": [1, 1, 1, 1], "axial": [0, 0.5, 0.8, 1]})
result.stress                        # z 방향 -10 MPa, 옆 방향 -3 MPa. 축 하중 7.53 MPa에서 파괴
```

첫 걸음은 구속 압력 전체를 0에서 직선으로 줍니다. 여기서는 그 압력만으로 항복하지 않으므로 한 걸음이면 됩니다. 비탈의
자중처럼 첫 하중만으로 항복한다면 여러 걸음으로 나눕니다. 규칙은
[하중마다 다른 계수](plasticity3d.md#하중마다-다른-계수)에 있습니다. [삼축 시험 실행 예제](../../../../../../examples/galerkin/triaxial_test_3d.py)는
축 하중 대신 축 변형률을 제어합니다.

## 원뿔 고르기

원뿔 하나로 모든 상태에서 Mohr–Coulomb와 맞출 수는 없습니다. 마찰각 25°, 팽창각 10°, c = 1 MPa일 때 단축 강도는 다음과
같습니다.

| 원뿔 | 압축 (MPa) | 인장 (MPa) |
|---|---:|---:|
| `compression` | 3.139 | 1.589 |
| `tension` | 2.110 | 1.274 |
| `plane_strain` | 1.999 | 1.233 |
| Mohr–Coulomb | 3.139 | 1.274 |

`"plane_strain"`은 이런 단축 상태가 아니라 평면 변형률에 쓰는 원뿔입니다. 두 각이 같으면 붕괴할 때 Mohr–Coulomb와 맞습니다.
팽창각이 10°이면 평면 변형률 강도는 Mohr–Coulomb보다 압축에서 1.7 %, 인장에서 0.7 % 낮습니다.

## 검증

기준은 풀이를 만들기 전에 등록했습니다. 따로 적지 않으면 E = 1 GPa, nu = 0.3, c = 1 MPa, 마찰각 25°, 팽창각 10°,
압축 원뿔입니다. 시험은 `tests/galerkin/test_drucker_prager3d.py`와
`tests/galerkin/test_crosscheck_skfem_drucker_prager3d.py`입니다.

| | 확인 | 기준 | 측정 | |
|---|---|---|---|---|
| P1 | 맞춘 원뿔로 구한 압축·인장 단축 강도와 Mohr–Coulomb; 강도를 넘는 하중 | ≤ 1e-10, 넘지 않음; 그 아래에서 멈춤 | 4.4e-16; 멈춤 | 충족 |
| P2 | 단축 변형률(마찰각 15°, 팽창각 5°), 1걸음과 7걸음, P1과 P2, 닫힌 꼴 | ≤ 1e-10 | 3.7e-16 | 충족 |
| P3 | 꼭짓점 복귀, 전단 있음과 없음, H = 0과 50 MPa | ≤ 1e-10 | 7.2e-16 | 충족 |
| P4 | 원뿔마다 세 걸음 경로 20개, 모든 절점 처방, 텐서 방정식을 일반 근 찾기로 푼 값과 비교 | ≤ 1e-10 | 2.3e-13 | 충족 |
| P5 | 두 각이 1e-6 rad일 때 von Mises 완전 소성과 비교 | ≤ 1e-5 | 단축 응력 2.8e-6; 모든 절점을 고정한 단순 전단: 응력 2.2e-5, 다른 값 ≤ 2.3e-6 | **등록했으나 미충족**(전단의 응력) |
| P6 | 평면 변형률 강도, 두 각 25°, 변형률 2 %를 20걸음 | ≤ 1e-7, 넘지 않음 | 압축 3.3e-9, 인장 1.3e-13 | 충족 |
| T1 | 점 접선과 중앙 차분, 탄성·원뿔·꼭짓점 상태 | ≤ 1e-6 | 1.5e-9 | 충족 |
| T2 | 곡면 구 n = 4에서 조립한 접선 | ≤ 1e-6 | 1.5e-10 | 충족 |
| T3 | 이어진 잔차 셋에서 추정한 뉴턴 차수, 구 n = 4 | ≥ 90 %가 차수 ≥ 1.8 | 18개 중 78 %, 최소 0.85 | **등록했으나 미충족** |
| G2 | 내압을 받는 두꺼운 구, 1.2a와 1.5a까지 소성, 곡면 P2, n = 4, 6, 8: u(a), u(b)를 닫힌 꼴 응력장과 그 변위에 비교 | n = 8에서 ≤ 2e-2; 감소; 차수 ≥ 1 | 최대 2.8e-2, 1.0e-2, 4.9e-3; 차수 ≥ 2.4 | 충족 |
| X1 | 제하를 포함한 구 n = 3, 별도 점 갱신을 쓴 scikit-fem 12.0.2 저장값과 비교 | ≤ 1e-8 | 6.1e-15 | 충족 |

P5: 풀이의 잘못이 아닙니다. 1e-6 rad에서도 흐름은 조금 팽창합니다. 모든 절점을 고정하면 이 팽창이 전단 응력의 2.2e-5인 압력
`K etabar lambda`를 만들며, 측정값이 바로 이 값입니다. 1e-7 rad에서는 차이가 2.2e-6입니다. 등록한 각이 등록한 문턱에 비해
컸습니다. 둘 다 그대로 둡니다.

T3: 사후에 확인한 결과, 하중 계수마다 마지막 잔차 쌍은 배수 1.3 이하로 2차로 줄어듭니다. 그 앞의 쌍은 항복한 점의 집합이
아직 바뀌어 고르지 않게 줄어듭니다. 문턱은 그대로 둡니다.

G2의 문턱은 이 모형을 재기 전에 J2 풀이의 결과에서 정했습니다. n = 8 행은
`OPENPHYSICS_PLASTIC_MODELS_GATES=1`일 때만 돕니다(약 30초).

## 한계

- **아무것도 잡지 않는 부분은 풀기 전에 거부합니다.** 따로 떨어진 부분과, 나머지와 선이나 점으로만 만나는 부분은 모두 지지로
  잡혀 있어야 합니다. `ValueError`가 자유로운 움직임의 수를 알려 줍니다. 규칙은 [선형 풀이](elasticity3d.md)와 같습니다.
- 두 각이 다르면(비연관 흐름) 한계 하중 부근에서 해가 하나가 아닐 수 있고 메시에 따라 달라질 수 있습니다. 한계 하중을
  쓰기 전에 메시를 비교합니다.
- `dilation_angle = 0`이면 흐름 법칙에 부피 변화가 없어 꼭짓점에 이를 수 없습니다. 이때 꼭짓점을 넘은 점은 꼭짓점 응력으로
  자르고, 줄어든 부피 변형률을 소성 변형으로 둡니다. 팽창이 아니라 인장 절단입니다. 이 경우 경화는 거부합니다.
- 초기 응력은 0이고 현장 응력을 줄 입력이 없습니다. 자중을 첫 하중으로 주면 응력 상태는 만들어지지만 그 변위가 결과에
  남습니다. 그 걸음의 변위를 빼서 씁니다.
- 소변형만 다룹니다. 점착력 연화, 압축 캡, 별도의 인장 절단, Mohr–Coulomb 모서리, 간극 수압, 속도 의존은 없습니다.
- 전단이 계속되면 팽창도 한없이 계속됩니다.
- [`mechanics.plasticity3d`](../simcase/mechanics_plasticity3d.md#다른-재료-모형-model) 문서가 이 모형을 받습니다. Studio 화면은 없습니다. JAX와 PyTorch 값은 거부합니다.
- Linux에서 확인했습니다.

[강도 실행 예제](../../../../../../examples/galerkin/soil_strength_3d.py)
