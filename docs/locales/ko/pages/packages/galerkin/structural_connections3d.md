# 3D 고체의 볼트 예하중, 연결 요소, 점 스프링

[English](../../../../../packages/galerkin/structural_connections3d.md) | **한국어**

`galerkin.structural_connections3d`는 면 전체를 붙이지 않고 3D 고체 부품을 잇습니다. 기준점과 면을 잇는 강체 연결과 하중 분배
연결, 점 사이의 선형 스프링, 점질량, 볼트를 조이는 예하중 단면이 있습니다. `solve_connected_elasticity_3d`가 선형 사면체(`Mesh3D`)와
10절점 사면체(`QuadraticMesh3D`)에서 선형 정적 문제를 풉니다.
`solve_connected_modes_3d`는 선형 사면체에서 고유진동수를 구합니다. 모든 양은 SI 단위의 숫자입니다.

**접촉은 다루지 않습니다.** 이은 면은 실제 이음이 벌어질 곳에서도 붙은 채로 있습니다. 결과를 믿기 전에 이음면을 읽으십시오.
[이음이 벌어졌는가](#이음이-벌어졌는가)를 보십시오.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.structural_connections3d import DistributingLink, PointSpring, solve_connected_elasticity_3d

mesh = box_mesh(0.10, 0.02, 0.02, 20, 4, 4)
clamp = {(int(node), axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
result = solve_connected_elasticity_3d(
    mesh, youngs_modulus=210e9, poisson_ratio=0.3, prescribed_displacement=clamp,
    links={"tip": DistributingLink("x1", position=(0.13, 0.01, 0.01))},     # 끝면에서 30 mm 떨어진 점
    force={"tip": (0, 0, -500)},
    springs={"stop": PointSpring("tip", translational_spring_stiffness=(0, 0, 1e6))})
tip = result.points["tip"]
print(tip.displacement, tip.rotation)                # 점의 변위 m, 회전 rad
print(result.springs["stop"].force)                  # 점이 받는 힘 N
```

## 모델

**연결**은 하나 이상의 태그에 속한 면을 `position`에 있는 기준점에 묶습니다. 기준점은 변위 U와 작은 회전 θ를 가집니다.
메시 절점일 필요가 없고 어디에 있어도 됩니다.

- **`RigidLink`**(RBE2형). 면의 모든 절점이 u = U + θ × (x − x₀)로 움직입니다. 면은 변형하지 못합니다. 기준점의 움직임을 지정할 수
  있습니다. `prescribed_points={("name", "uz"): 1e-4, ("name", "rx"): 0.0}`처럼 m와 rad로 줍니다. 지정하지 않은 성분은
  자유이므로, `ux`, `uy`, `uz`만 잡으면 구면 힌지가 됩니다.
- **`DistributingLink`**(RBE3형). 면은 자유롭게 변형합니다. U와 θ는 면의 변위에 가장 가까운 강체 운동이며, 차이의 제곱을 면적분해
  정합니다. 기준점의 힘 F와 모멘트 M은 면에 t = F/A + b × (x − c)의 표면력으로 작용합니다. c는 면의 도심이고 b는 모멘트에서
  정해집니다. 기준점은 면을 따라가므로 지정할 수 없습니다. 접지 스프링으로 잡으십시오. 면에 지지된 절점이 있어도 되며, 그 절점은
  하중 일부를 바로 받습니다.
- **`PointSpring`**은 두 연결의 기준점, 또는 기준점 하나와 땅을 잇습니다. `axes` 방향의 병진 강성 셋(N/m)과 회전 강성
  셋(1 rad당 N m)이 있습니다. 0이면 그 방향은 자유입니다. 양 끝을 한 `position`까지 강체로 옮겨 상대 운동을 구하므로, 전체가
  강체로 움직이면 힘이 생기지 않고 모멘트가 평형을 이룹니다.
- **`PretensionSection`**은 볼트를 가로지르는 평면 단면입니다. 두 면은 접합면처럼 절점이 겹친 서로 다른 면 태그입니다. 접선 변위는
  같고, 법선 방향으로 겹친 길이 하나가 미지수 `adjustment`(m, 양수는 볼트를 짧게 함)입니다. 인장력 `axial_force`를 주거나, 앞서
  구한 `adjustment`를 줍니다. 음의 `axial_force`는 거부합니다. 0은 조이지 않은 볼트입니다.
- **`bonded_interfaces`**는 [탄성](elasticity3d.md)에서처럼 맞물리는 면 쌍을 완전히 붙입니다.

`force`(N)와 `moment`(N m)는 연결 이름마다 기준점에 줄 벡터입니다. 재료, 지지, 체적력, 표면력은
[`solve_elasticity_3d`](elasticity3d.md)와 같습니다.

한 절점은 강체 연결, 예하중 단면, 접합 가운데 하나에만 속할 수 있습니다. 강체 연결 둘이 한 요소의 모든 절점을 함께 잡는 모델은
받습니다. 변형이나 스프링 에너지 없이 움직일 수 있는 모델은 거부하고, 기하에서 센 자유 운동의 수를 알려 줍니다.

**결과.** `Elasticity3DResult`의 장에 이름별 사전 셋이 더해집니다. `points`(변위, 회전, 준 하중, 반력, 연결이 면에 전달하는
`force`와 `moment`, 모멘트는 기준점에 대한 값), `springs`(첫째 점이 받는 힘과 모멘트),
`pretension_sections`(`adjustment`, `axial_force`)입니다. `bond_force`에는 모든 연결의 절점력이 들어갑니다.

### 가중치는 도구마다 다릅니다

면적 대신 절점에 가중치를 주는 도구는 하중 분배 연결에서 다른 값을 냅니다. 한쪽을 고정한 강철 블록(40 × 20 × 20 mm, 끝면
중심에 힘)에서 절점마다 **같은** 가중치를 쓰면 면적분과 이만큼 다릅니다.

| 끝면 | 축 방향 변위 | 가로 변위 | 회전 |
|---|---:|---:|---:|
| 같은 크기 4 × 4칸 | +3.9 % | +0.4 % | +1.3 % |
| 같은 크기 8 × 8칸 | +1.9 % | +0.2 % | +0.9 % |
| 한 모서리로 갈수록 작은 4 × 4칸 | +11.2 % | +3.2 % | +5.5 % |

절점이 맡은 면적을 가중치로 쓰면 차이는 여기서 최대 0.2 %입니다. 도구를 비교할 때는 가중치부터 맞춰 보십시오.

## 볼트를 조이고 하중 주기

두 번 풉니다. 첫 풀이에서 인장력을 주어 조임량을 얻고, 둘째 풀이에서 조임량을 잠그고 외력을 더합니다.

```python
cut = ("bolt_low_z1", "bolt_high_z0")
tightened = solve_connected_elasticity_3d(mesh, pretension_sections={
    "bolt": PretensionSection(cut, axial_force=20e3)}, **joint)
locked = tightened.pretension_sections["bolt"].adjustment
loaded = solve_connected_elasticity_3d(mesh, pretension_sections={
    "bolt": PretensionSection(cut, adjustment=locked)}, traction=service, **joint)
loaded.pretension_sections["bolt"].axial_force        # 하중을 받을 때의 볼트 힘
```

문제는 선형입니다. 예하중이 구조를 단단하게 하지 않으며(응력 강성 없음), 볼트가 여럿일 때 조이는 순서도 차이를 만들지 않습니다.

### 이음이 벌어졌는가

붙인 이음은 인장을 견디지만 볼트 이음은 그렇지 않습니다. 하중을 준 풀이마다 이음면을 읽으십시오.

1. `result.bond_resultant("lower_joint", position=...)`가 면의 법선 합력을 줍니다. 음수면 두 부품을 누릅니다. 양수면 이음이
   벌어진 것입니다.
2. 면에 닿은 요소의 최대 법선 응력을 봅니다. 합력이 아직 압축이어도 **어디든 양수면 이음은 그곳에서 벌어집니다**.

[`examples/galerkin/bolted_joint_3d.py`](../../../../../../examples/galerkin/bolted_joint_3d.py)는 10 mm 판 둘과 20 kN으로 조인 볼트
하나로 이 둘을 보여 줍니다.

| 판에 준 하중 | 볼트 | 이음면 합력 | 이음면 최대 응력 | |
|---:|---:|---:|---:|---|
| 0 kN | 20.00 kN | −20.00 kN | −2.07 MPa | 닫힘 |
| 0.4 kN | 20.01 kN | −19.61 kN | −0.57 MPa | 닫힘 |
| 5 kN | 20.10 kN | −15.10 kN | +16.70 MPa | **벌어짐** |

5 kN에서 이음은 전체로는 아직 15 kN으로 누르지만 가장자리는 인장입니다. 그 행의 볼트 힘은 유효하지 않습니다. 실제 이음은 가장자리가
벌어지고 볼트가 하중을 더 받습니다. 응력은 성긴 선형 사면체 메시의 값이므로, 경계에 가까우면 메시를 줄여 보고 판단하십시오. 그
너머는 접촉 풀이가 필요합니다.

## 고유진동수

`solve_connected_modes_3d`는 같은 연결, 스프링, 접합에 `mass_density`와 `point_masses`를 받습니다. 연결의 기준점에 둔
`PointMass`는 메시로 만들지 않은 강체 부품을 대신합니다.

```python
import numpy as np
from galerkin.structural_connections3d import PointMass, RigidLink, solve_connected_modes_3d

motor = PointMass(mass=0.8, rotational_inertia=np.diag([2e-4, 3e-4, 3e-4]))          # kg, kg m^2
modes = solve_connected_modes_3d(
    mesh, youngs_modulus=210e9, poisson_ratio=0.3, mass_density=7850.0, prescribed_displacement=clamp,
    links={"flange": RigidLink("x1", position=(0.13, 0.01, 0.01))},                  # 모터의 질량 중심
    point_masses={"flange": motor}, mode_count=4)
print(modes.frequency)                                                                # Hz
```

- 연결의 `position`은 질량 중심이어야 합니다. `rotational_inertia`는 그 점에 대한 전역 축의 값입니다. 면에서 떨어진 거리는
  계산에 들어갑니다.
- 결과는 `StructuralModes3DResult`입니다. 모드 형상의 일반화 질량은 점질량까지 합쳐 1입니다.
- 지지와 `prescribed_points`는 0이어야 합니다. 모든 강체 운동을 잡아야 하며, 스프링도 잡는 것으로 셉니다.
- 조여서 잠근 볼트는 붙은 쌍입니다. 단면의 두 면을 `bonded_interfaces`에 넣으십시오. 예하중은 여기서 진동수를 바꾸지 않으며(응력
  강성 없음), 이음이 열리고 닫히는 효과도 없습니다.
- [구조 고유진동](structural_modes3d.md)처럼 선형 사면체만 받습니다. 성긴 메시에서는 굽힘 진동수를 크게 냅니다.

## 풀이

연결, 단면, 접합을 소거하므로 연산자는 대칭 양정치입니다. 미지수 10,000개까지는 분해하고, 그보다 크면
[탄성 풀이의 반복법](elasticity3d.md)을 쓰며 분해가 예비 수단입니다. 그 뒤 잔차로 해를 다듬습니다. 다듬을 때 변위나 응력이 아직 모형 전체의
가장 큰 값의 1e-9보다 많이 바뀌면 의심스러운 답을 돌려주지 않고 `ValueError`("too ill-conditioned")를 냅니다. 물체마다가 아니라 모형 전체를 기준으로 합니다.
응력이 훨씬 큰 물체가 함께 있으면, 아주 무른 스프링에 매달려 응력이 작은 물체는 자기 응력에 견준 오차가 더 클 수 있습니다. 독립
검토에서 스프링이 강성의 1e-8배일 때 최대 1e-7, 1e-10배일 때 최대 1e-5였습니다. 아래 실행에서는 물체가 자기
강성의 1e-5배 이하인 스프링에만 매달린 경우와, 하중 분배 기준점에 1e7배 이상의 스프링을 단 경우에 거부했습니다. 고정된 물체의 강체
연결 기준점에 스프링을 단 경우는 1e-8배부터 1e8배까지 모두 풀었습니다.

스프링이 달린 하중 분배 연결은 면의 절점끼리 꽉 찬 블록을 만듭니다. 면 절점 1,000개면 성분 900만 개가 늘어납니다. 스프링이 없으면
늘지 않습니다.

## 검증

기준과 문턱은 코드보다 먼저 등록했습니다. 오차는 상대값입니다.

| | 확인 | 결과 |
|---|---|---|
| K1 | 선형·10절점의 모델 열 개. 모든 구속을 라그랑주 승수로 둔 scikit-fem 행렬과 비교: 변위, 기준점, 조임량, 스프링 힘, 단면 힘 | ≤ 1e-9 (문턱) |
| K1 | 조이고 잠근 뒤 하중, ν = 0.3, 같은 기준 | ≤ 1e-9 (문턱) |
| B1, B2 | 원점 둘에 대한 힘·모멘트 평형(연결마다), 에너지 | ≤ 1e-9 (문턱) |
| X1 | 한쪽을 고정한 막대, ν = 0, 두 연결로 준 편심 힘과 모멘트, 보의 정확해 | ≤ 1e-9 (문턱), 1e-9, 1, 1e3 m |
| X2 | 병렬 스프링으로 본 볼트와 부재: 조임량, 하중을 줄 때의 두 힘 | ≤ 1e-9 (문턱), 같은 단위 |
| D1 | 하중 분배 연결과 선형 표면력을 준 `solve_elasticity_3d`, 곡면 | ≤ 1e-9 (문턱) |
| Z1 | 모든 연결을 가진 조립체의 강체 운동 | 힘 ≤ 1e-9 (문턱) |
| H1 | 고정된 구 껍질 안에 붙은 구, ν = 0.3, 4·8·12분할, 닫힌 꼴 | 차수 1.88(힘), 1.87(모멘트), 1.80(분배), 문턱 1.7. 마지막 오차 7.0e-3, 1.7e-2, 8.6e-3 |
| H1 | ν = 0.45인 같은 문제 | **등록, 미충족**: 차수 1.679(힘), 1.627(분배), 문턱 1.7. 모멘트 1.809는 충족. scikit-fem이 같은 메시에서 1e-9까지 같은 오차를 내므로, 이만큼 비압축성에 가까우면 선형 사면체가 아직 점근 구간에 들지 않습니다 |
| H2 | 평면 변형에서 갈라진 고리의 틈 닫기(볼테라 전위) | 선형: 차수 1.93(문턱 1.7), 마지막 5.0e-2(문턱 7e-2). 10절점: 차수 3.76(문턱 3), 마지막 5.9e-4(문턱 1e-3) |
| U1 | 길이 단위 1e-9~1e3 m, 응력 단위 1e-9~1e11 | ≤ 1e-9 (문턱) |
| I1 | 반복법과 분해, 미지수 12,000개, 기준점이 면 크기의 절반과 20배 떨어진 경우 | ≤ 1e-8 (문턱) |
| S2 | 물체 강성의 1e-8~1e8배 스프링: 변위, 응력, 스프링 힘을 확장 정밀도로 다듬은 해와 비교 | ≤ 1e-8 (문턱) 또는 거부 |
| K2 | 면에서 떨어진 점에 관성 텐서를 둔 모델 넷의 모드 여섯. 구속식의 영공간으로 줄인 scikit-fem 행렬과 비교: 진동수, 형상 | ≤ 1e-9 (문턱) |
| U1 | 길이 단위 1e-9~1e3 m에서의 진동수 | ≤ 1e-9 (문턱) |
| T1 | 끝에 질량, 스프링, 또는 둘 다 있는 축 방향 봉, 두 연결, 모드 셋, 10·20·40분할, 닫힌 꼴 | 차수 2.00~2.01(문턱 1.8~2.2), 마지막 ≤ 1.2e-3(문턱 2e-3) |
| T3 | 끝에 회전 관성이 있는 둥근 관의 첫 비틀림 모드, 벽 2·3·5분할, 닫힌 꼴 | 차수 2.05(문턱 1.7), 마지막 6.8e-3(문턱 3e-2) |
| P | CalculiX 2.21, 같은 메시, CI에서는 돌리지 않음: 강체 연결, 방정식으로 쓴 단면 | 1.2e-7, 2.3e-7 (그 도구의 출력 자릿수, 문턱 1e-6). 진동수는 비교하지 않음: 그 도구의 선형 사면체는 질량을 한 점에서 적분함 |

**거의 비압축성인 재료.** 기준을 놓친 뒤에 잰 값(사후)입니다. 16분할까지 가면 이웃한 메시 사이의 차수가 1.86(힘)과 1.75(분배)로
오릅니다. ν가 0.5에 가까우면 10절점 사면체를 쓰십시오. 그 구에서 ν = 0.49, 변위 성분 13,710개일 때 강성 오차는 선형 사면체가 45 %,
10절점 사면체가 최대 4.3 %입니다.

나누지 않은 사면체 메시에 CalculiX의 예하중 전용 카드를 쓰면 조임량이 다릅니다(1.04e-5 m, 여기서는 1.93e-5 m). 원인을 찾지 못해
기준으로 쓰지 않습니다.

## 한계

- 접촉, 벌어짐, 마찰, 큰 회전은 없습니다. 연결의 회전은 미소 회전입니다.
- 연결은 변위 세 성분을 모두 묶습니다. 스프링은 선형이고 자체 예하중이 없습니다.
- 탄성 접합면, 열변형률, JAX·PyTorch 값과 함께 쓸 수 없습니다.
- 단면의 두 면은 삼각형이 서로 맞고, 평면이고, 절점 번호가 따로여야 합니다.
- simcase 문서는 [`bolts`와 `connections`](../simcase/mechanics_connections3d.md)로 이 모듈을 씁니다. Studio는 쓰지 않습니다.
