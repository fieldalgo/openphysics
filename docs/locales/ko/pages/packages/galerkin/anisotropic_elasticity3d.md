# 직교 이방·일반 이방 3D 고체

[English](../../../../../packages/galerkin/anisotropic_elasticity3d.md) | **한국어**

[galerkin 개요](overview.md)

3D 정적 풀이는 영률과 푸아송비 대신 강성 텐서 전체를 받습니다. `solve_elasticity_3d`, `solve_thermoelasticity_3d`,
`ThermoelasticOperator3D`, `solve_thermoelasticity_history_3d`에 `elasticity_tensor` 인자가 있습니다. 나머지 계약
([탄성](elasticity3d.md), [열탄성](thermoelasticity3d.md), [온도 이력](transient_thermoelasticity3d.md))은 그대로입니다.
선형 사면체와 곧은 변의 10절점 사면체, 지지, 하중, 완전 결합면, 탄성 계면, 단면·결합면 합력, 반복 풀이와 AMG
전처리를 모두 씁니다. `elasticity_tensor`를 주지 않으면 결과는 이전과 바이트까지 같습니다.

```python
import numpy as np
from galerkin import box_mesh
from galerkin.anisotropic_material import (orthotropic_elasticity_tensor, rotate_elasticity_tensor,
                                           rotate_expansion_tensor)
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

carbon = orthotropic_elasticity_tensor(youngs_modulus=(140e9, 10e9, 10e9), poisson_ratio=(0.3, 0.3, 0.45),
                                       shear_modulus=(5e9, 5e9, 3.4e9))        # axis 1 is the fibre
c, s = np.cos(np.pi / 6), np.sin(np.pi / 6)
fibre_at_30_degrees = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])              # columns: axes 1, 2, 3
stiffness = rotate_elasticity_tensor(elasticity_tensor=carbon, orientation=fibre_at_30_degrees)
expansion = rotate_expansion_tensor(linear_expansion_coefficient=[0.5e-6, 30e-6, 30e-6, 0, 0, 0],
                                    orientation=fibre_at_30_degrees)
mesh = box_mesh(20e-3, 10e-3, 2e-3, 8, 4, 2)
held = {(int(i), k): 0.0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0) for k in range(3)}
result = solve_thermoelasticity_3d(mesh, elasticity_tensor=stiffness, linear_expansion_coefficient=expansion,
                                   temperature=np.full(mesh.num_nodes, 393.0), stress_free_temperature=293.0,
                                   prescribed_displacement=held)
```

예제에서 재료 축 1은 섬유 방향이고, `fibre_at_30_degrees`의 열이 재료 축 1, 2, 3입니다.

## 규약

- **성분 순서**는 xx, yy, zz, yz, xz, xy입니다. `piezoelectric3d`, `homogenization`과 같으므로 3D
  [단위 셀](homogenization.md)의 텐서를 그대로 넣을 수 있습니다.
- **전단 변형률은 공학 전단**입니다. γ_yz = 2 ε_yz이고 팽창의 넷째 성분은 2 α_yz입니다. 그러면 여섯 성분에서
  σ = C ε입니다. 결과의 `strain`과 `stress`는 지금처럼 (T, 3, 3) 텐서 성분입니다.
- **`orientation`** 은 고유 직교 행렬 R이고, 열이 재료 축 1, 2, 3의 전체 좌표 성분입니다. 두 회전 함수는 재료 축에서
  전체 축으로 갑니다. C_abcd = R_ai R_bj R_ck R_dl C_ijkl, α → R α Rᵀ입니다.
- **`shear_modulus`** 는 (G12, G13, G23)으로 `laminated_plate.OrthotropicPly`와 같은 순서이며 xy, xz, yz 성분으로
  갑니다. **`poisson_ratio`** 는 (ν12, ν13, ν23)이고, ν12 = −ε22/ε11(축 1 인장)이므로 ν12/E1 = ν21/E2입니다.

`elasticity_tensor`(Pa)는 (6, 6) 하나, 모든 영역 이름에 텐서를 주는 사상, 또는 사면체 순서의 (T, 6, 6)입니다. 마지막
꼴은 굽은 벽을 따라가는 섬유 등에 씁니다. 이때 `linear_expansion_coefficient`(1/K)는 스칼라(**등방 팽창**), 여섯 성분,
모든 영역이 그중 같은 꼴인 사상, 또는 (T, 6)입니다. `thermal_strain`(선형 사면체)은 등방 (T,) 또는 (T, 6)입니다.

## 거부

모두 `ValueError`이고 인자, 영역이나 사면체 번호, 값을 알립니다.

- 대칭이 아닌 텐서: |C − Cᵀ|가 최대 성분의 1e-12를 넘는 경우. 메시지에 성분 쌍과 두 값이 나옵니다. 그보다 작은 차이는
  반올림으로 보고 C와 Cᵀ의 평균을 씁니다.
- 양의 정부호가 아닌 텐서(최소 고유값을 알림). 최소 고유값이 가장 큰 성분의 1e-12보다 크지 않으면 거부합니다.
- 어떤 재료도 가질 수 없는 직교 이방 상수: 0 이하의 계수, |ν_ij| ≥ √(E_i/E_j), 또는
  1 − ν12ν21 − ν13ν31 − ν23ν32 − 2ν21ν32ν13 ≤ 0. 쌍마다 허용돼도 마지막 조건을 어길 수 있습니다. 예를 들어 계수가 모두
  같고 ν = (0.6, 0.6, 0.6)인 경우입니다.
- 두 번 준 재료(`elasticity_tensor`와 두 탄성 상수 중 하나)나 빠진 재료, `youngs_modulus`와 함께 준 여섯 성분 팽창
  (`isotropic_elasticity_tensor`를 쓰십시오), 스칼라와 여섯 성분을 섞은 사상.
- 1e-12까지 직교가 아니거나 왼손 좌표계인 `orientation`.
- `CurvedMesh3D`. 이 요소는 등방성 고체만 받습니다.
- `elasticity_tensor`와 함께 준 JAX·PyTorch 값(`TypeError`). 이 경로에는 미분이 없습니다.

## 응력의 뜻

- 응력 성분은 **전체** 좌표축 기준입니다. 섬유 방향 응력은 Rᵀ σ R의 성분입니다.
- 결과에 von Mises 응력은 없습니다. von Mises 응력은 등방 연성 금속의 항복 척도입니다. 이방성 재료에서는 응력 편차의
  크기일 뿐이고 방향별 강도를 모르므로, 항복이나 파손 판단에 쓰면 안 됩니다. 방향별 기준(최대 응력, Tsai–Wu, Hashin)은
  제공하지 않습니다.
- 선형 사면체는 요소마다 응력 하나를, 10절점 사면체는 요소 평균을 줍니다. 적층 자유 변의 층간 응력은 특이하여 메시를
  줄여도 수렴하지 않습니다.

**다루지 않는 것:** 동해석, 좌굴, 접촉, 소성, 점탄성, 위상 최적화, 미분, 온도 의존 텐서, 굽은 10절점 요소, 평면·쉘 모델.
simcase 문서는 축을 가진 직교 이방 재료를 받고([`mechanics.elasticity3d`](../simcase/mechanics_elasticity3d.md)), 일반 텐서는 받지 않습니다.

## 검증

기준은 구현 전에 정했고 한 번 판정했습니다. 기준값은
[`refsol.anisotropic_elasticity`](../galerkin-refsol/anisotropic_elasticity.md)와 `refsol.laminated_plate`이고, 오차는
기준값의 최대 크기에 대한 최대 차이입니다. "삼사정"은 E (140, 20, 10) GPa의 직교 이방 고체를 [1, 2, 3] 둘레로 0.7 rad
돌려 36개 성분이 모두 0이 아닌 재료입니다. "탄소섬유"는 예제의 재료입니다. 시험은
`tests/galerkin/test_anisotropic_elasticity3d.py`, `test_anisotropic_elasticity3d_convergence.py`,
`test_crosscheck_skfem_anisotropic_elasticity3d.py`입니다. A7–A10의 등록 사다리는
`OPENPHYSICS_ANISOTROPIC_FULL=1`로 돌리고(한 스레드 약 27초), 기본 실행은 같은 한계로 짧은 사다리를 씁니다.

| | 경우 | 기준 | 측정 |
|---|---|---|---|
| A0 | `elasticity_tensor`를 주지 않은 풀이: P1과 P2, 가열, 결합면, 탄성 계면, 반복, AMG, 시간 이력, 단면. 같은 기계에서 변경 전후 배열 150개 | 바이트까지 동일 | 바이트까지 동일 |
| A1 | 두 영역의 등방 텐서와 두 탄성 상수 입력 비교, P1과 P2, 가열과 하중 | ≤ 1e-11 | 1.5e-15 |
| A2 | 균일 변형률 여섯, 삼사정, 흔든 메시, P1과 P2 | 변위 ≤ 1e-11, 응력 ≤ 1e-10 | 7.6e-16, 3.2e-15 |
| A2 | 요소마다 다른 텐서: 요소 순서를 섞고 절점 순서를 양쪽 방향으로 바꿈 | 1e-11과 1e-10까지 같은 해. 텐서를 옛 순서로 두면 달라야 함 | 5.3e-15, 1.9e-15. 옛 순서에서는 1 % 넘게 다름 |
| A3 | 회전한 이방성 팽창의 균일 가열 | 자유: 응력은 구속 응력의 1e-10 이하, 변형률 ≤ 1e-10. 구속: σ = −C α ΔT, 1e-11 | ≤ 3.7e-14; 5.2e-16 |
| A4 | 메시, 하중, 지지, 재료를 함께 회전 | ≤ 1e-10 | 2.0e-14 |
| A5 | 탄소섬유의 15°, 30°, 45°, 60° 비축 인장: 탄성 계수와 전단 결합 | ≤ 1e-10 | 1.9e-11(닫힌 값을 11자리로 적음) |
| A6 | 규소 [100], [110], [111]: 130.13, 169.10, 187.85 GPa | ≤ 1e-10 | 8.9e-13 |
| A7 | 삼사정 각기둥의 순수 굽힘(2차 변위) | P2 변위 ≤ 1e-9, 응력 ≤ 1e-8. P1 L2 차수 ≥ 1.8 | 3.0e-15, 3.3e-15; 2.00 |
| A8 | Stroh 지수장, 삼사정, 한 면에 견인력 | P1 L2 ≥ 1.8, H1 ≥ 0.9(12 → 24). P2 L2 ≥ 2.7, H1 ≥ 1.8(6 → 12) | 2.00, 1.00; 2.99, 1.99 |
| A9 | 내압을 받는 원통 직교 이방 관, 요소별 텐서, P1, 벽 두께 방향 8, 16, 32칸 | 단조 감소, 최종 ≤ 1 %, 마지막 차수 ≥ 1.6 | 6.93 %, 2.05 %, 0.58 %; 1.81 |
| A10 | 100 K 식힌 [0/90] 탄소섬유 적층, 40 × 40 × 2 mm, P2: 가운데 절반의 두 곡률 | 1.25757 1/m의 1 % 이내 | +0.17 %, +0.18 % |
| A11 | 가열한 두 이방성 재료와 scikit-fem 12.0.2 약형식, P1과 P2: 변위, 응력, 반력 | ≤ 1e-10 | ≤ 6.5e-15(P1), 1.4e-14(P2) |
| A12 | 미지수 10,000 초과, 삼사정: 반복과 AMG를 인수분해와 비교 | ≤ 1e-9 | 1.3e-13 |
| A13 | A1, A2, A5–A7의 힘과 모멘트 평형. A2, A3, A7의 단면 합력 | ≤ 1e-10; ≤ 1e-9 | 충족 |
| A14 | 결함 다섯 주입: yz와 xy 교환, 텐서 전단을 공학 전단으로 읽음, R 대신 Rᵀ, 전단 계수 순서 오류, 열하중에서 비대각 강성 누락 | 모두 잡힘 | 모두 잡힘 |
| A15 | 위의 거부 항목 | 예외와 메시지 | 충족 |

**반복 풀이.** 강한 이방성은 AMG보다 대각 전처리를 더 느리게 합니다. 한 면을 고정한 정육면체(미지수 13,872개, 상한
2,403회, 한 스레드, 2026-12-23)에서 삼사정과 탄소섬유는 1,898회와 2,039회, AMG는 80회와 82회입니다. E1/E2 = 50, 200,
1,000과 전단 계수 E2/50에서는 대각 반복이 채택되지 않아 인수분해로 풉니다. AMG는 107, 134, 151, 207회로 채택됩니다.
상한의 5분의 3에서 일찍 멈춘 풀이는 모두 상한까지 돌려도 채택되지 않았으므로, 채택될 풀이를 일찍 끊은 경우는
없습니다. 채택된 결과는 28 × 28 × 7 판, 1:1:3 기둥, 10절점 정육면체를 포함해 인수분해와 변위 5.3e-12, 응력 5.0e-11
이내입니다.
