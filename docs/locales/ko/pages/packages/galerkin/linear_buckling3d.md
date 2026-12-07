# 구속된 3D 고체의 선형 좌굴

[English](../../../../../packages/galerkin/linear_buckling3d.md)

`galerkin.linear_buckling3d.solve_linear_buckling_3d`는 선형(고유치) 좌굴의 가장 작은 양의 하중
배수와 그 모드 모양을 돌려줍니다. 하중 배수는 구속된 고체가 좌굴하는, 가해진 하중의 배수입니다.

```python
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.linear_buckling3d import solve_linear_buckling_3d

b, L = 0.01, 0.4
mesh = QuadraticMesh3D.from_mesh(box_mesh(b, b, L, 2, 2, 20))
clamp = {(int(n), c): 0.0 for n in mesh.boundary["z0"] for c in range(3)}
result = solve_linear_buckling_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3,
                                  prescribed_displacement=clamp,
                                  traction={"z1": [0.0, 0.0, -1.0/b**2]}, mode_count=2)
result.buckling_load_factor        # 끝 하중 1 N의 배수
```

## 정식화

좌굴 전 상태는 같은 입력에 대한 [`solve_elasticity_3d`](elasticity3d.md)의 정적 해입니다. 입력은
P1 `Mesh3D` 또는 곧은 변 P2 `QuadraticMesh3D`, 영역별 탄성 계수, `prescribed_displacement`,
`body_force_density`, `traction`입니다. 그 응력 `sigma0 = 2 mu eps + lambda tr(eps) I`가 기하 강성을
만듭니다.

    K_sigma[3a + i, 3b + j] = delta_ij int grad N_a . sigma0 grad N_b dV

이 적분은 5점 3차 Keast 규칙으로 정확히 계산합니다. `sigma0`는 P1 사면체에서 상수, P2 사면체에서
선형입니다.

하중 배수는 `K phi = lambda (-K_sigma) phi`의 가장 작은 양의 `lambda`입니다. 고정 성분은 지우고
모드에서 0으로 둡니다. 풀이기는 `K`가 양의 정부호인 `-K_sigma x = mu K x`(`mu = 1/lambda`)를
`scipy.sparse.linalg.eigsh`(ARPACK)로 풉니다. 이어서 이동 역반복 블록 한 단계와 Rayleigh–Ritz 투영을
거쳐, 거의 같은 하중 배수들이 서로 분리된 채로 남게 합니다. 자유 성분이 96개 이하인 계는
밀집 행렬로 풉니다.

- 하중과 0이 아닌 고정 변위는 하중 배수만큼 곱해집니다. 그래서 변위 제어일 때 하중 배수는
  좌굴 전 반력(`result.prebuckling.reaction_force`)을 기준으로 합니다.
- `buckling_mode`는 (모드, 노드, xyz) 모양이고 max |u| = 1로 정규화하며, 부호는 임의입니다.
- `relative_residual`은 `||K phi + lambda K_sigma phi|| / (||K phi|| + lambda ||K_sigma phi||)`입니다.

거부하는 경우:
- 강체 운동이 남는 지지
- 고체를 응력 없이 두는 하중
- 양의 하중 배수가 `mode_count`보다 적은 경우(인장만)
- 양의 정수가 아닌 `mode_count`
- 물리량에 준 문자열(TypeError)
- 두 메시 형식 어느 것도 아닌 메시

풀이기가 쓰는 내부 탄성 함수는 모두 어댑터 하나 `galerkin/_buckling_adapter3d.py`에 모여 있습니다.

## 한계

- 선형 좌굴만 다룹니다. 비선형·후좌굴 응답, 접촉, 따름하중, 열 예응력, 대변형, 비선형 재료는
  범위 밖입니다.
- 반올림 바닥. 가는 부재에서는 `phi^T K phi`가 `||K||`보다 훨씬 작습니다. 하중 배수와 잔차를
  서로 크게 상쇄하는 합으로 계산하므로, 사면체 순서를 바꾸거나 절점 번호를 다시 매기면 아래
  외팔 기둥의 하중 배수가 n = 1, 2, 4에서 각각 최대 6.9e-10, 2.7e-9, 5.8e-9만큼, 판은 ≤ 4.9e-11만큼
  움직입니다. 외팔 기둥의 잔차는 n = 2에서 6.5e-9, n = 4에서 약 3e-8입니다.
- 비용. 가장 고운 기둥 메시(미지수 1.4e5–2.0e5)는 5–19분 걸립니다.

## 검증에 쓴 메시

독립 도구가 같은 이산화를 만들 수 있도록 규칙을 적어 둡니다.

- **공통:**
  - E = 200 GPa, nu = 0.3입니다.
  - 메시는 `box_mesh(lx, ly, lz, nx, ny, nz)`로 만듭니다(Kuhn: (0,0,0)–(1,1,1) 셀 대각을 공유하는
    셀당 사면체 6개).
  - P2는 `QuadraticMesh3D.from_mesh`로 만듭니다. 고유한 변마다 두 끝점의 평균 위치에 중점 노드가
    하나씩 생깁니다.
  - 견인은 일관 절점력입니다. P2 면에서 꼭짓점 형상 함수의 적분은 0이고, 변 중점은 면적/3입니다.
  - 비교 값은 가장 작은 양의 하중 배수 두 개입니다.
- **B1(a) 외팔:**
  - 축 z, b = 0.01, L = 0.4, `box_mesh(b, b, L, n, n, 10n)`, n = 1, 2, 4, 8입니다.
  - 경계 `z0` 노드의 세 성분을 모두 고정합니다.
  - `z1`에 견인 (0, 0, -1/b²) Pa(압축 1 N)를 줍니다.
- **B1(b) 고정–고정:**
  - 메시는 같고 `z0`를 고정합니다.
  - `z1`에서 u_x = u_y = 0, u_z = -1e-6 m입니다. 하중은 `z1`의 반력입니다.
- **B1(c) 핀–핀:**
  - 단면 b × 1.5b, `box_mesh(b, 1.5b, L, n, 1.5n, 10n)`, n = 2, 4, 8입니다.
  - `z0`·`z1` 끝면의 x = b/2 선에서 u_x = u_y = 0이고, `z0`에서는 u_z = 0도 줍니다.
  - `z1`에 견인 (0, 0, -1/(1.5 b²)) Pa를 줍니다.
- **B2 판:**
  - a = 0.1 정사각형, 두께 t = 0.002(b/t = 50) 또는 0.001(b/t = 100)입니다.
  - `box_mesh(a, a, t, n, n, 1)`, n = 4, 8, 16, 32입니다.
  - 네 변의 중앙면 노드(|z - t/2| ≤ 1e-12 a)에서 u_z = 0입니다.
  - 중앙면 노드 (0, a/2)에서 u_x = u_y = 0, (a, a/2)에서 u_y = 0입니다.
  - `x0`에 (1/t, 0, 0) Pa, `x1`에 (-1/t, 0, 0) Pa 견인을 줍니다(압축 N = 1 N/m).

## 검증

사례와 판정 기준은 결과 전에 등록했고, 기준값은 `tests/galerkin/test_linear_buckling3d.py`에
적었습니다.

- **기둥 기준.** Engesser 전단 보정 `P = P_E/(1 + P_E/(kappa G A))`, Cowper
  `kappa = 10(1 + nu)/(12 + 11 nu) = 0.850`입니다. 보정 크기는 (a) 3.9e-4, (b) 6.3e-3,
  (c) 1.6e-3입니다.
- **판 기준.** Bryan `N = 4 pi² D / b²`입니다.
- **차수.** 판정은 P2에 적용합니다. "차수"는 마지막 두 차이의 관측 차수이고, "외삽"은 그 차수를
  씁니다.

| 사례 | 단계별 오차 | 차수 | 외삽 | 판정(가장 고운 ≤ 3e-3, 차수 ≥ 3, 외삽 ≤ 1.5e-3) |
|---|---|---|---|---|
| B1(a), n = 1, 2, 4, 8 | 1.56e-2, 5.48e-3, 2.54e-3, 1.53e-3 | 1.55 | 1.01e-3 | 가장 고운 값·외삽 통과; **차수 미충족** |
| B1(b), n = 1, 2, 4, 8 | 5.89e-2, 1.29e-2, 3.72e-3, 1.43e-3 | 2.00 | 6.7e-4 | 가장 고운 값·외삽 통과; **차수 미충족** |
| B1(c), n = 2, 4, 8 | 6.3e-4, -3.6e-4, -4.5e-4 | 3.40 | -4.6e-4 | 모두 통과 |

- **기둥 차수.** 고정면과 자유 표면이 만나는 곳의 특이 응력이 (a), (b)의 P2 차수를 제한합니다.
  결과 뒤에 내린 진단입니다.
- **판(판정 2).** 외삽 오차는 b/t = 50에서 -1.54e-2, b/t = 100에서 -4.6e-3입니다.
  **b/t = 50의 판정 1e-2는 충족하지 못합니다.** b/t = 100 오차가 더 작다는 조항은 통과합니다.
  - 등록 때 Mindlin 두께 보정을 1.8e-3으로 어림했습니다. 결과 뒤 다시 계산하면
    `pi² k (t/b)² / (6 kappa (1 - nu))` ≈ 4.5e-3입니다.
  - 측정한 편차는 대략 (t/b)²에 비례하고 그보다 약 3.4배 큽니다. 3D 판 효과와 중앙면 선에만 준
    지지가 원인으로 보이며, 결과 뒤의 진단입니다.
- **성질(판정 3, n = 2 외팔):**
  - `K_sigma` 대칭 ≤ 1e-12이고, 잔차는 6.5e-9(≤ 1e-8)입니다.
  - **비례 미충족.** 하중을 2.5배로 했을 때 `lambda × 하중`이 3.2e-9까지만 일정합니다(판정
    1e-12). 위의 반올림 바닥 때문입니다.
  - **최저 쌍이 1e-10까지 같지 않습니다.** 등록 때 메시 대칭이 두 하중 배수를 같게 만든다고
    가정했는데, 그 확인이 불충분했습니다. Kuhn 메시에는 반사 x ↔ y 하나뿐이라, 두 굽힘 모드가
    대칭·반대칭 가족(두 대각선 방향 굽힘)으로 갈라집니다. 축퇴 쌍에는 2차원 표현을 가진 군(90°
    회전, 또는 교환과 함께 x → -x)이 필요한데, Kuhn 메시에는 둘 다 없습니다.

  최저 쌍의 측정 갈라짐:

  | | n = 1 | n = 2 | n = 4 |
  |---|---|---|---|
  | P1 | 5.1e-2 | 8.3e-2 | 7.1e-2 |
  | P2 | 2.7e-3 | 3.7e-4 | 5.3e-5 |

  시험에서는 결과 뒤에 정한 사후 판정이 이를 대신합니다: 두 모드를 모두 찾고, `-K_sigma`에 대해
  1e-6까지 직교하며, P2 갈라짐이 차수 ≥ 2로 줄어듭니다. 측정 차수는 2.9와 2.8입니다.
- **미충족 조항의 시험.** 충족하지 못한 조항은 배치에 넣지 않는 별도 커밋에서 등록 문구 그대로
  단언합니다.
- **기준값 교차 확인(결과 뒤 추가).** 손으로 쓴 기둥·판 기준값이 `refsol.buckling`
  (`shear_model="engesser"`인 `shear_column`, `cowper_shear_correction`, `plate_simply_supported`)과
  ≤ 1e-12로 일치하는지 `tests/galerkin/test_linear_buckling3d_refsol.py`에서 확인합니다. 측정 차이는
  기둥과 Cowper 계수에서 0, 판에서 2.2e-16입니다. 등록한 기준값은 바꾸지 않았습니다.
- **독립 비교(B4).** 같은 이산화로 저장한 scikit-fem 12.0.2 하중 배수
  (`tests/galerkin/reference_values/scikit-fem/buckling3d_*.json`)를
  `tests/galerkin/test_crosscheck_skfem_buckling3d.py`가 읽습니다. 메시는 SHA-256으로 먼저 확인합니다.
  단계별 문턱은 `max(1e-8, 10 ×` 값과 함께 기록한 반올림 바닥`)`이고 P2에만 적용하며, P1은 보고만
  합니다. lambda_1과 lambda_2 상대 차이의 최댓값은 다음과 같습니다.
  - B1(a) P2, n = 1, 2, 4, 8: 1.8e-9, 3.6e-9, 1.6e-8, 2.0e-8. 문턱은 1.1e-8, 3.2e-8, 2.4e-8,
    7.1e-8입니다. n = 8 단계는 slow 작업에서 돕니다(약 6분).
  - B2 P2, n = 4–32: b/t = 50에서 최대 1.4e-10, b/t = 100에서 최대 4.2e-9. 문턱은 1e-8입니다
    (b/t = 100, n = 8에서는 1.04e-8).
  - B1(a) P1(보고만): 최대 4.9e-8(n = 8).
- **시험 시간.** B1 수렴 시험은 slow 작업에서 돕니다. B2, 성질, 사후 쌍 판정, 거부는 기본 실행에
  있고 B2는 약 31 s 걸립니다.
