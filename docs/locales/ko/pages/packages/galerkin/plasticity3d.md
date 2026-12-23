# 3D J2(von Mises) 소성

[English](../../../../../packages/galerkin/plasticity3d.md)

`galerkin.plasticity3d.solve_j2_plasticity_3d`는 소변형 탄소성 고체를 하중 계수 경로를 따라 풉니다. 항복을 넘는
부하, 제하, 역하중을 따라가고, 끝에는 잔류 응력과 소성 변형이 남습니다. 리드프레임, 클립, 패드, 볼트 머리, 압입 끼워
맞춤처럼 항복을 넘는 금속 부품에 씁니다.

```python
from galerkin.mesh3d import box_mesh
from galerkin.plasticity3d import solve_j2_plasticity_3d

mesh = box_mesh(1.0, 0.1, 0.1, 20, 2, 2)
clamp = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
result = solve_j2_plasticity_3d(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, yield_stress=250e6,
    isotropic_hardening_modulus=10e9, kinematic_hardening_modulus=5e9,
    prescribed_displacement=clamp, traction={"x1": (0.0, -3e7, 0.0)},
    load_factors=[0.25, 0.5, 0.75, 1.0, 0.5, 0.0])      # 부하 뒤 제하
result.equivalent_plastic_strain     # (T,) 누적 소성 변형률
result.displacement                  # (N, 3) m, 제하 뒤 남은 영구 변형
result.stress                        # (T, 3, 3) Pa, 잔류 응력
```

## 모델

등방 선형 탄성(E, nu), 선형 등방 경화 `H_iso`와 선형(Prager) 운동 경화 `H_kin`을 갖는 von Mises 항복 함수,
결합 흐름 법칙입니다.

    f = |dev(sigma) - alpha| - sqrt(2/3) (sigma_y + H_iso ep)
    d eps_p = dgamma n,   d alpha = (2/3) H_kin dgamma n,   d ep = sqrt(2/3) dgamma,   n = (dev(sigma) - alpha)/|.|

단축 응력에서는 이중 선형 법칙입니다. 기울기 E 뒤 `E H/(E + H)`(`H = H_iso + H_kin`)이고, 항복은
`|sigma - H_kin eps_p| = sigma_y + H_iso ep`입니다. `H_iso = H_kin = 0`(기본값)이면 완전 소성입니다. 각 값은
E, nu처럼 스칼라 또는 영역 이름 매핑입니다.

- **적분.** 적분점마다 후진 Euler radial return을 합니다. 선형 경화라 닫힌 꼴 `dgamma = f_trial / (2G + (2/3)(H_iso + H_kin))`
  입니다. 일관 접선은 `K 1⊗1 + 2G theta P_dev - 2G thetabar n⊗n`, `theta = 1 - 2G dgamma/|xi_trial|`,
  `thetabar = 1/(1 + (H_iso + H_kin)/(3G)) - (1 - theta)`(Simo, Hughes, Computational Inelasticity, 1998, 3.3절)이며 대칭입니다.
- **요소.** `Mesh3D`는 적분점 하나인 선형 사면체, 곧은 변 `QuadraticMesh3D`는 양의 가중치 4점 2차 규칙과 점마다 소성 상태를
  갖는 10절점 사면체입니다.
- **하중.** 지정 변위, 체적력, 표면력을 `solve_elasticity_3d`처럼(벡터 또는 callable) 받고 모두 하중 계수를 곱합니다.
  `load_factors`는 무부하 상태 다음의 경로이며, 줄어들거나 부호가 바뀌어도 됩니다. 하중마다 경로를 따로 주려면
  [하중마다 다른 계수](#하중마다-다른-계수)를 봅니다.
- **Newton 반복.** 하중 계수마다 지정 증분을 접선으로 펼친 뒤 일관 접선과 SciPy 희소 LU로 Newton 반복을 합니다. 수렴은
  자유 잔차 노름이 내력·작용력 노름 중 큰 값의 `relative_tolerance`(1e-10)배 이하, 그 값·첫 잔차·전 변형률의 탄성력
  (단축 제하로 응력이 0이 된 상태처럼 응력 없는 소성 상태의 반올림) 중 가장 큰 값의 16 eps배 이하, 또는 첫 잔차보다
  1e-9배 이상 작고 더는 절반으로 줄지 않을 때입니다. 이 바닥의 탄성력은 그 값과, 증분 시작의 수렴 상태 소성 변형률이 주는
  탄성력 `2G |eps_p|` 중 큰 값으로 제한합니다. 반복점의 탄성력은 변위와 함께 커지므로, 제한이 없으면 한계하중 너머에서
  발산하는 반복점이 자기 바닥을 잔차 위로 올려 수렴으로 받아들여졌습니다(A1). 갱신은 잔차 노름을 줄이는 첫 비율 1, 1/2, ..., 1/256을 쓰고, 실패한
  증분은 8번까지 반으로 나눈 뒤 `PlasticityConvergenceError`가 마지막 수렴 상태를 담아 냅니다.

## 하중마다 다른 계수

`load_cases`로 하중에 이름을 붙이면 `load_factors`에 이름마다 계수열을 하나씩 줍니다. 이 풀이와
[`solve_chaboche_plasticity_3d`](chaboche_plasticity3d.md), [`solve_drucker_prager_3d`](drucker_prager3d.md)에서 똑같이
동작합니다. 다음은 막대를 항복의 1.2배까지 당겨 유지한 뒤 전단을 더합니다.

```python
result = solve_j2_plasticity_3d(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, yield_stress=250e6, isotropic_hardening_modulus=10e9,
    prescribed_displacement=clamp,                                   # 지지만: 0
    load_cases={"pull": {"traction": {"x1": (300e6, 0.0, 0.0)}},
                "shear": {"traction": {"x1": (0.0, 5e6, 0.0)}}},
    load_factors={"pull": [0.8, 0.9, 1, 1, 1], "shear": [0, 0, 0, 0.5, 1]})
result.load_factor                   # (5, 2), 하중마다 한 열
result.load_case_names               # ("pull", "shear")
```

- 하중마다 `traction`, `body_force_density`, `prescribed_displacement` 가운데 하나 이상을 평소 형태로 줍니다. k번째 걸음의
  하중은 하중별 (k번째 계수 × 하중)의 합입니다. 계수열의 길이는 모두 같습니다.
- **첫 걸음은 0에서 출발합니다.** 모든 계수는 걸음 사이를 직선으로 움직이고, 첫 값까지도 0에서 직선으로 갑니다. 첫 하중만으로
  항복한다면 위의 `pull`처럼 여러 걸음으로 나눕니다.
- 바깥의 `prescribed_displacement`에는 지지(0)만 줍니다. 어느 하중이든 처방한 성분은 그 하중의 계수가 0인 동안에도 모든
  걸음에서 고정되며, 값은 하중별 값의 합입니다. 다른 하중이 걸린 뒤에 변위를 제어하려면
  [삼축 시험 예제](../../../../../../examples/galerkin/triaxial_test_3d.py)처럼 첫 하중이 만드는 변위를 첫 하중에 함께 줍니다.
- `traction`과 `body_force_density`는 `load_cases` 안에 줍니다. 모르는 항목, 두 사전에서 다른 이름, 길이가 다른 계수열은
  거부하고 메시지에 적습니다.
- 실패한 증분은 모든 하중을 함께, 같은 직선 위에서 반으로 나눕니다. `PlasticityConvergenceError.load_factor`에는 하중마다
  값이 하나씩 있습니다.
- 소성 구간에서는 하중 순서가 결과를 바꿉니다. 시험에서 0.4 % 축 변형률과 전단을 세 가지 순서로 같은 최종 변형률까지
  주면, 전단 응력이 항복 응력의 0.58, 0.38, 0.04배로 남습니다.
- 재시작은 없습니다. 호출마다 응력이 없는 상태에서 출발하므로 모든 단계를 한 호출에 넣습니다.

## 곡면

`curved_faces={tag: (center, radius)}`는 `QuadraticMesh3D`의 태그된 외곽 면을 구면으로 만듭니다. 그 면의 꼭짓점은
구 위(반경의 1e-8 안)에 있어야 하고, 변 중점은 반경 방향으로 구 위에 옮겨집니다. 그 면에 닿는 요소는 등매개 사상을
씁니다. 네 점마다 10절점 사상의 야코비안, |det J| 가중 요소 평균, 6절점 곡면 사상 위 표면력(Dunavant 6차 규칙),
14점 규칙의 체적력입니다. 요소를 접는 사상은 거부합니다(ValueError: 곡면 쪽 메시를 세분). `result.geometry_nodes`가
쓴 좌표를 줍니다. galerkin 2D P2 해법의 곡선 변 삼각형(`curved_edges`)에 대응하는 3D 판이며 이 모듈 안에 둡니다.
구면만 지원합니다.

```python
result = solve_j2_plasticity_3d(mesh, ..., traction={"inner": lambda p, n: -p0 * n},
                                curved_faces={"inner": ((0, 0, 0), 0.1), "outer": ((0, 0, 0), 0.2)},
                                load_factors=factors)
```

## 반올림에 막힌 잔차

변위는 자기 크기의 1e-16쯤까지만 저장되므로 내력에는 `eps |K| |u|`쯤의 반올림이 실립니다. 가늘고 긴 물체에서는 이것이 허용값보다 큽니다. 10절점
막대는 길이/두께 200부터 잔차가 하중의 1e-10에 닿지 못해, 맞는 답을 거부했습니다. 이제 잔차가 더 줄지 않을 때(줄 탐색의 어느 비율로도 줄지 않거나, 세 걸음
이어서 절반으로 줄지 않을 때) 다음을 모두 만족하면 그 단계를 받아들입니다.

- 자유 잔차 노름이 `|K| |u|`의 노름의 16 eps배 이하여서 반올림으로 설명됨
- 남은 Newton 보정이 최대 변위의 1e-6 이하이고, 그 변형률이 비슷한 요소의 최대 변형률의 1e-4 이하

`stopping_correction_history`에 그런 단계의 두 값을 남기며, 허용값을 만족한 단계는 `()`입니다. 첫 값은 변위 오차의 추정입니다.
[Chaboche](chaboche_plasticity3d.md), [Drucker–Prager](drucker_prager3d.md), [유한 변형](finite_strain_plasticity3d.md),
[초탄성](hyperelasticity3d.md) 풀이도 같은 규칙을 씁니다.

OpenBLAS 핵 셋에서 미터와 밀리미터로, 내력을 80비트로 따로 셈한 Newton 반복과 비교했습니다.

| 등록한 기준 | 결과 |
|---|---|
| 두께의 200–1000배인 강철 외팔보를 자중과 처짐 0.1 L에서 푼다 | 충족: 432개 모두 |
| 이 규칙으로 받아들인 답이 1e-5 안에서 맞다 | 충족: 붕괴 하중 가까이에서 최대 1.5e-6. Ogden과 유한 변형의 답은 따로 견줄 기준이 없었다 |
| 1e-12보다 큰 실제 오차가 추정의 10배 이하다 | **registered, not met**: 1.5e-12–1.6e-11 틀린 답 8개의 추정이 그보다 작았다 |
| 완전 소성 막대의 붕괴 하중과 기둥의 좌굴 하중 앞뒤 | 충족: 받아들인 단계는 모두 평형이고, 메시의 붕괴 하중을 넘으면 받아들이지 않았다 |
| 하중의 1e-6만큼 난수를 더한 내력을 거부한다 | 가는 막대에서 **registered, not met**: 두께의 20배에서는 거부했고, 300배와 1000배에서는 반올림이 그 난수보다 커서 받아들였으며 오차는 4e-8 이하였다 |
| 기존 시험의 풀이 577개 | 충족: 비트까지 같다 |

두께의 3000배에서는 단위와 프로세서에 따라 일부 하중은 풀리고 일부는 거부됩니다.

## 결과

`J2Plasticity3DResult`(`.units`가 각 단위를 줍니다):

| 필드 | 모양 | 단위 |
|---|---|---|
| `displacement` | (N, 3) | m |
| `strain`, `stress`, `plastic_strain`, `back_stress` | (T, 3, 3) | 1, Pa, 1, Pa |
| `equivalent_plastic_strain`, `von_mises_stress` | (T,) | 1, Pa |
| `applied_force`, `reaction_force`, `residual_force` | (N, 3) | N |
| `load_factor`, `displacement_history`, `equivalent_plastic_strain_history`, `reaction_force_history` | (K,), (K, N, 3), (K, T), (K, N, 3) | 1, m, 1, N |
| `residual_history` | 튜플 K개 | N |
| `load_case_names` | `()` 또는 이름 C개 | — |

요소 값은 선형 사면체에서 상수, 10절점 사면체에서 네 점의 평균입니다(`von_mises_stress`는 평균 응력의 값).
`applied_force`는 하중 계수 1의 하중, `reaction_force`는 지정 성분의 지지력(그 성분의 내력 빼기 하중 계수 곱하기
`applied_force`)입니다. 이력에는 나눈 증분도 들어갑니다. 하중 이름이 C개이면
`load_factor`는 (K, C), `applied_force`는 계수 1에서의 하중별 (C, N, 3)입니다.

## 검증

Q1–Q6 기준은 해법을 쓰기 전에 등록했습니다(E = 200 GPa, nu = 0.3, sigma_y = 250 MPa; 적힌 곳은 경화 H_iso = 10 GPa,
H_kin = 5 GPa). 시험: `tests/galerkin/test_plasticity3d.py`, `tests/galerkin/test_crosscheck_skfem_plasticity3d.py`.

| | 검사 | 기준 | 측정 | |
|---|---|---|---|---|
| Q1 | 단축 응력(변위 제어, 0 → 4 eps_y → 0 → −4 eps_y → 0), 순수 전단(0 → 4 gamma_y → 0 → −4 gamma_y), 균일 압축; P1·P2, 경화 있음·없음, 스칼라 return mapping과 비교 | 변위, 응력, 소성 변형률, 배응력, 반력 ≤ 1e-10 | ≤ 4.7e-15; 압축은 소성 변형률 정확히 0 | 충족 |
| Q2 | Hill의 내압 두꺼운 구, a = 0.1 m, b = 0.2 m, 완전 소성, 소성 반경 1.2a와 1.5a의 압력; 안·바깥 면 평균 반경 변위 | n = 16에서 P1 ≤ 1e-2, P2 ≤ 2e-3; n = 4, 8, 16으로 감소 | n = 16에서 P1 1.2e-2–3.0e-2, P2 5.1e-3–6.0e-3; 높은 압력의 u(a)는 n = 4, 8, 16에서 P1 0.19, 0.083, 0.030, P2 0.070, 0.020, 0.0055(모든 오차가 감소) | **등록 기준 미충족**(n = 16 한계); 감소: 충족 |
| Q3a | 알고리즘 접선 대 응력 중앙 차분, 탄성 10·소성 10 상태, 경화 있음·없음 | ≤ 1e-6 | ≤ 3.7e-8 | 충족 |
| Q3b | 구(n = 4) 부분 소성 상태에서 조립 접선 대 중앙 차분 | ≤ 1e-6; 대칭 ≤ 1e-12 | ≤ 5.6e-9; ≤ 1.3e-16 | 충족 |
| Q3c | 구 n = 8 Newton: e_k ≤ 1e-3, e_(k+1) ≥ 1e-10인 쌍 | 90 % 이상이 ln비 ≥ 1.8, 쌍 10개 이상 | 모든 쌍 ≥ 1.88이나 쌍이 5개(P1), 6개(P2) | **등록 기준 미충족**(개수) |
| Q4a | 균일 단축, 4 eps_y까지 1단계 대 64단계 | ≤ 1e-12 | ≤ 1.8e-15 | 충족 |
| Q4b | 구 P1 n = 8, p0까지 10단계 대 80단계 | u(a) ≤ 1e-3 | 6.5e-4 | 충족 |
| Q5 | 경화 있는 구 n = 8, p0까지 부하 뒤 제하, 저장한 scikit-fem 12.0.2 값과 비교(같은 메시·P2 규칙) | 변위, 소성 변형률, 반력 ≤ 1e-8 | P1 ≤ 3.1e-15, P2 ≤ 1.0e-14 | 충족 |

Q2: 처음 제안의 두꺼운 원통 대신 구를 썼습니다. 압축성 von Mises 재료에서 내압 두꺼운 원통(평면 변형)은 닫힌 꼴이
없고, 두꺼운 구는 Poisson 비와 무관하게 닫힌 꼴이 있습니다(Hill, The Mathematical Theory of Plasticity, 1950). 소성
영역에서 `sigma_theta - sigma_r = sigma_y`, `p = 2 sigma_y ln(c/a) + (2 sigma_y/3)(1 - c^3/b^3)`, 소성 반경 c 바깥은
Lamé 해이고, 안쪽 변위는 소성 흐름이 체적을 바꾸지 않으므로 탄성 체적 변화에서 나옵니다. 사후 진단(기준 아님): 같은 메시를 탄성 범위(p = 0.5 p_y, Lamé)에서
풀면 n = 16에서 0.88 %(P1), 0.53 %(P2)이며, 면 근사 메시의 안쪽 면 넓이(n = 16에서 0.33 % 작음)와 함께 2차로 줄어듭니다.
소성에서 P2 오차는 이 기하 오차이고, P1은 체적 불변 소성 흐름에서 선형 사면체가 잠기는 만큼 비슷한 크기를 더합니다.
항복한 요소 중심의 최대 반경은 0.148 m(c = 0.15 m)까지 갑니다. 등록 한계는 면 근사를 감안하지 않았고 그대로 둡니다.
P2 n = 16 행(미지수 55,539개, 하중 계수 20개)은 한 기계에서 89분 걸렸고, 등록 행은 `OPENPHYSICS_PLASTICITY3D_GATES=1`일
때만 돕니다.

Q3c: 구간 안의 쌍은 모두 2차입니다(1.88–2.53). Newton이 대개 한 번에 1e-3 위에서 1e-10 아래로 넘어가 등록 구간에는
쌍이 5개, 6개뿐입니다. n = 4에서 비 조건을 시험합니다.

곡면(후속 기준 C1–C5, 곡면 기하 전에 등록; 시험 `tests/galerkin/test_plasticity3d_curved.py`,
`tests/galerkin/test_crosscheck_skfem_plasticity3d_curved.py`):

| | 검사 | 기준 | 측정 | |
|---|---|---|---|---|
| C1 | 탄성 범위 두꺼운 구(p = 0.5 p_y, Lamé), 곡선 P2, n = 8→16의 u(a), u(b) 차수 | ≥ 2.8 | 2.81, 2.94(곧은 변 P2: 1.90, 2.12) | 충족 |
| C2 | 곡선 P2에서 Q2 경로, n = 16 | 네 오차 ≤ 2e-3 | 5.0e-4–8.6e-4(곧은 변 P2 Q2: 5.1e-3–6.0e-3); n = 4, 8: 최대 3.3e-2, 5.5e-3 | 충족 |
| C3 | 곧은 변 결과 불변 | ≤ 1e-14 | 구 n = 8 P1·P2: 변경 전 해법과 같음(0) | 충족 |
| C4 | 곡선 P2의 Q5 사례, 저장한 scikit-fem 12.0.2 값(MeshTet2, 같은 규칙으로 옮긴 중점)과 비교 | ≤ 1e-8 | 변위 2.2e-14, 소성 변형률 2.0e-14, 반력 3.4e-15 | 충족 |
| C5 | 곡선 P2 조립 접선 대 중앙 차분; 접히는 사상 | ≤ 1e-6, 대칭 ≤ 1e-12; 거부 | 5.4e-9, 7.1e-17; 한 층 1/8 구는 거부 | 충족 |

C4의 소성 변형률은 네 점의 동일 가중 평균(scikit-fem이 저장한 양)입니다. 해법의 |det J| 가중 요소 평균은 이
곡선 요소에서 그것과 0.6 % 다릅니다.

Newton 반복점의 수락(후속 기준 A1–A5, 한계하중 너머 걸음이 발산 상태로 수락된 뒤, 변경 전에 등록; 시험
`tests/galerkin/test_plasticity3d.py`):

| | 검사 | 기준 | 측정 | |
|---|---|---|---|---|
| A1 | 완전 소성, 롤러, 표면력 1.2 sigma_y(단축, 한계 계수 5/6), 계수 0.5, 1: 절점 129·사면체 384개 봉과 `box_mesh` 1칸, 8 x 2 x 2칸 블록 | [0.5, 5/6)의 계수에서 `PlasticityConvergenceError`; 수락된 상태는 모두 5/6 아래이고 탄성이며 변위가 단축 해와 1e-10 이내 | 각 메시에서 0.83303에서 냄; 수락된 상태는 모두 ≤ 7.5e-15. 변경 전에는 계수 1이 max\|u\| 6.4e8 m(봉), 1.9e11 m(1칸)로 수락됨 | 충족 |
| A1c | 고정한 1칸 블록에 1.2 sigma_y | 1 아래에서 냄 | 변경 전후 모두 0.875에서 냄(결함이 생기지 않는 사례) | 충족 |
| A2 | 기존 결과 | 기존 시험·저장한 scikit-fem 값 불변; 결과 배열 비트 동일 | 기존 시험 모두 그대로 통과; 소성 시험의 풀이 결과 55개 SHA-256이 한계 너머 사례를 빼고 변경 전후 같음 | 충족 |
| A3 | 경화 블록을 1.5 sigma_y까지 부하 뒤 힘 0까지 제하(응력 없는 소성 상태) | 반올림 조건으로 수락; 돌려준 상태의 잔차를 정확한 유리수 산술로 계산해 그 바닥 이하 | 부동소수 잔차 3.4e-7 N, 정확 3.3e-7 N, 바닥 5.2e-6 N(0.065). 변경 전 1.2 sigma_y에서 수락된 반복점: 정확 잔차 2135 N(하중의 0.19), 그 점의 새 바닥 1.2e-10 N | 충족 |
| A4 | 바꾼 규칙 다섯(제한 없음, 소성 항 없는 제한, 반복점 소성 변형률로 만든 제한, 반올림 조건 없음, 탄성력 없는 바닥)을 시험이 잡음 | 모두 잡음 | 넷을 잡음; **소성 항 없는 제한은 못 잡음**: 등록 경로(0 → 2 → 0 → 1 eps_y)에서 잔차가 그 작은 바닥의 0.19 | **등록 기준 미충족**(다섯 중 하나) |
| A5 | OpenBLAS Haswell, SkylakeX 커널, 한 스레드와 기본 스레드 | 각각에서 A1–A3 성립 | 성립 | 충족 |

하중마다 다른 계수, 세 풀이 모두(코드 전에 등록한 기준, 시험은 `tests/galerkin/test_plastic_load_cases3d.py`, J2는
E = 200 GPa, nu = 0.3, sigma_y = 250 MPa, 다른 모델은 각 문서의 상수):

| | 확인 | 기준 | 측정 | |
|---|---|---|---|---|
| B1 | 변경 전후의 단일 계수 호출, 세 풀이와 대변형: 모든 결과 배열의 SHA-256, 반으로 나눈 증분과 실패한 경로 포함 | 동일 | 동일 | 충족 |
| B2 | 하중 하나를 `load_cases`로 준 결과와 단일 계수 호출 | 비트까지 동일 | 비트까지 동일 | 충족 |
| S1 | J2: 항복 축 변형률을 유지하고 전단, P1과 P2, 10~80걸음, 닫힌 해(Prandtl–Reuss) | 응력과 축 소성 변형률 ≤ 1e-9; 전단 변형률과 p: 차수 0.9~1.15, 80걸음에서 ≤ 1e-2 | 1.6e-14; 차수 1.01, 1.02, 오차 6.8e-3, 8.4e-3 | 충족 |
| S2 | Drucker–Prager: 1, 3 MPa 구속의 삼축 압축과 신장, Mohr–Coulomb와 비교 | ≤ 1e-9 | 9.3e-15 | 충족 |
| S3 | 같은 시험에서 축 하중을 강도 너머로 올림 | 구속을 유지한 채 강도 아래 1 % 안에서 멈춤 | 구속 계수 1, 축 0.99963 | 충족 |
| S4 | 변형률 성분마다 하중 하나를 쓴 변형률 경로, Chaboche와 Drucker–Prager, 텐서 방정식을 일반 근 찾기로 푼 값과 비교 | ≤ 1e-9 | 2.1e-13 | 충족 |
| O1 | J2: 같은 최종 변형률에 이르는 세 가지 하중 순서, 근 찾기와 비교 | ≤ 1e-9; 전단 응력 차이 > 0.5 sigma_y | 4.1e-15; 0.54 | 충족 |
| O2 | 탄성 구간의 순서, 계수가 같은 두 하중과 합친 하나, 이름의 순서 | ≤ 1e-10 | 4.8e-16 | 충족 |
| H1 | 반으로 나눈 증분: 모든 계수가 한 직선 위, 기록된 계수로 다시 계산 | 1e-14; 비트까지 동일 | 성립 | 충족 |
| C1 | 계수를 내리는 대신 반대 하중으로 제하한 소성체 | ≤ 1e-9 | 0 | 충족 |
| G1 | 안팎에 3 MPa를 준 뒤 내압을 올려 소성 반경 1.2a, 1.5a까지 간 Drucker–Prager 구, 곡면 P2, n = 4, 6, 8, 닫힌 해 | n = 8에서 ≤ 2e-2; 감소; 차수 ≥ 1 | 최대 3.9e-2, 1.4e-2, 7.4e-3; 차수 ≥ 2.4 | 충족 |
| G2 | 내압과 외압의 위상이 다른 Chaboche 구, 1.25바퀴 40걸음, 1차원 해와 비교 | 위와 같음 | 최대 4.7e-2, 1.6e-2, 7.1e-3; 차수 ≥ 2.2 | 충족 |
| T1 | n = 4인 G2의 모든 소성 걸음에서 마지막 잔차 쌍 e_(k+1)/e_k² | ≤ 20 | ≤ 5.3 | 충족 |

G1과 G2의 n = 8 행은 `OPENPHYSICS_PLASTIC_MODELS_GATES=1`일 때만 돕니다.

## 한계

- **아무것도 잡지 않는 부분은 풀기 전에 거부합니다.** 따로 떨어진 부분과, 나머지와 선이나 점으로만 만나는 부분은 모두 지지로
  잡혀 있어야 합니다. `ValueError`가 자유로운 움직임의 수를 알려 줍니다. 규칙은 [선형 풀이](elasticity3d.md)와 같습니다. 이전 릴리스는 모서리에 매달린 부분을 하중이 돌리지 않으면 받아들였고, 그 회전은 절점 번호에 따라 달라졌습니다.
- `load_cases`는 방향과 분포가 고정된 하중에 계수를 따로 주는 기능입니다. 물체는 응력이 없는 상태에서 출발하고 재시작은
  없습니다. 응력장을 입력으로 줄 수 없습니다.

- 소변형만 다룹니다. 큰 회전은 없습니다(큰 탄성 변형은 `galerkin.hyperelasticity3d`). 선형 경화만 있고 속도 의존,
  온도, 손상, 접촉은 없습니다.
- 소성 흐름(체적 불변)이 지배하면 선형 사면체가 잠깁니다. 10절점 사면체를 쓰십시오. 곡면을 곧은 변 메시로 나누면
  기하 오차도 생깁니다(Q2). 구면은 `curved_faces`로 곡면화합니다(C1, C2). 다른 곡면(원통, 스플라인)은 없습니다.
- Newton 갱신마다 희소 LU를 한 번 합니다. JAX와 PyTorch 값은 거부합니다(TypeError).
- 완전 소성체의 한계하중 너머에는 평형이 없습니다. 풀이는 마지막 수렴 계수를 담아 `PlasticityConvergenceError`를 내며,
  그 계수는 한계가 아니라 마지막으로 반으로 나눈 증분만큼 아래입니다. 반올림 조건의 바닥은 응력 반올림의 상한이지
  추정이 아닙니다. 그보다 훨씬 작은 잔차(A3: 0.065배)가 수락되며, 제한의 소성 항은 어떤 시험도 가르지 못하는 여유입니다(A4).
