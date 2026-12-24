# 3D 초탄성 대변형(압축성 Neo-Hookean, Mooney–Rivlin, Ogden)

[English](../../../../../packages/galerkin/hyperelasticity3d.md)

처음이라면 따라 하기 예제부터 보세요: [첫 대변형 해석: 크게 휘는 무른 띠](hyperelasticity3d_tutorial.md).

`galerkin.hyperelasticity3d.solve_neo_hookean_3d`는 [선형 탄성](elasticity3d.md)으로 다루기에는 변형이 큰 고체의
정적 평형을 풉니다. 고무, 실리콘 포팅, 가스킷, 유연 기판이 그런 예입니다. galerkin의 첫 기하 비선형 재료입니다.
`solve_hyperelastic_3d`는 같은 인자에 선택 인자 `model`을 더 받습니다. 압축성
[Mooney–Rivlin이나 Ogden](#mooneyrivlin과-ogden-모델), 또는
[St. Venant–Kirchhoff](#st-venantkirchhoff-모델과-절점-하중)를 고를 수 있고, 기본값은 이 Neo-Hookean 법칙입니다.

```python
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.hyperelasticity3d import solve_neo_hookean_3d

mesh = QuadraticMesh3D(box_mesh(1.0, 0.2, 0.2, 10, 2, 2))        # P1이면 Mesh3D 그대로
clamp = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
result = solve_neo_hookean_3d(mesh, youngs_modulus=1.0e6, poisson_ratio=0.3,
                              prescribed_displacement=clamp,
                              traction={"x1": (0.0, 0.0, -4.0e3)}, load_steps=5)
result.displacement            # (N, 3) m; 가장 큰 성분 0.369 m(끝단, 아래쪽)
result.cauchy_stress           # (T, 3, 3) Pa
result.strain_energy           # 26.60 J
```

## 정식화

전체 Lagrange 정식화입니다. 위치, 기울기, 부피, 하중, 응력을 모두 기준(변형 전) 메시에서 잽니다.
`F = I + grad_X u`, `C = F^T F`, `J = det F`일 때 기준 부피당 변형 에너지는

    W(F) = mu/2 (tr C - 3) - mu ln J + lambda/2 (ln J)^2

이고, `mu = E / (2 (1 + nu))`, `lambda = E nu / ((1 + nu)(1 - 2 nu))`는 선형 해법과 같은 Lamé 상수입니다.
그래서 작은 변형에서는 `solve_elasticity_3d`와 같은 재료가 됩니다. 이로부터

    P     = mu (F - F^-T) + lambda ln J F^-T                       제1 Piola-Kirchhoff
    S     = F^-1 P = mu (I - C^-1) + lambda ln J C^-1             제2 Piola-Kirchhoff
    sigma = P F^T / J = (mu/J)(F F^T - I) + (lambda ln J / J) I    Cauchy
    A_iJkL = dP_iJ/dF_kL = mu d_ik d_JL + (mu - lambda ln J) F^-1_Li F^-1_Jk + lambda F^-1_Ji F^-1_Lk

입니다. 접선은 주대칭이라 조립한 강성도 대칭입니다.

- **요소.** `Mesh3D`는 적분점 하나인 선형 사면체입니다(피적분 함수가 상수). 곧은 변 `QuadraticMesh3D`는 선형 2차
  해법과 같은 양의 가중치 4점 2차 규칙을 쓰는 10절점 사면체입니다. 2 = 2(p - 1)차라 최적 차수가 유지되지만,
  비선형 피적분 함수를 정확히 적분하지는 않습니다. 곡선 P2 메시는 받지 않습니다.
- **재료.** `youngs_modulus`와 `poisson_ratio`는 `solve_elasticity_3d`처럼 스칼라 또는 영역 이름 매핑이며,
  Poisson 비는 (-1, 0.5) 안이어야 합니다.
- **하중은 사하중입니다.** `body_force_density`(기준 부피 m^3당 N)는 벡터 또는 callable `field(points (Q, 3)) -> (Q, 3)`
  이며, 14점 5차 규칙 `galerkin.buckling3d.RULE14`로 적분합니다. `traction`은 외곽 면 태그를 공칭 표면력(기준 면적 m^2당 N)에
  대응시킵니다. 값은 `solve_elasticity_3d`처럼 벡터 또는 기준 면 위 callable `field(points, outward_normals)`입니다. 둘 다
  물체를 따라 돌지 않으므로 변형하는 면을 따라가는 압력은 표현하지 않습니다.
- **하중 계수.** 모든 하중과 지정 변위에 1까지 커지는 하중 계수를 곱합니다. `load_steps=n`은 같은 간격 n단계,
  수열은 하중 계수 자체(증가, 마지막 1)입니다.
- **지지.** `prescribed_displacement={(node, component): m}`는 하중 계수 1의 값입니다. 연결된 부분마다 강체 모드
  여섯 개가 모두 구속되어야 합니다(선형 해법과 같은 검사).

코드는 이 식들을 `H = F - I`로 셈하며, `F - F^-T = H + H^T F^-T`와 `ln J = log1p(J - 1)`을 씁니다. 위의 식은 크기가 1인 수끼리
빼므로 변형률이 1e-9쯤이면 자릿수의 절반만 남습니다. 그래서 전에는 1 m 강철 외팔보의 자중도 수렴하지 않는다며 거부했습니다. `|H|`가 1e-14에서
1일 때 50자리 계산과 견주면 응력과 에너지는 1e-14, 접선은 가장 큰 성분의 2e-14 안에서 맞습니다. 강철 자중과 그 1e-12배까지, 1 m 막대의
끝 변위 1e-15 m까지 수렴하고, `solve_elasticity_3d`와 1e-9 또는 가장 큰 `|H|`의 열 배 안에서 같습니다. 미터와 밀리미터 모두 그렇습니다.

## Mooney–Rivlin과 Ogden 모델

```python
from galerkin.hyperelasticity3d import MooneyRivlin, Ogden, solve_hyperelastic_3d

result = solve_hyperelastic_3d(mesh, youngs_modulus=1.0e6, poisson_ratio=0.3,
                               prescribed_displacement=clamp, traction={"x1": (0.0, 0.0, -4.0e3)},
                               load_steps=5, model=MooneyRivlin(c01_fraction=0.5))
# 위 외팔보: 가장 큰 변위 0.3698 m, 에너지 26.685 J;
# Ogden(((1.0, 1.3), (0.0019, 5.0), (-0.0159, -2.0))): 0.3697 m, 26.674 J
```

`model=None`(기본값)과 `model=NeoHookean()`은 `solve_neo_hookean_3d`의 Neo-Hookean 코드를 그대로 실행하며,
결과는 모델을 더하기 전과 비트 단위로 같습니다. `youngs_modulus`와 `poisson_ratio`의 뜻은 모든 모델에서 같습니다.
mu와 lambda는 선형 해법의 Lamé 상수이고, 모든 모델은 `F = I`에서 그 선형 재료로 선형화됩니다. 모델 하나가
메시 전체에 적용됩니다. 결과는 모델과 관계없이 `NeoHookean3DResult`입니다. `I1 = tr C`, `I2 = (I1^2 - tr C^2)/2`일 때

- **`MooneyRivlin(c01_fraction=r)`**, `0 <= r <= 1`: `C10 = (1 - r) mu/2`, `C01 = r mu/2`,
  `lambda' = lambda - 4 C01`,

      W = C10 (I1 - 3) + C01 (I2 - 3) - 2 (C10 + 2 C01) ln J + lambda'/2 (ln J)^2.

  `F = I`에서 응력이 없고, `mu = 2 (C10 + C01)`이며, `lambda'`의 `-4 C01`이 선형 lambda를 되돌립니다.
  `(2 C10, lambda')`를 넣은 Neo-Hookean 식에 I2 부분의 `C01`배를 더해 계산하므로 `r = 0`은 Neo-Hookean과
  비트 단위로 같습니다. `C01 > 0`에서 `lambda'`가 음수이면(J → 0에서 W가 아래로 유계가 아님) 거부합니다:
  `nu >= r / (1 + 2 r)`(r = 0.5이면 0.25). 맞춘 `C10`, `C01`과 체적 탄성계수 K가 있으면 `mu = 2 (C10 + C01)`,
  `r = C01 / (C10 + C01)`이고, E와 nu는 mu와 K에서 구합니다. `c01_fraction`은 키워드로만 줍니다.
- **`Ogden(terms)`**, 쌍 `(m_p, a_p)` 1–6개, `a_p != 0`, `m_p a_p > 0`. `m_p`는 상대 가중치이며
  `sum mu_p a_p / 2 = mu`가 되도록 비례 조정합니다: `mu_p = 2 m_p mu / sum(m_q a_q)`. `M = sum mu_p`,
  `lambda_i`를 주 늘임비라 하면

      W = sum_p mu_p / a_p (lambda_1^a_p + lambda_2^a_p + lambda_3^a_p - 3) - M ln J + lambda/2 (ln J)^2.

  `-M ln J` 항을 쓰는 압축성 확장이며, 등적 부분을 분리한 형식이 아닙니다. 항 하나 `(1, 2)`는 반올림 범위에서
  Neo-Hookean입니다. 응력은 `P = F S_iso + (lambda ln J - M) F^-T`, `S_iso = 2 g'(C)`,
  `g(c) = sum mu_p/a_p (c^(a_p/2) - 1)`이며 C의 대칭 고유분해로 계산합니다. 접선은 고유값 사이 `g'`의 차분몫을
  `c_b^(k-1) expm1(k L) / expm1(L)`(`L = ln c_a - ln c_b`, `k = a_p/2 - 1`, `L = 0`이면 `k c_b^(k-1)`)로 계산하므로,
  같거나 거의 같은 늘임비(하중이 없는 상태 포함)에도 섭동이 필요 없습니다.

재료 함수 `neo_hookean_stress`, `mooney_rivlin_stress`, `ogden_stress`는 주어진 F, mu, lambda에서 W, P와 선택적으로
`A = dP/dF`를 돌려줍니다. 거부: [0, 1] 밖이거나 유한하지 않은 `c01_fraction`, 위 규칙을 벗어난 Ogden 항(ValueError);
문자열, 위치 인자로 준 `c01_fraction`, 다른 형의 `model`(TypeError).

## St. Venant–Kirchhoff 모델과 절점 하중

```python
from galerkin.hyperelasticity3d import StVenantKirchhoff, solve_hyperelastic_3d
result = solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=nu, prescribed_displacement=clamp,
                               model=StVenantKirchhoff(), force={tip_node: (0.0, -10.0, 0.0)})
```

- **`StVenantKirchhoff()`**: `W = lambda/2 (tr E)^2 + mu E:E`, `S = lambda tr(E) I + 2 mu E`, `P = F S`이며, 일관
  접선은 `A_iJkL = delta_ik S_JL + lambda F_iJ F_kL + mu (F_iL F_kJ + (F F^T)_ik delta_JL)`입니다. Green–Lagrange
  변형률은 변위 기울기 `H = F - I`로 `E = (H + H^T + H^T H)/2`처럼 만들고, `(F^T F - I)/2`로는 만들지 않습니다. 그래서
  F의 반올림보다 훨씬 작은 변형률(1e-10 이하 변형률의 강한 고체)도 자릿수를 잃지 않습니다. 이 법칙은
  모든 변형률에서 S와 E에 대해 선형 재료이므로, 큰 회전과 중간 정도 변형률을 위한 것입니다. 강한 압축에서는 안정성을 잃습니다(일축 응력이 늘임비
  1/sqrt(3) 근처에서 최대가 됩니다).
- **`force={node: (f_x, f_y, f_z)}`**: 격자의 어느 절점(꼭짓점, 그리고 `QuadraticMesh3D`의 변 중점)에나 거는 절점력(N)으로,
  다른 하중처럼 하중 계수를 곱하는 사하중입니다. 예를 들어 다른 이산화의 일관 절점 하중을 줄 수 있습니다. 10절점
  사면체에서 균일 견인력의 일관 하중은 모서리에서 0이고 각 변 중점에서 면적의 1/3이므로, 꼭짓점에만 준 하중은 점하중의
  모음입니다. 3D 유체–구조 연성([정상 3D FSI](fsi3d.md))이 유체의 경계면 힘을 이 방식으로, 같은 자리의 절점에 넘깁니다.

검증(모델을 쓰기 전 2026-12-23에 등록; `tests/galerkin/test_hyperelastic_svk3d.py`, 약 1 s):

| 검사 | 등록 기준 | 측정값 | 판정 |
|---|---|---|---|
| U1, 롤러 위 단위 정육면체의 균일 일축 늘임 1.2, 옆은 자유, P2 `box_mesh(1, 1, 1, 2, 2, 2)`; 옆 늘임비는 S22 = 0의 스칼라 근 | 끝 반력이 a S11의 1e-10 안 | 1.1e-15 | 충족 |
| U2, 크기 0.2의 무작위 H 네 개에서 접선과 P의 중심 차분 | 상대 1e-6 이하 | 3.3e-11 | 충족 |
| U3, 변형률 1e-6의 외팔보 `box_mesh(1, 0.5, 0.5, 4, 2, 2)`(P2)와 `solve_elasticity_3d` | 변위가 상대 1e-3 안 | 2.3e-5 | 충족 |
| U-small, U1의 늘임을 변형률 1e-10으로 | 수렴; 반력이 선형 E ε의 1e-6 안 | 8.3e-8 | 충족 |
| U4, 균일 견인력의 일관 하중과 같은 꼭짓점 힘(선형 사면체) | 변위가 상대 1e-12 안 | 0(같은 수) | 충족 |
| U5, 면 중점의 절점력을 균일 견인력의 일관 하중과 같게(10절점 사면체) | 변위가 상대 1e-12 안 | 0(같은 수) | 충족 |

결함 주입(각각 한 번, 패치해서 실행): Green–Lagrange 대신 선형 변형률 `(H + H^T)/2`는 U1이 잡습니다(9.1 % 차이).
lambda와 mu를 바꾸면 U1(38 %), U3(27 %), U-small(38 %)이 잡습니다. 변형률을 `(F^T F - I)/2`로 만들면(등록된 결함은
아님) 이 격자에서는 U-small을 여전히 통과합니다(8.3e-8). 좌표가 정확한 이진 분수이기 때문입니다.

## Newton 반복

각 단계는 이전 수렴 상태에서 출발합니다. 지정 변위 증분은 접선으로 펼칩니다: `K_ff du_f = -(R_f + K_fd du_d)`.
그 뒤 정확 접선과 SciPy 희소 LU로 Newton 반복을 합니다. 자유 잔차 노름이 다음 중 하나를 만족하면 수렴입니다.

- 내력과 작용력 노름 중 큰 값의 `relative_tolerance`(기본 `1e-10`)배 이하
- 그 척도와 단계 첫 잔차 중 큰 값의 16 eps배 이하
- 단계 첫 잔차보다 1e-9배 이상 작고 더는 절반으로 줄지 않음(반올림 평탄)
- 변위의 반올림에 막혔고 남은 Newton 보정이 작음([규칙](plasticity3d.md#반올림에-막힌-잔차))

각 갱신은 비율 1, 1/2, ..., 1/256을 차례로 시도해, 모든 적분점에서 `J > 0`이고 자유 잔차 노름이 비율의
1e-4배 이상 줄어드는 첫 비율을 받아들입니다. 끝낼 수 없거나 `iteration_limit`(25)번 갱신 안에 수렴하지 않는 단계는
반으로 나누며, 연속 8번까지 나눕니다. 그래도 안 되면 마지막 수렴 하중 계수, 그때의 변위,
실패한 단계의 잔차 이력을 담은 `HyperelasticConvergenceError`를 냅니다. 극한점(스냅스루)을 지나는 경로 추적은 없습니다.

### 균형이 안정한가

Newton 반복은 물체가 그 모양에 머물든 아니든 균형을 찾습니다. 좌굴 하중을 넘겨 누른 기둥은 곧은 채 짧아진 모양과 그 반력으로
수렴하지만, 실제 기둥은 휩니다. 그래서 마지막 단계 뒤에 자유 절점의 접선 강성을 대각 피벗으로 한 번 더 분해해 음의 피벗을
셉니다. 그 수는 음의 고유값 수와 같습니다. 곧 지지와 지정 변위를 잡은 채 퍼텐셜 에너지를 낮추는 서로 독립인 작은 움직임의
수입니다. 이 수가 결과의 `unstable_modes`입니다. 하나라도 있으면 `UnstableEquilibriumWarning`을 내며, 결과는 검사가 없을 때와
같습니다.

- **할 일.** 휠 쪽으로 작은 하중을 더하십시오. 다른 하중의 100분의 1로 시작하고, 모양이 그대로면 키우십시오. 또는 더 작은 하중을
  푸십시오.
- **하중 계수 1의 상태만 봅니다.** 도중의 하중 계수에서 불안정했다가 마지막에 안정한 물체에는 경고가 없습니다. 그런 물체는
  거기서 이미 계산한 경로를 떠났을 수 있습니다.
- **이 메시에서 본 것입니다.** 지나치게 뻣뻣한 메시는 늦게 좌굴합니다. 요소가 적은 선형 사면체는 10절점 사면체라면 떠날
  모양을 버틸 수 있습니다([얼마나 자주](#안정성)).
- 대각의 -1e-9배보다 큰 고유값은 0으로 봅니다. 반올림이 답을 정하지 않게 하려는 것입니다. 누른 막대에서 경고는 임계 변위의 2e-7 위부터
  났고, 소거 차례 21가지와 스레드 1개, 4개에서 모두 같았습니다.
- **보지 않았으면 `unstable_modes`가 None입니다.** `check_stability=False`일 때, 분해를 읽을 메모리가 모자랄 때, 분해가 확인 풀이에서
  떨어질 때입니다. [정상 3D FSI](fsi3d.md)는 고체의 안정성을 보지 않습니다.

## 결과

`NeoHookean3DResult`(`.units`가 각 필드의 단위를 줍니다):

| 필드 | 모양 | 단위 | 뜻 |
|---|---|---|---|
| `displacement` | (N, 3) | m | 하중 계수 1의 변위 |
| `deformation_gradient`, `jacobian` | (T, 3, 3), (T,) | 1 | F와 det F |
| `first_piola_kirchhoff_stress`, `second_piola_kirchhoff_stress`, `cauchy_stress` | (T, 3, 3) | Pa | P, S, sigma |
| `strain_energy_density`, `strain_energy` | (T,), 스칼라 | J/m^3, J | 기준 부피당 W와 그 적분 |
| `applied_force`, `reaction_force`, `residual_force` | (N, 3) | N | 사하중; 지정 성분의 지지력; 내력 빼기 작용력 |
| `load_factor`, `displacement_history`, `strain_energy_history` | (K,), (K, N, 3), (K,) | 1, m, J | 수렴한 모든 하중 계수(나눈 단계 포함) |
| `unstable_modes` | 정수 또는 None | 1 | 하중 계수 1에서 에너지를 낮추는 작은 움직임의 수; 0이면 안정, None이면 보지 않음([위](#균형이-안정한가)) |
| `residual_history`, `line_search_history` | 튜플 K개 | N, 1 | 각 단계 시작부터의 자유 잔차 노름; 받아들인 비율(첫 값은 지정 증분 예측자) |

요소 값은 선형 사면체에서 상수입니다. 10절점 사면체에서는 네 적분점의 기준 부피 평균이며, Cauchy 응력 평균도
변형 후가 아니라 기준 요소에서 냅니다.

## 검증

H1–H7 기준(Neo-Hookean)은 해법이 생기기 전에 등록했습니다(따로 적지 않으면 E = 1e6 Pa, nu = 0.3).
시험: `tests/galerkin/test_hyperelasticity3d.py`, `tests/galerkin/test_crosscheck_skfem_hyperelasticity3d.py`.

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| H1 | 단순 전단(gamma = 0.5), 사하중 4e5 Pa 단축 응력(늘임비는 스칼라 근 찾기), 0.8배 균일 압축; `box_mesh(1, 1, 1, 3, 3, 3)`, P1·P2 | 변위, P, S, sigma, 에너지 상대 ≤ 1e-10 | ≤ 5.3e-15 |
| H2 | 제조해 `u = 0.1 (sin(pi Y) Z, sin(pi Z) X, sin(pi X) Y)`, `E = 1`, 체적력은 P의 complex-step 도함수 | 마지막 두 세분: P1(n = 4..32) L2 ≥ 1.85, H1 ≥ 0.90; P2(n = 2..16) L2 ≥ 2.80, H1 ≥ 1.85 | P1 L2 1.994, 1.998, H1 0.996, 0.999; P2 L2 2.987, 2.996, H1 1.986, 1.996 |
| H3 | 외팔 `box_mesh(1, 0.2, 0.2, 10, 2, 2)`에 eps (표면력, 체적력), `solve_elasticity_3d`와 비교 | d(1e-4) ≤ 1e-3; d(1e-2)/d(1e-3), d(1e-3)/d(1e-4)가 [8, 12.5] | P1 1.27e-4, 비 9.90, 9.99; P2 2.46e-4, 9.81, 9.98 |
| H4a | 조립 접선 대 중앙 차분(h = 1e-6), 방향 다섯, P1·P2 | ≤ 1e-6; 대칭 ≤ 1e-12 | ≤ 1.15e-10; ≤ 9.8e-17 |
| H4b | 무작위 F 20개에서 P 대 dW/dF, A 대 dP/dF | ≤ 1e-7 | 3.9e-10, 1.4e-10 |
| H4c | 표면력 (0, 0, -4e3) Pa 외팔, 5단계 Newton | e_k ≤ 1e-2, e_(k+1) ≥ 1e-12인 모든 쌍에서 ln e_(k+1) / ln e_k ≥ 1.8, 전체 갱신 | **등록 기준 미충족**: 반올림 바닥에서 끝나는 쌍이 1.00–1.40(아래) |
| H5 | 같은 외팔, 저장한 scikit-fem 12.0.2 값과 비교(같은 메시, 같은 P2 규칙) | 변위, 에너지, 반력 ≤ 1e-8 | P1 1.3e-15, 6.1e-15, 9.1e-15; P2 2.3e-15, 1.7e-15, 5.9e-15 |
| H6a | 사하중(표면력 + 체적력), P1, 64단계: `f·u(1) - int f·u(s) ds`(Simpson) 대 저장 에너지 | ≤ 1e-7, M = 16에서 64로 50배 이상 감소 | 1.3e-10; M = 16에서 3.3e-8(256배) |
| H6b | 끝단 지정 변위 (0.5, 0, 0.1) m: 반력 일 대 저장 에너지, P1·P2 | ≤ 1e-7 | 7.1e-10, 6.5e-10 |

H4c 측정값. 각 단계의 상대 잔차(첫 잔차로 나눔)는 P1에서 2.1e-2, 2.6e-5, 7.1e-12로 떨어진 뒤 1.0e-12–1.3e-12의 바닥에서
멈춥니다. P2에서는 예를 들어 4.8e-3, 1.2e-6, 2.4e-12입니다. 바닥 위의 등록 쌍은 모두 2차 수렴입니다(비 1.80–2.73,
모두 전체 갱신). 등록한 1e-12 경계가 바닥에 걸려, 1.0e-12–1.5e-12에서 끝나는 P1 쌍 다섯과 P2 쌍 둘이 1.00–1.40으로
기준에 못 미칩니다. 기준은 등록한 그대로 두었고, 1e-10 위에서 끝나는 쌍을 보는 사후(post hoc) 시험을 따로 둡니다.

재료 식을 `F - I`로 쓴 뒤 다시 재어도(사후) H4c의 판정은 바뀌지 않습니다. 마지막 잔차는 P1 1.8e-13–1.0e-12, P2 1.2e-12–4.8e-12이고 가장 작은
비는 1.14와 1.42입니다.

H7(보고만, 기준 없음)은 한계 절의 잠김 표입니다.

H5의 독립성: scikit-fem 스크립트는 openphysics 패키지를 가져오지 않으며 형식, 기저, 조립, Newton 반복, 하중 단계를
따로 씁니다. 메시 배열만 `box_mesh`에서 왔고, 두 쪽을 같은 저자가 썼습니다. 값은 해법을 쓰기 전에 저장했습니다.

### Mooney–Rivlin과 Ogden

S1–S10 기준은 모델을 쓰기 전에 등록했습니다. MR = `MooneyRivlin(c01_fraction=0.5)`;
OG = `Ogden(((1.0, 1.3), (0.0019, 5.0), (-0.0159, -2.0)))`, Ogden의 1972년 고무 맞춤값의 상대 가중치
(0.63 : 0.0012 : -0.01 MPa). 따로 적지 않으면 E = 1e6 Pa, nu = 0.3. 시험:
`tests/galerkin/test_hyperelastic_models3d.py`. OpenBLAS 스레드 하나로 Haswell과 SkylakeX 커널에서 재고
둘 중 나쁜 값을 적었습니다.

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| S1 | `box_mesh(1, 1, 1, 3, 3, 3)`, P1·P2에서 단축 응력(사하중 표면력 4e5 Pa), 등이축 늘임 1.3, 단순 전단 0.5를 시험에 쓴 주 늘임비 닫힌 꼴과 비교 | 변위, F, P, S, sigma, W, 에너지, 면 합력 상대 ≤ 1e-10 | MR ≤ 4.8e-15, OG ≤ 6.3e-15 |
| S2 | `c01_fraction=0`인 MR 대 Neo-Hookean: F 20개에서 재료 함수; 단순 전단과 H4c 외팔, P1·P2 | 비트 단위로 같음 | 같음 |
| S3 | Ogden 항 하나 (1, 2) 대 Neo-Hookean: F 22개에서 재료 W, P, A; 외팔 P1·P2 | ≤ 1e-12 mu; 변위 ≤ 1e-9, 에너지 ≤ 1e-11 상대 | 1.2e-15 mu; 1.2e-15, 3.0e-14 |
| S4a | 무작위 F 20개, F = I, 같은 늘임비 둘, 거의 같은(1e-9) 늘임비 둘에서 P 대 dW/dF, A 대 dP/dF(h = 1e-6); A의 주대칭 | ≤ 1e-7; ≤ 1e-12 | P 4.1e-8, A 4.3e-10; ≤ 1.0e-16 |
| S4b | 조립 접선 대 중앙 차분, 방향 다섯, P1·P2 | ≤ 1e-6; 대칭 ≤ 1e-12 | ≤ 2.1e-10; ≤ 1.5e-16 |
| S5 | H4c 외팔 5단계 Newton | e_k ≤ 0.1, e_(k+1) ≥ 1e-10인 모든 쌍에서 ln e_(k+1) / ln e_k ≥ 1.8, 전체 갱신 | MR P1 ≥ 1.801, OG P1 ≥ 2.270, OG P2 ≥ 1.862; **MR P2 등록 기준 미충족**: 1.660, 1.439, 1.351(아래) |
| S6 | `solve_elasticity_3d`의 작은 하중 극한(H3처럼) | d(1e-4) ≤ 1e-3; 비가 [8, 12.5] | MR, OG P1 1.27e-4, 1.25e-4, 비 9.90, 9.99; P2 2.46e-4, 2.45e-4, 9.81, 9.98 |
| S7 | H2의 제조해, E = 1; MR과 `Ogden(((1.0, 4.0), (-0.5, -2.0)))`, 체적력은 C의 정수 거듭제곱으로 쓴 P의 complex-step 도함수 | P1(n = 4, 8, 16) L2 ≥ 1.85, H1 ≥ 0.90; P2(n = 2, 4, 8) L2 ≥ 2.80, H1 ≥ 1.85, 두 쌍 모두 | MR P1 L2 1.973, 1.993, H1 0.983, 0.996; P2 2.959, 2.989, 1.951, 1.986; OG P1 1.977, 1.994, 0.983, 0.996; P2 2.961, 2.987, 1.951, 1.986 |
| S8 | 기본 경로: 해법 사례 13개와 simcase 예제의 모든 결과 배열 sha256을 모델 이전 커밋과 비교 | 커널마다 같음 | 같음(Haswell, SkylakeX) |
| S9 | 사하중 일과 반력 일 대 저장 에너지, P1, 64단계 | ≤ 1e-7 | MR 1.2e-10, 6.2e-10; OG 1.2e-10, 1.0e-9 |
| S10 | 잘못된 모델 인자와 음수 lambda'인 MR 거부 | 거부 | 거부 |

S5 측정값. MR P2에서 1.8에 못 미치는 세 쌍은 3–5단계의 세 번째 갱신이며 e_k = 0.072, 0.061, 0.052입니다.
각 단계의 예측자가 e를 31–41로 올리고, 첫 Newton 갱신이 0.05–0.08로 내리는데, 이 재료와 메시에서는 아직 2차 수렴
구간에 들지 않은 값입니다. 그 단계들의 다음 쌍은 3.6–4.2이고, e_k ≤ 2e-2인 모든 쌍은 1.949 이상이며, 모든 갱신이
전체 갱신입니다. 기준은 등록한 그대로 두었고, e_k ≤ 2e-2인 쌍을 보고 위 세 쌍을 고정하는 사후(post hoc) 시험을
따로 둡니다.

주입한 결함 여덟 가지를 모두 잡았습니다. MR 접선에서 `F_iL F_kJ` 항 빼기, `lambda' = lambda`, `-4 C01 ln J` 응력의
부호, Ogden 차분몫을 대각 값으로 바꾸기, 비례 조정하지 않은 Ogden 가중치, `M = mu`, 접선에서 Ogden 고유벡터 첨자
바꾸기(각각 여러 시험이 잡음), 기본 경로에서 반올림만 달라진 Neo-Hookean 응력(시험 모음 밖의 측정인 S8 해시 비교가 잡음)입니다.

### 안정성

2026-12-24, 풀기 전에 등록했습니다. 무작위 물체 480개입니다(블록, 기둥, 판, 구멍 뚫린 판, ㄱ자; 법칙 넷, ν 0–0.49; 선형과 10절점 사면체,
자유 성분 207–1,398개; 지정 변위나 하중으로 누름, 당김, 전단). 402개가 수렴했고 나머지 78개는 거부됐습니다. 기준은 자유 접선의 모든
고유값을 조밀 풀이로 구한 부호입니다. 101개가 불안정했고, 모두 누른 것입니다.

| 검사 | 기준 | 측정 |
|---|---|---|
| HYa 불안정한데 경고 없음 | 5 % 이하 | 101개 중 0개 |
| HYb 안정한데 경고 | 5 % 이하 | 301개 중 0개; 센 수는 402개 모두 맞음 |
| HYc 불안정한 모양 곁의 다른 모양 | 적기만 | 101개 중 72개에서 찾음, **29개에서 찾지 못함** |
| HYd 선형 사면체로는 안정, 같은 메시의 10절점으로는 불안정 | 적기만 | 160개 중 28개 |
| HYe 시간, 미지수 5,000개부터 | 풀이의 10 % 이하 | 하중 10단계: 1.9–3.4 %; **하중 1단계: 등록, 미충족**, 27–39 % |

- **HYc.** 가장 낮은 고유벡터를 따라 작은 하중(다른 하중의 0.1, 1, 5 % 차례)을 더했다가 뺐습니다. 72개에서 물체가 다른 균형에
  머물렀고, 에너지는 언제나 더 낮았습니다. 그 가운데 71개에서 반력이나 하중 쪽 변위가 1 % 넘게 달랐고, 반력 차이의 가운데값은 45 %입니다.
  72개 모양 가운데 17개는 여전히 불안정했습니다. 나머지 29개에서는 밀어도 Newton 반복이 따라갈 수 있는 균형에 닿지 않았습니다. 그중 22개는
  하중으로 누른 것으로, 이때는 가까운 다른 모양 없이 무너질 수도 있습니다. 15개는 강한 압축에서 강성이 남지 않는 St. Venant–Kirchhoff입니다. 이 경우 경고는 그 상태가 불안정하다는 것까지만
  말하며, 그 대신 무엇이 일어나는지는 여기서 알 수 없습니다.
- **HYd.** 이 28개에서 1차 메시는 너무 뻣뻣해 좌굴하지 않으므로 경고가 없습니다. 그중 26개는 simcase의 `W-P1-LOCKING`이 말할 조건에 듭니다.
- **HYe.** 검사는 조립 한 번과 분해 한 번이며, 풀이 자신의 분해 한 번의 0.8–1.3배가 듭니다. 하중 한 단계짜리 풀이는 분해를 서너 번만 하므로 몫이 큽니다.
  다음: 계획 없음. `check_stability=False`면 검사하지 않습니다. 분해를 읽는 동안 메모리가 늘어납니다(미지수 54,375개: 1,183에서 1,936 MB). 자리가 없으면
  수는 None입니다.

## 한계

- **아무것도 잡지 않는 부분은 풀기 전에 거부합니다.** 따로 떨어진 부분과, 나머지와 선이나 점으로만 만나는 부분은 모두 지지로
  잡혀 있어야 합니다. `ValueError`가 자유로운 움직임의 수를 알려 줍니다. 규칙은 [선형 풀이](elasticity3d.md)와 같습니다.
- **체적 잠김.** 선형 사면체는 Poisson 비가 0.5에 가까울수록, 그리고 거친 메시의 굽힘에서 지나치게 뻣뻣합니다
  (H5 외팔: P1 끝단 0.208 m, P2 0.369 m). 10절점 사면체를 쓰십시오. 거의 비압축인 고무를 위한 u–p 혼합 정식화는
  없습니다.
  H7, H4c 외팔 끝단 면의 평균 수직 변위(m):

  | nu | P1 10×2×2 | P1 20×4×4 | P2 10×2×2 | P2 20×4×4 |
  |---|---|---|---|---|
  | 0.30 | −0.202 | −0.297 | −0.355 | −0.357 |
  | 0.45 | −0.127 | −0.234 | −0.345 | −0.351 |
  | 0.49 | −0.052 | −0.123 | −0.337 | −0.347 |
- 사하중만 받습니다. 종동 압력, 접촉, 동역학, 열팽창, 계면, 극한점을 지나는 경로 추적은 없습니다. 법칙은 위
  체적 항을 쓰는 압축성 Neo-Hookean, Mooney–Rivlin, Ogden과 St. Venant–Kirchhoff(강한 압축에서 불안정)입니다. 등적 부분을 분리한 형식, 다른 법칙(Yeoh,
  Arruda–Boyce, Gent), 영역별 모델, 시험 자료에 상수를 맞추는 기능은 없습니다.
- simcase의 `mechanics.hyperelasticity3d` 문서 종류는 Neo-Hookean 그대로입니다(모델 키 없음).
- JAX와 PyTorch 값은 거부합니다(TypeError). 입력에 대한 도함수는 없습니다.
- Newton 갱신마다 희소 LU 분해(SuperLU)를 한 번 합니다. 4코어 Linux에서 H2의 P1 n = 16(미지수 14,739개)은 하중 4단계에
  13초, P1 n = 32(107,811개)는 26분, P2 n = 16(107,811개)은 52분, H7의 P2 20×4×4 외팔(9,963개)은 5단계에 약 1분
  걸립니다. 큰 메시는 느리며 반복 해법은 없습니다. 이 시간은 2026-12-24 이전의 것입니다. 그 뒤로 작거나 가늘지 않은
  메시의 접선은 절점 위치로 한 번 만든 중첩 분할 순서와 대각 피벗으로 분해합니다. 절점 11,000개인 블록의 하중 한 단계가
  33초에서 12초로, 0.95 GB에서 0.78 GB로 줄었습니다. 피벗 검사나 확인 풀이에서 떨어진 분해와 특이에서 1e-12 안에 있는 계의 분해는 이전 방식으로 다시 합니다.
  결과는 반올림만큼 바뀝니다(견준 경우에서 가장 큰 값의 8e-13 이하, 하중 단계와 Newton 반복은 같음). 메시의 단면이 약
  80칸보다 작으면 비트가 그대로입니다.
