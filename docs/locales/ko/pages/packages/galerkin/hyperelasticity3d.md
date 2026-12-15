# 3D 초탄성 대변형(압축성 Neo-Hookean)

[English](../../../../../packages/galerkin/hyperelasticity3d.md)

`galerkin.hyperelasticity3d.solve_neo_hookean_3d`는 [선형 탄성](elasticity3d.md)으로 다루기에는 변형이 큰 고체의
정적 평형을 풉니다. 고무, 실리콘 포팅, 가스킷, 유연 기판이 그런 예입니다. galerkin의 첫 기하 비선형 재료입니다.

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

## Newton 반복

각 단계는 이전 수렴 상태에서 출발합니다. 지정 변위 증분은 접선으로 펼칩니다: `K_ff du_f = -(R_f + K_fd du_d)`.
그 뒤 정확 접선과 SciPy 희소 LU로 Newton 반복을 합니다. 자유 잔차 노름이 다음 중 하나를 만족하면 수렴입니다.

- 내력과 작용력 노름 중 큰 값의 `relative_tolerance`(기본 `1e-10`)배 이하
- 그 척도와 단계 첫 잔차 중 큰 값의 16 eps배 이하
- 단계 첫 잔차보다 1e-9배 이상 작고 더는 절반으로 줄지 않음(반올림 평탄)

각 갱신은 비율 1, 1/2, ..., 1/256을 차례로 시도해, 모든 적분점에서 `J > 0`이고 자유 잔차 노름이 비율의
1e-4배 이상 줄어드는 첫 비율을 받아들입니다. 끝낼 수 없거나 `iteration_limit`(25)번 갱신 안에 수렴하지 않는 단계는
반으로 나누며, 연속 8번까지 나눕니다. 그래도 안 되면 마지막 수렴 하중 계수, 그때의 변위,
실패한 단계의 잔차 이력을 담은 `HyperelasticConvergenceError`를 냅니다. 극한점(스냅스루)을 지나는 경로 추적은 없습니다.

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
| `residual_history`, `line_search_history` | 튜플 K개 | N, 1 | 각 단계 시작부터의 자유 잔차 노름; 받아들인 비율(첫 값은 지정 증분 예측자) |

요소 값은 선형 사면체에서 상수입니다. 10절점 사면체에서는 네 적분점의 기준 부피 평균이며, Cauchy 응력 평균도
변형 후가 아니라 기준 요소에서 냅니다.

## 검증

H1–H7 기준은 해법이 생기기 전에 등록했습니다(따로 적지 않으면 E = 1e6 Pa, nu = 0.3).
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

H7(보고만, 기준 없음)은 한계 절의 잠김 표입니다.

H5의 독립성: scikit-fem 스크립트는 openphysics 패키지를 가져오지 않으며 형식, 기저, 조립, Newton 반복, 하중 단계를
따로 씁니다. 메시 배열만 `box_mesh`에서 왔고, 두 쪽을 같은 저자가 썼습니다. 값은 해법을 쓰기 전에 저장했습니다.

## 한계

- **체적 잠김.** 선형 사면체는 Poisson 비가 0.5에 가까울수록, 그리고 거친 메시의 굽힘에서 지나치게 뻣뻣합니다
  (H5 외팔: P1 끝단 0.208 m, P2 0.369 m). 10절점 사면체를 쓰십시오. 거의 비압축인 고무를 위한 u–p 혼합 정식화는
  없습니다.
  H7, H4c 외팔 끝단 면의 평균 수직 변위(m):

  | nu | P1 10×2×2 | P1 20×4×4 | P2 10×2×2 | P2 20×4×4 |
  |---|---|---|---|---|
  | 0.30 | −0.202 | −0.297 | −0.355 | −0.357 |
  | 0.45 | −0.127 | −0.234 | −0.345 | −0.351 |
  | 0.49 | −0.052 | −0.123 | −0.337 | −0.347 |
- 사하중만 받습니다. 종동 압력, 접촉, 동역학, 열팽창, 계면, 극한점을 지나는 경로 추적은 없습니다. 다른 초탄성
  법칙(Mooney–Rivlin, Ogden)도 없습니다.
- JAX와 PyTorch 값은 거부합니다(TypeError). 입력에 대한 도함수는 없습니다.
- Newton 갱신마다 희소 LU 분해(SuperLU)를 한 번 합니다. 4코어 Linux에서 H2의 P1 n = 16(미지수 14,739개)은 하중 4단계에
  13초, P1 n = 32(107,811개)는 26분, P2 n = 16(107,811개)은 52분, H7의 P2 20×4×4 외팔(9,963개)은 5단계에 약 1분
  걸립니다. 큰 메시는 느리며 반복 해법은 없습니다.
