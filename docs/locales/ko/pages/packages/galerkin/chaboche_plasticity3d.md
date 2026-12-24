# 3D Chaboche 반복 소성

[English](../../../../../packages/galerkin/chaboche_plasticity3d.md)

`galerkin.chaboche_plasticity3d.solve_chaboche_plasticity_3d`는 소변형 금속 부품을 하중 주기를 따라 풉니다. 바우싱거
효과, 자리를 잡아 가는 이력 곡선, 반복 경화와 연화, 라체팅(주기마다 쌓이는 변형)을 다룹니다. 선형 경화라면
[`solve_j2_plasticity_3d`](plasticity3d.md)를 씁니다.

```python
from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
from galerkin.mesh3d import box_mesh

mesh = box_mesh(1.0, 0.1, 0.1, 10, 2, 2)
clamp = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
result = solve_chaboche_plasticity_3d(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, yield_stress=200e6,
    back_stress_modulus=[80e9, 10e9], back_stress_recovery=[500.0, 50.0],      # C_k (Pa), gamma_k
    isotropic_saturation_stress=60e6, isotropic_saturation_rate=20.0,          # Q (Pa), b
    prescribed_displacement=clamp, traction={"x1": (2.4e8, 0.0, 0.0)},
    load_factors=[0.5, 0.75, 1.0, 0.5, 0.0, -0.5, -0.75, -1.0, -0.5, 0.0])
result.back_stress                   # (T, 2, 3, 3) Pa, 배응력마다 텐서 하나
```

## 모델

von Mises 노름을 `J`, 누적 소성 변형률을 `p`라 하면 다음과 같습니다.

    J(s - X) = sigma_y + Q (1 - exp(-b p)),    d eps_p = 3/2 dp (s - X)/J,
    X = sum X_k,    d X_k = 2/3 C_k d eps_p - gamma_k X_k dp

- `back_stress_modulus`(C_k)와 `back_stress_recovery`(gamma_k)는 Armstrong–Frederick 배응력마다 값 하나를 갖는
  목록입니다. 각 값은 스칼라나 영역별 사전입니다. 배응력 k는 단축 응력에서 `C_k/gamma_k`에 포화합니다. 회복이 0이면
  선형(Prager) 경화입니다.
- `isotropic_saturation_stress`(Q)와 `isotropic_saturation_rate`(b)는 p에 따라 항복 응력을 바꿉니다. Q가 음수면
  연화합니다. 이때 `sigma_y + Q > 0`과 `|Q| b < 3G`가 필요합니다.
- 갱신은 후방 오일러입니다. 점마다 p의 증분에 대한 스칼라 방정식 하나를 풉니다. 근은 하나뿐이고 구간 안에서 찾습니다.
  접선은 일관 접선이며, 회복이 있으면 대칭이 아닙니다.
- 메시, 지지, 하중, `load_factors`, `load_cases`, `curved_faces`, 뉴턴 반복, 결과, `PlasticityConvergenceError`는
  [`solve_j2_plasticity_3d`](plasticity3d.md)와 같습니다. `back_stress`만 배응력을 따로 담습니다.

## 위상이 다른 하중

`load_cases`로 하중마다 계수를 따로 줍니다. 일정하게 당기면서 전단을 반복하거나, 두 하중을 4분의 1주기 어긋나게 줄 수
있습니다.

```python
turn = np.linspace(0, 2 * np.pi, 41)[1:]
result = solve_chaboche_plasticity_3d(
    mesh, ..., prescribed_displacement=clamp,
    load_cases={"pull": {"traction": {"x1": (2.4e8, 0.0, 0.0)}}, "shear": {"traction": {"x1": (0.0, 5e6, 0.0)}}},
    load_factors={"pull": np.sin(turn), "shear": 1 - np.cos(turn)})
```

규칙은 [하중마다 다른 계수](plasticity3d.md#하중마다-다른-계수)에 있습니다.

## 하중 계수 고르기

걸음 오차는 소성 변형률 증분에 대해 1차입니다. 균일한 블록 하나를 닫힌 꼴과 비교해 쟀습니다. 상수는 위와 같고 Q = 0입니다
(라체팅은 C = 20 GPa, gamma = 100, +300/−200 MPa).

| 하중 계수 수 | 20 | 40 | 80 | 160 |
|---|---:|---:|---:|---:|
| 변형률 1 %까지 단조 부하: 응력 | 0.48 % | 0.23 % | 0.12 % | 0.058 % |
| 자리 잡은 ±0.5 % 주기, 반주기마다: 응력 진폭 | 1.1 % | 0.57 % | 0.29 % | 0.14 % |
| 라체팅, 반주기마다: 주기당 늘어난 변형률 | 16 % | 7.5 % | 3.7 % | 1.8 % |

라체팅에는 응력 진폭보다 훨씬 많은 하중 계수가 필요합니다. 걸음을 반으로 줄여 확인합니다.

## 검증

기준은 풀이를 만들기 전에 등록했습니다. 따로 적지 않으면 E = 200 GPa, nu = 0.3, sigma_y = 200 MPa,
C = (80, 10) GPa, gamma = (500, 50), Q = 60 MPa, b = 20입니다. 시험은 `tests/galerkin/test_chaboche_plasticity3d.py`와
`tests/galerkin/test_crosscheck_skfem_chaboche_plasticity3d.py`입니다.

| | 확인 | 기준 | 측정 | |
|---|---|---|---|---|
| C1 | 단축 응력, 1 % 단조와 ±0.5 % 주기, P1과 P2, 따로 푼 스칼라 갱신과 비교 | ≤ 1e-10 | ≤ 1.8e-13 | 충족 |
| C2 | 모든 절점을 증분마다 처방한 비비례 경로, 텐서 방정식을 일반 근 찾기로 푼 값과 비교 | ≤ 1e-10 | ≤ 7.6e-15 | 충족 |
| C3 | 20–160걸음에서 닫힌 꼴로의 수렴 | 차수 0.9–1.15; 160에서 ≤ 1e-3, 2e-3, 2.5e-2 | 1.02, 1.00, 1.03; 5.8e-4, 1.4e-3, 1.8e-2 | 충족 |
| C4 | 선형 운동 경화와 선형 등방 경화의 극한, `solve_j2_plasticity_3d`와 비교 | ≤ 1e-10; ≤ 1e-5 | 2.4e-15; 1.3e-9 | 충족 |
| C5 | 배응력은 포화값 이하, 항복면 밖의 점 없음(C2의 상태) | ≤ 1e-12; ≤ 1e-10 sigma_y | 성립; 1.0e-15 sigma_y | 충족 |
| T1 | 점 접선과 중앙 차분, 30개 상태 | ≤ 1e-6 | 2.7e-10 | 충족 |
| T2 | 곡면 구 n = 4에서 조립한 접선 | ≤ 1e-6 | 1.2e-10 | 충족 |
| T3 | 이어진 잔차 셋에서 추정한 뉴턴 차수, 구 n = 4 | ≥ 90 %가 차수 ≥ 1.8 | 24개 중 50 %, 최소 1.64 | **등록했으나 미충족** |
| G1 | 두꺼운 구, 내압 0 → 300 → −300 → 300 MPa, 곡면 P2, n = 4, 6, 8, 같은 하중 계수의 1차원 반경 해와 비교: 세 전환점의 u(a), u(b) | n = 8에서 ≤ 2e-2; 감소; 차수 ≥ 1 | 최대 3.0e-2, 1.1e-2, 5.4e-3; 차수 ≥ 2.4 | 충족 |
| X1 | 제하를 포함한 구 n = 3, 별도 점 갱신을 쓴 scikit-fem 12.0.2 저장값과 비교 | ≤ 1e-8 | 5.8e-14 | 충족 |

T3: 뉴턴법은 여전히 2차로 수렴합니다. 사후에 확인한 결과, 구간 안의 잔차 쌍 49개 모두에서 다음 잔차는 앞 잔차 제곱의
2.8배 이하입니다. 이 배수가 1에 가깝거나 크면, 등록한 추정값은 잔차가 이미 아주 작을 때에야 2에 이릅니다. 문턱은 그대로
둡니다.

G1의 문턱은 이 모형을 재기 전에 J2 풀이의 결과에서 정했습니다. n = 8 행은
`OPENPHYSICS_PLASTIC_MODELS_GATES=1`일 때만 돕니다(약 2분).

## 한계

- **아무것도 잡지 않는 부분은 풀기 전에 거부합니다.** 따로 떨어진 부분과, 나머지와 선이나 점으로만 만나는 부분은 모두 지지로
  잡혀 있어야 합니다. `ValueError`가 자유로운 움직임의 수를 알려 줍니다. 규칙은 [선형 풀이](elasticity3d.md)와 같습니다.
- 소변형, 일정한 온도만 다룹니다. 속도 의존, 손상, 변형률 범위 기억은 없습니다.
- Armstrong–Frederick 법칙은 라체팅을 크게 예측하는 경향이 있습니다. 이력 곡선뿐 아니라 라체팅 시험으로도 상수를
  맞춥니다.
- 라체팅 결과는 하중 걸음에 민감합니다(위 표).
- 소성 흐름이 지배적이면 선형 사면체는 잠깁니다. 10절점 사면체를 씁니다.
- [`mechanics.plasticity3d`](../simcase/mechanics_plasticity3d.md#다른-재료-모형-model) 문서가 이 모형을 받습니다. Studio 화면과 시험 곡선에서
  상수를 구하는 기능은 없습니다. JAX와 PyTorch 값은 거부합니다.
- Linux에서 확인했습니다.

[라체팅 실행 예제](../../../../../../examples/galerkin/ratcheting_bar_3d.py)
