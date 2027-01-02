# JAX·PyTorch로 미분하기

[English original](../../../../../packages/galerkin/differentiation.md)

[galerkin 개요](overview.md)

정상 열전도(`galerkin.thermal.solve_steady_heat`, 그리고 `Mesh3D`에서
`galerkin.thermal3d.solve_steady_heat_3d`), 정상 전기 전도
(`galerkin.electric.solve_steady_electric`), 과도 열전도
(`galerkin.transient_heat.solve_transient_heat`), 탄성(`galerkin.elasticity.solve_elasticity`),
3차원 선형 탄성(`galerkin.elasticity3d.solve_elasticity_3d`, [아래](#3차원-선형-탄성)),
열탄성(`galerkin.thermoelasticity.solve_thermoelasticity`), 도파관 모드
(`galerkin.kernels.solve_modes`), PEC 상자 공진기(`galerkin.cavity.solve_cavity_box`)는
NumPy 숫자 대신 JAX나
PyTorch 값을 받습니다. 그러면 결과 배열도 그 라이브러리의 배열이 되고, 그 입력에 대한 미분이
풀이를 거쳐 흐릅니다. 기본값은 여전히 NumPy이며 계산은 이전과 똑같습니다.
NumPy는 미분하지 않습니다.

배열 라이브러리는 해당 extra로 설치합니다: `pip install "galerkin[jax]"` 또는
`pip install "galerkin[torch]"`. JAX는 배정밀도로 돌려야 합니다
(`jax.config.update("jax_enable_x64", True)`). 단정밀도는 거부합니다.

## 살아 있는 값으로 줄 수 있는 입력

| Solver | JAX·PyTorch 값으로 줄 수 있는 입력 |
|---|---|
| `solve_steady_heat` | `thermal_conductivity`(스칼라 또는 `{영역 이름: 값}`); `heat_source_density`(스칼라, 영역표, 또는 살아 있는 값을 돌려주는 콜백); `prescribed_temperature` 값; `inward_heat_flux`와 각 `convection` 쌍의 두 값(스칼라 또는 살아 있는 값을 돌려주는 콜백) |
| `solve_steady_heat_3d` | `thermal_conductivity`(스칼라 또는 영역표); `heat_source_density`(스칼라, 영역표, (T,) 배열, 또는 살아 있는 값을 돌려주는 중심점 콜백); `prescribed_temperature` 값; `inward_heat_flux` 값과 각 `convection` 쌍의 두 값(면 태그마다 상수 하나). `radiation`, `natural_convection`, `thermal_contact_conductance`, `motion`과는 함께 쓸 수 없음([3D 정상 열](#3d-정상-열)) |
| `solve_steady_electric` | `electrical_conductivity`(스칼라 또는 영역표); `prescribed_electric_potential`과 `reference_electric_potential` 전위(V); `inward_current_density`(스칼라 또는 살아 있는 값을 돌려주는 콜백) |
| `solve_electrostatics`, `capacitance_matrix` | `relative_permittivity`(실수 스칼라 또는 영역표; 복소 유전율은 NumPy 전용); 도체·`reference_electric_potential` 전위(V); `free_charge_density`(스칼라, 영역표 또는 살아 있는 값을 돌려주는 콜백). 정전용량 행렬도 그 라이브러리로 돌아옵니다([계약](electrostatics.md)) |
| `solve_transient_heat` | `thermal_conductivity`와 `volumetric_heat_capacity`(스칼라 또는 영역표); `heat_source_density`(스칼라, 영역표, 또는 살아 있는 값을 돌려주는 콜백 `(position, time)`); `prescribed_temperature` 값(스칼라 또는 살아 있는 값을 돌려주는 콜백 `(time)`); `initial_temperature` |
| `solve_elasticity` | `youngs_modulus`와 `poisson_ratio`(스칼라 또는 영역표); `prescribed_displacement` 값; `body_force_density`와 `traction`(상수 벡터 또는 살아 있는 값을 돌려주는 콜백) |
| `solve_thermoelasticity` | `solve_elasticity`와 같고, `stress_free_temperature`와 `linear_expansion_coefficient`(스칼라 또는 영역표)를 더함; 온도 스냅숏은 NumPy 기록으로 남음 |
| `solve_elasticity_3d` | 접촉면이 없는 P1 `Mesh3D`에서: `youngs_modulus`와 `poisson_ratio`(스칼라 또는 영역표); `prescribed_displacement` 값; `body_force_density`와 각 상수 `traction` 벡터(성분 셋의 배열, 또는 숫자와 살아 있는 값을 섞은 시퀀스); 견인력 콜백은 NumPy 숫자를 돌려줘야 하고 상수 하중으로 다룹니다(살아 있는 값을 돌려주면 `TypeError`) |
| `solve_modes` | `eps_r`와 `mu_r`(스칼라 또는 요소별 배열, 실수·복소수)와 `k0`; `n_eff`, `et`, `ez`를 그 라이브러리로 돌려줌. `n_target`은 모드를 고르기만 하므로 미분이 없음; `coordinate_factors`는 NumPy여야 함 |
| `solve_cavity_box` | `box_size`(세 값의 배열, 또는 숫자와 살아 있는 값을 섞은 시퀀스); 주파수, 고유값, 모서리 계수, 중심 필드는 미분과 함께, 잔차(NumPy 풀이의 진단값)는 미분 없이 그 라이브러리로 돌려줌. `target_frequency`는 모드를 고르기만 함 |
| `eval_edge_field` | `dofs`(실수 또는 복소수, 예: `solve_modes`의 `et[i]`); 중심 필드를 그 라이브러리의 float64 또는 complex128로 돌려줌. `EdgeSpace`는 NumPy 구조이므로 그 기하와 모서리 부호에는 미분이 없음 |

시간 격자 `time`은 메시처럼 고정된 구조입니다. 과도 해석의 콜백은 실행 내내 한
라이브러리의 값을 돌려줘야 합니다. 첫 시각에 NumPy 숫자를 돌려주고 나중에 살아 있는
값을 돌려주는 콜백은 거부합니다.

메시 좌표, 연결, 경계 태그, 영역 번호는 고정된 구조입니다. 노드 위치에 대한
미분은 제공하지 않습니다. 예외는 정상 열·정상 전기 전도·선형 탄성·열탄성·과도 열·도파관 모드의 설계 이동(`motion=`, [형상 미분](shape_derivative.md))입니다. `ElementHeatSource`와 `ElementConductivity`는 NumPy
값을 담습니다. 콜백은 NumPy 좌표와 법선을 받고, 살아 있는 값을 돌려줄 수
있습니다. 좌표를 식에 쓸 때는 같은 라이브러리로 올리십시오(PyTorch는 텐서와
NumPy 배열을 섞어 계산하지 않습니다).

살아 있는 입력은 모두 한 라이브러리에서 와야 합니다. NumPy 상수는 함께 써도 됩니다.

## 예제

```python
import jax
import jax.numpy as jnp
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import solve_steady_heat

jax.config.update("jax_enable_x64", True)
mesh = rectangle_mesh(1.0, 0.5, 6, 4)
left = [int(i) for i in mesh.boundary["left"]]
right = jnp.asarray(mesh.boundary["right"])


def right_temperature(k, h):
    result = solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature={i: 350.0 for i in left},
                               convection={"right": (h, 300.0)})
    return result.temperature[right].mean()


dk, dh = jax.grad(right_temperature, argnums=(0, 1))(2.0, 5.0)
# One-dimensional slab, exact for P1: T(L) = 300 + 50 / (h (L/k + 1/h)).
# With L = 1 and R = L/k + 1/h = 0.7:
# dk = 50 L / (k^2 h R^2) = 5.1020, dh = -50 L / (k (h R)^2) = -2.0408,
# in K per W/(m K) and K per W/(m^2 K).
```

같은 함수를 `torch.tensor(..., dtype=torch.float64, requires_grad=True)` 입력으로
쓰면 `.backward()`로 같은 기울기를 얻습니다.

## 미분을 계산하는 방법

정상 열·전기·탄성·열탄성 solver는 연립방정식을 입력의 라이브러리에서 한 번 만들고,
NumPy 입력이든 살아 있는 입력이든 `galerkin.core.solve`로 한 번 풉니다. 과도 열은 매 단계를
먼저 숫자로 풀어 NumPy 실행처럼 보정·검사하고, 풀이 한 번으로 그 해 x0에 미분을 붙입니다:
x = x0 + A⁻¹(b − A x0). 값은 x0와 반올림 수준으로 같습니다. 콜백은 한 번만 부릅니다. 도파관
모드는 고유쌍으로 같은 일을 합니다(다음 절).

조립은 `galerkin.core.kernels`와 `galerkin.core.forms`의 닫힌 식 요소 커널로,
입력의 라이브러리에서 이루어집니다. 희소 연립방정식은 여전히 SciPy 희소 LU로
풉니다. 그 미분은 adjoint(`galerkin.core.solve`)로 공급합니다. 입력이 몇 개든
전치 행렬로 한 번 더 풉니다. JAX는 `jax.custom_vjp`, PyTorch는
`autograd.Function`을 씁니다.

입력 검사, 잔차 허용치, 열·전류·전력 수지 검사는 숫자의 사본으로 돌며, 기준은
NumPy 입력과 같습니다.

## 과도 열: 메모리와 checkpoint

역방향 미분에는 모든 단계의 중간값이 필요합니다. 기본으로는 JAX·PyTorch가 기록하는 대로
전부 보관합니다. 가장 빠르지만 메모리를 가장 많이 씁니다.
`solve_transient_heat(..., checkpoint_every=m)`을 주면 m단계마다의 상태만 보관하고, 그
사이 단계는 역방향 때 `jax.checkpoint`나 `torch.utils.checkpoint`로 다시 계산합니다. 값과
미분은 바뀌지 않고, NumPy 입력에서는 무시되며, 콜백을 다시 부르지 않습니다(값을 보관함).

각 단계는 먼저 NumPy 숫자로 풀고 NumPy 입력과 똑같이 개선·검사합니다. 그 해 x0에
adjoint 보정 x = x0 + A⁻¹(b − A x0)을 붙입니다. 값은 x0와 반올림 수준으로 같고 미분은
정확합니다.

마지막 평균 온도의 미분을 구할 때, 유휴 프로세스 대비 최대 상주 메모리입니다
(`tests/galerkin/test_transient_gradients.py`의 설정을 더 큰 메시로; 2026-10-27, Linux,
JAX 0.12.0.1, PyTorch 2.14.1 CPU). 결과 이력 자체는 O(Nt (N + M))이며 첫 행입니다.

| 경우 | 절점 861, 400단계 | 절점 3321, 200단계 |
|---|---|---|
| 결과 이력(계산한 크기) | 23 MiB | 45 MiB |
| NumPy 실행 | 48 MiB | 99 MiB |
| JAX 미분, 전 단계 보관 | 590 MiB | 786 MiB |
| JAX 미분, `checkpoint_every=20` | 333 MiB | 453 MiB |
| PyTorch 미분, 전 단계 보관 | 363 MiB | 700 MiB |
| PyTorch 미분, `checkpoint_every=20` | 202 MiB | 302 MiB |

한 기계에서 한 번 잰 값이며 한도가 아닙니다. 두 방식 모두 최대 메모리는 단계 수에
비례해 늘어나고, checkpoint는 그 기울기를 낮춥니다.

## 3D 정상 열

`galerkin.thermal3d.solve_steady_heat_3d`는 위 표의 살아 있는 입력을 받습니다(2026-12-07).
보통의 NumPy 풀이가 그 수로 돌며 모든 검사를 정합니다. 크기 한도 위의 반복 경로도 포함됩니다.
그다음 3D 형상 미분 경로처럼 풀이를 한 번 더 해서 미분을 붙입니다. P1 계 K(k) + H(h)와 부하
b(Q, q, h T_ambient)를 고정된 메시 위에서 입력의 라이브러리로 조립하고

    u = u0 + A⁻¹(b − A r − A u0),   T = u + r

을 풉니다. r은 보통 풀이가 같은 전도도 영역마다 쓰는 기준이고 u0은 그 증분입니다. Dirichlet 값은
살아 있습니다. 결과 필드는 모두 그 라이브러리로 돌아오며 NumPy 풀이의 수와 1e-12 안에서 같습니다. 균형
(`relative_conservation_residual`)과 `prescribed_node_ids`는 NumPy 풀이의 것입니다. 중심점 콜백은 NumPy
중심점에서 한 번 불립니다. 살아 있는 값을 `radiation`이나 `natural_convection`(T에 비선형인 Newton
풀이), `thermal_contact_conductance`(접촉 풀이는 미분하지 않음)와 함께 주면 그 이유를 담은 `TypeError`입니다.
`motion`과 함께라면 motion의 t만 미분을 나르고([형상 미분](shape_derivative.md)) 살아 있는 자료는 거기서
거부됩니다.

미분 풀이는 크기와 상관없이 SciPy 희소 LU로 계 전체를 분해하고, NumPy 풀이는 큰 메시에서 반복합니다.
3D에서는 분해의 채움이 비용을 정합니다. 단위 상자의 평균 온도에 대한 시간과 최대 상주 메모리(한 면에
Dirichlet, 반대 면에 대류, 균일한 원천; 경우마다 별도 프로세스, BLAS 스레드 하나; 2026-12-07, Linux,
JAX 0.12.0.1, PyTorch 2.14.1 CPU; 유휴 프로세스가 그중 430–690 MiB를 차지):

| 절점 | NumPy 풀이 | JAX 순방향 | JAX gradient | PyTorch 순방향 | PyTorch gradient |
|---|---|---|---|---|---|
| 1,331 | 0.12 s, 439 MiB | 2.4 s, 549 MiB | 3.9 s, 572 MiB | 0.15 s, 462 MiB | 0.17 s, 467 MiB |
| 9,261 | 0.70 s, 523 MiB | 4.4 s, 817 MiB | 5.8 s, 832 MiB | 1.3 s, 666 MiB | 1.7 s, 679 MiB |
| 50,653 | 1.8 s, 720 MiB | 35 s, 3,277 MiB | 62 s, 3,323 MiB | 29 s, 2,954 MiB | 57 s, 3,018 MiB |
| 103,823 | 4.1 s, 1,022 MiB | 156 s, 8,102 MiB | 306 s, 8,257 MiB | 141 s, 7,524 MiB | 284 s, 7,733 MiB |

한 기계에서 한 번 잰 값이며 한도가 아닙니다. 거부하는 크기는 없습니다.
`tests/galerkin/test_heat3d_derivatives.py`에 구현을 돌리기 전에 등록한 검사가 있습니다.
- 슬래브 상자의 닫힌 꼴(T(L), 열류, 그리고 k, h, 주변 온도, Dirichlet 값에 대한 미분; 균일한 원천의
  반력 −QV): 1e-10 안;
- 두 영역 상자에서 입력 여덟 개의 중앙 차분: 1e-7 안;
- 모든 필드를 NumPy 풀이와 비교: 1e-12 안;
- 수반을 직접 민감도법(SciPy로 푼 접선계)과, JAX를 PyTorch와 비교: 1e-12 안.

## 도파관 모드: 고유값, 필드, 축퇴 모드

공개 함수 `galerkin.solve_waveguide_modes`(SI, exp(−iωt))는 `relative_permittivity`,
`relative_permeability`, 파장 또는 k0에 JAX·PyTorch 값을 받습니다. 복소 값은 그 라이브러리의 `conj`로
켤레를 취하고(`to_kernel`) 커널의 live 출력에 `to_public`을 적용해 돌려주므로, 미분은 두 변환을 모두
지나갑니다(`tests/galerkin/test_conventions.py`가 Im(`effective_index`)의 JAX·PyTorch 기울기를 점검).
그 커널 `galerkin.kernels.solve_modes`는 다음과 같이 동작합니다.

`solve_modes`는 입력의 숫자로 NumPy 고유값 풀이를 돌립니다. 돌려받은 각 쌍 (λ0, x0)
(λ0 = −(k0 n_eff)², x0 = 자유 자유도 위의 [et β, ez])은 정규화 xᵀ B x = 1을 덧붙인
고유값 문제 A x = λ B x에서 Newton 한 걸음을 밟습니다. 이 연립방정식은 살아 있는 A와
B로 풉니다:

    [x; λ] = [x0; λ0] − J⁻¹ F,   J = [[A − λ0 B, −B x0], [−x0ᵀ B, 0]],
    F = [(A − λ0 B) x0, ½ (1 − x0ᵀ B x0)].

값은 반올림 수준에서 NumPy 풀이와 같고, 미분은 정확한 음함수 미분입니다. 실수 문제와
손실(복소) 문제 모두 같습니다.

필드에는 게이지가 있습니다. 고유벡터는 복소 상수배까지만 정해집니다. solver는 2-노름이
1이고 가장 큰 성분이 양의 실수인 x를 돌려줍니다. 살아 있는 계산은 x에 같은 규칙을 다시
적용하므로 `et`, `ez`와 그 미분은 이 게이지를 따릅니다. 가장 큰 성분이 여럿이면(대칭
모드) NumPy 풀이가 위상 0으로 남긴 성분을 씁니다. 겹침의 크기나 |E_z|²/|E_t|² 비율처럼
게이지에 무관한 양은 미분도 게이지에 무관합니다. 목적함수에는 그런 양을 쓰는 편이
좋습니다. `galerkin.edge.eval_edge_field(space, et[i])`는 살아 있는 모서리 계수를 같은
라이브러리의 삼각형 중심 횡방향 필드로 바꾸고, 계수에 대한 미분을 함께 나릅니다. 공간의
기하는 미분을 나르지 않습니다.

축퇴 고유값에는 미분이 없습니다. 고유벡터가 그 쌍의 어떤 결합이든 될 수 있기 때문입니다.
돌려준 고유값이 이산 문제의 다른 고유값과 상대 1e-8 이내이면
(`galerkin.waveguide.DEGENERATE_GAP`) 그 모드는 정확한 값과 `DegenerateModeWarning`, NaN
미분을 받습니다. 다른 고유값을 돌려줬는지와 상관없습니다(요청한 개수가 쌍을 자를 수
있습니다). 가장 가까운 다른 고유값은 작은 문제에서는 밀집 행렬로, 그 밖에는 모드마다
shift-invert Arnoldi로 찾으며, 모드마다 분해를 한 번 더 합니다. 그래서 그 모드를 쓰는
역방향 계산은 틀린 숫자 대신 NaN을 내고, 더 높은 차수의 미분도 NaN입니다. 목적함수가 쓰지 않는 출력은 아무것도 더하지
않으므로 다른 모드는 미분을 유지합니다. 대칭을 깨거나, 축퇴 부분공간 전체의 양을
쓰십시오.

`solve_material_cavity_box`와 이 글에 없는 전자기 solver는 미분하지 않으며(선형
[`solve_magnetostatics_3d`](magnetostatics_3d.md)는 미분함) JAX·PyTorch 값을 거부합니다([거부](#근사하지-않고-거부하는-것)).

## 상자 공진기: 길이에 대한 미분

빈 상자에는 바꿀 재료가 없고 입력은 세 길이뿐입니다. 벽을 움직이면 모든 노드가 움직이므로,
일반적으로는 노드 위치에 대한 미분이 필요합니다. 상자 메시는 축 방향으로만 늘어납니다
(x_a → d_a x_a, d_a = L_a / L_a0). 모서리 함수는 이 사상에서 공변으로 변환되므로
curl-curl 행렬과 질량 행렬은 정확히

    K = Σ_a d_a² / (d_x d_y d_z) K_a,   M = (d_x d_y d_z) Σ_a M_a / d_a²

입니다. K_a, M_a는 푼 메시의 성분별 행렬입니다(`galerkin.core.kernels.nedelec3d_components`).
각 모드는 이 살아 있는 K, M으로 도파관과 같은 확장 Newton 한 걸음을 밟습니다. solver의
정규화 xᵀ M x = 1을 이 걸음이 그대로 지키고, 부호 규칙(가장 큰 계수가 양수)은 작은
걸음에서 바뀌지 않으므로, 필드 미분은 따로 게이지를 다시 적용하지 않아도 돌려준 규칙을
따릅니다. 중심 필드는 푼 메시에서 계산하고 성분마다 d_a로 나눕니다.

상자에는 축퇴 모드가 많습니다(두 변의 길이가 같으면 쌍이 생깁니다). 도파관과 같은 규칙을
따릅니다. NaN 미분과 `DegenerateModeWarning`이며, `mode_count`가 쌍을 잘라도 마찬가지입니다.
`result.mesh`와 `result.space`는 푼 기하의 숫자를 담고, 노드 좌표에는 미분이 없습니다.

## 3차원 선형 탄성

P1 `Mesh3D`의 `solve_elasticity_3d`는 위 표의 입력에 살아 있는 값을 받습니다. 먼저 일반
NumPy 풀이가 그 숫자로 돌아 모든 숫자와 모든 검사를 정합니다. 지지, 강체 모드,
[선형 풀이](elasticity3d.md#선형-풀이)의 직접·반복 경로가 그렇습니다. 그다음 풀이 한 번이 미분을
붙입니다. 사면체마다 μ = E / (2(1 + ν)), λ = Eν / ((1 + ν)(1 − 2ν))인 P1 강성 K(μ, λ)와
하중(체적력은 절점마다 V/4, 각 면의 견인력 합력은 절점마다 1/3)을 고정된 메시에서 입력의
라이브러리로 조립하고, 규정값을 살아 있는 값으로 둔 채 자유 성분에서
u = u0 + K⁻¹(f − K u0)를 SciPy 희소 LU와 그 adjoint로 풉니다. u는 반올림 범위에서 NumPy 변위와
같습니다. 변형률, 응력, 작용력·반력·잔차력은 같은 라이브러리에서 u로부터 계산합니다.

이 보정은 NumPy 풀이가 반복법을 쓸 때도 언제나 연산자 전체를 분해하므로, 비용은 3차원 희소
LU처럼 늘어납니다. 대칭면 세 개로 잡은 단위 정육면체에서 평균 x 변위의 E·견인력 기울기를
구하는 시간과 최대 메모리입니다(실행마다 프로세스 하나, BLAS 스레드 하나, Linux, 15 GiB;
최대 메모리는 프로세스 전체):

| 절점(미지수) | NumPy 풀이 | JAX 기울기 | PyTorch 기울기 |
|---|---|---|---|
| 1,331 (3,993) | 0.18초, 402 MiB | 3.5초, 696 MiB | 0.61초, 501 MiB |
| 9,261 (27,783) | 1.7초, 649 MiB | 21초, 2,459 MiB | 17초, 1,956 MiB |
| 24,389 (73,167) | 3.0초, 1,144 MiB | 173초, 8,117 MiB | 169초, 6,962 MiB |
| 35,937 (107,811) | 6.6초, 1,533 MiB | 367초, 13,215 MiB | 358초, 11,450 MiB |
| 50,653 (151,959) | 11초, 2,029 MiB | 실행 안 됨: 메모리 부족 | 실행 안 됨: 메모리 부족 |
| 103,823 (311,469) | 41초, 3,832 MiB | 실행 안 됨: 메모리 부족 | 실행 안 됨: 메모리 부족 |

이 장비에서 기울기는 절점 36,000개와 51,000개 사이에서 멈추고, 거기서 반복법을 쓰는 NumPy
풀이는 멈추지 않습니다. 더 큰 모델의 미분에는 더 많은 메모리나 더 성긴 메시가 필요합니다.

2차 메시(`QuadraticMesh3D`), `bonded_interfaces`, `interface_normal_stiffness`,
`interface_tangential_stiffness`는 계속 살아 있는 값을 거부하고, `solve_thermoelasticity_3d`와
`solve_structural_modes_3d`도 그렇습니다. `youngs_modulus`와 `poisson_ratio`는 "carries no
derivative"로, 하중과 규정값은 "this computation runs on NumPy and would cut the derivative"로
거부합니다. JAX와 PyTorch 값을 한 호출에 섞거나 float32 값을 주면 `TypeError`입니다. 여기서
메시 좌표에는 미분이 없습니다([형상 미분](shape_derivative.md)은 3차원 정상 열을 다룹니다).

## 반복 solver

어떤 solver는 연립방정식을 한 번 푸는 대신 되풀이해서 해를 찾습니다. 온도 의존 Joule 풀이
(`solve_temperature_joule_heat`)는 "온도로 전도도를 구하고, 전위·열·새 온도를 구하기"를 더 바뀌지
않을 때까지 되풀이합니다. 이런 해에 붙이는 미분은 그 해가 만족하는 잔차 R(x, p) = 0의
음함수 미분이어야 합니다.

    dx/dp = −(∂R/∂x)⁻¹ ∂R/∂p

모든 미지수에 정확한 Jacobian을 쓰고 살아 있는 입력으로 전체 잔차의 Newton 한 걸음을 밟거나,
그 잔차의 adjoint(고정점 x = G(x, p)라면 수렴한 고정점의 adjoint)로 구합니다. 과도 문제는 한
단계 전체의 연립을, 고유쌍은 테두리(bordered) 연립을 씁니다. 연산자 T가 λ에 의존하면 λ 열은
T′(λ) x입니다.

수렴한 숫자에서 살아 있는 입력으로 반복 사상을 한 번 더, 또는 몇 번 더 돌려 미분을 붙이면 안
됩니다. 이완 여부와 상관없이 Picard 한 번 더, 계수나 분해를 고정한 한 번 더, 잔차 역반복 한 걸음
더가 모두 여기에 해당합니다.

그런 패스는 값은 맞고 미분은 틀립니다. 수렴한 x\*에서 x ← G(x, p)를 한 번 더 돌리면 값은
반올림만큼만 바뀌지만, 미분은 G가 p에 직접 의존하는 몫, 곧 아래 식의 첫 항만 셉니다.

    dx*/dp = (I − G_x)⁻¹ G_p = G_p + G_x G_p + G_x² G_p + …

상대 오차는 약 μ입니다. μ는 G_x의 스펙트럼 반지름, 곧 되먹임 세기이며, 반복 한 번이 오차를
얼마만큼 남기는지를 뜻합니다. k번 더 돌리면 약 μᵏ가 남습니다. 이완한 패스
x ← (1 − ω) x + ω G(x, p)는 약 1 − ω (1 − λ)만큼 틀립니다. λ는 G_x에서 절댓값이 가장 큰
고윳값(부호 포함)입니다. ω = 0.5이면 되먹임이 없어도 절반쯤 틀립니다. 값만 비교하는 시험은 이 차이를 보지
못합니다.

미분하는 solver는 이미 이 규칙을 따릅니다. 과도 열의 살아 있는 단계는 후방 오일러 전체 연립
M/Δt + K를 한 번 풀고([위](#미분을-계산하는-방법)), 도파관 모드와 상자 공진기는 테두리 고유값
문제의 Newton 한 걸음(`galerkin.core.eigen.refine`)을 밟습니다. `solve_temperature_joule_heat`는
미분하지 않습니다. 두 방법 모두 살아 있는 입력을 거부합니다([거부](#근사하지-않고-거부하는-것)).

반복 solver의 기울기 시험에는 계수가 상태에 의존하고 되먹임 μ가 시험 허용오차보다 충분히 큰
사례(예: μ ≥ 0.05)가 하나 이상 있어야 합니다. μ = 0이면 한 번 더 패스가 정확하므로 그런 시험은
실패할 수 없습니다.

## core 커널을 직접 조립하기

공개 조립 함수는 NumPy 값을 받습니다. JAX·PyTorch 계수로 조립하려면 `galerkin.core.kernels`로
요소 행렬을 만들고, `galerkin.core.forms`로 배치하고, `galerkin.core.solve`로 푸십시오. 미분은
그 풀이의 adjoint가 줍니다. `galerkin.core`도 나머지 Python API와 같은 0.x 규칙을 따릅니다
([0.x의 안정성](../../changelog.md#0x의-안정성)). 마이너 릴리스(0.1에서 0.2)에서 바뀔 수
있고, 패치 릴리스는 이를 바꾸려는 것이 아닙니다.

`forms.matrix(row_dofs, col_dofs, element, shape)`는 모양만 검사합니다. 셀→DOF 표가 2차원
정수 배열인지, 요소 행렬이 표와 맞는지만 봅니다. 표가 어느 공간의 것인지는 알 수 없습니다.
다른 공간에서 온 같은 모양의 표나, 국소 순서를 바꾼 표(삼각형 꼭짓점 순서를 돌린 표, 변위
성분을 번갈아 놓지 않고 묶어 놓은 표)도 오류 없이 받아들이고 틀린 행렬을 만듭니다. 커널마다
그 커널에 준 메시나 공간의 표를 넘기십시오.

| 커널 | 요소 모양 | 행 표 | 열 표 | 전체 모양 |
|---|---|---|---|---|
| `p1_stiffness`, `p1_mass` | (T, 3, 3) | `mesh.triangles` | `mesh.triangles` | (N, N) |
| `p1_boundary_mass(mesh, edges)` | (E_b, 2, 2) | `edges` | `edges` | (N, N) |
| `p1_load`, `p1_joule`의 하중(`forms.vector`로) | (T, 3) | `mesh.triangles` | — | (N,) |
| `tet_stiffness`, `tet_mass` | (T, 4, 4) | `mesh.tets` | `mesh.tets` | (N, N) |
| `nedelec_curlcurl`, `nedelec_mass` | (T, 3, 3) | `space.tri_edges` | `space.tri_edges` | (E, E) |
| `nedelec_grad` | (T, 3, 3) | `space.tri_edges` | `mesh.triangles` | (E, N) |
| `nedelec3d_curlcurl`, `nedelec3d_mass`, `nedelec3d_components`의 성분 | (T, 6, 6) | `space.tet_edges` | `space.tet_edges` | (E, E) |
| `nedelec3d_grad` | (T, 6, 4) | `space.tet_edges` | `mesh.tets` | (E, N) |
| `vector_p1_stiffness` | (T, 6, 6) | `galerkin.core.triangles.vector_strain`의 `dofs`(DOF 2 × 노드 + 성분) | 같은 표 | (2N, 2N) |

T는 셀 수, N은 노드 수, E는 모서리 수, E_b는 넘긴 경계 모서리 수입니다. 모서리 커널에서
`mesh`는 `space.mesh`입니다. 모서리 커널은 자기 `EdgeSpace`나 `EdgeSpace3D`의 방향 부호를
적용하므로, 모서리 표도 바로 그 공간에서 가져와야 합니다. 표와 메시 좌표는 NumPy 구조이고,
살아 있는 값이 될 수 있는 것은 계수뿐입니다.

## 근사하지 않고 거부하는 것

- 이 solver를 감싼 `jax.jit`: 검사에 구체적인 숫자가 필요합니다
  (`galerkin.core.backend.TracedValueError`). `jit` 없이 `jax.grad`와 PyTorch
  autograd는 동작합니다.
- `solve_modes`에 JAX·PyTorch `coordinate_factors`(`TypeError`): PML 늘림이나 굽힘
  좌표에 대한 미분은 제공하지 않습니다.
- JAX·PyTorch 계수를 준 `eval_edge_field_3d`(`TypeError`). 상자 길이가 살아 있으면 공진기
  필드는 기하를 통해서도 길이에 의존하는데, `result.space`는 그 기하를 숫자로 담습니다. 그래서
  살아 있는 계수만으로 계산하면 미분의 그 부분을 놓칩니다. `solve_cavity_box`는 미분 전체를
  담은 필드를 `result.mass_normalized_electric_field`로 돌려줍니다.
- forward 모드 미분(`jax.jvp`, `jax.jacfwd`)과 2차 미분.
- `jax_enable_x64`가 꺼진 JAX, 그리고 한 호출에 섞인 JAX와 PyTorch 값.
- 아직 미분하지 않는 solver는 미분을 조용히 끊지 않고 JAX·PyTorch 값을
  `TypeError`로 거부합니다. NumPy 컨테이너인 `ElementHeatSource`, `ElementConductivity`,
  `freeze_temperature`의 `TemperatureSnapshot`, 한 방향 Joule 전달(`solve_steady_joule_heat`)과
  열→역학 workflow(열 단계의 `WorkflowStageError`로 알림), 그리고 살아 있는 열 이력을 받은
  과도 역학(`TransientThermoelasticError`)이 거부합니다. `solve_material_cavity_box`,
  모드 좌표 함수(`mode_coordinates`, `scalar_coordinate_system`,
  `solve_scalar_coordinates`), `assemble_mode_system`(`solve_modes`는 미분합니다),
  `solve_dirichlet`, `l2_error`, `radial_pml_coeffs`(그 `k`, `r0`, `d`, `sigma_max`; PML
  매개변수에 대해 미분하는 solver는 없습니다), 그리고
  [`galerkin.mode_overlap`](mode_overlap.md)의 모드 후처리(전력, 중첩, 정규화, 결합
  효율, 구속)도 거부합니다. JSON 문서와 명령행은 NumPy로
  돕니다.
- `solve_temperature_joule_heat`는 어느 방법이든 입력에 JAX·PyTorch 값이 있으면 무엇을
  복사하거나 풀기 전에 `TypeError`를 냅니다. 영역 표와 `{node: volts}`, `{tag: (h, ambient)}`
  같은 경계 표 안의 값도 마찬가지입니다. 콜백은 반복 안에서만 돌므로, 콜백이 돌려준 살아 있는
  값은 그 `TypeError`를 원인으로 가진 `JouleConvergenceError`로 나옵니다. 전도도 콜백
  `ConductivityModel.evaluate`와 `derivative`, 그리고 `inward_heat_flux`, `convection`,
  `inward_current_density`에 준 경계 콜백이 그렇습니다. 이런 solver에 필요한 미분은
  [반복 solver](#반복-solver)를 보십시오.

## 한계

- 낮은 수준 조립 함수(`galerkin.assembly`, `assembly3d`, `edge`, `edge3d`)는 살아 있는
  값을 `TypeError`로 거부합니다. 이 함수들이 쓰는 core 커널을 직접 조립하면 값이 살아 있지만,
  `forms.matrix`는 모양만 검사하므로 DOF 표는 호출하는 쪽이 책임집니다
  ([core 커널을 직접 조립하기](#core-커널을-직접-조립하기)).
- JAX에서 특이한 희소 연립방정식은 풀이의 host callback 안에서 실패합니다. solver가
  `ValueError`를 내기 전에 JAX가 callback의 traceback(`jax.pure_callback failed`)을
  기록합니다. PyTorch는 아무것도 출력하지 않습니다.
- 살아 있는 입력에서는 `joule_power_per_depth`와 `inward_electric_power_per_depth`가
  Python float 대신 그 라이브러리의 0차원 배열이며, 결과 배열을 읽기 전용으로
  만들지 않습니다.
- CPU에서만 시험했습니다. 정적 데이터는 CPU 텐서로 올리며, 다른 PyTorch 장치의
  텐서는 지원하지 않습니다.

## 검증

`tests/galerkin/test_steady_gradients.py` (2026-10-26, Linux, NumPy 2.5, JAX 0.12.0.1,
PyTorch 2.14.1 CPU):

- JAX와 PyTorch의 모든 결과 필드가 NumPy 풀이와 상대 1e-12로 맞습니다.
- P1이 정확한 경우의 닫힌 식: Dirichlet–대류 슬래브 오른쪽 온도의 k, h, 두 온도에
  대한 미분과, 직렬 두 도체 Joule 전력의 두 전도도와 두 전압에 대한 미분이 상대
  1e-10으로 맞습니다.
- 살아 있는 입력의 종류마다 NumPy 풀이의 중심차분과 맞습니다. 영역표, 열원·경계
  콜백, 그리고 살아 있는 기준 전위를 쓰는 전류 구동 성분을 포함합니다.

`tests/galerkin/test_transient_gradients.py`(같은 날짜와 버전):

- JAX와 PyTorch의 모든 이력이 NumPy 실행과 상대 1e-12로 맞습니다.
- 단열 물체에 균일한 초기 온도와 열원을 주면 backward Euler가 T0 + Q t / c를 정확히
  재현합니다. 마지막 온도와 그 k, c, Q, T0 미분이 1e-10으로 맞습니다.
- k, c, Q, Dirichlet ramp, 초기 온도장, 그리고 k·c·Q 영역표의 미분이 NumPy 실행의
  중심차분과 맞습니다.
- 4단계에서 `checkpoint_every` 1과 3이 전 단계 보관과 같은 값(1e-14)과 기울기(1e-12)를
  냅니다.

`tests/galerkin/test_mechanics_gradients.py`(같은 날짜와 버전):

- 탄성과 열탄성의 모든 필드가 JAX와 PyTorch에서 NumPy와 1e-12로 맞습니다. 스칼라·영역
  재료, 평면변형률·평면응력 모두입니다.
- P1이 정확히 재현하는 닫힌 식과 1e-10으로 맞습니다. 끝단 견인력을 받는 평면응력 막대
  (u = sigma L / E, 옆 방향 -nu sigma H / E)의 E, nu, sigma 미분과, 자유 열팽창
  (u = alpha (T - Tref) L)의 Tref, alpha, E 미분입니다.
- E, nu, Dirichlet 변위, 체적력·견인력 콜백과 상수, 영역표, 그리고 열탄성의 Tref와
  alpha 미분이 중심차분과 맞습니다.

`tests/galerkin/test_elasticity3d_derivatives.py`(2026-12-08, Linux, NumPy 2.5.4, SciPy 1.18.1,
JAX 0.12.0.1, PyTorch 2.14.1 CPU; 기준은 구현을 돌리기 전에 등록):

- 대칭면 세 개로 잡아 P1이 정확한 1 × 0.2 × 0.2 m 막대(20 × 4 × 4 칸; 축소 계의 1-노름 조건수
  추정 6.1e3): 끝단 견인력에서 끝·옆 방향 변위, 반력과 그 E, ν, σ 미분이 δ = σL/E, −νσw/E,
  −σA와 1e-10으로 맞습니다(측정 7e-15). 끝단 규정 변위 d에서 R = EAd/L과 그 E·d 미분, 체적력에서
  반력 −bV와 그 미분도 맞습니다. 정확히 0인 미분은 자기 크기의 1e-10 안에 있습니다.
- 살아 있는 입력 아홉 개(영역별 E와 ν, 체적력 세 성분, 끝단 견인력, 규정 변위)의 두 영역 막대에서
  가중 변위 합과 전체 x 반력: Richardson 차분과 1e-8 안(측정 5.1e-11, 3.6e-11); 가중 합의 E·ν
  중심차분 오차 차수 2.000 ± 0.001; 하중의 차분은 모든 간격에서 반올림 안. **등록대로는 미달:**
  전체 x 반력의 차수입니다. 거기서 E·ν는 잴 수 있는 차수를 남기지 않았고, 그 실행은 나머지 입력을
  평가하지 않았습니다.
- JAX와 PyTorch의 모든 필드가 NumPy와 1e-12로 맞습니다(측정 1.4e-14).
- adjoint 대 직접법(단위 항 강성 행렬과 닫힌 식 ∂μ/∂E, ∂μ/∂ν, ∂λ/∂E, ∂λ/∂ν, 접선 계는 SciPy로
  풂): 가장 큰 성분의 1.8e-14. JAX 대 PyTorch: 가중 합에서 8.6e-20. 전체 x 반력에서는 **등록대로는
  미달:** 가장 큰 성분의 2.5e-7입니다.
- 한계: 전체 x 반력의 E·ν 미분은 평형상 0입니다(작용 x 힘 합의 음수이므로). 계산하면 정확한 0이 아니라
  반올림 수준의 값으로 나옵니다.
- ν = 0.49(보고만)에서 견인력 막대의 닫힌 식이 1e-12로 맞습니다.
- 위에 적은 거부는 문구를 유지합니다.

`tests/galerkin/test_mode_gradients.py`(2026-10-27, Linux, NumPy 2.5, JAX 0.12.0.1,
PyTorch 2.14.1 CPU):

- JAX와 PyTorch의 `n_eff`, `et`, `ez`가 NumPy와 1e-12로 맞습니다. 실수 도파관, 손실
  코어, 복소 좌표 인자(늘린 4분의 1 영역과 굽힘 같은 h) 모두입니다.
- 균일하게 채운 PEC 도파관에서는 이산화가 (k0 n_eff)² = k0² ε μ − kc²를 지키고 kc는
  메시로만 정해집니다(1e-11로 확인). 세 모드의 ε, μ, k0 미분이 μ/(2 n_eff),
  ε/(2 n_eff), kc²/(k0³ n_eff)와 1e-9로 맞습니다.
- n_eff(실수부·허수부), 게이지에 무관한 비율 |ez|²/|et|², 돌려준 게이지의 `ez` 성분
  하나가 코어·클래딩 굴절률, μ, k0, 코어 손실에 대해 NumPy 풀이의 중심차분과 맞습니다.
  요소별 ε·μ 배열은 방향 차분과 비교합니다.
- 정사각형 대칭을 가진 메시 위 정사각 도파관: 축퇴한 기본 모드 쌍은 경고와 NaN 미분을
  내고, 같은 호출의 축퇴하지 않은 모드는 중심차분과 맞습니다. 쌍의 한쪽만 돌려주는
  `num_modes=1`에서도 그 모드는 경고와 NaN을 냅니다.

`tests/galerkin/test_cavity_gradients.py`(같은 날짜와 버전):

- JAX와 PyTorch의 주파수, 고유값, 모서리 계수, 중심 필드, 잔차가 NumPy와 1e-12로 맞습니다.
  밀집(자유 모서리 43개)과 반복(291개) 고유값 풀이 경로 모두입니다.
- 이산화가 정확히 지키는 항등식 Σ_a L_a ∂λ/∂L_a = −2λ(주파수는 −f)가 네 모드에서
  1e-12로 맞습니다.
- 고유값, 주파수, 모서리 계수, 필드 양의 세 길이에 대한 미분이 두 경로 모두에서 NumPy
  풀이의 중심차분과 맞습니다. 숫자 둘 옆에 살아 있는 길이 하나를 준 경우도 맞습니다.
- 단면이 정사각형인 상자: 축퇴 쌍은 경고와 NaN을 내고, 단순한 기본 모드는 중심차분과
  맞으며, `mode_count=1`로 잘린 쌍도 경고와 NaN을 냅니다.

`tests/galerkin/test_edge_field_gradients.py`(2026-10-29, Linux, NumPy 2.5, JAX 0.12.0.1,
PyTorch 2.14.1 CPU):

- JAX·PyTorch dofs로 계산한 `eval_edge_field`가 실수·복소 dofs 모두에서 NumPy 계산과
  1e-12로 맞고, float32·complex64 dofs는 float64·complex128로 계산합니다.
- |E|² 가중합의 미분이 dofs의 모든 실수부·허수부에 대해 NumPy 계산의 중심차분과
  1e-6으로 맞습니다.
- 살아 있는 코어 유전율로 푼 도파관 모드를 `eval_edge_field(space, et[0])`에 넣어 얻은
  게이지 무관 비율 Σ w|E_t|² / Σ |E_t|²의 미분이 NumPy 풀이의 중심차분과 1e-6으로 맞습니다.
- `jax_enable_x64`가 꺼진 JAX와, 길이가 모서리 수와 다른 dofs는 `ValueError`로 거부합니다.

adjoint 풀이 자체는 `tests/galerkin/test_core_solve.py`에서 각 라이브러리가 밀집
`linalg.solve`를 자동미분한 값과, 중심차분과 비교합니다.
