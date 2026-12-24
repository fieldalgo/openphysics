# 3D 비정상 유체–구조 연성

[English](../../../../../packages/galerkin/fsi3d_transient.md) | **한국어**

`galerkin.fsi3d_transient`는 고체와 함께 움직이는 격자 위 [`galerkin.transient_navier_stokes3d`](transient_navier_stokes3d.md)의
비정상 비압축성 유동과, 곧은 변 P2 사면체 위 동적 St. Venant–Kirchhoff 고체를, 유체와 고체 영역을 함께 가진 하나의
맞물린 사면체 격자 위에서 SI 단위로 연성합니다. [2D FSI](fsi.md)의 비정상 연성에 해당하는 3D 기능이며, 시간 적분과
연성이 같습니다. 영역 처리, 경계면, 격자 움직임은 [정상 3D FSI](fsi3d.md)의 것을 다시 씁니다.
`solve_st_venant_kirchhoff_dynamic_3d`는 동적 고체만 풉니다. 문서 타입은 없습니다.

```python
import numpy as np
from galerkin.fsi3d_transient import solve_transient_fsi_3d

# mesh: "fluid"와 "solid" 영역을 가진 Mesh3D(예: meshine.extrude와 galerkin.from_mesher);
# 여기서는 뒷면이 고정된 탄성 블록 x < 0이 미끄럼 벽 덕트 속 유체 기둥을 밉니다
slip = {"y0": (None, 0.0, None), "y1": (None, 0.0, None), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
result = solve_transient_fsi_3d(
    mesh, mass_density=1.0, dynamic_viscosity=0.047, prescribed_velocity=slip,      # 출구에는 데이터가 없습니다
    youngs_modulus=1e3, poisson_ratio=0.3, solid_mass_density=1.0,
    prescribed_displacement={"back": (0.0, 0.0, 0.0), **slip}, time=0.004 * np.arange(131),
    initial_displacement=u0, spectral_radius=0.8, consistent_start=True)
face = np.asarray(result.solid_displacement)[:, nodes_on_face, 0].mean(axis=1)
```

## 방정식

- 유체, 움직이는 유체 영역에서(임의 Lagrange–Euler, 비보존형): ρ ∂u/∂t|_X + ρ ((u − w)·∇)u − ∇·(2μ ε(u)) + ∇p = 0,
  ∇·u = 0. w는 격자 속도입니다.
- 고체, total Lagrangian: ρ_s ü − Div P = 0, P = F S, St. Venant–Kirchhoff S = λ tr(E) I + 2μ_s E. Green–Lagrange
  변형률은 변위 기울기 H로 E = ½(H + Hᵀ + HᵀH)로 만듭니다.
- 경계면: 유체 속도는 움직이는 경계면의 속도와 같고, 경계면은 고체와 함께 움직이며, 유체의 견인력이 고체에 걸립니다.

## 이산화와 풀이

- **요소.** 유체는 움직인 유체 꼭짓점의 P2 들어올림(곧은 변) 위 Taylor–Hood P2/P1, 고체는 그 영역의 곧은 변
  `QuadraticMesh3D` 위 P2 변위입니다.
- **유체 스텝.** 움직인 격자에서 절점 값의 BDF2(첫 스텝은 후진 오일러)이며, 이력은 스텝 사이에 유지합니다. 모든 행렬은
  새 배치에서 조립합니다. 꼭짓점의 격자 속도는 같은 방식의 위치 차분이며(첫 스텝은 후진 오일러), 움직이지 않는
  꼭짓점의 속도가 정확히 0이 되도록 차분으로 씁니다. 변 중점은 두 끝 꼭짓점의 평균입니다. 대류 속도는 u − w입니다. 각
  스텝은 정확한 야코비안의 Newton 방법으로 정규화 잔차 1e-10까지 최대 10번 풉니다. 각 풀이는 희소 LU와 세분화 두 번이며,
  유동 미지수는 최대 300,000개입니다.
- **고체 스텝.** Newmark 평균 가속도(`spectral_radius=None`) 또는 ρ∞ = `spectral_radius`의 일반화 알파(Chung과 Hulbert
  1993): α_m = (2ρ∞ − 1)/(ρ∞ + 1), α_f = ρ∞/(ρ∞ + 1), γ = ½ − α_m + α_f, β = ¼(1 − α_m + α_f)². 유체의 힘을 포함한 외력은
  n+1−α_f에서 섞습니다. 정확한 접선 행렬, 일관 P2 질량, 2D 고체의 정지 규칙(가장 큰 자유 잔차가 힘 크기의 1e-10, 또는
  반올림되는 크기의 1e3 ε)을 씁니다. 고정 변위 성분은 시간에 따라 일정합니다.
- **경계면 힘.** 스텝의 이산 운동량 잔차를 관성(새 질량 행렬 위 절점 속도의 BDF 차분)과 대류 속도 u − w와 함께 유체의
  경계면 P2 절점에서 잽니다. 처방 속도 면에도 놓인 경계면 절점에서는 그 면의 몫(고정하는 성분에서 그 면의 이산 견인력
  적분)을 [정상 3D FSI](fsi3d.md)처럼 뺍니다. 견인력의 하중은 나머지 하중과 함께 빠집니다.
- **전달.** 유체의 경계면은 고체 경계면 꼭짓점의 선형 보간을 따르고(그 P2 격자가 움직인 꼭짓점의 들어올림), 유체의
  경계면 P2 힘은 각각 같은 자리의 고체 P2 절점에 걸립니다(기본값, 2D와 정상 3D와 같음). `straight_interface=True`는 고체
  경계면의 모든 변 중점을 현에 묶습니다. 세 성분 모두 u_m = (u_a + u_b)/2입니다. 고체는 축소 좌표 x = P q + c에서 풀고
  (질량, 접선, 하중을 같은 P로 줄이고, 유체의 힘은 Pᵀ로), 시작 상태는 묶기에 투영합니다. 묶으면 고체의 경계면은 유체의
  경계면과 정확히 같이 움직입니다.
- **격자 움직임.** 정상 3D FSI의 확장(성분마다 P1 Laplace 문제, 요소 강성은 기본값 1/부피 또는 균일)을 반복마다 기준
  격자에서 풉니다. 미끄럼 평면에서 비워 둔 성분은 확장에서도 자유입니다.
- **연성.** 고체 경계면 꼭짓점의 변위 d에 대한 분할 Dirichlet–Neumann 반복이며, `solve_transient_fsi_2d`와 같습니다.
  1. 예측은 첫 스텝에서 d + Δt v, 그 뒤 d + Δt (3vⁿ − vⁿ⁻¹)/2이며, 고체 속도로 셉니다.
  2. d가 유체 격자를 움직이고, 경계면 속도를 격자 속도로 두고 유체 스텝을 풀며, 그 경계면 힘이 고체에 걸리고, 고체
     스텝이 새 경계면 변위를 줍니다.
  3. IQN-ILS(이 스텝과 지난 `reuse_steps` 스텝의 열, 미지수 수 이하, QR 필터 1e-3, 열이 없으면 완화 0.1) 또는
     Aitken(0.5에서 시작)이 d를 고칩니다.
  4. d의 변화가 그 크기의 `relative_tolerance`(1e-6) 이하이거나 유체 크기의 1e-14 이하이면 스텝을 멈춥니다. 한 시도에서
     `iteration_limit`(100)번 갱신해도 안 되면 `FsiConvergenceError`를 냅니다.
- **재시작.** 두 반복 사이에 경계면 잔차가 열 배 넘게 커지거나, 유체나 고체 시도가 실패하거나, 움직인 유체 격자가
  사면체를 뒤집으면, 그 시도를 열 없이 완화 0.1로 예측에서 다시 시작합니다. 스텝마다 최대 `restarts`(2)번입니다. 마지막
  재시작 뒤의 실패나 예측 자체의 실패는 스텝, 시각, 원인을 밝힌 `FsiConvergenceError`를 냅니다. 재시작이 없으면 결과는
  `restarts=0`과 비트까지 같습니다. 이 규칙이 실패하는 곳은 [재시작 트리거](#재시작-트리거)를 보십시오.
- **시작.** `consistent_start=False`는 고체 자신의 하중과 평형인 가속도에서 시작합니다(time[0]에 유체 힘 없음).
  `consistent_start=True`는 time[0]의 연성 가속도를 풉니다. 경계면에서 보간한 경계면 가속도와 같은 시작 격자 위 유체
  가속도와 그 힘을 고체 가속도와 함께 IQN-ILS로 `relative_tolerance`까지 반복합니다. 일반화 알파에서는 시작의 유체 힘이
  고체의 이전 수준 힘이 됩니다. time[0]에 경계면이 정지해 있어야 합니다.

## 입력

| 인수 | 뜻 |
|---|---|
| `mesh` | 정확히 `fluid_region`과 `solid_region`("fluid", "solid") 영역을 가지고 모든 외부 면에 태그가 붙은 `galerkin.Mesh3D` |
| `mass_density`, `dynamic_viscosity` | 유체 상수 > 0 |
| `prescribed_velocity` | 유체 외부 면 태그의 `{tag: value}`: 자유 성분에 `None`을 둔 3-벡터, 또는 `(points, t)` 함수; 유체 태그 하나는 법선 속도를 비워 두어야 합니다 |
| `traction` | 유체 면의 `{tag: value}`: 견인력 σn(Pa), 3-벡터 또는 `(points, t)` 함수 |
| `youngs_modulus`, `poisson_ratio`, `solid_mass_density` | St. Venant–Kirchhoff 고체의 상수 |
| `prescribed_displacement` | 고체 외부 면 태그의 `{tag: (u_x, u_y, u_z)}`(m), 자유 성분은 `None`; 시간에 따라 일정 |
| `time` | (S+1,) 균일한 시각(s) |
| `initial_velocity` | 유체의 P2 절점 (N_f + E_f, 3) 배열(기본값 0) |
| `initial_displacement`, `initial_solid_velocity` | 고체 영역 `QuadraticMesh3D`의 P2 절점(`galerkin.fsi3d.region_submesh_3d`의 번호)에서의 (N_s + E_s, 3) 배열(기본값 0); 유체 격자는 초기 경계면 변위의 확장에서 시작합니다 |
| `coupling` | "iqn-ils"(기본값) 또는 "aitken" |
| `relative_tolerance`, `iteration_limit`, `reuse_steps`, `restarts` | 1e-6, 100, 8, 2 |
| `mesh_stiffness` | "volume"(기본값) 또는 "uniform" |
| `spectral_radius` | None(Newmark) 또는 [0, 1]의 ρ∞(일반화 알파) |
| `consistent_start`, `straight_interface` | False, False |
| `factorization_reuse` | None(기본값), "step" 또는 "carried"; [분해 재사용](#분해-재사용)을 보십시오 |
| `restart_trigger` | "step-growth"(기본값) 또는 "secant-growth"; [재시작 트리거](#재시작-트리거)를 보십시오 |

거부(ValueError): `solve_fsi_steady_3d`가 거부하는 것(공유 경계면 없음, 셋째 영역, "interface"라는 태그, 갇힌 유체,
잘못된 영역의 태그), 균일하지 않은 시간 격자, 유동 미지수 300,000개 초과, time[0]에 경계면이 움직이는
`consistent_start=True`, 확장이 유체 사면체를 뒤집는 초기 변위, 처방 속도 면 위에서 그 면의 속도와 다르게 움직이는
경계면 절점. 실패한 스텝은 `FsiConvergenceError`를 내며, 뒤집힌 움직인 사면체는 그 번호를 밝힙니다. 움직인 유체
사면체가 기준 부피의 0.3 아래로 눌리면 끝에 경고하고(`UserWarning`), 묶기는 젖은 고체 면의 종횡비(가장 긴 변 대 가장
짧은 변)가 2를 넘으면 2D처럼 경고합니다.

`solve_st_venant_kirchhoff_dynamic_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, time,
prescribed_displacement, initial_displacement=None, initial_velocity=None, force=None, spectral_radius=None)`는
`QuadraticMesh3D` 위 고체만 일정한 절점력으로 풉니다.

## 결과

`TransientFsi3DResult`는 모든 시각에서 다음을 가집니다. `time`; 유체의 `node_coordinates`와 `mesh_velocity`(꼭짓점),
`fluid_velocity`(P2 절점), time[k+1]의 `pressure[k]`; 고체의 `solid_displacement`와 `solid_velocity`; `fluid_mesh`,
`fluid_edges`, `solid_mesh`와 절점 대응; 고체와 유체의 경계면 P2 절점(`interface_nodes`, `fluid_interface_nodes`)과 모든
스텝의 유체 `interface_force`; 스텝마다 `coupling_iterations`, `coupling_histories`, `coupling_restarts`, consistent
start의 `start_iterations`; 에너지 `solid_kinetic_energy`, `solid_strain_energy`, `fluid_kinetic_energy`(J)와 일률
`viscous_dissipation`(∫ 2μ ε:ε), `outflow_kinetic_flux`(처방 속도가 없는 면의 ∫ ½ρ|u|² u·n), `interface_power_solid`(경계면
힘 곱하기 고체 속도), `interface_power_fluid`(같은 힘 곱하기 그곳의 유체 격자 속도)(W); `smallest_volume_ratio`. 고체의
경계면 중점이 현을 벗어나면 두 경계면 일률이 갈라집니다([한계](#한계)를 보십시오).
`StVenantKirchhoffDynamic3DResult`는 변위, 속도, 운동·변형 에너지와 이차 에너지 ½vᵀMv + ½uᵀK₀u를 가집니다.

## 검증

사례, 기준값, 예측은 3D 비정상 연성 실행 전에 등록했고 그 뒤 기준값을 바꾸지 않았습니다. 실패한 기준은 수치와 함께
굵게 표시하고, 그 시험은 수치를 기록하되 기준을 단언하지 않습니다. 단위 기준(기본 시험 실행,
`tests/galerkin/test_fsi3d_transient.py`):

| 검사 | 등록 기준 | 측정값 | 판정 |
|---|---|---|---|
| U-dyn, 진동수: P2 외팔보 1 × 0.1 × 0.1 m(Kuhn 셀 10 × 2 × 2, 고정)를 가장 큰 변형률 1e-6의 첫 모드에서 놓음, 주기당 200스텝 Newmark | 같은 격자와 질량의 `solve_structural_modes_3d`와 1e-3 안 | 8.2e-5 | 충족 |
| U-dyn, 에너지: 같은 실행, 100스텝 | 이차 에너지 ½vᵀMv + ½uᵀK₀u가 1e-8까지 일정 | 5.7e-8; St. Venant–Kirchhoff 에너지 W + ½vᵀMv는 9.1e-12까지 일정 | **등록, 미충족**(5.7e-8): 이차 에너지는 비선형 고체의 불변량이 아니며, 그 변화는 변형률 크기입니다 |
| U-ga: 일반화 알파, ρ∞ = 0.8, 주기당 20스텝, 3주기 | 극대에서 잰 주기당 진폭 비가 방식의 닫힌 형식 스펙트럼 반지름과 2 % 안 | 0.999869 대비 0.999800(7e-5) | 충족; 주기당 손실로 읽으면 극대는 1.31e-4 대비 2.0e-4로 포물선의 진폭 오차 안입니다; 모드 신호에 맞춘 스텝 근(사후)은 1.29804e-4 대비 1.29805e-4 |
| U-gcl: 열린 출구를 가진 2 × 2 × 2 Kuhn 정육면체에서 균일 유동 (1, 0.5, 0.25), 내부를 0.05 sin(2πt) a(x)로 움직임, BDF2 20스텝 | 1e-12까지 균일 | 6.0e-15 | 충족 |
| U-tie: 무작위 장에서 F·(Pv) = (PᵀF)·v; PᵀKP 대칭; PᵀMP 양정치 | 1e-12; 1e-13; > 0 | 2.4e-17; 3.2e-17; 최소 고윳값 1.5e-4 | 충족 |
| U-tie: 균일 압력 아래 일축 변형률 탄성 블록, 묶기로 | St. Venant–Kirchhoff 닫힌 형식과 1e-6 안 | 7.5e-12 | 충족 |
| U-M3q: 아래 마개 기둥, Δt 0.004, 6스텝, 묶기와 묶지 않음 | 모든 스텝의 면 변위가 방식의 1자유도 축약과 d(0)의 1e-4 안 | 묶지 않음 3.51e-4, 묶기 2.89e-4 | **등록, 미충족**(3.51e-4, 2.89e-4): 축약은 블록의 질량을 면에 모읍니다. 질량이 분포한 P2 막대를 같은 방식으로 풀면 축약과 2.8e-4 다르고(막대를 세분하면 3.1e-4), 묶은 실행은 그 막대와 약 1e-5까지 같습니다. 묶지 않은 실행에는 약 1e-4의 교대 중점 모드가 더해집니다([한계](#한계)) |
| R6-s: 네 옆면이 자유인 고체가 no-slip 벽과 속도 0 유입면 옆에 있고, 유체는 출구 압력 p = 0.01 Pa에서 정지, 첫 연성 반복의 하중 | 모든 절점과 성분에서 면 위 p의 일관 하중과 1e-10 p·A 안 | 5.4e-17 p·A(합 −1.0 p·A) | 충족 |
| N, 거부: 경계면이 움직이는 consistent start, 균일하지 않은 시간 격자, 갇힌 유체, 셋째 영역, "interface" 태그, 움직인 격자의 뒤집힌 사면체 | 각각 이름 있는 오류로 거부(뒤집힘은 스텝과 사면체를 밝힌 `FsiConvergenceError`) | 등록대로 | 충족 |
| N, 결정성: U-M3q 두 번; restarts 2와 0의 U-M3q | 비트 일치; 재시작이 없으면 비트 일치 | 비트 일치; 비트 일치(묶지 않음, 재시작 없음) | 충족 |

**마개 기둥.** 롤러 위, 뒷면이 고정된 탄성 블록(ρ_s 1, E 1e3, ν 0.3, 두께 0.1 m)이 미끄럼 벽과 견인력 없는 출구를 가진
1 × 1 m 덕트 속 유체 기둥(ρ_f 1, 길이 10 m)을 밉니다. 연속체 해는 1차원이고 감쇠가 없습니다: (kl) tan(kl) =
ρ_s l/(ρ_f L), f = 5.82967548 Hz. 블록은 균일 압력 0.01 Pa 아래 정적 상태에서 `consistent_start=True`, ρ∞ = 0.8로
놓입니다. 이 사례의 연성 기준(닫힌 형식과 축약 방식 대비 진동수, 시간 차수, 에너지, 격자 독립, 1차원성, 묶기 대
묶지 않음, 반복 수), 한 층으로 돌출한 2D FSI의 판 공동(에너지와 2D 비교), 정지에서 출발해 닿는 [정상 3D FSI](fsi3d.md)의
정상 덕트에 대한 기준은 기준값과 함께 등록되어 있으며, 결과는 나오는 대로 여기에 더합니다.

## 재시작 트리거

재시작 규칙은 2D와 같습니다. 두 반복 사이에 경계면 잔차가 열 배 넘게 커지면 시도를 다시 시작합니다. 부가 질량이 큰
사례에서는 재시작 없는 IQN-ILS 반복이 회복하는 반복점에서도 이 규칙이 발동합니다. 2D에서 진동 채널의 블록은 ρ∞ 0.8,
Δt 0.002에서 재시작 2번 뒤 스텝 2에서 실패하고(14.2배 증가), Δt 0.001에서는 스텝 1에서 실패합니다(12.7배). 그런데
`restarts=0`이면 둘 다 끝까지 갑니다. 그 증가는 잔차가 약 세 자릿수 떨어진 뒤에 오므로 여전히 처음 값보다 훨씬
작습니다. 시도의 첫 잔차의 100배를 넘는 증가, 또는 바닥값 위 두 번 이어진 증가에서만 재시작하는 규칙을 2D 사례에서
시험했으나 채택하지 않았습니다. 재시작 없는 반복이 수렴하는 스텝에서 Δt 0.002와 Aitken으로 재시작하거나 실패했기
때문입니다. 그래서 3D 연성도 2D 규칙을 쓰고, 다음 한계를 함께 가집니다.

- Δt 0.002 이하의 마개 기둥은 2D처럼 첫 스텝들에서 트리거로 실패할 것으로 봅니다.
- Δt 0.004에서 묶은 마개 기둥은 첫 6스텝 안에 한 번 재시작하고(U-M3q, 스텝 2) 수렴합니다.
- `restarts=0`은 안전장치를 끕니다. 그때 끝까지 간 실행에는 재시작이 잡았을 넘침(2D에서 갱신의 3배나 30배로 넣은
  넘침)에 대한 보호가 없습니다.

그곳에서 재시작이 도움이 안 되는 이유: IQN-ILS 열이 없는 시도(유지한 열이 없는 스텝의 첫 시도와 모든 재시작)는 첫 갱신을
고정 완화 0.1로 하며, 기울기 J인 경계면 사상에서 잔차가 약 |1 + 0.1 (J − 1)|배 바뀝니다. 가벼운 고체에 무거운 유체가 닿으면
J가 크고 음수이므로(마개 기둥, Δt 0.002와 0.001에서 약 −134에서 −310) 그 배수가 10을 넘고, 재시작은 같은 갱신을 비트까지
되풀이합니다. 증가로 실패하면 시도의 첫 두 반복점으로 추정한 기울기를 밝힙니다. `restart_trigger="secant-growth"`는 잔차가
시도의 첫 잔차보다도 클 때만 열 배 증가로 재시작하고, 완화한 첫 갱신 뒤의 반복점에서는 판정하지 않습니다. 아직 검증하지
않은 선택지이며 기본값은 "step-growth"입니다.

## 분해 재사용

스텝의 대부분은 유체의 선형 풀이이며, 모든 연성 반복의 모든 Newton 풀이가 새 행렬을 분해합니다.
`factorization_reuse`는 그 사이에 희소 LU를 유지합니다.

- "step": 시간 스텝마다 한 번 분해합니다. 스텝의 첫 유체 풀이에서 만들고, 모든 연성 반복의 뒤따르는 Newton 풀이가 다시
  씁니다.
- "carried": 분해를 스텝 사이에도 이어 쓰며, Newton 반복 한 번이 유체의 정규화 잔차를 0.1배까지 줄이지 못하거나, 한
  풀이가 세분화 풀이를 5번 넘게 쓰거나, 재시작할 때 새로 분해합니다.

유지한 LU는 선형 풀이에만 씁니다. 각 풀이는 현재 행렬에 대해 잔차가 항 크기의 1e-12 이하가 될 때까지 세분화합니다(재사용이
없을 때처럼 새 반복점에 대한 계입니다). 세분화 풀이 20번으로 닿지 못하면 새로 분해합니다. 유체의 Newton 정지 판정은
그대로이며, 비선형 잔차는 반복점마다 새로 계산합니다. 그래서 재사용한 실행은 재사용하지 않은 실행과 세분화 풀이의 반올림만큼,
많아야 연성 허용오차 수준으로 다르고, `factorization_reuse=None`이면 아무것도 바뀌지 않습니다. 6스텝 마개 기둥에서 면 변위는
그 크기의 4.4e-12("step")와 2.8e-12("carried")만큼 다르고, 모든 스텝의 연성 반복 수가 같으며, 분해는 6번과 2번입니다.

## 비용

한 스레드에서 쟀습니다(Linux, OMP_NUM_THREADS=1, 프로세스 하나). 6스텝 마개 기둥(유동 미지수 611개, 스텝당 연성 반복
2–15번)은 약 5초, `tests/galerkin/test_fsi3d_transient.py`는 약 46초 걸립니다. 스텝 비용은 연성 반복의 비용이며, 반복마다
유체 스텝 하나(Newton 풀이마다 희소 LU 하나)와 고체 스텝 하나입니다. 유체가 대부분을 차지합니다.

## 한계

- **기본(묶지 않은) 전달은 중점 모드를 키웁니다.** 유체는 고체 경계면의 꼭짓점만 보는데, 고체의 P2 경계면 중점은 유체의
  중점 힘을 받습니다. 그 힘이 변의 휨에 하는 일은 유체 쪽 짝 없이 고체로 들어갑니다. 2D에서는 이 때문에 판 공동의 연성
  에너지가 임계 Δt(권장 설정에서 0.00125) 아래에서 커지고, Δt 0.004의 마개 기둥에서는 묶지 않은 실행에 면 변위의 약
  1e-4인 꼭짓점–중점 교대 모드가 나타나며 묶은 실행에는 없습니다. 기본(묶지 않은) 전달에서는 판 공동의 연성 에너지가
  Δt 0.00125에서 커질 것으로 보며, 묶기 선택이나 더 큰 스텝으로 피합니다. Δt를 줄일 때는 두 경계면 일률
  (`interface_power_solid` 대 `interface_power_fluid`)을 확인하십시오.
- **묶기는 성긴 젖은 고체를 딱딱하게 합니다.** 2D에서 모든 변이 젖은 판은 묶기로 22 % 더 딱딱했고, 정사각 셀에서는
  두께 방향 요소 넷일 때 0.6 %였습니다. 젖은 고체 면의 종횡비가 2를 넘으면 경고합니다.
- 작은 스텝의 부가 질량 사례는 [재시작 트리거](#재시작-트리거)를 보십시오.
- 이차 에너지 ½vᵀMv + ½uᵀK₀u는 한 주기에 변형률 크기만큼 변합니다(U-dyn). 실행의 에너지는 결과가 주는 St.
  Venant–Kirchhoff 에너지로 판단하십시오.
- consistent start는 time[0]에 경계면이 정지해 있어야 합니다. 고체의 고정 변위는 시간에 따라 일정하고, 유체에 체적력이
  없고, 유체와 고체 영역은 하나씩이며, 유동 풀이는 "direct"만(미지수 300,000개까지), Newton 풀이마다 새로 분해합니다.
- 유체의 경계면 변은 곧고 고체의 것은 P2입니다. 묶지 않으면 두 중점이 변의 휨만큼 다를 수 있습니다.
- 연성은 분할 방식이며 부가 질량 비가 스텝의 반복 수를 정합니다. 작은 스텝에서 부가 질량이 강하게 지배하는 사례는
  재시작을 꺼야 하거나(위) 실패할 수 있습니다.
