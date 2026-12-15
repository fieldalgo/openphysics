# 공간 쉘

[English](../../../../../packages/galerkin/shell.md) | **한국어**

`galerkin.shell.solve_shell`은 중립면을 3D 평면 삼각형으로 메시한 얇은 등방 쉘의 굽힘과
면내 변형을 풉니다. 원통, 구, 지붕, 접힌 판 등입니다. 꼭짓점과 변 중점마다 전역 축의 변위와
회전 벡터가 있습니다. 하중은 압력, 표면 견인력, 집중하중이고, 지지는 태그 붙은 변이나
꼭짓점의 성분을 고정합니다. `solve_laminated_shell`은 대신 등방·직교 이방 층 적층과 온도 하중을
받습니다([적층 쉘](#적층-쉘)).

```python
import numpy as np
from galerkin.mesh import parametric_shell_mesh
from galerkin.shell import solve_shell

# 반지름 1 m, 길이 1 m 반원통의 4분의 1, 축은 x
mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                             u_range=(0.0, 1.0), v_range=(0.0, np.pi / 2), nx=32, ny=32)
result = solve_shell(mesh, youngs_modulus=200e9, poisson_ratio=0.3, thickness=5e-3,
                     traction=(0.0, 0.0, -1e3),
                     held={"left": "clamped", "right": ("ux", "ry", "rz"),
                           "bottom": ("uz", "rx", "ry"), "top": ("uy", "rx", "rz")})
result.displacement[:len(mesh.nodes)]       # 꼭짓점의 (N, 3) m
```

## 메시

`galerkin.mesh.ShellMesh(nodes, triangles, boundary_edges)`: nodes (N, 3) m, triangles (T, 3),
`{tag: (k, 2) 꼭짓점 쌍}`. 만드는 도우미는 둘입니다.

- `galerkin.mesh.parametric_shell_mesh(surface, *, u_range, v_range, nx, ny)`는 매개변수 사각형의
  `nx` × `ny` 격자를 `surface((n, 2) 매개변수) -> (n, 3)` 점으로 옮깁니다. 칸 대각선은
  바둑판처럼 번갈아 놓습니다(검증 참고: 한 방향 대각선은 얇은 곡면 쉘에서 가짜 굽힘 물결을
  일으킴). 옮긴 뒤 겹치는 절점(극, 닫힌 이음매)은 합치고, 그로 인해 찌그러진 삼각형과 변은
  뺍니다. 태그: `"left"`(u = u₀), `"right"`, `"bottom"`(v = v₀), `"top"`.
- `galerkin.shell.planar_shell_mesh(mesh, *, orientation=None, offset=None)`는 2D `galerkin.Mesh`를
  공간에 놓습니다: (x, y) → R (x, y, 0) + offset, R은 고유 회전 행렬이고 태그는 그대로입니다.

세 삼각형 이상이 공유하는 변(가지 친 곡면)은 거부합니다. 압력이 없으면 삼각형 방향은
섞여도 되지만, 압력은 한쪽 법선 면(꼭짓점 순서의 오른손 법칙)이 일관되어야 합니다.

## 모델

평면 facet 위의 Reissner–Mindlin 쉘 이론입니다. 삼각형마다 국소 좌표(e₁은 첫 변 방향,
n은 법선, e₂ = n × e₁)가 전역 미지수를 나눕니다. 면내 변위 (u · e₁, u · e₂)는 막 장,
법선 변위 w = u · n과 판 회전 β = n × θ는 굽힘 장, θ · n은 drilling 회전입니다.
막력 N = A ε, 모멘트 M = −D κ, 전단력 Q = k G h γ이고 A = E h/(1 − ν²) C,
D = E h³/(12 (1 − ν²)) C, C는 평면 응력 행렬, k는 전단 보정 계수입니다. facet이 각을 이루며
만나므로 한 facet의 막 장이 공유 전역 미지수를 통해 이웃의 굽힘 장과 결합됩니다.

## 입력

| 키워드 | 의미 |
|---|---|
| `youngs_modulus`, `poisson_ratio`, `thickness`, `shear_correction_factor` | Pa, —, m, —(k, 기본 5/6) |
| `gauge_pressure` | 법선이 향하는 쪽의 반대 면에 Pa: 하중은 −p n(스칼라 또는 `callable(points) -> (Q,)`) |
| `traction` | 중립면 단위 면적당 N/m², 전역 (3,) 벡터 또는 `callable(points) -> (Q, 3)`(자중, 적설) |
| `force` | `{vertex: (Fx, Fy, Fz)}` N |
| `held` | `{tag: 이름들 또는 "clamped"}`: 태그 변의 모든 꼭짓점과 중점에서 그 성분을 0으로 고정. 이름은 `COMPONENTS` = `("ux", "uy", "uz", "rx", "ry", "rz")`, 전역 축 |
| `held_vertices` | `{vertex: 이름들 또는 "clamped"}` |
| `prescribed` | `{tag: (displacement, rotation)}`, 변의 점에서 (n, 3) m와 rad를 돌려주는 callable |

대칭면은 성분 고정입니다. x에 수직인 면이면 `("ux", "ry", "rz")`를 고정합니다. 지지는 연결된
부분마다 강체 운동 여섯을 모두 막아야 하며, 그렇지 않으면 `ValueError`가 그 부분을 알려 줍니다.
문자열 물리량, JAX·PyTorch 값은 거부합니다.

## 결과

`ShellResult`: `displacement`와 `rotation` (N + E, 3) 전역 축(꼭짓점, 이어서 `edges`의 중점);
삼각형마다 무게중심에서 국소 `frame` (T, 3, 3)(행 e₁, e₂, n) 기준으로
`membrane_force_per_width` [N₁₁, N₂₂, N₁₂] (N/m), `moment_per_width` [M₁₁, M₂₂, M₁₂]
(N m/m), `shear_force_per_width` [Q₁, Q₂] (N/m); 꼭짓점의 `applied_force`와
`reaction_force` (N, 3) (N); `strain_energy` (J). 반력은 고정된 꼭짓점 성분의 절점 잔차이며,
고정된 중점이 받는 힘은 들어 있지 않습니다.

## 방법

삼각형마다 Mindlin 판의 Durán–Liberman형 굽힘 요소(β P2, 꼭짓점 w P1, 최저차 Nédélec
축약으로 전단), P2 막 변위, P2 drilling 회전과 Hughes–Brezzi 항 ½ ∫ G h (θ · n − ω)²,
ω = ½(∂u₂/∂x₁ − ∂u₁/∂x₂)(7점 적분)입니다. 중점은 변위 벡터 전체를 갖지만 굽힘 요소는 w를
꼭짓점에서만 쓰므로, 중점의 법선 변위(이웃 facet의 평균 법선 방향)를 그 변 꼭짓점의 평균에
묶습니다. 변마다 Lagrange 승수 하나입니다. 고정 성분은 소거하고 자유 부분이 사라진 묶음은
빼며, 안장점 계를 LU와 반복 개선(보정 잔차 포함, [Reissner–Mindlin 판](mindlin_plate.md#방법)과 같음; 더하면서
확인한 사례의 쉘 결과가 장의 최대 1.1e-11 바뀜)으로 풉니다. 압력과 견인력은 선형 형상함수로 꼭짓점에
모읍니다.

## 검증

기준은 결과 전에 정했습니다. "등록, 미충족"은 측정해 보고했으나 단언하지 않는, 등록 그대로
남은 기준이고, "사후"는 첫 결과 뒤의 변경입니다. 아래 기준값은 두 출처에서 널리 인용되는
값이며, **이 작업에서 원문은 확인하지 못했습니다**. 테스트: `tests/galerkin/test_shell.py`.

판정은 첫 실행, 곧 등록한 메시(`parametric_shell_mesh`의 모든 칸에 한 방향 대각선)의 것입니다. 마지막 열은
결과 뒤 바꾼 바둑판 대각선(아래, 지금 모듈이 만드는 메시)으로 같은 기준을 다시 돌린 값이며, 바뀐 판정은 없습니다.
평면 메시는 `rectangle_mesh`라 두 실행이 같습니다.

| 사례 | 기준 | 판정과 첫 실행 결과 | 사후(바둑판 대각선) |
|---|---|---|---|
| z = 0 평면 정사각형, 단단한 단순지지, 그리고 공간에서 돌리고 옮긴 같은 정사각형, clamped, t = 0.1과 1e-3, n = 16 | 같은 메시의 `galerkin.mindlin_plate` | 충족: w, β 2.0e-14(t = 0.1), 6.2e-10(t = 1e-3) 이내, 한계 1e-10과 1e-7; 면내 변위 정확히 0 | 같음 |
| 지지 없는 강성, 평면·원통·구 4 × 4 메시, h = 0.1과 0.01 | 강체 운동 여섯 | 충족: 최대의 1e-9 아래 고유값 정확히 여섯, 강체 운동과 7.7e-9 rad 이내(한계 1e-6) | 충족, 8.6e-9 rad |
| 흔든 평면 4 × 4 메시 패치: 상수 막 변형, 상수 곡률, 면내 회전과 같은 drilling, 경계 모든 점 지정 | 정확 | **등록, 미충족: 모든 점 변위 1e-10 이내 — 2.0e-2**: 내부 중점의 법선 변위는 구성상 꼭짓점 평균(등록한 기준이 등록한 묶음과 모순). 꼭짓점 변위 2.5e-15, 회전 ≤ 7.8e-11, N 2.9e-14, M 8.1e-10 | 같음 |
| 원통 R = 1, h = 0.01, 길이 2, ν = 0.3, 내압, 양끝 clamped(4분의 1 모델) | Donnell 끝단 해 w_∞[1 − e^(−λx)(cos λx + sin λx)], w_∞ = (1 − ν²) p R²/(E h) | **등록, 미충족**(n_x = 128, n_θ = 16): 중앙 4.5e-2(한계 5e-3), 경계층 1.06e-1(한계 2e-2), n_x 차수 0.01(한계 1.5) | 미충족: 중앙 5.0e-3, 경계층 1.05e-1, 차수 −0.004 |
| 구 R = 1, h = 0.01, 외압, (θ, φ) 격자 팔분 모델 | 막 해 u_r = −p R² (1 − ν)/(2 E h) | **등록, 미충족**: n = 8, 16, 32에서 1.11, 0.45, 1.1e-1(n = 32 한계 1e-2), 차수 2.0(한계 1.5) | 미충족: 1.10, 0.30, 7.4e-2, 차수 2.0 |
| Scordelis–Lo 지붕(R = 25, L = 50, 40°, h = 0.25, E = 4.32e8, ν = 0, 자중 90) | 0.3024: T. Belytschko 외, *Comput. Methods Appl. Mech. Engrg.* 51 (1985) 221–258; R. H. MacNeal, R. L. Harder, *Finite Elem. Anal. Des.* 1 (1985) 3–20은 0.3086 | 충족: n = 4–32에서 0.3287, 0.3086, 0.3030, 0.3017; 0.3024와 2.5e-3(한계 2e-2), 0.3086과 2.3e-2 | 충족: 0.3139, 0.3049, 0.3020, 0.3014; 3.3e-3 |
| 격막 끝 핀치 실린더(R = 300, L = 600, h = 3, E = 3e6, ν = 0.3, P = 1) | 1.8248e-5(MacNeal, Harder) | 충족: 1.221e-5, 1.808e-5, 1.905e-5, 1.880e-5; n = 32에서 3.0e-2(한계 5e-2) | 충족: 1.217e-5, 1.811e-5, 1.912e-5, 1.889e-5; 3.5e-2 |
| 18° 구멍 핀치 반구(R = 10, h = 0.04, E = 6.825e7, ν = 0.3, 하중 ±2) | 0.094(MacNeal, Harder) | 충족: 0.0229, 0.0717, 0.0920, 0.0936; n = 32에서 4.6e-3(한계 3e-2) | 충족: 0.0230, 0.0687, 0.0913, 0.0935; 5.5e-3 |
| 같은 반구, h = 0.04와 0.004, 하중 h³ 비례(보고) | 잠김이 없으면 같은 값 | h = 0.004: n = 8, 16, 32에서 0.0031, 0.0281, 0.0793, 대 0.0717, 0.0920, 0.0936: **아주 얇은 쉘의 성긴 메시에서 막 잠김** | 0.0030, 0.0252, 0.0771 대 0.0687, 0.0913, 0.0935 |
| 판·적층 판 대표 풀이 다섯 | 이 모듈 전 결과 배열의 SHA-256 | 충족: 같음 | 같음 |

**사후: 칸 대각선(결과 뒤 변경; 이유: 가짜 둘레 물결).** 양끝이 대칭인 원통(정답은 모든 곳 w = w_∞)에서 등록한
메시는 w/w_∞ 0.75–1.24(n_x = 32, n_θ = 8)를 주었고, drilling 계수(×1e-4)나 전단 보정 계수(×120)를 바꿔도 그대로였습니다:
한쪽으로 치우친 대각선이 부드러운 둘레 굽힘 물결을 일으킨 것입니다. 대각선을 번갈아 놓으면 0.993–0.997이어서
`parametric_shell_mesh`가 이제 번갈아 놓습니다. 시험은 첫 실행에서 충족한 기준만 지금 메시로 단언하고, 사후로 표시한
두 행(패치 시험의 정확한 부분, 위 균일 원통)을 더합니다. 기준은 바꾸지 않았습니다.

**원통 경계층이 못 미치는 이유(결과 뒤 진단).** 남은 경계층 오차는 축 메시가 아니라 facet
각에 따라 줄고(n_x = 64에서 n_θ = 8, 16, 32에 0.113, 0.105, 0.053) 쉘이 얇을수록 커집니다
(ν = 0, n_θ = 32: h = 0.04, 0.01, 0.0025에 0.027, 0.040, 0.082). 축 방향으로 변하는 반경 변위는
평면 facet의 두 긴 변에 반대 부호의 면내 전단(약 w′ Δθ/2)을 주는데, 곡면 쉘에는 없는 것이며 그
막 에너지가 굽힘 경계층을 굳힙니다. ν = 0이면 중앙 오차가 3e-4–1.4e-3으로 떨어지므로, ν > 0의
중앙 오차에는 등록 기준값이 무시한 축 구속의 w_∞ 영향도 들어 있습니다.

## 적층 쉘

`galerkin.shell.solve_laminated_shell(mesh, *, layers, material_axis, ...)`은
[적층 판](laminated_plate.md)의 층(`IsotropicPly`, `OrthotropicPly`, 아래→위; 아래는 각 facet의 −n 쪽)과
온도 하중을 받고, 나머지 입력과 결과는 `solve_shell`과 같습니다.

```python
import numpy as np
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import parametric_shell_mesh
from galerkin.shell import solve_laminated_shell

cfrp = dict(youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9),
            linear_expansion_coefficient=(-0.5e-6, 30e-6))
layers = [OrthotropicPly(thickness=0.25e-3, rotation=np.deg2rad(a), **cfrp) for a in (0, 90, 90, 0)]
mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], 0.1 * np.cos(p[:, 1]), 0.1 * np.sin(p[:, 1])], 1),
                             u_range=(0.0, 0.2), v_range=(0.0, np.pi / 2), nx=32, ny=16)
result = solve_laminated_shell(mesh, layers=layers, material_axis=(1.0, 0.0, 0.0), gauge_pressure=2e5,
                               held={"left": ("ux", "ry", "rz"), "right": ("ux", "ry", "rz"),
                                     "bottom": ("uz", "rx", "ry"), "top": ("uy", "rx", "rz")})
```

- `material_axis`: 전역 축의 방향. 각 facet에 투영한 방향이 섬유 각 0이고, 층의 `rotation`은 n 둘레로 여기서
  잽니다. 법선이 축과 (거의) 나란한 facet은 거부합니다.
- `temperature_change`(K)와 `temperature_gradient`(n 방향 두께 기울기, K/m): 스칼라 또는
  `callable(points (Q, 3)) -> (Q,)`.
- facet마다 그 좌표에서 N = A ε − B κ − N_T, M = B ε − D κ − M_T, Q = A_s γ이며, 적층의 A, B, D, A_s와
  열 합력을 재료 축에서 facet 좌표로 돌립니다. drilling 계수는 facet의 A₆₆(등방 단층이면 G h)입니다.
  `strain_energy`는 역학 이차형식 ½ xᵀKx입니다.

### 적층 쉘 검증

기준은 결과 전에 정했고 판정은 첫 실행 값입니다. 적층 판의 재료 M1(E1 = 25 E2, E2 = 1 MPa, …), k = 5/6.
여기서 쓸 수 있는 허용 라이선스의 독립 적층 쉘 도구가 없어 기준은 정확해, `refsol.bimetal`,
`galerkin.laminated_plate`입니다 — **적층 판은 검증되었지만 같은 저자의 것이므로 독립 기준이 아닙니다**.
clamped 곡면 쉘의 온도 사례는 판정하지 않습니다: 정확해가 없고, 위의 평면 facet 경계층 한계가 결과를
정할 것이기 때문입니다(결과 전에 적음). 테스트: `tests/galerkin/test_laminated_shell.py`.

| 사례 | 기준 | 판정과 첫 실행 결과 |
|---|---|---|
| 자유 바이메탈(0.6 h 강 유사 위 0.4 h 알루미늄 유사, h = 0.01, a/h = 100, ΔT = 100 K), z = 0 평면과 공간에서 돌리고 옮긴 평면 | 같은 메시의 `galerkin.laminated_plate` | 충족: w, β, u 6.6e-11(z = 0, 한계 1e-9), 5.7e-10(회전, 한계 1e-8) 이내 |
| [0/90] 단순지지(w, β·τ, u·τ 고정), 정현 압력, z = 0 | 같음 | **등록, 미충족: w 1.6e-5, β 1.7e-4, u 8.8e-4(한계 1e-9)**. 판에는 drilling 항이 없고, 쉘의 θ·n은 연속이지만 facet 면내 회전은 불연속이라 B가 굽힘과 늘음을 묶으면 벌칙이 막 강성을 더합니다. 사후: 차이가 drilling 계수에 비례(×1e-6에서 5e-11)하고 메시에 대해 3차로 줄어듦(n = 8, 16, 32에서 u 8.1e-3, 1.4e-3, 2.2e-4) |
| 같은 사례, 회전 평면 | — | 해당 없음: 회전 평면 자신의 변을 따른 단순지지는 전역 성분 고정으로 쓸 수 없음 |
| [30/−60/15] clamped, ΔT = 50 K와 1000 K/m, 두 평면 | 같음 | 해당 없음: 균일 열 합력은 완전 clamped 판에 하중을 주지 않아 두 해 모두 반올림(2e-20 미만)이고 상대 차이는 의미 없음 |
| 등방 단층 대 `solve_shell`(Scordelis–Lo n = 8, 가변 압력 clamped 원통, 회전 평판) | 등방 쉘 | 곡면 두 사례 충족(모든 장 1.1e-11 이내, 한계 1e-10); **회전 평판 등록, 미충족**: 변위·회전·M·Q는 5.4e-12 이내지만 막력이 반올림 수준의 0(3e-12, M/h = 21 대비)이라 상대 차이(1.6)는 척도가 아님 |
| 등방 단층 자유 열팽창(α ΔT = 1e-3, R/h = 100): 원통, 구 조각, 회전 평면 | 정확: u = α ΔT (x − x_A), θ = 0, N = M = Q = 0 | **등록, 미충족**: u 1.7e-10–2.3e-9, θ 1.6e-10–2.1e-9(한계 1e-10); N, M, Q 1.1e-11 이내(한계 1e-9). 반올림: 하중을 1e-15 바꾸면 거의 자유로운 이 쉘의 해가 4e-9 움직임(사후) |
| [0/90/90/0] 자유 팽창, 재료 축 30°, 회전 평면 | 정확: u = ε_T x, ε_T = A⁻¹ N_T | **등록, 미충족**: u 4.0e-9, θ 4.3e-9(한계 1e-10); N, M 9e-12 이내 |
| 회전 평면 자유 바이메탈 곡률, a/h = 100과 10 | Timoshenko(`refsol.bimetal`) | 평균 곡률 1.2e-11, 2.2e-13 이내(한계 1e-10); **등록, 미충족: 비틀림 κ_xy가 κ의 4.7e-11, 7.5e-12(한계 1e-12)** |
| [0/90/90/0] 원통 내압, 양끝 대칭(R/h = 100), n_x = 32 | 막 상태 w = R ε_θ | **등록, 미충족: n_θ = 32에서 6.3e-3(한계 2e-3)**; n_θ = 8, 16에서 1.6e-2, 1.1e-2. 등록한 ε_θ = N_θ A₁₁/(A₁₁A₂₂ − A₁₂²)은 N_x = 0의 변형이며, u_x를 고정하면 ε_x = 0이고 w = pR²/A₂₂로 4e-4 차이(그것 대비 5.9e-3). 사후: n_x = 64에서 범위 0.998–1.0014, drilling 계수와 무관 |
| [0/90], [30/−60/15], 바이메탈, 원통·구 4 × 4, h = 0.1과 0.01 | 강체 운동 여섯 | 충족: 0 고유값 정확히 여섯, 4.0e-8 rad 이내(한계 1e-6) |
| 판·적층 판·1단계 쉘 결과 해시(5 + 3) | 이 변경 전 SHA-256 | 충족: 같음(층 산술을 비공개 모듈로 그대로 옮김) |
| 상수 온도를 callable로 준 것 대 스칼라 경로 | 같음 | **등록, 미충족: 4.3e-9(한계 1e-13)**, 같은 반올림 민감도 |
| 입력: facet 법선과 나란한 축, 빈 층·층 아닌 항목, 잘못된 온도 callable, 문자열, JAX·PyTorch 값 | 이유와 함께 거부 | 충족 |

## 한계

- 평면 facet: 굽힘이 빨리 변하는 곳에서는 facet 각이 작아야 합니다. 경계층에서 facet 각을
  √(h/R)보다 충분히 작게 하십시오(R/h = 100 4분의 1 원통에서 n_θ = 32도 경계층에 5 %가 남음).
- 아주 얇고 굽힘이 지배하는 쉘의 성긴 메시는 잠깁니다(위 반구). 답이 안정될 때까지 세분하십시오.
- 쉘 전체에 단면 하나, 층 응력 없음, 기하 비선형·좌굴·동역학 없음, 가지 친 곡면(세 facet이 공유하는 변) 없음.
- drilling 벌칙(계수 G h 또는 A₆₆)은 성긴 메시에서 결합된 막 장을 굳힙니다(위 적층 사례 n = 16에서 면내
  변위의 1.4e-3); 세분하면 약 3차로 사라집니다.
- 거의 자유로운 얇은 쉘은 반올림에 민감합니다(R/h = 100에서 약 1e-9).
- 반올림 오차는 Mindlin 판처럼 (폭/두께)²에 비례해 커집니다.
