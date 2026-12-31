# 적층 판과 열 굽힘

[English](../../../../../packages/galerkin/laminated_plate.md) | **한국어**

`galerkin.laminated_plate.solve_laminated_plate`는 중립면 메시 위 평평한 적층 판의 굽힘과 면내 변형을 풉니다. 임의 섬유 각의
등방·직교 이방 층을 쌓은 단면이 압력·집중하중·온도 변화를 받습니다. 비대칭 적층은 신장과 굽힘이 결합하므로 면내 변위를 처짐·회전과
함께 풉니다. [Reissner–Mindlin 판](mindlin_plate.md)의 확장입니다(같은 요소, 같은 지지, 전단 잠김 없음).

```python
import numpy as np
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly, laminate_stiffness, solve_laminated_plate
from galerkin.mesh import rectangle_mesh

cfrp = dict(youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9),
            linear_expansion_coefficient=(-0.5e-6, 30e-6))
layers = [OrthotropicPly(thickness=0.125e-3, rotation=np.deg2rad(a), **cfrp) for a in (0, 90)]
stiffness = laminate_stiffness(layers)            # A, B, D, A_s
result = solve_laminated_plate(rectangle_mesh(0.1, 0.1, 40, 40), layers=layers, temperature_change=-100.0,
                               held={840: ("deflection", "rotation_x", "rotation_y",
                                           "displacement_x", "displacement_y"),
                                     860: ("displacement_y",)})
result.curvature                                  # 비대칭 적층의 냉각 휨
```

## 단면

층은 아래(z = −h/2)부터 위로 적고 기준면은 기하 중앙입니다. `IsotropicPly(thickness, youngs_modulus, poisson_ratio,
linear_expansion_coefficient)`; `OrthotropicPly(thickness, youngs_modulus=(E1, E2), poisson_ratio=ν12,
shear_modulus=(G12, G13, G23), linear_expansion_coefficient=(α1, α2), rotation=θ)`, θ는 x에서 섬유 1축까지 rad. 모두 키워드
전용이며 생성자가 양수와 ν12² E2/E1 < 1을 검사합니다.

`laminate_stiffness(layers, shear_correction_factor=None)`는 `LaminateStiffness`를 돌려줍니다: `extensional_stiffness` A (N/m),
`coupling_stiffness` B (N), `bending_stiffness` D (N m)는 [xx, yy, 공학 xy]의 3 × 3, `transverse_shear_stiffness` A_s (N/m)는
(xz, yz)의 2 × 2:

A = Σ Q̄ₖ (zₖ₊₁ − zₖ), B = ½ Σ Q̄ₖ (zₖ₊₁² − zₖ²), D = ⅓ Σ Q̄ₖ (zₖ₊₁³ − zₖ³), A_s = k Σ Q̄ₛ,ₖ (zₖ₊₁ − zₖ)(계수 k를 줄 때).

Q̄는 돌린 평면 응력 강성, Q̄ₛ는 돌린 (G13, G23), k는 단면 전체에 한 값인 전단 보정 계수입니다. 계수를 주지 않으면 A_s를 겹의 평형에서 얻으며, 0.0.2 다음 판부터 이것이 기본입니다.

### 겹의 평형에서 얻는 전단 강성

k = 5/6은 두께 방향으로 한 재료일 때 맞습니다. **무른 심 위의 단단한 겉판은 Σ Q̄ₛ t의 거의 전부를 차지하지만 전단은 거의 받지 않습니다.**
폼(70 MPa) 30 mm의 양쪽에 알루미늄 1 mm를 댄 판의 전단 강성은 5/6이 주는 값의 1/50이고, 1 m 정사각형 패널은 0.109 mm가 아니라
0.192 mm 처집니다. 그래서 적층을 푸는 모든 함수(정적, 진동수, 좌굴, 큰 처짐, 겹 감소, 균열 띠; 판과 셸)는 강성을 겹에서 얻고,
`equilibrium_shear_stiffness(layers)`가 그 값(N/m, 2 × 2)을 돌려줍니다.

면내 힘이 없으면 모멘트가 만드는 응력을 모든 높이에서 압니다. ∂M_xx/∂x = Q_x, ∂M_yy/∂y = Q_y이고 M의 다른 미분은 0이라고 두면 평형이
전단 응력 F(z) Q를 주고, A_s⁻¹ = ∫ Fᵀ Q̄ₛ⁻¹ F dz가 그 에너지를 가집니다(Whitney 1973, Rohwer 1988). 한 재료이면 합의 5/6이 비트까지 나옵니다.

- **얼마나 맞나:** 단순 지지한 무작위 적층 800개를 3D 탄성의 조화 해와 견주었습니다. 심이 겉판의 1e-5까지 무른 샌드위치, 비대칭 적층, 직교 적층,
  벌집 심, 사교 적층이고 두께는 폭의 0.2까지입니다. 겉판이 저마다 굽는 몫이 작은 676개(D_own π²/(A_s L²)가 0.05 아래, D_own은 겹마다 제 가운데를
  기준으로 한 강성의 합)에서 처짐은 3.4 %, 진동수는 3.1 % 안에서 맞았습니다. 독립 검토의 다른 표본에서는
  처짐이 6.9 %까지 틀렸습니다. 같은 곳에서 5/6은 처짐을 98 %까지 작게 냈습니다. [5/6보다 나빠지는 곳](../simcase/mechanics_laminate.md#무른-심-층의-전단-강성): 다른 적층 1200개 가운데 25개.
- **좌굴:** 면내 힘이 전단 강성의 95 %보다 작은 무작위 대칭 적층 268개에서 하중이 4 % 넘게 낮은 것은 없었습니다. 그 위에서는 낮으며 샌드위치의 중앙값이 29 %입니다.
  겉판이 제 두께의 몇 배쯤 되는 파장으로 주름지는 것은 이 이론에 없습니다. 421개 가운데 13개가 이론의 하중보다 10 % 넘게 낮은 데서
  좌굴했습니다. 그 하중은 `galerkin.kernels.face_wrinkling`이 구합니다([simcase](../simcase/mechanics_laminate.md#겉판의-주름)).
- **1차 이론이 끝나는 곳:** 심이 아주 무르면 겉판이 저마다 굽으며 전단의 한몫을 받습니다. 그때 이 이론은 너무 무르고, 그 정도는
  `galerkin.kernels.layer_shear_effect`가 `beyond`로 주는 몫쯤입니다. 5 %를 넘으면 물체로 푸십시오([3D 탄성](elasticity3d.md)).
  이 이론은 심이 눌리는 것도 모릅니다. 무른 겹이 비대칭으로 쌓인 두꺼운 판에서 사인 하중일 때 그 몫이 9 %까지였습니다.
- **등록, 미충족:** 사교 적층에서는 결과가 축에 조금 달려 있습니다. 적층과 축을 함께 돌리면 A_s도 1e-12까지 따라 돌아야 한다고 정했지만, 성분이
  5 %(중앙값), 많게는 19 % 다릅니다. M의 어느 미분을 0으로 두느냐가 축에 대한 가정이기 때문입니다. 처짐은 어느 쪽이든 3D 탄성과 3.1 % 안에서
  맞았습니다. 등방성 겹만 쌓은 판에는 이런 차이가 없습니다.

## 모델

면내 변위 u_a(z) = u_a − z β_a; 막 변형률 ε⁰ = sym ∇u, 곡률 κ = sym ∇β, 전단 γ = ∇w − β. 합력

N = A ε⁰ − B κ − N_T, M = B ε⁰ − D κ − M_T, Q = A_s γ,

M = ∫ z σ dz(등방 단층은 Mindlin 판처럼 M = −Dκ). 온도 변화 ΔT(z) = `temperature_change` + `temperature_gradient` · z가
열 합력 N_T = Σ ∫ Q̄ α ΔT dz, M_T = Σ ∫ Q̄ α ΔT z dz를 정확히 줍니다(α는 돌린 값, 공학 전단).

## 입력

| 키워드 | 뜻 |
|---|---|
| `layers` | 층, 아래에서 위로 |
| `shear_correction_factor` | k. 기본인 `None`이면 [겹의 평형](#겹의-평형에서-얻는-전단-강성)에서 얻은 전단 강성 |
| `gauge_pressure`, `force` | Mindlin 판과 같음: 윗면 압력(+z 방향 q = −p), +z 방향 집중하중 |
| `temperature_change` | 기준면의 K: 스칼라 또는 `callable(points) -> (Q,)`. 온도를 주면 모든 층에 `linear_expansion_coefficient`가 있어야 하며, 팽창하지 않는 층에는 0 |
| `temperature_gradient` | 두께 방향 K/m, dT/dz: 스칼라 또는 callable |
| `supports` | w와 β, Mindlin 판과 같음: `"clamped"`, `"simply_supported"`, `"simply_supported_soft"` |
| `membrane_supports` | `{태그: "fixed" | "normal" | "tangential"}`: 그 변에서 u, u · n 또는 u · τ를 잡음(접선은 hard 단순지지와 같은 규칙, `mesh.boundary_curves`가 있으면 기록된 원의 접선) |
| `prescribed` | `{태그: (deflection, rotation[, displacement])}` callable, 그 변의 모든 절점 |
| `held` | `{꼭짓점: 이름}`: 그 성분을 0으로 잡음, 이름은 `HELD_COMPONENTS`(`"deflection"`, `"rotation_x"`, `"rotation_y"`, `"displacement_x"`, `"displacement_y"`), 예를 들어 자유 판의 강체 운동 제거 |

지지는 연결된 각 부분에서 굽힘 강체 운동 셋과, u를 풀 때는 면내 강체 운동 셋(평행 이동 둘과 회전)을 막아야 하며, 아니면
`ValueError`가 그 부분을 알려 줍니다. B = 0이고 u를 싣거나 잡는 것이 없으면(열 막 합력, `membrane_supports`, 지정·고정 u가 없으면)
u는 0이라 풀지 않으며, 결과는 u = 0, ε⁰ = 0입니다.

## 결과

`LaminatedPlateResult`: `deflection` (N,) m; `rotation`과 `displacement` (N + E, 2): 꼭짓점, 이어서 `edges` 중점; 원소마다 무게중심의
`curvature`, `strain` [xx, yy, xy](텐서 성분), `membrane_force_per_width` [N_xx, N_yy, N_xy] (N/m), `moment_per_width`
[M_xx, M_yy, M_xy] (N m/m), `shear_force_per_width` (N/m), `transverse_shear_strain`; `applied_force`, `reaction_force` (N,) 수직, N;
`strain_energy` = ½ uᵀKu (J), 역학 이차 형식(온도 하중이 있으면 열 항은 넣지 않음); `rounding_error_estimate`, 반올림이 아직 남긴
만큼([판](mindlin_plate.md#풀이와-반올림)).

## 방법

Mindlin 판의 Durán–Liberman 형 삼각형(β P2, w P1, 최저차 Nédélec 축소 전단, 여기서는 Whitney 질량에 A_s 행렬 전체)에 u P2를
더해 삼각형당 미지수 27개. 막·결합·굽힘 에너지 ½∫ε⁰·Aε⁰ − ∫ε⁰·Bκ + ½∫κ·Dκ는 정확히, 열 하중 ∫ε⁰(δu)·N_T − ∫κ(δβ)·M_T는
상수 온도에서 정확히, callable은 7점 5차 규칙으로 적분합니다. 공유 조립은 `galerkin.mindlin_plate`도 쓰는 비공개 모듈에 있으며
그 결과는 바뀌지 않았습니다(대표 풀이 세 개의 결과 바이트 동일). 공통 풀이는 뒤에 보정 잔차 개선을 얻었고
([Reissner–Mindlin 판](mindlin_plate.md#방법)), 확인한 사례에서 결과가 장의 최대 1.4e-12 바뀌었습니다.

## 검증

판정 기준은 결과 전에 정했습니다. "registered, not met"는 측정해 보고하되 단언하지 않고 기준을 그대로 둔 항목, "not applicable"은
퇴화로 드러난 등록 사례, "post hoc"는 첫 결과 뒤 바꾼 것입니다. 재료 M1: E2 = 1 MPa, E1 = 25 E2, G12 = G13 = 0.5 E2, G23 = 0.2 E2,
ν12 = 0.25, α = (1, 3)·10⁻⁶ /K, 같은 두께 층, k = 5/6; 단위 정사각. 오차는 7점 규칙의 상대 L2(w, u)와 H1 반노름(β); 차수는
`rectangle_mesh` n = 32 → 64. 정확장: `refsol.laminated_plate`. 시험: `tests/galerkin/test_laminated_plate*.py`(수렴 행은
`OPENPHYSICS_LAMINATED_PLATE_FULL=1`), `tests/refsol/test_laminated_plate_reference.py`.

| 사례 | 기준 | 결과 |
|---|---|---|
| [0/90], [0/90/90/0], [45/−45], [30/−60/15], 바이메탈, 등방 1층의 A, B, D, A_s | `refsol.laminated_plate`의 두 번째 구현(같은 작성자: 독립 아님) | 최대 성분의 7e-16 이내; 대칭 적층 B ≤ A h의 3e-17 |
| [0/90] 흑연/에폭시(E1 = 230 GPa, E2 = 6.6 GPa, ν12 = 0.25, G12 = 4.8 GPa, 0.5 m 두 장) | D. Roylance, *Laminated Composite Plates*, MIT 3.11 노트(2000), Example 2 인쇄값 | 모든 인쇄 성분이 마지막 자리 반 단위 안(B11·D12는 그 0.97·0.94); 인쇄 0은 A11의 6e-17 아래 |
| 등방 1층 대 `galerkin.mindlin_plate`, t = 0.1과 1e-3 | 같은 메시·하중 | t = 0.1 동일; **registered, not met: t = 1e-3에서 6.8e-11(한계 1e-12)**, 다른 연산 순서에서 얇은 판 전단 상쇄의 반올림 |
| 결합 패치: [0/90]의 상수 ε⁰·κ, 온도 변화 유무, 흔든 메시와 meshine 메시 | 정확 | w, β, u 2e-14 이내, N·M 9e-15 이내 |
| 지지 없는 [0/90] 강성, 메시 다섯, h = 0.1과 0.01 | 강체 모드 여섯 | 최대 고윳값의 1e-9 아래가 정확히 6개, 강체 모드와 7.8e-9 rad 이내 |
| 단순지지(SS-1) 직교 적층 [0/90]과 [0/90/90/0], a/h = 10, 100, 1000, 정현·등분포 압력 | 정확 FSDT Navier 장 | 차수 e_w 1.93–1.98, e_β 0.96–0.99, e_u([0/90]) 1.99–2.00; a/h에 따른 e_w·e_β 변화 최대 1.8배·1.2배(잠김 없음); n = 64 중심: [0/90] 7.8e-4–9.2e-4; **registered, not met: [0/90/90/0] 2.4e-3, 4.1e-3, 3.9e-3(한계 2e-3)**, 2차로 수렴 |
| 같은 지지, 정현 두께 방향 기울기와 정현 평균 온도, a/h = 10, 100 | 정확 FSDT Navier 장 | 기울기: 차수 e_w 2.00–2.01, e_β 0.96–2.0, 중심 ≤ 1.1e-4; [0/90] 평균 ΔT: e_β 0.97–0.99, e_u 1.96–1.99(정사각에서 정확 w가 0이라 상대 오차는 not applicable; w_h는 2차로 3.9e-11까지 줄어듦); 대칭 적층의 평균 ΔT는 굽지 않음(w/u 6e-16 아래) |
| 자유 바이메탈(강 같은 0.6 mm 위 알루미늄 같은 0.4 mm, ν 같음과 0.3/0.33), meshine 정사각·원판, ΔT = 100 K | Timoshenko 곡률(`refsol.bimetal`)과 정확 자유 판 해 | **registered, not met: a/h = 1000에서 κ 2.6e-10–1.2e-9(한계 1e-10), κ_xy 1.4e-10–4.8e-10(한계 1e-12), N·M·Q 2.1e-8 이내(한계 1e-9)**: 반올림. post hoc 행: 같은 바이메탈 a/h = 10은 1.7e-13, κ_xy 7e-14 |
| 독립 scikit-fem 12.0.2 모델(전체 P2 FSDT, 완전 적분), 이 솔버 값보다 먼저 저장: [45/−45] clamped, u = 0, 압력 | 9점 w, 2점 u, Richardson 외삽 | 최대값의 w 1.1e-3, u 7.6e-4 이내(한계 5e-3, 1e-2) |
| 같은 도구: [0/90] SS-1 압력(보고) | 위와 같음, Navier 해 | 7.0e-4(scikit-fem 자체는 Navier와 1.5e-8) |
| 같은 도구: clamped 바이메탈(60 mm 위 40 mm), ΔT = 100·x K | 위와 같음 | **registered, not met: n = 64에서 1.8e-2(한계 5e-3)**; 솔버는 2차로 저장값에 수렴(n = 64 1.6e-2, n = 128 4.1e-3, post hoc) |
| 같은 도구: clamped 바이메탈, 균일 ΔT | — | not applicable: 완전 고정 판에서 균일 열 합력은 하중이 0(정확해 0) |
| 단면의 자릿수(2026-12-23): 무른 심 위의 단단한 막, 탄성 계수 비 1e12까지, 막은 두께의 1e-6까지; D − B²/A | 같은 것을 80비트로 셈한 값 | 충족: 3.8e-10(한계 1e-9). 겹의 적분을 면의 높이로 셈할 때는 5e-5였고, `rounding_error_estimate`는 단면의 오차를 보지 못합니다 |
| 같음, 온 풀이: 그런 막을 판, 기울어진 평평한 쉘, 원통 패널에, h/L = 0.1과 0.01, 8 × 8칸: 진동수·좌굴·정적 답 112개 | 같은 식과 단면을 80비트로 푼 값 | 1e-6 이내: 충족, 3.4e-7(전에는 5e-5). `rounding_error_estimate`의 두 배 + 1e-9 이내: **등록, 미충족: 112개 중 10개**, 모두 탄성 계수 비 1e12이고 많아야 6.3e-9 어긋남: 단면이 아직 잃는 자릿수를 추정이 보지 못합니다 |
| 같음: 난수 적층 2,000개(겹 1–40개)의 A, B, D와 열 합력 | 같음, 겹마다의 몫의 합에 견줌 | **등록, 미충족: 1.004e-14(한계 1e-14)**, 두께 방향 온도 기울기의 모멘트 하나; 나머지는 8.1e-15 이내 |
| 같음: 실제 적층 여덟의 정적·진동수·좌굴 답을 바꾸기 전과 견줌, h/L = 0.05와 0.01 | 전의 답 | **등록, 미충족: 96개 중 40개가 1e-12보다 크게 다름**, 최대 2e-9(고무 위의 강철 막). 사후: 단면의 마지막 비트를 바꾸어도 답이 그만큼 움직입니다. 이 적층을 뺀 정적 답은 2e-15 이내로 같습니다 |

공유 조립을 비공개 모듈로 옮겨도 `galerkin.mindlin_plate`는 바뀌지 않았습니다: 1단계 대표 풀이 세 개의 모든 결과 배열 SHA-256이 같습니다.

## 한계

- Mindlin 판처럼 반올림이 (폭/두께)²로 커집니다: a/h = 1000에서 열 하중 자유 판의 곡률·합력은 크기의 약 1e-9 오차를 지니고, 얇은
  판 결과는 `galerkin.mindlin_plate`와 1e-10 근처에서 다릅니다.
- 평면 안에서 변하는 온도를 받는 clamped 판은 2차로 수렴하지만 상수가 큽니다(위 사례 n = 64에서 1.6 %); 이런 하중에는 더 세분하세요.
- 판 전체에 단면 하나(영역별 적층 없음), 전단 보정 계수 하나, 층간 응력·층 응력 없음, 막 변 하중 없음, 기하 비선형 없음.
  [고유진동수](plate_shell_modes.md)와 [선형 좌굴](plate_shell_buckling.md)이 같은 요소를 씁니다.
