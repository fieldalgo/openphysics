# refsol.mindlin_plate — 판 굽힘 정확장

[English](../../../../../packages/galerkin-refsol/mindlin_plate.md) | **한국어**

[galerkin-refsol 개요](overview.md)

등분포 하중을 받는 등방 판의 정확한 Reissner–Mindlin 장과 Kirchhoff Navier 급수. 판 솔버 판정용이며
엔진을 import하지 않습니다.

## 규약

w는 +z 방향 처짐, β는 면내 변위 u_a = −z β_a로 정의한 단면 회전(얇은 판에서 β → ∇w).
`gauge_pressure` p는 윗면에 작용하므로 +z 방향 단위 면적당 하중은 q = −p. D = E t³/(12(1 − ν²)),
전단 강성 k G t, k = `shear_correction_factor`. 장 함수는 `PlateFields`를 돌려줍니다:
`deflection` (n,) m, `rotation` (n, 2), `curvature` [κ_xx, κ_yy, κ_xy] = sym ∇β (1/m),
`moment_per_width` [M_xx, M_yy, M_xy] = −D[(1 − ν)κ + ν tr(κ) I] (N m/m),
`shear_force_per_width` [Q_x, Q_y] = k G t (∇w − β) (N/m).

## 함수

| 함수 | 사례 |
|---|---|
| `simply_supported_rectangle` | hard 단순지지 직사각 [0, a] × [0, b](`length` = (a, b)), 등분포 p |
| `circular_plate` | 원점 중심 반지름 `radius` R 원판, 등분포 p, `kind` "clamped" 또는 "simply_supported" |
| `navier_uniform` | 단순지지 직사각의 Kirchhoff 처짐, 등분포 p(이중 급수, `terms`) |
| `navier_point_force` | `position`의 집중하중 `force`(N, +z) 아래 Kirchhoff 처짐(이중 급수, `terms`) |

## 유도

- **hard 단순지지 다각형.** Kirchhoff 해 w_K와 Marcus 모멘트 M_K = −D Δw_K(ΔM_K = −q, 변에서 M_K = 0)로
  Mindlin 해는 w = w_K + M_K/(kGt), β = ∇w_K, 같은 모멘트, Q = ∇M_K. 대입으로 증명: 굽힘 방정식
  D∇Δw_K + kGt(∇w − β) = −∇M_K + ∇M_K = 0, 전단 방정식 kGt(Δw − div β) = ΔM_K = −q, 각 변에서
  w_K = M_K = 0, β · τ = ∂w_K/∂τ = 0, M_nn = 0(C. M. Wang, J. N. Reddy, K. H. Lee, *Shear Deformable
  Beams and Plates*, Elsevier 2000, 7장).
- **직사각.** M_K = qφ, w_K = (q/D)ψ, Δφ = −1, Δψ = −φ, 둘 다 경계에서 0. sin(αx), α = mπ/a(m 홀수)의
  Lévy 단일 급수로 더하고, y와 무관한 부분은 닫힌 꼴(x(a − x)/2, (x⁴ − 2ax³ + a³x)/24)로 더합니다. 각
  점은 자기에게서 먼 변 방향 전개를 써서 남은 항이 적어도 exp(−αd)(d는 가까운 변 쌍까지 거리)로 줄고,
  그 인자가 1e-18 아래가 될 때까지 항을 더합니다(최대 `MAX_TERMS` = 20001).
- **원판.** clamped w_K = q(R² − r²)²/(64D), 단순지지 w_K = q(R² − r²)((5 + ν)/(1 + ν)R² − r²)/(64D);
  둘 다 w = w_K + q(R² − r²)/(4kGt), β = ∇w_K. 축대칭 장은 β · τ = 0, M_rθ = 0이라 hard·soft 단순지지가
  같은 해입니다.
- **Navier.** w = (4P/(abDπ⁴)) Σ sin(mπx₀/a) sin(nπy₀/b) sin(mπx/a) sin(nπy/b)/(m²/a² + n²/b²)²;
  등분포 (16q/(π⁶D)) Σ_홀수 sin sin/(mn(m²/a² + n²/b²)²)(S. Timoshenko, S. Woinowsky-Krieger,
  *Theory of Plates and Shells*, 2판, McGraw-Hill 1959, 5장).

## 확인

`tests/refsol/test_mindlin_plate_reference.py`: Lévy 급수가 Navier 이중 급수와 1e-8 이내(정사각 중심
0.00406235 q a⁴/D는 1e-11 이내); 돌려준 장의 중앙 차분이 div M = Q, div Q = −q, Q = kGt(∇w − β),
κ = sym ∇β를 만족; 변에서 지지 조건(w, β · τ, M_nn이 1e-15까지); 원판 닫힌 꼴과 중심값도 같게; 집중하중
중심 0.01160 P a²/D.
