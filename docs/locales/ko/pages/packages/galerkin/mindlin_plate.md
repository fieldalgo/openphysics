# Reissner–Mindlin 판

[English](../../../../../packages/galerkin/mindlin_plate.md) | **한국어**

`galerkin.mindlin_plate.solve_mindlin_plate`는 중립면을 삼각형으로 나눈 메시
(`galerkin.Mesh`, 미터) 위에서 평평한 등방 단층 판의 굽힘을 풉니다. 정적·선형이며
전단 잠김이 없습니다. 두꺼운 판에도, 두께가 폭의 천분의 일인 판에도 같은 요소를 쓰며,
3D 고체 모델은 이런 판에서 두께 방향 요소가 많이 필요하고 조건수가 나빠집니다.

```python
from galerkin.mesh import rectangle_mesh
from galerkin.mindlin_plate import solve_mindlin_plate

mesh = rectangle_mesh(0.3, 0.2, 60, 40)
result = solve_mindlin_plate(mesh, youngs_modulus=70e9, poisson_ratio=0.22, thickness=0.7e-3,
                             gauge_pressure=1.0e3,
                             supports={"left": "clamped", "right": "simply_supported"})
result.deflection.min()            # m, +z 방향(윗면 압력은 판을 -z로 민다)
```

## 입력

| 키워드 | 뜻 |
|---|---|
| `youngs_modulus`, `poisson_ratio`, `thickness` | Pa, −1 < ν < 0.5, m; 스칼라 또는 `{영역 이름: 값}`(삼각형마다 상수) |
| `shear_correction_factor` | 전단 강성 k G t의 k; 기본 5/6 |
| `gauge_pressure` | 윗면(바깥 법선 +z)의 압력 Pa: 양수는 판을 −z로 밀므로 +z 방향 단위 면적당 하중은 q = −p. 스칼라, `{영역 이름: 값}` 또는 `callable(points (Q, 2)) -> (Q,)`(7점 5차 규칙) |
| `force` | `{꼭짓점 번호: N}`, +z 방향 집중하중 |
| `supports` | `{boundary_edges 태그: 종류}`, 종류는 아래; 적지 않은 변은 자유 |
| `prescribed` | `{태그: (deflection(points) -> (n,), rotation(points) -> (n, 2))}`: 그 변의 모든 절점이 주어진 w(m)와 β를 가짐 |

지지 종류(여러 종류의 변에 걸친 절점은 이 순서로 강한 쪽):

- `"clamped"`: w = 0, β = 0.
- `"simply_supported"`(hard): w = 0, β · τ = 0, τ는 변의 접선. 꼭짓점의 접선은 두 변 접선의
  평균이고, 두 변이 30°보다 많이 꺾이거나 두 태그가 각을 이루며 만나면 모서리로 보고 그곳에서
  β = 0. `mesh.boundary_curves`가 그 태그가 놓인 원을 기록하면(meshine은 `Circle` 고리에 기록)
  각 절점에서 그 원의 접선을 씁니다.
- `"simply_supported_soft"`: w = 0만.

연결된 어느 부분에서든 강체 운동(w = c, w = x와 β = (1, 0), w = y와 β = (0, 1))을 막지 못하는
지지는 `ValueError`. 양에 `str`을 주면 `TypeError`이고 JAX·PyTorch 값도 `TypeError`입니다(이
솔버에는 미분이 없습니다).

## 결과

`MindlinPlateResult`(`.units`가 각 필드의 단위):

| 필드 | 모양 | 뜻 |
|---|---|---|
| `deflection` | (N,) | 꼭짓점 w, m |
| `rotation` | (N + E, 2) | 꼭짓점의 β, 이어서 `edges` 중점의 β |
| `edges` | (E, 2) | 메시 변의 꼭짓점 쌍, `rotation` 중점 행의 순서 |
| `curvature` | (T, 3) | [κ_xx, κ_yy, κ_xy] = sym ∇β, 1/m |
| `moment_per_width` | (T, 3) | [M_xx, M_yy, M_xy] = −D[(1 − ν)κ + ν tr(κ) I], N m/m |
| `shear_force_per_width` | (T, 2) | [Q_x, Q_y] = k G t γ, N/m |
| `transverse_shear_strain` | (T, 2) | γ = (γ_xz, γ_yz), 축소된 ∇w − β |
| `applied_force`, `reaction_force` | (N,) | 수직 절점 힘, N; 반력은 w를 잡은 곳에서만 0이 아님 |
| `strain_energy` | 스칼라 | J |
| `rounding_error_estimate` | 스칼라 | 반올림이 아직 남긴 만큼, 처짐과 회전에 대한 비([반올림](#풀이와-반올림)) |

원소 값은 삼각형 평균입니다. 곡률과 축소 전단 변형률은 삼각형에서 1차라 무게중심 값과 같습니다.

부호 규약: 두께 방향 면내 변위 u_a = −z β_a, 얇은 판에서 β → ∇w. 축 둘레 회전은 θ_x = β_y,
θ_y = −β_x. Kirchhoff 극한에서 M_xx = −D(w_xx + ν w_yy); D = E t³/(12(1 − ν²)), G = E/(2(1 + ν)).

## 방법

Durán–Liberman 형 삼각형: β는 P2(꼭짓점과 변 중점), w는 P1이고, 면외 전단 변형률은 가장 낮은 차수
Nédélec(제1종) 공간으로 투영한 것만 에너지에 들어갑니다. 투영은 변마다의 접선 모멘트
∫_e (β − ∇w) · τ ds로 정해지고, P2 β(Simpson 규칙)와 P1 w가 이를 정확히 줍니다. P1 함수의 기울기가
그 공간에 들어 있어 이산장이 Kirchhoff 구속을 정확히 만족할 수 있으므로 얇은 판도 잠기지 않고 전단
안정화 매개변수가 필요 없습니다. 굽힘 에너지 ½∫D[(1 − ν)κ:κ + ν(tr κ)²]와 전단 에너지
½∫k G t |γ_h|²는 정확히 적분합니다(삼각형당 미지수 15개). 접선이 τ인 절점의 hard 단순지지는 그 절점의 β를 (n, τ) 성분으로 돌려 τ 성분을 잡아서 넣습니다.

### 풀이와 반올림

행렬은 대각 성분을 1로 맞춘 뒤 대칭 순서로 분해하고, 그 인자를 믿을 수 없으면 피벗을 골라 분해합니다. 이어서 답이 안정될 때까지
보정합니다. 2026-12-23부터 보정은 저장한 행렬이 아니라 변형률의 힘(변위 → 곡률과 전단 변형률 → 모멘트와 전단력 → 절점 힘)에서
출발합니다. 얇은 판의 곡률과 전단 변형률은 큰 처짐과 회전의 작은 차이인데, 행렬의 성분은 그 차이를 내기 전에 이미 반올림되어
있습니다. 그래서 행렬에 맞추어 보정하면 약 1e-16 (폭/두께)²에 메시의 계수를 곱한 만큼 틀린 답으로 안정되었습니다. 변형률을 거치면 변형을
일으키지 않는 움직임이 먼저 지워지므로 보통 배정밀도로 충분합니다.

| 정사각 판 | t/a | 처짐의 오차, 전 | 지금 |
|---|---|---|---|
| 한 변 고정, 1 µm, 32 × 32칸 | 5e-7 | 13 %, 경고 없음 | 2e-12 |
| 같음, 16 × 16칸 | 3e-7 | 12 %, 경고 없음 | 3e-12 |
| 단순지지 [0/90], 1 m, 16 × 16칸 | 1e-7 | 9 %, 경고 없음 | 2e-12 |
| 한 변 고정, 1.7 m, 32 × 32칸 | 1e-6 | 거부 | 6e-12 |

반올림만의 오차이며, 같은 식을 80비트 잔차로 푼 답과 견준 값입니다. `rounding_error_estimate`는 마지막 보정의 크기를 처짐과 회전에
견준 값으로, 반올림이 아직 남긴 만큼을 어림합니다. 메시의 오차는 말해 주지 않습니다. 마지막 보정이 1e-4를 넘으면 거부합니다.
거부하기 바로 전, 곧 t/a = 1e-6보다 훨씬 얇은 곳에서는 보정이 천천히 줄어 실제 오차가 추정의 몇 배일 수 있습니다(2.8e-8에서 추정 4.3e-5, 실제
2.1e-4인 경우를 보았습니다).

네 변을 고정한 정사각 판, 삼각형 20,808개, 스레드 하나의 시간과 메모리입니다.

| | 2026-12-23 전 | 지금 |
|---|---|---|
| `solve_mindlin_plate` | 14 s, 0.91 GB | 9 s, 0.96 GB |
| `solve_laminated_plate`, [0/90] | 80 s, 3.4 GB | 13 s, 2.3 GB |

## 검증

판정 기준은 결과 전에 정했습니다. "registered, not met"는 측정해 보고하되 단언하지 않고 기준을 그대로 둔
항목입니다. "post hoc"는 첫 결과 뒤에 바꾼 것입니다. E = 1 MPa, ν = 0.3, k = 5/6, p = 1 Pa, P = 1 N, 폭 1.
오차: e_w = ‖w_h − w‖_L2/‖w‖_L2, e_β = |β_h − β|_H1/|β|_H1, e_M, e_Q는 상대 L2 오차, 모두 7점 5차 규칙;
차수는 `rectangle_mesh(1, 1, n, n)`의 n = 32 → 64와 원판 meshine 크기 0.1 → 0.05.
정확장: `refsol.mindlin_plate`. 시험: `tests/galerkin/test_mindlin_plate*.py`(전체 표는
`OPENPHYSICS_MINDLIN_PLATE_FULL=1`), `tests/refsol/test_mindlin_plate_reference.py`.

| 사례 | 기준 | 결과 |
|---|---|---|
| 순수 굽힘 패치(2차 w, β = ∇w, 모든 변 지정), 흔든 4 × 4 메시와 meshine 메시, t = 0.1과 1e-3 | 정확 | w, β 2.3e-11 이내, M 1.8e-10 이내(한계 1e-10, 1e-9); t = 0.1에서 Q는 최대 M의 4.5e-13 이내. **Registered, not met: t = 1e-3의 Q가 최대 M의 5.6e-9, 2.0e-9(한계 1e-9).** 반복 개선을 넣기 전 첫 실행에서는 M도 1.07e-9였음. 뒤에 OpenBLAS Haswell 커널에서는 작업 정밀도 개선만으로 흔든 메시 t = 1e-3의 β 1.10e-10, M 1.4e-9가 남았고(SkylakeX 2.3e-11, 1.8e-10), 보정 잔차로 모든 커널에서 β 1.0e-11, M 8.8e-11, Q 2.9e-9(meshine 메시 1.4e-11, 1.3e-10, 3.0e-9) |
| 지지 없는 강성, 삼각형 1개·2개, 2 × 2, 4 × 4, meshine 메시, t = 0.1과 0.01 | 강체 모드 3개 | 최대 고윳값의 1e-9 아래 고윳값이 정확히 3개, 강체 모드와의 주각 7.7e-10 rad 이내; 다음 고윳값은 최대의 3.1e-7 이상 |
| hard 단순지지 정사각 등분포, t/a = 1e-1, 1e-2, 1e-3, 1e-4, n = 8 … 64 | 정확 Mindlin 장 w_K + M_K/(kGt)(Lévy 급수) | 모든 t에서 차수 e_w 2.00, e_β 0.99, e_M 1.00; e_Q 차수 t ≥ 1e-2에서 1.00(t ≤ 1e-3은 0.89, 보고만); n = 64에서 모든 t의 e_w = 3.2e-4–3.3e-4, e_β = 4.8e-2(비 1.01, 1.0002: 잠김 없음); Kirchhoff 극한 t = 1e-3 중심이 Navier와 3.4e-4. 반력 합 t ≥ 1e-3에서 ≤ 4.6e-11; **registered, not met: t = 1e-4에서 6.8e-9(한계 1e-10)** |
| 원판 등분포, clamped, hard·soft 단순지지, t/R = 1e-1, 1e-2, 1e-3, meshine 원판 | 닫힌 꼴 | e_w 차수 1.83(clamped), 2.10(두 단순지지); 중심 오차 2.5e-3, 1.8e-4(한계 1.7, 5e-3). **Post hoc:** 첫 실행은 hard 지지에 어디서나 현(chord) 접선 평균을 썼고, t = 1e-3에서 중심 오차 8.5e-3과 들쭉날쭉한 수열(크기 0.1 메시에서 6.4e-2; 끼워 넣은 경계 꼭짓점 때문에 그 접선이 원에서 최대 1.2e-2 rad 벗어남)을 냈음. 지금은 기록된 원의 접선을 쓰며 위 행은 다시 돌린 값 |
| 중심 집중하중, hard 단순지지 정사각, t/a = 1e-3 | Navier(Kirchhoff); (a/4, a/4)에서 Mindlin과의 차이 4.2e-6 | (a/4, a/4)에서 n = 64 8.2e-4, 차수 2.00; ∫w dA 3.4e-4 이내. n = 64 반력 합 8.1e-12(한계 1e-10). 처음 판정 때는 2.9e-10이었고, 2026-12-24에 Haswell과 SkylakeX 커널에서 다시 쟀습니다. 하중점의 w는 세분할수록 커짐(Mindlin 이론에서 로그 특이; 보고만) |
| 얇은 판(t/a = 1e-3, n = 64) 대 scikit-fem 12.0.2 Morley(Kirchhoff) 요소, ex02 지지(왼쪽 clamped, 오른쪽·위 단순지지, 아래 자유)와 네 변 clamped, 이 솔버가 생기기 전에 저장한 값 | 9점, Richardson 외삽 | 최대 차이가 최대값의 9.4e-4, 2.7e-3(한계 5e-3); 자유 변 옆 아래 줄 9.4e-4, 2.1e-3 |

## 한계

- 전단력은 처짐, 회전, 모멘트보다 맞는 자릿수가 적습니다. 전단 변형률은 β와 ∇w가 거의 상쇄된 값이기 때문입니다. 확인한 반올림 오차는
  t/a = 1e-4, 1e-5, 1e-6, 1e-7에서 가장 큰 전단력의 2e-8, 2e-6, 2e-4, 2e-2입니다. `rounding_error_estimate`는 이것을 담지 않습니다.
- 배정밀도로 풀기에 너무 얇은 판은 거부합니다. 거부가 시작되는 두께는 지지, 메시, 길이에 따라 다릅니다. 확인한 경우는 t/a = 1e-6까지 모두
  풀렸습니다. 한 변을 고정한 판은 1e-7에서 절반이 풀렸고 1e-8에서는 풀린 것이 없습니다.
- 전단력은 t/a ≥ 1e-2에서 1차, 더 얇은 판에서는 이 메시들에서 약 0.9차로 수렴합니다.
- `boundary_curves` 없는 곡선 변의 hard 단순지지는 현 접선을 씁니다. 경계가 고르지 않게 나뉜 얇은 판에서는
  변이 일부 고정된 것처럼 됩니다(위 원판 행의 첫 실행). 곡선을 기록한 메시나 접선에 의존하지 않는 soft
  단순지지를 쓰세요.
- 정적·선형·등방·단층: 적층(ABD), 열 하중, 막 거동, 탄성 기초, 변 모멘트·변 분포 하중,
  곡선 요소, 판–고체 결합은 없습니다. [고유진동수](plate_shell_modes.md)와 [선형 좌굴](plate_shell_buckling.md)이
  같은 요소를 씁니다.
