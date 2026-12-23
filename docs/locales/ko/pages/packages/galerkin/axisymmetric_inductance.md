# 고리 전류의 축대칭 인덕턴스(H_phi)

[English](../../../../../packages/galerkin/axisymmetric_inductance.md) | **한국어**

`galerkin.axisymmetric_inductance.solve_axisymmetric_inductance`는 회전체의 (r, z)
평면 안을 흐르는 전류(비아 barrel을 따라 올라가 판을 가로질러 나가고 동축 귀환으로
돌아오는 전류)의 인덕턴스, 방위각 자기장, 직류 저항을 계산합니다. 이런 전류의 자기장은
`H = H_phi(r, z) e_phi`입니다. 자기장이 (r, z) 평면에 놓이는 고리 전류 `J_phi` 문제와는
다른 문제입니다.

```python
import numpy as np
from galerkin import Mesh, rectangle_mesh
from galerkin.axisymmetric_inductance import solve_axisymmetric_inductance

base = rectangle_mesh(4e-3, 3e-3, 32, 24)                  # (r, z) 반평면, 단위 m
r, z = base.nodes[base.triangles].mean(axis=1).T
names = ["barrel", "gap", "return", "plate", "outside"]    # 배럴과 바깥 관을 위쪽 판이 잇는다
regions = np.select([(z > 2.5e-3) | (r > 3.5e-3), z > 2e-3, r < 1e-3, r < 3e-3], [4, 3, 0, 1], default=2)
mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions, names)

result = solve_axisymmetric_inductance(
    mesh, current=1.0, conductors=("barrel", "plate", "return"), enclosed_regions=("gap",),
    electrical_conductivity=5.8e7, relative_permeability=1.0, limit="direct_current")
result.inductance, result.resistance        # 전체 회전의 H, Ohm
```

## 정식화

높이 z에서 반지름 r인 원판에 Ampère 법칙을 쓰면 `psi = r H_phi = I_enc / (2 pi)`,
즉 원판을 지나는 전류를 `2 pi`로 나눈 값입니다. `psi`는 `r J`의 흐름 함수입니다:
`J_z = (1/r) d psi/dr`, `J_r = -(1/r) d psi/dz`.

- **전류 없는 영역.** `J = 0`이면 `grad psi = 0`이므로 `psi`는 영역마다 상수 하나입니다:
  고리 안 영역(`enclosed_regions`)에서는 `I / (2 pi)`, 고리 밖과 축에서는 0입니다.
  `H_phi = psi / r`는 투자율과 무관합니다(`B_phi`는 발산이 없고, `H_phi`는 모든 재료
  계면에 접선입니다). 여기서는 방정식을 풀지 않고 에너지 `pi mu psi^2 int dr dz / r`를
  정확히 적분합니다. 곧은 변 삼각형에서 `F = (ln r, 0)`에 발산 정리를 쓰면 `int 1/r`이
  `ln r`의 닫힌 꼴 변 적분이 되므로, 곧은 경계에는 메시 오차가 없습니다.
- **직류 도체.** `curl(J / sigma) = 0`이 전류 분포를 정합니다. `psi`로는
  `div((1/(sigma r)) grad psi) = 0`이지만, P1 `psi`는 축에 닿는 삼각형에
  `|grad psi|^2 / r`을 남기고 그 적분은 발산합니다. 그래서 `h = H_phi` 자체를 P1
  미지수로 쓰고 약형 `int (1/sigma) curl(h e_phi) . curl(v e_phi) 2 pi r dr dz = 0`,
  `curl(h e_phi) = (-dh/dz, dh/dr + h/r)`를 12점 6차 규칙으로 적분합니다. 고정값은 축에서
  `h = 0`, 전류 없는 영역 k에 닿은 도체 노드에서 `h = psi_k / r`입니다. 축이 아닌 메시
  바깥 경계 위의 도체 변은 단자면입니다: 자연 조건이 접선 `E = 0`이라 전류가 수직으로
  지나갑니다. 닫힌 고리는 무한소 틈으로 구동하는 것과 같습니다.
- **완전 도체**(`limit="perfect_conductor"`): 도체 안에 자기장이 없고 전류 없는
  영역만 에너지를 저장합니다.

`L = 2 W / I^2`, `W = 1/2 int mu H_phi^2 dV`입니다. 직류에서는 소산 전력을 두 번
보고합니다. `joule_power`는 이차형식 `int |J|^2 / sigma dV`이고, `electric_power`는
고정 노드로 들어오는 전력(반작용 곱하기 고정값, 이산 Poynting 흐름)입니다. 둘은 풀이
정밀도로 같고 `resistance = joule_power / I^2`입니다.

축대칭 정전 풀이기로 퍼텐셜 `V`를 푸는 방법(유전율 자리에 sigma)도 검토했지만 쓰지
않았습니다. 닫힌 고리에서는 `V`가 다가 함수라 고리를 단자로 잘라야 합니다.

## 계약

- `mesh`: 미터 단위 (r, z) 반평면의 적합 P1 삼각형 메시, `mesh.regions`와
  `mesh.region_names` 필요, `r >= 0`, `r = 0`인 노드는 축 위입니다.
- `current`: A 단위 I, 유한하고 0이 아님. 인덕턴스는 이 값에 의존하지 않습니다.
- `conductors`: 전류가 흐르는 영역 이름; 나머지 영역은 전류가 없습니다.
- `enclosed_regions`: 고리 안의 전류 없는 영역. 축에 닿거나, 고리 밖의 전류 없는 영역과
  변을 공유하거나(비도체 안의 전류 판), 노드에서 만나면(점 틈, 무한 자기 에너지) 안 됩니다.
- `electrical_conductivity`: S/m 단위 sigma > 0, 스칼라 또는 도체를 정확히 나열한
  `{도체 영역: sigma}`. 직류에서는 필수, 완전 도체에서는 `None`.
- `relative_permeability`: mu_r > 0, 스칼라 또는 영역 이름 전체 표(도체 포함); 선형 실수.
- `limit`: `"direct_current"`(기본) 또는 `"perfect_conductor"`.
- 변으로 이어진 도체 성분마다 축이나 전류 없는 영역에 닿아야 합니다. 경계 전체가
  단자면인 도체는 거부합니다.

결과 `AxisymmetricInductanceResult`는 노드의 `magnetic_field` (N,) `H_phi`(A/m; 완전
도체 극한에서는 도체 안 0, 도체 표면은 전류 없는 쪽 값), `relative_permeability` (M,),
`magnetic_energy` J, `inductance` H, `current` A, `resistance` Ohm(완전 도체는 0),
`joule_power`와 `electric_power` W, `limit`을 담습니다. 배열은 읽기 전용이고 `.units`는
필드를 SI 단위로 연결합니다. 물리량에 `str`을 주면 `TypeError`입니다.

## 한계

- 주파수 의존 없음: 표피 효과·와전류 없음. 직류와 완전 도체 극한만, 모든 도체에 극한 하나.
- 판 쌍 공진과 변위 전류 없음: 결과는 집중 정적 인덕턴스입니다.
- 귀환은 축대칭이어야 합니다: 이산 접지 비아 고리는 모델링하지 않습니다.
- 선형 실수 `mu_r`, NumPy, P1만; 고리 전류 하나.

## 검증

사례와 판정 기준은 결과를 계산하기 전에 등록했습니다. 기준값은
`tests/galerkin/test_axisymmetric_inductance.py`에서 Ampère 법칙으로 유도한 닫힌 꼴입니다.
단계마다 모든 셀을 절반으로 나누고, 재료 계면은 메시 선입니다.

| 사례 | 정의 | 기준 | 판정 | 측정 |
|---|---|---|---|---|
| HP | 반지름 `a = 1 mm` 속도체(sigma 5.8e7, mu_r 1 또는 50)와 `b = 3 mm`까지 전류 없는 틈, 길이 2 mm, 양 끝 단자면 | `L = mu0 h/(2 pi)(mu_w/4 + ln(b/a))`, `R = h/(sigma pi a^2)`; `H_phi`가 1차라 P1이 정확 | L, R, 노드 H ≤ 1e-10(4단계) | ≤ 2.5e-15 |
| H1 | 완전 도체 동축 `a = 1`, `b = 3 mm`, `h = 2 mm`: 균일, 2 mm에서 반지름 mu_r 분할(1, 100), 1 mm에서 축방향 분할, 바깥 벽 `b(z)` 3 → 2.5 mm 비스듬 | 층별 `mu`로 `mu0/(2 pi) int ln(b(z)/a) dz` | ≤ 1e-10(4단계) | ≤ 3.6e-15 |
| H2 (i) | 직류 동축, 외도체 `b..c = 3..3.5 mm`, sigma 5.8e7 / 3.5e7, 5 mm까지 공기, mu_r 모두 1 | `L = mu0 h/(2 pi)[mu_i/4 + mu_d ln(b/a) + mu_o(c^4 ln(c/b)/(c^2-b^2)^2 - (3c^2-b^2)/(4(c^2-b^2)))]`, 두 도체의 `R` | 가장 고운 단계 ≤ 2e-3, 차수 ≥ 1.8, Richardson ≤ 2e-4 | L 7.1e-6, R 3.6e-6, 차수 2.00, 2.00, Richardson 5.6e-9 |
| H2 (ii) | (i)과 같고 속도체 mu_r 50, 외도체 mu_r 20 | 같음 | 같음 | L 1.4e-5, R 3.6e-6, 차수 2.00, 2.00, Richardson 1.1e-8 |
| H3 | 비아 고리: 도금 barrel `r` 0.100–0.125 mm, `z` 0–1 mm; 두께 35 µm 판 `r = 1.1 mm`까지; 귀환 원통 1.0–1.1 mm; 틈은 고리 안; 공기 상자 `r ≤ 1.5`, `z` −0.4–1.4 mm | 완전 도체: `mu0 (1 mm)/(2 pi) ln(1.0/0.125)`; 직류: 최대 원리 `0 ≤ psi ≤ I/(2 pi)`에 따른 경계 | 완전 도체 ≤ 1e-10; `L_PEC < L_DC < L_PEC(틈 + 도체)`, 둘 다 같은 메시에서(위 값은 정확한 `int 1/r` 합, `mu0/(2 pi)(1 mm + 2t) ln(1.1/0.1)`와 같음); 마지막 변화 ≤ 2e-3 | 완전 도체 ≤ 3.1e-15; 경계 성립; 마지막 변화 1.2e-5 |

모든 직류 사례에서 전력 항등식 `joule_power = electric_power`가 ≤ 1e-10(측정 ≤ 8e-15)으로
성립합니다. H2 단계는 노드 189–10,465개이고 0.1 s 미만입니다. H3 직류, 단계 0–3
(노드 17,787–1,123,409개):

| 단계 | L_DC (H) | R (Ohm) |
|---|---|---|
| 0 | 4.45354e-10 | 1.36537e-3 |
| 1 | 4.45389e-10 | 1.36115e-3 |
| 2 | 4.45386e-10 | 1.35961e-3 |
| 3 | 4.45381e-10 | 1.35903e-3 |

`L_PEC = 4.15888e-10` H이고, 직류 값은 이보다 7.1 % 큽니다(25 µm barrel과 35 µm 판 안의
자기장). H3의 수렴은 단조가 아니고 2차보다 느립니다(도체에 전류가 몰리는 재진입 모서리가
있음). 그 차수는 보고만 하도록 등록했습니다. 단계 3은 약 2.4 s 걸립니다.

거부를 시험합니다: 문자열 물리량, 0·무한·복소·불리언 전류, 0 이하이거나 복소인 전도도와
투자율, 도체를 정확히 나열하지 않은 전도도 표, 직류에서 전도도 누락 또는 완전 도체에서
전도도 지정, 모르는 극한, 모르는 영역이나 중복 영역, 도체이면서 고리 안인 영역, 축에 닿는
고리 안 영역, 전류 없는 영역 사이의 전류 판, 점 틈, 단자면만 있는 도체, `r < 0`.
