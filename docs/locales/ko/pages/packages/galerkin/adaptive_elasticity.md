# 적응 2D 선형 탄성(사후 오차 추정과 재메시)

[English](../../../../../packages/galerkin/adaptive_elasticity.md) | **한국어**

`galerkin.adaptive_elasticity`는 평면 응력·평면 변형 선형 탄성을 선형(P1) 삼각형에서 풀고, 오차 추정이 오차가
있다고 말하는 곳의 메시를 세분한다. 모서리, 구멍, 재료가 바뀌는 곳의 메시 크기를 손으로 정하지 않아도 된다.
풀이 → 추정 → 표시 → 재메시를 추정 상대 에너지 오차가 충분히 작아지거나 노드·반복 한도에 닿을 때까지 되풀이한다.

```python
from meshine import Domain, generate
from galerkin.adaptive_elasticity import solve_elasticity_adaptive

def mesher(size_fn):
    domain = Domain(size=0.02)
    domain.add_region("bracket", [(0, 0), (0.2, 0), (0.2, 0.05), (0.05, 0.05), (0.05, 0.2), (0, 0.2)])
    return generate(domain, lambda p: "wall" if p[1] == 0.2 else "end" if p[0] == 0.2 else "free", size_fn=size_fn)

result = solve_elasticity_adaptive(mesher, youngs_modulus=2.1e11, poisson_ratio=0.3, plane="stress",
                                   prescribed_displacement={("wall", 0): 0.0, ("wall", 1): 0.0},
                                   traction={"end": (0.0, -1e6)}, relative_tolerance=0.2)
result.displacement               # result.mesh.nodes에서의 (N, 2) m
result.stress                     # (M, 3) Pa: 삼각형마다 sxx, syy, sxy
result.relative_error_estimate    # 마지막 풀이의 eta / 에너지 노름
result.history                    # 풀이마다 AdaptiveIteration 하나
```

## 입력

- `mesher(size_fn)`: 호출자의 메시 생성기. 계약은 [적응 열](adaptive2d.md)과 같다. 처음에는 `None`으로, 그다음에는
  목표 변 길이(m)를 돌려주는 함수로 부른다.
- `youngs_modulus`(Pa), `poisson_ratio`: 수 또는 `{영역 이름: 값}`. `plane`: `"stress"` 또는 `"strain"`.
- `prescribed_displacement`: `{(경계 변 태그, 성분 0 또는 1): m}`, 수 또는 (Q, 2) 위치를 받는 콜백. 메시마다 노드
  번호가 바뀌므로 태그로만 준다.
- `traction`: `{경계 변 태그: (2,) Pa}` 또는 `(points, outward_normals) -> (Q, 2)` 함수. 압력 p는
  `lambda points, normals: -p*normals`다. `body_force_density`: (2,) N/m^3 또는 위치의 함수.
- `relative_tolerance`(0.1), `node_count_limit`(50000), `iteration_limit`(30), `marking_fraction`(0.5),
  `on_iteration`: 적응 열과 같다.

풀이는 `element_order=1`인 `galerkin.elasticity.solve_elasticity`이므로 그 입력 검사가 적용된다. 수량에 `str`을
주면 `TypeError`다.

## 방법

가장 긴 변이 h_K인 삼각형 K와 길이 h_E인 변 E에 대해:

```
eta_K^2 = h_K^2/c_K ||f||_K^2
        + 1/2 sum over interior edges  h_E/c_E ||[[sigma_h n]]||_E^2                      (c_E는 큰 쪽 c)
        +     sum over exterior edges  h_E/c_K ||(t - sigma_h n) on the free components||_E^2
```

c = min(2 mu, 2 mu + 2 lambda)이고 lambda는 평면 응력 또는 평면 변형의 값이다. 롤러 변은 자유로운 성분의 항을
지킨다. 하중을 주지 않은 곳의 t는 0이다. 표시, 크기 함수, 멈춤 규칙은 [적응 열](adaptive2d.md#방법)과 같다.
반복마다 처음부터 풀고, 메시 사이에 아무것도 옮기지 않는다.

## 검증

기준은 결과가 나오기 전에 프로젝트의 비공개 연구 노트에 등록했다. 시험: `tests/galerkin/test_adaptive_elasticity.py`,
`test_crosscheck_skfem_adaptive_elasticity.py`, `test_adaptive_elasticity_rates.py`
(`OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1`일 때만 도는 큰 시험은 5.5분). 정확해는 복소 퍼텐셜의 닫힌 식
(`tests/galerkin/adaptive_elasticity_exact.py`)이고 galerkin 없이 유한차분으로 검산한다. 하중 없는 3π/2 모서리의
모드 I(지수 0.5444837), 구멍 뚫린 판(Kirsch), 내압 고리, 응력이 매끄러운 강성 경계다. N은 노드 수, 기울기는
N >= N_end/30인 풀이에 맞춘 값, I는 추정값 / 참 에너지 오차다.

| 기준 | 등록 | 측정(Linux x86-64, Python 3.12, 스레드 하나) |
|---|---|---|
| A 균일 변형, 두 층, 두 평면 | 추정 <= 1e-10, 변위 <= 1e-12 | 충족 |
| B 모서리 5만 노드, 적응 기울기(최적 −0.5) | <= −0.45 | 충족: 평면 변형 −0.512, 평면 응력 −0.515 |
| B 모서리, 균일 기울기(이론 −0.272) | [−0.32, −0.22] | 충족: −0.280, −0.279 |
| B 모서리, 같은 N에서 적응 / 균일 오차 | <= 0.35 | 충족: 0.167, 0.178 |
| B 강성 경계와 고리, 적응·균일 기울기 | <= −0.45 | 충족: −0.502 ~ −0.511 |
| I, N >= 1000 | [0.5, 20], 창 안 최대/최소 <= 2 | 충족: 모서리 2.45–3.45, 구멍 3.62–3.88, 고리 4.13–4.30, 강성 경계 7.35–7.75; 최대/최소 <= 1.05 |
| M 같은 메시에서 강성비 1e2, 1e4, 1e6 대 1 | 2배 안 | 충족: 비 0.994–1.002 |
| S 구멍, 6.1만 노드: 최대 응력 / 원격 응력(정확값 3) | 0.09 안 | 충족: 3.0015 |
| S 구멍, 12만 노드 균일 메시와 에너지 오차 비교 | 더 크지 않음 | 충족: 0.0100 대 0.0137 |
| V 하중과 E에 1e9배, 30° 회전, 등가 평면 응력 | 지표 1e-10 | 충족 |
| X scikit-fem 12.0.2, 메시 다섯, 두 재료 1:100 | 변위와 추정기의 각 부분 1e-10 | 충족 |
| D 두 번 실행과 새 프로세스, 1만 노드 | 바이트 동일 | 충족 |
| Z 이 변경 앞뒤의 적응 열(2D·3D) | 바이트 동일 | 충족 |
| N 비압축에 가까운 고리, 평면 변형(보고만) | — | nu 0.3, 0.45, 0.49, 0.499에서 I 4.2, 7.2, 14.2, 36.4 |

첫 scikit-fem 기록은 재료 경계의 도약 항이 스스로 틀렸다. galerkin과 어긋나 드러났고, 정의를 따로 한 번 더 셈해
확인한 뒤 바꾸었다. 그래서 X의 도약 항은 맹검 비교가 아니다. 추정기에 일부러 넣은 오류 여섯은 저마다 등록 기준을
깨뜨린다.

## 한계

- **특이점의 응력은 수렴하지 않는다.** 오목한 모서리, 균열 끝, 점하중에서는 정확한 응력이 무한대이므로 세분할수록
  계산값이 커진다. 거기서 수렴하는 것은 에너지 오차다. 응력은 떨어진 곳이나 둥글린 모서리에서 읽는다.
- 추정은 지표이지 상한이 아니다. 위에서 참 오차의 2.5~7.8배였으므로 `relative_tolerance`는 보수적이다.
- 비압축에 가까우면(평면 변형에서 nu 약 0.49 이상) 추정이 느슨해지고 P1 삼각형이 잠긴다.
- 특이한 재료 경계는 닫힌 해가 없어 scikit-fem과의 1:100 비교 하나로만 확인했다.
- 곡선 경계는 호출자의 메시 생성기가 돌려주는 다각형 그대로다.
- 2D, 작은 변형, 등방, P1, 정적 하중 하나. P2, 열변형, 접촉, 소성, 메시 거칠게 하기, 미분은 없다. macOS와
  Windows에서는 돌리지 않았다.
