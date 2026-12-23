# 적응 3D 선형 탄성(사후 오차 추정과 이분)

[English](../../../../../packages/galerkin/adaptive_elasticity3d.md) | **한국어**

`galerkin.adaptive_elasticity3d`는 등방 선형 탄성을 선형(P1) 사면체에서 풀고, 오차 추정이 오차가 있다고 말하는
곳의 메시를 세분한다. 추정 상대 에너지 오차가 충분히 작아지거나 노드·반복 한도에 닿으면 멈춘다.
[적응 2D 탄성](adaptive_elasticity.md)을 3D로 옮긴 것이고, 메시는 [적응 3D 열](adaptive3d.md)의 것을 쓴다.

```python
from galerkin.adaptive_elasticity3d import solve_elasticity_adaptive_3d
from galerkin.mesh3d import box_mesh

result = solve_elasticity_adaptive_3d(box_mesh(0.2, 0.05, 0.05, 8, 2, 2), youngs_modulus=2.1e11, poisson_ratio=0.3,
                                      prescribed_displacement={("x0", c): 0.0 for c in range(3)},
                                      traction={"x1": (0.0, 0.0, -1e6)}, relative_tolerance=0.45)
result.displacement               # result.mesh.nodes에서의 (N, 3) m
result.stress                     # 사면체마다 (T, 3, 3) Pa
result.relative_error_estimate    # 마지막 풀이의 eta / 에너지 노름
```

## 입력

- `mesh`: 축에 나란한 격자 하나의 셀을 Kuhn 분할한 메시. `galerkin.box_mesh`나 `galerkin.adaptive3d.kuhn_mesh`로
  만든다. 다른 메시는 `MeshNotKuhnError`다.
- `youngs_modulus`(Pa), `poisson_ratio`: 수 또는 `{영역 이름: 값}`.
- `prescribed_displacement`: `{(외부 면 태그, 성분 0·1·2): m}`, 수 또는 (Q, 3) 위치를 받는 콜백. 태그로만 준다. 두
  태그가 함께 쓰는 노드에 다른 값을 주면 거부한다.
- `traction`: `{외부 면 태그: (3,) Pa}` 또는 `(points, outward_normals) -> (Q, 3)` 함수. `body_force_density`: 상수
  (3,) N/m^3.
- `relative_tolerance`(0.2), `node_count_limit`(100000), `iteration_limit`(60), `marking_fraction`(0.5),
  `preconditioner`(`"diagonal"` 또는 `"amg"`), `on_iteration`: 적응 3D 열과 같다.

풀이는 `galerkin.elasticity3d.solve_elasticity_3d`이므로 그 입력 검사와 풀이 선택이 적용된다.

## 방법

```
eta_K^2 = h_K^2/c_K ||f||_K^2
        + 1/2 sum over interior faces  h_F/c_F ||[[sigma_h n]]||_F^2                      (c_F는 큰 쪽 c)
        +     sum over exterior faces  h_F/c_K ||(t - sigma_h n) on the free components||_F^2
```

h_K와 h_F는 가장 긴 변이고 c = min(2 mu, 2 mu + 3 lambda)다. 표시한 사면체는 newest-vertex bisection으로 나누고
이웃과 맞물리게 닫는다. 반복마다 처음부터 푼다.

## 검증

기준은 결과가 나오기 전에 프로젝트의 비공개 연구 노트에 등록했다. 시험: `tests/galerkin/test_adaptive_elasticity3d.py`
(긴 실행은 `OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1`일 때만, 17분)와 `test_crosscheck_skfem_adaptive_elasticity3d.py`. 모서리
문제는 하중 없는 3π/2 모서리의 평면 변형 모드 I 장(지수 0.5444837)을 지닌 L자 기둥이다. N은 노드 수, 기울기는
N >= N_end/30인 풀이에 맞춘 값, I는 추정값 / 참 에너지 오차다.

| 기준 | 등록 | 측정(Linux x86-64, Python 3.12, 스레드 하나) |
|---|---|---|
| A 균일 변형, 두 층 | 추정 <= 1e-10, 변위 <= 1e-12 | 충족 |
| B 모서리 20만 노드, 적응 기울기(최적 −1/3) | <= −0.30 | 충족: 227,526 노드까지 −0.314 |
| B 모서리, 균일 기울기(이론 −0.181) | [−0.22, −0.14] | 충족: 815,425 노드까지 −0.183(창 안의 메시는 둘뿐이다. N >= 1000인 넷으로는 −0.185) |
| I, N >= 1000 | [0.5, 20], 창 안 최대/최소 <= 2 | 충족: 적응 3.13–3.35, 균일 3.15–3.20; 최대/최소 1.04 |
| V 하중과 E에 1e9배, 두 축 회전 | 지표 1e-10 | 충족 |
| X scikit-fem 12.0.2, 메시 셋, 두 재료 1:100 | 변위와 추정기의 각 부분 1e-10 | 충족 |
| D 두 번 실행과 새 프로세스 | 바이트 동일 | 충족 |
| Z 이 변경 앞뒤의 적응 열(2D·3D) | 바이트 동일 | 충족 |

## 한계

- **특이점이나 특이 모서리의 응력은 수렴하지 않는다.** 수렴하는 것은 에너지 오차다.
- 추정은 지표이지 상한이 아니다. nu가 1/2에 가까우면 느슨해지고 P1 사면체도 잠긴다.
- 등방 이분은 모서리를 따라 길고 가는 사면체를 쓰지 못하므로 3D 모서리는 2D 모서리보다 노드가 훨씬 많이 든다.
- Kuhn 메시만 받는다: 상자와 격자 셀의 합집합. 곡선 경계는 없다.
- 작은 변형, 등방, P1, 정적 하중 하나. P2, 경계면 요소, 열변형, 접촉, 소성, 메시 거칠게 하기, 미분은 없다. macOS와
  Windows에서는 돌리지 않았다.
