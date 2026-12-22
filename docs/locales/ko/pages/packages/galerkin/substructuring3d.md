# 축소한 3D 부품을 이은 조립체의 고유진동

[English](../../../../../packages/galerkin/substructuring3d.md)

`galerkin.substructuring3d`는 구조물의 무감쇠 고유진동수와 모드 형상을 부품에서 구한다. 부품마다 한 번씩
인터페이스 절점과 자체 모드 몇 개로 줄이고(Craig–Bampton), 줄인 부품을 배치해 잇는다. 한 번 줄인 부품을 여러 번
쓸 수 있고, 부품 하나를 바꿔도 나머지는 그대로 쓴다.

```python
from galerkin.mesh3d import box_mesh
from galerkin.substructuring3d import reduce_substructure_3d, solve_assembled_modes_3d

bar = box_mesh(0.10, 0.04, 0.02, 20, 8, 4)
block = box_mesh(0.06, 0.04, 0.02, 12, 8, 4)
clamp = {(n, a): 0.0 for n in bar.boundary["x0"] for a in range(3)}

reduced_bar = reduce_substructure_3d(
    bar, youngs_modulus=70e9, poisson_ratio=0.33, mass_density=2700.0,
    interface_nodes={"joint": bar.boundary["x1"]}, mode_count=20, prescribed_displacement=clamp,
)
reduced_block = reduce_substructure_3d(
    block, youngs_modulus=200e9, poisson_ratio=0.29, mass_density=7850.0,
    interface_nodes={"joint": block.boundary["x0"]}, mode_count=20,
)
no_rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
modes = solve_assembled_modes_3d(
    [reduced_bar, reduced_block], connections=[((0, "joint"), (1, "joint"))],
    placements=[None, (no_rotation, [0.10, 0.0, 0.0])], mode_count=6,
)
print(modes.frequency, modes.retained_frequency_limit)
```

## 부품 줄이기

부품의 변위를 $u=\Psi u_b+\Phi q$로 쓴다. $\Psi$의 열은 인터페이스 성분 하나를 단위 변위만큼 움직이고 나머지를
고정했을 때의 정적 형상이다. $\Phi$의 열은 인터페이스 전체를 고정한 상태에서 가장 낮은 `mode_count`개의 질량 정규화
모드다.

- `interface_nodes`는 인터페이스 이름을 절점 번호에 대응시킨다. 인터페이스끼리 절점을 함께 써도 된다. 나중에 잇지
  않은 인터페이스는 자유로 남으므로, 살펴볼 절점을 남기는 데도 쓸 수 있다.
- 재료값은 SI 단위의 스칼라나 영역별 사전이다. `prescribed_displacement`는
  [`solve_structural_modes_3d`](structural_modes3d.md)처럼 변위가 0인 지지다.
- `mode_count`는 0(정적 축약)부터 자유로운 내부 성분 수까지다. 그 상한에서는 잃는 것이 없다.
- 인터페이스와 지지를 고정하면 강체 운동이 남지 않아야 한다. 절점이 하나이거나 한 직선 위에만 있는 인터페이스는
  지지가 나머지를 막지 않는 한 거부한다. 한 메시 안에서 어떤 고체가 다른 고체에 절점 하나나 모서리 하나로만 붙어 있고
  스스로는 고정되지 않은 경우도 거부한다. 다른 까닭으로 내부 강성이 특이해도 거부한다.

| `ReducedSubstructure3D` 필드 | 뜻 | 단위 |
|---|---|---|
| `interface_component` | 남긴 (절점, 축) 쌍. 아래 인터페이스 행의 순서 | |
| `interface_stiffness`, `interface_mass` | 인터페이스 성분으로 줄인 강성과 질량 | N/m, kg |
| `modal_coupling` | 인터페이스 성분과 모드 사이의 질량 결합 | kg¹ᐟ² |
| `fixed_interface_frequency` | 남긴 모드의 진동수 | Hz |
| `constraint_modes`, `fixed_interface_modes` | $\Psi$(절점, xyz, 인터페이스 성분)와 $\Phi$(절점, xyz, 모드) | 1, kg⁻¹ᐟ² |

좌표 $(u_b, q)$에서 강성은 `interface_stiffness`와 $(2\pi f)^2$의 블록 대각이고, 질량의 블록은 `interface_mass`,
`modal_coupling`, 단위행렬이다. 인터페이스에만 걸린 정하중은 `interface_stiffness`로 정확히 풀린다.

## 부품 잇기

- `placements`에는 부품마다 `None`이나 (회전, 이동) 쌍을 준다. 부품의 점 $x$는 $Rx+t$로 간다. 지지도 부품과 함께
  돈다.
- `connections`에는 이을 인터페이스를 적는다. 양쪽 끝은 목록에서 부품의 위치와 인터페이스 이름이다. 한쪽의 모든
  절점에 겹치는 절점이 반대쪽에 정확히 하나씩 있어야 한다. 허용 거리는 두 인터페이스의 가장 짧은 절점 간격의
  1e−6배다. 그렇지 않으면 오류를 내므로, 부품이 모르는 사이에 떨어져 있는 일은 없다.
- `mode_count`는 탄성 모드의 수다. 변형이 없는 운동은 그 앞에 진동수 0으로 온다. 자유로운 구조물은 여섯 개이고, 두
  부품이 함께 쓰는 모서리를 축으로 돌 수 있으면 더 많다. 작은 고유값이 아니라 기하로 세며 `rigid_mode_count`가 그
  수를 알려 준다.
- `mass_normalized_displacement`는 부품마다 (모드, 절점, xyz) 배열 하나이고 조립체의 축을 따른다. 크기가 가장 큰
  성분이 양수다.

## 모드를 몇 개 남길까

조립체의 진동수는 전체 메시의 값보다 낮아지지 않으며, 모드를 늘릴수록 그 값으로 내려간다.
`retained_frequency_limit`는 부품마다 남긴 가장 높은 고정 인터페이스 진동수 가운데 최솟값이다. 모드를 남기지 않은
부품(`mode_count=0`)이 있으면 0이고, 모드를 모두 남긴 부품은 한도를 정하지 않는다. 여기서 잰 세 경우에는
이 한도의 1/3까지의 모든 모드가 전체 메시와 0.53% 안에서 맞았다. 보장된 한계가 아니라 측정한 안내다. 한도의 절반에서는
한 모드가 3.1% 벗어났다. 모드를 늘려 다시 풀어 확인한다.

알루미늄 막대(100 × 40 × 20 mm)와 강철 블록(60 × 40 × 20 mm)을 이은 경우(변위 성분 4,455개), 처음 여섯 탄성 모드에서
전체 메시 대비 진동수 오차의 최댓값:

| 부품마다 남긴 모드 | 5 | 10 | 20 | 40 | 80 |
|---|---:|---:|---:|---:|---:|
| 자유 | 4.3e−1 | 1.6e−3 | 3.4e−4 | 8.9e−5 | 2.5e−5 |
| 한쪽 끝 고정 | 5.3e−3 | 4.9e−4 | 1.0e−4 | 3.4e−5 | 1.3e−5 |

이 값은 축소에서 생긴 오차다. 메시 오차는 [구속된 고체](structural_modes3d.md)에서처럼 따로 더해진다.

## 검증

- 축소 행렬과 조립체 진동수는 scikit-fem 행렬을 따로 축소한 결과와 1.7e−12, 2.6e−11까지 같다.
- 모드를 모두 남기면 scikit-fem 전체 모델, `solve_structural_modes_3d`와 3.4e−12까지 같다.
- 두 부품으로 나눈 축 방향 봉은 균일한 봉의 정확한 Craig–Bampton 진동수(모드를 자른 오차 포함)에 차수
  2.02–2.06으로 수렴한다. 40등분에서 처음 세 탄성 모드의 오차는 0.19% 이하다.
- 강체 운동에는 인터페이스 힘이 없고(2.5e−15), 질량과 관성은 scikit-fem과 같다(2.6e−14).
- 변형 없는 모드의 수: 자유로운 한 쌍 6, 고정 0, 한 면을 롤러로 받침 3, 모서리 하나를 함께 쓰는 두 블록 7, 잇지 않은 두
  부품 12.
- 한 번 줄여 두 번 배치한 부품은 제자리에서 메시를 만든 부품과 1.8e−12까지 같다. 조립체 전체를 (1, 2, 3) 축으로 37°
  돌리고 옮기면 진동수는 4.6e−13만 변한다.
- 크기는 상관없다. 길이 1 µm, 0.1 mm, 1 mm, 1 km인 막대의 무차원 진동수가 1 m 막대와 1e−10까지 같다. 자유롭거나
  고정했을 때, 하나이거나 둘을 이었을 때 모두 그렇다.
- 모서리 하나만 함께 쓰는 두 고체를 한 메시에 넣은 경우: 한쪽 끝만 인터페이스이면 거부한다. 양 끝이면 변형 없는
  모드가 7개이고, 모든 탄성 진동수가 scikit-fem 전체 모델과 1e−9까지 같다.

## 한계

- 선형 사면체, 미소 변형만 다룬다. 감쇠, 초기 응력, 강제 응답은 없다.
- 인터페이스의 절점이 서로 맞아야 한다.
- 정적 형상을 (모든 변위 성분) × (인터페이스 성분) 크기의 밀집 배열로 저장하고, 축소한 문제도 밀집 행렬로 푼다.
  인터페이스를 작게 잡는다. 코어 하나에서 모드 20개를 남길 때 내부 18,360개·인터페이스 459개 성분은 5.1초와
  0.48 GB, 34,650개·693개는 21.4초와 1.15 GB가 들었다. 더 큰 부품은 재지 않았다.
- 마지막으로 남긴 모드가 같은 진동수의 쌍을 가르면 그 쌍에서 어느 방향이 남는지는 임의이고, 조립체 진동수가 그에 따라
  달라질 수 있다. 모드를 하나 더 남기거나 줄인다.
- 회전한 부품의 인터페이스 절점은 한두 방향만 지지할 수 없다.
- simcase 문서와 Studio에서는 쓸 수 없다. Linux에서 확인했다.

[팔 하나를 두 번 쓰는 실행 예제](../../../../../../examples/galerkin/substructured_frame_3d.py) ·
[닫힌 꼴·배치·거부 시험](../../../../../../tests/galerkin/test_substructuring3d.py) ·
[scikit-fem 비교](../../../../../../tests/galerkin/test_crosscheck_skfem_substructuring3d.py)
