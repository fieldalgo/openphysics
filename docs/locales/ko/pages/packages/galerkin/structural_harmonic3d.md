# 구속된 3D 고체의 강제진동

[English](../../../../../packages/galerkin/structural_harmonic3d.md)

`galerkin.structural_harmonic3d.solve_structural_harmonic_3d`는 정현파 하중을 받는 구조물의 정상 주기 변위와 탄성 응력을 계산한다. 주파수마다 사면체 메시에서 선형 연립방정식을 푼다. 메시는 `Mesh3D`(선형 사면체, 굽힘에 너무 뻣뻣함) 또는 모서리가 곧은 `QuadraticMesh3D`(10절점 사면체)이다. 후자에서는 N이 모서리 절점도 세고, 지지가 그 절점도 잡아야 하며, 응력은 요소마다의 부피 평균이다.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d

mesh = box_mesh(.12, .018, .012, 32, 4, 4)
clamp = {(n, a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
response = solve_structural_harmonic_3d(
    mesh, youngs_modulus=70e9, poisson_ratio=0., mass_density=2700.,
    prescribed_displacement=clamp, frequency=[0., 500., 700., 900.],
    traction={"x1": (0., 0., 1000.)}, stiffness_proportional_damping_coefficient=1e-5,
)
tip = response.displacement[:, mesh.boundary["x1"], 2].mean(axis=1)
print(np.abs(tip) * 1e6, np.angle(tip, deg=True))  # micrometres and degrees
```

길이 단위는 m이다. 영률(Pa), 푸아송비, 질량 밀도(kg/m³)를 스칼라 또는 재료 영역 이름별 사전으로 주고 지지점의 구속 변위를 0으로 준다. 분리된 고체마다 강체 운동을 구속한다. `frequency`는 0 이상의 Hz를 담은 1차원 배열이며 입력 순서대로 결과를 반환한다. 균일한 직교 성분 체적력 밀도(N/m³)와 이름을 붙인 외부 면의 일정한 표면력(Pa)에 복소 진폭을 줄 수 있다. 이 하중은 주파수 전체에 적용된다. 각 하중 성분은 $f(t)=\operatorname{Re}(\hat f e^{-i\omega t})$ 규약의 최대 진폭이다.

$\omega=2\pi f$에서 $[K-\omega^2 M-i\omega C]\hat u=\hat F$를 푼다. 레일리 감쇠행렬은 $C=\alpha M+\beta K$이다. 0 이상인 `mass_proportional_damping_coefficient`($\alpha$, s⁻¹)와 `stiffness_proportional_damping_coefficient`($\beta$, s)를 생략하거나 `None`을 주면 해당 감쇠 기여는 0이다. 0 Hz에서는 정적 탄성 해석으로 환원된다. 무감쇠 고유진동수에서는 정상 응답이 유일하게 정해지지 않는다. 유한한 공진 응답을 구할 때는 물리적 감쇠를 입력한다.

| 결과 | 배열 형태 | 의미 |
|---|---|---|
| `frequency` | (F,) | 입력 순서의 주파수(Hz) |
| `displacement` | (F,N,3) | 절점 복소 변위(m) |
| `stress` | (F,T,3,3) | 대칭 복소 탄성 응력(Pa), 인장이 양수 |
| `reaction_force` | (F,N,3) | 동적 지지 반력(N), 자유 성분은 0 |
| `relative_residual` | (F,) | 자유 성분 평형의 무차원 상대 잔차 |

F, N, T는 각각 주파수, 절점, 사면체 개수이다. 응력은 탄성 변형률에서 계산한다. 동적 지지 반력에는 관성과 레일리 감쇠의 기여도 들어간다. 양의 실수 하중을 기준으로 비교할 때 이 시간 규약에서 양의 변위 위상은 응답의 시간 지연을 뜻한다. 각 주파수에서 감쇠 가중치를 포함한 강성항, 관성항, 외력항의 노름 합으로 자유 성분의 잔차를 나눈다. 상대 잔차가 1e−6을 넘으면 오류를 반환한다. 모델은 초기 응력이 없는 고체의 소변형 선형 응답을 가정한다.

작거나 가늘지 않은 메시에서는 진동수마다 복소 대칭 행렬을 절점 위치로 한 번 만든 중첩 분할 순서와 대각 피벗으로 분해하고, 풀이마다 반복 정제를 한 번 한다. 절점 11,000개에서 진동수 하나가 18초에서 6.7초로, 1.19 GB에서 0.83 GB로 줄었다. 피벗 검사나 확인 풀이에서 떨어진 분해는 2026-12-24 이전처럼 SciPy의 기본 순서로 다시 한다. 무감쇠 고유진동수의 1e-9 안 144가지에서 거부는 모두 같았다. 결과는 반올림만큼 바뀌었고, 뭉툭한 고체에서는 가장 큰 값의 7e-13 이하이다. 얇은 판(두께가 길이의 0.002–0.03)에서는 4.5e-7까지 바뀌었다. 이 변경에 등록한 기준 1e-10은 여기서 **등록, 미충족**이다. 그 행렬은 조건이 나쁘다. 판 60번을 반복 정제한 해와 견주면 이전 분해는 5.0e-7까지, 새 분해는 3.0e-7까지 벗어난다. 새 분해가 더 가까운 것이 37번, 두 배 넘게 먼 것이 8번이다(다른 프로세서 핵에서는 35번과 11번).

실행 예제에서는 120 × 18 × 12 mm 외팔보 끝면에 아래쪽으로 총 1 N을 가한다. 사면체 10,368개의 메시에서 첫 굽힘 고유진동수는 719.92 Hz이다. 이 모드의 감쇠비를 2%로 설정하면 끝면 평균 변위의 진폭은 0 Hz에서 2.855 µm, 첫 고유진동수에서 69.197 µm이며 이때 변위가 하중보다 89.92° 늦는다. 메시를 사면체 34,992개로 세분화하면 첫 고유진동수는 698.76 Hz, 정적 진폭은 3.033 µm, 해당 고유진동수에서 진폭은 73.518 µm이다. 검증 시험에서는 봉의 메시를 세분화하며 축방향 파동의 해석해에 수렴하는지 확인하고, 두 재료로 만든 고체의 변위·탄성 응력·지지 반력을 scikit-fem으로 독립 조립한 모드 중첩 해와 비교한다.

[외팔보 주파수 스윕 예제](../../../../../../examples/galerkin/cantilever_frequency_response_3d.py) · [해석해 비교](../../../../../../tests/galerkin/test_structural_harmonic3d.py) · [독립 유한요소 비교](../../../../../../tests/galerkin/test_crosscheck_skfem_structural_harmonic3d.py) · [고유진동수와 모드 형상](structural_modes3d.md)

4절점 사면체는 가늘거나 얇은 고체의 굽힘에서 너무 뻣뻣합니다. 두께에 걸친 요소가 6개보다 적으면 처짐은 작게, 진동수는 높게 나오며, 풀이가
이를 [경고합니다](slender_solid3d.md).
## 선형 사면체가 지나치게 뻣뻣할 때

선형 사면체에서는 응답이 대략 7 % 넘게 틀린 진동수가 절반 이상이거나, 어느 진동수에서 변형 에너지의 10 %보다 많은 몫이 요소 사이 응력 차에 있으면
`LockingWarning`을 냅니다. 문서에서는 `W-P1-LOCKING`으로 나옵니다.

한 진동수에서의 추정은 그 에너지를 하중이 한 일 |f·u|로 나눈 값입니다. 강성이 δK만큼 크면 f·u는 1차로 −u·δK·u만큼 달라지고, 응력 차의 에너지가
u·δK·u를 대신합니다. 맞춘 상수는 없으며, 7 %는 170개 사례를 보고 정했습니다. 적은 요소로 굽는 것과 파장당 요소가 모자란 것을 함께 알아봅니다. 봉은
파장당 10~16개, 굽는 막대는 두께에 8개가 필요했습니다. 공진 근처에서는 |f·u|가 에너지보다 작아서 강성의 작은 오차가 응답의 큰 오차가 됩니다. 훑기는
어떤 메시로도 그런 곳을 지나므로 몇 군데만으로는 경고하지 않습니다. **고운 메시에서도 감쇠 없는 공진 바로 곁의 응답은 경고 없이 크게 틀릴 수 있습니다.**
새 봉과 외팔보 200개에서 10 % 넘게 틀린(훑기는 오차의 가운데값) 118개를 모두 알렸고, 2 % 안의 59개에는 경고가 없었습니다.

**센 당김에 겹친 굽힘은 놓칩니다.** 추정이 에너지를 판단하기 때문이며, 아래의 풀이에서도 같습니다. 길이가 두께의 8배이고 두께에 요소가 2개인 외팔보에 옆 하중과
그 30배의 당김을 함께 걸면, 옆 움직임이 참값의 0.53~0.55배인데 경고가 없습니다. 한 방향으로 나눈 메시에서 곧은 막대를 축으로 당길 때 옆으로 조금 새는
움직임도 보지 않습니다.

`solve_vibroacoustic_3d`는 고체 부분에 같은 검사를 합니다. `solve_structural_transient_3d`는 변형 에너지가 가장 큰 저장 시각에 그 몫이 7 %를 넘으면,
`solve_explicit_dynamics_3d`도 재료가 항복하기 전까지 그렇게, `solve_linear_buckling_3d`는 모드에서 7 %를 넘으면 경고합니다. `solve_piezoelectric_modes_3d`는 c^E에 변형률을 곱한 값의
차가 모드에서 10 %를 넘으면 경고하고, `solve_piezoelectric_harmonic_3d`에는 [따로 정한 문턱](../simcase/piezoelectric_harmonic3d.md)이 있습니다.
