# 구속된 3D 고체의 고유진동수

[English](../../../../../packages/galerkin/structural_modes3d.md)

Python 함수 `solve_structural_modes_3d`는 초기 응력이 없는 고체의 미소 무감쇠 자유진동을 계산한다. 낮은 고유진동수부터 지정한 개수만큼 주파수와 절점 모드 형상을 돌려준다.

```python
from galerkin.mesh3d import box_mesh
from galerkin.structural_modes3d import solve_structural_modes_3d

mesh = box_mesh(0.12, 0.018, 0.012, 48, 6, 6)
clamp = {(n, a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
modes = solve_structural_modes_3d(
    mesh, youngs_modulus=70e9, poisson_ratio=0.0, mass_density=2700.0,
    prescribed_displacement=clamp, mode_count=2,
)
tip_shapes = modes.mass_normalized_displacement[:, mesh.boundary["x1"], :]
print(modes.frequency)
```

좌표 단위가 m인 정합 선형 사면체 메시를 사용한다. 영률(Pa), 푸아송비, 질량 밀도(kg/m³)는 각각 스칼라 또는 모든 재료 영역 이름에 대응하는 사전으로 준다. 변위 성분 번호와 구속 조건은 [정적 탄성](elasticity3d.md)과 같다. 지지점의 구속 변위를 0으로 주고 분리된 고체마다 강체 운동 6개를 제거한다. 나머지 표면의 표면력은 0이다. `mode_count`는 자유 변위 성분 수 이하의 양의 정수이며 기본값은 1이다.

등방 탄성 강성행렬과 일관 질량행렬에서 구속된 성분을 제거한 뒤 $K u = (2\pi f)^2 M u$를 푼다. `frequency`는 Hz 단위의 실수 고유진동수를 오름차순으로 담는다. `mass_normalized_displacement`는 (모드, 절점, xyz) 배열이며 단위는 kg⁻¹ᐟ²이다. 각 모드를 열로 모은 $U$는 $U^T M U = I$를 만족한다. 모드 진폭은 이 정규화로 정해지며 부호는 임의다. 반복 고유진동수에서는 해당 모드 부분공간이 정해진다. `relative_residual`은 모드별 자유 성분에서 계산한 $\|Ku-\lambda Mu\|/\||K||u|\|$이다. `relative_rounding_estimate`는 반올림 오차가 각 고유진동수를 얼마나 바꿀 수 있는지 알린다([가는 물체](#가는-물체)). 강제 응답, 초기 응력, 감쇠는 별도 모델이 필요하다.

## 가는 물체

가는 물체의 복원력은 큰 절점력끼리의 작은 차이이다. 그 큰 힘의 반올림 오차는 어떤 해법을 쓰더라도 고유진동수를 바꾼다. `relative_rounding_estimate`는 각 **고유진동수**(제곱이
아님)의 상대 변화를 추정한 값이다.

$$b = |u|^T (\varepsilon\,|K|\,|u| + |r|) / (2\lambda), \qquad r = Ku - \lambda Mu.$$

- 1 %를 넘으면 `FrequencyRoundingWarning` 경고를 내고, 10 %를 넘으면 거부한다.
- 거부할 때 두 원인을 말한다. 선 위의 절점만 공유하는 두 부품 같은 기구이거나, 배정밀도로 풀기에는 너무 가는 물체이다.

이 추정은 넉넉하지만 엄밀한 상한은 아니다. 길이 방향으로 10절점 요소 80칸인 정사각 단면 외팔보를 하중 없이 [`solve_prestressed_modes_3d`](prestressed_modes3d.md)로 푼 결과(가장 낮은 모드
넷):

| 길이 / 두께 | 오일러–베르누이와의 가장 큰 차이 | 가장 큰 추정 | 결과 |
|---:|---:|---:|---|
| 100 | 0.20 % | 0.0001 % | 돌려줌 |
| 300 | 0.21 % | 0.008 % | 돌려줌 |
| 1000 | 0.26 % | 0.9 % | 돌려줌 |
| 3000 | – | 10 % 초과 | 거부 |

차이는 메시 오차이며 40칸에서 80칸으로 가면 반으로 준다. 같은 선형 메시의 고유값을 50자리로 구해 비율 10, 100, 1000에서 비교하면, 실제 오차는 모든 모드에서 추정보다 작았고 커도 그
7분의 1이었다.

**등록했으나 충족하지 못함:** 같은 봉을 m, mm, µm로 풀 때 추정이 1e-3 이내로 같아야 했다. 추정에는 반올림이 우연히 남긴 잔차가 들어 있어 단위마다 다르다. 추정은 최대 50 %
달랐고, 비율 1000에서는 0.85 %와 1.01 %여서 경고가 단위에 따라 나오기도 한다. 표의 봉 가운데 어떤 단위에서는 받고 다른 단위에서는 거부한 것은 없다.

## 외팔보 검증

패키지가 설치된 환경에서 저장소 루트의 `python examples/galerkin/cantilever_modes_3d.py`를 실행한다. 직사각형 외팔보의 치수는 120 × 18 × 12 mm이며 $E=70$ GPa, $\rho=2700$ kg/m³, $\nu=0$이다. 낮은 두 모드는 각각 두께 방향과 폭 방향으로 굽힌다.

| 사면체 수 | 1차 모드 (Hz) | 2차 모드 (Hz) |
|---:|---:|---:|
| 1,296 | 819.54 | 1,172.97 |
| 10,368 | 719.92 | 1,055.19 |
| 34,992 | 698.76 | 1,032.13 |
| 오일러–베르누이 세장보 근사 | 685.43 | 1,028.15 |

가장 세밀한 메시에서 보 이론과의 차이는 1.94%, 0.39%이다. 3D 고체 모델은 전단 변형과 회전 관성을 포함한다. 이 예제에서는 성긴 선형 사면체 메시가 굽힘 강성을 크게 평가한다. 별도의 두 재료 시험에서는 같은 메시로 scikit-fem이 독립적으로 조립한 첫 다섯 주파수와 모드 형상을 대조하고, 질량 직교성과 자유 성분의 평형 잔차를 확인한다.

[실행 예제](../../../../../../examples/galerkin/cantilever_modes_3d.py) · [독립 비교 시험](../../../../../../tests/galerkin/test_crosscheck_skfem_structural_modes3d.py)
