# 3D 계면의 박리(`mechanics.cohesive3d`)

[English](../../../../../packages/simcase/mechanics_cohesive3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.cohesive3d`는 `3d` 구성 요소 하나의 두 층 사이 계면이 벌어지는 과정을 제어 변위 경로를 따라 풉니다. 10절점 사면체에서 [`galerkin.cohesive_zone3d.solve_cohesive_zone_3d`](../galerkin/cohesive_zone3d.md)를 부릅니다. 영역은 선형 탄성이고, 두 층이 공유하는 모든 메시 면에 되돌아가지 않는 손상을 가진 이중선형 혼합 모드 응집 법칙이 있습니다. Python과 명령줄에서 실행하며 Studio는 열지 않습니다. 키는 [`mechanics.cohesive2d`](mechanics_cohesive2d.md)를 따릅니다.

| 예제 | 하중 | 크기 | 결과 |
|---|---|---|---|
| [`cohesive3d_double_cantilever_beam.json`](../../../../../../examples/simcase/cohesive3d_double_cantilever_beam.json) | 벌림(모드 I), 0.5 mm까지 열고 0으로 닫았다가 0.55 mm까지 16걸음 | 16 × 3 × 3 mm, 미지수 3,924개, 약 12 s | 최대 25.2 N, 균열이 5.1–5.4 mm 자람 |
| [`cohesive3d_end_loaded_split.json`](../../../../../../examples/simcase/cohesive3d_end_loaded_split.json) | 전단(모드 II), 1.45 mm까지 13걸음 | 24 × 3 × 3 mm, 미지수 5,337개, 약 16 s | 균열이 3.5–3.7 mm 자람 |

둘 다 짧게 끝나도록 메시가 거칠고 계면이 약합니다(15 MPa). 가운데 면에 롤러를 두고 폭의 절반만 풀므로, 보 전체의 힘은 결과의 두 배입니다.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/cohesive3d_double_cantilever_beam.json"))
result.solution.force                                  # (S,) N, 걸음마다 한 값
result.arrays()["delaminated_length_increase"]     # (S, 4) m, 가운데 면에서 자유 가장자리 쪽으로
```

## 키

`materials.<m>`은 영역마다 `youngs_modulus`와 `poisson_ratio`를 줍니다. `mesh.element_size`는 필수입니다. `physics.<n>`:

| 키 | 뜻 |
|---|---|
| `interface` | 필수: `lower_regions`와 `upper_regions`(영역 목록), `cohesive_stiffness`(예: `"1e7 MPa/mm"`), `cohesive_normal_strength`, `cohesive_shear_strength`, `mode_i_fracture_energy`, `mode_ii_fracture_energy`, `mixed_mode_exponent`(기본 2) |
| `initial_cracks` | 쌍 `{"lower_region": .., "upper_region": ..}`: 두 영역이 맞닿은 면 전체가 처음부터 완전 손상 |
| `supports`, `prescribed_displacement` | 경계별 `fixed`나 `roller`, 또는 성분별 값. 값은 모두 0 |
| `load_pattern` | 필수: `{경계: {"x": 가중치, "y": 가중치, "z": 가중치}}`. 힘 P는 결과이고, 경계의 몫은 P와 가중치의 곱을 경계에 고르게 나눈 것입니다 |
| `control_pattern` | 필수, 같은 형식: 제어 변위는 경계 평균 변위의 가중 합입니다 |
| `control_displacement` | 필수: 길이 1–500개, 걸음마다 하나. 오르고 내리고 다시 오를 수 있습니다 |
| `front` | 선택: `growth_axis`(`"x"`, `"y"`, `"z"`)와 `strip_count`(기본 5, 최대 50) |
| `relative_tolerance`, `iteration_limit` | Newton 반복, 기본 1e-8과 30 |

**균열은 영역으로 그립니다.** 아래 영역과 위 영역이 만나는 모든 면이 계면이고, 같은 쪽 영역끼리는 붙어 있습니다. 한 층을 예제의 `cracked`와 `bonded`처럼 두 조각으로 그리고, 떨어진 채 시작할 쌍을 지정하십시오. 그러면 두 조각의 경계가 균열 앞면이 되고 메시가 그 선을 따릅니다. 열린 끝의 두 팔은 `{"boundary": "cracked.x0"}`처럼 `boundary_tags`로 이름을 붙이십시오.

견인력, 체적력, 하중 배수, 강제 변위, 접촉, 열 키는 이름을 들어 거부합니다. 서로 닿지 않는 층, 계면에 닿는 셋째 영역, 계면 전체를 덮는 균열도 거부합니다.

**크기.** 메시는 변위 미지수 100,000개까지이며, 넘으면 풀기 전에 거부합니다. 시간은 빠르게 늘어납니다. 미지수 30,800개와 25걸음에 12분, 미지수 80,500개와 25걸음에 2시간 걸렸습니다. 모두 다른 작업과 함께 코어 하나로 돌린 값입니다.

**멈춘 경로.** 엔진이 어떤 걸음의 평형을 찾지 못하면 `control_displacement`의 `E-PATH-STOPPED`로 실패합니다. 오류에는 수렴한 걸음이 들어 있고(`error.partial`), `simcase run`은 요약에 `complete` false와 `stopped`를 적어 저장합니다. 오류의 말은 마지막으로 수렴한 상태에서 계면이 얼마나 붙어 있는지도 알려 줍니다. 계면을 조밀하게 하거나 걸음을 줄이거나, 계면이 다 떨어지기 전에 경로를 끝내십시오.

두 층이 완전히 떨어지고 그중 하나를 잡는 지지가 없을 때도 `E-PATH-STOPPED`로 멈춥니다. 그 층의 위치가 정해지지 않기 때문입니다. 그 변위 전에 경로를 끝내거나 두 층을 모두 지지하십시오.

**만들어 둔 메시로 풀기.** `simcase.solve_cohesive3d(document, mesh)`는 `simcase.build_thermal3d_mesh`가 만든 메시로 풀며, 결과는 `simcase.run`과 비트까지 같습니다. `on_step(done, count)`는 수렴한 걸음마다 불리고, 여기서 예외를 내면 실행이 취소됩니다.

## 결과

`fields.npz`에는 계면 절점이 두 겹인 메시, `interface_lower_faces`와 `interface_upper_faces`, `interface_axes`, `initial_damage`, 엔진의 배열이 있습니다. 걸음마다 `control_displacement`, `force`, `load_point_displacement`, 계면 면마다 세 점의 `damage`, `delaminated_area`, `process_zone_area`, 소산·외력·변형 에너지, `softening_zone_element_count`, 반복 횟수가 있고, 마지막 걸음의 `displacement`, `interface_separation`, `interface_traction`이 `interface_axes`의 [sliding_1, sliding_2, opening]으로 있습니다. `summary.json`은 이력을 다시 싣고, 넓이에서 초기 균열을 뺀 `delaminated_area_increase`를 더합니다.

`front`를 주려면 계면이 좌표면에 평행한 평면이어야 합니다. 폭을 같은 너비의 띠로 나누고, 걸음마다 띠 안의 손상 1인 넓이를 띠 너비로 나눈 `delaminated_length`, 초기 균열에서 늘어난 길이, `process_zone_length`, 가장 긴 길이에서 가장 짧은 길이를 뺀 `front_spread`를 줍니다.

**다음 셋은 주의해서 읽으십시오.**

- *박리 넓이와 길이는 균열 앞면의 위치가 아닙니다.* 손상 1만 셉니다. 그 앞의 과정 영역(손상이 0과 1 사이)은 들어 있지 않으며, 그 길이는 첫 예제에서 약 3.5 mm, 둘째 예제에서 6.3 mm입니다.
- *띠의 값은 띠 너비에 걸친 평균*이며, 한 점의 앞면이 아닙니다.
- *`relative_energy_imbalance`는 풀이가 하중 경로를 벗어나지 않았다는 증거가 아닙니다.* 걸음마다 (외력 일 − 변형 에너지 − 소산 에너지) / 외력 일입니다. 다른 평형으로 옮겨 간 풀이도 균형이 맞을 수 있습니다. 걸음을 줄인 실행과 힘과 넓이를 비교하십시오.

`warnings`는 엔진의 경고를 그대로 싣습니다. 에너지 균형을 깨는 걸음, [아무것도 연화하지 않았지만 균열이 자라야 했던 경로](../galerkin/cohesive_zone2d.md#메시가-보여-주지-못하는-균열)(요소가 연화 영역보다 훨씬 길 때), 견인이 0으로 떨어지는 영역을 가로지르는 요소가 약 둘보다 적은 계면에 경고가 나옵니다. 뒤의 경우에는 힘이 요소 크기와 걸음에 따라 달라질 수 있습니다. 그 요소 수가 걸음마다의 `softening_zone_element_count`이며, 연화가 없으면 요약에 `null`로 적습니다([엔진 문서](../galerkin/cohesive_zone3d.md)). 첫 걸음에서 이미 계면이 손상되면 그 걸음의 소산이 일에서 모두 빠집니다. 걸음의 일을 사다리꼴로 구하기 때문입니다. 일이 필요하면 탄성에 머무는 걸음으로 시작하십시오.

## 검증

[공개된 문제를 문서로 풀기](verification_documents.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

구현 전(2026-12-23)에 등록했습니다. 시험은 `tests/simcase/test_mechanics_cohesive3d.py`에 있고, 1.5 mm의 D1과 D3은 느린 시험인 `test_mechanics_cohesive3d_propagation.py`에 있습니다. 전파 실행 D1–D4는 엔진 문서의 재료와 팔(E = 70 GPa, ν = 0.3, H = 2 mm, 폭 20 mm의 절반, G_Ic = 300 N/m, G_IIc = 600 N/m, N = 30 MPa, S = 42.4 MPa, K = 1e16 Pa/m)로 된 45 mm 보입니다. 1 mm의 D1, D4, 위쪽 팔에만 하중을 건 D2의 두 실행은 시험 모음 밖에서 한 번 돌렸습니다. 기준은 scikit-fem으로 푼 3D 선형 탄성 파괴역학이고, 에너지 해방률이 앞면을 따라 고르게 될 때까지 균열 앞면을 옮겼습니다. D1과 D4의 문턱은 규칙 메시에서 엔진이 낸 결과를 알고 정했습니다. Linux, Python 3.12에서 쟀습니다.

| 검사 | 경우 | 문턱 | 측정값 |
|---|---|---|---|
| C1 | `simcase.run`, 명령줄의 `fields.npz`, 시험이 저장된 메시에서 직접 부른 엔진 | 모든 배열의 SHA-256 동일 | 동일 |
| C2 | 한 프로세스에서 두 번, 새 프로세스에서 한 번 | 비트 동일 | 동일 |
| C3 | 풀이 전 거부의 코드와 경로 | 모두 | 모두 |
| C4 | 같은 메시를 축마다 100 mm 옮긴 것 | 힘과 손상 1e-9 이내 | 성립 |
| C5, C7, C8 | 배열의 이름·단위·성분; 엔진 경고의 전달; 띠와 늘어난 길이 | 모두 | 모두 |
| C6 | 메시 나누기: 부피와 넓이; 절점 수 | 1e-12; 정확히 | 성립 |
| D1 | 이중 외팔보(균열 20 mm), 벌림 0.97–1.6 mm의 하중, 요소 크기 1.5 mm | 오차 ≤ 8 % | 1.48 % |
| D1 | 같은 비교, 1 mm | 오차 ≤ 5 % | 0.76 % |
| D1 | 같은 비교, 두 크기 | 1 mm의 오차가 1.5 mm보다 크지 않음 | 0.76 %와 1.48 % |
| D2 | 마지막 걸음에서 외력 일 − 변형 에너지 = 소산 에너지, 양쪽 팔 하중, 1.5 mm | 외력 일의 1 % 이하 | 0.06 % |
| D2 | 같은 비교, 위쪽 팔만 하중 | 외력 일의 1 % 이하 | 0.42 % |
| D2 | 위쪽 팔만 하중, 걸음을 반으로 줄인 실행과 비교 | 힘과 넓이 1 % 이내 | 힘 4e-9 % 이내, 넓이 같음 |
| D3 | 끝이 갈라진 외팔보(균열 26 mm), 1.5 mm: 첫 걸음(1 µm, 손상 없음)의 유연도 | ≤ 5 % | 0.47 % |
| D3 | 같은 보, 변위 1.95–2.1 mm의 하중 | ≤ 5 % | 0.72 % |
| D4 | 이중 외팔보의 앞면, 1 mm, 띠 5개, 벌림 두 곳: 띠 값에서 전체 평균을 뺀 값과 기준 | ≤ 1 mm, 가운데가 가장자리보다 앞섬 | 벌림 1.05 mm에서 0.07 mm, 1.30 mm에서 0.12 mm; 두 곳 모두 가운데가 앞섬 |
| D4 | ν = 0: `front_spread` | ≤ 1 mm | 0.33 mm |
| D5 | 첫 예제: 손상이 줄지 않음; 0.5 mm로 돌아왔을 때의 힘 | 상대 1e-6 이하 | 성립 |
| D6 | 같은 문서를 미터와 밀리미터로 쓴 것 | 배열 1e-9 이내 | 성립 |

등록한 기준은 모두 충족했습니다. ν = 0이면 팔이 폭 방향으로 휘지 않아 앞면이 거의 곧아야 합니다. 따라서 `front_spread` 0.33 mm(1.5 mm에서는 0.44 mm)는 대체로 메시만으로 생기는 차이입니다. 띠 사이의 차이가 이보다 작으면 앞면의 모양으로 읽지 마십시오. D4의 띠 값은 기준 균열의 평균 길이가 24 mm와 27 mm인 벌림에 가장 가까운 하중 걸음의 값입니다.

문서는 여기서 아무것도 바꾸지 않습니다. 엔진의 배열을 비트까지 그대로 돌려줍니다(C1). 엔진의 [검증 결과](../galerkin/cohesive_zone3d.md)도 보십시오.

## 한계

- 계면 하나와 법칙 하나, 작은 변위, 등방 선형 탄성 영역, 0 지지만 됩니다.
- 지지와 하중은 경계 전체에 걸리며 선이나 점에는 걸 수 없고, 균열 입구의 벌림으로 제어할 수 없습니다. 그래서 롤러 셋이 필요한 ENF(end-notched flexure) 시험은 쓸 수 없고, 모드 II는 끝이 갈라진 외팔보로 풉니다.
- 완전히 떨어진 뒤까지 풀려면 두 층이 각각 지지로 잡혀 있어야 합니다.
- 계면 메시가 과정 영역을 분해해야 합니다. 자라는 방향으로 요소를 넷 이상 두고 두 크기를 비교하십시오. 요약에 가장 긴 계면 변이 있고, 위의 경고는 요소가 약 둘보다 적을 때만 나옵니다.
- 상자로 그린, 가장자리가 곧은 균열만 시험했습니다.
- 이 응집 정식화를 가진 독립 도구와 비교하지 않았습니다.
- macOS와 Windows에서는 돌리지 않았습니다.
