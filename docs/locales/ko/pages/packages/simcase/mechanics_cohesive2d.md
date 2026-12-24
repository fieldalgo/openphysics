# 2D 계면의 박리(`mechanics.cohesive2d`)

[English](../../../../../packages/simcase/mechanics_cohesive2d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.cohesive2d`는 `2d` 구성 요소 하나의 두 영역 사이 계면이 벌어지는 과정을 제어 변위 경로를 따라 풉니다. 평면 응력이나 평면 변형률이며 깊이 1미터당입니다. P1 삼각형에서 [`galerkin.cohesive_zone2d.solve_cohesive_zone_2d`](../galerkin/cohesive_zone2d.md)를 부릅니다. 영역은 선형 탄성이고, 두 영역이 공유하는 모든 메시 변에 되돌아가지 않는 손상을 가진 이중선형 혼합 모드 응집 법칙이 있습니다. Python과 명령줄에서 실행하며 Studio는 열지 않습니다.

예제 [`cohesive_double_cantilever_beam.json`](../../../../../../examples/simcase/cohesive_double_cantilever_beam.json)은 10 mm 균열이 있는 30 × 4 × 10 mm 알루미늄 이중 외팔보입니다. 24걸음에 걸쳐 0.36 mm까지 열고, 0.12 mm까지 닫고, 0.4 mm까지 다시 엽니다(삼각형 1,740개, 약 2 s). 힘은 깊이 1미터당 9,840 N에서 최대이고, 균열은 12.97 mm까지 자랍니다.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/cohesive_double_cantilever_beam.json"))
result.solution.force_per_depth        # (S,) N/m, 걸음마다 한 값
result.solution.delaminated_length     # (S,) m, 초기 균열 포함
```

## 키

`materials.<m>`은 영역마다 `youngs_modulus`와 `poisson_ratio`를 줍니다. `mesh.element_size`는 필수이고, `mesh.controls`로 계면을 조밀하게 할 수 있습니다. `physics.<n>`:

| 키 | 뜻 |
|---|---|
| `plane` | 필수: `"stress"` 또는 `"strain"` |
| `interface` | 필수: `lower_region`, `upper_region`, `cohesive_stiffness`(예: `"1e7 MPa/mm"`), `cohesive_normal_strength`, `cohesive_shear_strength`, `mode_i_fracture_energy`, `mode_ii_fracture_energy`, `mixed_mode_exponent`(기본 2) |
| `initial_cracks` | 계면을 따른 선분 `{"from": [x, y], "to": [x, y]}` 20개까지, 처음부터 완전 손상 |
| `prescribed_displacement` | 필수: 성분별 지지, 값은 모두 0 |
| `load_pattern` | 필수: `{경계: {"x": 가중치, "y": 가중치}}`. 깊이당 힘 P는 결과이고, 경계의 몫은 P와 가중치의 곱을 경계에 고르게 나눈 것입니다 |
| `control_pattern` | 필수, 같은 형식: 제어 변위는 경계 평균 변위의 가중 합입니다 |
| `control_displacement` | 필수: 길이 1–500개, 걸음마다 하나. 오르고 내리고 다시 오를 수 있습니다 |
| `relative_tolerance`, `iteration_limit` | Newton 반복, 기본 1e-8과 30 |

열린 끝의 두 팔은 서로 다른 경계입니다. 예제의 `{"boundary": "upper.free_end"}`와 `{"boundary": "lower.left"}`처럼 `boundary_tags`로 이름을 붙이십시오.

**균열은 메시 절점에서 끝납니다.** 끝이 계면 절점에 있지 않으면 가장 가까운 절점을 알리고 거부합니다(`E-DOMAIN`). 끝을 옮기면 균열 길이가 달라지기 때문입니다. 균열 끝에 꼭짓점을 그리십시오. 예제는 위 영역을 곧은 아랫변의 (10, 2)에 점이 하나 더 있는 다각형으로 줍니다.

견인력, 체적력, 하중 배수, 강제 변위, 열 키는 이름을 들어 거부합니다. 공유 변이 없는 계면과 계면에 닿는 셋째 영역도 거부합니다. 메시는 삼각형 100,000개까지입니다.

**멈춘 경로.** 엔진이 어떤 걸음의 평형을 찾지 못하면 `control_displacement`의 `E-PATH-STOPPED`로 실패합니다. 오류에는 수렴한 걸음이 들어 있고(`error.partial`), `simcase run`은 요약에 `complete` false와 `stopped`를 적어 저장합니다. 오류의 말은 마지막으로 수렴한 상태에서 계면이 얼마나 붙어 있는지도 알려 줍니다. 계면을 조밀하게 하거나 걸음을 줄이거나, 계면이 다 떨어지기 전에 경로를 끝내십시오.

두 층이 완전히 떨어지고 그중 하나를 잡는 지지가 없을 때도 `E-PATH-STOPPED`로 멈춥니다. 그 층의 위치가 정해지지 않기 때문입니다. 그 변위 전에 경로를 끝내거나 두 층을 모두 지지하십시오.

## 결과

`fields.npz`에는 계면 절점이 두 겹인 메시, `interface_lower_edges`와 `interface_upper_edges`, `initial_damage`, 엔진의 배열이 있습니다. 걸음마다 `control_displacement`, `force_per_depth`, `load_point_displacement`, 계면 변 양 끝의 `damage`, `delaminated_length`, `process_zone_length`, 깊이당 소산·외력·변형 에너지, 반복 횟수가 있고, 마지막 걸음의 `displacement`, `interface_separation`, `interface_traction`이 [미끄럼, 벌어짐]으로 있습니다. `delaminated_length`는 완전히 손상된 계면 길이의 합이며 초기 균열도 들어갑니다. 균열 끝의 위치가 아니고, 그 앞의 과정대는 빠져 있습니다. `summary.json`은 이력을 다시 싣고 마지막 걸음에서 초기 균열보다 늘어난 길이 `delaminated_length_increase`를 주며, 구성 요소에 `depth`가 있으면 전체 값을 N과 J로 더합니다. 걸음마다 (외력 일 − 변형 에너지 − 소산 에너지) / 외력 일인 `relative_energy_imbalance`와, 엔진의 경고 `warnings`도 줍니다. 균형을 외부 일의 5 % 넘게 움직인 걸음, 연화 영역을 가로지르는 계면 요소가 둘보다 적은 경로, 요소가 연화 영역보다 훨씬 길 때처럼 [아무것도 연화하지 않았지만 균열이 자라야 했던 경로](../galerkin/cohesive_zone2d.md#메시가-보여-주지-못하는-균열)에 나옵니다. 각각 `diagnostics`에 `W-ENGINE`으로도 있어 `--strict`가 셉니다. 에너지 균형은 다른 평형 가지로 옮긴 것을 못 잡습니다. 그 가지에서도 에너지가 맞기 때문입니다([그런 실행](../galerkin/cohesive_zone2d.md)). 걸음을 줄여 비교하십시오. `delaminated_length`가 한 걸음에 크게 뛰는 곳에서 특히 그렇습니다. 첫 걸음에서 이미 계면이 손상되면 그 걸음의 소산이 일에서 모두 빠집니다. 걸음의 일은 사다리꼴로 구하는데, 원점에서 시작하면 변형 에너지와 같기 때문입니다. 힘과 손상에는 영향이 없습니다. 일이 필요하면 탄성에 머무는 걸음으로 시작하십시오.

## 검증

구현 전(2026-12-23)에 등록했습니다. 시험은 `tests/simcase/test_mechanics_cohesive2d.py`입니다. 보의 재료와 팔은 엔진 문서와 같습니다(E = 70 GPa, ν = 0.3, 평면 변형률, H = 2 mm, G_Ic = 300 N/m, G_IIc = 600 N/m, N = 30 MPa, S = 42.4 MPa, K = 1e16 Pa/m). 따로 적지 않으면 길이 60 mm, 균열 20 mm입니다. Linux, Python 3.12에서 쟀습니다.

| 검사 | 경우 | 문턱 | 측정값 |
|---|---|---|---|
| C1 | 예제: `simcase.run`, 명령줄의 `fields.npz`, 시험이 저장된 메시와 계면에서 직접 부른 엔진 | 모든 배열의 SHA-256 동일 | 동일 |
| C2 | 예제를 한 프로세스에서 두 번, 새 프로세스에서 한 번 | 비트 동일 | 동일 |
| C3 | 풀이 전 거부의 코드와 경로 | 모두 | 모두 |
| D1 | 진전 곡선을 보 이론 P = [2(G_Ic E′I)^{3/2}/(3E′Iδ)]^{1/2}과 비교, δ = 0.8–1.2 mm, 요소 크기 0.25·0.125 mm | 최대 오차 ≤ 5 % | 4.03 %, 4.74 % |
| D1 | 같은 비교, 두 크기 | 0.125 mm의 오차가 0.25 mm보다 크지 않음 | **등록, 미충족**: 4.74 % > 4.03 % |
| D2 | 마지막 걸음에서 외력 일 − 변형 에너지 = 소산 에너지, 양쪽 팔 하중: 예제, 그리고 0.5 mm 요소로 1 mm까지 | 외력 일의 1 % 이하 | 0.07 %, 0.08 % |
| D2 | 같은 비교, 위쪽 팔만 하중 | 외력 일의 1 % 이하 | 3 mm에서 0.83 %(요소 크기 0.25 mm), 0.90 %(0.5 mm) |
| D3 | 끝이 갈라진 외팔보(모드 II)의 첫 걸음(1 µm, 손상 없음)을 C = (3a³ + L³)/(2E′H³)과 비교 | ≤ 5 % | 0.12 % |
| D4 | 예제: 손상이 줄지 않음; 0.36 mm로 돌아왔을 때의 힘과 되돌리기 전의 힘 | 상대 1e-6 이하 | 성립; 1.6e-12 |
| D5 | 첫 걸음의 완전 손상 길이와 그린 20 mm | ≤ 1e-9 m | 0 |

**D1.** 두 최대 오차는 모두 비교한 첫 걸음인 0.8 mm에서 나옵니다. 균열이 막 자라기 시작한 곳입니다. 0.9 mm부터는 메시를 조밀하게 하면 오차가 0.65 %에서 0.16 %로 줄어듭니다. 이것은 결과를 본 뒤의 해석이며 판정을 바꾸지 않습니다. 다음에는 새로 돌리기 전에 기준을 등록하고, 0.0625 mm를 셋째 크기로 더해 0.9 mm부터 비교합니다.

**D2, 한쪽 팔: 두 번의 판정.** 미리 고정한 1 mm까지의 경로는 균열이 자라기 전에 끝납니다(불균형 5e-5, 증거로는 약함). 그 결과를 본 뒤 더한 3 mm까지의 경로에서는 2.2 mm부터 균열이 자랍니다.

| 요소 크기, 걸음 | 첫 판정, 고치기 전 엔진 | 둘째 판정, 고친 엔진: 끝, 최대 |
|---|---|---|
| 0.25 mm, 0.1 mm | 3 mm에서 3.5 %, 1 %를 넘음 | −0.83 %, −0.83 %: 충족 |
| 0.25 mm, 0.2 mm | 3.1 mm에서 4.1 %, 1 %를 넘음 | −0.67 %, −0.67 %: 충족 |
| 0.5 mm, 0.1 mm | 2.2 mm에서 멈춤(걸음 0.05·0.2 mm) | −0.90 %, −0.97 %: 충족 |

문턱은 그대로입니다. 고치기 전 엔진은 부분 걸음의 소산 에너지를 마지막 모드 혼합비로만 구했고, 스냅백 제어가 하중 경로를 벗어날 수 있었습니다. 두 판정 사이에 둘 다 고쳤습니다([엔진 문서](../galerkin/cohesive_zone2d.md)). 다른 검사도 고친 엔진에서 다시 돌렸고 판정은 같습니다. D1의 최대 오차는 출력한 자릿수까지 같습니다.

문서는 여기서 아무것도 바꾸지 않습니다. 엔진의 배열을 비트까지 그대로 돌려줍니다(C1). 엔진의 [검증 결과](../galerkin/cohesive_zone2d.md)도 보십시오.

## 한계

- 결과를 쓰기 전에 `relative_energy_imbalance`를 보십시오. 값이 크면 걸음이 일 적분에 너무 크거나 풀이가 하중 경로를 벗어난 것입니다. 값이 작다고 경로를 제대로 따라갔다는 뜻은 아닙니다. 그것은 걸음을 줄인 실행으로 확인합니다. 한쪽 팔만 당기는 것 같은 혼합 모드 하중에서는 1 %까지 남습니다(D2).
- 계면 하나, 곧은 변, 작은 변위, 등방 선형 탄성 영역, P1 삼각형, 0 지지만 됩니다.
- 계면 메시가 과정 영역을 분해해야 합니다. 요약에 가장 긴 계면 변과 과정 영역 길이가 있습니다. 연화 영역에 요소가 적으면 하중이 톱니처럼 움직이고 실행이 멈출 수 있습니다([엔진의 한계](../galerkin/cohesive_zone2d.md#한계)). 멈추면 하중 걸음을 더 나누고, 정확도를 높이려면 계면 요소를 줄이십시오.
- D1의 고운 단계와 D2의 1 mm 경로는 몇 분이 걸려 `OPENPHYSICS_COHESIVE2D_FULL=1`일 때만 돕니다. 3 mm까지의 경로는 0.5 mm 요소의 것만 시험(slow)에 있습니다.
- 독립 도구와 비교하지 않았습니다. 엔진에서도 이 응집 정식화를 가진 허용 라이선스 도구를 찾지 못했습니다.
- macOS와 Windows에서는 돌리지 않았습니다.
