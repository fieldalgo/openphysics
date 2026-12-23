# 도는 3D 구성 요소의 진동 (`mechanics.rotating_modes3d`)

[English](../../../../../packages/simcase/mechanics_rotating_modes3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.rotating_modes3d`는 지지된 `3d` 구성 요소 하나의 고유진동수가 회전수에 따라 어떻게 바뀌는지(캠벨 선도), 각
모드가 어느 쪽으로 선회하는지, 안정한지, 임계 회전수가 얼마인지를 구합니다. 원심력의 응력, 스핀 연화, 코리올리 힘을
넣습니다. [`galerkin.rotating_modes3d`](../galerkin/rotating_modes3d.md)에 방법과 한계가 있습니다. 기하, 메시 경로, 경계
이름, 지지, 역학 하중은 [`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md)와 같습니다. [Studio](studio_3d.md#도는-구성-요소)에서
이 유형을 열고, 고치고, 풉니다.

예제 [`rotating_overhung_rotor.json`](../../../../../../examples/simcase/rotating_overhung_rotor.json)은 한쪽 끝을 고정하고
자기 축으로 도는 10 × 10 × 100 mm 강철 축입니다.

```json
{
  "openphysics": "0.3",
  "name": "Square shaft that spins about its own axis, held at one end",
  "geometry": {"version": 1, "components": {"rotor": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 100},
    "background": {"material": null},
    "features": [{"name": "rotor", "type": "layers", "z0": 0,
                  "layers": [{"name": "rotor", "thickness": 100, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
  "physics": {"rotor": {
    "type": "mechanics.rotating_modes3d",
    "supports": {"z0": "fixed"},
    "rotation_axis": [0, 0, 1],
    "position": ["5 mm", "5 mm", "0 mm"],
    "angular_velocity": {"unit": "rpm", "values": [0, 15000, 30000, 45000, 60000]},
    "axisymmetric_rotor": true,
    "critical_speed_count": 2,
    "mode_shape_speed": "30000 rpm",
    "mode_count": 4,
    "element_order": 2}},
  "mesh": {"element_size": "5 mm"}
}
```

```sh
python -m simcase run examples/simcase/rotating_overhung_rotor.json -o rotor
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/rotating_overhung_rotor.json"))
result.frequency[2]                 # 30000 rpm에서 회전 좌표계의 Hz: 316.5, 1312.7, 4397.1, 5373.2
result.critical_angular_velocity    # rad/s: 5137.7, 5137.7 (49062 rpm), 굽힘면마다 하나
```

[`rotating_blade_oblique.json`](../../../../../../examples/simcase/rotating_blade_oblique.json)은 회전축과 45°를 이루어
스스로 도는 힘에 크게 휘는 날개이며 `"static_deformation": "large"`를 씁니다. 10 mm 메시는 빨리 돌도록 고른 것입니다.

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | [`mechanics.modes3d`](mechanics_modes3d.md)와 같음 |
| `physics.<name>.rotation_axis` | 필수. 축의 방향 `[x, y, z]`, 길이는 상관없음. 물체는 이 방향에 대해 오른손 법칙으로 돔 |
| `physics.<name>.position` | 필수. 축 위의 한 점, 단위와 함께. 원점을 지나는 축을 뜻하는 일이 드물어 기본값이 없음 |
| `physics.<name>.angular_velocity` | 필수. 회전수 하나, 또는 서로 다른 0 이상의 회전수 1–100개인 `{"unit": "rpm", "values": [...]}`. 단위는 `rpm`, `deg/s`, `rad/s`. 반대로 돌리려면 `rotation_axis`를 뒤집음 |
| `physics.<name>.supports` | `{경계: "fixed" \| "roller"}`. 이 키나 다음 키 가운데 하나는 필수. 지지는 물체와 함께 돔 |
| `physics.<name>.prescribed_displacement` | [성분별로](#성분별-지지) 0에 잡는 것. 예: `{"x0": {"y": "0 mm", "z": "0 mm"}}` |
| `physics.<name>.prestress_supports`, `.prestress_displacement`, `.traction`, `.gauge_pressure`, `.body_force_density` | 선택. 정적 지지와 하중이며 `mechanics.prestressed_modes3d`와 같음. 물체와 함께 돌므로, 축이 연직이 아니면 무게는 이런 하중이 아님 |
| `physics.<name>.static_deformation` | `"small"`(기본값) 또는 `"large"`, [아래](#작은-정적-변형과-큰-정적-변형) 참고 |
| `physics.<name>.critical_speed_count` | 구할 임계 회전수의 개수, 0(기본값)–20. `"small"`에서만 |
| `physics.<name>.mode_shape_speed` | 목록에 있는 회전수 하나. 거기서의 모드 형상과 정적 변위를 저장함. 없으면 형상을 저장하지 않음 |
| `physics.<name>.axisymmetric_rotor` | `true`이면 물체와 지지가 축에 대해 축대칭이거나, 정사각 축처럼 축에 수직인 두 방향의 강성과 관성이 같다고 밝히는 것. 그러면 요약에 [정지 좌표계의 값](#두-좌표계)이 나옴 |
| `physics.<name>.mode_count` | 필수. 회전수마다 진동수가 가장 낮은 모드 몇 개, 1–100 |
| `physics.<name>.element_order` | 필수. `1`(4절점 사면체) 또는 `2`(10절점 사면체). 선형 사면체는 굽힘에서 잠김 |
| `mesh.element_size` | 필수 |

열 키는 거부합니다. 열응력은 `mechanics.prestressed_modes3d`에서 다룹니다.

## 두 좌표계

**모든 `frequency`는 물체와 함께 도는 좌표계에서 잰 값입니다.** 회전체에 붙인 변형률 게이지가 보는 값이며, 바닥에 고정한
탐침이 보는 값이 아닙니다. `whirl`도 같은 좌표계에서 본 운동 방향입니다. +1은 회전과 같은 방향의 원, −1은 반대 방향의
원, 0은 선회하지 않음입니다.

`"axisymmetric_rotor": true`이면, 단면 전체가 원을 그리는 모드(|`whirl`| 0.95 이상)마다 요약에 `stationary_frame`이
붙습니다. 바닥의 탐침이 보는 진동수 \|Ω ± ω\|와 그 `direction`(`forward`는 앞, `backward`는 뒤)입니다. 두 방향은 같은
것이 아닙니다. 임계 회전수를 넘으면 앞으로 도는 선회가 물체보다 느려서 회전 좌표계에서는 뒤로 돕니다. 예제의 60000 rpm에서
모드 1은 `whirl`이 −1이지만 정지 좌표계에서는 818 Hz로 앞으로 돕니다.

그 밖의 모드는 `"stationary_frame": null`과 까닭을 적습니다. 밝히지 않은 문서에는 이 값이 아예 없습니다. 두 굽힘 강성이
다른 물체는 모드 하나가 정지 좌표계에서 여러 진동수를 갖기 때문입니다. 축대칭인지는 문서를 쓰는 사람이 밝힙니다. 실행은
축에 수직인 두 관성 모멘트가 1 %보다 크게 다를 때만 거부합니다.

## 임계 회전수와 안정성

임계 회전수에서는 회전 좌표계의 진동수 하나가 0이므로, 불평형처럼 물체와 함께 도는 힘이 공진합니다. 축대칭 회전체에서는
전방 동기 선회입니다. 회전수 목록에서 찾지 않고 바로 구합니다.

두 굽힘 강성이 다른 축은 두 임계 회전수 사이에서 모드 하나가 커집니다. 이것은 오류가 아니라 결과입니다. `growth_rate`가
양수, `stable`이 `false`이고 `unstable_speeds`에 그 회전수가 나옵니다. 준 회전수에서만 검사합니다.

## 작은 정적 변형과 큰 정적 변형

`"small"`은 선형 정적 해의 응력을 넣고 변형 전 물체 둘레의 진동을 풉니다. 자기 축으로 도는 회전체에는 이것이 맞습니다.
축과 비스듬한 날개는 도는 힘에 휘므로 이 방식의 진동수가 틀립니다. 정적 해가 물체를 0.01보다 크게 돌리거나 변형시키면
`W-LARGE-STATIC-DEFORMATION`으로 경고하고, 요약의 `static_deformation.first_speed_outside_range`가 목록에서 그런 가장 낮은
회전수를 알립니다. 그때는 `"static_deformation": "large"`로 바꾸십시오. 큰 회전에서 정적 형상을 찾고 그 둘레의 진동을
풉니다. 시간이 몇 배 걸리며, 선형 응력-변형률 법칙이 끝나는 변형률 0.05를 넘으면 경고합니다.

이 경고는 푼 뒤에 나옵니다. `run --strict`는 이때 3으로 끝나고, `accept`로 확인했다고 적을 수 있습니다. 풀기 전에 나오는
[굽힘에 요소가 모자랄 때의 경고](mechanics_elasticity3d.md#굽힘에-요소가-모자랄-때의-경고) `W-P1-LOCKING`과 `W-P2-THIN-PLATE`도 같습니다.

## 성분별 지지

```json
"prescribed_displacement": {"x0": {"y": "0 mm", "z": "0 mm"}, "x1": {"x": "0 mm"}}
```

- **성분은 물체와 함께 도는 좌표계의 전역 x, y, z입니다.** 반지름 방향과 둘레 방향이 아닙니다.
- **축에 수직인 두 성분을 모두** 잡은 면은 자기 평면 안에서 전혀 움직이지 못합니다. 원심력으로 부풀지도, 비틀리지도 못합니다.
  기울거나 축 방향으로 미끄러질 수는 있습니다. 핀 지지이며, 틈새나 강성이 있는 베어링이 아닙니다.
- **축에 수직인 성분을 하나만** 잡으면 한 방향으로만 단단한 지지가 물체와 함께 돕니다. 한 방향이 더 단단한 정지부 베어링이
  아닙니다. `"axisymmetric_rotor": true`와 함께 쓰면 그 선언이 틀리게 되므로 거부합니다.

**양 끝이 핀인 축**은 축 방향으로 미끄러지므로, 문서는 그 운동의 이름과 함께 거부됩니다. 위의 예처럼 길이의 절반을 풀고 가운데
면(`x1`)에서 축 방향 성분을 잡으십시오.

> **절반 모델에는 빠진 임계 회전수가 있습니다.** 가운데에 대해 대칭인 모드만 있기 때문입니다. 축 전체의 둘째, 넷째, … 임계
> 회전수는 결과에 없고, 목록만 보아서는 빠진 것을 알 수 없습니다. 이 목록만으로 운전 범위를 정하지 마십시오.
> 정적 하중도 가운데에 대해 대칭이어야 합니다. 다른 하중은 절반 모델로 풀 수 없습니다.

## 정적 풀이의 지지가 따로 있을 때

`prestress_supports`나 `prestress_displacement`를 주면 정적 풀이에서 진동과 다르게 물체를 잡을 수 있습니다. 이때 잘못될 수 있는 일이 둘이며, 각각
`physics.<name>.prestress_supports`에 경고가 나옵니다.

- `W-PRESTRESS-SUPPORT-RELEASED`: 정적 풀이가 잡은 면이나 그 성분을 진동에서는 놓아줍니다. 그 반력이 일정한 하중으로 남는다고 봅니다.
- `W-PRESTRESS-UNSTABLE`(푼 뒤): 정적 하중과 원심력이 `prestress_supports`만으로는 이미 물체를 좌굴시켰습니다. 결과는 실제로
  있을 수 없는 상태의 것입니다. 회전수마다 `unstable_static_modes`가 그런 모드의 수, 곧 탄성 강성과 응력 강성을 더한 것의
  음의 고유값 수를 알립니다. 스핀 연화는 넣지 않습니다. 임계 회전수 위의 회전체는 좌굴한 것이 아니기 때문입니다. `"large"`에서는
  찾은 형상을 같은 방법으로 검사합니다. 곧은 봉은 이미 좌굴했어도 곧은 채로 풀릴 수 있습니다.

이 검사는 `prestress_supports`를 줄 때만 하며 회전수마다 분해가 한 번 더 듭니다.

## 결과

결과 형식은 `mechanics.rotating_modes3d-result-v1`, 배치는 `rotating-modes3d-p1-node-regions-v1`입니다
(`element_order: 2`에서는 `…-p2-node-regions-v1`). `fields.npz`에는 `mechanics.prestressed_modes3d`와 같은 메시와 잡힌
성분에 더해 다음이 있습니다.

- `angular_velocity`(회전수,), `frequency`, `growth_rate`, `whirl`(회전수, 모드)
- `critical_speed_count`를 주면 `critical_angular_velocity`(개수,)와 `critical_displacement`(개수, 절점, 3)
- `mode_shape_speed`를 주면 복소 `mass_normalized_displacement`(모드, 절점, 3, 시간 인자 exp(−iωt)), 정적
  `displacement`(절점, 3), `relative_residual`(모드,)

`summary.json`의 `speeds` 표에 모든 모드의 값이 있습니다. 회전수마다 따로 정렬하므로 **두 회전수에서 번호가 같아도 같은
모드가 아닐 수 있고**, 서로 엇갈리는 선을 따라가지 않습니다.

같은 메시에서 문서의 실행과 엔진의 직접 호출은 똑같은 배열을 냅니다. `simcase.solve_rotating_modes3d(doc, mesh)`는 이미
있는 메시나 되읽은 메시에서 풀고, `simcase.check_rotating_modes3d`는 `run`이 풀기 전에 거부하는 것을 거부합니다. 다른
형식으로 내보내기는 이 배치를 거부합니다. `fields.npz`를 읽으십시오.

풀어야만 알 수 있어 푼 뒤에 `physics.<name>`의 `E-DOMAIN`으로 거부하는 것은 셋입니다. 임계 회전수가 요청보다 적을 때,
`"large"`의 정적 평형이 없을 때, 회전수가 임계 회전수와 정확히 같을 때입니다.

## 비용

10절점 사면체, 모드 넷, BLAS 스레드 하나, Linux 컨테이너에서 한 경우씩 따로 돌렸습니다. 시간은 메시를 뺀 풀이 시간이고
메모리는 프로세스 전체의 최댓값입니다.

| 경우 | 절점 | 회전수의 수 | 임계 회전수 둘과 모드 형상 | 풀이 | 메모리 |
|---|---|---|---|---|---|
| 예제의 축, 5 mm | 1,681 | 1 | 없음 | 0.9 초 | 0.23 GB |
| 예제의 축, 5 mm | 1,681 | 20 | 함께 구함 | 9.3 초 | 0.24 GB |
| 예제의 축, 2.5 mm | 11,745 | 1 | 없음 | 17 초 | 2.3 GB |
| 예제의 축, 2.5 mm | 11,745 | 2 | 함께 구함 | 76 초 | 2.4 GB |
| 길이 210 mm인 축, 2.5 mm | 24,505 | 1 | 없음 | 34 초 | 4.7 GB |
| 길이 210 mm인 축, 2.5 mm | 24,505 | 2 | 함께 구함 | 127 초 | 4.8 GB |
| 예제의 날개, 5 mm, `"large"` | 5,589 | 1 | 없음 | 5.9 초 | 0.74 GB |

회전수를 하나 더할 때마다 풀이가 한 번 더 들고 메모리는 늘지 않습니다. 큰 두 메시에서 임계 회전수와 형상을 함께 구하는
시간은 회전수 둘을 더 푸는 시간과 비슷했습니다. `element_order: 2`의 크기 한도는 25,333절점이며 여기서 가장 큰 경우가 그 바로 아래입니다. 이 물체들은
가늡니다. **절점 수가 같아도 뭉툭한 물체는 훨씬 많이 듭니다.** 한 면을 고정한 20 mm 정육면체를 회전수 하나와 모드 형상까지
풀 때 3,179절점에서 16초와 0.85 GB, 9,265절점에서 184초와 4.5 GB가 들었습니다. 크기 한도에 가까운 뭉툭한 물체와
`element_order: 1`의 한도인 33,333절점은 재지 않았습니다.

## 검증

[공개된 문제를 문서로 풀기](verification_documents.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

구현 전(2026-12-23)에 정했고 `tests/simcase/test_mechanics_rotating_modes3d.py`와
`tests/simcase/test_crosscheck_skfem_rotating_modes3d_documents.py`에 있습니다. Linux, Python 3.12, OpenBLAS 스레드 하나로
쟀습니다. 모두 충족합니다. 기준 보는 시험용으로 따로 쓴 기하학적으로 정확한 보이며 galerkin과 코드를 나누지 않습니다.

| 검사 | 경우 | 문턱 | 측정 |
|---|---|---|---|
| RM1 | 두 예제, 그리고 재료 둘에 견인력과 다른 정적 지지를 준 문서, 두 요소 차수, `"small"`과 `"large"`. 시험이 적은 SI 입력으로 부른 엔진과 비교. 되읽은 메시와 저장된 파일도 | 모든 배열이 같음 | 같음 |
| RM2 | 한쪽 끝을 고정한 정사각 축, L/b = 10, ν = 0, b/2 크기 10절점 사면체, 첫 임계 회전수의 0, 0.5, 1.5배. 네 진동수를 보와 비교, 정지 때 값 대비 | ≤ 1 % | 0.067 % |
| RM3 | 같은 축의 처음 두 임계 회전수 | ≤ 1 % | 0.0084 % |
| RM4 | 같은 축의 정지 좌표계 진동수와 방향 | ≤ 1 %, 방향 모두 | 0.067 %, 모두 |
| RM5 | 저장된 형상으로 정지 좌표계에서 재구성한 축 끝의 운동 | 진동수 ≤ 1e-9, 방향 | 2.6e-15, 모두 |
| RM6 | 두 임계 회전수 사이의 b × 1.2b 축: 증가율을 보와 비교 | ≤ 5 % | 0.010 % |
| RM7 | 예제의 날개(5 mm 메시)를 끝이 길이의 5분의 1만큼 움직이는 810 rad/s로 돌림: `"large"`를 보와 비교. `"small"`은 경고하고 RM2의 축은 경고하지 않음 | ≤ 1 % | 0.43 % |
| RM8 | 재료 둘, 비스듬한 축, 견인력을 저장된 메시에서 scikit-fem 12.0.2(자체 정적 응력과 행렬)와 비교, 여섯 모드, 두 요소 차수 | ≤ 1e-8 | 5.1e-15 |
| RM9 | 정지 때, 같은 하중의 `solve_prestressed_modes_3d`와 비교 | ≤ 1e-9 | 1.1e-14 |
| RM10 | 축을 mm·GPa·rpm과 m·Pa·deg/s로 적음 | ≤ 1e-9 | 같음 |
| RM11 | 다른 유형의 배포 예제 전부의 바꾸기 전과 후 | 모든 배열이 같음 | 같음(문서 98개, 배열 1243개) |
| RM12 | 10 × 10 × 200 mm 봉을 외팔보로 600 MPa 누른 뒤 양 끝을 고정하고 0과 1000 rpm으로 돌림 | 경고. 불안정한 모드 둘(오일러 하중 103 MPa와 925 MPa 사이) | 그대로임 |
| RM13 | 같은 봉, `mechanics.buckling3d` 문서가 낸 하중의 바로 아래와 위(×(1 ∓ 1e-6)) | 없음, 하나 이상 | 그대로임 |
| RM14 | RM2의 축에 같은 지지를 `prestress_supports`로도 적음, 임계 회전수 위 포함 | 경고 없음, 진동수 ≤ 1e-12 | 없음, 안에 듦 |
| RM15 | RM12의 봉을 `"large"`로 150, 600 MPa | 말없이 풀리지 않음 | 경고, 각각 불안정한 모드 둘 |
| RM16 | 자기 원심력에 눌리는 봉: 다섯 회전수의 개수와 조밀 행렬의 고유값 풀이 | 같음 | 같음 |
| RM17 | 정적 풀이만 잡는 면 | 경고하고 자유 면으로 알림 | 그대로임 |
| RM18 | 두 예제와 `mechanics.prestressed_modes3d`의 예제, 이 검사를 넣기 전과 후 | 모든 배열이 같음 | 같음 |
| P4 | 양 끝이 핀인 정사각 축(20 × 20 × 400 mm, ν = 0)의 절반, b와 b/2의 열 절점 사면체: 첫 임계 회전수와 Timoshenko 보의 17141.3 rpm | ≤ 1 %, 작아짐 | 0.075 %, 0.0044 % |
| P5 | 그다음 대칭 임계 회전수 152,472 rpm | ≤ 2 %, 작아짐 | 0.66 %, 0.042 % |

P4와 P5는 같은 날 나중에 등록한 성분별 지지의 기준이고, 나머지는
`tests/simcase/test_mechanics_prestress_component_supports3d.py`에 있습니다. 지지를 확인하는 시험입니다. 자이로 항은 두 회전수를
0.2 %와 1.7 %만 바꿉니다. RM12–RM18은 같은 날 정적 상태의 검사를 쓰기 전에 정했습니다. RM1, RM9–RM11, RM16, RM18은 정확도가 아니라 일관성 검사입니다. RM2를 b, b/2, b/4 메시로 풀면 0.63 %, 0.067 %, 0.019 %입니다.
일부러 넣은 고장 열아홉 가지를 하나씩 시험했습니다. 축 뒤집기, `position` 무시, 하중이나 경고 빠뜨림, 표의 행과 회전수를
어긋나게 적음, 회전 좌표계의 방향을 정지 좌표계의 방향으로 적음이 그 예입니다. 모두 시험 파일이 실패했습니다.

## 한계

- **지지는 물체와 함께 돕니다.** 한 방향이 다른 방향보다 단단한 정지부 베어링은 적을 수 없습니다. 실제 회전체의 임계
  회전수 위 안정성을 정하는 베어링 감쇠와 내부 감쇠도 적을 수 없습니다.
- 지지는 면의 모든 절점을 잡습니다. 양 끝이 핀인 축은 [대칭 모드](#성분별-지지)만 풀 수 있습니다.
- 일정한 회전수만 다룹니다. 가감속과 불평형 응답은 없습니다.
- `prestress_supports`가 없으면 좌굴한 정적 상태를 따로 경고하지 않습니다. 불안정한 모드(`stable: false`)로 나타나며, 회전이
  그것을 안정시키면 나타나지 않습니다.
- `"large"`에서 임계 회전수는 목록의 두 회전수 사이에서 진동수가 0으로 내려가는 것으로만 볼 수 있습니다.
- 크기 한도는 변위 미지수 100,000개, `element_order: 2`에서는 76,000개입니다. 임계 회전수와 형상을 구할 때마다 행렬을 다시
  조립합니다.
- 등방 상수 재료이며 모든 경계면은 붙어 있습니다. Studio에는 더 작은 한도가 따로 있습니다. Linux에서 검증했습니다.
