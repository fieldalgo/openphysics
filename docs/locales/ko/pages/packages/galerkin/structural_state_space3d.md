# 구조물의 상태 공간 모델

[English](../../../../../packages/galerkin/structural_state_space3d.md) | **한국어**

`galerkin.structural_state_space3d.reduce_structure_3d`는 3D 고체의 작은 진동을 방정식 수십 개로 줄입니다. 들어가는 힘과 나오는 움직임에는 이름이 있습니다. `join_state_space`는 여러 부품의
모델을 이어 붙입니다. 부품 하나가 바뀌면 그 부품만 다시 줄이면 됩니다. **결합한 모델에는 자체 오차 추정이 없습니다.** 부품마다 추정을 확인하십시오.

```python
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_state_space3d import RigidInterface, join_state_space, reduce_structure_3d


def bar(start, length):                                           # quadratic elements: linear ones are far too stiff in bending
    box = box_mesh(length, 0.03, 0.02, 6, 2, 1)
    return QuadraticMesh3D(Mesh3D(box.nodes + [start, 0, 0], box.tets, tagged_faces=box.tagged_faces))


steel = dict(youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0, stiffness_proportional_damping_coefficient=1e-6)
root, tip = bar(0.0, 0.2), bar(0.2, 0.1)
clamp = {(int(n), a): 0.0 for n in root.boundary["x0"] for a in range(3)}
seam = (0.2, 0.015, 0.01)                                         # both parts name the same reference point

first = reduce_structure_3d(root, rigid_interfaces={"seam": RigidInterface("x1", position=seam)}, mode_count=8,
                            prescribed_displacement=clamp, **steel)
second = reduce_structure_3d(tip, rigid_interfaces={"seam": RigidInterface("x0", position=seam), "end": RigidInterface("x1")},
                             mode_count=8, **steel)
arm = join_state_space({"root": first, "tip": second}, connections=[("root.seam", "tip.seam")])
print(arm.natural_frequency[:3], arm.frequency_limit)             # Hz

time = np.linspace(0.0, 0.05, 1001)
force = {name: 0.0 for name in arm.input_names}
force["tip.end.force_z"] = np.sin(2 * np.pi * 150.0 * time)       # N
history = arm.simulate(time=time, inputs=force)
deflection = history.output[:, arm.output_names.index("tip.end.displacement_z")]
print(abs(deflection).max(), arm.rebuild(history.state[-1], body="tip").shape)
```

## 모델

    q'' + damping_rate q' + (2 pi natural_frequency)^2 q = input_matrix u,    y = output_matrix q

- **`RigidInterface`**는 한 태그의 면을 기준점(기본값은 면의 중심)과 함께 움직이는 강체로 만듭니다. 입력 `name.force_x` ... `name.moment_z`(N, N m) 6개와 출력
  `name.displacement_x` ... `name.rotation_z`(m, rad) 6개가 생깁니다. **강체로 만든 면은 물체를 더 뻣뻣하게 합니다.** 단단한 플랜지나 볼트로 조인 블록이 있는 곳에 쓰십시오.
- 다른 **입력**은 면의 `TractionInput`(Pa)과 `BodyForceInput`(N/m³)이며 방향을 정합니다. 다른 **출력**은 정한 방향의 `PointDisplacementOutput`(m)입니다.
- **지지**는 값이 0인 `prescribed_displacement`입니다. 경계면이 있는 부품은 지지가 없어도 됩니다. 강체 운동이 맨 앞에 오며 진동수는 정확히 0입니다.
- **감쇠**는 [조화 해석](structural_harmonic3d.md)과 같은 `mass_proportional_damping_coefficient`와 `stiffness_proportional_damping_coefficient`, 또는 모든 모드에 같은
  `modal_damping_ratio`입니다.
- **결합**하려면 두 기준점이 같아야 합니다. 모든 부품의 두 비례 계수가 같으면 감쇠가 그대로 남고, 아니면 `join_state_space`에 `modal_damping_ratio`를 주십시오.

`simulate`는 정지 상태에서 시작하며, 주어진 시각 사이에서 선형으로 변하는 입력, 또는 `hold=True`이면 일정한 입력에 대해 정확합니다. `frequency_response`는 시간 인자 exp(−iωt)를
씁니다. `rebuild(state)`는 모든 절점의 변위를 줍니다.

## 범위와 정확도

모델은 경계면 운동과 하중의 정적 형상, 그 형상의 첫 관성 보정, 경계면을 고정한 가장 낮은 모드 `mode_count`개로 이루어집니다. 정적 응답은 전체 메시와 같습니다.

- `frequency_limit`은 빠진 모드 가운데 가장 낮은 진동수의 3분의 1입니다. 이를 넘는 요청, 1/(2π `frequency_limit`) 안에 몇 단계로든 자기 변화 범위의 절반보다 많이 변하는 입력, 제곱평균제곱근의 10분의 1을 넘는 부분이
  그 위에 있는 입력, 그 주기의 5분의 1보다 짧은 이력에는 `StateSpaceRangeWarning` 경고를 냅니다.
  **이 규칙은 오차를 제한하지 않습니다.** 모델에 없는 공진에 입력의 9.9 %가 놓이면 감쇠가 0.1 %일 때 오차가 81 %입니다.
- `estimated_relative_error`는 모델의 감쇠를 넣고, 오차의 영향이 가장 큰 공진을 고른 진동수 5개에서 전체 문제의 해와 비교한 값입니다. **그 진동수에서 잰 값이지
  상한이 아닙니다.** `modal_damping_ratio` 하나만 주면 남기지 않은 모드에서 그 비율이 뜻하는 바는 빠져 있습니다(아래 경우에서 6e-5 이하). **이 값은 비율 2 %에서만 확인했습니다.** 비율이 0.5이면 추정이 1e-6인데 모델은 1e-3 벗어난 경우를 검토에서 찾았습니다. 결합한 모델에는 추정이 없습니다.
- 지지가 그 방향으로 잡고 있는 하중이나 출력의 점은 아무 일도 하지 않습니다. `NoEffectWarning`이 그 이름을 알리고, 오차는 0입니다.
- 메시 자체의 오차는 들어 있지 않습니다. 한계까지의 모드나 입력에 대한 정적 응답에서 1차 사면체가 지나치게 뻣뻣하면 `LockingWarning`이 알립니다. 판에
  눌린 고무 패드가 그런 경우입니다. 굽힘과 거의 비압축성인 물체에는 `QuadraticMesh3D`를 쓰십시오.
  더 작은 오차에는 경고가 없습니다. 검토에서 푸아송 비가 0.45인 1차 메시의 패드가 9–12 % 더 뻣뻣했습니다.

## 검증

판정 기준은 첫 실행 전에 등록했습니다. "전체"는 같은 강체 면을 가진 전체 이산 문제로, 시험이 직접 조립합니다. 봉은 0.4 × 0.03 × 0.02 m의 2차 메시이고, 한쪽을 고정하거나 자유롭게
두며, 모드 5, 10, 20개를 남깁니다. 시험은 `tests/galerkin/test_state_space_structure3d.py`입니다.

| 경우 | 기준값 | 측정 | 판정 기준 |
|---|---|---|---|
| 한계까지의 고유진동수 | 전체 | 1.8e-7 | 5e-3, 반올림을 넘어 낮아지지 않을 것 |
| 정적 응답, 조건수 4e7 | 전체 | 2.2e-10 | 1e-9 |
| 끝에 0.1 kg과 1 kg 질량이 있는 외팔보, 20 / 40칸 | 보 이론 | 0.48 / 0.24 % | 0.5 %, 감소 |
| 주파수 응답, 진동수 50개, 감쇠 2 % | 전체 | 4.5e-5 | 출력마다 가장 큰 응답의 1e-2 |
| 같은 응답, 한쪽을 고정하고 당기는 봉 | 닫힌 형태 | 3.0e-5 | 1e-2 |
| 같은 응답, 끝에 질량이 있는 보 | 보 이론 | 9 % | 1e-2: 충족하지 못함, 아래 참고 |
| 다른 진동수 50개와 모든 공진에서 본 오차 추정, 감쇠 0.1 %, 2 %, 비례 | 전체 | 추정의 1.7배 이하. 모드마다 2 %이면 추정보다 6e-5 큼 | 추정의 3배 |
| 결합한 두 부품: 진동수 / 응답 | 강체 단면이 있는 한 메시의 전체 문제 | 1.6e-6 / 1.9e-7 | 5e-3 / 1e-2 |
| 고정한 면과 강체 판 사이의 고무 패드 10 × 100 × 100 mm, 1차, 푸아송 비 0.49, 0.499, 0.4999 / 0, 0.3 | – | 경고 / 경고 없음 | 경고 / 경고 없음 |
| 같은 패드, 2차, 0.3에서 0.4999까지 | – | 경고 없음 | 경고 없음 |
| 경계면 없이 면력을 받는 패드 1 × 1 × 0.1 m: 1차 0.4999 / 1차 0.3 / 2차 0.4999 | – | 경고 / 없음 / 없음 | 경고 / 없음 / 없음 |
| 임의의 상자 20개: 저장된 에너지와 해 준 일 | 자기 자신 | 넘지 않음 | 1e-12 |
| m와 mm, 이름 순서 바꿈 | 자기 자신 | 1.7e-11, 1.8e-11 | 1e-9 |

첫 실행에서는 전체 문제와 비교한 주파수 응답이 최대 17 %까지 벗어나 기준을 넘었습니다. 정적 형상에 관성 보정이 없었기 때문입니다. 그 결과를 본 뒤 보정을 넣었고(사후 변경), 표는 두 번째 실행의 값입니다.

그 패드에서 푸아송 비가 0.4999이면 판은 1 N마다 1차 사면체로 5.8e-10 m, 2차로 1.73e-8 m 움직여 30배 차이가 납니다.

검토에서 이전 판이 말없이 틀리는 경우를 찾아 고쳤습니다. 모드만 살펴 경고 없이 지나간 그 패드, 여러 단계로 나뉜 급변, 한계를 크게 넘지만 촘촘히 준 입력(52 % 오차)과, 가는 부품에 아주 작고 단단한 부품을 결합한 모델(진동수 17 % 오차)입니다.

**등록했으나 충족하지 못함:** 끝에 질량이 있는 보의 응답은 보 이론과 가장 큰 값의 1 % 이내로 같아야 했다. 첫 공진에서 40칸이면 9 %, 20칸이면 19 % 다르다. 보 이론은 전단과 고정된 단면을
빼므로 첫 진동수가 0.24 % 다르고, 감쇠가 2 %인 공진은 그 차이를 여러 배로 키운다.

두 모델을 각자의 첫 진동수에 대한 같은 비율에서 비교하면(결과를 본 뒤 고른 비교) 응답의 차이는 40칸에서 0.5 %, 20칸에서 0.9 %입니다.

**등록했으나 충족하지 못함:** 그 패드의 더 촘촘한 1차 메시(푸아송 비 0.49, 20 × 50 × 50칸, 변위 성분 약 164,000개)는 `LockingWarning`을 낼 것으로 예상했으나 내지 않았다. 예상이
틀렸다. 이 메시에서 판은 4 × 24 × 24칸의 2차 사면체에서보다 1.2 % 덜 움직일 뿐이다. 1차 4 × 16 × 16칸이면 11 % 덜 움직이는데 역시 경고가 없고, 2 × 8 × 8칸이면 29 % 덜 움직이고 경고가 나온다. 큰 메시는
시험 밖에서 한 번, 오차 추정 없이 실행했다. 추정에 쓰는 분해가 11 GB에 들어가지 않았다.

### 아주 가늘고 긴 물체

아주 가늘고 긴 물체는 변위가 크고 변형률이 작아 반올림이 문제가 됩니다. 그래서 축소할 때와 오차를 추정하는 전체 해석에서 강성이 절점 사이의 차이에 작용하게 하고, 전체 해석을 그것으로 바로잡습니다.
한쪽 끝을 고정하고 반대쪽 끝이 강체인 40 mm × 1 mm 알루미늄 띠, 감쇠 2 %:

| 띠, 길이 방향 칸 수 | 이전의 오차 추정 | 지금 | 이전의 끝 정적 변위 오차 | 지금 | 이전의 한계까지 응답 오차 | 지금 |
|---|---|---|---|---|---|---|
| 1 m, 25 | 1.9 % | 1.8e-5 | 9e-5 | 1.3e-6 | 측정 안 함 | 측정 안 함 |
| 2 m, 50 | 39 % | 1.3 % | 5e-3 | 1e-5 | 13 % | 0.02 % |
| 2 m, 100 | 60 % | 0.37 % | 5e-4 | 4e-5 | 1.5 % | 0.08 % |
| 4 m, 100 | 311 % | 32 % | 2.3e-2 | 3.5e-4 | 51 % | 0.7 % |
| 1.5 m와 1.5 m의 L자, 73 | 41 % | 0.05 % | 2.2e-2 | 4e-6 | 48 % | 0.008 % |

뒤의 네 열은 같은 방법을 80비트로 계산한 값과 비교한 것입니다. 띠의 판정 기준(정적 변위 1, 2, 4 m에서 1e-4, 1e-3, 3e-3, 오차 추정 1 m에서 1e-3, 2 m에서 3 %와 1 %)은 연구 결과를 본 뒤 정했고, L자의 기준(2e-3)은 실행하기 전에
정했습니다. 모두 충족합니다.

**4 m에서는 오차 추정이 지나치게 큽니다.** 비교 기준인 전체 해석이 첫 공진에서 더는 수렴하지 않기 때문입니다. 한계가 더 높은 모델은 그 진동수를 검사하지 않을 수 있어, 모델의 정확도는 그대로인데 추정은
작게 나옵니다(모드 21개에서 1.4e-5). 8 m 띠는 거부합니다. 만드는 시간은 변위 성분 28,431개에서 1.14배입니다(기준 1.3배).

**등록했으나 충족하지 못함:** 함께 제공하는 예제 `state_space_arm`의 응답은 이 변경 전과 1e-9 이내로 같아야 했다. 한 응답이 첫 공진에서 1.2e-9 다르다. 이전 결과는 80비트 결과와 1.1e-9, 새 결과는
2.9e-10 떨어져 있다.

코어 하나에서 잰 시간(기준 없음): 변위 성분 7,749개면 만드는 데 7 s, 28,431개면 28 s이고, 그 뒤 2,000단계에 0.03 s입니다.
속이 찬 정육면체가 비용이 가장 큽니다. 변위 성분이 46,875개인 2차 메시는 5–6분과 3.2 GB가 들었고, 107,811개는 13 GB에 들어가지 않았습니다.

## 한계

- 등방성 선형 탄성과 작은 운동만 다룹니다. 접촉, 초기 응력, 회전, 변하는 경계면은 없고 응력은 출력할 수 없습니다.
- 경계면은 강체이며 절점을 공유할 수 없습니다. [Craig–Bampton 부분 구조](substructuring3d.md)는 경계면의 모든 절점을 탄성으로 남기지만 진동수만 줍니다.
- 재료와 형상은 모델 안에 고정됩니다.

[파일과 FMU](state_space_export.md) · [열 문제의 상태 공간 모델](state_space3d.md) · [구조 모드](structural_modes3d.md) · [조화 응답](structural_harmonic3d.md)
