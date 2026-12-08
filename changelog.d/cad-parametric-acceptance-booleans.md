# Added

## English

- `simcase`: **CAD parametric modelling acceptance: consumed bodies, boolean tool lists, touching tools and faces without a reference.** Seven registered cases follow the amended version 5 contract. A later feature or boolean that names a body an earlier boolean consumed is refused with `CAD_FEATURE_ORDER`, and the refusal names the body and the boolean. A boolean whose tools are empty, include its own body or repeat a body is refused with `CAD_SCHEMA`. A cut, intersection or hole whose tool only touches the body is refused as `apart`. A join that shares only an edge is `disconnected`, and one that shares a face gives one body. A merged face meshes as an insulated face, and no face label without a reference reaches a saved heat record. [CAD parametric modelling acceptance](docs/packages/simcase/cad_parametric_acceptance.md).

## 한국어

- `simcase`: **CAD 매개변수 모델링 수용 기준: 소비된 몸체, 불리언 도구 목록, 닿기만 하는 도구, 참조 없는 면.** 수정된 버전 5 계약에 맞춰 등록 사례 일곱 개를 더했습니다. 앞선 불리언이 소비한 몸체를 이후 특징이나 불리언이 가리키면 `CAD_FEATURE_ORDER`로 거부하고, 그 몸체와 불리언을 알려 줍니다. 도구가 비었거나 자기 몸체를 포함하거나 같은 몸체가 두 번 있는 불리언은 `CAD_SCHEMA`로 거부합니다. 도구가 몸체에 닿기만 하는 빼기, 교차, 구멍은 `apart`로 거부합니다. 모서리만 공유하는 결합은 `disconnected`이고, 면을 공유하는 결합은 몸체 하나가 됩니다. 합쳐진 면은 단열 면으로 메시되며, 참조 없는 면의 이름은 저장된 열 해석 기록에 들어가지 않습니다. [CAD 매개변수 모델링 수용 기준](packages/simcase/cad_parametric_acceptance.md).
