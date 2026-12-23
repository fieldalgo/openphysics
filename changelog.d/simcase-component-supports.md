# Added

## English

- `simcase`: **supports by component in the natural frequency, harmonic, random vibration and response spectrum documents.** `"prescribed_displacement": {"x0": {"y": "0 mm", "z": "0 mm"}}` holds chosen components of a face at zero, so a simply supported beam or a plane of antisymmetry can be written. Only the value 0 is taken. The refusal of supports that leave a body free now names the free motions in every 3D mechanics type, such as "translation along x; rotation about y and z"; its code is unchanged, and it points at `prescribed_displacement` when the document has only that key. Studio lists components held in an opened natural frequency document and does not edit them. [Holding single components](docs/packages/simcase/mechanics_modes3d.md#holding-single-components).

## 한국어

- `simcase`: **고유진동수, 조화, 랜덤 진동, 응답 스펙트럼 문서의 성분별 지지.** `"prescribed_displacement": {"x0": {"y": "0 mm", "z": "0 mm"}}`로 면의 고른 성분만 0에 붙잡습니다. 단순지지 보와 반대칭면을 적을 수 있습니다. 값은 0만 받습니다. 물체를 풀어 두는 지지의 거부 문구는 이제 모든 3D 역학 유형에서 풀린 운동의 이름을 적습니다(예: "translation along x; rotation about y and z"). 코드는 그대로이며, 문서에 `prescribed_displacement`만 있으면 그 키를 가리킵니다. Studio는 연 고유진동수 문서의 붙잡힌 성분을 보여 주지만 편집하지는 않습니다. [성분별로 붙잡기](packages/simcase/mechanics_modes3d.md#성분별로-붙잡기).
