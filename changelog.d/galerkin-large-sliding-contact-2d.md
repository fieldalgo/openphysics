# Added

## English

- galerkin: **large sliding for 2D frictionless contact**. `galerkin.contact2d.solve_large_sliding_contact_2d` evaluates the mortar pairing, normals and gaps in the current configuration and updates them by a fixed-point iteration in every load step, so bodies can slide over many elements. The bulk stays small strain (exact for large rigid translations, not for large rotations). A rigid cylinder slid over 40 element widths reproduces the exact Hertz field to H1SUMMARY, and the path and single-step solves agree to 1.2e-11. The two-material patch test is not exact to the registered 1e-9 (3.5e-5 in displacement): the bulk transmits equal traction per reference length, the current-configuration pairing equal force per current length. Existing contact2d results are bit-identical. [Usage, validation and limits](docs/packages/galerkin/contact2d.md#large-sliding).

## 한국어

- galerkin: **2D 마찰 없는 접촉에 대미끄러짐을 더했습니다**. `galerkin.contact2d.solve_large_sliding_contact_2d`는 mortar 짝짓기·법선·틈을 현재 형상에서 계산하고 하중 단계마다 고정점 반복으로 갱신하므로, 물체가 요소 여러 개를 지나 미끄러질 수 있습니다. 몸체는 소변형 그대로입니다(큰 강체 병진에는 정확하고 큰 회전에는 그렇지 않음). 요소 폭 40개를 미끄러지는 강체 원통은 정확한 Hertz 장을 H1SUMMARYKO 재현하고, 경로 풀이와 한 단계 풀이는 1.2e-11 안에서 같습니다. 두 재료의 패치 시험은 등록한 1e-9로 정확하지 않습니다(변위 3.5e-5). 몸체는 기준 길이당 같은 견인을, 현재 형상의 짝짓기는 현재 길이당 같은 힘을 전하기 때문입니다. 기존 contact2d 결과는 비트까지 같습니다. [사용법, 검증, 한계](packages/galerkin/contact2d.md#대미끄러짐).
