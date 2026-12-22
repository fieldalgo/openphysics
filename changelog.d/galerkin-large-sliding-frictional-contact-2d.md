# Added

## English

- galerkin: **Coulomb friction with large sliding in 2D**. `galerkin.contact2d.solve_large_sliding_frictional_contact_2d` solves frictional contact of planar P1 bodies whose contact geometry is evaluated in the current configuration, so bodies can slide with friction over many elements. The slip increment is the mortar-weighted relative motion since the previous step, measured with the current coupling; a rigid translation of all bodies causes no slip, and the first step measures slip from the reference configuration. A rigid cylinder in full sliding matches the exact plane-strain solution (pressure shifted to the trailing side) to F5SUMMARY. The Coulomb law holds node by node to round-off; the total forces along fixed axes differ from the ratio μ by about 0.077 a/R, because the contact surface is tilted in the current configuration. A node on the Coulomb bound with zero slip keeps its state (tie tolerance 1e-10), so a slide followed by a hold converges. Existing contact2d results are bit-identical. [Usage, validation and limits](docs/packages/galerkin/contact2d.md#friction-with-large-sliding).

## 한국어

- galerkin: **2D 대미끄러짐에 Coulomb 마찰을 더했습니다**. `galerkin.contact2d.solve_large_sliding_frictional_contact_2d`는 접촉 형상을 현재 형상에서 계산하는 평면 P1 물체의 마찰 접촉을 풀어, 물체가 요소 여러 개를 지나 마찰을 받으며 미끄러질 수 있습니다. 미끄럼 증분은 앞 단계 이후의 mortar 가중 상대 운동을 현재 결합으로 잰 것입니다. 모든 물체를 함께 강체 병진하면 미끄럼이 없고, 첫 단계는 기준 형상에서 미끄럼을 잽니다. 완전히 미끄러지는 강체 원통은 정확한 평면 변형률 해(압력이 뒤쪽으로 치우침)와 F5SUMMARYKO 같습니다. Coulomb 법칙은 노드마다 반올림 오차까지 성립합니다. 다만 현재 형상에서 접촉면이 기울어지므로, 고정 축 방향 합력의 비는 μ와 약 0.077 a/R 다릅니다. 미끄럼 0으로 Coulomb 한계 위에 있는 노드는 상태를 유지하므로(동점 허용 오차 1e-10), 미끄러진 뒤 멈추는 경로도 수렴합니다. 기존 contact2d 결과는 비트까지 같습니다. [사용법, 검증, 한계](packages/galerkin/contact2d.md#대미끄러짐에서의-마찰).
