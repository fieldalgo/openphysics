# Fixed

## English

- `simcase`: **`thermal.conjugate2d`, `thermal.conjugate3d` and `species.transport2d` report an inlet that carries less than its velocity prescribes.** With one element across a 2D duct a third of the flow was missing without notice, and in a 3D duct 15 to 43 % (elements of 0.6 to 4 mm in a 2 mm duct). The warning `W-PRESCRIBED-FLOW` now says so, and the summary gives `prescribed_flow` (`requested` and `actual`; in the `flow` block for the species). The solutions do not change. [Conjugate heat](docs/packages/simcase/conjugate_heat.md), [species](docs/packages/simcase/species_transport2d.md).

## 한국어

- `simcase`: **`thermal.conjugate2d`, `thermal.conjugate3d`, `species.transport2d`가 지정한 속도보다 적게 들어오는 입구를 알립니다.** 2D 덕트를 요소 하나가 가로지르면 유량의 3분의 1이, 3D 덕트에서는 15–43 %(2 mm 덕트에 0.6–4 mm 요소)가 아무 말 없이 사라졌습니다. 이제 `W-PRESCRIBED-FLOW` 경고가 이를 알리고, 요약이 `prescribed_flow`(`requested`와 `actual`, 화학종은 `flow` 블록 안)를 줍니다. 해는 바뀌지 않습니다. [복합 열전달](packages/simcase/conjugate_heat.md), [화학종](packages/simcase/species_transport2d.md).
