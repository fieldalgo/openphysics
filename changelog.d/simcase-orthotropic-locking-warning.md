# Fixed

## English

- `simcase`, `galerkin`: **orthotropic solids and swelling parts that are too stiff on linear tetrahedra are told.** `mechanics.elasticity3d` and `mechanics.thermoelastic3d` with an orthotropic material, and `mechanics.hygrothermal3d` on its default four-node tetrahedra, gave deflections up to 77 % too small, or forces several times too large, without `W-P1-LOCKING`. They are now judged by the same estimate; `galerkin.stress_recovery.linear_cell_stiffness` takes an `elasticity_tensor`. The numbers are unchanged. [Too stiff linear cells](docs/packages/galerkin/stress_recovery.md#in-documents).

## 한국어

- `simcase`, `galerkin`: **1차 사면체에서 너무 뻣뻣한 직교이방성 물체와 팽윤하는 부품을 알립니다.** 직교이방성 재료가 있는 `mechanics.elasticity3d`와 `mechanics.thermoelastic3d`, 기본값인 4절점 사면체의 `mechanics.hygrothermal3d`는 `W-P1-LOCKING` 없이 처짐을 최대 77 % 작게, 힘을 몇 배 크게 냈습니다. 이제 같은 추정으로 판단하며, `galerkin.stress_recovery.linear_cell_stiffness`가 `elasticity_tensor`를 받습니다. 값은 그대로입니다. [너무 뻣뻣한 1차 셀](packages/galerkin/stress_recovery.md#문서에서).
