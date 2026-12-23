# Added

## English

- `galerkin`, `simcase`: **static mechanics documents say when linear cells are too stiff.** Linear triangles and tetrahedra on a coarse mesh bend too little, by up to 80 %, and lock in nearly incompressible materials; the run was silent. `mechanics.elasticity2d`, `mechanics.thermoelastic2d`, `mechanics.elasticity3d` and `mechanics.thermoelastic3d` now report `W-P1-LOCKING` with the estimated error when it is about 10 % or more, and take `accept` for it. The estimate is the new `galerkin.stress_recovery.linear_cell_stiffness`, which compares the stress with its average over neighbouring cells. No result changes. It gives one number per connected body, so a thin arm beside a heavily loaded block can still be 69 % off in silence. [Estimate and limits](docs/packages/galerkin/stress_recovery.md).

## 한국어

- `galerkin`, `simcase`: **정적 역학 문서가 1차 셀이 지나치게 뻣뻣하면 알립니다.** 성긴 메시의 1차 삼각형과 사면체는 최대 80 %까지 덜 굽고 거의 비압축성인 재료에서 잠기는데, 실행은 말이 없었습니다. 이제 `mechanics.elasticity2d`, `mechanics.thermoelastic2d`, `mechanics.elasticity3d`, `mechanics.thermoelastic3d`는 추정 오차가 10 % 안팎을 넘으면 그 값과 함께 `W-P1-LOCKING`을 내고, 이에 대한 `accept`를 받습니다. 추정은 새 `galerkin.stress_recovery.linear_cell_stiffness`가 응력을 이웃 셀 평균과 비교해서 합니다. 결과는 바뀌지 않습니다. 이어진 물체마다 수 하나를 주므로, 크게 눌린 블록 옆의 얇은 팔은 69 % 틀려도 여전히 말이 없을 수 있습니다. [추정과 한계](packages/galerkin/stress_recovery.md).
