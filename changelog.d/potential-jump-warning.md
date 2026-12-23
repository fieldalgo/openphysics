# Added

## English

- `simcase`: **`W-POTENTIAL-JUMP` warns where two boundaries at different potentials meet with no gap**, in `em.electrostatics2d`, `em.electrostatics3d` (also between conductors of its `capacitance_matrix`), `electrochemistry.secondary2d` and `electrochemistry.tertiary2d`. The charge or current near such a corner grows by the same amount at every halving of the element, so it is a value of the mesh: a 4 × 2 mm two-layer lid at 5 V gives 3.92, 4.99, 6.04 and 7.11 pC at 0.25 to 0.03 mm. Leave a gap, or use a boundary away from the corner. `em.charged_particles3d` warns too, for the largest electric field and for paths close to the corner. Results do not change, and no shipped example warns. [Shared nodes](docs/packages/simcase/em_electrostatics2d.md#shared-nodes-the-order-of-prescribed_electric_potential-decides).

## 한국어

- `simcase`: **전위가 다른 두 경계가 틈 없이 맞닿으면 `W-POTENTIAL-JUMP`가 경고합니다.** `em.electrostatics2d`, `em.electrostatics3d`(`capacitance_matrix`의 도체 사이 포함), `electrochemistry.secondary2d`, `electrochemistry.tertiary2d`에 붙습니다. 이런 모서리의 전하나 전류는 요소를 반으로 줄일 때마다 같은 양만큼 커지므로 메시의 값입니다. 5 V인 4 × 2 mm 두 층 뚜껑의 전하는 0.25~0.03 mm에서 3.92, 4.99, 6.04, 7.11 pC입니다. 틈을 두거나 모서리에서 떨어진 경계를 쓰세요. `em.charged_particles3d`도 가장 큰 전기장과 모서리 가까이 지나는 궤적에 대해 경고합니다. 결과는 바뀌지 않으며, 경고가 뜨는 배포 예제는 없습니다. [공유 절점](packages/simcase/em_electrostatics2d.md#공유-절점-prescribed_electric_potential의-순서가-정함).
