# Fixed

## English

- `galerkin`: **the gap-coupled thermoelasticity takes h from each gap edge's mean gap.** The nodal P1 displacement differs between the two ends of an edge at the element scale, where the exact gap can be uniform; a gap interpolated linearly along the edge made h vary with it. h = k_gas / ḡ is now constant on each edge, ḡ the mean of the edge's end gaps, and `heat_transfer_coefficient` has one value per edge. The registered exactness on single-row meshes (≤ 1e-11), missed before with 1.6e-6, 1.6e-7 and 1.0e-8, is now met at 1.1e-14, 1.6e-14 and 6.7e-14; the other closed-form results are unchanged in their reported digits. A new check refuses a relaxed iteration that only the increment test can stop. The relaxed case's increment ratio stays registered, not met (1.3e-6 and 6.4e-6 against 1e-6), with its diagnosis. [Two-way gap coupling](docs/packages/galerkin/thermal_mechanical_workflow.md#two-way-gap-coupling).

## 한국어

- `galerkin`: **간극 연성 열탄성이 h를 간극 변마다의 평균 간극에서 잽니다.** P1 절점 변위는 정확한 간극이 균일한 곳에서도 변 양 끝에서 요소 규모로 다릅니다. 변을 따라 선형으로 보간한 간극은 h를 그에 따라 변하게 했습니다. 이제 h = k_gas / ḡ는 변마다 일정하고(ḡ는 변 양 끝 간극의 평균), `heat_transfer_coefficient`는 변마다 값 하나입니다. 전에 1.6e-6, 1.6e-7, 1.0e-8로 놓친 한 줄 메시의 등록 정확성(≤ 1e-11)을 이제 1.1e-14, 1.6e-14, 6.7e-14로 충족합니다. 다른 닫힌 꼴 결과는 보고 자릿수에서 그대로입니다. 증분 판정만 반복을 멈출 수 있는 이완 반복을 거부하는 확인을 새로 둡니다. 이완 사례의 증분 비는 진단과 함께 등록 기준 미충족으로 남습니다(1e-6에 대해 1.3e-6, 6.4e-6). [양방향 간극 연성](packages/galerkin/thermal_mechanical_workflow.md#양방향-간극-연성).
