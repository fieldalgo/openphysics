# Fixed

## English

- galerkin: **a steady species fed only by fluxes starts Newton above zero.** `solve_species_transport` starts a species with no prescribed concentration and no mass transfer at q·l/D (q its largest constant inward flux, l the square root of the domain area). Before, 2A → 0 fed by a flux failed from c = 0 with a singular Jacobian. The steady closure check refuses above 1e-2 of the largest balance term, not 1e-6: a converged closure is the sum of the residual rows and grows with the mesh.

## 한국어

- galerkin: **플럭스로만 공급되는 정상 화학종은 Newton을 0보다 큰 값에서 시작합니다.** `solve_species_transport`는 지정 농도도 물질 전달도 없는 화학종을 q·l/D(q는 가장 큰 상수 유입 플럭스, l은 영역 넓이의 제곱근)에서 시작합니다. 전에는 플럭스로 공급되는 2A → 0이 c = 0에서 특이 야코비안으로 실패했습니다. 정상 closure 검사의 거부 기준은 가장 큰 수지 항의 1e-6이 아니라 1e-2입니다. 수렴한 closure는 잔차 행의 합이라 격자가 커질수록 커지기 때문입니다.
