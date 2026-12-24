# Added

## English

- `galerkin`: **a lithium-ion cell in the porous-electrode (P2D, Doyle–Fuller–Newman) model.** `galerkin.lithium_ion.solve_constant_current_discharge` discharges one cell sandwich at a constant current (or rests it): P1 elements in x and in a spherical particle at every electrode node, a concentrated-solution electrolyte (κ(c), D_e(c), the thermodynamic factor, the transference number), symmetric Butler–Volmer on the particle surface, backward Euler from a consistent start, and a lower voltage cut-off located to 1e-9 V. A judged step whose step-doubling estimate of its voltage error exceeds 1 mV warns; inputs a unit slip would give (a radius in µm, mol/L, a rate constant off by F, a C-rate above 20, a time beyond the stoichiometries) warn before the run. Validated against closed forms (Newman–Tobias, the single-particle model, the sphere with a constant flux, the steady electrolyte, cosine relaxation, the rest voltage), mesh and time-step studies, and PyBaMM 26.12.1.0's DFN as a stored reference, on a synthetic parameter set only; the criteria not met are on the page. [Lithium-ion cell](docs/packages/galerkin/lithium_ion.md).

## 한국어

- `galerkin`: **다공성 전극(P2D, Doyle–Fuller–Newman) 모형의 리튬 이온 전지.** `galerkin.lithium_ion.solve_constant_current_discharge`는 전지 한 겹을 정전류로 방전하거나 휴지합니다: x 방향과 전극 절점마다의 구형 입자에서 P1 요소, 농후 용액 전해질(κ(c), D_e(c), 열역학 인자, 수송수), 입자 표면의 대칭 Butler–Volmer, 일관된 시작에서의 후진 Euler, 1e-9 V까지 위치를 찾는 하한 차단 전압. 판정 단계의 전압 오차 단계 반분 추정이 1 mV를 넘으면 경고하고, 단위 실수로 생기는 입력(µm 반지름, mol/L, F만큼 틀린 속도 상수, 20을 넘는 C-rate, 화학량론이 허용하는 시간을 넘는 요청)은 실행 전에 경고합니다. 닫힌 해(Newman–Tobias, 단일 입자 모형, 일정 유속 구, 정상 전해질, 코사인 완화, 휴지 전압), 메시와 시간 간격 연구, 저장 레퍼런스인 PyBaMM 26.12.1.0의 DFN과 비교해 합성 매개변수 집합에서만 검증했으며, 충족하지 못한 기준은 페이지에 있습니다. [리튬 이온 전지](packages/galerkin/lithium_ion.md).
