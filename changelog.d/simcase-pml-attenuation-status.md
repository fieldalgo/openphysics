# Changed

## English

- `simcase`: **internal only:** the rule that labels an open-boundary (PML) candidate's attenuation (`numerically_unresolved`, `negative_within_pml_bound`, `resolved_sign`) is now the function `attenuation_status` in `simcase.physics_pml_modes`, beside `gain_bound`, and is tested on given values, independently of any mesh. The labels and records are unchanged. [PML modes](docs/packages/simcase/pml_modes.md#the-gain-bound).

## 한국어

- `simcase`: **내부 정리만:** 열린 경계(PML) 후보의 감쇠 표시(`numerically_unresolved`, `negative_within_pml_bound`, `resolved_sign`)를 정하는 규칙을 `simcase.physics_pml_modes`의 `gain_bound` 옆 함수 `attenuation_status`로 옮기고, 메시와 무관하게 주어진 값으로 시험합니다. 표시와 기록은 바뀌지 않았습니다. [PML 모드](packages/simcase/pml_modes.md#이득-경계).
