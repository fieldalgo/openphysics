# Added

## English

- `galerkin`: **magnetic core loss of a computed field (`galerkin.core_loss`).** `sinusoidal_core_loss` applies the Steinmetz equation to peak phasors and `waveform_core_loss` the improved generalized Steinmetz equation, with nested minor loops, to one period of a waveform; `BertottiLoss` separates hysteresis, classical and excess parts in both; `core_loss_total` integrates over regions. Coefficients are given as the loss at a reference point, and none are shipped. Post-processing only: the loss does not act back on the field. [Core loss](docs/packages/galerkin/core_loss.md).

## 한국어

- `galerkin`: **이미 구한 자기장의 철손(`galerkin.core_loss`).** `sinusoidal_core_loss`는 최댓값 페이저에 Steinmetz 식을, `waveform_core_loss`는 파형 한 주기에 작은 루프를 나누는 iGSE를 씁니다. `BertottiLoss`는 두 경우 모두 히스테리시스·고전·초과 성분으로 나누고, `core_loss_total`은 영역에서 적분합니다. 계수는 기준점에서의 손실로 받으며 패키지에 넣지 않았습니다. 후처리일 뿐이며 손실이 장에 되먹임되지 않습니다. [철손](packages/galerkin/core_loss.md).
