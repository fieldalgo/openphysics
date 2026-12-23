# Fixed

## English

- `galerkin`: **a 2D species rate of even order no longer consumes a negative concentration.** A power `c^a` is continued oddly, `c |c|^(a-1)`, and a result that falls below zero by more than 1e-3 of its largest concentration warns with `NegativeConcentrationWarning`. [2D species transport](docs/packages/galerkin/species_transport.md).

## 한국어

- `galerkin`: **2D 화학종의 짝수 차수 속도가 더는 음의 농도를 소비하지 않습니다.** 거듭제곱 `c^a`를 홀함수 `c |c|^(a-1)`로 이어 계산하고, 결과가 가장 큰 농도의 1e-3보다 더 0 아래로 내려가면 `NegativeConcentrationWarning`으로 경고합니다. [2D 화학종 수송](packages/galerkin/species_transport.md).
