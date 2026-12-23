# Fixed

## English

- `galerkin`: **a 2D species rate of even order no longer consumes a negative concentration.** A power `c^a` is continued oddly, `c |c|^(a-1)`, and a result that falls below zero by more than 1e-3 of its largest concentration warns with `NegativeConcentrationWarning`. [2D species transport](docs/packages/galerkin/species_transport.md).
- `galerkin`: **a 2D steady species solve no longer returns a root with clearly negative concentrations when a positive one is found.** It restarts Newton from the composition a closed batch of the volume reactions reaches and keeps the less negative root; A + B → 2B now gives B up to 1.007 instead of between −0.014 and 0.014. [2D species transport](docs/packages/galerkin/species_transport.md).

## 한국어

- `galerkin`: **2D 화학종의 짝수 차수 속도가 더는 음의 농도를 소비하지 않습니다.** 거듭제곱 `c^a`를 홀함수 `c |c|^(a-1)`로 이어 계산하고, 결과가 가장 큰 농도의 1e-3보다 더 0 아래로 내려가면 `NegativeConcentrationWarning`으로 경고합니다. [2D 화학종 수송](packages/galerkin/species_transport.md).
- `galerkin`: **2D 정상 화학종 해석이 양의 근을 찾으면 더는 뚜렷이 음인 농도의 근을 돌려주지 않습니다.** 체적 반응의 닫힌 회분 반응기가 도달하는 조성에서 Newton을 다시 시작하고 덜 음인 근을 남깁니다. A + B → 2B는 이제 −0.014에서 0.014 사이가 아니라 1.007까지의 B를 줍니다. [2D 화학종 수송](packages/galerkin/species_transport.md).
