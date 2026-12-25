# Changed

## English

- `galerkin`: **the 3D species page says how short a pulse the probe can miss, and that a steady A + B → 2B solve can stop where a positive root exists.** A pulse shorter than about 2.4 % of the output interval can be missed with the default steps; a steady solve restarts from the batch composition only when Newton reaches a negative root, not when it fails. [3D species transport](docs/packages/galerkin/species_transport3d.md#limits).

## 한국어

- `galerkin`: **3D 화학종 문서가 탐침이 놓칠 수 있는 펄스의 길이와, A + B → 2B의 정상 풀이가 양의 근이 있는데도 멈출 수 있음을 적습니다.** 기본 스텝으로는 출력 구간의 약 2.4 %보다 짧은 펄스를 놓칠 수 있고, 정상 풀이는 Newton이 음의 근에 닿을 때만 회분 조성에서 다시 시작하며 실패할 때는 그러지 않습니다. [3D 화학종 수송](packages/galerkin/species_transport3d.md#한계).
