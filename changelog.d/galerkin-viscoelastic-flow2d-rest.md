# Fixed

## English

- `galerkin`: **A viscoelastic fluid at rest is no longer refused for backflow of rounding size.** A box held by its walls, with a stress-free top and a body force, solved to a velocity of rounding size (down to −5e-13 m/s). The backflow check then refused it: its relative tolerance, 1e-12 of max |u|, is itself rounding when the fluid is at rest. Backflow must now also lie below the loads' rounding floor, 100 eps Σ|load| / eta_0. Flows that actually move are judged as before. [Viscoelastic flow](docs/packages/galerkin/viscoelastic_flow2d.md).

## 한국어

- `galerkin`: **정지한 점탄성 유체를 반올림 크기의 역류 때문에 거부하지 않습니다.** 벽으로 막히고 위가 응력 없는 끝이며 체적력을 받는 상자는 반올림 크기의 속도(−5e-13 m/s까지)로 풀렸습니다. 역류 점검은 이를 거부했는데, 유체가 정지해 있으면 상대 허용값 max |u|의 1e-12 자체가 반올림이기 때문입니다. 이제 역류는 하중의 반올림 바닥 100 eps Σ|load| / eta_0보다도 작아야 합니다. 실제로 움직이는 유동은 전과 같이 판정합니다. [점탄성 유동](packages/galerkin/viscoelastic_flow2d.md).
