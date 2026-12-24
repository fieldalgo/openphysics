# Fixed

## English

- `galerkin`, `simcase`: linear buckling of 3D solids gives the same answer for every numbering of the nodes. A bar held at one end and pulled at the other was refused under some numberings and got a load factor of 909,219, at 13 times Young's modulus, under others. A solid whose lowest factor lies above the load at which its prestress reaches Young's modulus is now always refused, in words that say so, in seconds where it took up to a minute. Factors of real buckling loads do not change. [Refusals](docs/packages/galerkin/buckling3d.md#refusals).

## 한국어

- `galerkin`, `simcase`: 3D 고체의 선형 좌굴이 절점 번호와 상관없이 같은 답을 냅니다. 한쪽을 고정하고 당기는 막대가 번호에 따라 거부되기도 하고, 영률의 13배에 해당하는 하중계수 909,219를 내기도 했습니다. 이제 가장 낮은 하중계수가 초기 응력이 영률에 이르는 하중보다 크면 언제나 거부하고 그 까닭을 말하며, 1분까지 걸리던 거부가 몇 초 안에 끝납니다. 실제 좌굴의 하중계수는 바뀌지 않습니다. [거부](packages/galerkin/buckling3d.md#거부).
