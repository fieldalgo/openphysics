# Fixed

## English

- `galerkin`: **legs of blocks joined by rigid links are told when linear tetrahedra make them too stiff**, also where one more link holds all the legs. Four such legs were 43 % too stiff without a word. `W-P1-LOCKING` now reads the solids that a link of two joins before the links that hold more. No answer changes. [Slender solids](docs/packages/galerkin/slender_solid3d.md).

## 한국어

- `galerkin`: **강체 연결로 이은 토막의 다리가 1차 사면체 때문에 너무 단단할 때 알립니다.** 연결 하나가 그 다리를 모두 더 잡고 있어도 알립니다. 그런 다리 넷이 말없이 43 % 단단했습니다. `W-P1-LOCKING`은 이제 여럿을 잡는 연결보다 둘을 잇는 연결의 물체를 먼저 읽습니다. 답은 바뀌지 않습니다. [가늘고 긴 고체](packages/galerkin/slender_solid3d.md).
