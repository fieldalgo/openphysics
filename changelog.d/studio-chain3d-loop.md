# Added

## English

- Studio's multiphysics page runs the 3D chain whose electric conductivity follows the temperature. The Study sequence shows the iteration going on and its largest change; Stop ends the run after that iteration; **Coupling check** shows the temperature that went back, the iterations and every change; a loop that fails is told in the words of `simcase run`, with buttons to what the page can change. The result is that of `simcase run`. Every iteration solves the electric conduction and the heat once more, so a large model takes minutes. See [a 3D chain with a loop](docs/packages/simcase/workspace.md#a-3d-chain-with-a-loop).

## 한국어

- Studio의 다중물리 페이지가 전기 전도도가 온도를 따르는 3D 사슬을 실행합니다. Study sequence가 돌고 있는 반복과 그 가장 큰 변화를 보여 주고, Stop은 그 반복이 끝나면 실행을 끝냅니다. **Coupling check**는 되돌아간 온도, 반복 횟수, 반복마다의 변화를 보여 주고, 실패한 반복은 `simcase run`의 문장으로 알리면서 페이지에서 바꿀 수 있는 곳으로 가는 버튼을 둡니다. 결과는 `simcase run`의 결과입니다. 반복마다 전기전도와 열을 한 번씩 더 풀므로 큰 모델은 몇 분이 걸립니다. [반복이 있는 3D 사슬](packages/simcase/workspace.md#반복이-있는-3d-사슬)을 보십시오.
