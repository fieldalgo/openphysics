# Changed

## English

- A loop of a current and a part that a fluid cools (`electric.steady3d` with `thermal.conjugate3d`) factors the heat matrix once and not in every iteration, as no field in the loop changes it. Every saved number, iteration and residual is the same byte for byte. In the busbar whose conductivity follows its temperature, with elements of 0.35 mm, each iteration after the first takes 3.8 s in place of 7.6 s and the run 186 s in place of 209 s. The factor is held while the loop runs, of at most 2 GiB, and is gone before the structure is solved. See [a cooled conductor](docs/packages/simcase/multiphysics_document.md#a-cooled-conductor-whose-conductivity-follows-the-temperature).

## 한국어

- 전류와 유체가 식히는 부품의 반복(`electric.steady3d`와 `thermal.conjugate3d`)이 열 행렬을 바퀴마다가 아니라 한 번만 분해합니다. 반복 안의 어떤 장도 그 행렬을 바꾸지 않기 때문입니다. 저장하는 수, 반복 수, 잔차는 모두 바이트까지 같습니다. 전도도가 온도를 따르는 버스바에서 요소가 0.35 mm이면 둘째 바퀴부터 7.6초 대신 3.8초, 전체는 209초 대신 186초가 걸립니다. 분해는 반복이 도는 동안 2 GiB까지만 쥐며, 구조를 풀기 전에 놓습니다. [식힌 도체](packages/simcase/multiphysics_document.md#전도도가-온도를-따르는-식힌-도체)를 보십시오.
