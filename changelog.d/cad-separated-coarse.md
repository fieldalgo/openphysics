# Fixed

## English

- simcase: **A CAD study with a separated pair whose faces the mesh cannot part there no longer stops.** Where every node of one of the pair's triangles is also held to both bodies through a bonded neighbour, both sides share that triangle; heat, electric, Joule, structural, thermo-structural and modes runs stopped with "tetrahedral mesh contract violated". It happens on coarse meshes, and often where a bonded neighbour meets the pair's face along two of its edges, depending on how the mesh cuts that corner. The run now solves, as the pair parted there would at first order, and warns `W-SEPARATED-COARSE` naming the pair and the share of its area so joined where that share is above 10 %. Runs that solved before are unchanged. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **메시가 거기서 가르지 못하는 separated 짝이 있는 CAD 스터디가 더 이상 멈추지 않습니다.** 짝의 한 삼각형의 절점이 모두 붙은 이웃을 통해 두 바디에 잡혀 있으면 두 쪽이 그 삼각형을 함께 씁니다. 그래서 붙은 이웃이 짝의 면과 두 변에서 맞닿으면, 메시가 그 구석을 자르는 방식에 따라 자주 heat, electric, Joule, structural, thermo-structural, modes 실행이 "tetrahedral mesh contract violated"로 멈췄습니다. 이제 실행은 1차에서 거기서 짝을 가른 것처럼 풀리며, 그렇게 붙은 몫이 짝 넓이의 10 %를 넘으면 짝과 그 몫을 적은 `W-SEPARATED-COARSE`를 줍니다. 전에 풀리던 실행은 그대로입니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보세요.
