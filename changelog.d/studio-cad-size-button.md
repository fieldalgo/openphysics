# Added

## English

- `simcase`: **Compare with twice the size.** Beside *Estimate size*, Studio estimates a run at its size and at twice it in one request (`POST /api/model3d/cad/estimate-sizes`, the CAD worker reading the model once for both), says by how much the larger size lowers the tetrahedra and offers to use it when it lowers them by more than 10 %, and otherwise says that the curved surfaces set the mesh and a larger size changes little. A refused size is named with its reason. [Workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase`: **두 배 크기와 비교.** *크기 추정* 옆에서 Studio가 실행을 지금 크기와 그 두 배에서 한 번의 요청으로 추정하고(`POST /api/model3d/cad/estimate-sizes`, CAD 작업기가 두 크기를 위해 모델을 한 번만 읽음), 큰 크기가 사면체를 10 % 넘게 줄이면 얼마나 줄이는지 알리며 그 크기를 쓰도록 제안하고, 그렇지 않으면 휘어진 면이 메시를 정하므로 크기를 키워도 거의 줄지 않는다고 알립니다. 거부되는 크기는 그 이유와 함께 알립니다. [작업 공간 안내](packages/simcase/workspace.md).
