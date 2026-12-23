# Fixed

## English

- `meshloom`: **a locked surface no longer raises `RecoveryError` where a recovery point finds room only in a cavity of its own.** When no place near the point, no larger space of whole layers and no neighbour would take it, the mesher stopped. It now opens only the tetrahedra behind the faces a candidate point does not see, and takes the candidate with the largest smallest tetrahedron. A chip package with a 0.1 mm layer meshes at 0.81 mm, the one size of 69 from 0.6 to 3 mm that was refused. The step runs only after every other move has failed.

## 한국어

- `meshloom`: **복원이 넣은 점이 자기만의 공간에서만 자리를 찾을 수 있는 잠긴 표면에서 더는 `RecoveryError`가 나지 않습니다.** 점 가까이에도, 사면체를 층째 연 더 넓은 공간에도, 이웃 점에도 자리가 없으면 메셔가 멈췄습니다. 이제 후보 점에서 보이지 않는 면 뒤의 사면체만 열고, 가장 작은 사면체가 가장 큰 후보를 고릅니다. 0.1 mm 층이 있는 칩 패키지가 0.81 mm에서 메시됩니다. 0.6~3 mm의 크기 69개 가운데 거부되던 하나입니다. 이 단계는 다른 방법이 모두 실패한 뒤에만 돕니다.
