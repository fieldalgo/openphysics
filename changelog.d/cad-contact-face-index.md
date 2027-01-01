# Fixed

## English

- simcase: **Correct contact runs on curved faces are no longer refused.** A pair whose pressure varies along a curved face (a shallow arc pressed off its middle, a ball in its seat) was refused by the force check, whose allowance held only for an even pressure; it now allows what the normals' angle to the triangles can make the two forces differ. A wrong normal is now refused point by point before the solve, where it leaves the face the point is on by more than that face bends. At order 2 with curved elements, a contact no longer fails with "a contact point lies on no triangle of its contact face": each point takes the face the solver made it on. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **곡면 위의 맞는 접촉 실행을 더는 거절하지 않습니다.** 곡면을 따라 압력이 변하는 짝(가운데를 벗어나 눌린 얕은 호, 자리의 공)은 고른 압력에서만 맞는 허용을 쓰는 힘 검사에 거절되었는데, 이제 법선이 삼각형과 이루는 각이 두 힘을 벌릴 수 있는 만큼을 허용합니다. 틀린 법선은 이제 풀기 전에 점마다, 그 점이 놓인 면이 꺾이는 것보다 더 벗어나면 거절합니다. 휜 요소의 2차에서 접촉이 더는 "a contact point lies on no triangle of its contact face"로 실패하지 않습니다: 점마다 풀이기가 그것을 만든 면을 씁니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
