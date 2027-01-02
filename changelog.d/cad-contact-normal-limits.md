# Fixed

## English

- simcase: **Contact runs on tilted planes, narrow bands, cone tips and small fillets are no longer refused.** The check of each point's normal measured angles with an arccos that gives 2e-8 rad between equal unit vectors, so every plane not on an axis was refused; it now measures them to rounding, and in place of the limit "as much as the face bends", which good curved meshes exceeded, it refuses only where triangles more than 60° off their face hold more than 5 % of its contact area, with the new reason `contact_mesh` naming the face, the largest angle and the share and asking for a smaller mesh size there, so the slivers at a whole cone's tip pass. The force check allows each face's own angle times its own force. A fitted face whose points do not fix its normal now takes its triangles' normals, as a face whose fit misses its points does. At order 2 the force check integrates the pressure over the six-node faces the solve used, so a flat contact with a round rim and curved elements is no longer refused. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **기운 평면, 좁은 띠, 원뿔 끝, 작은 필렛의 접촉 실행을 더는 거절하지 않습니다.** 점마다의 법선 검사는 같은 단위 벡터 사이에서도 2e-8 rad을 내는 arccos로 각을 재어 축에 놓이지 않은 평면을 모두 거절했는데, 이제 반올림까지 재며, 좋은 곡면 메시도 넘던 "면이 꺾이는 만큼"의 한도 대신 제 면에서 60°를 넘어 벗어난 삼각형이 그 접촉 넓이의 5 %를 넘게 차지할 때만 새 까닭 `contact_mesh`로 그 면과 가장 큰 각과 몫을 알려 주며 거절하고 그곳의 메시 크기를 줄이라고 하므로, 온전한 원뿔 끝의 바늘 삼각형은 넘어갑니다. 힘 검사는 면마다 제 각과 제 힘만큼을 허용합니다. 점이 법선을 정하지 못하는 맞춘 면은 이제 맞춤이 그 점을 벗어나는 면처럼 그 삼각형의 법선을 씁니다. 2차에서 힘 검사는 풀이가 쓴 6절점 면 위에서 압력을 적분하므로, 둘레가 둥근 평평한 접촉을 휜 요소로 풀어도 더는 거절하지 않습니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
