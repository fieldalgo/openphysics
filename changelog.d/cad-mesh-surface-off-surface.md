# Changed

## English

- CAD meshing: **a face refused `surface` because an edge of it lies off its surface by more than the curve tolerance says so**: `cause` `off_surface`, with `distance_mm` (how far the edge's sample lies from the face's surface) and `edge_faces` (the faces the edge bounds). It is given where the sampler cannot split a side any further and an end of that side is such an edge sample: the file's edge and face disagree by more than the tolerance there, which no finer sampling can mend. Other `surface` refusals are unchanged.

## 한국어

- CAD 메시: **모서리가 곡면에서 곡선 허용오차보다 멀리 떨어져 있어 `surface`로 거부된 면은 그렇다고 말합니다**: `cause` `off_surface`와 함께 `distance_mm`(모서리 표본이 면의 곡면에서 떨어진 거리)와 `edge_faces`(그 모서리가 경계인 면들)를 줍니다. 표본기가 변을 더 나눌 수 없고 그 변의 한 끝이 이런 모서리 표본일 때 나옵니다. 그곳에서 파일의 모서리와 면이 허용오차보다 크게 어긋나므로, 표본을 더 잘게 떠도 고칠 수 없습니다. 다른 `surface` 거부는 바뀌지 않습니다.
