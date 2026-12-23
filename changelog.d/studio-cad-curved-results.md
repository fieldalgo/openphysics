# Added

## English

- Studio: **the results of a run on curved second-order elements** (contract version 16 section 17, a draft).
  - The run says that its edges follow the round faces, the inner nodes it moved and the least Jacobian left.
  - A warning names the faces left with straight edges, each with the part kept straight and why, and **Show** selects the face in the model.
  - The Bodies table shows the largest von Mises read at the nodes, with its place, beside the element mean, and says that the colours still come from the means.
  - A run refused with `CAD_ELEMENT_SHAPE` names the faces and the curve tolerance to try.
  - Studio reads these record keys only in a study with `element_shape`. [Workspace](docs/packages/simcase/workspace.md#element-order-of-a-structural-study-version-16).

## 한국어

- Studio: **휘어진 2차 요소로 푼 실행의 결과**(계약 버전 16 17절, 초안).
  - 실행은 모서리가 둥근 면을 따른다는 것, 옮긴 안쪽 절점, 남은 가장 작은 야코비안을 알립니다.
  - 곧은 변으로 남은 면은 경고가 이름하며, 면마다 곧게 남은 부분과 까닭을 보이고 **보기**로 모델에서 고릅니다.
  - 바디 표는 요소 평균 옆에 절점에서 읽은 최대 폰 미제스와 그 위치를 보이고, 색은 여전히 평균에서 나온다고 알립니다.
  - `CAD_ELEMENT_SHAPE`로 거부된 실행은 그 면과 써 볼 곡면 허용 오차를 알립니다.
  - Studio는 이 기록 키를 `element_shape`가 있는 스터디에서만 읽습니다. [작업 공간](packages/simcase/workspace.md#구조-스터디의-요소-차수버전-16).
