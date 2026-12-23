# Changed

## English

- Studio CAD: **a mesh prepared for curved second-order elements no longer has flat-face triangles that turn over beside a round hole.** A thin triangle under an arc folds when the arc follows the circle and a corner there is narrower than about half the arc's angle, 45 degrees for a circle in 4 pieces. Where the worker gives `edge_points`, such a triangle that the mesher made is now cut anew, by the other diagonal or with a point in the face, and the elements on both sides follow. The mesh statistics count it as `curved_unfolded`. Triangles on round faces stay, and without `edge_points` every mesh is the same to the byte. [CAD document version 16](docs/packages/simcase/cad_document_v16.md)

## 한국어

- Studio CAD: **휘어진 2차 요소에 맞춘 메시에서, 둥근 구멍 옆 평면의 삼각형이 뒤집히지 않습니다.** 원호 밑의 얇은 삼각형은 원호가 원을 따라가면 접힙니다. 그 모서리의 각이 원호 각의 절반쯤(원을 4조각으로 나누면 45도)보다 좁을 때입니다. 작업기가 `edge_points`를 주면, 메셔가 만든 그런 삼각형을 이제 다른 대각선으로, 또는 면 위에 점을 하나 더해 다시 자르고, 양쪽 요소도 그에 맞춥니다. 메시 통계에는 `curved_unfolded`로 셉니다. 둥근 면의 삼각형은 그대로이고, `edge_points`가 없으면 모든 메시가 바이트까지 같습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md)
