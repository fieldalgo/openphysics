# Fixed

## English

- simcase: **A small curved contact face no longer stops the run before its solve.** A cone, sphere or torus face with too few points for its surface on a coarse mesh, which ended the run with an unrelated error, now takes its triangles' normals with `W-CONTACT-P1-CURVED` at order 1, and each point of a contact finds the triangle that holds it however uneven the triangles are (a cone's tip). See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **작은 곡면 접촉 면이 더는 풀이 앞에서 실행을 멈추지 않습니다.** 거친 메시에서 그 곡면에 점이 모자란 원뿔, 구, 원환면은 엉뚱한 오류로 실행을 끝냈는데, 이제 1차에서 `W-CONTACT-P1-CURVED`와 함께 그 삼각형의 법선을 쓰며, 접촉의 점마다 삼각형이 아무리 고르지 않아도(원뿔의 꼭짓점) 그 점을 담은 삼각형을 찾습니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
