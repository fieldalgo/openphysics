# Fixed

## English

- simcase: **A contact pressing on part of a coarse face is warned of.** The vertices on the rim of a pair's faces that do not press are now the edge of the pressing patch, not a gap inside it, so a cone's tip in its seat at order 2 on a face of seven vertices, four of them pressing, gives `W-CONTACT-COARSE` instead of no warning. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **거친 면의 일부만 누르는 접촉을 알립니다.** 짝의 면 둘레에서 누르지 않는 꼭짓점은 이제 누르는 조각 안의 틈이 아니라 그 가장자리이므로, 꼭짓점 일곱 개 중 넷이 누르는 면에서 2차로 자리에 앉은 원뿔 끝은 알림 없이가 아니라 `W-CONTACT-COARSE`를 줍니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
