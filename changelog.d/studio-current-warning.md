# Added

## English

- Studio CAD: an `electric` or `joule` run now says when its mesh is too coarse for the current, with the estimated error, the place and the mesh size to use there, as `W-CURRENT-RESOLUTION` does for the documents. Runs opened from a file are judged too; no record or value changes. See [a current that the mesh does not hold](docs/packages/simcase/cad_document_v17.md#15-a-current-that-the-mesh-does-not-hold-and-an-electrode-at-the-edge-of-a-conductor).
- simcase, Studio CAD: a conductor that touches an electrode only along an edge or at a point is now told as well (`W-CONTACT-WITHOUT-AREA`, and the note in Studio). The current that it drew there depended on the mesh, and nothing was said. Every document that solves for a current looks at its terminals so; the answers are unchanged. See [conductors that meet along an edge or at a point](docs/packages/simcase/electric_steady3d.md#conductors-that-meet-along-an-edge-or-at-a-point).

## 한국어

- Studio CAD: `electric`, `joule` 실행이 전류에 비해 메시가 거칠면 이제 알립니다. 문서의 `W-CURRENT-RESOLUTION`처럼 추정한 오차와 자리, 거기에 쓸 메시 크기를 적습니다. 파일에서 연 실행도 판정하며 기록과 값은 바뀌지 않습니다. [메시가 담지 못하는 전류](packages/simcase/cad_document_v17.md#15-메시가-담지-못하는-전류와-도체의-변에-닿은-전극)를 보십시오.
- simcase, Studio CAD: 전극에 변이나 점으로만 닿은 도체도 이제 알립니다(`W-CONTACT-WITHOUT-AREA`, Studio에서는 안내). 그렇게 받는 전류는 메시에 따라 달라지는데 전에는 말이 없었습니다. 전류를 푸는 모든 문서가 단자를 이렇게 봅니다. 답은 바뀌지 않습니다. [변이나 점으로만 닿은 도체](packages/simcase/electric_steady3d.md#변이나-점으로만-닿은-도체)를 보십시오.
