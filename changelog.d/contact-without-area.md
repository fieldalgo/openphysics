# Added

## English

- simcase: `electric.steady3d` and `joule.steady3d`, alone and in the 3D chains of a multiphysics document, now warn of conductors that meet along an edge or at a point only (`W-CONTACT-WITHOUT-AREA`): the contact has no area, and the current that linear elements let through there depends on the mesh. The answers are unchanged. See [conductors that meet along an edge or at a point](docs/packages/simcase/electric_steady3d.md#conductors-that-meet-along-an-edge-or-at-a-point).

## 한국어

- simcase: `electric.steady3d`와 `joule.steady3d`가 단독으로든 다중물리 문서의 3D 사슬에서든 변이나 점으로만 닿은 도체를 이제 경고합니다(`W-CONTACT-WITHOUT-AREA`). 접촉에 넓이가 없어, 선형 요소가 거기로 흘려 보내는 전류가 메시에 따라 달라집니다. 답은 바뀌지 않습니다. [변이나 점으로만 닿은 도체](packages/simcase/electric_steady3d.md#변이나-점으로만-닿은-도체)를 보십시오.
