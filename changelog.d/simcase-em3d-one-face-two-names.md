# Fixed

## English

- `simcase`, `galerkin`: **a 3D conductor given twice is refused.** `em.eddy_current3d` returned a resistance of 8.5e9 Ω for 3.5e-6 Ω, without a word, when a document gave one conductor under two names: the impedance is the inverse of a singular matrix. Both the document and `galerkin.eddy_current3d` now refuse conductors that depend on each other. [Conductors](docs/packages/simcase/em_magnetic3d.md#conductors).
- `simcase`: an `em.driven3d` face named as a tag and as a selection, such as a port and an absorbing face, is refused with both names; it ended in a `KeyError`.

## 한국어

- `simcase`, `galerkin`: **두 번 적은 3D 도체를 거부합니다.** 문서가 도체 하나를 두 이름으로 적으면 `em.eddy_current3d`가 3.5e-6 Ω 대신 8.5e9 Ω을 말없이 돌려주었습니다. 임피던스가 특이 행렬의 역이기 때문입니다. 이제 문서와 `galerkin.eddy_current3d`가 서로 종속된 도체를 거부합니다. [도체](packages/simcase/em_magnetic3d.md#도체).
- `simcase`: `em.driven3d`에서 한 면을 태그와 선택 이름으로 함께 쓰면(포트와 흡수 면 등) 두 이름을 들어 거부합니다. 전에는 `KeyError`로 끝났습니다.
